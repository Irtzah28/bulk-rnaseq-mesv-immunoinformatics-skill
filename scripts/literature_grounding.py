#!/usr/bin/env python3
"""
Reusable Literature Grounding Module for Stage 1 (Steps 0.0 - 1.5) and Stage 2 (Steps 2.1a - 2.9).

Queries live public biomedical literature APIs with local JSON caching under
`<run_dir>/cache/literature/` and retry backoff:
  1. NCBI E-utilities (`esearch.fcgi`, `esummary.fcgi`) for GEO dataset publications (`gds` -> `pubmed`)
     and live verification of canonical method PMIDs.
  2. Europe PMC REST API (`https://www.ebi.ac.uk/europepmc/webservices/rest/search`, `resultType=lite`)
     with fast circuit-breaker + automatic NCBI PubMed `esearch` fallback on timeout.

Disambiguation & Zero-Fabrication Rules:
  - Short/ambiguous gene symbols (e.g. `FAP` vs Familial Adenomatous Polyposis) include molecular
    context (`"gene" OR "protein" OR "expression" OR "mRNA"`), protein aliases, and exclusion clauses.
  - Only PMIDs actually returned by NCBI E-utilities or Europe PMC are recorded.
  - Zero-hit queries explicitly record `hit_count: 0` and `"0 hits"`.
  - Attaches `outputs["figure_captions"]`, `"warnings"`, and `"literature_citations"` to each
    step's `metrics.json` and updates its 3-section manuscript `summary.md` idempotently.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence

import requests
from exit_codes import EXIT_CODE_EPILOG

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EUROPEPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
USER_AGENT = "mesv-bio-skill/literature-grounding"

# Fast circuit breaker if Europe PMC is unreachable/timing out in the current session
_EPMC_TIMED_OUT = False

# Canonical peer-reviewed method PMIDs (all live-verified via NCBI PubMed esummary)
CANONICAL_METHOD_PMIDS: Dict[str, List[str]] = {
    # Stage 1
    "0.0": ["23193258"],                          # Barrett et al., NAR 2013 (NCBI GEO)
    "1.1": ["27508061", "19910308"],              # Chen et al. 2016; Robinson et al. 2010 (edgeR)
    "1.2": ["25516281"],                          # Love et al., Genome Biol 2014 (DESeq2 / plotPCA)
    "1.3": ["25516281", "37669156", "27154141"],  # DESeq2 2014; PyDESeq2 2023; MyGene.info 2016
    "1.4": ["36408920", "30373828"],              # UniProt 2023; Bausch-Fluck et al. 2018 (Surfaceome)
    "1.5": ["37144459"],                          # Kolberg et al., NAR 2023 (g:Profiler)
    # Stage 2
    "2.1a": ["36408920"],                         # UniProt Consortium, NAR 2023
    "2.1b": ["25613900", "23715323"],             # Uhlen et al. 2015 (HPA); GTEx Consortium 2013
    "2.1c": ["1702393", "35640594"],              # Kolaskar & Tongaonkar 1990; AllerCatPro 2.0 2022
    "2.1d": ["36408920", "30373828"],             # UniProt 2023; In Silico Human Surfaceome 2018
    "2.2a": ["32406916", "36366745"],             # NetMHCpan-4.1/IIpan-4.0 2020; BepiPred-3.0 2022
    "2.2b": ["1702393", "36408920"],              # Kolaskar & Tongaonkar 1990; UniProt 2023
    "2.2c": ["24204222", "35640594"],             # Calis et al. 2013 (IEDB Class-I Immunogenicity); AllerCatPro 2.0
    "2.2d": ["16545123"],                         # Bui et al., BMC Bioinformatics 2006 (Population Coverage)
    "2.3": ["23026637", "7895164"],               # Chen et al. 2013 (Linkers); Alexander et al. 1994 (PADRE)
    "2.4": ["2075190", "7462208", "7108955", "35640594"],  # Guruprasad 1990; Ikai 1980; Kyte-Doolittle 1982; AllerCatPro 2.0
    "2.5": ["34265844"],                          # Jumper et al., Nature 2021 (AlphaFold2)
    "2.5b": ["34265844"],                         # Jumper et al., Nature 2021
    "2.6": ["32269383", "27503228", "19252480"],  # Yan et al. 2020 (HDOCK); Xue et al. 2016 (PRODIGY); Park et al. 2009 (TLR4/MD-2)
    "2.6b": ["11159421"],                         # Atilgan et al., Biophys J 2001 (ANM)
    "2.7": ["3547335", "15980527"],               # Sharp & Li 1987 (CAI); Grote et al. 2005 (JCat)
    "2.8": ["2199796"],                           # Studier et al., Methods Enzymol 1990 (T7/pET)
    "2.9": ["20439274"],                          # Rapin et al. 2010 (C-ImmSim / ImmunoGrid)
}

AMBIGUOUS_GENE_ALIASES: Dict[str, Dict[str, Any]] = {
    "FAP": {
        "aliases": ['"FAP"', '"fibroblast activation protein"', '"Prolyl endopeptidase FAP"'],
        "exclude": ["familial adenomatous polyposis"],
    },
}

DISEASE_KEYWORDS = [
    "colorectal cancer",
    "colon cancer",
    "breast cancer",
    "lung cancer",
    "pancreatic cancer",
    "gastric cancer",
    "hepatocellular carcinoma",
    "melanoma",
    "glioblastoma",
    "prostate cancer",
    "ovarian cancer",
    "leukemia",
    "lymphoma",
    "senescence",
    "aging",
    "fibrosis",
    "atherosclerosis",
]


def _cache_read(cache_path: Path) -> Any | None:
    if cache_path.exists():
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except Exception:
            return None
    return None


def _cache_write(cache_path: Path, payload: Any) -> None:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")


def _request_json_with_retry(
    url: str,
    params: Dict[str, Any],
    timeout: int = 18,
    retries: int = 2,
    backoff: float = 1.2,
) -> Dict[str, Any] | None:
    headers = {"User-Agent": USER_AGENT}
    for attempt in range(retries + 1):
        try:
            resp = requests.get(url, params=params, headers=headers, timeout=timeout)
            if resp.status_code == 200:
                return resp.json()
            if resp.status_code in {429, 500, 502, 503, 504} and attempt < retries:
                time.sleep(backoff * (attempt + 1))
                continue
            return None
        except requests.RequestException:
            if attempt < retries:
                time.sleep(backoff * (attempt + 1))
                continue
            return None
        except ValueError:
            return None
    return None


def _clean_year(raw_date: str) -> str:
    m = re.search(r"(19|20)\d{2}", str(raw_date or ""))
    return m.group(0) if m else ""


def _first_author(authors: Any) -> str:
    if isinstance(authors, list) and authors:
        first = authors[0]
        if isinstance(first, dict):
            return str(first.get("name") or "").strip()
        return str(first).strip()
    return str(authors or "").strip()


def fetch_pubmed_summaries(pmids: Sequence[str], cache_dir: Path) -> List[Dict[str, str]]:
    """Verify and retrieve structured metadata for PubMed IDs via NCBI esummary."""
    clean_ids: List[str] = []
    seen = set()
    for p in pmids:
        ps = re.sub(r"\D", "", str(p or ""))
        if ps and ps not in seen:
            seen.add(ps)
            clean_ids.append(ps)
    if not clean_ids:
        return []

    key = hashlib.sha1(",".join(sorted(clean_ids)).encode("utf-8")).hexdigest()[:12]
    cache_path = cache_dir / f"pubmed_batch_{key}.json"
    cached = _cache_read(cache_path)
    if isinstance(cached, list):
        by_id = {str(item.get("pmid")): item for item in cached if item.get("pmid")}
        if all(pid in by_id for pid in clean_ids):
            return [by_id[pid] for pid in clean_ids]

    data = _request_json_with_retry(
        f"{EUTILS_BASE}/esummary.fcgi",
        {"db": "pubmed", "id": ",".join(clean_ids), "retmode": "json"},
    )
    if not data or "result" not in data:
        return []

    res_map = data["result"]
    records: List[Dict[str, str]] = []
    for pid in clean_ids:
        doc = res_map.get(pid)
        if not isinstance(doc, dict) or doc.get("error"):
            continue
        title = str(doc.get("title") or "").strip().rstrip(".")
        if not title:
            continue
        journal = str(doc.get("source") or doc.get("fulljournalname") or "").strip()
        year = _clean_year(str(doc.get("pubdate") or ""))
        author = _first_author(doc.get("authors"))
        records.append(
            {
                "pmid": pid,
                "title": title,
                "journal": journal,
                "year": year,
                "authors": author,
                "source": "NCBI PubMed",
                "url": f"https://pubmed.ncbi.nlm.nih.gov/{pid}/",
            }
        )

    if records:
        _cache_write(cache_path, records)
    return records


def infer_disease_context(title: str = "", summary: str = "", contrast: str = "") -> str:
    combined = f"{title} {summary} {contrast}".lower()
    for kw in DISEASE_KEYWORDS:
        if kw in combined:
            return kw
    if contrast:
        case_part = contrast.split(" vs ")[0].strip()
        case_part = re.sub(r"^primary\s+", "", case_part, flags=re.I).strip()
        if case_part:
            return case_part
    return "cancer"


def fetch_geo_publication(gse: str, cache_dir: Path, contrast_fallback: str = "") -> Dict[str, Any]:
    """Query NCBI GEO (gds) and PubMed for dataset metadata and linked peer-reviewed PMIDs."""
    gse_clean = str(gse or "").strip().upper()
    if not gse_clean:
        return {
            "gse_accession": "",
            "gds_id": "",
            "title": "",
            "summary": "",
            "disease_context": infer_disease_context(contrast=contrast_fallback),
            "pubmed_ids": [],
            "publications": [],
        }

    cache_path = cache_dir / f"geo_{gse_clean}.json"
    cached = _cache_read(cache_path)
    if isinstance(cached, dict) and cached.get("gse_accession") == gse_clean:
        if not cached.get("disease_context"):
            cached["disease_context"] = infer_disease_context(
                cached.get("title", ""), cached.get("summary", ""), contrast_fallback
            )
        return cached

    es = _request_json_with_retry(
        f"{EUTILS_BASE}/esearch.fcgi",
        {"db": "gds", "term": f"{gse_clean}[ACCN] AND gse[ETYP]", "retmode": "json"},
    )
    idlist = (es or {}).get("esearchresult", {}).get("idlist", [])
    if not idlist:
        return {
            "gse_accession": gse_clean,
            "gds_id": "",
            "title": "",
            "summary": "",
            "disease_context": infer_disease_context(contrast=contrast_fallback),
            "pubmed_ids": [],
            "publications": [],
        }

    gds_id = str(idlist[0])
    gsum = _request_json_with_retry(
        f"{EUTILS_BASE}/esummary.fcgi",
        {"db": "gds", "id": gds_id, "retmode": "json"},
    )
    doc = (gsum or {}).get("result", {}).get(gds_id, {})
    title = str(doc.get("title") or "").strip()
    summary = str(doc.get("summary") or "").strip()
    pmids = [str(p).strip() for p in (doc.get("pubmedids") or []) if str(p).strip().isdigit()]
    pubs = fetch_pubmed_summaries(pmids, cache_dir) if pmids else []

    out = {
        "gse_accession": gse_clean,
        "gds_id": gds_id,
        "title": title,
        "summary": summary,
        "disease_context": infer_disease_context(title, summary, contrast_fallback),
        "pubmed_ids": [p["pmid"] for p in pubs],
        "publications": pubs,
    }
    _cache_write(cache_path, out)
    return out


def _load_step1_4_protein_names(run_dir: Path) -> Dict[str, str]:
    tbl = run_dir / "tables" / "step1_4_prioritized_surface_targets.csv"
    out: Dict[str, str] = {}
    if not tbl.exists():
        return out
    try:
        with tbl.open("r", newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                sym = str(row.get("gene_symbol") or "").strip().upper()
                pname = str(row.get("protein_name") or "").strip()
                if sym and pname and sym not in out:
                    out[sym] = pname
    except Exception:
        pass
    return out


def build_gene_literature_query(gene: str, disease_ctx: str, protein_name: str = "") -> str:
    """
    Build a disambiguated PubMed/Europe PMC query for a gene symbol so short symbols
    (e.g., `FAP`) retrieve target gene/protein papers rather than homonymous clinical syndromes.
    """
    g_clean = str(gene or "").strip()
    g_upper = g_clean.upper()
    mol_ctx = '("gene" OR "protein" OR "expression" OR "mRNA")'

    if g_upper in AMBIGUOUS_GENE_ALIASES:
        spec = AMBIGUOUS_GENE_ALIASES[g_upper]
        aliases = list(spec["aliases"])
        if protein_name and f'"{protein_name}"' not in aliases:
            aliases.append(f'"{protein_name}"')
        alias_clause = "(" + " OR ".join(aliases) + ")"
        excl_clause = " ".join(f'NOT "{ex}"' for ex in spec.get("exclude", []))
        return f'{alias_clause} AND {mol_ctx} AND "{disease_ctx}" {excl_clause}'.strip()

    if protein_name and len(g_clean) <= 4:
        clean_pname = re.sub(r"\s*\([^)]*\)\s*", " ", protein_name).strip()
        if clean_pname and clean_pname.lower() != g_clean.lower():
            return f'("{g_clean}" OR "{clean_pname}") AND {mol_ctx} AND "{disease_ctx}"'

    return f'"{g_clean}" AND {mol_ctx} AND "{disease_ctx}"'


def search_literature(query: str, cache_dir: Path, max_results: int = 3) -> Dict[str, Any]:
    """
    Search Europe PMC REST API (`resultType=lite`), falling back to NCBI PubMed on timeout.
    Strictly returns only live-verified PMIDs (or hit_count=0 with empty articles).
    """
    global _EPMC_TIMED_OUT
    q_clean = re.sub(r"\s+", " ", str(query or "").strip())
    if not q_clean:
        return {"query": "", "hit_count": 0, "source": "empty_query", "articles": []}

    q_hash = hashlib.sha1(f"{q_clean}|{max_results}".encode("utf-8")).hexdigest()[:12]
    cache_path = cache_dir / f"lit_search_{q_hash}.json"
    cached = _cache_read(cache_path)
    if isinstance(cached, dict) and cached.get("query") == q_clean:
        return cached

    if not _EPMC_TIMED_OUT:
        epmc_data = _request_json_with_retry(
            EUROPEPMC_SEARCH_URL,
            {
                "query": f"({q_clean}) AND SRC:MED",
                "format": "json",
                "resultType": "lite",
                "pageSize": max_results,
            },
            timeout=8,
            retries=0,
        )
        if isinstance(epmc_data, dict) and "hitCount" in epmc_data:
            hit_count = int(epmc_data.get("hitCount") or 0)
            articles: List[Dict[str, Any]] = []
            for rec in (epmc_data.get("resultList") or {}).get("result") or []:
                pmid = re.sub(r"\D", "", str(rec.get("pmid") or ""))
                title = str(rec.get("title") or "").strip().rstrip(".")
                if not pmid or not title:
                    continue
                articles.append(
                    {
                        "pmid": pmid,
                        "title": title,
                        "journal": str(rec.get("journalTitle") or "").strip(),
                        "year": str(rec.get("pubYear") or "").strip(),
                        "authors": str(rec.get("authorString") or "").strip(),
                        "cited_by_count": int(rec.get("citedByCount") or 0),
                        "source": "Europe PMC",
                        "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                    }
                )
                if len(articles) >= max_results:
                    break
            out = {
                "query": q_clean,
                "hit_count": hit_count,
                "source": "Europe PMC REST API",
                "articles": articles,
            }
            _cache_write(cache_path, out)
            return out
        _EPMC_TIMED_OUT = True

    # Fallback: NCBI PubMed esearch + esummary (handles NOT / OR / exact phrases cleanly)
    es = _request_json_with_retry(
        f"{EUTILS_BASE}/esearch.fcgi",
        {"db": "pubmed", "term": q_clean, "retmax": max_results, "sort": "relevance", "retmode": "json"},
        timeout=18,
        retries=2,
    )
    if isinstance(es, dict) and "esearchresult" in es:
        es_res = es["esearchresult"]
        hit_count = int(es_res.get("count") or 0)
        idlist = [str(x).strip() for x in (es_res.get("idlist") or []) if str(x).strip().isdigit()]
        articles = fetch_pubmed_summaries(idlist[:max_results], cache_dir) if idlist else []
        out = {
            "query": q_clean,
            "hit_count": hit_count,
            "source": "NCBI PubMed E-utilities",
            "articles": articles,
        }
        _cache_write(cache_path, out)
        return out

    return {
        "query": q_clean,
        "hit_count": 0,
        "source": "API unavailable (timeout/error)",
        "articles": [],
    }


def _step_code(step_val: str) -> str:
    m = re.match(r"^(\d+\.\d+[a-z]?)", str(step_val or "").strip().lower())
    return m.group(1) if m else ""


def _load_captions_map(run_dir: Path) -> Dict[str, str]:
    cap_file = run_dir / "figures" / "captions.json"
    if cap_file.exists():
        try:
            data = json.loads(cap_file.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return {str(k): str(v) for k, v in data.items()}
        except Exception:
            pass
    return {}


def _resolve_gse_and_contrast(run_dir: Path, current_metrics: Dict[str, Any]) -> tuple[str, str]:
    gse = str(current_metrics.get("gse_accession") or "").strip()
    contrast = str((current_metrics.get("design") or {}).get("contrast") or "").strip()
    m0 = run_dir / "metrics" / "step0_0_metrics.json"
    if not gse and m0.exists():
        try:
            d0 = json.loads(m0.read_text(encoding="utf-8"))
            gse = str(d0.get("gse_accession") or "").strip()
        except Exception:
            pass
    m3 = run_dir / "metrics" / "step1_3_metrics.json"
    if not contrast and m3.exists():
        try:
            d3 = json.loads(m3.read_text(encoding="utf-8"))
            contrast = str((d3.get("design") or {}).get("contrast") or "").strip()
        except Exception:
            pass
    return gse, contrast


def _build_stage2_queries(step_code: str, metrics: Dict[str, Any], disease_ctx: str) -> List[tuple[str, str]]:
    """Return list of (label, PubMed/EPMC query) for key Stage 2 steps."""
    if step_code == "2.3":
        return [
            (
                "Adjuvant & linker architecture in MESV design",
                '"multi-epitope vaccine" AND ("EAAAK" OR "GPGPG" OR "AAY") AND "adjuvant"',
            )
        ]
    if step_code == "2.6":
        return [
            (
                "TLR4/MD-2 receptor-vaccine molecular docking",
                '"TLR4" AND "MD-2" AND "multi-epitope vaccine" AND "docking"',
            )
        ]
    if step_code == "2.6b":
        return [
            (
                "Normal mode analysis of TLR4-vaccine complexes",
                '"normal mode analysis" AND "multi-epitope vaccine" AND "TLR4"',
            )
        ]
    if step_code == "2.7":
        return [
            (
                "E. coli codon optimization for MESV expression",
                '"codon optimization" AND "multi-epitope vaccine" AND "Escherichia coli"',
            )
        ]
    if step_code == "2.8":
        return [
            (
                "pET-28a(+) in-silico cloning for MESV expression",
                '"pET-28a" AND "multi-epitope vaccine" AND "cloning"',
            )
        ]
    if step_code == "2.9":
        return [
            (
                "C-ImmSim Th1/humoral kinetics in MESV evaluation",
                '"C-ImmSim" AND "multi-epitope vaccine" AND ("Th1" OR "IgG")',
            )
        ]
    if step_code == "2.1d":
        return [
            (
                f"Surfaceome immunotherapy target curation in {disease_ctx}",
                f'("surfaceome" OR "cell membrane") AND "immunotherapy" AND "{disease_ctx}"',
            )
        ]
    return []


def attach_step_grounding(
    step_code: str,
    metrics: Dict[str, Any],
    run_dir: Path,
    figure_captions: Dict[str, str] | None = None,
) -> Dict[str, Any]:
    """
    Populate warnings, outputs['figure_captions'], and live-verified literature_citations
    on a Stage 1 or Stage 2 step metrics dictionary without fabricating any PMIDs.
    """
    cache_dir = run_dir / "cache" / "literature"
    cache_dir.mkdir(parents=True, exist_ok=True)

    if not isinstance(metrics.get("warnings"), list):
        metrics["warnings"] = []

    outputs = metrics.setdefault("outputs", {})
    fig_list = outputs.get("figures") if isinstance(outputs.get("figures"), list) else []
    cap_source = dict(_load_captions_map(run_dir))
    if isinstance(figure_captions, dict):
        cap_source.update({str(k): str(v) for k, v in figure_captions.items()})

    existing_fig_caps = outputs.get("figure_captions") if isinstance(outputs.get("figure_captions"), dict) else {}
    fig_caps: Dict[str, str] = dict(existing_fig_caps)
    for f_raw in fig_list:
        fname = Path(str(f_raw).replace("\\", "/")).name
        if fname not in fig_caps and fname in cap_source and cap_source[fname]:
            fig_caps[fname] = cap_source[fname]
    outputs["figure_captions"] = fig_caps

    gse, contrast = _resolve_gse_and_contrast(run_dir, metrics)
    geo_pub = fetch_geo_publication(gse, cache_dir, contrast_fallback=contrast)
    disease_ctx = geo_pub.get("disease_context") or "cancer"

    method_pmids = CANONICAL_METHOD_PMIDS.get(step_code, [])
    method_citations = fetch_pubmed_summaries(method_pmids, cache_dir)
    dataset_pubs = geo_pub.get("publications") or []

    is_stage2 = step_code.startswith("2.")
    bio_queries: List[Dict[str, Any]] = []

    if step_code == "0.0" and geo_pub.get("title"):
        metrics["dataset_publication"] = {
            "gds_id": geo_pub.get("gds_id", ""),
            "title": geo_pub.get("title", ""),
            "disease_context": disease_ctx,
            "pubmed_ids": geo_pub.get("pubmed_ids", []),
        }
    elif step_code == "1.3":
        protein_map = _load_step1_4_protein_names(run_dir)
        top_up = (metrics.get("deg_stats") or {}).get("top_5_upregulated") or []
        top_genes = [str(r.get("gene_symbol") or "").strip() for r in top_up[:2] if r.get("gene_symbol")]
        for gene in top_genes:
            q = build_gene_literature_query(gene, disease_ctx, protein_map.get(gene.upper(), ""))
            res = search_literature(q, cache_dir, max_results=2)
            bio_queries.append({"label": f"Top DEG {gene} in {disease_ctx}", **res})
    elif step_code == "1.4":
        protein_map = _load_step1_4_protein_names(run_dir)
        top_mem = (metrics.get("annotation_stats") or {}).get("top_5_cell_membrane_targets") or []
        for item in top_mem[:5]:
            gene = str(item.get("gene_symbol") or "").strip()
            if not gene:
                continue
            q = build_gene_literature_query(gene, disease_ctx, protein_map.get(gene.upper(), ""))
            res = search_literature(q, cache_dir, max_results=2)
            bio_queries.append({"label": f"Target {gene} ({item.get('uniprot_id', '')})", **res})
    elif step_code == "1.5":
        top_pw = (metrics.get("enrichment_stats") or {}).get("top_5_go_bp_detailed") or []
        pw_name = ""
        for p in top_pw:
            nm = str(p.get("term_name") or "").strip()
            if "extracellular matrix" in nm.lower():
                pw_name = nm
                break
        if not pw_name and top_pw:
            pw_name = str(top_pw[0].get("term_name") or "").strip()
        if pw_name:
            res_pw = search_literature(f'"{pw_name}" AND "{disease_ctx}"', cache_dir, max_results=2)
            bio_queries.append({"label": f"Enriched pathway: {pw_name}", **res_pw})
        res_sen = search_literature(
            f'"cellular senescence" AND "extracellular matrix" AND "{disease_ctx}"',
            cache_dir,
            max_results=2,
        )
        bio_queries.append({"label": f"Senescence & ECM remodeling in {disease_ctx}", **res_sen})
    elif is_stage2:
        for lbl, q in _build_stage2_queries(step_code, metrics, disease_ctx):
            res = search_literature(q, cache_dir, max_results=2)
            bio_queries.append({"label": lbl, **res})

    if step_code == "0.0":
        step_ds_pubs = dataset_pubs
    elif not is_stage2:
        step_ds_pubs = dataset_pubs[:1]
    else:
        step_ds_pubs = dataset_pubs[:1] if step_code == "2.1a" else []

    unique_pmids: List[str] = []
    seen_p = set()
    for p in step_ds_pubs + method_citations:
        pid = str(p.get("pmid") or "").strip()
        if pid and pid not in seen_p:
            seen_p.add(pid)
            unique_pmids.append(pid)
    for bq in bio_queries:
        for art in bq.get("articles") or []:
            pid = str(art.get("pmid") or "").strip()
            if pid and pid not in seen_p:
                seen_p.add(pid)
                unique_pmids.append(pid)

    metrics["literature_citations"] = {
        "dataset_accession": gse,
        "disease_context": disease_ctx,
        "dataset_publications": step_ds_pubs,
        "method_citations": method_citations,
        "biological_queries": bio_queries,
        "unique_pmids": unique_pmids,
        "citation_count": len(unique_pmids),
    }
    return metrics


def format_literature_markdown_block(metrics: Dict[str, Any]) -> str:
    lit = metrics.get("literature_citations") or {}
    lines: List[str] = []

    for pub in lit.get("dataset_publications") or []:
        lines.append(
            f"  - **Dataset Publication (`PMID:{pub['pmid']}`):** {pub['title']} "
            f"(*{pub['journal']}*, {pub['year']})."
        )

    for pub in lit.get("method_citations") or []:
        lines.append(
            f"  - **Methodological Reference (`PMID:{pub['pmid']}`):** {pub['title']} "
            f"(*{pub['journal']}*, {pub['year']})."
        )

    for bq in lit.get("biological_queries") or []:
        hits = int(bq.get("hit_count") or 0)
        arts = bq.get("articles") or []
        label = bq.get("label") or bq.get("query") or "Query"
        if hits == 0 or not arts:
            lines.append(f"  - **{label}:** `0 hits` returned (`{bq.get('source', 'API')}`).")
        else:
            top_refs = "; ".join(
                f"`PMID:{a['pmid']}` (*{a['journal']}*, {a['year']})" if a.get("journal") else f"`PMID:{a['pmid']}`"
                for a in arts[:2]
            )
            lines.append(f"  - **{label}:** `{hits:,}` total hits via {bq.get('source')} (e.g., {top_refs}).")

    if not lines:
        return "  - No external literature citations attached (`0` verified PMIDs)."
    return "\n".join(lines)


def update_summary_with_literature(summary_path: Path, metrics: Dict[str, Any]) -> None:
    """
    Inject/refresh verified literature grounding inside the 3-section manuscript summary.md
    idempotently for both Stage 1 and Stage 2 summaries.
    """
    if not summary_path.exists():
        return
    raw = summary_path.read_text(encoding="utf-8")

    # Remove any previously injected literature block or provenance line for clean idempotency
    raw = re.sub(
        r"\n- \*\*Verified Literature Grounding \(NCBI / Europe PMC\):\*\*\n(?:  - .*\n?)*",
        "\n",
        raw,
    )
    raw = re.sub(r"\n- \*\*Literature Verification Provenance:\*\*.*", "", raw)

    lit_block = "- **Verified Literature Grounding (NCBI / Europe PMC):**\n" + format_literature_markdown_block(metrics)

    # Inject before QC Assessment section (supports Stage 1 and Stage 2 heading styles)
    qc_match = re.search(r"\n(## (?:\d+\.\s*)?QC Assessment & Transparency Notes)", raw)
    if qc_match:
        idx = qc_match.start()
        updated = raw[:idx].rstrip() + "\n" + lit_block + "\n" + raw[idx:]
    else:
        out_match = re.search(r"\n(###? Output Files)", raw)
        if out_match:
            idx = out_match.start()
            updated = raw[:idx].rstrip() + "\n\n" + lit_block + "\n" + raw[idx:]
        else:
            updated = raw.rstrip() + "\n\n" + lit_block + "\n"

    lit = metrics.get("literature_citations") or {}
    prov_line = (
        f"- **Literature Verification Provenance:** `{lit.get('citation_count', 0)}` unique live-verified "
        f"PMID(s) recorded from NCBI E-utilities / Europe PMC (cached in `cache/literature/`)."
    )
    out_match2 = re.search(r"\n(###? Output Files)", updated)
    if out_match2:
        idx2 = out_match2.start()
        updated = updated[:idx2].rstrip() + "\n" + prov_line + "\n" + updated[idx2:]
    else:
        updated = updated.rstrip() + "\n" + prov_line + "\n"

    summary_path.write_text(updated, encoding="utf-8")


def _natural_sort_key(path: Path) -> List[Any]:
    parts = re.split(r"(\d+)", path.stem.lower())
    return [int(p) if p.isdigit() else p for p in parts]


def enrich_run(run_dir: Path, stage: str = "stage1") -> Dict[str, Any]:
    """Enrich Stage 1, Stage 2, or all metrics JSON + summary.md files under <run_dir>/metrics/."""
    metrics_dir = run_dir / "metrics"
    if not metrics_dir.exists():
        raise FileNotFoundError(f"Metrics directory not found: {metrics_dir}")

    metric_files: List[Path] = []
    if stage in ("stage1", "all"):
        metric_files.extend(
            sorted(
                list(metrics_dir.glob("step0_*_metrics.json")) + list(metrics_dir.glob("step1_*_metrics.json")),
                key=_natural_sort_key,
            )
        )
    if stage in ("stage2", "all"):
        metric_files.extend(sorted(metrics_dir.glob("step2_*_metrics.json"), key=_natural_sort_key))

    if not metric_files:
        raise FileNotFoundError(f"No metrics JSON files found for stage='{stage}' in {metrics_dir}")

    summary_info: List[Dict[str, Any]] = []
    stage1_pmids: set[str] = set()
    stage2_pmids: set[str] = set()

    for mf in metric_files:
        data = json.loads(mf.read_text(encoding="utf-8"))
        scode = _step_code(data.get("step", ""))
        data = attach_step_grounding(scode, data, run_dir)
        mf.write_text(json.dumps(data, indent=2), encoding="utf-8")

        sum_path = metrics_dir / mf.name.replace("_metrics.json", "_summary.md")
        update_summary_with_literature(sum_path, data)

        lit = data.get("literature_citations") or {}
        pmids = lit.get("unique_pmids") or []
        if scode.startswith("2."):
            stage2_pmids.update(pmids)
        else:
            stage1_pmids.update(pmids)

        summary_info.append(
            {
                "file": mf.name,
                "step": data.get("step"),
                "stage": "stage2" if scode.startswith("2.") else "stage1",
                "pmids": pmids,
                "figures_captioned": len((data.get("outputs") or {}).get("figure_captions") or {}),
                "warnings_count": len(data.get("warnings") or []),
            }
        )

    all_pmids = stage1_pmids | stage2_pmids
    return {
        "stage": stage,
        "steps_enriched": len(summary_info),
        "stage1_unique_pmids": sorted(stage1_pmids),
        "stage2_unique_pmids": sorted(stage2_pmids),
        "unique_pmids_total": sorted(all_pmids),
        "steps": summary_info,
    }


def enrich_stage1_run(run_dir: Path) -> Dict[str, Any]:
    """Backward-compatible wrapper for Stage 1 enrichment."""
    return enrich_run(run_dir, stage="stage1")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Enrich Stage 1 / Stage 2 metrics and summaries with live NCBI/Europe PMC literature grounding.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument(
        "--stage",
        choices=["stage1", "stage2", "all"],
        default="stage1",
        help="Which pipeline stage to enrich (default: stage1)",
    )
    args = parser.parse_args()

    res = enrich_run(Path(args.run_dir), stage=args.stage)
    print(
        f"[Literature Grounding] Stage={res['stage']} | Enriched {res['steps_enriched']} step(s) | "
        f"Total unique PMIDs={len(res['unique_pmids_total'])} "
        f"(Stage 1={len(res['stage1_unique_pmids'])}, Stage 2={len(res['stage2_unique_pmids'])})"
    )
    for st in res["steps"]:
        print(
            f"  - {st['file']}: PMIDs={len(st['pmids'])} ({', '.join(st['pmids'])}) | "
            f"figure_captions={st['figures_captioned']} | warnings={st['warnings_count']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
