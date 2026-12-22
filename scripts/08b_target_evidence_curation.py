#!/usr/bin/env python3
"""
Step 2.1d: UniProtKB & Live Literature Evidence Curation + Target Selection Dossier.

Bridges Step 2.1c (screened surface antigens) and Step 2.2a (IEDB epitope prediction) by:
1. Fetching real-time curated UniProtKB annotations (Function, Subcellular location, Disease,
   Tissue specificity, therapeutic/antibody-target cross-references).
2. Querying Europe PMC REST API with 3x exponential-backoff retries on HTTP 429/503 and
   automatic NCBI PubMed E-utilities fallback logged in execution_telemetry.fallbacks_used.
3. Synthesizing a structured Include / Caution / Exclude Target Selection Dossier combining:
   - Stage 1 priority_score & shrunk log2FC (when present)
   - Step 2.1a topology & ectodomain length
   - Step 2.1b Tier-1 vital-organ + Tier-2 mucosal/endocrine expression
   - Step 2.1c screening verdicts
   - Step 2.1d live-verified PMIDs (zero fabricated citations)

Outputs:
  - `tables/step2_1d_target_evidence_curation.csv`
  - `tables/step2_1d_target_selection_dossier.csv`
  - `sequences/step2_1d_curated_priority_targets.fasta`
  - `metrics/step2_1d_metrics.json`
  - `metrics/step2_1d_summary.md`
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from stage1_utils import build_execution_telemetry, utc_now_iso, write_json_atomic
from stage2_schema import attach_stage2_telemetry
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


UNIPROT_API_TMPL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
EUROPEPMC_SEARCH_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
NCBI_ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
NCBI_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
UNIPROT_ACC_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
    re.IGNORECASE,
)

SURFACE_LOCATION_KEYWORDS = (
    "cell membrane",
    "plasma membrane",
    "cell surface",
    "apical",
    "basolateral",
    "extracellular",
    "secreted",
    "cell junction",
    "tight junction",
    "gap junction",
    "synapse",
    "synaptic",
    "postsynaptic",
    "membrane",
)

THERAPEUTIC_DB_NAMES = {"DrugBank", "ChEMBL", "OpenTargets"}
SENSORY_RESTRICTED_KEYWORDS = (
    "cochlea",
    "inner ear",
    "hair cell",
    "deafness",
    "retinal",
    "photoreceptor",
    "neuromuscular",
    "ovary",
    "testis-restricted",
    "testis specific",
)
OLFACTORY_RECEPTOR_RE = re.compile(r"^OR\d+[A-Z]\d+$", re.IGNORECASE)


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.1d: UniProtKB & Literature Evidence Curation + Target Selection Dossier.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE50760_run).")
    parser.add_argument(
        "--input-csv",
        default=None,
        help="Path to Step 2.1c CSV (default: <run-dir>/tables/step2_1c_antigen_screening.csv).",
    )
    parser.add_argument(
        "--input-fasta",
        default=None,
        help="Path to Step 2.1c FASTA (default: <run-dir>/tables/step2_1c_screened_antigens.fasta).",
    )
    parser.add_argument(
        "--disease-context",
        default='"colorectal cancer" OR "senescence"',
        help='Disease/biology query clause for Europe PMC / PubMed (default: \'"colorectal cancer" OR "senescence"\').',
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=15,
        help="Cap on the number of INCLUDE targets exported to the priority FASTA "
             "(default: 15). CAUTION targets do not consume INCLUDE slots; they are "
             "exported separately unless --include-caution is set, in which case "
             "exported CAUTION targets also count toward the cap. INCLUDE-eligible "
             "targets beyond the cap become EXCLUDE with a --top-n cap reason.",
    )
    parser.add_argument(
        "--keep-all",
        action="store_true",
        default=False,
        help="Export all INCLUDE targets to the priority FASTA without the --top-n cap.",
    )
    parser.add_argument(
        "--include-caution",
        action="store_true",
        default=False,
        help="Include CAUTION targets in curated priority FASTA (default: False; written to step2_1d_caution_targets.fasta).",
    )
    parser.add_argument(
        "--max-papers",
        type=int,
        default=5,
        help="Maximum top peer-reviewed papers to retrieve per target (default: 5).",
    )
    parser.add_argument("--workers", type=int, default=4, help="Concurrent API workers (default: 4).")
    parser.add_argument("--timeout", type=int, default=30, help="HTTP timeout in seconds (default: 30).")
    return parser.parse_args(argv)


def _http_get_json(url: str, timeout: int, retries: int = 3) -> Dict[str, Any]:
    """HTTP GET JSON with 3x exponential-backoff retries on HTTP 429/503 and transient failures."""
    req = urllib.request.Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "mesv-bio-skill/2.1d (bioinformatics-evidence-curation)",
        },
    )
    last_exc: Optional[Exception] = None
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            last_exc = exc
            # Always retry HTTP 429/503 and 5xx with exponential backoff (1s, 2s, 4s)
            if exc.code in (429, 500, 502, 503, 504) and attempt < (retries - 1):
                time.sleep(1.0 * (2**attempt))
                continue
            raise
        except Exception as exc:
            last_exc = exc
            if attempt < (retries - 1):
                time.sleep(1.0 * (2**attempt))
                continue
            raise
    assert last_exc is not None
    raise last_exc


def load_fasta_records(fasta_path: Path) -> Tuple[Dict[str, Tuple[str, str]], Dict[str, List[Tuple[str, str]]]]:
    """
    Loads FASTA keyed both by primary record token (segment_id or accession)
    and grouped by UniProt accession across header tokens.
    """
    by_token: Dict[str, Tuple[str, str]] = {}
    by_acc: Dict[str, List[Tuple[str, str]]] = {}
    if not fasta_path.exists():
        return by_token, by_acc
    cur_h: Optional[str] = None
    cur_s: List[str] = []

    def _flush() -> None:
        if cur_h is None:
            return
        seq = re.sub(r"\s+", "", "".join(cur_s)).upper()
        if not seq:
            return
        tokens = [p.strip() for p in cur_h.split("|") if p.strip()]
        first_tok = tokens[0] if tokens else cur_h.split()[0]
        by_token[first_tok] = (cur_h, seq)
        matched_acc = ""
        for tok in tokens:
            if UNIPROT_ACC_RE.match(tok):
                matched_acc = tok.upper()
                break
        if matched_acc:
            by_acc.setdefault(matched_acc, []).append((cur_h, seq))

    for line in fasta_path.read_text(encoding="utf-8-sig").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            _flush()
            cur_h = s[1:]
            cur_s = []
        else:
            cur_s.append(s)
    _flush()
    return by_token, by_acc


def fetch_uniprot_evidence(
    accession: str,
    cache_dir: Path,
    timeout: int,
) -> Tuple[Dict[str, Any], Optional[str]]:
    """Fetches and caches UniProtKB curated annotations for a protein accession."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / f"{accession}.json"
    raw_json: Optional[Dict[str, Any]] = None
    warn: Optional[str] = None

    if cache_file.exists():
        try:
            raw_json = json.loads(cache_file.read_text(encoding="utf-8"))
        except Exception:
            raw_json = None

    if raw_json is None:
        url = UNIPROT_API_TMPL.format(accession=urllib.parse.quote(accession))
        try:
            raw_json = _http_get_json(url, timeout=timeout, retries=3)
            cache_file.write_text(json.dumps(raw_json, indent=2), encoding="utf-8")
        except Exception as exc:
            warn = f"UniProtKB query failed for {accession}: {exc}"
            return {
                "function": "",
                "subcellular_location": "",
                "verified_surface_location": False,
                "disease": "",
                "tissue_specificity": "",
                "therapeutic_annotations": "",
                "therapeutic_count": 0,
            }, warn

    funcs: List[str] = []
    sublocs: List[str] = []
    diseases: List[str] = []
    tissues: List[str] = []
    pharma_notes: List[str] = []

    for cmt in raw_json.get("comments", []) or []:
        ctype = str(cmt.get("commentType", "")).upper()
        if ctype == "FUNCTION":
            for t in cmt.get("texts", []) or []:
                if t.get("value"):
                    funcs.append(str(t["value"]).strip())
        elif ctype == "SUBCELLULAR LOCATION":
            for sl in cmt.get("subcellularLocations", []) or []:
                loc_val = (sl.get("location") or {}).get("value")
                if loc_val:
                    sublocs.append(str(loc_val).strip())
            note = cmt.get("note") or {}
            for t in note.get("texts", []) or []:
                if t.get("value"):
                    sublocs.append(str(t["value"]).strip())
        elif ctype == "DISEASE":
            d_obj = cmt.get("disease") or {}
            d_id = d_obj.get("diseaseId") or ""
            d_desc = d_obj.get("description") or ""
            if d_id or d_desc:
                diseases.append(f"{d_id}: {d_desc}".strip(": "))
            note = cmt.get("note") or {}
            for t in note.get("texts", []) or []:
                if t.get("value"):
                    diseases.append(str(t["value"]).strip())
        elif ctype == "TISSUE SPECIFICITY":
            for t in cmt.get("texts", []) or []:
                if t.get("value"):
                    tissues.append(str(t["value"]).strip())
        elif ctype == "PHARMACEUTICAL":
            for t in cmt.get("texts", []) or []:
                if t.get("value"):
                    pharma_notes.append(str(t["value"]).strip())

    sublocs_uniq = list(dict.fromkeys(sublocs))
    subloc_str = "; ".join(sublocs_uniq)
    subloc_low = subloc_str.lower()
    verified_surface = any(kw in subloc_low for kw in SURFACE_LOCATION_KEYWORDS)

    xref_hits: Dict[str, int] = {}
    for xref in raw_json.get("uniProtKBCrossReferences", []) or raw_json.get("uniProtkbCrossReferences", []) or []:
        db = str(xref.get("database", ""))
        if db in THERAPEUTIC_DB_NAMES:
            xref_hits[db] = xref_hits.get(db, 0) + 1

    therap_parts: List[str] = []
    if pharma_notes:
        therap_parts.append("Pharmaceutical: " + "; ".join(pharma_notes))
    if xref_hits:
        therap_parts.append(
            "DB xrefs: " + ", ".join(f"{db}({cnt})" for db, cnt in sorted(xref_hits.items()))
        )

    return {
        "function": " ".join(funcs)[:500],
        "subcellular_location": subloc_str[:400],
        "verified_surface_location": verified_surface,
        "disease": "; ".join(list(dict.fromkeys(diseases)))[:400],
        "tissue_specificity": " ".join(tissues)[:350],
        "therapeutic_annotations": " | ".join(therap_parts),
        "therapeutic_count": sum(xref_hits.values()) + len(pharma_notes),
    }, warn


def fetch_ncbi_pubmed_fallback(
    gene: str,
    accession: str,
    disease_context: str,
    max_papers: int,
    timeout: int,
) -> Dict[str, Any]:
    """Automatic NCBI PubMed E-utilities fallback when Europe PMC returns 429/503 or fails."""
    gene_term = f'("{gene}"[Title/Abstract] OR "{accession}"[Title/Abstract])' if (gene and gene != accession) else f'"{accession}"[Title/Abstract]'
    ctx_terms = re.sub(r'"([^"]+)"', r'"\1"[Title/Abstract]', disease_context)
    query_str = f"{gene_term} AND ({ctx_terms})"
    esearch_params = urllib.parse.urlencode(
        {
            "db": "pubmed",
            "term": query_str,
            "retmax": str(max_papers),
            "retmode": "json",
            "sort": "relevance",
        }
    )
    esearch_data = _http_get_json(f"{NCBI_ESEARCH_URL}?{esearch_params}", timeout=timeout, retries=2)
    esr = esearch_data.get("esearchresult") or {}
    id_list = [str(x).strip() for x in (esr.get("idlist") or []) if str(x).strip()]
    hit_count = int(esr.get("count") or len(id_list) or 0)
    papers: List[Dict[str, str]] = []
    if id_list:
        esum_params = urllib.parse.urlencode(
            {"db": "pubmed", "id": ",".join(id_list[:max_papers]), "retmode": "json"}
        )
        esum_data = _http_get_json(f"{NCBI_ESUMMARY_URL}?{esum_params}", timeout=timeout, retries=2)
        res_block = esum_data.get("result") or {}
        for pid in id_list[:max_papers]:
            item = res_block.get(pid)
            if not isinstance(item, dict):
                continue
            pubdate = str(item.get("pubdate") or "")
            ym = re.search(r"\b(19|20)\d{2}\b", pubdate)
            year = ym.group(0) if ym else pubdate[:4]
            papers.append(
                {
                    "pmid": pid,
                    "title": re.sub(r"\s+", " ", str(item.get("title") or "").strip()).rstrip("."),
                    "journal": str(item.get("source") or item.get("fulljournalname") or "").strip(),
                    "year": year,
                }
            )
    return {"hit_count": hit_count, "papers": papers, "query": query_str, "source": "ncbi_pubmed_fallback"}


def fetch_europepmc_literature(
    gene: str,
    accession: str,
    disease_context: str,
    max_papers: int,
    cache_dir: Path,
    timeout: int,
) -> Tuple[Dict[str, Any], Optional[str], bool]:
    """
    Queries Europe PMC REST API (with 3x exponential backoff on 429/503) and falls back
    to NCBI PubMed E-utilities on failure. Returns (payload, warning, used_pubmed_fallback).
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    ctx_hash = hashlib.md5(f"{disease_context}|{max_papers}".encode("utf-8")).hexdigest()[:10]
    safe_gene = re.sub(r"[^A-Za-z0-9_.-]", "_", gene or accession)
    cache_file = cache_dir / f"{safe_gene}_{accession}_{ctx_hash}.json"

    raw_json: Optional[Dict[str, Any]] = None
    warn: Optional[str] = None
    used_fallback = False

    if cache_file.exists():
        try:
            cached = json.loads(cache_file.read_text(encoding="utf-8"))
            if isinstance(cached, dict) and cached.get("source") == "ncbi_pubmed_fallback":
                return cached, None, True
            raw_json = cached
        except Exception:
            raw_json = None

    if gene and gene != accession:
        gene_clause = f'(TITLE:"{gene}" OR ABSTRACT:"{gene}" OR TITLE:"{accession}" OR ABSTRACT:"{accession}")'
    else:
        gene_clause = f'(TITLE:"{accession}" OR ABSTRACT:"{accession}")'
    ctx_clause = f"(TITLE:({disease_context}) OR ABSTRACT:({disease_context}))"
    query_str = f"{gene_clause} AND {ctx_clause} AND (SRC:MED OR SRC:PMC)"

    if raw_json is None:
        params = urllib.parse.urlencode(
            {
                "query": query_str,
                "format": "json",
                "resultType": "lite",
                "pageSize": str(max_papers),
                "sort": "CITED desc",
            }
        )
        url = f"{EUROPEPMC_SEARCH_URL}?{params}"
        try:
            raw_json = _http_get_json(url, timeout=timeout, retries=3)
            cache_file.write_text(json.dumps(raw_json, indent=2), encoding="utf-8")
        except Exception as epmc_exc:
            # Automatic NCBI PubMed E-utilities fallback
            try:
                fb_payload = fetch_ncbi_pubmed_fallback(gene, accession, disease_context, max_papers, timeout)
                used_fallback = True
                cache_file.write_text(json.dumps(fb_payload, indent=2), encoding="utf-8")
                warn = (
                    f"Europe PMC failed for {gene} ({accession}) ({epmc_exc}); "
                    f"recovered {fb_payload['hit_count']} hit(s) via NCBI PubMed fallback."
                )
                return fb_payload, warn, used_fallback
            except Exception as pm_exc:
                warn = f"Europe PMC failed ({epmc_exc}) and NCBI PubMed fallback failed ({pm_exc}) for {gene} ({accession})."
                return {"hit_count": 0, "papers": [], "query": query_str, "source": "failed"}, warn, False

    hit_count = int(raw_json.get("hitCount", 0) or 0)
    results = (raw_json.get("resultList") or {}).get("result", []) or []
    papers: List[Dict[str, str]] = []
    for item in results[:max_papers]:
        pmid = str(item.get("pmid") or item.get("pmcid") or item.get("id") or "").strip()
        title = re.sub(r"\s+", " ", str(item.get("title", "")).strip()).rstrip(".")
        journal = str(
            item.get("journalTitle")
            or ((item.get("journalInfo") or {}).get("journal") or {}).get("title")
            or ""
        ).strip()
        year = str(item.get("pubYear") or "").strip()
        papers.append(
            {
                "pmid": pmid,
                "title": title,
                "journal": journal,
                "year": year,
            }
        )

    return {"hit_count": hit_count, "papers": papers, "query": query_str, "source": "europepmc"}, warn, used_fallback


def classify_evidence_tier(
    verified_surface: bool,
    lit_hits: int,
    glyc_shield: bool,
) -> Tuple[str, int]:
    """3-tier evidence classification for surface target prioritization."""
    if verified_surface and lit_hits >= 5 and not glyc_shield:
        return "Tier_1_High_Confidence", 1
    if lit_hits >= 1:
        return "Tier_2_Moderate_Emerging", 2
    return "Tier_3_Limited_Evidence", 3


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def _load_stage1_context(run_dir: Path) -> Dict[str, Dict[str, Any]]:
    ctx: Dict[str, Dict[str, Any]] = {}
    p = run_dir / "tables" / "step1_4_prioritized_surface_targets.csv"
    if not p.exists():
        return ctx
    with p.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            acc = str(row.get("uniprot_id") or "").strip().upper()
            gene = str(row.get("gene_symbol") or "").strip().upper()
            rec = {
                "stage1_priority_score": row.get("priority_score") or "",
                "stage1_log2fc": row.get("log2FoldChange_shrunk") or row.get("log2FoldChange") or "",
                "stage1_surface_tier": row.get("surface_tier") or "",
                "stage1_surface_class": row.get("surface_class") or "",
            }
            if acc:
                ctx[acc] = rec
            if gene and gene not in ctx:
                ctx[gene] = rec
    return ctx


def _load_step2_1b_context(run_dir: Path) -> Dict[str, Dict[str, str]]:
    ctx: Dict[str, Dict[str, str]] = {}
    p = run_dir / "tables" / "step2_1b_vital_tissue_safety.csv"
    if not p.exists():
        return ctx
    with p.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            acc = str(row.get("uniprot_id") or "").strip().upper()
            gene = str(row.get("parent_gene") or row.get("gene") or "").strip().upper()
            rec = {
                "safety_tier": str(row.get("safety_tier") or ""),
                "max_vital_ntpm": str(row.get("max_vital_ntpm") or ""),
                "highest_vital_organ": str(row.get("highest_vital_organ") or ""),
                "tier2_max_ntpm": str(row.get("tier2_max_ntpm") or ""),
                "tier2_max_organ": str(row.get("tier2_max_organ") or ""),
                "immune_expression_flag": str(row.get("immune_expression_flag") or ""),
                "step2_1b_status": str(row.get("status") or ""),
                "step2_1b_reason": str(row.get("reason") or ""),
            }
            if acc:
                ctx[acc] = rec
            if gene and gene not in ctx:
                ctx[gene] = rec
    return ctx


def _build_rationale_and_decision(
    *,
    gene: str,
    acc: str,
    in_selected_pool: bool,
    screen_status: str,
    screen_reason: str,
    evidence_tier: str,
    lit_hits: int,
    papers: Sequence[Dict[str, str]],
    ag_score: float,
    ecto_len: int,
    glyc_flag: bool,
    s1_info: Dict[str, Any],
    s2b_info: Dict[str, str],
    tissue_specificity: str = "",
    disease_text: str = "",
) -> Tuple[str, str]:
    pmid_refs = [f"PMID:{p['pmid']}" for p in papers if p.get("pmid")]
    pmid_note = ", ".join(pmid_refs[:3]) if pmid_refs else "no verified PMIDs"

    s1_parts: List[str] = []
    if s1_info.get("stage1_surface_tier"):
        s1_parts.append(str(s1_info["stage1_surface_tier"]))
    if s1_info.get("stage1_log2fc"):
        try:
            s1_parts.append(f"log2FC={float(s1_info['stage1_log2fc']):.2f}")
        except ValueError:
            pass
    if s1_info.get("stage1_priority_score"):
        try:
            s1_parts.append(f"S1_score={float(s1_info['stage1_priority_score']):.3f}")
        except ValueError:
            pass
    s1_txt = "; ".join(s1_parts) if s1_parts else "Direct FASTA / Stage 2 input"

    safety_tier = s2b_info.get("safety_tier") or "UNKNOWN"
    vital_ntpm = s2b_info.get("max_vital_ntpm") or "NA"
    t2_org = s2b_info.get("tier2_max_organ") or ""
    t2_ntpm = s2b_info.get("tier2_max_ntpm") or ""
    mucosal_note = f"; Tier-2 {t2_org}={t2_ntpm} nTPM" if t2_org and t2_ntpm else ""

    if screen_status != "PASS":
        reason_detail = screen_reason or "Failed Step 2.1b/2.1c screening"
        return (
            "EXCLUDE",
            f"Excluded at Step 2.1c/2.1b ({reason_detail}). Stage 1: {s1_txt}. Lit ({lit_hits} hits: {pmid_note}).",
        )

    caution_flags: List[str] = []
    # Fail closed (B-04): missing Step 2.1b context or an unevaluated/
    # unverified safety tier must never reach INCLUDE on literature alone.
    if safety_tier in {"UNKNOWN", "NOT_EVALUATED", "UNVERIFIED", "UNVERIFIED_ABSENT", "UNSAFE", ""}:
        caution_flags.append(
            f"vital-tissue safety {safety_tier or 'UNKNOWN'} (Step 2.1b context missing or not evaluated)"
        )
    elif s2b_info.get("step2_1b_status") and s2b_info.get("step2_1b_status") != "PASS":
        caution_flags.append(
            f"Step 2.1b status {s2b_info.get('step2_1b_status')} ({safety_tier})"
        )
    if safety_tier in {"HIGH_MUCOSAL_RISK_CAUTION", "CAUTION_MUCOSAL_OFFTARGET", "OTHER_SOMATIC_TISSUE_CAUTION", "SAFE_WITH_HIGH_IMMUNE_CAUTION", "CAUTION"}:
        caution_flags.append(f"{safety_tier} (Tier-1={vital_ntpm} nTPM{mucosal_note})")
    if glyc_flag:
        caution_flags.append("high N-glycosylation shielding")
    if s2b_info.get("immune_expression_flag") == "HIGH_IMMUNE":
        caution_flags.append("high healthy immune expression")
    if lit_hits == 0:
        caution_flags.append("0 disease-context literature hits")
    bio_guard_txt = f"{tissue_specificity} {disease_text}".lower()
    matched_sensory = [kw for kw in SENSORY_RESTRICTED_KEYWORDS if kw in bio_guard_txt]
    if matched_sensory:
        caution_flags.append(f"sensory/restricted-organ association ({', '.join(matched_sensory[:3])})")
    if OLFACTORY_RECEPTOR_RE.match(gene or ""):
        caution_flags.append("CAUTION_OLFACTORY_GPCR (olfactory receptor family)")

    if not in_selected_pool:
        return (
            "EXCLUDE",
            f"Excluded by --top-n priority cap (passed 2.1c KT={ag_score:.3f}, ecto={ecto_len} aa, {evidence_tier}, lit={lit_hits}: {pmid_note}). Stage 1: {s1_txt}.",
        )

    if caution_flags:
        return (
            "CAUTION",
            f"Recommended with CAUTION ({'; '.join(caution_flags)}). Stage 1: {s1_txt}; "
            f"2.1a={ecto_len} aa; 2.1c=PASS (score={ag_score:.3f}); {evidence_tier} ({lit_hits} hits: {pmid_note}).",
        )

    return (
        "INCLUDE",
        f"Recommended INCLUDE: Stage 1 ({s1_txt}); 2.1a={ecto_len} aa; "
        f"2.1b={safety_tier} (vital max={vital_ntpm} nTPM{mucosal_note}); "
        f"2.1c=PASS (score={ag_score:.3f}); {evidence_tier} ({lit_hits} hits: {pmid_note}).",
    )


def main(argv: Optional[Sequence[str]] = None) -> int:
    start_time = time.perf_counter()
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    args = parse_args(argv)
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    metrics_dir = run_dir / "metrics"
    cache_uniprot = run_dir / "cache" / "uniprot_evidence"
    cache_epmc = run_dir / "cache" / "europepmc"
    for d in (tables_dir, seqs_dir, metrics_dir, cache_uniprot, cache_epmc):
        d.mkdir(parents=True, exist_ok=True)

    in_csv = Path(args.input_csv) if args.input_csv else (tables_dir / "step2_1c_antigen_screening.csv")
    in_fasta = Path(args.input_fasta) if args.input_fasta else (tables_dir / "step2_1c_screened_antigens.fasta")
    if not in_csv.exists():
        raise FileNotFoundError(f"Step 2.1c screening CSV not found: {in_csv}")
    if not in_fasta.exists():
        raise FileNotFoundError(f"Step 2.1c screened FASTA not found: {in_fasta}")

    fasta_by_tok, fasta_by_acc = load_fasta_records(in_fasta)
    stage1_ctx = _load_stage1_context(run_dir)
    step2b_ctx = _load_step2_1b_context(run_dir)

    all_rows_21c: List[Dict[str, str]] = []
    passing_rows: List[Dict[str, str]] = []
    excluded_21c_rows: List[Dict[str, str]] = []
    with in_csv.open("r", encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            all_rows_21c.append(row)
            if str(row.get("status", "")).strip().upper() == "PASS":
                passing_rows.append(row)
            else:
                excluded_21c_rows.append(row)

    if not passing_rows:
        raise RuntimeError(f"No passing targets (status=PASS) found in {in_csv}.")

    # Group passing multi-segment rows by parent (uniprot_id) so 1 protein isn't penalized/duplicated in PMID curation
    grouped_passing: Dict[str, Dict[str, Any]] = {}
    for row in passing_rows:
        acc = str(row["uniprot_id"]).strip()
        if acc not in grouped_passing:
            grouped_passing[acc] = {"row": row, "segment_ids": [], "max_ecto_len": 0}
        seg_id = str(row.get("segment_id") or "").strip()
        if seg_id:
            grouped_passing[acc]["segment_ids"].append(seg_id)
        el = int(float(row.get("ectodomain_len", 0) or 0))
        grouped_passing[acc]["max_ecto_len"] = max(grouped_passing[acc]["max_ecto_len"], el)

    warnings: List[str] = []
    fallbacks_used: List[str] = []

    def _process_target(item: Dict[str, Any], is_passing: bool) -> Tuple[Dict[str, Any], List[Dict[str, str]], List[str], bool]:
        row = item["row"]
        acc = str(row["uniprot_id"]).strip()
        gene = str(row.get("parent_gene") or row.get("gene") or "").strip() or acc
        ensg = str(row.get("ensembl_gene_id", "")).strip()
        ecto_len = int(item.get("max_ecto_len") or float(row.get("ectodomain_len", 0) or 0))
        ag_score = float(row.get("antigenicity_score", 0.0) or 0.0)
        glyc_flag = str(row.get("glyc_shield_flag", "False")).strip().lower() == "true"

        local_warns: List[str] = []
        up_data, w_up = fetch_uniprot_evidence(acc, cache_uniprot, args.timeout)
        if w_up:
            local_warns.append(w_up)

        ep_data, w_ep, used_fb = fetch_europepmc_literature(
            gene=gene,
            accession=acc,
            disease_context=args.disease_context,
            max_papers=args.max_papers,
            cache_dir=cache_epmc,
            timeout=args.timeout,
        )
        if w_ep:
            local_warns.append(w_ep)

        lit_hits = int(ep_data["hit_count"])
        papers = ep_data["papers"]
        tier, tier_rank = classify_evidence_tier(
            verified_surface=bool(up_data["verified_surface_location"]),
            lit_hits=lit_hits,
            glyc_shield=glyc_flag,
        )

        pmids_str = "; ".join(p["pmid"] for p in papers if p["pmid"])
        titles_str = " | ".join(
            f"[{p['pmid']}, {p['year']}] {p['title']} ({p['journal']})"
            for p in papers
        )

        curated = {
            "uniprot_id": acc,
            "gene": gene,
            "ensembl_gene_id": ensg,
            "segment_ids": ";".join(item.get("segment_ids", [])) or acc,
            "ectodomain_len": ecto_len,
            "antigenicity_score": round(ag_score, 4),
            "glyc_shield_flag": glyc_flag,
            "verified_surface_location": bool(up_data["verified_surface_location"]),
            "uniprot_subcellular_location": up_data["subcellular_location"],
            "uniprot_function": up_data["function"],
            "uniprot_disease": up_data["disease"],
            "uniprot_tissue_specificity": up_data["tissue_specificity"],
            "therapeutic_annotations": up_data["therapeutic_annotations"],
            "therapeutic_xref_count": int(up_data["therapeutic_count"]),
            "literature_hit_count": lit_hits,
            "literature_source": str(ep_data.get("source") or "europepmc"),
            "top_pmids": pmids_str,
            "top_paper_summaries": titles_str,
            "evidence_tier": tier,
            "step2_1c_status": "PASS" if is_passing else str(row.get("status") or "FAIL"),
            "step2_1c_reason": str(row.get("reason") or ""),
            "_tier_rank": tier_rank,
        }
        return curated, papers, local_warns, used_fb

    curated_results: List[Tuple[Dict[str, Any], List[Dict[str, str]]]] = []
    with ThreadPoolExecutor(max_workers=max(1, args.workers)) as pool:
        futs = [pool.submit(_process_target, item, True) for item in grouped_passing.values()]
        for fut in as_completed(futs):
            curated, papers, lwarns, used_fb = fut.result()
            curated_results.append((curated, papers))
            warnings.extend(lwarns)
            if used_fb and "ncbi_pubmed_fallback" not in fallbacks_used:
                fallbacks_used.append("ncbi_pubmed_fallback")

    curated_results.sort(
        key=lambda item: (
            item[0]["_tier_rank"],
            -item[0]["literature_hit_count"],
            -item[0]["antigenicity_score"],
            item[0]["gene"],
            item[0]["uniprot_id"],
        )
    )

    n_total = len(curated_results)
    # B-11: --top-n caps INCLUDE export to the priority FASTA. It is not a
    # pre-decision pool size: a CAUTION target ranked first must not consume
    # a slot and silently shrink the exported panel, and INCLUDE-eligible
    # targets beyond the cap are EXCLUDE with an explicit cap reason.
    export_cap = n_total if args.keep_all else max(1, args.top_n)

    csv_rows: List[Dict[str, Any]] = []
    dossier_rows: List[Dict[str, Any]] = []
    recommended_targets: List[Dict[str, Any]] = []
    excluded_or_cautioned_targets: List[Dict[str, Any]] = []
    pre_gate_excluded_targets: List[Dict[str, Any]] = []
    fasta_blocks: List[str] = []
    caution_fasta_blocks: List[str] = []
    exported_targets_count = 0
    caution_exported_targets_count = 0
    export_slots_used = 0
    dossier_items: List[Tuple[Dict[str, Any], List[Dict[str, str]]]] = []

    for rank_idx, (rec, papers) in enumerate(curated_results, start=1):
        acc = rec["uniprot_id"]
        gene = rec["gene"]
        s1_info = stage1_ctx.get(acc.upper()) or stage1_ctx.get(gene.upper()) or {}
        s2b_info = step2b_ctx.get(acc.upper()) or step2b_ctx.get(gene.upper()) or {}
        # Decision first (INCLUDE vs CAUTION from evidence/safety flags),
        # independent of rank; the --top-n cap is applied to export below.
        decision, rationale = _build_rationale_and_decision(
            gene=gene,
            acc=acc,
            in_selected_pool=True,
            screen_status="PASS",
            screen_reason="",
            evidence_tier=rec["evidence_tier"],
            lit_hits=rec["literature_hit_count"],
            papers=papers,
            ag_score=rec["antigenicity_score"],
            ecto_len=rec["ectodomain_len"],
            glyc_flag=rec["glyc_shield_flag"],
            s1_info=s1_info,
            s2b_info=s2b_info,
            tissue_specificity=rec["uniprot_tissue_specificity"],
            disease_text=rec["uniprot_disease"],
        )
        export_eligible = decision == "INCLUDE" or (decision == "CAUTION" and args.include_caution)
        is_exported = export_eligible and export_slots_used < export_cap
        if is_exported:
            export_slots_used += 1
        elif decision == "INCLUDE":
            # INCLUDE-eligible but beyond the --top-n export cap.
            decision, rationale = _build_rationale_and_decision(
                gene=gene, acc=acc, in_selected_pool=False, screen_status="PASS",
                screen_reason="", evidence_tier=rec["evidence_tier"],
                lit_hits=rec["literature_hit_count"], papers=papers,
                ag_score=rec["antigenicity_score"], ecto_len=rec["ectodomain_len"],
                glyc_flag=rec["glyc_shield_flag"], s1_info=s1_info, s2b_info=s2b_info,
                tissue_specificity=rec["uniprot_tissue_specificity"],
                disease_text=rec["uniprot_disease"],
            )
        elif decision == "CAUTION" and args.include_caution:
            rationale += " Not exported to priority FASTA: --top-n export cap reached."

        out_row = {
            "rank": rank_idx,
            **{k: v for k, v in rec.items() if k != "_tier_rank"},
            "priority_selected": is_exported,
            "dossier_decision": decision,
            "dossier_rationale": rationale,
        }
        csv_rows.append(out_row)
        dossier_rows.append({
            "rank": rank_idx,
            "gene": gene,
            "uniprot_id": acc,
            "dossier_decision": decision,
            "stage1_surface_tier": s1_info.get("stage1_surface_tier", ""),
            "stage1_log2fc": s1_info.get("stage1_log2fc", ""),
            "stage1_priority_score": s1_info.get("stage1_priority_score", ""),
            "ectodomain_len": rec["ectodomain_len"],
            "safety_tier": s2b_info.get("safety_tier", ""),
            "max_vital_ntpm": s2b_info.get("max_vital_ntpm", ""),
            "tier2_max_organ": s2b_info.get("tier2_max_organ", ""),
            "tier2_max_ntpm": s2b_info.get("tier2_max_ntpm", ""),
            "step2_1c_status": "PASS",
            "antigenicity_score": rec["antigenicity_score"],
            "evidence_tier": rec["evidence_tier"],
            "literature_hit_count": rec["literature_hit_count"],
            "top_pmids": rec["top_pmids"],
            "selection_rationale": rationale,
        })

        if decision == "INCLUDE":
            recommended_targets.append({
                "rank": rank_idx, "gene": gene, "uniprot_id": acc,
                "decision": decision, "evidence_tier": rec["evidence_tier"],
                "literature_hit_count": rec["literature_hit_count"],
                "verified_pmids": [pp["pmid"] for pp in papers if pp.get("pmid")],
                "selection_rationale": rationale,
            })
        else:
            excluded_or_cautioned_targets.append({
                "gene": gene, "uniprot_id": acc, "decision": decision,
                "verified_pmids": [pp["pmid"] for pp in papers if pp.get("pmid")],
                "reason": rationale,
            })

        if is_exported or decision == "CAUTION":
            seg_records: List[Tuple[str, str]] = []
            for seg_tok in rec["segment_ids"].split(";"):
                st = seg_tok.strip()
                if st in fasta_by_tok:
                    seg_records.append(fasta_by_tok[st])
            if not seg_records and acc.upper() in fasta_by_acc:
                seg_records = list(fasta_by_acc[acc.upper()])
            if not seg_records and acc in fasta_by_tok:
                seg_records = [fasta_by_tok[acc]]
            if seg_records:
                target_blocks = fasta_blocks if is_exported else caution_fasta_blocks
                if is_exported:
                    exported_targets_count += 1
                    dossier_items.append((out_row, papers))
                else:
                    caution_exported_targets_count += 1
                for orig_h, seq in seg_records:
                    wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
                    target_blocks.append(
                        f">{orig_h}|tier={rec['evidence_tier']}|lit_hits={rec['literature_hit_count']}|decision={decision}\n{wrapped}"
                    )
            elif is_exported:
                warnings.append(f"Sequence for {acc} ({gene}) missing from {in_fasta.name}.")

    # Also append excluded candidates from Step 2.1c CSV (and Step 2.1b failures not reaching 2.1c)
    seen_dossier_accs = {r["uniprot_id"].upper() for r in dossier_rows}
    for erow in excluded_21c_rows:
        acc = str(erow.get("uniprot_id") or "").strip()
        if not acc or acc.upper() in seen_dossier_accs:
            continue
        seen_dossier_accs.add(acc.upper())
        gene = str(erow.get("parent_gene") or erow.get("gene") or "").strip() or acc
        s1_info = stage1_ctx.get(acc.upper()) or stage1_ctx.get(gene.upper()) or {}
        s2b_info = step2b_ctx.get(acc.upper()) or step2b_ctx.get(gene.upper()) or {}
        ag_s = float(erow.get("antigenicity_score") or 0.0)
        ecto_l = int(float(erow.get("ectodomain_len") or 0))
        ep_data, w_ep, used_fb = fetch_europepmc_literature(
            gene=gene,
            accession=acc,
            disease_context=args.disease_context,
            max_papers=min(2, args.max_papers),
            cache_dir=cache_epmc,
            timeout=args.timeout,
        )
        if w_ep:
            warnings.append(w_ep)
        if used_fb and "ncbi_pubmed_fallback" not in fallbacks_used:
            fallbacks_used.append("ncbi_pubmed_fallback")
        pmids_ex = [p["pmid"] for p in ep_data.get("papers", []) if p.get("pmid")]
        _, rationale_ex = _build_rationale_and_decision(
            gene=gene,
            acc=acc,
            in_selected_pool=False,
            screen_status=str(erow.get("status") or "FAIL"),
            screen_reason=str(erow.get("reason") or "Failed Step 2.1c"),
            evidence_tier="Excluded_PreGate",
            lit_hits=int(ep_data.get("hit_count") or 0),
            papers=ep_data.get("papers", []),
            ag_score=ag_s,
            ecto_len=ecto_l,
            glyc_flag=False,
            s1_info=s1_info,
            s2b_info=s2b_info,
        )
        dossier_rows.append(
            {
                "rank": "",
                "gene": gene,
                "uniprot_id": acc,
                "dossier_decision": "EXCLUDE",
                "stage1_surface_tier": s1_info.get("stage1_surface_tier", ""),
                "stage1_log2fc": s1_info.get("stage1_log2fc", ""),
                "stage1_priority_score": s1_info.get("stage1_priority_score", ""),
                "ectodomain_len": ecto_l,
                "safety_tier": s2b_info.get("safety_tier", ""),
                "max_vital_ntpm": s2b_info.get("max_vital_ntpm", ""),
                "tier2_max_organ": s2b_info.get("tier2_max_organ", ""),
                "tier2_max_ntpm": s2b_info.get("tier2_max_ntpm", ""),
                "step2_1c_status": str(erow.get("status") or "FAIL"),
                "antigenicity_score": round(ag_s, 4),
                "evidence_tier": "Excluded_Step2_1c",
                "literature_hit_count": int(ep_data.get("hit_count") or 0),
                "top_pmids": "; ".join(pmids_ex),
                "selection_rationale": rationale_ex,
            }
        )
        pre_gate_excluded_targets.append(
            {
                "gene": gene,
                "uniprot_id": acc,
                "decision": "EXCLUDE",
                "verified_pmids": pmids_ex,
                "reason": rationale_ex,
            }
        )

    out_csv = tables_dir / "step2_1d_target_evidence_curation.csv"
    out_dossier_csv = tables_dir / "step2_1d_target_selection_dossier.csv"
    out_fasta = seqs_dir / "step2_1d_curated_priority_targets.fasta"
    out_caution_fasta = seqs_dir / "step2_1d_caution_targets.fasta"
    out_json = metrics_dir / "step2_1d_metrics.json"
    out_md = metrics_dir / "step2_1d_summary.md"

    write_csv(out_csv, csv_rows)
    write_csv(out_dossier_csv, dossier_rows)
    out_fasta.write_text("\n".join(fasta_blocks) + ("\n" if fasta_blocks else ""), encoding="utf-8")
    out_caution_fasta.write_text("\n".join(caution_fasta_blocks) + ("\n" if caution_fasta_blocks else ""), encoding="utf-8")

    tier_counts = {
        "Tier_1_High_Confidence": sum(1 for r in csv_rows if r["evidence_tier"] == "Tier_1_High_Confidence"),
        "Tier_2_Moderate_Emerging": sum(1 for r in csv_rows if r["evidence_tier"] == "Tier_2_Moderate_Emerging"),
        "Tier_3_Limited_Evidence": sum(1 for r in csv_rows if r["evidence_tier"] == "Tier_3_Limited_Evidence"),
    }

    if exported_targets_count == 0:
        warnings.append("Zero curated priority targets exported to FASTA.")
    if tier_counts["Tier_1_High_Confidence"] == 0:
        warnings.append("No Tier_1_High_Confidence targets met >= 5 disease-context papers + verified surface location.")

    # B-16: zero curated targets exported = progression FAIL (exit 1).
    run_status = "PASS" if fasta_blocks else "FAIL"
    top_preview = [
        {
            "rank": r["rank"],
            "uniprot_id": r["uniprot_id"],
            "gene": r["gene"],
            "evidence_tier": r["evidence_tier"],
            "dossier_decision": r["dossier_decision"],
            "literature_hit_count": r["literature_hit_count"],
            "antigenicity_score": r["antigenicity_score"],
            "top_pmids": r["top_pmids"],
        }
        for r in csv_rows if r["dossier_decision"] == "INCLUDE"
    ]

    metrics_payload: Dict[str, Any] = {
        "step": "2.1d_target_evidence_curation",
        "step_name": "UniProt & Literature Evidence Curation + Target Selection Dossier",
        "status": run_status,
        "qc_status": run_status,
        "include_caution": bool(args.include_caution),
        "parameters": {
            "disease_context": args.disease_context,
            "top_n": args.top_n,
            "top_n_semantics": "caps INCLUDE targets exported to priority FASTA; CAUTION does not consume INCLUDE slots unless --include-caution",
            "keep_all": bool(args.keep_all),
            "include_caution": bool(args.include_caution),
            "max_papers_per_target": args.max_papers,
            "uniprot_api": "https://rest.uniprot.org/uniprotkb/{accession}.json",
            "europepmc_api": EUROPEPMC_SEARCH_URL,
            "pubmed_fallback_api": NCBI_ESEARCH_URL,
        },
        "counts": {
            # Decision-column counts over curated (2.1c PASS) targets:
            # include + caution + exclude == input_screened_antigens.
            "input_screened_antigens": n_total,
            "include_count": sum(1 for r in csv_rows if r["dossier_decision"] == "INCLUDE"),
            "caution_count": sum(1 for r in csv_rows if r["dossier_decision"] == "CAUTION"),
            "exclude_count": sum(1 for r in csv_rows if r["dossier_decision"] == "EXCLUDE"),
            "excluded_or_cautioned_count": len(excluded_or_cautioned_targets),
            "pre_gate_excluded_count": len(pre_gate_excluded_targets),
            "dossier_total_rows": len(dossier_rows),
            # Exported counts match the FASTA files actually written:
            # curated_priority_exported is a segment count (a target may
            # contribute multiple ectodomain segments).
            "curated_priority_exported": len(fasta_blocks),
            "curated_priority_exported_targets": exported_targets_count,
            "exported_fasta_segments": len(fasta_blocks),
            "caution_targets_exported_separate": len(caution_fasta_blocks),
            "caution_targets_exported_separate_targets": caution_exported_targets_count,
            "targets_with_literature_hits": sum(1 for r in csv_rows if r["literature_hit_count"] > 0),
            "targets_verified_surface": sum(1 for r in csv_rows if r["verified_surface_location"]),
            "targets_with_therapeutic_xrefs": sum(1 for r in csv_rows if r["therapeutic_xref_count"] > 0),
        },
        "tier_breakdown": tier_counts,
        "top_priority_targets": top_preview,
        "recommended_targets": recommended_targets,
        "excluded_or_cautioned_targets": excluded_or_cautioned_targets,
        "pre_gate_excluded_targets": pre_gate_excluded_targets,
        "warnings": sorted(set(warnings)),
        "outputs": {
            "tables": [str(out_csv), str(out_dossier_csv)],
            "figures": [],
            "figure_captions": {},
            "target_evidence_csv": str(out_csv),
            "target_selection_dossier_csv": str(out_dossier_csv),
            "curated_priority_fasta": str(out_fasta),
            "caution_targets_fasta": str(out_caution_fasta),
            "summary_markdown": str(out_md),
        },
    }
    attach_stage2_telemetry(
        metrics_payload,
        start_time,
        fallbacks_used=fallbacks_used,
        step_id="step2_1d",
        run_dir=run_dir,
        summary=f"{exported_targets_count} target(s) exported to priority FASTA ({len(fasta_blocks)} segments; {len(caution_fasta_blocks)} CAUTION segments sep.)",
        cli_args=vars(args),
        input_files=[in_csv, in_fasta],
    )
    write_json_atomic(out_json, metrics_payload)

    table_rows_md = [
        f"| {r['rank']} | **{r['gene']}** (`{r['uniprot_id']}`) | `{r['dossier_decision']}` | `{r['evidence_tier']}` | "
        f"{r['literature_hit_count']:,} | {r['antigenicity_score']:.4f} | `{r['top_pmids'] or '-'}` |"
        for r, _ in dossier_items
    ]
    dossier_lines: List[str] = []
    for r, papers in dossier_items:
        dossier_lines.append(
            f"- **{r['rank']}. {r['gene']} (`{r['uniprot_id']}`)** [{r['dossier_decision']}] - `{r['evidence_tier']}` | "
            f"Surface: `{r['uniprot_subcellular_location'][:120] or 'N/A'}` | "
            f"Literature hits: `{r['literature_hit_count']:,}`"
        )
        dossier_lines.append(f"  - *Dossier Rationale:* {r['dossier_rationale']}")
        if r["uniprot_disease"]:
            dossier_lines.append(f"  - *UniProt Disease:* {r['uniprot_disease'][:180]}")
        if r["therapeutic_annotations"]:
            dossier_lines.append(f"  - *Therapeutic / Target Xrefs:* {r['therapeutic_annotations'][:180]}")
        for p in papers:
            dossier_lines.append(
                f"  - `PMID:{p['pmid']}` ({p['year']}, *{p['journal']}*): {p['title']}"
            )

    warn_md = (
        "No API fetch or curation warnings triggered."
        if not metrics_payload["warnings"]
        else "\n".join(f"  - {w}" for w in metrics_payload["warnings"])
    )

    md_text = f"""# Step 2.1d: UniProtKB & Literature Evidence Curation + Target Selection Dossier

## 1. Scientific Rationale & Method

- **Purpose:** Prioritizes the `{n_total}` passing parent proteins from Step 2.1c (`tables/step2_1c_antigen_screening.csv`) using functional, subcellular localization, therapeutic cross-reference, Tier-1/Tier-2 HPA safety context, and peer-reviewed literature evidence before committing to Step 2.2a epitope prediction.
- **UniProtKB REST API (`rest.uniprot.org`):** Queried live (cached under `cache/uniprot_evidence/`) for `Function`, `Subcellular location`, `Disease`, `Tissue specificity`, and therapeutic/antibody-target cross-references.
- **Europe PMC + NCBI PubMed Fallback:** Queried live (3x exponential backoff on HTTP 429/503; automatic NCBI E-utilities fallback if unavailable) using `{args.disease_context}` (`--max-papers {args.max_papers}`).
- **3-Tier Classification:** `Tier_1_High_Confidence` (verified surface location + `>= 5` papers + low glycosylation shielding), `Tier_2_Moderate_Emerging` (`>= 1` paper), `Tier_3_Limited_Evidence` (`0` direct disease-context papers).

## 2. Key Deterministic Findings

- **Tier Breakdown (`{n_total}` passing targets):** `Tier_1_High_Confidence` = **`{tier_counts['Tier_1_High_Confidence']}`**, `Tier_2_Moderate_Emerging` = **`{tier_counts['Tier_2_Moderate_Emerging']}`**, `Tier_3_Limited_Evidence` = **`{tier_counts['Tier_3_Limited_Evidence']}`**.
- **Priority Selection Exported:** **`{len(recommended_targets)}`** recommended targets (**`{len(fasta_blocks)}`** independent FASTA segment(s)) written to `sequences/step2_1d_curated_priority_targets.fasta`.

| Rank | Target | Decision | Evidence Tier | Literature Hits | Antigenicity | Top PMIDs |
| :---: | :--- | :---: | :--- | :---: | :---: | :--- |
{chr(10).join(table_rows_md)}

### Priority Target Evidence & PMID Dossier

{chr(10).join(dossier_lines)}

## 3. QC Assessment & Transparency Notes

- **Status:** `{run_status}` (`qc_status`: `{run_status}`) | **Fallbacks used:** `{', '.join(fallbacks_used) if fallbacks_used else 'None'}`
- **Warnings:**
{warn_md}
- **Mandatory Researcher Target Approval Gate:** Review `recommended_targets` vs `excluded_or_cautioned_targets` in `step2_1d_target_selection_dossier.csv` (via `stage2_gate_renderer.py --gate step2_1d`) and confirm the approved target panel before Step 2.2a (`09_epitope_prediction.py`).

### Output Files

- Ranked curation table: `tables/step2_1d_target_evidence_curation.csv`
- Target selection dossier: `tables/step2_1d_target_selection_dossier.csv`
- Priority targets FASTA: `sequences/step2_1d_curated_priority_targets.fasta`
- Metrics JSON: `metrics/step2_1d_metrics.json`
"""
    out_md.write_text(md_text, encoding="utf-8")
    print(
        f"[Step 2.1d] Completed ({run_status}). Curated {n_total} targets "
        f"(T1={tier_counts['Tier_1_High_Confidence']}, T2={tier_counts['Tier_2_Moderate_Emerging']}, "
        f"T3={tier_counts['Tier_3_Limited_Evidence']}) -> exported {len(fasta_blocks)} sequence(s) to {out_fasta}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())
