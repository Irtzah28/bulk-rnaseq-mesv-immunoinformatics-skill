#!/usr/bin/env python3
"""
Stage 1, Step 1.4: Topology-Aware Surfaceome Prioritization, Composite Ranking & FASTA Export
Peer-reviewed, multi-species, host-derived vaccine target discovery:
  - Supports host-derived vaccine contexts ONLY: --vaccine-context {cancer_taa,senolytic,host_surfaceome}
  - Local compressed Reviewed Human Swiss-Prot proteome cache (data/cache/, TTL-aware, atomic write)
    with automatic chunked UniProt REST fallback
  - Strict topology-aware tiering (BIO-01):
      * Tier 1 (Transmembrane_Surface / GPI_Surface): Plasma/Cell membrane AND (TM >= 1 with >= 1
        Extracellular topological domain OR GPI-anchor via Lipidation/KW-0336); exports max_ec_domain_len
      * Tier 2 (Secreted_Extracellular): Secreted/Extracellular with Signal Peptide (TM == 0)
      * Excluded Tier 3 (Peripheral_or_Intracellular_Membrane / Unconventional_or_Unverified_Secreted)
        exported to step1_4_excluded_peripheral_membrane.csv (never forwarded to vaccine FASTAs)
  - Locked bounded composite priority score (BIO-02) combining shrunk LFC, padj, baseMean, and tier weight
  - Unmapped DEG biotype audit via cached NCBI Gene esummary (step1_4_unmapped_degs.csv)
  - Backward-compatible step1_4_target_proteins.fasta + separate Tier 1 & Tier 2 FASTAs
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import os
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

from run_state import update_step_state
from stage1_utils import (
    VALID_VACCINE_CONTEXTS,
    build_execution_telemetry,
    utc_now_iso,
    write_json_atomic,
)

UNIPROT_RUN_URL = "https://rest.uniprot.org/idmapping/run"
UNIPROT_STATUS_URL = "https://rest.uniprot.org/idmapping/status/{job_id}"
UNIPROT_STREAM_URL = "https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job_id}"
UNIPROT_HUMAN_STREAM_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?query=(organism_id:9606)%20AND%20(reviewed:true)&format=json&compressed=true"
    "&fields=accession,gene_names,protein_name,organism_id,reviewed,"
    "cc_subcellular_location,cc_disease,cc_tissue_specificity,cc_function,"
    "ft_transmem,ft_signal,ft_lipid,ft_topo_dom,keyword,sequence,xref_geneid,xref_ensembl"
)
NCBI_GENE_ESUMMARY_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"

CACHE_SCHEMA_VERSION = 2
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_HUMAN_CACHE = REPO_ROOT / "data" / "cache" / "uniprot_human_reviewed_9606.json.gz"

SENOLYTIC_MARKERS = {"GPNMB", "PLAUR", "DPP4", "CD44", "B2M", "NOTCH3", "ICAM1", "VCAM1"}

MODE_WEIGHTS: Dict[str, Dict[str, float]] = {
    "cancer_taa": {"lfc": 0.40, "padj": 0.25, "expr": 0.15, "tier": 0.20, "tier2_weight": 0.50},
    "senolytic": {"lfc": 0.35, "padj": 0.20, "expr": 0.15, "tier": 0.30, "tier2_weight": 0.25},
    "host_surfaceome": {"lfc": 0.40, "padj": 0.25, "expr": 0.20, "tier": 0.15, "tier2_weight": 0.50},
}


def detect_id_type(ids: list[str]) -> str:
    """Auto-detect UniProt 'from' database name from DEG gene IDs."""
    sample = [str(x).strip() for x in ids[:50] if str(x).strip()]
    if not sample:
        sys.exit("ERROR: No valid gene IDs found in DEG table.")
    if sum(1 for x in sample if re.fullmatch(r"\d+", x)) >= len(sample) * 0.8:
        return "GeneID"
    if sum(1 for x in sample if x.upper().startswith("ENS")) >= len(sample) * 0.6:
        return "Ensembl"
    return "Gene_Name"


def clean_ensembl_ids(ids: list[str]) -> list[str]:
    """Strip Ensembl version suffixes (e.g., ENSG000001234.5 -> ENSG000001234)."""
    return [re.sub(r"\.\d+$", "", str(x).strip()) for x in ids]


def resolve_taxon_id(run_dir: Path, cli_taxon: int | None) -> int:
    if cli_taxon is not None:
        return int(cli_taxon)
    m0_path = run_dir / "metrics" / "step0_0_metrics.json"
    if m0_path.exists():
        try:
            m0 = json.loads(m0_path.read_text(encoding="utf-8"))
            if m0.get("suggested_taxon_id"):
                return int(m0["suggested_taxon_id"])
        except Exception:
            pass
    return 9606


def parse_uniprot_entry(entry: dict) -> dict:
    """Extract canonical protein metadata, localization, topology domains, GPI/TM/SP, and sequence."""
    acc = str(entry.get("primaryAccession", "")).strip()
    entry_type = str(entry.get("entryType", ""))
    is_reviewed = "reviewed" in entry_type.lower()
    org_taxon = entry.get("organism", {}).get("taxonId")

    gene_symbol = ""
    gene_synonyms: list[str] = []
    genes = entry.get("genes", [])
    if genes:
        if "geneName" in genes[0]:
            gene_symbol = str(genes[0]["geneName"].get("value", "")).strip()
        for g_obj in genes:
            gn = g_obj.get("geneName", {}).get("value")
            if gn:
                gene_synonyms.append(str(gn).strip())
            for syn in g_obj.get("synonyms", []) or []:
                sv = syn.get("value")
                if sv:
                    gene_synonyms.append(str(sv).strip())

    prot_desc = entry.get("proteinDescription", {})
    prot_name = (
        prot_desc.get("recommendedName", {}).get("fullName", {}).get("value")
        or (prot_desc.get("submissionNames", [{}])[0].get("fullName", {}).get("value") if prot_desc.get("submissionNames") else "")
        or "Uncharacterized protein"
    )

    locations = []
    disease_text_parts = []
    for c in entry.get("comments", []):
        ctype = c.get("commentType", "")
        if ctype == "SUBCELLULAR LOCATION":
            for sl in c.get("subcellularLocations", []):
                loc_val = sl.get("location", {}).get("value")
                if loc_val:
                    locations.append(loc_val)
        elif ctype in ("DISEASE", "TISSUE SPECIFICITY", "FUNCTION"):
            for t in c.get("texts", []) or []:
                if t.get("value"):
                    disease_text_parts.append(str(t["value"]))
    loc_str = "; ".join(dict.fromkeys(locations)) if locations else "Unknown"
    loc_lower = loc_str.lower()

    kw_ids = set()
    kw_names = set()
    for kw in entry.get("keywords", []) or []:
        if kw.get("id"):
            kw_ids.add(str(kw["id"]).strip().upper())
        if kw.get("name"):
            kw_names.add(str(kw["name"]).strip().lower())

    tm_count = 0
    has_signal = False
    is_gpi = ("KW-0336" in kw_ids) or ("gpi-anchor" in kw_names)
    ec_lengths: list[int] = []

    for f in entry.get("features", []) or []:
        ftype = str(f.get("type", "")).strip()
        fdesc = str(f.get("description", "")).strip().lower()
        if ftype == "Transmembrane":
            tm_count += 1
        elif ftype == "Signal":
            has_signal = True
        elif ftype == "Lipidation" and "gpi" in fdesc:
            is_gpi = True
        elif ftype == "Topological domain" and "extracellular" in fdesc:
            loc_obj = f.get("location") or {}
            start_v = (loc_obj.get("start") or {}).get("value")
            end_v = (loc_obj.get("end") or {}).get("value")
            if isinstance(start_v, (int, float)) and isinstance(end_v, (int, float)):
                ec_len = int(end_v) - int(start_v) + 1
                if ec_len > 0:
                    ec_lengths.append(ec_len)

    ec_domain_count = len(ec_lengths)
    max_ec_domain_len = max(ec_lengths) if ec_lengths else 0

    is_membrane_text = any(
        kw in loc_lower for kw in ("cell membrane", "plasma membrane", "cell surface", "apical", "basolateral")
    )
    is_generic_membrane = (not is_membrane_text) and ("membrane" in loc_lower)
    is_secreted_text = any(kw in loc_lower for kw in ("secreted", "extracellular"))

    # Strict topology-aware tiering (BIO-01 / BIO-V2-04)
    if (is_membrane_text or is_gpi) and (is_gpi or (tm_count >= 1 and ec_domain_count >= 1)):
        tier_num = 1
        surface_tier = "Tier_1_Surface"
        if is_gpi and tm_count == 0:
            surface_class = "GPI_Surface"
        else:
            surface_class = "Transmembrane_Surface"
        is_surface_accessible = True
    elif is_secreted_text and has_signal and tm_count == 0:
        tier_num = 2
        surface_tier = "Tier_2_Secreted"
        surface_class = "Secreted_Extracellular"
        is_surface_accessible = True
    elif is_secreted_text and tm_count == 0 and not has_signal:
        tier_num = 3
        surface_tier = "Tier_3_Excluded_Secreted"
        surface_class = "Unconventional_or_Unverified_Secreted"
        is_surface_accessible = False
    elif is_membrane_text:
        tier_num = 3
        surface_tier = "Tier_3_Excluded_Peripheral"
        if tm_count == 0 and not is_gpi:
            surface_class = "Peripheral_or_Intracellular_Membrane"
        else:
            surface_class = "Membrane_No_Extracellular_Topology"
        is_surface_accessible = False
    elif is_generic_membrane and tm_count >= 1:
        tier_num = 3
        surface_tier = "Tier_3_Excluded_Membrane_Unverified"
        surface_class = "Membrane_Unverified_Localization"
        is_surface_accessible = False
    elif loc_str == "Unknown":
        tier_num = 4
        surface_tier = "Unknown"
        surface_class = "Unknown"
        is_surface_accessible = False
    else:
        tier_num = 4
        surface_tier = "Intracellular"
        surface_class = "Intracellular"
        is_surface_accessible = False

    # Cancer-testis / oncofetal keyword annotation (zero fabrication)
    ct_blob = " ".join([prot_name.lower(), " ".join(kw_names), " ".join(disease_text_parts).lower()])
    taa_keywords = [
        tag
        for tag in ("cancer-testis", "cancer/testis", "oncofetal", "tumor antigen")
        if tag in ct_blob
    ]

    # Cross-references for local proteome indexing
    xref_gene_ids: list[str] = []
    xref_ensembl_ids: list[str] = []
    xrefs = entry.get("uniProtKBCrossReferences") or entry.get("uniProtkbCrossReferences") or []
    for xr in xrefs:
        db = xr.get("database")
        if db == "GeneID" and xr.get("id"):
            xref_gene_ids.append(str(xr["id"]).strip())
        elif db == "Ensembl":
            for prop in xr.get("properties", []) or []:
                if prop.get("key") == "GeneId" and prop.get("value"):
                    ens = re.sub(r"\.\d+$", "", str(prop["value"]).strip())
                    if ens:
                        xref_ensembl_ids.append(ens)

    seq_obj = entry.get("sequence", {})
    seq = str(seq_obj.get("value", "")).strip()
    seq_len = int(seq_obj.get("length", len(seq)))

    return {
        "uniprot_id": acc,
        "reviewed_swissprot": is_reviewed,
        "taxon_id": org_taxon,
        "gene_symbol": gene_symbol,
        "gene_synonyms": list(dict.fromkeys(gene_synonyms)),
        "protein_name": prot_name,
        "subcellular_location": loc_str,
        "surface_tier": surface_tier,
        "tier_num": tier_num,
        "surface_class": surface_class,
        "is_surface_accessible": is_surface_accessible,
        "transmembrane_helices": tm_count,
        "ec_domain_count": ec_domain_count,
        "max_ec_domain_len": max_ec_domain_len,
        "has_signal_peptide": has_signal,
        "is_gpi_anchored": is_gpi,
        "taa_keyword_hits": ";".join(dict.fromkeys(taa_keywords)),
        "protein_length_aa": seq_len,
        "sequence": seq,
        "xref_gene_ids": list(dict.fromkeys(xref_gene_ids)),
        "xref_ensembl_ids": list(dict.fromkeys(xref_ensembl_ids)),
    }


def _strip_index_fields(parsed: dict) -> dict:
    return {k: v for k, v in parsed.items() if k not in ("gene_synonyms", "xref_gene_ids", "xref_ensembl_ids")}


def _build_human_cache_payload(entries: Sequence[dict]) -> dict:
    entries_by_acc: Dict[str, dict] = {}
    by_gene_id: Dict[str, str] = {}
    by_ensembl: Dict[str, str] = {}
    by_gene_name: Dict[str, str] = {}

    def _pick_longer(mapping: Dict[str, str], key: str, acc: str) -> None:
        if not key:
            return
        prev = mapping.get(key)
        if not prev or entries_by_acc[acc]["protein_length_aa"] > entries_by_acc[prev]["protein_length_aa"]:
            mapping[key] = acc

    for raw in entries:
        parsed = parse_uniprot_entry(raw)
        if parsed["taxon_id"] != 9606 or not parsed["reviewed_swissprot"]:
            continue
        acc = parsed["uniprot_id"]
        if not acc:
            continue
        entries_by_acc[acc] = _strip_index_fields(parsed)
        for gid in parsed["xref_gene_ids"]:
            _pick_longer(by_gene_id, gid, acc)
        for ens in parsed["xref_ensembl_ids"]:
            _pick_longer(by_ensembl, ens.upper(), acc)
        if parsed["gene_symbol"]:
            _pick_longer(by_gene_name, parsed["gene_symbol"].upper(), acc)
        for syn in parsed["gene_synonyms"]:
            if syn and syn.upper() not in by_gene_name:
                by_gene_name[syn.upper()] = acc

    return {
        "cache_schema_version": CACHE_SCHEMA_VERSION,
        "taxon_id": 9606,
        "created_at_utc": utc_now_iso(),
        "entry_count": len(entries_by_acc),
        "entries": entries_by_acc,
        "by_gene_id": by_gene_id,
        "by_ensembl": by_ensembl,
        "by_gene_name": by_gene_name,
    }


def _write_gzip_json_atomic(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    with gzip.open(tmp_path, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz)
    os.replace(tmp_path, path)


def load_or_build_human_uniprot_cache(
    cache_path: Path,
    ttl_days: int = 30,
    refresh: bool = False,
) -> tuple[dict | None, dict]:
    """Load local compressed Reviewed Human Swiss-Prot proteome cache or refresh from UniProtKB stream."""
    telemetry: Dict[str, Any] = {
        "cache_path": str(cache_path),
        "cache_hit": False,
        "cache_age_days": None,
        "cache_schema_version": CACHE_SCHEMA_VERSION,
        "stream_refreshed": False,
    }

    if cache_path.exists() and not refresh:
        try:
            with gzip.open(cache_path, "rt", encoding="utf-8") as gz:
                payload = json.load(gz)
            if (
                isinstance(payload, dict)
                and payload.get("cache_schema_version") == CACHE_SCHEMA_VERSION
                and payload.get("taxon_id") == 9606
                and isinstance(payload.get("entries"), dict)
            ):
                created_str = str(payload.get("created_at_utc") or "")
                age_days = 0.0
                if created_str:
                    dt = datetime.strptime(created_str, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
                    age_days = round((datetime.now(timezone.utc) - dt).total_seconds() / 86400.0, 3)
                telemetry["cache_age_days"] = age_days
                if age_days <= float(ttl_days):
                    telemetry["cache_hit"] = True
                    return payload, telemetry
        except Exception:
            pass

    # Cache miss / expired / refresh requested -> attempt UniProtKB reviewed human stream
    try:
        print(f"[Step 1.4] Refreshing Reviewed Human Swiss-Prot cache -> {cache_path} ...")
        resp = requests.get(UNIPROT_HUMAN_STREAM_URL, timeout=180)
        resp.raise_for_status()
        raw_bytes = resp.content
        raw_json = json.loads(gzip.decompress(raw_bytes).decode("utf-8"))
        entries = raw_json.get("results", []) if isinstance(raw_json, dict) else []
        if entries:
            payload = _build_human_cache_payload(entries)
            _write_gzip_json_atomic(cache_path, payload)
            telemetry["stream_refreshed"] = True
            telemetry["cache_age_days"] = 0.0
            return payload, telemetry
    except Exception as exc:
        print(f"  [Step 1.4] Human proteome stream cache unavailable ({exc}); will fall back to chunked REST API.")

    return None, telemetry


def lookup_in_human_cache(
    payload: dict,
    query_ids: Sequence[str],
    from_db: str,
) -> dict[str, dict]:
    entries = payload.get("entries") or {}
    if from_db == "GeneID":
        idx = payload.get("by_gene_id") or {}
    elif from_db == "Ensembl":
        idx = payload.get("by_ensembl") or {}
    else:
        idx = payload.get("by_gene_name") or {}

    hits: dict[str, dict] = {}
    for q in query_ids:
        k = q.upper() if from_db in ("Ensembl", "Gene_Name") else q
        acc = idx.get(k)
        if acc and acc in entries:
            hits[q] = dict(entries[acc])
    return hits


def uniprot_map_batch(
    ids: list[str],
    from_db: str,
    taxon_id: int,
    stats_acc: dict[str, int],
) -> list[dict]:
    """Submit a batch of IDs to UniProt ID Mapping API and stream JSON results with retry tracking."""
    payload = {
        "from": from_db,
        "to": "UniProtKB",
        "ids": ",".join(ids),
    }
    if from_db == "Gene_Name":
        payload["taxId"] = str(taxon_id)

    max_attempts = 4
    for attempt in range(max_attempts):
        try:
            resp = requests.post(UNIPROT_RUN_URL, data=payload, timeout=30)
            resp.raise_for_status()
            job_id = resp.json()["jobId"]

            data = {}
            for _ in range(60):
                st = requests.get(UNIPROT_STATUS_URL.format(job_id=job_id), timeout=30)
                if st.status_code == 400:
                    try:
                        err_body = st.json()
                    except Exception:
                        err_body = {}
                    if err_body.get("jobStatus") == "ERROR":
                        raise RuntimeError(f"UniProt backend transient job ERROR for {job_id}: {err_body.get('errors', '')}")
                st.raise_for_status()
                data = st.json()
                if "results" in data or "failedIds" in data or data.get("jobStatus") == "FINISHED":
                    break
                if data.get("jobStatus") == "ERROR":
                    raise RuntimeError(f"UniProt mapping job {job_id} returned ERROR.")
                time.sleep(1.5)

            res = requests.get(
                UNIPROT_STREAM_URL.format(job_id=job_id),
                params={"format": "json", "compressed": "false"},
                timeout=60,
            )
            if res.status_code == 404:
                return data.get("results", [])
            res.raise_for_status()
            return res.json().get("results", [])
        except Exception as exc:
            if attempt == max_attempts - 1:
                stats_acc["failed_batches"] += 1
                raise RuntimeError(f"UniProt batch mapping failed after {max_attempts} attempts: {exc}") from exc
            stats_acc["api_retries"] += 1
            wait_s = 2.5 * (attempt + 1)
            print(f"  [Step 1.4] Transient UniProt API error (attempt {attempt + 1}/{max_attempts}); retrying in {wait_s:.1f}s...")
            time.sleep(wait_s)
    return []


def query_uniprot_batches(
    query_ids: list[str],
    from_db: str,
    taxon_id: int,
    stats_acc: dict[str, int],
) -> dict[str, dict]:
    """Query UniProtKB in polite batches of 150 and retain best Reviewed Swiss-Prot canonical hit."""
    best_hits: dict[str, dict] = {}
    batch_size = 150
    for i in range(0, len(query_ids), batch_size):
        chunk = query_ids[i : i + batch_size]
        results = uniprot_map_batch(chunk, from_db, taxon_id, stats_acc)
        for item in results:
            qid = str(item.get("from", "")).strip()
            entry = item.get("to", {})
            if not isinstance(entry, dict):
                continue
            parsed = _strip_index_fields(parse_uniprot_entry(entry))
            if parsed["taxon_id"] != taxon_id:
                continue
            if not parsed["reviewed_swissprot"]:
                continue
            if qid not in best_hits or parsed["protein_length_aa"] > best_hits[qid]["protein_length_aa"]:
                best_hits[qid] = parsed
        time.sleep(0.3)
    return best_hits


def resolve_unmapped_biotypes(
    unmapped_df: pd.DataFrame,
    gene_col: str,
    from_db: str,
    cache_dir: Path,
) -> pd.DataFrame:
    """Resolve biotype for unmapped DEGs using Step 1.3 gene_biotype first, then cached NCBI Gene esummary, then prefix heuristics."""
    if unmapped_df.empty:
        return pd.DataFrame(columns=["gene_id", "gene_symbol", "log2FoldChange", "padj", "biotype", "exclusion_reason"])

    biotype_cache_path = cache_dir / "ncbi_gene_biotypes.json"
    biotype_cache: Dict[str, str] = {}
    if biotype_cache_path.exists():
        try:
            biotype_cache = json.loads(biotype_cache_path.read_text(encoding="utf-8"))
        except Exception:
            biotype_cache = {}

    has_s13_biotype = "gene_biotype" in unmapped_df.columns
    numeric_to_fetch: list[str] = []
    seen_num: set[str] = set()
    for _, r in unmapped_df.iterrows():
        gid = str(r[gene_col]).strip()
        s13_bt = str(r.get("gene_biotype", "") or "").strip() if has_s13_biotype else ""
        if s13_bt and s13_bt.lower() not in ("nan", "none", "unknown", "unknown_unclassified"):
            continue
        if re.fullmatch(r"\d+", gid) and gid not in biotype_cache and gid not in seen_num:
            numeric_to_fetch.append(gid)
            seen_num.add(gid)

    if numeric_to_fetch:
        for i in range(0, len(numeric_to_fetch), 200):
            chunk = numeric_to_fetch[i : i + 200]
            try:
                resp = requests.get(
                    NCBI_GENE_ESUMMARY_URL,
                    params={"db": "gene", "id": ",".join(chunk), "retmode": "json"},
                    timeout=15,
                )
                if resp.status_code == 200:
                    res_map = resp.json().get("result", {})
                    for gid in chunk:
                        doc = res_map.get(gid)
                        if isinstance(doc, dict):
                            btype = str(doc.get("type_of_gene") or "").strip() or "unknown_unclassified"
                            biotype_cache[gid] = btype
                        else:
                            biotype_cache[gid] = "unknown_unclassified"
            except Exception:
                break
        if biotype_cache:
            write_json_atomic(biotype_cache_path, biotype_cache)

    rows = []
    sym_col = "_input_gene_symbol" if "_input_gene_symbol" in unmapped_df.columns else ("gene_symbol" if "gene_symbol" in unmapped_df.columns else gene_col)
    for _, r in unmapped_df.iterrows():
        gid = str(r[gene_col]).strip()
        sym = str(r.get(sym_col, gid)).strip()
        s13_bt = str(r.get("gene_biotype", "") or "").strip() if has_s13_biotype else ""
        if s13_bt and s13_bt.lower() not in ("nan", "none", "unknown", "unknown_unclassified"):
            btype = s13_bt
        else:
            btype = biotype_cache.get(gid, "unknown_unclassified")
            if btype == "unknown_unclassified" and re.match(r"^(LINC|LOC|MIR|SNOR|RNU)", sym, re.I):
                btype = "non_coding_inferred_prefix"
        rows.append(
            {
                "gene_id": gid,
                "gene_symbol": sym,
                "log2FoldChange": round(float(r["log2FoldChange"]), 4) if pd.notna(r.get("log2FoldChange")) else np.nan,
                "padj": float(r["padj"]) if pd.notna(r.get("padj")) else np.nan,
                "biotype": btype,
                "exclusion_reason": "No Reviewed Swiss-Prot canonical entry matched",
            }
        )
    return pd.DataFrame(rows)


def compute_composite_priority_scores(df: pd.DataFrame, vaccine_context: str) -> pd.DataFrame:
    """Compute locked bounded sub-scores and composite priority_score (BIO-02)."""
    weights = MODE_WEIGHTS[vaccine_context]
    out = df.copy()
    lfc_col = "log2FoldChange_shrunk" if "log2FoldChange_shrunk" in out.columns else "log2FoldChange"

    lfc_vals = pd.to_numeric(out[lfc_col], errors="coerce").fillna(
        pd.to_numeric(out["log2FoldChange"], errors="coerce")
    ).fillna(0.0)
    padj_vals = pd.to_numeric(out["padj"], errors="coerce").fillna(1.0).clip(lower=1e-300)
    base_vals = pd.to_numeric(out["baseMean"], errors="coerce").fillna(0.0).clip(lower=0.0) if "baseMean" in out.columns else pd.Series(0.0, index=out.index)

    out["padj_norm"] = (-np.log10(padj_vals)).clip(upper=30.0) / 30.0
    out["lfc_norm"] = lfc_vals.clip(lower=0.0, upper=8.0) / 8.0
    out["expr_norm"] = np.log10(base_vals + 1.0).clip(upper=5.0) / 5.0

    def _tw(tnum: Any) -> float:
        if int(tnum) == 1:
            return 1.0
        if int(tnum) == 2:
            return float(weights["tier2_weight"])
        return 0.0

    out["tier_weight"] = out["tier_num"].apply(_tw)
    out["priority_score"] = (
        weights["lfc"] * out["lfc_norm"]
        + weights["padj"] * out["padj_norm"]
        + weights["expr"] * out["expr_norm"]
        + weights["tier"] * out["tier_weight"]
    ).round(6)

    for c in ("padj_norm", "lfc_norm", "expr_norm", "tier_weight"):
        out[c] = out[c].round(6)
    return out


def apply_vaccine_context_annotations(df: pd.DataFrame, vaccine_context: str) -> pd.DataFrame:
    """Attach strictly informational context and topology caution tags (0 priority bonus weight)."""
    out = df.copy()
    syms = out["gene_symbol"].fillna("").astype(str).str.upper()
    if vaccine_context == "senolytic":
        out["senolytic_marker_tag"] = np.where(syms.isin(SENOLYTIC_MARKERS), "CURATED_SENOLYTIC_MARKER", "")
        out["context_caution_flag"] = np.where(syms == "B2M", "CAUTION_UBIQUITOUS_MHC_I_SUBUNIT", "")
    elif vaccine_context == "cancer_taa":
        out["senolytic_marker_tag"] = ""
        out["context_caution_flag"] = np.where(
            out["taa_keyword_hits"].fillna("").astype(str) != "",
            "UNIPROT_TAA_KEYWORD",
            "",
        )
    else:
        out["senolytic_marker_tag"] = ""
        out["context_caution_flag"] = ""

    # BIO-V2-05: Multi-pass small-loop caution flag (without penalizing priority_score)
    tm_vals = pd.to_numeric(out["transmembrane_helices"], errors="coerce").fillna(0)
    ec_vals = pd.to_numeric(out["max_ec_domain_len"], errors="coerce").fillna(0)
    is_small_loop_mp = (tm_vals >= 4) & (ec_vals < 40)
    out["topology_caution_flag"] = np.where(is_small_loop_mp, "MULTI_PASS_SMALL_LOOPS", "")
    out["context_caution_flag"] = [
        f"{c};MULTI_PASS_SMALL_LOOPS" if (mp and c) else ("MULTI_PASS_SMALL_LOOPS" if mp else c)
        for c, mp in zip(out["context_caution_flag"].tolist(), is_small_loop_mp.tolist())
    ]
    return out


def merge_captions(fig_dir: Path, new_captions: dict) -> None:
    cap_path = fig_dir / "captions.json"
    existing = {}
    if cap_path.exists():
        try:
            existing = json.loads(cap_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}
    existing.update(new_captions)
    cap_path.write_text(json.dumps(existing, indent=2), encoding="utf-8")


def plot_localization_summary(annot_df: pd.DataFrame, out_png: Path, out_svg: Path, direction: str) -> str:
    """Generate 300 DPI PNG + editable SVG bar chart of topology-aware surface tiers."""
    plt.rcParams["svg.fonttype"] = "none"
    tier_counts = [
        int((annot_df["tier_num"] == 1).sum()),
        int((annot_df["tier_num"] == 2).sum()),
        int((annot_df["tier_num"] == 3).sum()),
        int((annot_df["surface_class"] == "Intracellular").sum()),
        int((annot_df["surface_class"] == "Unknown").sum()),
    ]
    labels = [
        "Tier 1: Membrane\n(TM / GPI)",
        "Tier 2: Secreted\n(Signal Peptide)",
        "Tier 3: Excluded\n(Peripheral / Unverified)",
        "Intracellular",
        "Unknown",
    ]
    colors = ["#dc2626", "#d97706", "#9333ea", "#2563eb", "#94a3b8"]

    fig, ax = plt.subplots(figsize=(8.2, 4.8), dpi=300)
    bars = ax.bar(labels, tier_counts, color=colors, edgecolor="#0f172a", linewidth=0.8, width=0.58)
    max_c = max(tier_counts) if tier_counts else 1
    for bar, val in zip(bars, tier_counts):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            val + max_c * 0.02,
            f"{val:,}",
            ha="center",
            va="bottom",
            fontsize=9.2,
            fontweight="bold",
            color="#0f172a",
        )

    ax.set_ylabel("Number of Mapped Proteins (Reviewed Swiss-Prot)", fontsize=10, fontweight="bold")
    ax.set_title(f"Topology-Aware Surfaceome Stratification (Direction: {direction.upper()})", fontsize=11.5, fontweight="bold", pad=12)
    ax.set_ylim(0, max_c * 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.4)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.4A: Topology-aware surfaceome stratification of {len(annot_df):,} Reviewed Swiss-Prot "
        f"proteins mapped from {direction}-regulated DEGs. Tier 1 Membrane (TM+EC or GPI): {tier_counts[0]:,}, "
        f"Tier 2 Secreted (Signal Peptide): {tier_counts[1]:,}, Tier 3 Excluded Peripheral/Unverified: {tier_counts[2]:,}, "
        f"Intracellular: {tier_counts[3]:,}, Unknown: {tier_counts[4]:,}."
    )


def plot_top_targets(
    targets_df: pd.DataFrame,
    out_png: Path,
    out_svg: Path,
    target_mode: str,
    target_class: str,
    gene_col: str,
    vaccine_context: str,
) -> str:
    """Generate 300 DPI PNG + editable SVG horizontal bar chart ranked by composite priority_score."""
    plt.rcParams["svg.fonttype"] = "none"
    top = targets_df.head(15).copy()
    if top.empty:
        fig, ax = plt.subplots(figsize=(7.0, 4.0), dpi=300)
        ax.text(0.5, 0.5, "No prioritized targets met criteria", ha="center", va="center", fontsize=11)
        ax.axis("off")
        fig.savefig(out_png, dpi=300, bbox_inches="tight")
        fig.savefig(out_svg, bbox_inches="tight")
        plt.close(fig)
        return "Figure 1.4B: No prioritized targets met the selected filtering criteria."

    top = top.iloc[::-1]
    y_labels = [
        f"{row['gene_symbol'] or row[gene_col]} ({row['uniprot_id']})"
        for _, row in top.iterrows()
    ]
    colors = [
        "#dc2626" if int(row["tier_num"]) == 1
        else "#d97706" if int(row["tier_num"]) == 2
        else "#2563eb"
        for _, row in top.iterrows()
    ]

    fig, ax = plt.subplots(figsize=(8.8, max(4.6, len(top) * 0.38)), dpi=300)
    bars = ax.barh(y_labels, top["priority_score"], color=colors, edgecolor="#0f172a", linewidth=0.6)
    for bar, (_, row) in zip(bars, top.iterrows()):
        sc_val = float(row["priority_score"])
        lfc_val = float(row["log2FoldChange"])
        tm_txt = "GPI" if bool(row["is_gpi_anchored"]) and int(row["transmembrane_helices"]) == 0 else f"TM={int(row['transmembrane_helices'])}"
        ax.text(
            sc_val + 0.015,
            bar.get_y() + bar.get_height() / 2,
            f"{sc_val:.3f} (LFC={lfc_val:+.2f}, {tm_txt})",
            va="center",
            ha="left",
            fontsize=8.0,
            color="#1e293b",
        )

    max_sc = float(top["priority_score"].max())
    ax.set_xlim(0.0, max(1.18, max_sc + 0.38))
    ax.set_xlabel("Bounded Composite Priority Score", fontsize=10.5, fontweight="bold")
    ax.set_title(
        f"Top 15 Prioritized Targets ({vaccine_context}, {target_class}) — Ranked by Composite Priority Score",
        fontsize=10.5,
        fontweight="bold",
        pad=12,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.4)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.4B: Top {len(top)} prioritized candidate targets (context={vaccine_context}, {target_mode}, "
        f"class={target_class}) ranked by bounded Composite Priority Score. Red = Tier 1 Cell Membrane (TM/GPI), "
        f"Amber = Tier 2 Secreted (Signal Peptide)."
    )


def format_target_records(df: pd.DataFrame, gene_col: str, k: int = 5) -> list[dict]:
    records = []
    for _, r in df.head(k).iterrows():
        records.append({
            "gene_symbol": str(r["gene_symbol"] or r[gene_col]),
            "uniprot_id": str(r["uniprot_id"]),
            "log2FoldChange": round(float(r["log2FoldChange"]), 4),
            "padj": float(f"{float(r['padj']):.4e}"),
            "tm_helices": int(r["transmembrane_helices"]),
            "max_ec_domain_len": int(r.get("max_ec_domain_len", 0)),
            "priority_score": round(float(r.get("priority_score", 0.0)), 4),
        })
    return records


def _write_fasta_from_df(df: pd.DataFrame, out_path: Path, gene_col: str) -> int:
    fasta_records = []
    for _, row in df.iterrows():
        seq = str(row["sequence"]).strip()
        if not seq:
            continue
        sym = row["gene_symbol"] or row[gene_col]
        header = (
            f">{row['uniprot_id']}|{sym}|tier={row['surface_tier']}|loc={row['surface_class']}|"
            f"TM={int(row['transmembrane_helices'])}|EC_max={int(row['max_ec_domain_len'])}|"
            f"log2FC={float(row['log2FoldChange']):.2f}|priority={float(row['priority_score']):.4f}"
        )
        wrapped = "\n".join(seq[k : k + 60] for k in range(0, len(seq), 60))
        fasta_records.append(f"{header}\n{wrapped}")
    out_path.write_text("\n".join(fasta_records) + ("\n" if fasta_records else ""), encoding="utf-8")
    return len(fasta_records)


def write_step1_4_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_4_metrics.json."""
    inp = metrics["inputs"]
    st = metrics["annotation_stats"]
    sm = metrics["scientific_methods"]
    weights = sm["priority_score_weights"]

    mem_bullets = "\n".join(
        f"  - **`{r['gene_symbol']}`** (`{r['uniprot_id']}`): `priority = {r['priority_score']:.4f}`, `log2FC = {r['log2FoldChange']:+.4f}`, `padj = {r['padj']:.2e}`, `TM = {r['tm_helices']}`, `EC_max = {r['max_ec_domain_len']} aa`"
        for r in st["top_5_cell_membrane_targets"]
    ) or "  - None identified."

    sec_bullets = "\n".join(
        f"  - **`{r['gene_symbol']}`** (`{r['uniprot_id']}`): `priority = {r['priority_score']:.4f}`, `log2FC = {r['log2FoldChange']:+.4f}`, `padj = {r['padj']:.2e}`"
        for r in st["top_5_secreted_targets"]
    ) or "  - None identified."

    warn_txt = "None (`0` warnings)." if not metrics["warnings"] else "; ".join(metrics["warnings"])

    md = f"""# Step 1.4: Topology-Aware Surfaceome Prioritization (`UniProtKB Swiss-Prot`)

## Scientific Rationale & Method
Because antibody-accessible vaccines and surface-targeted therapeutics require verified extracellular exposure, `{inp['input_degs_count']:,}` `{inp['direction_filter']}`-regulated differentially expressed genes (ID namespace: `{inp['detected_id_type']}`, NCBI Taxonomy ID: `{inp['taxon_id']}`, vaccine context: **`{inp['vaccine_context']}`**) were mapped against **UniProtKB Reviewed (Swiss-Prot)** entries. Strict topology rules stratified targets into **Tier 1** (`Transmembrane_Surface` requiring `TM >= 1` with `>= 1` `Extracellular` topological domain, or `GPI_Surface` via `Lipidation`/`KW-0336`), **Tier 2** (`Secreted_Extracellular` with confirmed `Signal` peptide and `TM == 0`), and **Excluded Tier 3** (`Peripheral_or_Intracellular_Membrane` / `Unconventional_or_Unverified_Secreted`). Candidates were ranked by the bounded Composite Priority Score (`{weights['lfc']}*lfc_norm + {weights['padj']}*padj_norm + {weights['expr']}*expr_norm + {weights['tier']}*tier_weight`; Tier 2 weight = `{weights['tier2_weight']}`).

## Key Deterministic Findings
- **Swiss-Prot Coverage & Topology Tiers:** **`{st['mapped_reviewed_swissprot']:,}`** of `{inp['input_degs_count']:,}` input DEGs (**`{st['mapping_rate_percent']}%`**) mapped to Reviewed Swiss-Prot proteins (`{st['unmapped_noncoding_or_trembl_excluded']:,}` unmapped loci audited in `step1_4_unmapped_degs.csv`). Topology tier counts: **Tier 1 Surface = `{st['tier1_surface_count']:,}`**, **Tier 2 Secreted = `{st['tier2_secreted_count']:,}`**, **Excluded Tier 3 = `{st['excluded_tier3_peripheral_count']:,}`** (`{st['fasta_sequences_exported']:,}` sequences exported to Stage 2).
- **Top 5 Tier 1 Cell-Membrane Surface Targets:**
{mem_bullets}
- **Top 5 Tier 2 Secreted / Extracellular Targets:**
{sec_bullets}

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | Warnings: {warn_txt}
- **Cache & Biotype Accounting:** UniProt human cache hit = `{sm['uniprot_cache']['cache_hit']}` (age = `{sm['uniprot_cache']['cache_age_days']}` days) | Unmapped DEG biotypes: `{st.get('unmapped_biotype_breakdown', {})}`.
"""
    out_path.write_text(md, encoding="utf-8")


def main():
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Stage 1.4: Topology-Aware Surfaceome Prioritization & FASTA Export"
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--degs", default=None, help="Significant DEGs CSV (default: <run_dir>/tables/step1_3_significant_degs.csv)")
    parser.add_argument("--direction", choices=["up", "down", "both"], default="up", help="DEG direction to annotate (default: up)")
    parser.add_argument("--target-mode", choices=["surfaceome", "all"], default="surfaceome", help="Prioritize surface/secreted targets or all annotated DEGs (default: surfaceome)")
    parser.add_argument("--target-class", choices=["all", "membrane_only", "secreted_only"], default="all", help="Sub-filter surfaceome targets (default: all)")
    parser.add_argument("--vaccine-context", choices=list(VALID_VACCINE_CONTEXTS), default="cancer_taa", help="Host-derived vaccine context (default: cancer_taa)")
    parser.add_argument("--tier1-only", action="store_true", help="Restrict step1_4_target_proteins.fasta to Tier 1 membrane/GPI targets only")
    parser.add_argument("--taxon-id", type=int, default=None, help="NCBI Taxonomy ID (auto-detected from Step 0.0; fallback: 9606)")
    parser.add_argument("--max-fasta", type=int, default=None, help="Optional cap on top prioritized protein sequences exported to FASTA")
    parser.add_argument("--cache-ttl-days", type=int, default=30, help="Local human Swiss-Prot cache TTL in days (default: 30)")
    parser.add_argument("--refresh-uniprot-cache", action="store_true", help="Force refresh of local human Swiss-Prot cache")
    parser.add_argument("--uniprot-cache-path", default=str(DEFAULT_HUMAN_CACHE), help="Override path to compressed human Swiss-Prot cache")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    cache_dir = run_dir / "cache"
    for d in (tables_dir, figures_dir, metrics_dir, cache_dir):
        d.mkdir(parents=True, exist_ok=True)

    degs_path = Path(args.degs) if args.degs else (tables_dir / "step1_3_significant_degs.csv")
    if not degs_path.exists():
        sys.exit(f"ERROR: Significant DEGs file not found: {degs_path}")

    taxon_id = resolve_taxon_id(run_dir, args.taxon_id)
    warnings_list: list[str] = []
    fallbacks_used: list[str] = []
    api_stats = {"api_retries": 0, "failed_batches": 0, "gene_name_fallback_hits": 0}

    degs_df = pd.read_csv(degs_path)
    gene_col = degs_df.columns[0]
    degs_df[gene_col] = degs_df[gene_col].astype(str).str.strip()

    lfc_filter_col = "log2FoldChange_shrunk" if ("log2FoldChange_shrunk" in degs_df.columns and degs_df["log2FoldChange_shrunk"].notna().any()) else "log2FoldChange"
    if args.direction == "up":
        sub_df = degs_df.loc[degs_df[lfc_filter_col] > 0].copy()
    elif args.direction == "down":
        sub_df = degs_df.loc[degs_df[lfc_filter_col] < 0].copy()
    else:
        sub_df = degs_df.copy()

    if sub_df.empty:
        sys.exit(f"ERROR: No DEGs found for direction='{args.direction}' in {degs_path}.")

    has_input_symbol = "gene_symbol" in sub_df.columns and gene_col != "gene_symbol"
    if has_input_symbol:
        sub_df = sub_df.rename(columns={"gene_symbol": "_input_gene_symbol"})

    raw_ids = list(dict.fromkeys(sub_df[gene_col].tolist()))
    from_db = detect_id_type(raw_ids)
    query_ids = clean_ensembl_ids(raw_ids) if from_db == "Ensembl" else raw_ids
    sub_df["_query_id"] = clean_ensembl_ids(sub_df[gene_col].tolist()) if from_db == "Ensembl" else sub_df[gene_col]

    print(f"[Step 1.4] Context={args.vaccine_context} | ID={from_db} | Mapping {len(query_ids):,} {args.direction}-DEGs (Taxon {taxon_id})...")

    best_hits: dict[str, dict] = {}
    cache_telemetry = {
        "cache_path": args.uniprot_cache_path,
        "cache_hit": False,
        "cache_age_days": None,
        "cache_schema_version": CACHE_SCHEMA_VERSION,
        "stream_refreshed": False,
    }
    human_cache: dict | None = None
    if taxon_id == 9606:
        human_cache, cache_telemetry = load_or_build_human_uniprot_cache(
            Path(args.uniprot_cache_path),
            ttl_days=args.cache_ttl_days,
            refresh=args.refresh_uniprot_cache,
        )
        if human_cache is not None:
            best_hits = lookup_in_human_cache(human_cache, query_ids, from_db)

    missing_after_cache = [q for q in query_ids if q not in best_hits]
    if human_cache is None and missing_after_cache:
        fallbacks_used.append("uniprot_rest_chunked_idmapping")
        best_hits.update(query_uniprot_batches(missing_after_cache, from_db, taxon_id, api_stats))

    # Secondary fallback via official Gene Symbol for unmapped GeneID/Ensembl rows
    if has_input_symbol and from_db in ("GeneID", "Ensembl"):
        unmapped_rows = sub_df.loc[~sub_df["_query_id"].isin(best_hits)]
        sym_to_qids: dict[str, list[str]] = {}
        noncoding_pat = re.compile(r"^(LOC\d+|LINC\d+|MIR\d+|SNORD\d+|SNORA\d+|RNU\d+|RN7S)", re.IGNORECASE)
        for _, r in unmapped_rows.iterrows():
            sym = str(r["_input_gene_symbol"]).strip()
            qid = str(r["_query_id"]).strip()
            if sym and sym.lower() not in ("nan", "none") and not re.fullmatch(r"\d+", sym) and not noncoding_pat.match(sym):
                sym_to_qids.setdefault(sym, []).append(qid)
        if sym_to_qids:
            fb_hits: dict[str, dict] = {}
            if human_cache is not None:
                fb_hits = lookup_in_human_cache(human_cache, list(sym_to_qids.keys()), "Gene_Name")
            else:
                try:
                    fb_hits = query_uniprot_batches(list(sym_to_qids.keys()), "Gene_Name", taxon_id, api_stats)
                except Exception as exc:
                    warnings_list.append(f"Optional secondary Gene_Name UniProt fallback skipped after retries: {exc}")
            for sym_key, parsed_entry in fb_hits.items():
                for qid in sym_to_qids.get(sym_key, []):
                    if qid not in best_hits:
                        best_hits[qid] = parsed_entry
                        api_stats["gene_name_fallback_hits"] += 1

    if api_stats["gene_name_fallback_hits"] > 0:
        fallbacks_used.append(f"uniprot_gene_name_fallback (n={api_stats['gene_name_fallback_hits']})")

    if not best_hits:
        sys.exit(
            f"ERROR: UniProtKB returned 0 Reviewed Swiss-Prot matches for taxon {taxon_id}. "
            f"Check --taxon-id or gene ID format."
        )

    # Audit unmapped DEGs + resolve biotypes
    unmapped_sub = sub_df.loc[~sub_df["_query_id"].isin(best_hits)].copy()
    unmapped_df = resolve_unmapped_biotypes(unmapped_sub, gene_col, from_db, cache_dir)
    unmapped_csv = tables_dir / "step1_4_unmapped_degs.csv"
    unmapped_df.to_csv(unmapped_csv, index=False)
    unmapped_biotype_breakdown = (
        {str(k): int(v) for k, v in unmapped_df["biotype"].value_counts().items()}
        if not unmapped_df.empty
        else {}
    )

    mapped_df = pd.DataFrame.from_dict(best_hits, orient="index")
    mapped_df.index.name = "_query_id"
    mapped_df = mapped_df.reset_index()

    annot_df = sub_df.merge(mapped_df, on="_query_id", how="inner").drop(columns=["_query_id"])
    if has_input_symbol:
        annot_df["gene_symbol"] = np.where(
            annot_df["gene_symbol"].fillna("").astype(str).str.strip() != "",
            annot_df["gene_symbol"],
            annot_df["_input_gene_symbol"],
        )
        annot_df = annot_df.drop(columns=["_input_gene_symbol"])

    annot_df = compute_composite_priority_scores(annot_df, args.vaccine_context)
    annot_df = apply_vaccine_context_annotations(annot_df, args.vaccine_context)
    annot_df = annot_df.sort_values(by=["priority_score", "padj"], ascending=[False, True])

    tier1_df = annot_df.loc[annot_df["tier_num"] == 1].copy()
    tier2_df = annot_df.loc[annot_df["tier_num"] == 2].copy()
    excluded_tier3_df = annot_df.loc[annot_df["tier_num"] == 3].copy()

    if args.target_mode == "surfaceome":
        if args.target_class == "membrane_only" or args.tier1_only:
            targets_df = tier1_df.copy()
        elif args.target_class == "secreted_only":
            targets_df = tier2_df.copy()
        else:
            targets_df = annot_df.loc[annot_df["tier_num"].isin([1, 2])].copy()

        if targets_df.empty:
            warnings_list.append(
                f"No targets matched target_mode='surfaceome' with target_class='{args.target_class}'; falling back to all annotated DEGs."
            )
            fallbacks_used.append("surfaceome_empty_fallback_all_annotated")
            targets_df = annot_df.copy()
    else:
        targets_df = annot_df.copy()

    targets_df = targets_df.sort_values(by=["priority_score", "padj"], ascending=[False, True])

    # Export CSVs
    annot_csv = tables_dir / "step1_4_annotated_degs.csv"
    targets_csv = tables_dir / "step1_4_prioritized_surface_targets.csv"
    excluded_t3_csv = tables_dir / "step1_4_excluded_tier3_membrane_unverified.csv"
    excluded_csv = tables_dir / "step1_4_excluded_peripheral_membrane.csv"
    sasp_csv = tables_dir / "step1_4_senolytic_sasp_tier2.csv"

    annot_df.drop(columns=["sequence"]).to_csv(annot_csv, index=False)
    targets_df.drop(columns=["sequence"]).to_csv(targets_csv, index=False)
    excluded_tier3_df.drop(columns=["sequence"]).to_csv(excluded_t3_csv, index=False)
    # Compatibility copy until report_builder.py and tests are updated in Batch S1-v2-B
    excluded_tier3_df.drop(columns=["sequence"]).to_csv(excluded_csv, index=False)

    extra_tables = [str(targets_csv), str(annot_csv), str(excluded_t3_csv), str(excluded_csv), str(unmapped_csv)]
    if args.vaccine_context == "senolytic":
        tier2_df.drop(columns=["sequence"]).to_csv(sasp_csv, index=False)
        extra_tables.append(str(sasp_csv))

    # Export Stage 2 Handoff FASTAs (combined backward-compatible + separate Tier 1 / Tier 2)
    fasta_path = tables_dir / "step1_4_target_proteins.fasta"
    tier1_fasta_path = tables_dir / "step1_4_tier1_surface_targets.fasta"
    tier2_fasta_path = tables_dir / "step1_4_tier2_secreted_targets.fasta"

    export_df = targets_df.head(args.max_fasta) if (args.max_fasta is not None and args.max_fasta > 0) else targets_df
    n_exported = _write_fasta_from_df(export_df, fasta_path, gene_col)
    n_tier1_fasta = _write_fasta_from_df(tier1_df, tier1_fasta_path, gene_col)
    n_tier2_fasta = _write_fasta_from_df(tier2_df, tier2_fasta_path, gene_col)

    # Generate 300 DPI PNG + editable SVG Figures
    loc_fig = "step1_4_subcellular_localization.png"
    loc_svg = "step1_4_subcellular_localization.svg"
    top_fig = "step1_4_top_surface_targets.png"
    top_svg = "step1_4_top_surface_targets.svg"
    cap_loc = plot_localization_summary(annot_df, figures_dir / loc_fig, figures_dir / loc_svg, args.direction)
    cap_top = plot_top_targets(
        targets_df, figures_dir / top_fig, figures_dir / top_svg,
        args.target_mode, args.target_class, gene_col, args.vaccine_context,
    )
    merge_captions(figures_dir, {loc_fig: cap_loc, top_fig: cap_top})

    n_input = len(query_ids)
    n_mapped = len(annot_df)
    n_membrane = len(tier1_df)
    n_secreted = len(tier2_df)
    n_excluded_t3 = len(excluded_tier3_df)
    n_surface_total = n_membrane + n_secreted

    top_5_targets = [
        f"{r['gene_symbol'] or r[gene_col]} ({r['uniprot_id']})"
        for _, r in targets_df.head(5).iterrows()
    ]
    top_5_membrane = format_target_records(tier1_df, gene_col, k=5)
    top_5_secreted = format_target_records(tier2_df, gene_col, k=5)

    qc_status = "PASS" if n_exported > 0 else "WARN"
    metrics = {
        "step": "1.4_target_annotation_surfaceome_prioritization",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 04_target_prioritization.py. Do not manually edit.",
        "scientific_methods": {
            "annotation_database": "UniProtKB Reviewed (Swiss-Prot) canonical entries",
            "surfaceome_classification": (
                "Tier 1: Cell/Plasma membrane AND (TM >= 1 with >= 1 Extracellular domain, OR GPI-anchor); "
                "Tier 2: Secreted/Extracellular with Signal Peptide (TM == 0); "
                "Tier 3 Excluded: Peripheral/Intracellular membrane or Unverified Secreted"
            ),
            "target_mode": args.target_mode,
            "target_class": args.target_class,
            "vaccine_context": args.vaccine_context,
            "priority_score_weights": MODE_WEIGHTS[args.vaccine_context],
            "uniprot_cache": cache_telemetry,
            "uniprot_api_stats": api_stats,
        },
        "inputs": {
            "degs_file": str(degs_path),
            "detected_id_type": from_db,
            "direction_filter": args.direction,
            "target_class": args.target_class,
            "vaccine_context": args.vaccine_context,
            "tier1_only": bool(args.tier1_only),
            "taxon_id": taxon_id,
            "input_degs_count": n_input,
            "max_fasta_cap": args.max_fasta if (args.max_fasta is not None and args.max_fasta > 0) else "ALL",
        },
        "annotation_stats": {
            "mapped_reviewed_swissprot": n_mapped,
            "unmapped_noncoding_or_trembl_excluded": max(0, n_input - n_mapped),
            "unmapped_biotype_breakdown": unmapped_biotype_breakdown,
            "mapping_rate_percent": round((n_mapped / n_input) * 100.0, 2) if n_input else 0.0,
            "tier1_surface_count": n_membrane,
            "tier2_secreted_count": n_secreted,
            "excluded_tier3_peripheral_count": n_excluded_t3,
            "cell_membrane_proteins": n_membrane,
            "secreted_extracellular_proteins": n_secreted,
            "total_surface_accessible_targets": n_surface_total,
            "selected_targets_matching_class": len(targets_df),
            "fasta_sequences_exported": n_exported,
            "tier1_fasta_exported": n_tier1_fasta,
            "tier2_fasta_exported": n_tier2_fasta,
            "top_5_prioritized_targets": top_5_targets,
            "top_5_cell_membrane_targets": top_5_membrane,
            "top_5_secreted_targets": top_5_secreted,
        },
        "outputs": {
            "annotated_degs_table": str(annot_csv),
            "prioritized_targets_table": str(targets_csv),
            "excluded_tier3_table": str(excluded_t3_csv),
            "excluded_peripheral_table": str(excluded_csv),
            "unmapped_degs_table": str(unmapped_csv),
            "stage2_handoff_fasta": str(fasta_path),
            "tier1_surface_fasta": str(tier1_fasta_path),
            "tier2_secreted_fasta": str(tier2_fasta_path),
            "tables": extra_tables,
            "figures": [loc_fig, top_fig],
            "figure_captions": {loc_fig: cap_loc, top_fig: cap_top},
            "svg_figures": [loc_svg, top_svg],
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("1.4", metrics, run_dir, figure_captions={loc_fig: cap_loc, top_fig: cap_top})
    except Exception as exc:
        metrics["warnings"].append(f"Literature grounding skipped: {exc}")

    metrics["execution_telemetry"] = build_execution_telemetry(
        started_at_utc=started_at_utc,
        ended_at_utc=utc_now_iso(),
        elapsed_seconds=time.monotonic() - t0,
        cli_args=vars(args),
        warnings=metrics["warnings"],
        fallbacks_used=fallbacks_used,
        input_files=[degs_path],
    )

    metrics_path = metrics_dir / "step1_4_metrics.json"
    summary_path = metrics_dir / "step1_4_summary.md"
    write_json_atomic(metrics_path, metrics)
    write_step1_4_summary(metrics, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    step_status = "COMPLETED_WITH_WARNINGS" if (qc_status == "WARN" or metrics["warnings"]) else "COMPLETED"
    update_step_state(
        run_dir,
        "step1_4",
        step_status,
        config_hash=metrics["execution_telemetry"]["config_hash"],
        warnings_count=len(metrics["warnings"]),
        metrics_path=str(metrics_path),
        note=f"context={args.vaccine_context}, Tier1={n_membrane}, Tier2={n_secreted}, ExclT3={n_excluded_t3}",
    )

    print(
        f"[Step 1.4] Status: {qc_status} | Context: {args.vaccine_context} | Mapped: {n_mapped:,}/{n_input:,} | "
        f"Tier1={n_membrane:,} | Tier2={n_secreted:,} | ExcludedT3={n_excluded_t3:,} | Exported: {n_exported:,}"
    )
    print(f"[Step 1.4] Exported {n_exported} sequences -> {fasta_path}")
    print(f"[Step 1.4] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()
