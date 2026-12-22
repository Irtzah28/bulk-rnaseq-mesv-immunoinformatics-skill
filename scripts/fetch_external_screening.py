#!/usr/bin/env python3
"""
Batch HTTP fetcher for live public immunoinformatics web APIs:
  1. AllerCatPro 2.0 (https://allercatpro.bii.a-star.edu.sg/)
     - Step 2.4 constructs (step2_3_mesv_constructs.fasta) -> tables/step2_4_external_server_scores.csv
     - Step 2.2c selected epitopes (step2_2c_selected_vaccine_epitopes.fasta) -> tables/step2_2c_external_server_scores.csv
     - Step 2.1d curated priority targets (step2_1d_curated_priority_targets.fasta) -> tables/step2_1c_external_server_scores.csv
  2. IEDB Next-Gen API (https://api-nextgen-tools.iedb.org/api/v1/pipeline)
     - Class-I immunogenicity (Calis et al. 2013) for the MHC-I peptides in step2_2c_selected_vaccine_epitopes.fasta,
       merged into tables/step2_2c_external_server_scores.csv.

Unqueried columns are left blank (blank = not evaluated, never PASS): this
helper does NOT query VaxiJen/AllerTOP (Cloudflare-blocked to programmatic and
automated-browser clients; manual browser only, VaxiJen tumour >=0.4),
ANTIGENpro (SCRATCH https://scratch.proteomics.igb.uci.edu/, email-delivered,
probability >=0.5, different model from VaxiJen), ToxinPred2 (hybrid <=0.6
Non-Toxin) / ToxinPred v1 peptides (SVM <0.0), or Protein-Sol (PopAvrSol
0.45). IEDB Class-I immunogenicity was unreachable from the test VM on
2026-12-21 (epitope-prediction/population-coverage APIs worked); failures are
reported and completed sections persist. See SKILL.md "External Servers &
Options" and stage2_schema.EXTERNAL_SERVER_GUIDANCE.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import io
import json
import os
import re
import sys
import time
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import requests
from exit_codes import EXIT_CODE_EPILOG
from stage2_schema import external_guidance_lines

ALLERCATPRO_URL = "https://allercatpro.bii.a-star.edu.sg/cgi-bin/allergy2newblastD.pl"
IEDB_PIPELINE_URL = "https://api-nextgen-tools.iedb.org/api/v1/pipeline"
USER_AGENT = "mesv-bio-skill/external-screening-fetcher"

# B-14: fixed output schemas so empty sections still write header-only CSVs
# (previously construct_rows[0] crashed on empty input).
CONSTRUCT_FIELDS = [
    "construct_id", "adjuvant_name", "length_aa", "allergenicity_status",
    "allergenicity_score", "allergenicity_method", "allercatpro_result",
    "allercatpro_comment", "allercatpro_best_hit", "allercatpro_lin80_pct",
    "allercatpro_3d_pct", "toxicity_status", "toxicity_score",
    "toxicity_method", "antigenicity_score", "antigenicity_status",
    "antigenicity_method", "instability_index", "aliphatic_index", "gravy",
    "molecular_weight_kda", "theoretical_pi",
]
EPITOPE_FIELDS = [
    "epitope_id", "epitope_type", "epitope", "length", "antigenicity_score",
    "antigenicity_verdict", "antigenicity_method", "iedb_immunogenicity_score",
    "allergenicity_score", "allergenicity_verdict", "allergenicity_method",
    "allercatpro_result", "allercatpro_comment", "allercatpro_best_hit",
    "allercatpro_lin80_pct", "allercatpro_3d_pct", "toxicity_score",
    "toxicity_verdict", "toxicity_method",
]
TARGET_FIELDS = [
    "uniprot_id", "gene", "ectodomain_len", "antigenicity_score",
    "antigenicity_verdict", "antigenicity_method", "allergen_score",
    "allergen_verdict", "allergenicity_method", "allercatpro_result",
    "allercatpro_comment", "allercatpro_best_hit", "allercatpro_lin80_pct",
    "allercatpro_3d_pct", "toxicity_score", "toxicity_verdict",
    "toxicity_method",
]


def parse_fasta(fasta_path: Path, allow_empty: bool = False) -> List[Tuple[str, str]]:
    """Parse a FASTA file into a list of (header_without_gt, clean_uppercase_sequence)."""
    if not fasta_path.exists():
        raise FileNotFoundError(f"FASTA file not found: {fasta_path}")

    records: List[Tuple[str, str]] = []
    cur_header: str | None = None
    cur_seq: List[str] = []

    for line in fasta_path.read_text(encoding="utf-8-sig").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if cur_header is not None:
                seq = re.sub(r"\s+", "", "".join(cur_seq)).upper()
                if seq:
                    records.append((cur_header, seq))
            cur_header = s[1:].strip()
            cur_seq = []
        else:
            cur_seq.append(s)

    if cur_header is not None:
        seq = re.sub(r"\s+", "", "".join(cur_seq)).upper()
        if seq:
            records.append((cur_header, seq))

    if not records and not allow_empty:
        raise RuntimeError(f"No FASTA records found in {fasta_path}")
    return records


def _parse_float_pct(raw: str) -> float:
    """Extract float from strings like '42.5', '42.5%', or '-' (returning 0.0)."""
    s = str(raw or "").strip().rstrip("%").strip()
    if not s or s in {"-", "NA", "N/A", "nan", "none"}:
        return 0.0
    try:
        return round(float(s), 4)
    except ValueError:
        return 0.0


def _strip_tags(raw_html: str) -> str:
    text = re.sub(r"<[^>]+>", " ", raw_html)
    text = html.unescape(text)
    return re.sub(r"\s+", " ", text).strip()


def _parse_allercatpro_csv(csv_text: str) -> List[Dict[str, str]]:
    reader = csv.DictReader(io.StringIO(csv_text))
    rows: List[Dict[str, str]] = []
    for row in reader:
        if not row:
            continue
        rows.append({str(k).strip(): str(v or "").strip() for k, v in row.items() if k is not None})
    return rows


def _parse_allercatpro_html_table(html_text: str) -> List[Dict[str, str]]:
    m = re.search(r"<TABLE[^>]*tableSMS[^>]*>(.*?)</TABLE>", html_text, re.S | re.I)
    if not m:
        return []
    tr_blocks = re.findall(r"<TR[^>]*>(.*?)</TR>", m.group(1), re.S | re.I)
    parsed: List[Dict[str, str]] = []
    for tr in tr_blocks[2:]:
        cells = [_strip_tags(c) for c in re.findall(r"<T[HD][^>]*>(.*?)</T[HD]>", tr, re.S | re.I)]
        if len(cells) < 19:
            continue
        parsed.append(
            {
                "Protein": cells[1],
                "Sequence Length": cells[2],
                "Best known allergen hit name": cells[6],
                "% identity linear 80 aa window": cells[14],
                "% identity 3D epitope": cells[15],
                "Result": cells[17],
                "Comment": cells[18],
            }
        )
    return parsed


# Exact AllerCatPro verdict vocabulary (B-14). Anything outside these sets
# is ambiguous and must NOT be labelled Allergen (the old code treated any
# result not containing "no evidence" as Allergen): it becomes
# NOT_EVALUATED, which downstream exact-vocabulary ingest rejects
# fail-closed and which makes this helper exit non-zero.
_ALLERGEN_NON_ALLERGEN = {
    "no evidence", "no evidence of allergenicity", "non-allergen",
    "nonallergen", "not allergen",
}
_ALLERGEN_ALLERGEN = {
    "evidence", "weak evidence", "strong evidence",
    "evidence of allergenicity", "allergen", "allergenic",
}


def _normalize_allercatpro_row(raw_row: Dict[str, str]) -> Dict[str, Any]:
    result_raw = raw_row.get("Result", "").strip()
    comment = raw_row.get("Comment", "").strip()
    best_hit = raw_row.get("Best known allergen hit name", "").strip()
    lin80_raw = raw_row.get("% identity linear 80 aa window", "").strip()
    epi3d_raw = raw_row.get("% identity 3D epitope", "").strip()

    res_norm = " ".join(result_raw.lower().replace("_", "-").split()).rstrip(".")
    if res_norm in _ALLERGEN_NON_ALLERGEN:
        verdict = "Non-Allergen"
    elif res_norm in _ALLERGEN_ALLERGEN:
        verdict = "Allergen"
    else:
        verdict = "NOT_EVALUATED"
    score_num = _parse_float_pct(lin80_raw)

    return {
        "verdict": verdict,
        "score_num": score_num,
        "result": result_raw or "unknown",
        "comment": comment,
        "best_hit": best_hit,
        "lin80_pct": lin80_raw or "-",
        "epi3d_pct": epi3d_raw or "-",
    }


def query_allercatpro(
    records: Sequence[Tuple[str, str]],
    timeout: int = 120,
    batch_size: int = 50,
    retries: int = 3,
    on_batch=None,
) -> Dict[str, Dict[str, Any]]:
    """
    Query AllerCatPro 2.0 via multipart FASTA upload in batches of up to `batch_size` (50).
    `records` must contain (clean_single_token_id, sequence).
    Returns mapping {seq_id: normalized_result_dict}.

    Row mapping is EXACT by returned Protein ID (B-14): no position
    fallback -- a missing, duplicate, or unexpected ID is an error, since
    a position-mapped verdict could attach another sequence's allergen
    result to this one. ``on_batch(partial_results)`` is called after each
    completed batch so callers can persist incrementally.
    """
    if not records:
        return {}
    ids = [rid for rid, _ in records]
    dupes = sorted({i for i in ids if ids.count(i) > 1})
    if dupes:
        raise RuntimeError(f"Duplicate sequence ID(s) for AllerCatPro query: {dupes}")
    results: Dict[str, Dict[str, Any]] = {}
    headers = {"User-Agent": USER_AGENT}

    # B-18: the AllerCatPro server contaminates the LAST record of a
    # multipart batch (boundary bytes are read into it: reported length
    # exceeds the submitted sequence, e.g. 1136 -> 1150 aa, verified
    # 2026-12-21). Append a sacrificial dummy record per batch so the
    # contamination lands on it, and verify reported lengths below.
    dummy_id = "TRAILING_DUMMY_IGNORE"
    dummy_seq = "A" * 30
    for start in range(0, len(records), batch_size):
        chunk = list(records[start : start + batch_size])
        payload_records = chunk + [(dummy_id, dummy_seq)]
        fasta_payload = "".join(
            f">{seq_id}\n{seq}\n" for seq_id, seq in payload_records
        ).encode("utf-8")

        last_err: Exception | None = None
        parsed_rows: List[Dict[str, str]] = []

        for attempt in range(1, retries + 1):
            try:
                resp = requests.post(
                    ALLERCATPRO_URL,
                    files={"seqfile": ("batch.fasta", fasta_payload, "text/plain")},
                    data={"seq": ""},
                    headers=headers,
                    timeout=timeout,
                )
                resp.raise_for_status()

                csv_match = re.search(
                    r'href=["\']([^"\']*AllerCatPro2_prediction_\d+\.csv)["\']',
                    resp.text,
                    re.I,
                )
                if csv_match:
                    csv_url = urllib.parse.urljoin(resp.url, csv_match.group(1))
                    csv_resp = requests.get(csv_url, headers=headers, timeout=timeout)
                    csv_resp.raise_for_status()
                    parsed_rows = _parse_allercatpro_csv(csv_resp.text)

                if not parsed_rows:
                    parsed_rows = _parse_allercatpro_html_table(resp.text)

                if not parsed_rows:
                    raise RuntimeError("AllerCatPro 2.0 returned no result rows.")
                break
            except Exception as exc:
                last_err = exc
                parsed_rows = []
                if attempt < retries:
                    time.sleep(2.0 * attempt)

        if not parsed_rows:
            raise RuntimeError(f"AllerCatPro 2.0 query failed after {retries} attempts: {last_err}")

        by_name: Dict[str, Dict[str, str]] = {}
        for row in parsed_rows:
            pname = row.get("Protein", "").strip().lstrip(">").strip()
            if not pname:
                continue
            if pname in by_name:
                raise RuntimeError(
                    f"AllerCatPro 2.0 returned duplicate result rows for exact ID '{pname}'")
            by_name[pname] = row

        chunk_ids = [seq_id for seq_id, _ in chunk]
        by_name.pop(dummy_id, None)  # sacrificial B-18 dummy, never a result
        missing = [i for i in chunk_ids if i not in by_name]
        extra = sorted(set(by_name) - set(chunk_ids))
        if missing or extra:
            raise RuntimeError(
                "AllerCatPro 2.0 exact ID mapping failed "
                f"(missing={missing}, unexpected={extra}); refusing position fallback")

        # B-18 identity check: reported length must equal submitted length;
        # a mismatch means the server scored a different (contaminated)
        # sequence and the verdict cannot be trusted for this ID.
        for seq_id, seq in chunk:
            reported = str(by_name[seq_id].get("Sequence Length", "")).strip()
            if reported and reported.lstrip("-").isdigit() and int(reported) != len(seq):
                raise RuntimeError(
                    f"AllerCatPro 2.0 length mismatch for '{seq_id}': server "
                    f"reported {reported} aa vs submitted {len(seq)} aa; "
                    "refusing possibly contaminated verdict")
        batch_results = {seq_id: _normalize_allercatpro_row(by_name[seq_id])
                         for seq_id in chunk_ids}
        results.update(batch_results)
        if on_batch is not None:
            on_batch(batch_results)

    return results


def query_iedb_mhci_immunogenicity(
    peptides: Sequence[str],
    timeout: int = 120,
    poll_interval: float = 2.0,
    max_poll_seconds: int = 120,
    retries: int = 3,
) -> Dict[str, float]:
    """
    Query IEDB Next-Gen API (Class-I Immunogenicity, Calis et al. 2013) for a list of peptides.
    Returns mapping {PEPTIDE_UPPER: float_score}.
    """
    clean_peps = [p.strip().upper() for p in peptides if p.strip()]
    if not clean_peps:
        return {}

    min_len = min(len(p) for p in clean_peps)
    max_len = max(len(p) for p in clean_peps)
    payload = {
        "pipeline_id": "",
        "run_stage_range": [1, 1],
        "stages": [
            {
                "stage_number": 1,
                "tool_group": "mhci",
                "input_sequence_text": "\n".join(clean_peps),
                "input_parameters": {
                    "alleles": "HLA-A*02:01",
                    "peptide_length_range": [min_len, max_len],
                    "predictors": [{"type": "immunogenicity", "method": "immunogenicity"}],
                },
                "table_state": {"columns": {}},
            }
        ],
    }
    headers = {"User-Agent": USER_AGENT, "Content-Type": "application/json"}

    last_err: Exception | None = None
    results_uri = ""
    for attempt in range(1, retries + 1):
        try:
            resp = requests.post(IEDB_PIPELINE_URL, json=payload, headers=headers, timeout=timeout)
            resp.raise_for_status()
            body = resp.json()
            if body.get("errors"):
                raise RuntimeError(f"IEDB API returned errors: {body['errors']}")
            results_uri = str(body.get("results_uri") or "").strip()
            if not results_uri:
                raise RuntimeError(f"IEDB API response missing results_uri: {body}")
            break
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)

    if not results_uri:
        raise RuntimeError(f"Failed to submit job to IEDB Next-Gen API: {last_err}")

    deadline = time.monotonic() + max_poll_seconds
    result_json: Dict[str, Any] | None = None
    while time.monotonic() <= deadline:
        time.sleep(poll_interval)
        poll_resp = requests.get(results_uri, headers={"User-Agent": USER_AGENT}, timeout=timeout)
        poll_resp.raise_for_status()
        j = poll_resp.json()
        status = str(j.get("status") or "").strip().lower()
        if status == "done":
            result_json = j
            break
        if status in {"error", "failed"}:
            raise RuntimeError(f"IEDB Next-Gen job failed: {j}")

    if result_json is None:
        raise TimeoutError(f"IEDB Next-Gen job timed out after {max_poll_seconds}s ({results_uri})")

    results_list = (result_json.get("data") or {}).get("results") or []
    peptide_table = next((r for r in results_list if r.get("type") == "peptide_table"), None)
    if peptide_table is None:
        raise RuntimeError(f"IEDB Next-Gen response missing peptide_table: {result_json}")

    cols = [c.get("name") for c in peptide_table.get("table_columns") or []]
    if "peptide" not in cols or "score" not in cols:
        raise RuntimeError(f"Unexpected IEDB peptide_table columns: {cols}")
    pep_idx = cols.index("peptide")
    score_idx = cols.index("score")

    scores: Dict[str, float] = {}
    for row in peptide_table.get("table_data") or []:
        pep = str(row[pep_idx]).strip().upper()
        sc = float(row[score_idx])
        scores[pep] = round(sc, 5)

    missing = [p for p in clean_peps if p not in scores]
    if missing:
        raise RuntimeError(f"IEDB Next-Gen did not return immunogenicity scores for: {missing}")
    return scores


def write_csv(path: Path, fieldnames: Sequence[str], rows: Sequence[Dict[str, Any]]) -> None:
    """Atomically write CSV (temp file + os.replace), header even if empty."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    with tmp.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(fieldnames))
        writer.writeheader()
        for r in rows:
            writer.writerow({k: r.get(k, "") for k in fieldnames})
    os.replace(tmp, path)


# --- Incremental persistence / resume cache (B-14) -------------------------
# Each completed section (and each AllerCatPro batch within it) is written
# to cache/external_screening_cache.json atomically as soon as it arrives,
# keyed by section + sequence ID + SHA-256(sequence). A later crash cannot
# lose earlier work, and a rerun re-queries only missing/changed sequences
# (a changed sequence under the same ID invalidates its cached verdict).

def _seq_sha256(seq: str) -> str:
    return hashlib.sha256("".join(str(seq).split()).upper().encode()).hexdigest()


def _cache_path(run_dir: Path) -> Path:
    return run_dir / "cache" / "external_screening_cache.json"


def _load_cache(run_dir: Path) -> Dict[str, Any]:
    path = _cache_path(run_dir)
    if path.exists():
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return data
        except Exception:
            pass
    return {"version": 1, "allercatpro": {}, "iedb_immunogenicity": {}}


def _save_cache(run_dir: Path, cache: Dict[str, Any]) -> None:
    path = _cache_path(run_dir)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(cache, indent=2), encoding="utf-8")
    os.replace(tmp, path)


def _query_allercatpro_cached(
    section: str,
    queries: Sequence[Tuple[str, str]],
    run_dir: Path,
    cache: Dict[str, Any],
    timeout: int,
    batch_size: int,
) -> Dict[str, Dict[str, Any]]:
    """AllerCatPro results for a section, resuming from cache (B-14)."""
    section_cache = cache.setdefault("allercatpro", {}).setdefault(section, {})
    results: Dict[str, Dict[str, Any]] = {}
    missing: List[Tuple[str, str]] = []
    for rid, seq in queries:
        entry = section_cache.get(rid)
        if entry and entry.get("seq_sha256") == _seq_sha256(seq) and "result" in entry:
            results[rid] = entry["result"]
        else:
            missing.append((rid, seq))
    if missing:
        seq_by_id = dict(missing)

        def _persist_batch(batch_results: Dict[str, Dict[str, Any]]) -> None:
            for rid, res in batch_results.items():
                section_cache[rid] = {"seq_sha256": _seq_sha256(seq_by_id[rid]),
                                      "result": res}
            _save_cache(run_dir, cache)

        print(f"[Fetch] Querying AllerCatPro 2.0 for {len(missing)} {section} "
              f"({len(results)} cached)...", flush=True)
        fresh = query_allercatpro(missing, timeout=timeout, batch_size=batch_size,
                                  on_batch=_persist_batch)
        _persist_batch(fresh)  # in case a query impl does not call on_batch
        results.update(fresh)
    elif queries:
        print(f"[Fetch] AllerCatPro {section}: {len(results)} result(s) from cache.", flush=True)
    return results


def _load_records_optional(fasta_path: Path, label: str,
                           warnings: List[str]) -> List[Tuple[str, str]]:
    """Missing/empty section FASTA -> [] + warning, never a crash (B-14)."""
    if not fasta_path.exists():
        warnings.append(f"{label} FASTA not found ({fasta_path}); section skipped with header-only CSV.")
        return []
    records = parse_fasta(fasta_path, allow_empty=True)
    if not records:
        warnings.append(f"{label} FASTA empty ({fasta_path}); section skipped with header-only CSV.")
    return records


def run_fetch(
    run_dir: Path,
    timeout: int = 120,
    poll_interval: float = 2.0,
    max_poll_seconds: int = 120,
    batch_size: int = 50,
) -> Dict[str, Any]:
    """Fetch all external sections incrementally (B-14).

    Order is constructs -> epitopes (AllerCatPro) -> targets -> IEDB
    immunogenicity LAST, and each section's CSV + cache entry is persisted
    atomically as soon as it completes, so a crash in a later section
    never loses earlier results. Reruns resume from cache. Empty/missing
    section FASTAs produce header-only CSVs. Ambiguous allergen verdicts
    are persisted as NOT_EVALUATED and reported in summary["errors"]
    (main exits non-zero); they are never labelled Allergen.
    """
    seq_dir = run_dir / "sequences"
    tables_dir = run_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)
    cache = _load_cache(run_dir)
    warnings: List[str] = []
    errors: List[str] = []

    def _note_verdicts(section: str, results: Dict[str, Dict[str, Any]]) -> None:
        for rid, res in results.items():
            if res.get("verdict") == "NOT_EVALUATED":
                errors.append(
                    f"{section} {rid}: allergen verdict NOT_EVALUATED "
                    f"(unrecognized AllerCatPro result {res.get('result')!r})")

    # -- (a) Step 2.4 Constructs -------------------------------------------
    construct_records = _load_records_optional(
        seq_dir / "step2_3_mesv_constructs.fasta", "Constructs", warnings)
    construct_queries: List[Tuple[str, str]] = []
    construct_meta: List[Tuple[str, str, int]] = []
    for hdr, seq in construct_records:
        parts = hdr.split("|")
        cid = parts[0].strip()
        adj = "Unknown"
        for tok in parts[1:]:
            if tok.startswith("adjuvant="):
                adj = tok.split("=", 1)[1].strip()
                break
        construct_queries.append((cid, seq))
        construct_meta.append((cid, adj, len(seq)))

    acp_constructs = _query_allercatpro_cached(
        "constructs", construct_queries, run_dir, cache, timeout, batch_size)
    _note_verdicts("constructs", acp_constructs)
    construct_rows: List[Dict[str, Any]] = []
    for cid, adj, length_aa in construct_meta:
        res = acp_constructs[cid]
        construct_rows.append({
            "construct_id": cid, "adjuvant_name": adj, "length_aa": length_aa,
            "allergenicity_status": res["verdict"],
            "allergenicity_score": f"AllerCatPro={res['result']}; lin80={res['lin80_pct']}; 3d={res['epi3d_pct']}",
            "allergenicity_method": "AllerCatPro 2.0",
            "allercatpro_result": res["result"],
            "allercatpro_comment": res["comment"],
            "allercatpro_best_hit": res["best_hit"],
            "allercatpro_lin80_pct": res["lin80_pct"],
            "allercatpro_3d_pct": res["epi3d_pct"],
        })
    construct_out = tables_dir / "step2_4_external_server_scores.csv"
    write_csv(construct_out, CONSTRUCT_FIELDS, construct_rows)

    # -- (b) Step 2.2c Selected Vaccine Epitopes (AllerCatPro first) -------
    epitope_records = _load_records_optional(
        seq_dir / "step2_2c_selected_vaccine_epitopes.fasta", "Epitopes", warnings)
    epitope_queries: List[Tuple[str, str]] = []
    epitope_meta: List[Tuple[str, str, str, int]] = []
    mhci_peptides: List[str] = []
    for hdr, seq in epitope_records:
        eid = hdr.split("|")[0].strip()
        if eid.startswith("MHC-I_"):
            etype = "MHC-I"
            mhci_peptides.append(seq)
        elif eid.startswith("MHC-II_"):
            etype = "MHC-II"
        else:
            etype = "Linear-B-cell"
        epitope_queries.append((eid, seq))
        epitope_meta.append((eid, etype, seq, len(seq)))

    acp_epitopes = _query_allercatpro_cached(
        "epitopes", epitope_queries, run_dir, cache, timeout, batch_size)
    _note_verdicts("epitopes", acp_epitopes)

    iedb_cache = cache.setdefault("iedb_immunogenicity", {})

    def _cached_iedb_scores() -> Dict[str, float]:
        scores: Dict[str, float] = {}
        for pep in mhci_peptides:
            entry = iedb_cache.get(_seq_sha256(pep))
            if entry and entry.get("peptide") == pep.upper():
                scores[pep.upper()] = float(entry["score"])
        return scores

    def _build_epitope_rows(iedb_scores: Dict[str, float]) -> List[Dict[str, Any]]:
        rows: List[Dict[str, Any]] = []
        for eid, etype, pep, plen in epitope_meta:
            res = acp_epitopes[eid]
            iedb_sc = iedb_scores.get(pep.upper())
            if iedb_sc is not None:
                ant_score_str = f"{iedb_sc:.5f}"
                ant_verdict = "Immunogenic" if iedb_sc > 0.0 else "Low_Immunogenicity"
                ant_method = "IEDB Next-Gen Class-I Immunogenicity (Calis et al. 2013)"
            else:
                ant_score_str = ant_verdict = ant_method = ""
            rows.append({
                "epitope_id": eid, "epitope_type": etype, "epitope": pep,
                "length": plen, "antigenicity_score": ant_score_str,
                "antigenicity_verdict": ant_verdict,
                "antigenicity_method": ant_method,
                "iedb_immunogenicity_score": ant_score_str,
                "allergenicity_score": f"{res['score_num']:.4f}",
                "allergenicity_verdict": res["verdict"],
                "allergenicity_method": "AllerCatPro 2.0",
                "allercatpro_result": res["result"],
                "allercatpro_comment": res["comment"],
                "allercatpro_best_hit": res["best_hit"],
                "allercatpro_lin80_pct": res["lin80_pct"],
                "allercatpro_3d_pct": res["epi3d_pct"],
            })
        return rows

    epitope_out = tables_dir / "step2_2c_external_server_scores.csv"
    # Persist AllerCatPro epitope results BEFORE the IEDB query (B-14).
    epitope_rows = _build_epitope_rows(_cached_iedb_scores())
    write_csv(epitope_out, EPITOPE_FIELDS, epitope_rows)

    # -- (c) Step 2.1d Curated Priority Targets ----------------------------
    target_records = _load_records_optional(
        seq_dir / "step2_1d_curated_priority_targets.fasta", "Targets", warnings)
    target_queries: List[Tuple[str, str]] = []
    target_meta: List[Tuple[str, str, int]] = []
    for hdr, seq in target_records:
        parts = hdr.split("|")
        uid = parts[0].strip().upper()
        gene = parts[1].strip() if len(parts) >= 2 else uid
        target_queries.append((uid, seq))
        target_meta.append((uid, gene, len(seq)))

    acp_targets = _query_allercatpro_cached(
        "targets", target_queries, run_dir, cache, timeout, batch_size)
    _note_verdicts("targets", acp_targets)
    target_rows: List[Dict[str, Any]] = []
    for uid, gene, ecto_len in target_meta:
        res = acp_targets[uid]
        target_rows.append({
            "uniprot_id": uid, "gene": gene, "ectodomain_len": ecto_len,
            "allergen_score": f"{res['score_num']:.4f}",
            "allergen_verdict": res["verdict"],
            "allergenicity_method": "AllerCatPro 2.0",
            "allercatpro_result": res["result"],
            "allercatpro_comment": res["comment"],
            "allercatpro_best_hit": res["best_hit"],
            "allercatpro_lin80_pct": res["lin80_pct"],
            "allercatpro_3d_pct": res["epi3d_pct"],
        })
    target_out = tables_dir / "step2_1c_external_server_scores.csv"
    write_csv(target_out, TARGET_FIELDS, target_rows)

    # -- (d) IEDB immunogenicity LAST, only for uncached peptides ----------
    iedb_scores = _cached_iedb_scores()
    missing_peps = [p for p in mhci_peptides if p.upper() not in iedb_scores]
    if missing_peps:
        print(f"[Fetch] Querying IEDB Next-Gen Class-I Immunogenicity for "
              f"{len(missing_peps)} MHC-I peptides...", flush=True)
        fresh_scores = query_iedb_mhci_immunogenicity(
            missing_peps, timeout=timeout, poll_interval=poll_interval,
            max_poll_seconds=max_poll_seconds)
        for pep, score in fresh_scores.items():
            iedb_cache[_seq_sha256(pep)] = {"peptide": pep.upper(), "score": score}
        _save_cache(run_dir, cache)
        iedb_scores.update({k.upper(): v for k, v in fresh_scores.items()})
        epitope_rows = _build_epitope_rows(iedb_scores)
        write_csv(epitope_out, EPITOPE_FIELDS, epitope_rows)

    return {
        "construct_csv": construct_out,
        "construct_rows": construct_rows,
        "epitope_csv": epitope_out,
        "epitope_rows": epitope_rows,
        "target_csv": target_out,
        "target_rows": target_rows,
        "warnings": warnings,
        "errors": errors,
    }


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Batch-query AllerCatPro 2.0 and IEDB Next-Gen Class-I Immunogenicity APIs. "
        "Does NOT query VaxiJen/AllerTOP (Cloudflare, manual only), ANTIGENpro "
        "(email-delivered), ToxinPred2/v1, or Protein-Sol; those stay blank.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Run directory (e.g. results/GSE50760_run).")
    parser.add_argument("--timeout", type=int, default=120, help="HTTP request timeout in seconds (default: 120).")
    parser.add_argument("--poll-interval", type=float, default=2.0, help="IEDB polling interval in seconds (default: 2.0).")
    parser.add_argument("--max-poll-seconds", type=int, default=120, help="Max IEDB polling duration in seconds (default: 120).")
    parser.add_argument("--allercatpro-batch-size", type=int, default=50, help="Max sequences per AllerCatPro 2.0 POST (default: 50).")
    return parser.parse_args(argv)


def main(argv=None) -> int:
    args = parse_args(argv)
    try:
        summary = run_fetch(
            run_dir=Path(args.run_dir),
            timeout=args.timeout,
            poll_interval=args.poll_interval,
            max_poll_seconds=args.max_poll_seconds,
            batch_size=args.allercatpro_batch_size,
        )
    except Exception as exc:
        print(f"ERROR [Fetch] {exc} (completed sections are persisted; rerun resumes)",
              file=sys.stderr)
        return 1
    for warning in summary.get("warnings", []):
        print(f"[Fetch] WARNING: {warning}")
    if summary.get("errors"):
        for err in summary["errors"]:
            print(f"ERROR [Fetch] {err}", file=sys.stderr)
        return 1

    c_rows = summary["construct_rows"]
    e_rows = summary["epitope_rows"]
    t_rows = summary["target_rows"]

    print("\n=== External Screening Summary ===")
    for _line in external_guidance_lines("fetch_external_screening"):
        print(f"  * {_line}")
    print(
        f"1. Constructs ({len(c_rows)}): "
        f"{sum(1 for r in c_rows if r['allergenicity_status'] == 'Non-Allergen')}/{len(c_rows)} Non-Allergen "
        f"-> {summary['construct_csv']}"
    )
    for r in c_rows:
        print(
            f"   - {r['construct_id']} ({r['adjuvant_name']}): "
            f"{r['allergenicity_status']} | {r['allercatpro_result']} | {r['allercatpro_comment']}"
        )

    iedb_pop = [r for r in e_rows if r["iedb_immunogenicity_score"]]
    print(
        f"2. Selected Epitopes ({len(e_rows)}): "
        f"{sum(1 for r in e_rows if r['allergenicity_verdict'] == 'Non-Allergen')}/{len(e_rows)} Non-Allergen | "
        f"IEDB Class-I Immunogenicity populated={len(iedb_pop)} -> {summary['epitope_csv']}"
    )
    for r in iedb_pop:
        print(
            f"   - {r['epitope_id']} ({r['epitope']}): "
            f"IEDB_score={r['iedb_immunogenicity_score']} ({r['antigenicity_verdict']}), "
            f"AllerCatPro={r['allergenicity_verdict']} ({r['allercatpro_result']})"
        )

    print(
        f"3. Curated Priority Targets ({len(t_rows)}): "
        f"{sum(1 for r in t_rows if r['allergen_verdict'] == 'Non-Allergen')}/{len(t_rows)} Non-Allergen "
        f"-> {summary['target_csv']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
