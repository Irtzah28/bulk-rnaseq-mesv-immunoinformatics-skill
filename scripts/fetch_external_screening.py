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

Unqueried columns (e.g., VaxiJen antigenicity, ToxinPred toxicity, ProtParam) are left blank
so downstream scripts retain their deterministic local evaluations via --fill-missing-local / fallback.
"""

from __future__ import annotations

import argparse
import csv
import html
import io
import re
import time
import urllib.parse
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import requests

ALLERCATPRO_URL = "https://allercatpro.bii.a-star.edu.sg/cgi-bin/allergy2newblastD.pl"
IEDB_PIPELINE_URL = "https://api-nextgen-tools.iedb.org/api/v1/pipeline"
USER_AGENT = "mesv-bio-skill/external-screening-fetcher"


def parse_fasta(fasta_path: Path) -> List[Tuple[str, str]]:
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

    if not records:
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


def _normalize_allercatpro_row(raw_row: Dict[str, str]) -> Dict[str, Any]:
    result_raw = raw_row.get("Result", "").strip()
    comment = raw_row.get("Comment", "").strip()
    best_hit = raw_row.get("Best known allergen hit name", "").strip()
    lin80_raw = raw_row.get("% identity linear 80 aa window", "").strip()
    epi3d_raw = raw_row.get("% identity 3D epitope", "").strip()

    res_l = result_raw.lower()
    verdict = "Non-Allergen" if "no evidence" in res_l else "Allergen"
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
) -> Dict[str, Dict[str, Any]]:
    """
    Query AllerCatPro 2.0 via multipart FASTA upload in batches of up to `batch_size` (50).
    `records` must contain (clean_single_token_id, sequence).
    Returns mapping {seq_id: normalized_result_dict}.
    """
    results: Dict[str, Dict[str, Any]] = {}
    headers = {"User-Agent": USER_AGENT}

    for start in range(0, len(records), batch_size):
        chunk = list(records[start : start + batch_size])
        fasta_payload = "".join(f">{seq_id}\n{seq}\n" for seq_id, seq in chunk).encode("utf-8")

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

                if len(parsed_rows) < len(chunk):
                    raise RuntimeError(
                        f"AllerCatPro 2.0 returned {len(parsed_rows)} rows for {len(chunk)} input sequences."
                    )
                break
            except Exception as exc:
                last_err = exc
                if attempt < retries:
                    time.sleep(2.0 * attempt)

        if len(parsed_rows) < len(chunk):
            raise RuntimeError(f"AllerCatPro 2.0 query failed after {retries} attempts: {last_err}")

        by_name: Dict[str, Dict[str, str]] = {}
        for row in parsed_rows:
            pname = row.get("Protein", "").strip().lstrip(">")
            if pname and pname not in by_name:
                by_name[pname] = row

        for idx, (seq_id, _) in enumerate(chunk):
            matched_row = by_name.get(seq_id)
            if matched_row is None:
                matched_row = by_name.get(seq_id.split()[0])
            if matched_row is None and idx < len(parsed_rows):
                matched_row = parsed_rows[idx]
            if matched_row is None:
                raise RuntimeError(f"Could not map AllerCatPro 2.0 result row for {seq_id}")
            results[seq_id] = _normalize_allercatpro_row(matched_row)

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
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def run_fetch(
    run_dir: Path,
    timeout: int = 120,
    poll_interval: float = 2.0,
    max_poll_seconds: int = 120,
    batch_size: int = 50,
) -> Dict[str, Any]:
    seq_dir = run_dir / "sequences"
    tables_dir = run_dir / "tables"
    tables_dir.mkdir(parents=True, exist_ok=True)

    # ── (a) Step 2.4 Constructs (3 sequences) ────────────────────────────────
    construct_fasta = seq_dir / "step2_3_mesv_constructs.fasta"
    construct_records = parse_fasta(construct_fasta)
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

    print(f"[Fetch] Querying AllerCatPro 2.0 for {len(construct_queries)} MESV constructs...", flush=True)
    acp_constructs = query_allercatpro(construct_queries, timeout=timeout, batch_size=batch_size)

    construct_rows: List[Dict[str, Any]] = []
    for cid, adj, length_aa in construct_meta:
        res = acp_constructs[cid]
        construct_rows.append(
            {
                "construct_id": cid,
                "adjuvant_name": adj,
                "length_aa": length_aa,
                "allergenicity_status": res["verdict"],
                "allergenicity_score": f"AllerCatPro={res['result']}; lin80={res['lin80_pct']}; 3d={res['epi3d_pct']}",
                "allergenicity_method": "AllerCatPro 2.0",
                "allercatpro_result": res["result"],
                "allercatpro_comment": res["comment"],
                "allercatpro_best_hit": res["best_hit"],
                "allercatpro_lin80_pct": res["lin80_pct"],
                "allercatpro_3d_pct": res["epi3d_pct"],
                "toxicity_status": "",
                "toxicity_score": "",
                "toxicity_method": "",
                "antigenicity_score": "",
                "antigenicity_status": "",
                "antigenicity_method": "",
                "instability_index": "",
                "aliphatic_index": "",
                "gravy": "",
                "molecular_weight_kda": "",
                "theoretical_pi": "",
            }
        )
    construct_out = tables_dir / "step2_4_external_server_scores.csv"
    write_csv(construct_out, list(construct_rows[0].keys()), construct_rows)

    # ── (b) Step 2.2c Selected Vaccine Epitopes (26 sequences) ───────────────
    epitope_fasta = seq_dir / "step2_2c_selected_vaccine_epitopes.fasta"
    epitope_records = parse_fasta(epitope_fasta)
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

    print(f"[Fetch] Querying AllerCatPro 2.0 for {len(epitope_queries)} selected vaccine epitopes...", flush=True)
    acp_epitopes = query_allercatpro(epitope_queries, timeout=timeout, batch_size=batch_size)

    print(
        f"[Fetch] Querying IEDB Next-Gen Class-I Immunogenicity for {len(mhci_peptides)} MHC-I peptides...",
        flush=True,
    )
    iedb_scores = query_iedb_mhci_immunogenicity(
        mhci_peptides,
        timeout=timeout,
        poll_interval=poll_interval,
        max_poll_seconds=max_poll_seconds,
    )

    epitope_rows: List[Dict[str, Any]] = []
    for eid, etype, pep, plen in epitope_meta:
        res = acp_epitopes[eid]
        iedb_sc = iedb_scores.get(pep)
        if iedb_sc is not None:
            ant_score_str = f"{iedb_sc:.5f}"
            ant_verdict = "Immunogenic" if iedb_sc > 0.0 else "Low_Immunogenicity"
            ant_method = "IEDB Next-Gen Class-I Immunogenicity (Calis et al. 2013)"
        else:
            ant_score_str = ""
            ant_verdict = ""
            ant_method = ""

        epitope_rows.append(
            {
                "epitope_id": eid,
                "epitope_type": etype,
                "epitope": pep,
                "length": plen,
                "antigenicity_score": ant_score_str,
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
                "toxicity_score": "",
                "toxicity_verdict": "",
                "toxicity_method": "",
            }
        )
    epitope_out = tables_dir / "step2_2c_external_server_scores.csv"
    write_csv(epitope_out, list(epitope_rows[0].keys()), epitope_rows)

    # ── (c) Step 2.1d Curated Priority Targets (15 sequences) ────────────────
    target_fasta = seq_dir / "step2_1d_curated_priority_targets.fasta"
    target_records = parse_fasta(target_fasta)
    target_queries: List[Tuple[str, str]] = []
    target_meta: List[Tuple[str, str, int]] = []
    for hdr, seq in target_records:
        parts = hdr.split("|")
        uid = parts[0].strip().upper()
        gene = parts[1].strip() if len(parts) >= 2 else uid
        target_queries.append((uid, seq))
        target_meta.append((uid, gene, len(seq)))

    print(f"[Fetch] Querying AllerCatPro 2.0 for {len(target_queries)} curated priority targets...", flush=True)
    acp_targets = query_allercatpro(target_queries, timeout=timeout, batch_size=batch_size)

    target_rows: List[Dict[str, Any]] = []
    for uid, gene, ecto_len in target_meta:
        res = acp_targets[uid]
        target_rows.append(
            {
                "uniprot_id": uid,
                "gene": gene,
                "ectodomain_len": ecto_len,
                "antigenicity_score": "",
                "antigenicity_verdict": "",
                "antigenicity_method": "",
                "allergen_score": f"{res['score_num']:.4f}",
                "allergen_verdict": res["verdict"],
                "allergenicity_method": "AllerCatPro 2.0",
                "allercatpro_result": res["result"],
                "allercatpro_comment": res["comment"],
                "allercatpro_best_hit": res["best_hit"],
                "allercatpro_lin80_pct": res["lin80_pct"],
                "allercatpro_3d_pct": res["epi3d_pct"],
                "toxicity_score": "",
                "toxicity_verdict": "",
                "toxicity_method": "",
            }
        )
    target_out = tables_dir / "step2_1c_external_server_scores.csv"
    write_csv(target_out, list(target_rows[0].keys()), target_rows)

    return {
        "construct_csv": construct_out,
        "construct_rows": construct_rows,
        "epitope_csv": epitope_out,
        "epitope_rows": epitope_rows,
        "target_csv": target_out,
        "target_rows": target_rows,
    }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Batch-query AllerCatPro 2.0 and IEDB Next-Gen Class-I Immunogenicity APIs."
    )
    parser.add_argument("--run-dir", required=True, help="Run directory (e.g. results/GSE50760_run).")
    parser.add_argument("--timeout", type=int, default=120, help="HTTP request timeout in seconds (default: 120).")
    parser.add_argument("--poll-interval", type=float, default=2.0, help="IEDB polling interval in seconds (default: 2.0).")
    parser.add_argument("--max-poll-seconds", type=int, default=120, help="Max IEDB polling duration in seconds (default: 120).")
    parser.add_argument("--allercatpro-batch-size", type=int, default=50, help="Max sequences per AllerCatPro 2.0 POST (default: 50).")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    summary = run_fetch(
        run_dir=Path(args.run_dir),
        timeout=args.timeout,
        poll_interval=args.poll_interval,
        max_poll_seconds=args.max_poll_seconds,
        batch_size=args.allercatpro_batch_size,
    )

    c_rows = summary["construct_rows"]
    e_rows = summary["epitope_rows"]
    t_rows = summary["target_rows"]

    print("\n=== External Screening Summary ===")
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
