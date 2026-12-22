#!/usr/bin/env python3
"""
Step 2.2a: Epitope Prediction (MHC-I, MHC-II, and Linear B-Cell) via IEDB Next-Gen API.

Official IEDB Next-Generation Tools API Standards Implemented:
1. Endpoint: POST https://api-nextgen-tools.iedb.org/api/v1/pipeline
   Polling: GET https://api-nextgen-tools.iedb.org/api/v1/results/{result_id}
2. Preflight Canary Verification:
   - Before submitting full datasets, executes a 20-aa dummy peptide canary check
     (`>canary_preflight\nACDEFGHIKLMNPQRSTVWY`) across `mhci`, `mhcii`, and `bcell_sequence`
     to confirm endpoint acceptance, payload schema, and response table columns.
3. MHC-I (`tool_group="mhci"`):
   - NetMHCpan-4.1 EL (`netmhcpan_el`), 27-allele human reference panel, 9-mer peptides,
     percentile rank <= 1.0%.
4. MHC-II (`tool_group="mhcii"`):
   - NetMHCIIpan EL (`netmhciipan_el`), 27-allele human reference panel, 15-mer peptides,
     contiguous 1-aa sliding window (`peptide_shift=1`), percentile rank <= 10.0%.
5. Linear B-Cell (`tool_group="bcell_sequence"`):
   - BepiPred-3.0 (`type="ml_based"`, `method="bepipred-3.0"`, `pred="vt_pred"`,
     `window_size=9`, `add_seq_len=False`), parsing `residue_table` (`bepipred_score`,
     `bepipred_assignment`) and `linear_epitope_table` (`bepipred3_score`).
6. Clean Deduplication & Per-Protein Yield Breakdown (No Artificial Top-N Truncation):
   - Exports ALL unique deduplicated epitopes (`step2_2a_unique_epitopes.csv` and
     `step2_2a_unique_epitopes.fasta`) directly to Step 2.2b for allergenicity, toxicity,
     human off-target mimicry, and antigenicity screening.
   - Generates `step2_2a_per_protein_summary.csv` detailing exact raw and unique epitope
     yields per parent protein across MHC-I, MHC-II, and Linear B-cell classes.
7. Fault-Tolerant Checkpointing + Parallel Workers:
   - Submits 1 protein per API job across parallel workers (default: 4) and saves each
     completed protein's hits to `cache/step2_2a/` for instant resume on interruption.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import re
import socket
import sys
import threading
import time
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from stage2_schema import (
    attach_stage2_telemetry,
    classify_failure_error,
    write_stage2_failure_metrics,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None


IEDB_NG_PIPELINE_URL = "https://api-nextgen-tools.iedb.org/api/v1/pipeline"
IEDB_NG_RESULTS_URL = "https://api-nextgen-tools.iedb.org/api/v1/results/{result_id}"
CANARY_FASTA = ">canary_preflight\nACDEFGHIKLMNPQRSTVWY\n"


class IEDBNetworkError(RuntimeError):
    """IEDB unreachable / transient HTTP failure (retry later). B-13."""
    error_class = "network"


class IEDBSchemaError(RuntimeError):
    """IEDB response/payload schema mismatch (fix parser/payload). B-13."""
    error_class = "schema"

# Standard 27-allele IEDB Global Reference Panel for MHC-I (>97% global population coverage)
DEFAULT_MHC_I_ALLELES: List[str] = [
    "HLA-A*01:01",
    "HLA-A*02:01",
    "HLA-A*02:03",
    "HLA-A*02:06",
    "HLA-A*03:01",
    "HLA-A*11:01",
    "HLA-A*23:01",
    "HLA-A*24:02",
    "HLA-A*26:01",
    "HLA-A*30:01",
    "HLA-A*30:02",
    "HLA-A*31:01",
    "HLA-A*32:01",
    "HLA-A*33:01",
    "HLA-A*68:01",
    "HLA-A*68:02",
    "HLA-B*07:02",
    "HLA-B*08:01",
    "HLA-B*15:01",
    "HLA-B*35:01",
    "HLA-B*40:01",
    "HLA-B*44:02",
    "HLA-B*44:03",
    "HLA-B*51:01",
    "HLA-B*53:01",
    "HLA-B*57:01",
    "HLA-B*58:01",
]

# Standard 27-allele IEDB Global Reference Panel for MHC-II (>99% global population coverage)
DEFAULT_MHC_II_ALLELES: List[str] = [
    "HLA-DRB1*01:01",
    "HLA-DRB1*03:01",
    "HLA-DRB1*04:01",
    "HLA-DRB1*04:05",
    "HLA-DRB1*07:01",
    "HLA-DRB1*08:02",
    "HLA-DRB1*09:01",
    "HLA-DRB1*11:01",
    "HLA-DRB1*12:01",
    "HLA-DRB1*13:02",
    "HLA-DRB1*15:01",
    "HLA-DRB3*01:01",
    "HLA-DRB3*02:02",
    "HLA-DRB4*01:01",
    "HLA-DRB5*01:01",
    "HLA-DQA1*05:01/DQB1*02:01",
    "HLA-DQA1*05:01/DQB1*03:01",
    "HLA-DQA1*03:01/DQB1*03:02",
    "HLA-DQA1*04:01/DQB1*04:02",
    "HLA-DQA1*01:01/DQB1*05:01",
    "HLA-DQA1*01:02/DQB1*06:02",
    "HLA-DPA1*02:01/DPB1*01:01",
    "HLA-DPA1*01:03/DPB1*02:01",
    "HLA-DPA1*01:03/DPB1*04:01",
    "HLA-DPA1*03:01/DPB1*04:02",
    "HLA-DPA1*02:01/DPB1*05:01",
    "HLA-DPA1*02:01/DPB1*14:01",
]


@dataclass
class FastaRecord:
    header: str
    seq_id: str
    sequence: str
    segment_id: str = ""
    parent_gene: str = ""


@dataclass
class RawPredictionHit:
    epitope_type: str  # MHC-I | MHC-II | Linear-B-cell
    parent_id: str
    parent_header: str
    epitope: str
    start: int
    end: int
    length: int
    allele: str
    score: float
    percentile_rank: Optional[float]
    threshold: Optional[float]
    predictor: str
    source_table: str
    segment_id: str = ""
    parent_gene: str = ""


@dataclass
class AggregatedEpitope:
    epitope_type: str
    epitope: str
    length: int
    parent_ids: List[str] = field(default_factory=list)
    segment_ids: List[str] = field(default_factory=list)
    parent_genes: List[str] = field(default_factory=list)
    parent_positions: List[str] = field(default_factory=list)
    alleles: List[str] = field(default_factory=list)
    scores: List[float] = field(default_factory=list)
    percentile_ranks: List[float] = field(default_factory=list)
    thresholds: List[float] = field(default_factory=list)
    predictor: str = ""
    composite_priority_score: float = 0.0
    rank_order: int = 0


UNIPROT_ACC_TOKEN_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
    re.IGNORECASE,
)


def _parse_parent_metadata(seq_id: str, header: str = "") -> Tuple[str, str, str, str]:
    """
    Extract (segment_id, parent_gene, uniprot_accession, gene_symbol) from FASTA seq_id/header.
    Supports multi-segment headers like `<GENE>_EC1|<UNIPROT>|parent_gene=<GENE>|...`
    as well as legacy `<UNIPROT>|<GENE>` headers.
    """
    src = header.strip() if header.strip() else seq_id.strip()
    parts = [p.strip() for p in re.split(r"[|\s]+", src) if p.strip()]
    seg_id = parts[0] if parts else seq_id.strip()
    parent_gene = ""
    acc = ""
    for p in parts:
        low = p.lower()
        if low.startswith("parent_gene=") and not parent_gene:
            parent_gene = p.split("=", 1)[1].strip()
        elif not acc and UNIPROT_ACC_TOKEN_RE.match(p):
            acc = p.upper()
    if not acc:
        if len(parts) >= 2 and "=" not in parts[1]:
            acc = parts[1]
        else:
            acc = seg_id
    if not parent_gene:
        if "_EC" in seg_id.upper():
            parent_gene = re.sub(r"_EC\d+$", "", seg_id, flags=re.IGNORECASE)
        elif len(parts) >= 2 and not UNIPROT_ACC_TOKEN_RE.match(parts[1]) and "=" not in parts[1]:
            parent_gene = parts[1]
        else:
            parent_gene = acc
    gene_symbol = parent_gene or acc
    return seg_id, parent_gene, acc, gene_symbol


def parse_fasta(fasta_path: Path) -> List[FastaRecord]:
    if not fasta_path.exists():
        raise FileNotFoundError(f"Input FASTA not found: {fasta_path}")
    records: List[FastaRecord] = []
    cur_header: Optional[str] = None
    cur_seq: List[str] = []

    with fasta_path.open("r", encoding="utf-8") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_header is not None:
                    seq_str = re.sub(r"[^A-Za-z]", "", "".join(cur_seq)).upper()
                    if seq_str:
                        sid = cur_header.split()[0]
                        seg_id, pg, _, _ = _parse_parent_metadata(sid, cur_header)
                        records.append(
                            FastaRecord(
                                header=cur_header,
                                seq_id=sid,
                                sequence=seq_str,
                                segment_id=seg_id,
                                parent_gene=pg,
                            )
                        )
                cur_header = line[1:].strip()
                cur_seq = []
            else:
                cur_seq.append(line)

    if cur_header is not None:
        seq_str = re.sub(r"[^A-Za-z]", "", "".join(cur_seq)).upper()
        if seq_str:
            sid = cur_header.split()[0]
            seg_id, pg, _, _ = _parse_parent_metadata(sid, cur_header)
            records.append(
                FastaRecord(
                    header=cur_header,
                    seq_id=sid,
                    sequence=seq_str,
                    segment_id=seg_id,
                    parent_gene=pg,
                )
            )
    return records


def build_single_fasta_payload(rec: FastaRecord, alias_id: str = "S001") -> str:
    """Use short alphanumeric FASTA header alias to avoid IEDB/BepiPred-3.0 header parsing issues."""
    safe_alias = re.sub(r"[^A-Za-z0-9_]", "", str(alias_id or "S001")) or "S001"
    lines: List[str] = [f">{safe_alias}"]
    for pos in range(0, len(rec.sequence), 80):
        lines.append(rec.sequence[pos : pos + 80])
    return "\n".join(lines) + "\n"


def parse_allele_list(arg_val: Optional[str], default_list: List[str]) -> List[str]:
    if not arg_val:
        return list(default_list)
    path_candidate = Path(arg_val)
    if path_candidate.exists() and path_candidate.is_file():
        items: List[str] = []
        for line in path_candidate.read_text(encoding="utf-8").splitlines():
            cleaned = line.strip()
            if cleaned and not cleaned.startswith("#"):
                items.extend([x.strip() for x in cleaned.split(",") if x.strip()])
        return items if items else list(default_list)
    items = [x.strip() for x in arg_val.split(",") if x.strip()]
    return items if items else list(default_list)


def parse_length_range(spec: str) -> Tuple[int, int]:
    cleaned = spec.strip()
    if "-" in cleaned:
        parts = cleaned.split("-", 1)
        lo, hi = int(parts[0].strip()), int(parts[1].strip())
    else:
        lo = hi = int(cleaned)
    if lo < 5 or hi < lo:
        raise ValueError(f"Invalid peptide length range: {spec}")
    return lo, hi


def _cache_key(prefix: str, rec: FastaRecord, params_sig: Dict[str, Any]) -> str:
    """Key checkpoint cache strictly by sequence + predictor/allele/length/threshold parameters (no header text)."""
    digest_src = json.dumps(
        {"seq": rec.sequence, "params": params_sig}, sort_keys=True
    ).encode("utf-8")
    digest = hashlib.sha256(digest_src).hexdigest()[:20]
    return f"{prefix}_{digest}.json"


def _load_cached_hits(cache_file: Path,
                      parent: Optional[FastaRecord] = None) -> Optional[List[RawPredictionHit]]:
    """Load cached hits. Cache is keyed by sequence+params (see _cache_key),
    so the same sequence under a different parent legitimately hits; hits
    are rebound to the current parent identity on load (B-13 resume)."""
    if not cache_file.exists():
        return None
    try:
        payload = json.loads(cache_file.read_text(encoding="utf-8"))
        raw_list = payload.get("hits", [])
        hits = [RawPredictionHit(**item) for item in raw_list]
    except Exception:
        return None
    if parent is not None:
        for h in hits:
            h.parent_id = parent.seq_id
            h.parent_header = parent.header
            h.segment_id = parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0]
            h.parent_gene = parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1]
    return hits


def _save_cached_hits(cache_file: Path, hits: Sequence[RawPredictionHit]) -> None:
    cache_file.parent.mkdir(parents=True, exist_ok=True)
    tmp_file = cache_file.with_name(
        f".{cache_file.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    payload = {"hits": [asdict(h) for h in hits]}
    tmp_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    tmp_file.replace(cache_file)


def http_json_request(
    url: str,
    payload: Optional[Dict[str, Any]] = None,
    timeout: float = 180,
    max_retries: int = 3,
    backoff_base: float = 2.0,
    deadline: Optional[float] = None,
) -> Dict[str, Any]:
    """Bounded-retry JSON request (B-13).

    Previously 8 attempts x 180 s timeouts burned ~19 min on an unreachable
    API. Defaults are now 3 attempts; the canary passes far tighter values
    plus an overall ``deadline`` (monotonic) that caps every attempt.
    Failures raise typed errors carrying ``error_class``.
    """
    headers = {
        "Accept": "application/json",
        "Content-Type": "application/json",
        "User-Agent": "MESV-Bio-Pipeline/2.2a (Immunoinformatics-Epitope-Prediction)",
    }
    data_bytes = json.dumps(payload).encode("utf-8") if payload is not None else None
    method = "POST" if payload is not None else "GET"
    max_retries = max(1, int(max_retries))

    for attempt in range(1, max_retries + 1):
        eff_timeout = timeout
        if deadline is not None:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise IEDBNetworkError(
                    f"IEDB request budget exhausted before attempt {attempt} for {url}")
            eff_timeout = min(float(timeout), remaining)
        try:
            req = Request(url=url, data=data_bytes, headers=headers, method=method)
            with urlopen(req, timeout=eff_timeout) as resp:
                raw_body = resp.read().decode("utf-8")
                return json.loads(raw_body)
        except HTTPError as exc:
            err_body = ""
            try:
                err_body = exc.read().decode("utf-8", errors="replace")[:500]
            except Exception:
                pass
            if exc.code in {408, 429, 500, 502, 503, 504}:
                if attempt < max_retries:
                    time.sleep(min(30.0, backoff_base * attempt))
                    continue
                raise IEDBNetworkError(
                    f"HTTP {exc.code} from {url} after {max_retries} attempts: {err_body}") from exc
            raise IEDBSchemaError(f"HTTP {exc.code} from {url}: {err_body}") from exc
        except json.JSONDecodeError as exc:
            if attempt < max_retries:
                time.sleep(min(30.0, backoff_base * attempt))
                continue
            raise IEDBSchemaError(f"Non-JSON response from {url}: {exc}") from exc
        except (URLError, TimeoutError, socket.timeout, OSError) as exc:
            if attempt < max_retries:
                wait_s = min(30.0, backoff_base * attempt)
                print(
                    f"[Step 2.2a] Network retry {attempt}/{max_retries} after {wait_s:.0f}s ({exc})...",
                    flush=True,
                )
                time.sleep(wait_s)
                continue
            raise IEDBNetworkError(
                f"Request failed after {max_retries} attempts for {url}: {exc}") from exc
    raise IEDBNetworkError(f"Unexpected HTTP failure for {url}")  # pragma: no cover


def run_iedb_pipeline_and_poll(
    pipeline_payload: Dict[str, Any],
    poll_interval: float = 4.0,
    max_wait_seconds: float = 2400,
    timeout: float = 180,
    max_retries: int = 3,
    backoff_base: float = 2.0,
    deadline: Optional[float] = None,
) -> Dict[str, Any]:
    submit_resp = http_json_request(
        url=IEDB_NG_PIPELINE_URL,
        payload=pipeline_payload,
        timeout=timeout,
        max_retries=max_retries,
        backoff_base=backoff_base,
        deadline=deadline,
    )
    result_id = submit_resp.get("result_id") or submit_resp.get("id")
    if not result_id:
        if "results" in submit_resp or "data" in submit_resp:
            return submit_resp
        raise IEDBSchemaError(f"IEDB API did not return a result_id: {submit_resp}")

    poll_url = IEDB_NG_RESULTS_URL.format(result_id=result_id)
    poll_deadline = time.monotonic() + max_wait_seconds
    if deadline is not None:
        poll_deadline = min(poll_deadline, deadline)
    while True:
        remaining = poll_deadline - time.monotonic()
        if remaining <= 0:
            raise IEDBNetworkError(
                f"IEDB job {result_id} timed out after {max_wait_seconds}s")
        res = http_json_request(url=poll_url, payload=None, timeout=timeout,
                                max_retries=max_retries, backoff_base=backoff_base,
                                deadline=poll_deadline)
        status = str(res.get("status", "")).lower()
        if status in {"done", "completed", "complete", "finished", "success"}:
            return res
        if status in {"error", "failed", "failure"}:
            raise IEDBSchemaError(f"IEDB job {result_id} failed: {res}")
        time.sleep(min(poll_interval, max(0.0, poll_deadline - time.monotonic())))


def _normalize_col_key(raw_col: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(raw_col).lower()).strip("_")


def _extract_tables_from_iedb_response(response_json: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    tables: Dict[str, Dict[str, Any]] = {}
    results_block = response_json.get("results") or response_json.get("data") or []
    if isinstance(results_block, dict):
        results_block = [results_block]

    def _register_table(obj: Dict[str, Any], fallback_name: str) -> None:
        cols = obj.get("table_columns") or obj.get("columns") or []
        rows = obj.get("table_data") or obj.get("data") or []
        if not rows:
            return
        t_name = str(obj.get("type") or obj.get("name") or fallback_name)
        t_lower = t_name.lower()
        col_names: List[str] = []
        for c in cols:
            raw_c = str(c.get("name") or c.get("id") or "") if isinstance(c, dict) else str(c)
            norm_c = _normalize_col_key(raw_c)
            if norm_c == "bepipred_score":
                col_names.append("score")
            elif norm_c == "bepipred_assignment":
                col_names.append("assignment")
            elif norm_c == "bepipred3_score" and "linear_epitope" in t_lower:
                col_names.append("mean_score")
            else:
                col_names.append(raw_c)
        if not col_names and isinstance(rows[0], dict):
            col_names = list(rows[0].keys())
        if col_names:
            tables[t_name] = {"type": t_name, "columns": col_names, "data": rows}

    for idx, item in enumerate(results_block):
        if not isinstance(item, dict):
            continue
        _register_table(item, f"table_{idx}")
        for sub_key in ("tables", "outputs", "results"):
            sub_val = item.get(sub_key)
            if isinstance(sub_val, list):
                for s_idx, sub_item in enumerate(sub_val):
                    if isinstance(sub_item, dict):
                        _register_table(sub_item, f"sub_{idx}_{s_idx}")
    return tables


def _row_to_dict(columns: List[str], row: Any) -> Dict[str, Any]:
    if isinstance(row, dict):
        return row
    if isinstance(row, (list, tuple)):
        return {columns[i]: row[i] for i in range(min(len(columns), len(row)))}
    return {}


def _safe_float(val: Any) -> Optional[float]:
    if val is None or val == "" or str(val).lower() in {"na", "nan", "none", "null", "-"}:
        return None
    try:
        num = float(val)
        return None if math.isnan(num) or math.isinf(num) else num
    except (ValueError, TypeError):
        return None


def _safe_int(val: Any, default: int = 0) -> int:
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return default


def _extract_percentile_and_score(row: Dict[str, Any], predictor: str) -> Tuple[Optional[float], Optional[float]]:
    pct_candidates = [
        row.get("percentile_rank"),
        row.get("percentile"),
        row.get(f"{predictor} percentile"),
        row.get(f"{predictor}_percentile"),
        row.get(f"{predictor}_percentile_rank"),
        row.get("median_binding_percentile"),
        row.get("overall median percentile"),
        row.get("global median percentile"),
        row.get("rank"),
    ]
    pct_rank: Optional[float] = None
    for cand in pct_candidates:
        pct_rank = _safe_float(cand)
        if pct_rank is not None:
            break

    if pct_rank is None:
        for k, v in row.items():
            kl = str(k).lower().strip()
            if "percentile" in kl or kl.endswith("rank"):
                pct_rank = _safe_float(v)
                if pct_rank is not None:
                    break

    score_candidates = [
        row.get("score"),
        row.get(f"{predictor} score"),
        row.get(f"{predictor}_score"),
        row.get("el_score"),
        row.get("binding_score"),
    ]
    score: Optional[float] = None
    for cand in score_candidates:
        score = _safe_float(cand)
        if score is not None:
            break

    if score is None:
        for k, v in row.items():
            kl = str(k).lower().strip()
            if (kl.endswith("score") or kl.endswith("_score")) and "ic50" not in kl:
                score = _safe_float(v)
                if score is not None:
                    break

    return pct_rank, score


def _build_mhci_payload(
    fasta_str: str,
    alleles: List[str],
    lo_len: int,
    hi_len: int,
    predictor: str,
) -> Dict[str, Any]:
    lengths = list(range(lo_len, hi_len + 1))
    return {
        "pipeline_id": "",
        "run_stage_rules": True,
        "run_stage_range": [1, 1],
        "stages": [
            {
                "stage_number": 1,
                "stage_type": "prediction",
                "tool_group": "mhci",
                "input_sequence_text": fasta_str,
                "input_parameters": {
                    "alleles": ",".join(alleles),
                    "peptide_length_range": [lo_len, hi_len],
                    "lengths": lengths,
                    "predictors": [{"type": "binding", "method": predictor}],
                },
            }
        ],
    }


def _build_mhcii_payload(
    fasta_str: str,
    alleles: List[str],
    lo_len: int,
    hi_len: int,
    peptide_shift: int,
    predictor: str,
) -> Dict[str, Any]:
    lengths = list(range(lo_len, hi_len + 1))
    return {
        "pipeline_id": "",
        "run_stage_rules": True,
        "run_stage_range": [1, 1],
        "stages": [
            {
                "stage_number": 1,
                "stage_type": "prediction",
                "tool_group": "mhcii",
                "input_sequence_text": fasta_str,
                "input_parameters": {
                    "alleles": ",".join(alleles),
                    "peptide_length_range": [lo_len, hi_len],
                    "lengths": lengths,
                    "peptide_shift": peptide_shift,
                    "predictors": [{"type": "binding", "method": predictor}],
                },
            }
        ],
    }


def _build_bcell_payload(
    fasta_str: str,
    window_size: int,
    scoring_mode: str = "vt_pred",
    add_seq_len: bool = False,
) -> Dict[str, Any]:
    return {
        "pipeline_id": "",
        "run_stage_rules": True,
        "run_stage_range": [1, 1],
        "stages": [
            {
                "stage_number": 1,
                "stage_type": "prediction",
                "tool_group": "bcell_sequence",
                "input_sequence_text": fasta_str,
                "input_parameters": {
                    "predictors": [
                        {
                            "type": "ml_based",
                            "method": "bepipred-3.0",
                            "pred": scoring_mode,
                            "window_size": window_size,
                            "add_seq_len": add_seq_len,
                        }
                    ]
                },
            }
        ],
    }


def run_api_preflight_canary(
    mhc_i_predictor: str,
    mhc_ii_predictor: str,
    bcell_window_size: int,
    timeout: float = 10,
    max_retries: int = 2,
    budget_seconds: float = 45,
    backoff_base: float = 1.0,
) -> None:
    """
    Fail-fast 20-aa dummy canary across `mhci`, `mhcii`, `bcell_sequence`
    (B-13). Defaults: 10 s per-request timeout, 2 attempts, 45 s TOTAL
    budget across all three groups -- an unreachable API fails in well
    under a minute instead of ~19 min, and the first failing group stops
    the canary (no point probing the other two on a dead endpoint).
    Configurable via --canary-timeout/--canary-attempts/
    --canary-budget-seconds (env IEDB_CANARY_*).
    """
    print("[Step 2.2a] Running IEDB Next-Gen API preflight canary check (20-aa dummy sequence)...", flush=True)
    deadline = time.monotonic() + max(1.0, float(budget_seconds))

    def _group(payload: Dict[str, Any]) -> Dict[str, Any]:
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise IEDBNetworkError(
                f"IEDB canary budget of {budget_seconds}s exhausted; API unreachable or too slow")
        return run_iedb_pipeline_and_poll(
            payload,
            poll_interval=2.0,
            max_wait_seconds=remaining,
            timeout=min(float(timeout), remaining),
            max_retries=max_retries,
            backoff_base=backoff_base,
            deadline=deadline,
        )

    # 1. Canary MHC-I
    resp_i = _group(_build_mhci_payload(CANARY_FASTA, ["HLA-A*02:01"], 9, 9, mhc_i_predictor))
    tables_i = _extract_tables_from_iedb_response(resp_i)
    if not tables_i:
        raise IEDBSchemaError(f"Preflight canary failed for MHC-I: no output tables parsed from {resp_i}")
    sample_row_i = _row_to_dict(next(iter(tables_i.values()))["columns"], next(iter(tables_i.values()))["data"][0])
    pct_i, _ = _extract_percentile_and_score(sample_row_i, mhc_i_predictor)
    if "peptide" not in sample_row_i or pct_i is None:
        raise IEDBSchemaError(f"Preflight canary failed for MHC-I: missing peptide/percentile in {sample_row_i}")

    # 2. Canary MHC-II
    resp_ii = _group(_build_mhcii_payload(CANARY_FASTA, ["HLA-DRB1*01:01"], 15, 15, 1, mhc_ii_predictor))
    tables_ii = _extract_tables_from_iedb_response(resp_ii)
    if not tables_ii:
        raise IEDBSchemaError(f"Preflight canary failed for MHC-II: no output tables parsed from {resp_ii}")
    sample_row_ii = _row_to_dict(next(iter(tables_ii.values()))["columns"], next(iter(tables_ii.values()))["data"][0])
    pct_ii, _ = _extract_percentile_and_score(sample_row_ii, mhc_ii_predictor)
    if "peptide" not in sample_row_ii or pct_ii is None:
        raise IEDBSchemaError(f"Preflight canary failed for MHC-II: missing peptide/percentile in {sample_row_ii}")

    # 3. Canary Linear B-Cell (`bcell_sequence` / `bepipred-3.0`)
    resp_b = _group(_build_bcell_payload(CANARY_FASTA, window_size=bcell_window_size))
    tables_b = _extract_tables_from_iedb_response(resp_b)
    if not tables_b:
        raise IEDBSchemaError(f"Preflight canary failed for B-cell: no output tables parsed from {resp_b}")
    has_residue_score = False
    for t_obj in tables_b.values():
        sample_b = _row_to_dict(t_obj["columns"], t_obj["data"][0])
        if "position" in sample_b and "score" in sample_b:
            has_residue_score = True
            break
    if not has_residue_score:
        raise IEDBSchemaError(f"Preflight canary failed for B-cell: residue score column not resolved in {tables_b.keys()}")

    print("[Step 2.2a] Preflight canary check PASSED across mhci, mhcii, and bcell_sequence.", flush=True)


def _predict_single_mhc_i(
    idx: int,
    total: int,
    parent: FastaRecord,
    alleles: List[str],
    length_range: Tuple[int, int],
    predictor: str,
    max_percentile_rank: float,
    timeout: int,
    max_wait_seconds: int,
    cache_dir: Path,
    no_cache: bool,
) -> Tuple[int, List[RawPredictionHit]]:
    lo_len, hi_len = length_range
    lengths = list(range(lo_len, hi_len + 1))
    params_sig = {
        "alleles": alleles,
        "lengths": lengths,
        "predictor": predictor,
        "cutoff": max_percentile_rank,
    }
    cache_file = cache_dir / _cache_key("mhci", parent, params_sig)
    if not no_cache:
        cached = _load_cached_hits(cache_file, parent)
        if cached is not None:
            print(
                f"[Step 2.2a] MHC-I [{idx}/{total}] {parent.seq_id}: {len(cached)} hits (cached)",
                flush=True,
            )
            return idx, cached

    print(
        f"[Step 2.2a] MHC-I [{idx}/{total}] submitting {parent.seq_id} ({len(parent.sequence)} aa)...",
        flush=True,
    )
    fasta_str = build_single_fasta_payload(parent, alias_id=f"S{idx:03d}")
    payload = _build_mhci_payload(fasta_str, alleles, lo_len, hi_len, predictor)
    resp = run_iedb_pipeline_and_poll(payload, max_wait_seconds=max_wait_seconds, timeout=timeout)
    tables = _extract_tables_from_iedb_response(resp)

    seq_hits: List[RawPredictionHit] = []
    for t_name, t_obj in tables.items():
        cols = t_obj["columns"]
        for raw_row in t_obj["data"]:
            row = _row_to_dict(cols, raw_row)
            peptide = str(row.get("peptide") or row.get("epitope") or "").strip().upper()
            if not peptide:
                continue
            allele = str(row.get("allele") or "").strip()

            pct_rank, score = _extract_percentile_and_score(row, predictor)
            if pct_rank is None or pct_rank > max_percentile_rank:
                continue

            start_pos = _safe_int(row.get("start"), 1)
            end_pos = _safe_int(row.get("end"), start_pos + len(peptide) - 1)
            seq_hits.append(
                RawPredictionHit(
                    epitope_type="MHC-I",
                    parent_id=parent.seq_id,
                    parent_header=parent.header,
                    epitope=peptide,
                    start=start_pos,
                    end=end_pos,
                    length=len(peptide),
                    allele=allele,
                    score=score if score is not None else max(0.0, 1.0 - (pct_rank / 100.0)),
                    percentile_rank=pct_rank,
                    threshold=max_percentile_rank,
                    predictor=predictor,
                    source_table=t_name,
                    segment_id=parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0],
                    parent_gene=parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1],
                )
            )
    _save_cached_hits(cache_file, seq_hits)
    print(f"[Step 2.2a] MHC-I [{idx}/{total}] {parent.seq_id}: {len(seq_hits)} hits", flush=True)
    return idx, seq_hits


def predict_mhc_class_i(
    records: Sequence[FastaRecord],
    alleles: List[str],
    length_range: Tuple[int, int],
    predictor: str,
    max_percentile_rank: float,
    timeout: int,
    max_wait_seconds: int,
    workers: int,
    cache_dir: Path,
    no_cache: bool,
) -> List[RawPredictionHit]:
    total = len(records)
    ordered_results: Dict[int, List[RawPredictionHit]] = {}
    executor = ThreadPoolExecutor(max_workers=max(1, workers))
    try:
        futures = [
            executor.submit(
                _predict_single_mhc_i,
                idx,
                total,
                parent,
                alleles,
                length_range,
                predictor,
                max_percentile_rank,
                timeout,
                max_wait_seconds,
                cache_dir,
                no_cache,
            )
            for idx, parent in enumerate(records, start=1)
        ]
        for fut in as_completed(futures):
            idx, seq_hits = fut.result()
            ordered_results[idx] = seq_hits
    except BaseException:
        # Completed proteins are already checkpointed to cache; cancel
        # pending submissions instead of burning retries on a dead API.
        for fut in futures:
            fut.cancel()
        raise
    finally:
        executor.shutdown(wait=True, cancel_futures=True)

    merged: List[RawPredictionHit] = []
    for idx in range(1, total + 1):
        merged.extend(ordered_results.get(idx, []))
    return merged


def _predict_single_mhc_ii(
    idx: int,
    total: int,
    parent: FastaRecord,
    alleles: List[str],
    length_range: Tuple[int, int],
    peptide_shift: int,
    predictor: str,
    max_percentile_rank: float,
    timeout: int,
    max_wait_seconds: int,
    cache_dir: Path,
    no_cache: bool,
) -> Tuple[int, List[RawPredictionHit]]:
    lo_len, hi_len = length_range
    lengths = list(range(lo_len, hi_len + 1))
    params_sig = {
        "alleles": alleles,
        "lengths": lengths,
        "shift": peptide_shift,
        "predictor": predictor,
        "cutoff": max_percentile_rank,
    }
    cache_file = cache_dir / _cache_key("mhcii", parent, params_sig)
    if not no_cache:
        cached = _load_cached_hits(cache_file, parent)
        if cached is not None:
            print(
                f"[Step 2.2a] MHC-II [{idx}/{total}] {parent.seq_id}: {len(cached)} hits (cached)",
                flush=True,
            )
            return idx, cached

    print(
        f"[Step 2.2a] MHC-II [{idx}/{total}] submitting {parent.seq_id} ({len(parent.sequence)} aa, shift={peptide_shift})...",
        flush=True,
    )
    fasta_str = build_single_fasta_payload(parent, alias_id=f"S{idx:03d}")
    payload = _build_mhcii_payload(fasta_str, alleles, lo_len, hi_len, peptide_shift, predictor)
    resp = run_iedb_pipeline_and_poll(payload, max_wait_seconds=max_wait_seconds, timeout=timeout)
    tables = _extract_tables_from_iedb_response(resp)

    seq_hits: List[RawPredictionHit] = []
    for t_name, t_obj in tables.items():
        cols = t_obj["columns"]
        for raw_row in t_obj["data"]:
            row = _row_to_dict(cols, raw_row)
            peptide = str(row.get("peptide") or row.get("epitope") or "").strip().upper()
            if not peptide:
                continue
            allele = str(row.get("allele") or "").strip()

            pct_rank, score = _extract_percentile_and_score(row, predictor)
            if pct_rank is None or pct_rank > max_percentile_rank:
                continue

            start_pos = _safe_int(row.get("start"), 1)
            end_pos = _safe_int(row.get("end"), start_pos + len(peptide) - 1)
            seq_hits.append(
                RawPredictionHit(
                    epitope_type="MHC-II",
                    parent_id=parent.seq_id,
                    parent_header=parent.header,
                    epitope=peptide,
                    start=start_pos,
                    end=end_pos,
                    length=len(peptide),
                    allele=allele,
                    score=score if score is not None else max(0.0, 1.0 - (pct_rank / 100.0)),
                    percentile_rank=pct_rank,
                    threshold=max_percentile_rank,
                    predictor=predictor,
                    source_table=t_name,
                    segment_id=parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0],
                    parent_gene=parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1],
                )
            )
    _save_cached_hits(cache_file, seq_hits)
    print(f"[Step 2.2a] MHC-II [{idx}/{total}] {parent.seq_id}: {len(seq_hits)} hits", flush=True)
    return idx, seq_hits


def predict_mhc_class_ii(
    records: Sequence[FastaRecord],
    alleles: List[str],
    length_range: Tuple[int, int],
    peptide_shift: int,
    predictor: str,
    max_percentile_rank: float,
    timeout: int,
    max_wait_seconds: int,
    workers: int,
    cache_dir: Path,
    no_cache: bool,
) -> List[RawPredictionHit]:
    total = len(records)
    ordered_results: Dict[int, List[RawPredictionHit]] = {}
    executor = ThreadPoolExecutor(max_workers=max(1, workers))
    try:
        futures = [
            executor.submit(
                _predict_single_mhc_ii,
                idx,
                total,
                parent,
                alleles,
                length_range,
                peptide_shift,
                predictor,
                max_percentile_rank,
                timeout,
                max_wait_seconds,
                cache_dir,
                no_cache,
            )
            for idx, parent in enumerate(records, start=1)
        ]
        for fut in as_completed(futures):
            idx, seq_hits = fut.result()
            ordered_results[idx] = seq_hits
    except BaseException:
        # Completed proteins are already checkpointed to cache; cancel
        # pending submissions instead of burning retries on a dead API.
        for fut in futures:
            fut.cancel()
        raise
    finally:
        executor.shutdown(wait=True, cancel_futures=True)

    merged: List[RawPredictionHit] = []
    for idx in range(1, total + 1):
        merged.extend(ordered_results.get(idx, []))
    return merged


def _extract_bcell_sliding_peptides(
    parent: FastaRecord,
    residue_scores: List[Tuple[int, str, float, bool]],
    api_threshold: float,
    min_len: int,
    max_len: int,
    max_per_protein: int = 10,
) -> List[RawPredictionHit]:
    if not residue_scores:
        return []

    residue_scores.sort(key=lambda x: x[0])
    islands: List[List[Tuple[int, str, float, bool]]] = []
    cur_island: List[Tuple[int, str, float, bool]] = []
    for item in residue_scores:
        pos, aa, sc, is_epi = item
        if is_epi or sc >= api_threshold:
            if cur_island and pos != cur_island[-1][0] + 1:
                islands.append(cur_island)
                cur_island = []
            cur_island.append(item)
        else:
            if cur_island:
                islands.append(cur_island)
                cur_island = []
    if cur_island:
        islands.append(cur_island)

    # BIO-V2-14: Never hard-discard contiguous above-threshold islands > 20 aa;
    # extract peak-centered non-overlapping 16-20 aa windows ranked by mean BepiPred-3.0 score.
    target_min_w = max(min_len, 16) if max_len >= 16 else min_len
    target_max_w = min(max_len, 20) if min_len <= 20 else max_len
    candidate_windows: List[Tuple[float, int, int, str, float]] = []
    for island in islands:
        n_res = len(island)
        if n_res < min_len:
            continue
        if n_res <= target_max_w:
            lo_w = min_len
            hi_w = min(max_len, n_res)
            for w_len in range(lo_w, hi_w + 1):
                for offset in range(0, n_res - w_len + 1):
                    sub = island[offset : offset + w_len]
                    mean_sc = sum(x[2] for x in sub) / float(w_len)
                    if mean_sc < api_threshold:
                        continue
                    pep = "".join(x[1] for x in sub)
                    start_pos = sub[0][0]
                    end_pos = sub[-1][0]
                    norm_priority = mean_sc * (1.0 + 0.02 * w_len)
                    candidate_windows.append((norm_priority, start_pos, end_pos, pep, mean_sc))
        else:
            for w_len in range(target_min_w, target_max_w + 1):
                for offset in range(0, n_res - w_len + 1):
                    sub = island[offset : offset + w_len]
                    mean_sc = sum(x[2] for x in sub) / float(w_len)
                    if mean_sc < api_threshold:
                        continue
                    pep = "".join(x[1] for x in sub)
                    start_pos = sub[0][0]
                    end_pos = sub[-1][0]
                    candidate_windows.append((mean_sc, start_pos, end_pos, pep, mean_sc))

    candidate_windows.sort(key=lambda x: (-x[4], -x[0], -(x[2] - x[1])))
    selected: List[RawPredictionHit] = []
    occupied_ranges: List[Tuple[int, int]] = []

    for norm_sc, s_pos, e_pos, pep, mean_sc in candidate_windows:
        if len(selected) >= max_per_protein:
            break
        overlaps = any(not (e_pos < o_s or s_pos > o_e) for o_s, o_e in occupied_ranges)
        if overlaps:
            continue
        occupied_ranges.append((s_pos, e_pos))
        selected.append(
            RawPredictionHit(
                epitope_type="Linear-B-cell",
                parent_id=parent.seq_id,
                parent_header=parent.header,
                epitope=pep,
                start=s_pos,
                end=e_pos,
                length=len(pep),
                allele="B-cell-Linear",
                score=round(mean_sc, 6),
                percentile_rank=None,
                threshold=round(api_threshold, 6),
                predictor="BepiPred-3.0 (bepipred-3.0/vt_pred)",
                source_table="bcell_residue_sliding_window",
                segment_id=parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0],
                parent_gene=parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1],
            )
        )
    return selected


def _predict_single_bcell(
    idx: int,
    total: int,
    parent: FastaRecord,
    bcell_length_range: Tuple[int, int],
    window_size: int,
    max_per_protein: int,
    user_min_score: Optional[float],
    timeout: int,
    max_wait_seconds: int,
    cache_dir: Path,
    no_cache: bool,
) -> Tuple[int, List[RawPredictionHit], List[Dict[str, Any]], float]:
    min_len, max_len = bcell_length_range
    effective_threshold = user_min_score if user_min_score is not None else 0.1512
    params_sig = {
        "schema": "bcell_sequence_bepipred-3.0_v2",
        "lengths": [min_len, max_len],
        "window_size": window_size,
        "max_per_protein": max_per_protein,
        "user_min_score": user_min_score,
    }
    cache_file = cache_dir / _cache_key("bcell_seq", parent, params_sig)
    if not no_cache and cache_file.exists():
        try:
            payload = json.loads(cache_file.read_text(encoding="utf-8"))
            cached_hits = [RawPredictionHit(**item) for item in payload.get("hits", [])]
            for h in cached_hits:  # seq+params cache key: rebind parent (B-13)
                h.parent_id = parent.seq_id
                h.parent_header = parent.header
                h.segment_id = parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0]
                h.parent_gene = parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1]
            cached_regions = [
                {**reg, "parent_id": parent.seq_id,
                 "segment_id": parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0],
                 "parent_gene": parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1]}
                for reg in payload.get("regions", [])
            ]
            cached_thresh = float(payload.get("effective_threshold", effective_threshold))
            print(
                f"[Step 2.2a] B-Cell [{idx}/{total}] {parent.seq_id}: {len(cached_hits)} hits (cached)",
                flush=True,
            )
            return idx, cached_hits, cached_regions, cached_thresh
        except Exception:
            pass

    print(
        f"[Step 2.2a] B-Cell [{idx}/{total}] submitting {parent.seq_id} ({len(parent.sequence)} aa)...",
        flush=True,
    )
    fasta_str = build_single_fasta_payload(parent, alias_id=f"S{idx:03d}")
    payload = _build_bcell_payload(fasta_str, window_size=window_size)
    resp = run_iedb_pipeline_and_poll(payload, max_wait_seconds=max_wait_seconds, timeout=timeout)
    tables = _extract_tables_from_iedb_response(resp)

    per_seq_residues: List[Tuple[int, str, float, bool]] = []
    seq_regions: List[Dict[str, Any]] = []

    for t_name, t_obj in tables.items():
        cols = t_obj["columns"]
        for raw_row in t_obj["data"]:
            row = _row_to_dict(cols, raw_row)

            row_thresh = _safe_float(row.get("threshold") or row.get("cutoff"))
            if row_thresh is not None and user_min_score is None:
                effective_threshold = row_thresh

            if "position" in row and ("residue" in row or "amino_acid" in row):
                pos = _safe_int(row.get("position"), 0)
                aa = str(row.get("residue") or row.get("amino_acid") or "").strip().upper()
                sc = _safe_float(row.get("score") or row.get("epitope_probability"))
                assign = str(row.get("assignment") or "").strip().upper()
                if pos > 0 and aa and sc is not None:
                    is_epi = (assign == "E") or (sc >= effective_threshold)
                    per_seq_residues.append((pos, aa, sc, is_epi))

            elif "peptide" in row or "epitope" in row:
                reg_pep = str(row.get("peptide") or row.get("epitope") or "").strip().upper()
                reg_sc = _safe_float(row.get("mean_score") or row.get("score"))
                s_pos = _safe_int(row.get("start"), 1)
                e_pos = _safe_int(row.get("end"), s_pos + len(reg_pep) - 1)
                if reg_pep:
                    seq_regions.append(
                        {
                            "segment_id": parent.segment_id or _parse_parent_metadata(parent.seq_id, parent.header)[0],
                            "parent_gene": parent.parent_gene or _parse_parent_metadata(parent.seq_id, parent.header)[1],
                            "parent_id": parent.seq_id,
                            "epitope_region": reg_pep,
                            "start": s_pos,
                            "end": e_pos,
                            "length": len(reg_pep),
                            "mean_score": reg_sc if reg_sc is not None else "",
                            "threshold": effective_threshold,
                        }
                    )

    seq_hits = _extract_bcell_sliding_peptides(
        parent=parent,
        residue_scores=per_seq_residues,
        api_threshold=effective_threshold,
        min_len=min_len,
        max_len=max_len,
        max_per_protein=max_per_protein,
    )

    cache_file.parent.mkdir(parents=True, exist_ok=True)
    tmp_file = cache_file.with_name(
        f".{cache_file.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    tmp_file.write_text(
        json.dumps(
            {
                "hits": [asdict(h) for h in seq_hits],
                "regions": seq_regions,
                "effective_threshold": effective_threshold,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    tmp_file.replace(cache_file)
    print(f"[Step 2.2a] B-Cell [{idx}/{total}] {parent.seq_id}: {len(seq_hits)} hits", flush=True)
    return idx, seq_hits, seq_regions, effective_threshold


def predict_linear_bcell(
    records: Sequence[FastaRecord],
    bcell_length_range: Tuple[int, int],
    window_size: int,
    max_per_protein: int,
    user_min_score: Optional[float],
    timeout: int,
    max_wait_seconds: int,
    workers: int,
    cache_dir: Path,
    no_cache: bool,
) -> Tuple[List[RawPredictionHit], List[Dict[str, Any]], float]:
    total = len(records)
    ordered_hits: Dict[int, List[RawPredictionHit]] = {}
    ordered_regions: Dict[int, List[Dict[str, Any]]] = {}
    effective_threshold = user_min_score if user_min_score is not None else 0.1512

    executor = ThreadPoolExecutor(max_workers=max(1, workers))
    try:
        futures = [
            executor.submit(
                _predict_single_bcell,
                idx,
                total,
                parent,
                bcell_length_range,
                window_size,
                max_per_protein,
                user_min_score,
                timeout,
                max_wait_seconds,
                cache_dir,
                no_cache,
            )
            for idx, parent in enumerate(records, start=1)
        ]
        for fut in as_completed(futures):
            idx, seq_hits, seq_regions, seq_thresh = fut.result()
            ordered_hits[idx] = seq_hits
            ordered_regions[idx] = seq_regions
            if user_min_score is None:
                effective_threshold = seq_thresh
    except BaseException:
        for fut in futures:
            fut.cancel()
        raise
    finally:
        executor.shutdown(wait=True, cancel_futures=True)

    merged_hits: List[RawPredictionHit] = []
    merged_regions: List[Dict[str, Any]] = []
    for idx in range(1, total + 1):
        merged_hits.extend(ordered_hits.get(idx, []))
        merged_regions.extend(ordered_regions.get(idx, []))
    return merged_hits, merged_regions, effective_threshold


def aggregate_and_rank_epitopes(
    raw_hits: Sequence[RawPredictionHit],
    total_mhc_i_alleles: int,
    total_mhc_ii_alleles: int,
    mhc_i_cutoff: float,
    mhc_ii_cutoff: float,
) -> List[AggregatedEpitope]:
    grouped: Dict[Tuple[str, str], AggregatedEpitope] = {}

    for hit in raw_hits:
        key = (hit.epitope_type, hit.epitope)
        if key not in grouped:
            grouped[key] = AggregatedEpitope(
                epitope_type=hit.epitope_type,
                epitope=hit.epitope,
                length=hit.length,
                predictor=hit.predictor,
            )
        agg = grouped[key]
        if hit.parent_id not in agg.parent_ids:
            agg.parent_ids.append(hit.parent_id)
        seg_id = hit.segment_id or _parse_parent_metadata(hit.parent_id, hit.parent_header)[0]
        p_gene = hit.parent_gene or _parse_parent_metadata(hit.parent_id, hit.parent_header)[1]
        if seg_id and seg_id not in agg.segment_ids:
            agg.segment_ids.append(seg_id)
        if p_gene and p_gene not in agg.parent_genes:
            agg.parent_genes.append(p_gene)
        pos_tag = f"{hit.parent_id}:{hit.start}-{hit.end}"
        if pos_tag not in agg.parent_positions:
            agg.parent_positions.append(pos_tag)
        if hit.allele and hit.allele not in agg.alleles:
            agg.alleles.append(hit.allele)
        agg.scores.append(hit.score)
        if hit.percentile_rank is not None:
            agg.percentile_ranks.append(hit.percentile_rank)
        if hit.threshold is not None:
            agg.thresholds.append(hit.threshold)

    aggregated_list = list(grouped.values())

    for agg in aggregated_list:
        mean_sc = sum(agg.scores) / len(agg.scores) if agg.scores else 0.0
        if agg.epitope_type in {"MHC-I", "MHC-II"}:
            n_alleles = len(agg.alleles)
            panel_size = (
                max(1, total_mhc_i_alleles)
                if agg.epitope_type == "MHC-I"
                else max(1, total_mhc_ii_alleles)
            )
            cutoff = mhc_i_cutoff if agg.epitope_type == "MHC-I" else mhc_ii_cutoff
            mean_rank = (
                sum(agg.percentile_ranks) / len(agg.percentile_ranks)
                if agg.percentile_ranks
                else cutoff
            )
            promiscuity_frac = n_alleles / float(panel_size)
            affinity_strength = max(0.0, 1.0 - (mean_rank / max(1e-6, cutoff)))
            agg.composite_priority_score = round(
                (promiscuity_frac * affinity_strength) + mean_sc, 6
            )
        else:
            agg.composite_priority_score = round(
                mean_sc * math.log(max(2.0, float(agg.length))), 6
            )

    type_order = {"MHC-I": 0, "MHC-II": 1, "Linear-B-cell": 2}
    aggregated_list.sort(
        key=lambda a: (
            type_order.get(a.epitope_type, 9),
            -a.composite_priority_score,
            -len(a.alleles),
            min(a.percentile_ranks) if a.percentile_ranks else 999.0,
            a.epitope,
        )
    )

    per_type_counter: Dict[str, int] = defaultdict(int)
    for agg in aggregated_list:
        per_type_counter[agg.epitope_type] += 1
        agg.rank_order = per_type_counter[agg.epitope_type]

    return aggregated_list


def _parse_parent_label(seq_id: str) -> Tuple[str, str]:
    """Extract (uniprot_accession, gene_symbol) cleanly from FASTA seq_id."""
    _, _, acc, gene = _parse_parent_metadata(seq_id)
    return acc, gene


def compute_per_protein_summary(
    records: Sequence[FastaRecord],
    raw_hits: Sequence[RawPredictionHit],
) -> List[Dict[str, Any]]:
    raw_counts: Dict[str, Dict[str, int]] = defaultdict(lambda: defaultdict(int))
    uniq_sets: Dict[str, Dict[str, Set[str]]] = defaultdict(lambda: defaultdict(set))

    for hit in raw_hits:
        raw_counts[hit.parent_id][hit.epitope_type] += 1
        uniq_sets[hit.parent_id][hit.epitope_type].add(hit.epitope)

    rows: List[Dict[str, Any]] = []
    for rec in records:
        seg_id, parent_gene, acc, gene = _parse_parent_metadata(rec.seq_id, rec.header)
        if rec.segment_id:
            seg_id = rec.segment_id
        if rec.parent_gene:
            parent_gene = rec.parent_gene
            gene = rec.parent_gene
        rc = raw_counts[rec.seq_id]
        us = uniq_sets[rec.seq_id]
        u_i = len(us["MHC-I"])
        u_ii = len(us["MHC-II"])
        u_b = len(us["Linear-B-cell"])
        rows.append(
            {
                "segment_id": seg_id,
                "parent_gene": parent_gene,
                "parent_id": rec.seq_id,
                "uniprot_accession": acc,
                "gene_symbol": gene,
                "protein_length_aa": len(rec.sequence),
                "raw_mhc_i_hits": rc["MHC-I"],
                "unique_mhc_i_epitopes": u_i,
                "raw_mhc_ii_hits": rc["MHC-II"],
                "unique_mhc_ii_epitopes": u_ii,
                "raw_bcell_hits": rc["Linear-B-cell"],
                "unique_bcell_epitopes": u_b,
                "total_unique_epitopes": u_i + u_ii + u_b,
            }
        )
    return rows


def write_per_protein_summary_csv(path: Path, summary_rows: Sequence[Dict[str, Any]]) -> None:
    fieldnames = [
        "segment_id",
        "parent_gene",
        "parent_id",
        "uniprot_accession",
        "gene_symbol",
        "protein_length_aa",
        "raw_mhc_i_hits",
        "unique_mhc_i_epitopes",
        "raw_mhc_ii_hits",
        "unique_mhc_ii_epitopes",
        "raw_bcell_hits",
        "unique_bcell_epitopes",
        "total_unique_epitopes",
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in summary_rows:
            writer.writerow(row)


def write_raw_predictions_csv(path: Path, hits: Sequence[RawPredictionHit]) -> None:
    fieldnames = [
        "epitope_type",
        "segment_id",
        "parent_gene",
        "parent_id",
        "epitope",
        "start",
        "end",
        "length",
        "allele",
        "score",
        "percentile_rank",
        "threshold",
        "predictor",
        "source_table",
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for h in hits:
            seg_id = h.segment_id or _parse_parent_metadata(h.parent_id, h.parent_header)[0]
            p_gene = h.parent_gene or _parse_parent_metadata(h.parent_id, h.parent_header)[1]
            writer.writerow(
                {
                    "epitope_type": h.epitope_type,
                    "segment_id": seg_id,
                    "parent_gene": p_gene,
                    "parent_id": h.parent_id,
                    "epitope": h.epitope,
                    "start": h.start,
                    "end": h.end,
                    "length": h.length,
                    "allele": h.allele,
                    "score": round(h.score, 6),
                    "percentile_rank": round(h.percentile_rank, 4) if h.percentile_rank is not None else "",
                    "threshold": h.threshold if h.threshold is not None else "",
                    "predictor": h.predictor,
                    "source_table": h.source_table,
                }
            )


def write_unique_epitopes_csv(
    path: Path,
    aggregated: Sequence[AggregatedEpitope],
    total_mhc_i_alleles: int,
    total_mhc_ii_alleles: int,
) -> None:
    fieldnames = [
        "class_rank",
        "epitope_type",
        "epitope",
        "length",
        "parent_count",
        "segment_ids",
        "parent_genes",
        "parent_ids",
        "parent_positions",
        "bound_alleles_count",
        "allele_panel_coverage_pct",
        "bound_alleles",
        "min_percentile_rank",
        "mean_percentile_rank",
        "mean_score",
        "threshold",
        "binding_priority_score",
        "predictor",
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for a in aggregated:
            if a.epitope_type == "MHC-I":
                cov_pct = round((len(a.alleles) / max(1, total_mhc_i_alleles)) * 100.0, 2)
            elif a.epitope_type == "MHC-II":
                cov_pct = round((len(a.alleles) / max(1, total_mhc_ii_alleles)) * 100.0, 2)
            else:
                cov_pct = 100.0

            min_rank = round(min(a.percentile_ranks), 4) if a.percentile_ranks else ""
            mean_rank = (
                round(sum(a.percentile_ranks) / len(a.percentile_ranks), 4)
                if a.percentile_ranks
                else ""
            )
            mean_sc = round(sum(a.scores) / len(a.scores), 6) if a.scores else 0.0
            thresh = round(a.thresholds[0], 6) if a.thresholds else ""

            writer.writerow(
                {
                    "class_rank": a.rank_order,
                    "epitope_type": a.epitope_type,
                    "epitope": a.epitope,
                    "length": a.length,
                    "parent_count": len(a.parent_ids),
                    "segment_ids": ";".join(a.segment_ids),
                    "parent_genes": ";".join(a.parent_genes),
                    "parent_ids": ";".join(a.parent_ids),
                    "parent_positions": ";".join(a.parent_positions),
                    "bound_alleles_count": len(a.alleles) if a.epitope_type != "Linear-B-cell" else 1,
                    "allele_panel_coverage_pct": cov_pct,
                    "bound_alleles": ";".join(a.alleles),
                    "min_percentile_rank": min_rank,
                    "mean_percentile_rank": mean_rank,
                    "mean_score": mean_sc,
                    "threshold": thresh,
                    "binding_priority_score": a.composite_priority_score,
                    "predictor": a.predictor,
                }
            )


def write_epitopes_fasta(path: Path, aggregated: Sequence[AggregatedEpitope]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for a in aggregated:
            parents_tag = ",".join(a.parent_ids[:3])
            if len(a.parent_ids) > 3:
                parents_tag += f"+{len(a.parent_ids) - 3}"
            segs_tag = ",".join(a.segment_ids[:3])
            if len(a.segment_ids) > 3:
                segs_tag += f"+{len(a.segment_ids) - 3}"
            genes_tag = ",".join(a.parent_genes[:3])
            if len(a.parent_genes) > 3:
                genes_tag += f"+{len(a.parent_genes) - 3}"
            alleles_cnt = len(a.alleles) if a.epitope_type != "Linear-B-cell" else 1
            header = (
                f">{a.epitope_type}_rank{a.rank_order}|{a.epitope}"
                f"|segments={segs_tag}|parent_genes={genes_tag}"
                f"|parents={parents_tag}|alleles={alleles_cnt}"
                f"|binding_score={a.composite_priority_score:.4f}"
            )
            fh.write(f"{header}\n{a.epitope}\n")


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
    per_protein_rows: Sequence[Dict[str, Any]],
) -> None:
    counts = metrics_payload["counts"]
    params = metrics_payload["parameters"]

    table_lines = [
        "| Parent Protein | Length (aa) | MHC-I (Raw / Unique) | MHC-II (Raw / Unique) | Linear B-Cell (Unique) | Total Unique |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in per_protein_rows:
        label = f"`{r['uniprot_accession']}` ({r['gene_symbol']})" if r["uniprot_accession"] != r["gene_symbol"] else f"`{r['gene_symbol']}`"
        table_lines.append(
            f"| {label} | {r['protein_length_aa']:,} | "
            f"{r['raw_mhc_i_hits']:,} / **{r['unique_mhc_i_epitopes']:,}** | "
            f"{r['raw_mhc_ii_hits']:,} / **{r['unique_mhc_ii_epitopes']:,}** | "
            f"**{r['unique_bcell_epitopes']:,}** | **{r['total_unique_epitopes']:,}** |"
        )
    per_protein_md = "\n".join(table_lines)

    md_text = f"""# Step 2.2a: MHC and Linear B-Cell Epitope Prediction (Full Unique Set)

- **Status:** `{metrics_payload['status']}`; screened input proteins: **{metrics_payload['input_sequences_count']}**.
- **Preflight Canary Verification:** `{'PASSED' if params['preflight_canary_verified'] else 'SKIPPED'}` across `mhci`, `mhcii`, and `bcell_sequence`.
- **Host HLA Panels:** IEDB human global reference panels, **{params['mhc_i_alleles_count']} MHC-I** and **{params['mhc_ii_alleles_count']} MHC-II** alleles.
- **Predictors & Cutoffs:**
  - **MHC-I (`mhci`):** `{params['mhc_i_predictor']}`, lengths `{params['mhc_i_lengths']}`, percentile rank <= **{params['mhc_i_max_percentile_rank']}%**.
  - **MHC-II (`mhcii`):** `{params['mhc_ii_predictor']}`, lengths `{params['mhc_ii_lengths']}`, `peptide_shift={params['mhc_ii_shift']}` (contiguous 1-aa scan), percentile rank <= **{params['mhc_ii_max_percentile_rank']}%**.
  - **Linear B-Cell (`bcell_sequence`):** `{params['bcell_predictor']}`, window **{params['bcell_window_size']}**, threshold **{params['bcell_effective_threshold']}**, candidate lengths **{params['bcell_lengths']} aa**.
- **IEDB Raw Hits Passing Cutoffs:** MHC-I **{counts['raw_mhc_i_hits']:,}**; MHC-II **{counts['raw_mhc_ii_hits']:,}**; Linear B-Cell **{counts['raw_bcell_hits']:,}** (total **{counts['total_raw_hits']:,}**).
- **Unique Deduplicated Epitopes Passed to Step 2.2b:** MHC-I **{counts['unique_mhc_i_epitopes']:,}**; MHC-II **{counts['unique_mhc_ii_epitopes']:,}**; Linear B-Cell **{counts['unique_bcell_epitopes']:,}** (total **{counts['total_unique_epitopes']:,}** — zero Top-N truncation).

## Per-Protein Epitope Yield Breakdown

{per_protein_md}

## Output Files (Handoff to Step 2.2b)

- Per-protein yield summary: `tables/step2_2a_per_protein_summary.csv`
- All unique epitopes (input for Step 2.2b): `tables/step2_2a_unique_epitopes.csv`
- Raw IEDB allele-epitope hits: `tables/step2_2a_predictions_raw.csv`
- B-cell predicted regions: `tables/step2_2a_bcell_regions.csv`
- All unique epitopes FASTA: `sequences/step2_2a_unique_epitopes.fasta`
- Summary figure: `figures/step2_2a_epitope_summary.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def generate_summary_figure(
    fig_path: Path,
    aggregated: Sequence[AggregatedEpitope],
    raw_hits: Sequence[RawPredictionHit],
) -> None:
    if plt is None:
        return

    counts = {"MHC-I": 0, "MHC-II": 0, "Linear-B-cell": 0}
    for a in aggregated:
        if a.epitope_type in counts:
            counts[a.epitope_type] += 1

    raw_counts = {"MHC-I": 0, "MHC-II": 0, "Linear-B-cell": 0}
    for r in raw_hits:
        if r.epitope_type in raw_counts:
            raw_counts[r.epitope_type] += 1

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=160)

    labels = ["MHC-I\n(CD8+)", "MHC-II\n(CD4+)", "Linear B-Cell\n(Humoral)"]
    x = [0, 1, 2]
    unique_vals = [counts["MHC-I"], counts["MHC-II"], counts["Linear-B-cell"]]
    raw_vals = [raw_counts["MHC-I"], raw_counts["MHC-II"], raw_counts["Linear-B-cell"]]

    width = 0.36
    axes[0].bar([i - width / 2 for i in x], unique_vals, width=width, label="Unique Deduplicated Epitopes", color="#1d4ed8")
    axes[0].bar([i + width / 2 for i in x], raw_vals, width=width, label="Total Allele-Epitope Hits", color="#93c5fd")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels)
    axes[0].set_ylabel("Count")
    axes[0].set_title("A. Predicted Epitope Yield by Immune Class")
    axes[0].legend(frameon=False, fontsize=8.5)
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Balanced Top 5 MHC-I + Top 5 MHC-II promiscuity view
    top_mhc_i = [a for a in aggregated if a.epitope_type == "MHC-I"][:5]
    top_mhc_ii = [a for a in aggregated if a.epitope_type == "MHC-II"][:5]
    tcell_top = [*top_mhc_i, *top_mhc_ii]

    if tcell_top:
        tcell_top_rev = list(reversed(tcell_top))
        y_labels = [f"{a.epitope} ({a.epitope_type})" for a in tcell_top_rev]
        allele_cnts = [len(a.alleles) for a in tcell_top_rev]
        colors = ["#0f766e" if a.epitope_type == "MHC-I" else "#b45309" for a in tcell_top_rev]
        axes[1].barh(y_labels, allele_cnts, color=colors)
        axes[1].set_xlabel("Bound HLA Reference Alleles (out of 27)")
        axes[1].set_title("B. Top 5 MHC-I & Top 5 MHC-II Epitopes (HLA Promiscuity)")
        axes[1].grid(axis="x", linestyle="--", alpha=0.35)
    else:
        axes[1].text(0.5, 0.5, "No T-cell epitopes passed cutoff", ha="center", va="center")
        axes[1].set_axis_off()

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)


def _build_step2_2a_figure_caption(metrics_payload: Dict[str, Any]) -> str:
    c = metrics_payload["counts"]
    p = metrics_payload["parameters"]
    return (
        f"Step 2.2a IEDB Next-Gen Epitope Prediction & Per-Protein Yield Summary across "
        f"{metrics_payload['input_sequences_count']} screened target ectodomains. "
        f"Predictions used {p['mhc_i_predictor']} (MHC-I: {p['mhc_i_alleles_count']} alleles, "
        f"lengths {p['mhc_i_lengths']}, rank <= {p['mhc_i_max_percentile_rank']}%), "
        f"{p['mhc_ii_predictor']} (MHC-II: {p['mhc_ii_alleles_count']} alleles, "
        f"lengths {p['mhc_ii_lengths']}, shift={p['mhc_ii_shift']}, rank <= {p['mhc_ii_max_percentile_rank']}%), "
        f"and {p['bcell_predictor']} (window={p['bcell_window_size']}, threshold={p['bcell_effective_threshold']}, "
        f"lengths {p['bcell_lengths']} aa). "
        f"Panel A compares total raw allele-epitope hits ({c['total_raw_hits']:,}: "
        f"{c['raw_mhc_i_hits']:,} MHC-I, {c['raw_mhc_ii_hits']:,} MHC-II, {c['raw_bcell_hits']:,} B-cell) "
        f"against unique deduplicated epitopes ({c['total_unique_epitopes']:,}: "
        f"{c['unique_mhc_i_epitopes']:,} MHC-I, {c['unique_mhc_ii_epitopes']:,} MHC-II, "
        f"{c['unique_bcell_epitopes']:,} B-cell) forwarded without Top-N truncation. "
        f"Panel B highlights the top 5 MHC-I and top 5 MHC-II epitopes ranked by HLA allele panel promiscuity."
    )


def update_figure_captions_json(figs_dir: Path, fig_filename: str, caption: str) -> None:
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}
    captions[fig_filename] = caption
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")


def _load_per_protein_csv(per_protein_csv_path: Path) -> List[Dict[str, Any]]:
    rows: List[Dict[str, Any]] = []
    if not per_protein_csv_path.exists():
        return rows
    with per_protein_csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            pid = str(r.get("parent_id") or "").strip()
            seg_id, p_gene, _, _ = _parse_parent_metadata(pid)
            rows.append(
                {
                    "segment_id": str(r.get("segment_id") or seg_id).strip(),
                    "parent_gene": str(r.get("parent_gene") or p_gene).strip(),
                    "parent_id": pid,
                    "uniprot_accession": str(r.get("uniprot_accession") or "").strip(),
                    "gene_symbol": str(r.get("gene_symbol") or "").strip(),
                    "protein_length_aa": _safe_int(r.get("protein_length_aa"), 0),
                    "raw_mhc_i_hits": _safe_int(r.get("raw_mhc_i_hits"), 0),
                    "unique_mhc_i_epitopes": _safe_int(r.get("unique_mhc_i_epitopes"), 0),
                    "raw_mhc_ii_hits": _safe_int(r.get("raw_mhc_ii_hits"), 0),
                    "unique_mhc_ii_epitopes": _safe_int(r.get("unique_mhc_ii_epitopes"), 0),
                    "raw_bcell_hits": _safe_int(r.get("raw_bcell_hits"), 0),
                    "unique_bcell_epitopes": _safe_int(r.get("unique_bcell_epitopes"), 0),
                    "total_unique_epitopes": _safe_int(r.get("total_unique_epitopes"), 0),
                }
            )
    return rows


def run_refresh_metadata_only(
    args: argparse.Namespace,
    out_base: Path,
    tables_dir: Path,
    seqs_dir: Path,
    metrics_dir: Path,
    figs_dir: Path,
    start_time: Optional[float] = None,
) -> int:
    if start_time is None:
        start_time = time.perf_counter()
    raw_csv_path = tables_dir / "step2_2a_predictions_raw.csv"
    unique_csv_path = tables_dir / "step2_2a_unique_epitopes.csv"
    per_protein_csv_path = tables_dir / "step2_2a_per_protein_summary.csv"
    bcell_regions_csv_path = tables_dir / "step2_2a_bcell_regions.csv"
    unique_fasta_path = seqs_dir / "step2_2a_unique_epitopes.fasta"
    fig_path = figs_dir / "step2_2a_epitope_summary.png"
    metrics_path = metrics_dir / "step2_2a_metrics.json"
    summary_md_path = metrics_dir / "step2_2a_summary.md"

    for req_p in (raw_csv_path, unique_csv_path, per_protein_csv_path):
        if not req_p.exists():
            raise FileNotFoundError(
                f"Cannot run --refresh-metadata-only: required CSV missing at {req_p}"
            )

    existing_metrics: Dict[str, Any] = {}
    if metrics_path.exists():
        try:
            existing_metrics = json.loads(metrics_path.read_text(encoding="utf-8"))
        except Exception:
            existing_metrics = {}

    per_protein_rows = _load_per_protein_csv(per_protein_csv_path)

    raw_counts = {"MHC-I": 0, "MHC-II": 0, "Linear-B-cell": 0}
    with raw_csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            et = str(r.get("epitope_type") or "").strip()
            if et in raw_counts:
                raw_counts[et] += 1

    unique_counts = {"MHC-I": 0, "MHC-II": 0, "Linear-B-cell": 0}
    with unique_csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            et = str(r.get("epitope_type") or "").strip()
            if et in unique_counts:
                unique_counts[et] += 1

    total_raw = sum(raw_counts.values())
    total_unique = sum(unique_counts.values())

    mhc_i_alleles = parse_allele_list(args.mhc_i_alleles, DEFAULT_MHC_I_ALLELES)
    mhc_ii_alleles = parse_allele_list(args.mhc_ii_alleles, DEFAULT_MHC_II_ALLELES)
    existing_params = existing_metrics.get("parameters", {}) if isinstance(existing_metrics.get("parameters"), dict) else {}

    input_fasta_str = (
        str(args.input_fasta)
        if args.input_fasta
        else str(existing_metrics.get("input_fasta") or (tables_dir / "step2_1c_screened_antigens.fasta"))
    )
    input_seq_count = (
        len(per_protein_rows)
        if per_protein_rows
        else int(existing_metrics.get("input_sequences_count") or 0)
    )

    params_payload = {
        "mhc_i_tool_group": existing_params.get("mhc_i_tool_group", "mhci"),
        "mhc_i_predictor": existing_params.get("mhc_i_predictor", args.mhc_i_predictor),
        "mhc_i_alleles_count": existing_params.get("mhc_i_alleles_count", len(mhc_i_alleles)),
        "mhc_i_lengths": existing_params.get("mhc_i_lengths", args.mhc_i_lengths),
        "mhc_i_max_percentile_rank": existing_params.get("mhc_i_max_percentile_rank", args.mhc_i_max_percentile_rank),
        "mhc_ii_tool_group": existing_params.get("mhc_ii_tool_group", "mhcii"),
        "mhc_ii_predictor": existing_params.get("mhc_ii_predictor", args.mhc_ii_predictor),
        "mhc_ii_alleles_count": existing_params.get("mhc_ii_alleles_count", len(mhc_ii_alleles)),
        "mhc_ii_lengths": existing_params.get("mhc_ii_lengths", args.mhc_ii_lengths),
        "mhc_ii_shift": existing_params.get("mhc_ii_shift", args.mhc_ii_shift),
        "mhc_ii_max_percentile_rank": existing_params.get("mhc_ii_max_percentile_rank", args.mhc_ii_max_percentile_rank),
        "bcell_tool_group": existing_params.get("bcell_tool_group", "bcell_sequence"),
        "bcell_predictor": existing_params.get("bcell_predictor", "BepiPred-3.0 (bepipred-3.0/vt_pred)"),
        "bcell_lengths": existing_params.get("bcell_lengths", args.bcell_lengths),
        "bcell_window_size": existing_params.get("bcell_window_size", args.bcell_window_size),
        "bcell_effective_threshold": existing_params.get("bcell_effective_threshold", 0.1512),
        "bcell_max_per_protein": existing_params.get("bcell_max_per_protein", args.bcell_max_per_protein),
        "workers": existing_params.get("workers", args.workers),
        "preflight_canary_verified": existing_params.get("preflight_canary_verified", not args.skip_preflight),
        "top_n_truncation": existing_params.get("top_n_truncation", "Disabled (all unique epitopes passed to Step 2.2b)"),
    }

    # B-16: zero epitopes = progression FAIL (exit 1), not WARN.
    run_status = "PASS" if total_unique > 0 else "FAIL"
    warnings_list: List[str] = []
    if total_unique == 0:
        warnings_list.append("0 unique epitopes found in step2_2a_unique_epitopes.csv.")

    metrics_payload: Dict[str, Any] = {
        "step": "2.2a_epitope_prediction",
        "step_name": "Epitope Prediction & Per-Protein Yield Breakdown",
        "status": run_status,
        "qc_status": run_status,
        "input_fasta": input_fasta_str,
        "input_sequences_count": input_seq_count,
        "parameters": params_payload,
        "counts": {
            "raw_mhc_i_hits": raw_counts["MHC-I"],
            "raw_mhc_ii_hits": raw_counts["MHC-II"],
            "raw_bcell_hits": raw_counts["Linear-B-cell"],
            "total_raw_hits": total_raw,
            "unique_mhc_i_epitopes": unique_counts["MHC-I"],
            "unique_mhc_ii_epitopes": unique_counts["MHC-II"],
            "unique_bcell_epitopes": unique_counts["Linear-B-cell"],
            "total_unique_epitopes": total_unique,
        },
        "outputs": {
            "tables": [
                str(per_protein_csv_path),
                str(unique_csv_path),
                str(bcell_regions_csv_path),
                str(raw_csv_path),
            ],
            "figures": [str(fig_path)] if fig_path.exists() else [],
            "per_protein_summary_csv": str(per_protein_csv_path),
            "unique_epitopes_csv": str(unique_csv_path),
            "raw_predictions_csv": str(raw_csv_path),
            "bcell_regions_csv": str(bcell_regions_csv_path),
            "unique_epitopes_fasta": str(unique_fasta_path),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
            "figure_captions": {},
        },
        "warnings": warnings_list,
    }
    fig_caption = _build_step2_2a_figure_caption(metrics_payload)
    metrics_payload["outputs"]["figure_captions"] = {fig_path.name: fig_caption}

    attach_stage2_telemetry(
        metrics_payload,
        start_time,
        fallbacks_used=[],
        step_id="step2_2a",
        run_dir=out_base,
        summary=f"{total_unique} unique epitopes (I={unique_counts['MHC-I']}, II={unique_counts['MHC-II']}, B={unique_counts['Linear-B-cell']})",
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    update_figure_captions_json(figs_dir, fig_path.name, fig_caption)
    write_step_summary_markdown(summary_md_path, metrics_payload, per_protein_rows)
    print(
        f"[Step 2.2a] Metadata refreshed from disk ({run_status}): {total_unique:,} unique epitopes "
        f"(MHC-I={unique_counts['MHC-I']:,}, MHC-II={unique_counts['MHC-II']:,}, "
        f"B-cell={unique_counts['Linear-B-cell']:,}) -> {metrics_path}",
        flush=True,
    )
    return exit_code_for_status(run_status)


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.2a: Predict & deduplicate all MHC-I, MHC-II, and Linear B-cell epitopes via IEDB Next-Gen API.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument(
        "--input-fasta",
        default=None,
        help="Path to input antigen FASTA from Step 2.1a/2.1c (ectodomains/selected antigens). Required unless --refresh-metadata-only is set.",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        help="Base output directory for run results (e.g. results/GSE52778_run).",
    )
    parser.add_argument(
        "--mhc-i-alleles",
        default=None,
        help="Comma-separated MHC-I alleles or path to allele list file (default: 27-allele IEDB global panel).",
    )
    parser.add_argument(
        "--mhc-ii-alleles",
        default=None,
        help="Comma-separated MHC-II alleles or path to allele list file (default: 27-allele IEDB global panel).",
    )
    parser.add_argument(
        "--mhc-i-lengths",
        default="9-9",
        help="MHC-I peptide length or range, e.g. '9-9' or '8-11' (default: 9-9).",
    )
    parser.add_argument(
        "--mhc-ii-lengths",
        default="15-15",
        help="MHC-II peptide length or range, e.g. '15-15' or '12-18' (default: 15-15).",
    )
    parser.add_argument(
        "--mhc-ii-shift",
        type=int,
        default=1,
        help="Sliding window step size in residues for MHC-II prediction (default: 1 for full contiguous scan).",
    )
    parser.add_argument(
        "--mhc-i-predictor",
        default="netmhcpan_el",
        help="IEDB Next-Gen MHC-I binding predictor (default: netmhcpan_el).",
    )
    parser.add_argument(
        "--mhc-ii-predictor",
        default="netmhciipan_el",
        help="IEDB Next-Gen MHC-II binding predictor (default: netmhciipan_el).",
    )
    parser.add_argument(
        "--mhc-i-max-percentile-rank",
        type=float,
        default=1.0,
        help="Maximum percentile rank threshold for MHC-I binders (default: 1.0).",
    )
    parser.add_argument(
        "--mhc-ii-max-percentile-rank",
        type=float,
        default=10.0,
        help="Maximum percentile rank threshold for MHC-II binders (default: 10.0).",
    )
    parser.add_argument(
        "--bcell-lengths",
        default="8-20",
        help="Candidate linear B-cell peptide length range sliced from positive BepiPred-3.0 regions (default: 8-20).",
    )
    parser.add_argument(
        "--bcell-window-size",
        type=int,
        default=9,
        help="Smoothing window size for BepiPred-3.0 API call (default: 9).",
    )
    parser.add_argument(
        "--bcell-min-score",
        type=float,
        default=None,
        help="Optional explicit minimum BepiPred-3.0 score cutoff (default: use BepiPred-3.0 API threshold ~0.1512).",
    )
    parser.add_argument(
        "--bcell-max-per-protein",
        type=int,
        default=10,
        help="Maximum non-overlapping linear B-cell epitopes retained per antigen (default: 10).",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=4,
        help="Number of concurrent protein API requests (default: 4).",
    )
    parser.add_argument(
        "--no-cache",
        action="store_true",
        help="Ignore cached per-protein predictions and re-query IEDB API from scratch.",
    )
    parser.add_argument(
        "--skip-preflight",
        action="store_true",
        help="Skip the 20-aa dummy sequence preflight canary verification.",
    )
    parser.add_argument(
        "--max-wait-seconds",
        type=int,
        default=2400,
        help="Maximum polling wait time per IEDB job in seconds (default: 2400).",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=180,
        help="HTTP socket timeout in seconds per API request (default: 180).",
    )
    parser.add_argument(
        "--canary-timeout", type=float,
        default=float(os.environ.get("IEDB_CANARY_TIMEOUT", "20")),
        help="Per-request timeout for the fail-fast preflight canary (default: 20s, env IEDB_CANARY_TIMEOUT).",
    )
    parser.add_argument(
        "--canary-attempts", type=int,
        default=int(os.environ.get("IEDB_CANARY_ATTEMPTS", "2")),
        help="Max attempts per canary request (default: 2, env IEDB_CANARY_ATTEMPTS).",
    )
    parser.add_argument(
        "--canary-budget-seconds", type=float,
        default=float(os.environ.get("IEDB_CANARY_BUDGET_SECONDS", "90")),
        help="Total canary budget across mhci/mhcii/bcell groups (default: 90s, env IEDB_CANARY_BUDGET_SECONDS).",
    )
    parser.add_argument(
        "--refresh-metadata-only",
        action="store_true",
        help="Update step2_2a_metrics.json, step2_2a_summary.md, and figure captions from existing step2_2a_*.csv files without calling remote APIs.",
    )
    return parser.parse_args(argv)


def _run_main(args, state: Dict[str, Any]) -> int:
    start_time = state["start_time"]
    out_base = Path(args.output_dir)

    tables_dir = out_base / "tables"
    seqs_dir = out_base / "sequences"
    metrics_dir = out_base / "metrics"
    figs_dir = out_base / "figures"
    cache_dir = out_base / "cache" / "step2_2a"

    for d in (tables_dir, seqs_dir, metrics_dir, figs_dir, cache_dir):
        d.mkdir(parents=True, exist_ok=True)

    if args.refresh_metadata_only:
        state["phase"] = "refresh_metadata_only"
        return run_refresh_metadata_only(
            args=args,
            out_base=out_base,
            tables_dir=tables_dir,
            seqs_dir=seqs_dir,
            metrics_dir=metrics_dir,
            figs_dir=figs_dir,
            start_time=start_time,
        )

    if not args.input_fasta:
        raise ValueError("--input-fasta is required unless --refresh-metadata-only is specified.")
    input_fasta = Path(args.input_fasta)

    records = parse_fasta(input_fasta)
    if not records:
        raise RuntimeError(f"No valid protein sequences found in {input_fasta}")

    if args.mhc_ii_shift < 1:
        raise ValueError("--mhc-ii-shift must be >= 1")

    mhc_i_alleles = parse_allele_list(args.mhc_i_alleles, DEFAULT_MHC_I_ALLELES)
    mhc_ii_alleles = parse_allele_list(args.mhc_ii_alleles, DEFAULT_MHC_II_ALLELES)
    mhc_i_len_range = parse_length_range(args.mhc_i_lengths)
    mhc_ii_len_range = parse_length_range(args.mhc_ii_lengths)
    bcell_len_range = parse_length_range(args.bcell_lengths)

    if not args.skip_preflight:
        state["phase"] = "preflight_canary"
        run_api_preflight_canary(
            mhc_i_predictor=args.mhc_i_predictor,
            mhc_ii_predictor=args.mhc_ii_predictor,
            bcell_window_size=args.bcell_window_size,
            timeout=args.canary_timeout,
            max_retries=args.canary_attempts,
            budget_seconds=args.canary_budget_seconds,
        )
        state["completed_sections"].append("preflight_canary")

    print(
        f"[Step 2.2a] Loaded {len(records)} input sequences from {input_fasta} "
        f"(1-by-1 checkpointed mode, workers={args.workers})",
        flush=True,
    )
    print(
        f"[Step 2.2a] Predicting MHC-I ({args.mhc_i_predictor}, {len(mhc_i_alleles)} alleles, "
        f"len={mhc_i_len_range[0]}-{mhc_i_len_range[1]}, rank<={args.mhc_i_max_percentile_rank}%)...",
        flush=True,
    )
    state["phase"] = "mhc_i"
    mhc_i_hits = predict_mhc_class_i(
        records=records,
        alleles=mhc_i_alleles,
        length_range=mhc_i_len_range,
        predictor=args.mhc_i_predictor,
        max_percentile_rank=args.mhc_i_max_percentile_rank,
        timeout=args.timeout,
        max_wait_seconds=args.max_wait_seconds,
        workers=args.workers,
        cache_dir=cache_dir,
        no_cache=args.no_cache,
    )
    state["completed_sections"].append("mhc_i")
    state["partial_hits"] = list(mhc_i_hits)
    print(f"[Step 2.2a] MHC-I total raw allele-epitope hits passing cutoff: {len(mhc_i_hits)}", flush=True)

    print(
        f"[Step 2.2a] Predicting MHC-II ({args.mhc_ii_predictor}, {len(mhc_ii_alleles)} alleles, "
        f"len={mhc_ii_len_range[0]}-{mhc_ii_len_range[1]}, shift={args.mhc_ii_shift}, "
        f"rank<={args.mhc_ii_max_percentile_rank}%)...",
        flush=True,
    )
    state["phase"] = "mhc_ii"
    mhc_ii_hits = predict_mhc_class_ii(
        records=records,
        alleles=mhc_ii_alleles,
        length_range=mhc_ii_len_range,
        peptide_shift=args.mhc_ii_shift,
        predictor=args.mhc_ii_predictor,
        max_percentile_rank=args.mhc_ii_max_percentile_rank,
        timeout=args.timeout,
        max_wait_seconds=args.max_wait_seconds,
        workers=args.workers,
        cache_dir=cache_dir,
        no_cache=args.no_cache,
    )
    state["completed_sections"].append("mhc_ii")
    state["partial_hits"] = [*mhc_i_hits, *mhc_ii_hits]
    print(f"[Step 2.2a] MHC-II total raw allele-epitope hits passing cutoff: {len(mhc_ii_hits)}", flush=True)

    print(
        f"[Step 2.2a] Predicting Linear B-Cell epitopes (tool_group=bcell_sequence, "
        f"method=bepipred-3.0/vt_pred, len={bcell_len_range[0]}-{bcell_len_range[1]})...",
        flush=True,
    )
    state["phase"] = "bcell"
    bcell_hits, bcell_raw_regions, bcell_eff_thresh = predict_linear_bcell(
        records=records,
        bcell_length_range=bcell_len_range,
        window_size=args.bcell_window_size,
        max_per_protein=args.bcell_max_per_protein,
        user_min_score=args.bcell_min_score,
        timeout=args.timeout,
        max_wait_seconds=args.max_wait_seconds,
        workers=args.workers,
        cache_dir=cache_dir,
        no_cache=args.no_cache,
    )
    print(
        f"[Step 2.2a] Linear B-Cell candidates passing threshold (>={bcell_eff_thresh:.4f}): {len(bcell_hits)}",
        flush=True,
    )

    state["completed_sections"].append("bcell")
    state["partial_hits"] = [*mhc_i_hits, *mhc_ii_hits, *bcell_hits]
    state["phase"] = "aggregation_and_outputs"
    all_raw_hits: List[RawPredictionHit] = [*mhc_i_hits, *mhc_ii_hits, *bcell_hits]

    aggregated_epitopes = aggregate_and_rank_epitopes(
        raw_hits=all_raw_hits,
        total_mhc_i_alleles=len(mhc_i_alleles),
        total_mhc_ii_alleles=len(mhc_ii_alleles),
        mhc_i_cutoff=args.mhc_i_max_percentile_rank,
        mhc_ii_cutoff=args.mhc_ii_max_percentile_rank,
    )
    per_protein_rows = compute_per_protein_summary(records, all_raw_hits)

    raw_csv_path = tables_dir / "step2_2a_predictions_raw.csv"
    unique_csv_path = tables_dir / "step2_2a_unique_epitopes.csv"
    per_protein_csv_path = tables_dir / "step2_2a_per_protein_summary.csv"
    bcell_regions_csv_path = tables_dir / "step2_2a_bcell_regions.csv"
    unique_fasta_path = seqs_dir / "step2_2a_unique_epitopes.fasta"
    fig_path = figs_dir / "step2_2a_epitope_summary.png"
    metrics_path = metrics_dir / "step2_2a_metrics.json"
    summary_md_path = metrics_dir / "step2_2a_summary.md"

    write_raw_predictions_csv(raw_csv_path, all_raw_hits)
    write_unique_epitopes_csv(
        unique_csv_path,
        aggregated_epitopes,
        total_mhc_i_alleles=len(mhc_i_alleles),
        total_mhc_ii_alleles=len(mhc_ii_alleles),
    )
    write_per_protein_summary_csv(per_protein_csv_path, per_protein_rows)

    with bcell_regions_csv_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=[
                "segment_id",
                "parent_gene",
                "parent_id",
                "epitope_region",
                "start",
                "end",
                "length",
                "mean_score",
                "threshold",
            ],
        )
        writer.writeheader()
        for reg in bcell_raw_regions:
            if "segment_id" not in reg or "parent_gene" not in reg:
                s_id, p_g, _, _ = _parse_parent_metadata(str(reg.get("parent_id") or ""))
                reg = {"segment_id": s_id, "parent_gene": p_g, **reg}
            writer.writerow(reg)

    write_epitopes_fasta(unique_fasta_path, aggregated_epitopes)
    generate_summary_figure(fig_path, aggregated_epitopes, all_raw_hits)

    unique_counts = {
        "MHC-I": sum(1 for a in aggregated_epitopes if a.epitope_type == "MHC-I"),
        "MHC-II": sum(1 for a in aggregated_epitopes if a.epitope_type == "MHC-II"),
        "Linear-B-cell": sum(1 for a in aggregated_epitopes if a.epitope_type == "Linear-B-cell"),
    }

    # B-16: zero epitopes = progression FAIL (exit 1), not WARN.
    run_status = "PASS" if len(aggregated_epitopes) > 0 else "FAIL"
    warnings_list: List[str] = []
    if len(aggregated_epitopes) == 0:
        warnings_list.append("0 unique epitopes predicted above threshold.")

    metrics_payload = {
        "step": "2.2a_epitope_prediction",
        "step_name": "Epitope Prediction & Per-Protein Yield Breakdown",
        "status": run_status,
        "qc_status": run_status,
        "input_fasta": str(input_fasta),
        "input_sequences_count": len(records),
        "parameters": {
            "mhc_i_tool_group": "mhci",
            "mhc_i_predictor": args.mhc_i_predictor,
            "mhc_i_alleles_count": len(mhc_i_alleles),
            "mhc_i_lengths": args.mhc_i_lengths,
            "mhc_i_max_percentile_rank": args.mhc_i_max_percentile_rank,
            "mhc_ii_tool_group": "mhcii",
            "mhc_ii_predictor": args.mhc_ii_predictor,
            "mhc_ii_alleles_count": len(mhc_ii_alleles),
            "mhc_ii_lengths": args.mhc_ii_lengths,
            "mhc_ii_shift": args.mhc_ii_shift,
            "mhc_ii_max_percentile_rank": args.mhc_ii_max_percentile_rank,
            "bcell_tool_group": "bcell_sequence",
            "bcell_predictor": "BepiPred-3.0 (bepipred-3.0/vt_pred)",
            "bcell_lengths": args.bcell_lengths,
            "bcell_window_size": args.bcell_window_size,
            "bcell_effective_threshold": round(bcell_eff_thresh, 6),
            "bcell_max_per_protein": args.bcell_max_per_protein,
            "workers": args.workers,
            "preflight_canary_verified": not args.skip_preflight,
            "top_n_truncation": "Disabled (all unique epitopes passed to Step 2.2b)",
        },
        "counts": {
            "raw_mhc_i_hits": len(mhc_i_hits),
            "raw_mhc_ii_hits": len(mhc_ii_hits),
            "raw_bcell_hits": len(bcell_hits),
            "total_raw_hits": len(all_raw_hits),
            "unique_mhc_i_epitopes": unique_counts["MHC-I"],
            "unique_mhc_ii_epitopes": unique_counts["MHC-II"],
            "unique_bcell_epitopes": unique_counts["Linear-B-cell"],
            "total_unique_epitopes": len(aggregated_epitopes),
        },
        "outputs": {
            "tables": [
                str(per_protein_csv_path),
                str(unique_csv_path),
                str(bcell_regions_csv_path),
                str(raw_csv_path),
            ],
            "figures": [str(fig_path)],
            "per_protein_summary_csv": str(per_protein_csv_path),
            "unique_epitopes_csv": str(unique_csv_path),
            "raw_predictions_csv": str(raw_csv_path),
            "bcell_regions_csv": str(bcell_regions_csv_path),
            "unique_epitopes_fasta": str(unique_fasta_path),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
            "figure_captions": {},
        },
        "warnings": warnings_list,
    }
    fig_caption = _build_step2_2a_figure_caption(metrics_payload)
    metrics_payload["outputs"]["figure_captions"] = {fig_path.name: fig_caption}

    attach_stage2_telemetry(
        metrics_payload,
        start_time,
        fallbacks_used=[],
        step_id="step2_2a",
        run_dir=out_base,
        summary=f"{len(aggregated_epitopes)} unique epitopes (I={unique_counts['MHC-I']}, II={unique_counts['MHC-II']}, B={unique_counts['Linear-B-cell']})",
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    update_figure_captions_json(figs_dir, fig_path.name, fig_caption)
    write_step_summary_markdown(summary_md_path, metrics_payload, per_protein_rows)
    print(
        f"[Step 2.2a] Completed. Total unique epitopes: {len(aggregated_epitopes)} "
        f"(MHC-I={unique_counts['MHC-I']}, MHC-II={unique_counts['MHC-II']}, B-cell={unique_counts['Linear-B-cell']}) | "
        f"Per-protein summary written to {per_protein_csv_path}",
        flush=True,
    )
    return exit_code_for_status(run_status)


def main(argv=None) -> int:
    """Failure-disciplined entry point (B-13): any failure writes structured
    step2_2a failure metrics (error_class network/schema/code + phase),
    marks run_state FAILED, preserves completed sections (per-protein
    cache + partial raw CSV), prints a one-line error -- no traceback as
    primary output -- and exits non-zero."""
    args = parse_args(argv)
    out_base = Path(args.output_dir)
    state: Dict[str, Any] = {
        "start_time": time.perf_counter(),
        "phase": "input_validation",
        "completed_sections": [],
        "partial_hits": [],
    }
    try:
        return _run_main(args, state)
    except Exception as exc:
        error_class = classify_failure_error(exc)
        completed = [c for c in state["completed_sections"] if c != "preflight_canary"]
        partial_outputs: List[str] = []
        if state["partial_hits"]:
            try:
                tables_dir = out_base / "tables"
                tables_dir.mkdir(parents=True, exist_ok=True)
                partial_path = tables_dir / "step2_2a_partial_predictions_raw.csv"
                tmp_path = tables_dir / f".{partial_path.name}.{os.getpid()}.tmp"
                write_raw_predictions_csv(tmp_path, state["partial_hits"])
                os.replace(tmp_path, partial_path)
                partial_outputs.append(str(partial_path))
            except Exception:
                pass
        try:
            write_stage2_failure_metrics(
                run_dir=out_base,
                step_id="step2_2a",
                error_message=str(exc),
                start_time=state["start_time"],
                error_url=IEDB_NG_PIPELINE_URL,
                error_class=error_class,
                phase=state["phase"],
                extra={
                    "step_name": "Epitope Prediction & Per-Protein Yield Breakdown",
                    "completed_sections": completed,
                    "partial_outputs": partial_outputs,
                    "cache_dir": str(out_base / "cache" / "step2_2a"),
                    "cache_keying": (
                        "per-protein cache keyed by SHA-256(sequence + predictor/"
                        "alleles/lengths/cutoff params); rerun skips completed "
                        "proteins/sections and only re-queries missing work"),
                    "input_fasta": args.input_fasta or "",
                },
            )
        except Exception:
            pass
        print(f"ERROR [Step 2.2a] phase={state['phase']} error_class={error_class}: {exc}",
              file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())