#!/usr/bin/env python3
"""
Step 2.2d: Global & Regional HLA Population Coverage Analysis (Official IEDB API).

- Reads final selected epitopes from `<run_dir>/tables/step2_2c_master_selected_epitopes.csv`
  (or `--master-csv <path>`).
- Filters strictly to T-cell epitopes (`MHC-I` and `MHC-II`) and uses ONLY the exact
  HLA alleles bound by each selected epitope (`bound_alleles`). Linear B-cell epitopes
  are excluded from HLA population coverage.
- Queries the official IEDB Population Coverage API across `World` + 16 standard
  geographical regions (or researcher-specified `--populations`) for:
    1. Class I separate
    2. Class II separate
    3. Class I and II combined
- Records exact official IEDB metrics:
    - Projected Population Coverage (%)
    - Average Hit (average number of epitope/HLA combinations recognized)
    - PC90 (minimum number of epitope/HLA hits recognized by 90% of the population)
- Writes publication-ready CSVs, exact IEDB input TSV for provenance, a 300 DPI two-panel
  figure, updated `figures/captions.json`, `metrics/step2_2d_metrics.json`, and
  `metrics/step2_2d_summary.md`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from stage2_schema import (
    attach_stage2_telemetry,
    classify_failure_error,
    write_stage2_failure_metrics,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


IEDB_POP_API_URL = "https://api-nextgen-tools.iedb.org/api/v1/pipeline"
IEDB_POP_RESULTS_URL = "https://api-nextgen-tools.iedb.org/api/v1/results/"


class IEDBNetworkError(RuntimeError):
    """IEDB unreachable / transient HTTP failure (retry later). B-13."""
    error_class = "network"


class IEDBSchemaError(RuntimeError):
    """IEDB response/payload schema mismatch (fix parser/payload). B-13."""
    error_class = "schema"

DEFAULT_POPULATIONS: List[str] = [
    "World",
    "East Asia",
    "Northeast Asia",
    "South Asia",
    "Southeast Asia",
    "Southwest Asia",
    "Europe",
    "East Africa",
    "West Africa",
    "Central Africa",
    "North Africa",
    "South Africa",
    "West Indies",
    "North America",
    "Central America",
    "South America",
    "Oceania",
]

CALC_MODES: List[Tuple[str, str]] = [
    ("Class I", "I"),
    ("Class II", "II"),
    ("Combined", "combined"),
]


def _safe_float(val: Any) -> Optional[float]:
    if val is None:
        return None
    s = str(val).strip().replace("%", "")
    if not s or s.lower() in {"na", "nan", "none", "null", "-"}:
        return None
    try:
        v = float(s)
        return None if math.isnan(v) or math.isinf(v) else v
    except ValueError:
        return None


def _clean_allele_list(raw_alleles: str) -> List[str]:
    if not raw_alleles:
        return []
    parts = [p.strip() for p in re.split(r"[,;\s]+", raw_alleles.strip()) if p.strip()]
    seen = set()
    cleaned: List[str] = []
    for a in parts:
        if a not in seen:
            seen.add(a)
            cleaned.append(a)
    return cleaned


def load_selected_tcell_epitopes(
    master_csv: Path,
) -> Tuple[List[Tuple[str, str, List[str]]], int]:
    """
    Loads MHC-I and MHC-II selected epitopes from Step 2.2c master CSV.
    Returns ([(epitope_type, epitope_seq, [alleles...]), ...], excluded_bcell_count).
    """
    if not master_csv.exists():
        raise FileNotFoundError(
            f"Step 2.2c master selected epitopes file not found: {master_csv}. "
            "Run scripts/11_epitope_shortlisting.py first."
        )

    tcell_entries: List[Tuple[str, str, List[str]]] = []
    excluded_bcell = 0

    with master_csv.open("r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            etype = str(row.get("epitope_type") or "").strip()
            seq = str(row.get("epitope") or "").strip().upper()
            if not seq:
                continue
            if etype.lower().startswith("linear") or "b-cell" in etype.lower() or "bcell" in etype.lower():
                excluded_bcell += 1
                continue
            if etype not in {"MHC-I", "MHC-II"}:
                continue

            alleles = _clean_allele_list(str(row.get("bound_alleles") or ""))
            if not alleles:
                continue
            tcell_entries.append((etype, seq, alleles))

    return tcell_entries, excluded_bcell


def build_iedb_sequence_text(entries: Sequence[Tuple[str, str, List[str]]]) -> str:
    """
    Formats tab-delimited `epitope\tallele1,allele2,...` text expected by IEDB Population Coverage.
    """
    lines: List[str] = []
    for _, seq, alleles in entries:
        lines.append(f"{seq}\t{','.join(alleles)}")
    return "\n".join(lines) + "\n"


def _submit_iedb_population_api(
    sequence_text: str,
    populations: Sequence[str],
    timeout: float = 120,
    retries: int = 3,
    backoff_base: float = 2.0,
    deadline: Optional[float] = None,
) -> str:
    payload = json.dumps(
        {
            "pipeline_id": "",
            "run_stage_range": [1, 1],
            "stages": [
                {
                    "stage_number": 1,
                    "tool_group": "population_coverage",
                    "epitope_alleles": sequence_text,
                    "input_parameters": {
                        "populations": list(populations),
                        "population_grouping": "geographic",
                        "data_source": "afnd",
                    },
                }
            ],
        }
    ).encode("utf-8")

    retries = max(1, int(retries))
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        eff_timeout = timeout
        if deadline is not None:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise IEDBNetworkError(
                    "IEDB Population Coverage canary budget exhausted; API unreachable or too slow")
            eff_timeout = min(float(timeout), remaining)
        try:
            req = urllib.request.Request(
                IEDB_POP_API_URL,
                data=payload,
                headers={
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                    "User-Agent": "mesv-bio-skill/2.2d",
                },
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=eff_timeout) as resp:
                body = resp.read().decode("utf-8", errors="replace")
                if resp.status == 200 and body.strip():
                    response = json.loads(body)
                    errors = response.get("errors") or []
                    if errors:
                        raise IEDBSchemaError(
                            "IEDB Population Coverage API rejected the request: "
                            + "; ".join(str(error) for error in errors)
                        )
                    result_id = response.get("result_id")
                    if not result_id:
                        raise IEDBSchemaError(
                            "IEDB Population Coverage API response did not include result_id: "
                            + body[:1000]
                        )
                    return str(result_id)
                raise IEDBSchemaError(f"Unexpected HTTP {resp.status} from IEDB Population Coverage API.")
        except IEDBSchemaError:
            raise
        except urllib.error.HTTPError as exc:
            if exc.code in {408, 429, 500, 502, 503, 504}:
                last_err = exc
                if attempt < retries:
                    time.sleep(min(30.0, backoff_base * attempt))
                    continue
                raise IEDBNetworkError(
                    f"HTTP {exc.code} from IEDB Population Coverage API after {retries} attempts") from exc
            raise IEDBSchemaError(f"HTTP {exc.code} from IEDB Population Coverage API") from exc
        except json.JSONDecodeError as exc:
            raise IEDBSchemaError(f"Non-JSON response from IEDB Population Coverage API: {exc}") from exc
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(min(30.0, backoff_base * attempt))
                continue
            raise IEDBNetworkError(
                f"IEDB Population Coverage API submission failed after {retries} attempts: {last_err}") from exc
    raise IEDBNetworkError(  # pragma: no cover
        f"IEDB Population Coverage API submission failed after {retries} attempts: {last_err}")


def _get_iedb_population_result(
    result_id: str,
    timeout: float = 120,
    max_wait_seconds: float = 1800,
    deadline: Optional[float] = None,
) -> Dict[str, Any]:
    result_url = IEDB_POP_RESULTS_URL + urllib.parse.quote(result_id, safe="")
    poll_deadline = time.monotonic() + max_wait_seconds
    if deadline is not None:
        poll_deadline = min(poll_deadline, deadline)
    last_poll_err: Optional[Exception] = None
    while time.monotonic() < poll_deadline:
        req = urllib.request.Request(
            result_url,
            headers={"Accept": "application/json", "User-Agent": "mesv-bio-skill/2.2d"},
        )
        try:
            remaining = poll_deadline - time.monotonic()
            with urllib.request.urlopen(req, timeout=min(float(timeout), max(1.0, remaining))) as resp:
                body = resp.read().decode("utf-8", errors="replace")
            response = json.loads(body)
        except json.JSONDecodeError as exc:
            raise IEDBSchemaError(f"Non-JSON IEDB result {result_id}: {exc}") from exc
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as exc:
            # Transient poll failure: retry until the deadline, then fail
            # as network -- never hang past the budget (B-13).
            last_poll_err = exc
            time.sleep(min(5.0, max(0.0, poll_deadline - time.monotonic())))
            continue

        status = str(response.get("status") or "").lower()
        if status == "done":
            return response
        if status in {"error", "failed"}:
            raise IEDBSchemaError(
                f"IEDB Population Coverage job {result_id} ended with status '{status}': "
                f"{response.get('errors') or response.get('error') or response}"
            )
        if status not in {"queued", "pending", "running", "processing"}:
            raise IEDBSchemaError(
                f"IEDB Population Coverage job {result_id} returned unexpected status "
                f"'{status or 'missing'}': {response}"
            )
        time.sleep(min(5.0, max(0.0, poll_deadline - time.monotonic())))

    raise IEDBNetworkError(
        f"IEDB Population Coverage job {result_id} did not finish within "
        f"{max_wait_seconds} seconds"
        + (f" (last poll error: {last_poll_err})" if last_poll_err else "")
    )


def _post_iedb_population_api(
    sequence_text: str,
    populations: Sequence[str],
    timeout: float = 120,
    max_wait_seconds: float = 1800,
    retries: int = 3,
    backoff_base: float = 2.0,
    deadline: Optional[float] = None,
) -> Dict[str, Any]:
    result_id = _submit_iedb_population_api(
        sequence_text, populations, timeout=timeout, retries=retries,
        backoff_base=backoff_base, deadline=deadline)
    return _get_iedb_population_result(
        result_id,
        timeout=timeout,
        max_wait_seconds=max_wait_seconds,
        deadline=deadline,
    )


def parse_iedb_population_response(response: Dict[str, Any]) -> List[Dict[str, Any]]:
    """
    Parses the official Next-Generation IEDB Population Coverage summary table.
    """
    data = response.get("data")
    result_tables = data.get("results", []) if isinstance(data, dict) else []
    summary = next(
        (
            table
            for table in result_tables
            if isinstance(table, dict)
            and table.get("type") == "population_coverage_summary_table"
        ),
        None,
    )
    if not summary:
        raise IEDBSchemaError(
            "IEDB Population Coverage response did not contain its summary table: "
            + json.dumps(response)[:1500]
        )

    columns = {
        str(column.get("name")): index
        for index, column in enumerate(summary.get("table_columns") or [])
        if isinstance(column, dict) and column.get("name")
    }
    required = {"population", "mhc_class", "coverage", "average_hit", "pc90"}
    missing = required - columns.keys()
    if missing:
        raise IEDBSchemaError(f"IEDB Population Coverage summary is missing columns: {sorted(missing)}")

    mode_labels = {"i": "Class I", "ii": "Class II", "combined": "Combined"}
    rows: List[Dict[str, Any]] = []
    for data_row in summary.get("table_data") or []:
        try:
            population = str(data_row[columns["population"]])
            raw_mode = str(data_row[columns["mhc_class"]]).strip().lower()
            mode = mode_labels[raw_mode]
            coverage = _safe_float(data_row[columns["coverage"]])
            average_hit = _safe_float(data_row[columns["average_hit"]])
            pc90 = _safe_float(data_row[columns["pc90"]])
        except (IndexError, KeyError) as exc:
            raise IEDBSchemaError(f"Malformed IEDB Population Coverage row: {data_row}") from exc
        if coverage is None or average_hit is None or pc90 is None:
            raise IEDBSchemaError(f"IEDB Population Coverage row contains a missing metric: {data_row}")
        rows.append(
            {
                "population": population,
                "mode": mode,
                "coverage_pct": round(coverage, 2),
                "average_hit": round(average_hit, 3),
                "pc90": round(pc90, 3),
            }
        )
    return rows


def run_canary_preflight(timeout: float = 10, max_wait_seconds: float = 45,
                         retries: int = 2, budget_seconds: float = 45,
                         backoff_base: float = 1.0) -> None:
    """
    Fail-fast 1-epitope canary against the IEDB Population Coverage API
    (B-13): 10 s timeout, 2 attempts, 45 s total budget by default, so an
    unreachable API fails in well under a minute. Configurable via
    --canary-timeout/--canary-attempts/--canary-budget-seconds.
    """
    canary_text = "GILGFVFTL\tHLA-A*02:01\n"
    deadline = time.monotonic() + max(1.0, float(budget_seconds))
    response = _post_iedb_population_api(
        sequence_text=canary_text,
        populations=["World"],
        timeout=timeout,
        max_wait_seconds=min(max_wait_seconds, budget_seconds),
        retries=retries,
        backoff_base=backoff_base,
        deadline=deadline,
    )
    parsed = parse_iedb_population_response(response)
    world_class_i = next(
        (
            row
            for row in parsed
            if row["population"].lower() == "world" and row["mode"] == "Class I"
        ),
        None,
    )
    if not world_class_i or world_class_i["coverage_pct"] <= 0.0:
        raise IEDBSchemaError(
            "IEDB Population Coverage API canary preflight failed to return valid World coverage. "
            f"Parsed response preview: {json.dumps(parsed)[:500]}"
        )


def pivot_population_summary(
    long_rows: Sequence[Dict[str, Any]],
    population_order: Sequence[str],
) -> List[Dict[str, Any]]:
    by_pop: Dict[str, Dict[str, Dict[str, Any]]] = {}
    for r in long_rows:
        by_pop.setdefault(r["population"], {})[r["mode"]] = r

    ordered_pops = [p for p in population_order if p in by_pop]
    for p in by_pop:
        if p not in ordered_pops:
            ordered_pops.append(p)

    summary_rows: List[Dict[str, Any]] = []
    for pop in ordered_pops:
        m = by_pop[pop]
        c1 = m.get("Class I", {})
        c2 = m.get("Class II", {})
        cb = m.get("Combined", {})
        summary_rows.append(
            {
                "population": pop,
                "class_i_coverage_pct": c1.get("coverage_pct", ""),
                "class_i_average_hit": c1.get("average_hit", ""),
                "class_i_pc90": c1.get("pc90", ""),
                "class_ii_coverage_pct": c2.get("coverage_pct", ""),
                "class_ii_average_hit": c2.get("average_hit", ""),
                "class_ii_pc90": c2.get("pc90", ""),
                "combined_coverage_pct": cb.get("coverage_pct", ""),
                "combined_average_hit": cb.get("average_hit", ""),
                "combined_pc90": cb.get("pc90", ""),
            }
        )
    return summary_rows


def build_allele_contribution_rows(master_csv: Path) -> List[Dict[str, Any]]:
    """
    Summarizes allele-level drivers for each shortlisted MHC-I and MHC-II T-cell epitope
    from Step 2.2c master selected epitopes CSV.
    """
    rows: List[Dict[str, Any]] = []
    if not master_csv.exists():
        return rows
    with master_csv.open("r", newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            etype = str(row.get("epitope_type") or "").strip()
            if etype not in {"MHC-I", "MHC-II"}:
                continue
            alleles = _clean_allele_list(str(row.get("bound_alleles") or ""))
            rows.append(
                {
                    "selection_order": int(float(row.get("selection_order") or 0)),
                    "class_selection_rank": int(float(row.get("class_selection_rank") or 0)),
                    "epitope_type": etype,
                    "epitope": str(row.get("epitope") or "").strip().upper(),
                    "primary_gene_symbol": str(row.get("primary_gene_symbol") or "").strip(),
                    "bound_alleles_count": len(alleles) if alleles else int(float(row.get("bound_alleles_count") or 0)),
                    "allele_panel_coverage_pct": _safe_float(row.get("allele_panel_coverage_pct")) or 0.0,
                    "bound_alleles": ";".join(alleles),
                }
            )
    return rows


def load_cached_summary_csv(summary_csv: Path) -> List[Dict[str, Any]]:
    if not summary_csv.exists():
        raise FileNotFoundError(
            f"Cannot run --refresh-local-only: cached summary CSV not found at {summary_csv}"
        )
    rows: List[Dict[str, Any]] = []
    with summary_csv.open("r", newline="", encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            rows.append(
                {
                    "population": str(r.get("population") or "").strip(),
                    "class_i_coverage_pct": _safe_float(r.get("class_i_coverage_pct")) or 0.0,
                    "class_i_average_hit": _safe_float(r.get("class_i_average_hit")) or 0.0,
                    "class_i_pc90": _safe_float(r.get("class_i_pc90")) or 0.0,
                    "class_ii_coverage_pct": _safe_float(r.get("class_ii_coverage_pct")) or 0.0,
                    "class_ii_average_hit": _safe_float(r.get("class_ii_average_hit")) or 0.0,
                    "class_ii_pc90": _safe_float(r.get("class_ii_pc90")) or 0.0,
                    "combined_coverage_pct": _safe_float(r.get("combined_coverage_pct")) or 0.0,
                    "combined_average_hit": _safe_float(r.get("combined_average_hit")) or 0.0,
                    "combined_pc90": _safe_float(r.get("combined_pc90")) or 0.0,
                }
            )
    if not rows:
        raise RuntimeError(f"Cached population coverage summary CSV is empty: {summary_csv}")
    return rows


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def generate_population_coverage_figure(
    fig_path: Path,
    summary_rows: Sequence[Dict[str, Any]],
) -> None:
    if plt is None or not summary_rows:
        return

    pops = [r["population"] for r in summary_rows]
    c1_vals = [float(r["class_i_coverage_pct"] or 0.0) for r in summary_rows]
    c2_vals = [float(r["class_ii_coverage_pct"] or 0.0) for r in summary_rows]
    cb_vals = [float(r["combined_coverage_pct"] or 0.0) for r in summary_rows]
    avg_hits = [float(r["combined_average_hit"] or 0.0) for r in summary_rows]
    pc90_vals = [float(r["combined_pc90"] or 0.0) for r in summary_rows]

    fig, axes = plt.subplots(1, 2, figsize=(14.4, 6.2), dpi=160)

    # Panel A: Grouped bar chart of Class I, Class II, and Combined Coverage (%)
    n = len(pops)
    x = list(range(n))
    w = 0.27
    axes[0].bar([i - w for i in x], c1_vals, width=w, label="MHC-I (CTL)", color="#0f766e")
    axes[0].bar(x, c2_vals, width=w, label="MHC-II (HTL)", color="#b45309")
    axes[0].bar([i + w for i in x], cb_vals, width=w, label="Combined (I + II)", color="#1d4ed8")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(pops, rotation=40, ha="right", fontsize=8.0)
    axes[0].set_ylim(0, 108)
    axes[0].set_ylabel("Projected Population Coverage (%)")
    axes[0].set_title("A. Global & Regional HLA Population Coverage (%)")
    axes[0].axhline(90.0, color="#64748b", linestyle=":", linewidth=1.0, alpha=0.75)
    axes[0].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="lower right")
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Combined Average Hit vs PC90 across populations
    y_pos = list(range(n))
    y_rev = list(reversed(y_pos))
    pops_rev = list(reversed(pops))
    hits_rev = list(reversed(avg_hits))
    pc90_rev = list(reversed(pc90_vals))

    bar_h = 0.38
    axes[1].barh([y + bar_h / 2 for y in y_pos], hits_rev, height=bar_h, label="Combined Average Hit", color="#0f766e", alpha=0.88)
    axes[1].barh([y - bar_h / 2 for y in y_pos], pc90_rev, height=bar_h, label="Combined PC90", color="#d97706", alpha=0.88)
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels(pops_rev, fontsize=8.0)
    axes[1].set_xlabel("Recognized Epitope-HLA Combinations")
    axes[1].set_title("B. Combined Epitope Recognition Depth (Average Hit & PC90)")
    axes[1].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="lower right")
    axes[1].grid(axis="x", linestyle="--", alpha=0.35)

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)


def update_figure_captions_json(
    figs_dir: Path,
    fig_filename: str,
    metrics_payload: Dict[str, Any],
) -> None:
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    c = metrics_payload["counts"]
    w = metrics_payload["world_coverage"]
    captions[fig_filename] = (
        f"Step 2.2d Global & Regional HLA Population Coverage computed via the official IEDB Population Coverage API "
        f"using {c['input_mhc_i_epitopes']} selected MHC-I (CTL) and {c['input_mhc_ii_epitopes']} selected MHC-II (HTL) epitopes "
        f"with their exact bound HLA alleles ({c['excluded_bcell_epitopes']} linear B-cell epitopes excluded). "
        f"World projected coverage: Combined = {w['combined_coverage_pct']}% "
        f"(Average Hit = {w['combined_average_hit']}, PC90 = {w['combined_pc90']}), "
        f"MHC-I = {w['class_i_coverage_pct']}%, MHC-II = {w['class_ii_coverage_pct']}%. "
        f"Panel A compares MHC-I, MHC-II, and Combined coverage percentages across {c['populations_evaluated']} populations. "
        f"Panel B reports combined epitope recognition depth (Average Hit and PC90) per region."
    )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
    summary_rows: Sequence[Dict[str, Any]],
) -> None:
    c = metrics_payload["counts"]
    w = metrics_payload["world_coverage"]

    table_lines = [
        "| Population / Region | MHC-I Cov (%) | MHC-II Cov (%) | Combined Cov (%) | Combined Avg Hit | Combined PC90 |",
        "| :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in summary_rows:
        pop_fmt = f"**{r['population']}**" if r["population"].lower() == "world" else r["population"]
        table_lines.append(
            f"| {pop_fmt} | {r['class_i_coverage_pct']}% | {r['class_ii_coverage_pct']}% | "
            f"**{r['combined_coverage_pct']}%** | {r['combined_average_hit']} | {r['combined_pc90']} |"
        )
    pop_table_md = "\n".join(table_lines)

    md_text = f"""# Step 2.2d: Global & Regional HLA Population Coverage (Official IEDB API)

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`).
- **Official Server Endpoint:** `{metrics_payload['parameters']['iedb_endpoint']}`.
- **Input T-Cell Epitopes:** **{c['input_mhc_i_epitopes']} MHC-I (CTL)** + **{c['input_mhc_ii_epitopes']} MHC-II (HTL)** = **{c['total_tcell_epitopes']}** epitopes using exact epitope-specific `bound_alleles` ({c['excluded_bcell_epitopes']} Linear B-cell epitopes excluded).
- **World Projected Coverage:** **Combined: {w['combined_coverage_pct']}%** (Average Hit: `{w['combined_average_hit']}`, PC90: `{w['combined_pc90']}`) | **MHC-I: {w['class_i_coverage_pct']}%** | **MHC-II: {w['class_ii_coverage_pct']}%**.

## Global & Regional Population Coverage Breakdown

{pop_table_md}

## Output Files

- Pivoted regional summary table: `tables/step2_2d_population_coverage_summary.csv`
- Full long-format IEDB metrics table: `tables/step2_2d_population_coverage.csv`
- Allele-level contribution breakdown: `tables/step2_2d_allele_contribution.csv`
- Exact IEDB input provenance TSV: `tables/step2_2d_iedb_input.tsv`
- Summary figure: `figures/step2_2d_population_coverage.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.2d: Global & Regional HLA Population Coverage via Official IEDB API.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument(
        "--run-dir",
        required=True,
        help="Active run directory (e.g. results/GSE52778_run).",
    )
    parser.add_argument(
        "--master-csv",
        default=None,
        help="Optional override path to step2_2c_master_selected_epitopes.csv.",
    )
    parser.add_argument(
        "--populations",
        default=None,
        help="Optional comma-separated list of IEDB populations/regions (default: World + 16 geographical regions).",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=120,
        help="HTTP request timeout in seconds for official IEDB API calls (default: 120).",
    )
    parser.add_argument(
        "--max-wait-seconds",
        type=int,
        default=1800,
        help="Maximum wait for each official IEDB result job (default: 1800).",
    )
    parser.add_argument(
        "--skip-preflight",
        action="store_true",
        help="Skip lightweight 1-epitope canary check against official IEDB API.",
    )
    parser.add_argument(
        "--canary-timeout", type=float,
        default=float(os.environ.get("IEDB_CANARY_TIMEOUT", "20")),
        help="Per-request timeout for the fail-fast canary (default: 20s, env IEDB_CANARY_TIMEOUT).",
    )
    parser.add_argument(
        "--canary-attempts", type=int,
        default=int(os.environ.get("IEDB_CANARY_ATTEMPTS", "2")),
        help="Max attempts per canary request (default: 2, env IEDB_CANARY_ATTEMPTS).",
    )
    parser.add_argument(
        "--canary-budget-seconds", type=float,
        default=float(os.environ.get("IEDB_CANARY_BUDGET_SECONDS", "90")),
        help="Total canary budget (default: 90s, env IEDB_CANARY_BUDGET_SECONDS).",
    )
    parser.add_argument(
        "--refresh-local-only",
        action="store_true",
        help="Reuse existing step2_2d_population_coverage_summary.csv on disk without querying remote IEDB APIs.",
    )
    return parser.parse_args(argv)


def _run_main(args, state: Dict[str, Any]) -> int:
    start_time = state["start_time"]
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"
    cache_dir = run_dir / "cache" / "step2_2d"

    for d in (tables_dir, metrics_dir, figs_dir, cache_dir):
        d.mkdir(parents=True, exist_ok=True)

    master_csv = Path(args.master_csv) if args.master_csv else (tables_dir / "step2_2c_master_selected_epitopes.csv")
    tcell_entries, excluded_bcell = load_selected_tcell_epitopes(master_csv)
    if not tcell_entries:
        raise RuntimeError(f"No MHC-I or MHC-II epitopes with bound alleles found in {master_csv}.")

    mhc_i_entries = [e for e in tcell_entries if e[0] == "MHC-I"]
    mhc_ii_entries = [e for e in tcell_entries if e[0] == "MHC-II"]

    populations = (
        [p.strip() for p in args.populations.split(",") if p.strip()]
        if args.populations
        else list(DEFAULT_POPULATIONS)
    )

    seq_text_all = build_iedb_sequence_text(tcell_entries)
    iedb_input_tsv = tables_dir / "step2_2d_iedb_input.tsv"
    iedb_input_tsv.write_text(seq_text_all, encoding="utf-8")

    long_csv = tables_dir / "step2_2d_population_coverage.csv"
    summary_csv = tables_dir / "step2_2d_population_coverage_summary.csv"
    allele_contrib_csv = tables_dir / "step2_2d_allele_contribution.csv"
    fig_path = figs_dir / "step2_2d_population_coverage.png"
    metrics_path = metrics_dir / "step2_2d_metrics.json"
    summary_md_path = metrics_dir / "step2_2d_summary.md"

    allele_contrib_rows = build_allele_contribution_rows(master_csv)
    write_csv(allele_contrib_csv, allele_contrib_rows)

    state["completed_sections"].extend(["iedb_input_tsv", "allele_contribution_csv"])
    if args.refresh_local_only:
        state["phase"] = "refresh_local_only"
        print(f"[Step 2.2d] Refreshing local tables/metrics from cached {summary_csv}...", flush=True)
        summary_rows = load_cached_summary_csv(summary_csv)
        populations = [r["population"] for r in summary_rows]
    else:
        if not args.skip_preflight:
            print("[Step 2.2d] Running canary preflight against official IEDB Population Coverage API...", flush=True)
            state["phase"] = "preflight_canary"
            run_canary_preflight(
                timeout=args.canary_timeout,
                retries=args.canary_attempts,
                budget_seconds=args.canary_budget_seconds,
            )
            print("[Step 2.2d] Canary preflight PASSED.", flush=True)

        print(
            f"[Step 2.2d] Querying official IEDB Next-Generation Population Coverage "
            f"for {len(tcell_entries)} T-cell epitopes across {len(populations)} populations...",
            flush=True,
        )
        state["phase"] = "population_coverage_query"
        raw_response = _post_iedb_population_api(
            sequence_text=seq_text_all,
            populations=populations,
            timeout=args.timeout,
            max_wait_seconds=args.max_wait_seconds,
        )
        (cache_dir / "iedb_population_coverage_raw.json").write_text(
            json.dumps(raw_response, indent=2),
            encoding="utf-8",
        )
        all_long_rows = parse_iedb_population_response(raw_response)
        expected_rows = {(population, mode) for population in populations for mode, _ in CALC_MODES}
        actual_rows = {(row["population"], row["mode"]) for row in all_long_rows}
        if actual_rows != expected_rows:
            missing_rows = sorted(expected_rows - actual_rows)
            unexpected_rows = sorted(actual_rows - expected_rows)
            raise IEDBSchemaError(
                "IEDB Population Coverage returned an incomplete or unexpected population/mode set. "
                f"Missing: {missing_rows}; unexpected: {unexpected_rows}"
            )

        state["completed_sections"].append("population_coverage_query")
        state["phase"] = "aggregation_and_outputs"
        summary_rows = pivot_population_summary(all_long_rows, populations)
        write_csv(long_csv, all_long_rows)
        write_csv(summary_csv, summary_rows)

    generate_population_coverage_figure(fig_path, summary_rows)

    world_row = next((r for r in summary_rows if r["population"].lower() == "world"), summary_rows[0])
    world_cov = {
        "class_i_coverage_pct": world_row.get("class_i_coverage_pct", 0.0),
        "class_ii_coverage_pct": world_row.get("class_ii_coverage_pct", 0.0),
        "combined_coverage_pct": world_row.get("combined_coverage_pct", 0.0),
        "combined_average_hit": world_row.get("combined_average_hit", 0.0),
        "combined_pc90": world_row.get("combined_pc90", 0.0),
    }

    warnings_list: List[str] = []
    for r in summary_rows:
        comb_cov = _safe_float(r.get("combined_coverage_pct"))
        if comb_cov is not None and comb_cov < 70.0:
            warnings_list.append(
                f"Regional coverage below 70%: {r['population']} combined coverage is {comb_cov}% "
                f"(MHC-I={r.get('class_i_coverage_pct')}%, MHC-II={r.get('class_ii_coverage_pct')}%). "
                "Caveat: AFND regional coverage is sensitive to population-specific alleles outside the 27-allele reference panel."
            )

    # B-16: zero/missing population coverage is a WARN result (exit 0), not
    # a progression gate -- construct assembly does not consume coverage.
    # It is never labelled PASS.
    run_status = "PASS" if len(summary_rows) > 0 and float(world_cov["combined_coverage_pct"] or 0.0) > 0.0 else "WARN"
    if run_status != "PASS":
        warnings_list.append("World combined population coverage is missing or <= 0%.")

    metrics_payload = {
        "step": "2.2d_population_coverage",
        "step_name": "Global & Regional HLA Population Coverage",
        "status": run_status,
        "qc_status": run_status,
        "input_master_csv": str(master_csv),
        "parameters": {
            "iedb_endpoint": IEDB_POP_API_URL,
            "calculation_modes": [m[0] for m in CALC_MODES],
            "populations_requested": populations,
            "population_data_source": "afnd",
            "population_grouping": "geographic",
            "preflight_passed": False if args.refresh_local_only else (not args.skip_preflight),
            "refresh_local_only": args.refresh_local_only,
        },
        "counts": {
            "input_mhc_i_epitopes": len(mhc_i_entries),
            "input_mhc_ii_epitopes": len(mhc_ii_entries),
            "total_tcell_epitopes": len(tcell_entries),
            "excluded_bcell_epitopes": excluded_bcell,
            "populations_evaluated": len(summary_rows),
        },
        "world_coverage": world_cov,
        "outputs": {
            "tables": [
                str(summary_csv),
                str(long_csv),
                str(allele_contrib_csv),
            ],
            "figures": [str(fig_path)],
            "population_coverage_summary_csv": str(summary_csv),
            "population_coverage_long_csv": str(long_csv),
            "allele_contribution_csv": str(allele_contrib_csv),
            "iedb_input_tsv": str(iedb_input_tsv),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
        },
        "warnings": warnings_list,
    }

    attach_stage2_telemetry(
        metrics_payload,
        start_time,
        fallbacks_used=[],
        step_id="step2_2d",
        run_dir=run_dir,
        summary=f"World combined={world_cov['combined_coverage_pct']}%",
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    update_figure_captions_json(figs_dir, fig_path.name, metrics_payload)
    write_step_summary_markdown(summary_md_path, metrics_payload, summary_rows)

    print(
        f"[Step 2.2d] Completed. World Combined Coverage = {world_cov['combined_coverage_pct']}% "
        f"(Class I = {world_cov['class_i_coverage_pct']}%, Class II = {world_cov['class_ii_coverage_pct']}%, "
        f"Avg Hit = {world_cov['combined_average_hit']}, PC90 = {world_cov['combined_pc90']}) | "
        f"Summary -> {summary_csv}",
        flush=True,
    )
    return exit_code_for_status(run_status)



def main(argv=None) -> int:
    """Failure-disciplined entry point (B-13): structured step2_2d failure
    metrics (error_class + phase), run_state FAILED, completed local
    artifacts preserved, one-line error, non-zero exit, no traceback."""
    args = parse_args(argv)
    run_dir = Path(args.run_dir)
    state: Dict[str, Any] = {
        "start_time": time.perf_counter(),
        "phase": "input_validation",
        "completed_sections": [],
    }
    try:
        return _run_main(args, state)
    except Exception as exc:
        error_class = classify_failure_error(exc)
        try:
            write_stage2_failure_metrics(
                run_dir=run_dir,
                step_id="step2_2d",
                error_message=str(exc),
                start_time=state["start_time"],
                error_url=IEDB_POP_API_URL,
                error_class=error_class,
                phase=state["phase"],
                extra={
                    "step_name": "Global & Regional HLA Population Coverage",
                    "completed_sections": list(state["completed_sections"]),
                },
            )
        except Exception:
            pass
        print(f"ERROR [Step 2.2d] phase={state['phase']} error_class={error_class}: {exc}",
              file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())