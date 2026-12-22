#!/usr/bin/env python3
"""
Stage 1, Step 1.1: Dynamic RNA-Seq Data Ingestion, Multi-Group Subsetting & Cleaning
Features:
  - Native multi-group subsetting (--filter-col with --keep-values or --exclude-values)
  - Native regex metadata column extraction (--extract-col-from / --extract-col-name / --extract-regex)
    for paired donor/patient IDs embedded in GEO sample titles without ad-hoc manual scripts
  - Auto-detection of input gene_id_format (entrez_id, ensembl_id, gene_symbol, mixed)
  - Strict integer-count, NaN, negative-value, duplicate-gene, and library-size QC
  - 300 DPI PNG + editable vector SVG figures and manuscript-ready step1_1_summary.md

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_1_*.csv
  - <run_dir>/figures/step1_1_*.png (+ .svg) + merged captions.json
  - <run_dir>/metrics/step1_1_metrics.json & step1_1_summary.md
"""

import argparse
import json
import math
import re
import sys
import time
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from run_state import update_step_state
from stage1_utils import (
    CountValidationError,
    build_execution_telemetry,
    collect_reproducibility_manifest,
    detect_candidate_pairing_columns,
    utc_now_iso,
    validate_raw_count_matrix,
    write_failure_metrics,
    write_json_atomic,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


def detect_sep(filepath: Path) -> str:
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        header = f.readline()
    return "\t" if header.count("\t") > header.count(",") else ","


HTSEQ_SUMMARY_ROWS = frozenset({
    "__no_feature", "__ambiguous", "__too_low_aQual", "__not_aligned",
    "__alignment_not_unique",
})


def is_htseq_summary_row(gene_id: str) -> bool:
    """HTSeq-count appends __-prefixed summary rows (alignment accounting,
    not genes). They must never reach DE: huge counts distort size factors
    and they are called as significant 'DEGs' (S-01, GSE268487)."""
    gid = str(gene_id).strip()
    return gid in HTSEQ_SUMMARY_ROWS or gid.startswith("__")


def parse_multi_values(raw_val: str | None) -> list[str]:
    """Parse comma- or pipe-delimited group values cleanly."""
    if not raw_val:
        return []
    delim = "|" if ("|" in raw_val and "," not in raw_val) else ","
    return [v.strip() for v in raw_val.split(delim) if v.strip()]


def detect_gene_id_format(gene_ids: list[str]) -> str:
    """Classify gene identifier namespace as entrez_id, ensembl_id, gene_symbol, or mixed."""
    cleaned = [str(x).strip() for x in gene_ids if str(x).strip()]
    if not cleaned:
        return "unknown"
    n = len(cleaned)
    n_entrez = sum(1 for x in cleaned if re.fullmatch(r"\d+", x))
    n_ensembl = sum(
        1 for x in cleaned if re.fullmatch(r"ENS[A-Z0-9]*\d+(?:\.\d+)?", x, flags=re.IGNORECASE)
    )
    if n_entrez / n >= 0.90:
        return "entrez_id"
    if n_ensembl / n >= 0.90:
        return "ensembl_id"
    if (n_entrez / n < 0.10) and (n_ensembl / n < 0.10):
        return "gene_symbol"
    return "mixed"


def find_sample_col(meta_df: pd.DataFrame, user_col: str | None) -> str:
    if user_col:
        if user_col not in meta_df.columns:
            raise ValueError(
                f"Specified --sample-col '{user_col}' not found in metadata. "
                f"Available columns: {list(meta_df.columns)}"
            )
        return user_col

    candidates = ["sample", "sample_id", "sampleid", "samples", "id", "run", "gsm"]
    lower_map = {c.lower().strip(): c for c in meta_df.columns}
    for cand in candidates:
        if cand in lower_map:
            return lower_map[cand]
    return meta_df.columns[0]


def resolve_group_col(meta_df: pd.DataFrame, sample_col: str, user_col: str | None) -> str | None:
    """Resolve biological condition/group column for group-aware filterByExpr."""
    n_samples = len(meta_df)
    if user_col:
        if user_col not in meta_df.columns:
            sys.exit(
                f"ERROR: Specified --group-col '{user_col}' not found in metadata. "
                f"Available columns: {list(meta_df.columns)}"
            )
        return user_col

    preferred = ["condition", "group", "treatment", "tissue", "status", "disease", "phenotype", "genotype", "dex"]
    lower_map = {c.lower().strip(): c for c in meta_df.columns if c != sample_col}
    for cand in preferred:
        if cand in lower_map:
            col = lower_map[cand]
            n_uniq = meta_df[col].nunique(dropna=True)
            if 2 <= n_uniq <= max(2, n_samples // 2):
                return col

    for col in meta_df.columns:
        if col == sample_col or col.lower() in {"title", "patient_id", "donor_id"}:
            continue
        n_uniq = meta_df[col].nunique(dropna=True)
        if 2 <= n_uniq <= max(2, n_samples // 2):
            return col
    return None


def compute_edger_filter_mask(
    counts_aligned: pd.DataFrame,
    meta_aligned: pd.DataFrame,
    sample_col: str,
    group_col: str | None,
    min_count: int = 10,
    min_total_count: int = 15,
    large_n: int = 10,
    min_prop: float = 0.7,
) -> tuple[pd.Series, dict]:
    """
    Exact Chen et al. (2016) F1000Research edgeR::filterByExpr low-count filter:
      - cpm_cutoff = (min_count / median(lib_size)) * 1e6
      - n_min = smallest group sample size
      - k = n_min if n_min <= large_n else large_n + (n_min - large_n) * min_prop
      - Keep genes with CPM >= cpm_cutoff in >= ceil(k) samples AND total counts >= min_total_count.
    """
    lib_sizes = counts_aligned.sum(axis=0).astype(float)
    med_lib = float(np.median(lib_sizes.values))
    if med_lib <= 0:
        sys.exit("ERROR: Median library size is <= 0; cannot compute filterByExpr CPM cutoff.")

    cpm_cutoff = (float(min_count) / med_lib) * 1e6
    cpm_df = counts_aligned.div(lib_sizes, axis=1) * 1e6

    n_samples = int(counts_aligned.shape[1])
    if group_col and group_col in meta_aligned.columns:
        grp_vals = meta_aligned[group_col].astype(str).str.strip()
        if (grp_vals == "").any():
            sys.exit(f"ERROR: Empty group labels found in metadata column '{group_col}'.")
        vc = grp_vals.value_counts()
        n_min = int(vc.min())
    else:
        n_min = n_samples

    k_exact = float(n_min) if n_min <= large_n else float(large_n) + float(n_min - large_n) * float(min_prop)
    k_ceil = max(1, min(n_samples, int(math.ceil(k_exact))))

    keep_mask = ((cpm_df >= cpm_cutoff).sum(axis=1) >= k_ceil) & (counts_aligned.sum(axis=1) >= min_total_count)
    rule_info = {
        "filter_mode": "edger",
        "method": "Chen et al. (2016) edgeR::filterByExpr",
        "group_column_used": group_col,
        "n_min": n_min,
        "k_exact": round(k_exact, 4),
        "k_ceil": k_ceil,
        "cpm_cutoff": round(cpm_cutoff, 6),
        "median_library_size_pre_filter": int(round(med_lib)),
        "min_count": int(min_count),
        "min_total_count": int(min_total_count),
        "large_n": int(large_n),
        "min_prop": float(min_prop),
        "effective_min_samples": k_ceil,
    }
    return keep_mask, rule_info


def merge_captions(fig_dir: Path, new_captions: dict) -> None:
    """Safely merge new figure captions into shared figures/captions.json."""
    cap_path = fig_dir / "captions.json"
    existing = {}
    if cap_path.exists():
        try:
            existing = json.loads(cap_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}
    existing.update(new_captions)
    cap_path.write_text(json.dumps(existing, indent=2), encoding="utf-8")


def generate_figures(
    fig_dir: Path,
    genes_before: int,
    genes_retained: int,
    genes_removed: int,
    lib_sizes: pd.Series,
    min_count: int,
    min_samples: int,
    filter_desc: str = "",
) -> tuple[dict, list[str]]:
    plt.rcParams["svg.fonttype"] = "none"
    fig_dir.mkdir(parents=True, exist_ok=True)
    captions = {}
    svg_files = []

    # Figure 1: Gene Filtering Summary
    fig1_name = "step1_1_gene_filtering.png"
    fig1_svg = "step1_1_gene_filtering.svg"
    fig1_path = fig_dir / fig1_name
    fig, ax = plt.subplots(figsize=(6.5, 4.2), dpi=300)
    categories = ["Total Genes\n(Pre-Filter)", "Retained Genes\n(Passed QC)", "Removed Genes\n(Low-Count)"]
    values = [genes_before, genes_retained, genes_removed]
    colors = ["#475569", "#0f766e", "#dc2626"]
    bars = ax.bar(categories, values, color=colors, width=0.55, edgecolor="#1e293b", linewidth=0.8)
    for bar, val in zip(bars, values):
        pct = (val / genes_before * 100) if genes_before else 0.0
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            bar.get_height() + max(values) * 0.02,
            f"{val:,}\n({pct:.1f}%)",
            ha="center",
            va="bottom",
            fontsize=9,
            fontweight="bold",
        )
    ax.set_ylabel("Number of Genes", fontsize=10, fontweight="bold")
    title_rule = filter_desc or f"min_count >= {min_count} in >= {min_samples} samples"
    ax.set_title(
        f"Gene Filtering Summary ({title_rule})",
        fontsize=10.0,
        fontweight="bold",
        pad=12,
    )
    ax.set_ylim(0, max(values) * 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    plt.tight_layout()
    fig.savefig(fig1_path, dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / fig1_svg, bbox_inches="tight")
    plt.close(fig)
    svg_files.append(fig1_svg)

    captions[fig1_name] = (
        f"Figure 1.1A: Low-count gene filtering summary. Out of {genes_before:,} deduplicated genes, "
        f"{genes_retained:,} ({genes_retained / genes_before * 100:.1f}%) met the expression threshold "
        f"({title_rule}), while {genes_removed:,} low-count "
        f"genes were removed prior to downstream normalization."
    )

    # Figure 2: Per-Sample Library Sizes (in Millions)
    fig2_name = "step1_1_library_sizes.png"
    fig2_svg = "step1_1_library_sizes.svg"
    fig2_path = fig_dir / fig2_name
    lib_m = lib_sizes / 1e6
    fig_w = max(7.0, min(15.0, len(lib_m) * 0.42))
    fig, ax = plt.subplots(figsize=(fig_w, 4.6), dpi=300)
    x_pos = np.arange(len(lib_m))
    ax.bar(x_pos, lib_m.values, color="#2563eb", edgecolor="#1e3a8a", linewidth=0.7)
    median_m = float(lib_m.median())
    ax.axhline(median_m, color="#dc2626", linestyle="--", linewidth=1.3, label=f"Median: {median_m:.2f}M reads")
    ax.set_xticks(x_pos)
    lbl_fs = 8.5 if len(lib_m) <= 24 else 7.0
    ax.set_xticklabels(lib_m.index, rotation=45, ha="right", fontsize=lbl_fs)
    ax.set_ylabel("Total Counts (Millions)", fontsize=10, fontweight="bold")
    ax.set_title(f"Post-Filter Library Size Distribution (n = {len(lib_m)} Samples)", fontsize=11, fontweight="bold", pad=10)
    ax.legend(frameon=True, fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    plt.tight_layout()
    fig.savefig(fig2_path, dpi=300, bbox_inches="tight")
    fig.savefig(fig_dir / fig2_svg, bbox_inches="tight")
    plt.close(fig)
    svg_files.append(fig2_svg)

    captions[fig2_name] = (
        f"Figure 1.1B: Sequencing library depth across {len(lib_m)} aligned samples after low-count filtering. "
        f"Library sizes range from {lib_m.min():.2f}M to {lib_m.max():.2f}M reads "
        f"(median = {median_m:.2f}M reads)."
    )

    merge_captions(fig_dir, captions)
    return captions, svg_files


def detect_nested_covariates(meta_df: pd.DataFrame, candidate_cols: list[str]) -> list[dict]:
    """Detect strictly nested or 1:1 redundant metadata covariate pairs (e.g., tissue nested inside cell_line)."""
    nested: list[dict] = []
    cols = [c for c in candidate_cols if c in meta_df.columns]
    for i, col_a in enumerate(cols):
        sa = meta_df[col_a].astype(str).str.strip()
        na = int(sa.nunique(dropna=True))
        if na < 2:
            continue
        for j, col_b in enumerate(cols):
            if i == j:
                continue
            sb = meta_df[col_b].astype(str).str.strip()
            nb = int(sb.nunique(dropna=True))
            if nb < 2 or na < nb:
                continue
            # Check if every level of col_a maps to strictly 1 unique level of col_b
            max_b_per_a = int(pd.DataFrame({"a": sa, "b": sb}).groupby("a")["b"].nunique().max())
            if max_b_per_a == 1:
                rel = "strictly_nested" if na > nb else "one_to_one_redundant"
                nested.append(
                    {
                        "nested_column": str(col_b),
                        "parent_column": str(col_a),
                        "parent_levels": na,
                        "nested_levels": nb,
                        "relationship": rel,
                    }
                )
    return nested


def write_step1_1_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_1_metrics.json."""
    inp = metrics["inputs"]
    gs = metrics["gene_stats"]
    ss = metrics["sample_stats"]
    sub = metrics["subsetting"]
    di = metrics["data_integrity"]
    fr = metrics.get("filtering_rule") or {}

    if fr.get("filter_mode") == "edger":
        filter_sentence = (
            f"group-aware `edgeR::filterByExpr` low-count filtering (Chen et al., *F1000Research*, 2016: "
            f"`CPM >= {fr['cpm_cutoff']:.4f}` corresponding to `min_count={fr['min_count']}` at median depth "
            f"`{fr['median_library_size_pre_filter']:,}` in `>= ceil(k)={fr['k_ceil']}` samples "
            f"[`n_min={fr['n_min']}`, `k={fr['k_exact']}`, `large_n={fr['large_n']}`, `min_prop={fr['min_prop']}`], "
            f"plus total count `>= {fr['min_total_count']}`)"
        )
    else:
        filter_sentence = (
            f"low-count filtering (`counts >= {inp['min_count']}` in at least `{inp['min_samples']}` samples)"
        )

    subset_sentence = ""
    if sub["subsetting_applied"]:
        excl_str = ", ".join(f"`{g}`" for g in sub["excluded_groups"]) if sub["excluded_groups"] else "none"
        kept_str = ", ".join(f"`{g}`" for g in sub["kept_groups"])
        subset_sentence = (
            f" Prior to count alignment, multi-group metadata was deterministically subsetted on column "
            f"`{sub['filter_column']}` from `{sub['samples_before_subsetting']}` to "
            f"`{sub['samples_after_subsetting']}` samples (retaining {kept_str}; excluding {excl_str})."
        )

    derived_note = ""
    if inp.get("derived_metadata_column"):
        dc = inp["derived_metadata_column"]
        derived_note = (
            f" Pairing / blocking covariate `{dc['new_column']}` was deterministically extracted from "
            f"`{dc['source_column']}` via regex `{dc['regex']}` (`{dc['unique_levels']}` unique levels)."
        )
    if inp.get("derived_group_mapping"):
        gm = inp["derived_group_mapping"]
        derived_note += (
            f" Derived consolidated group column `{gm['derived_column']}` was mapped from `{gm['source_column']}` "
            f"(`{gm['unique_levels']}` levels: {gm['value_counts']})."
        )

    nested_covs = metrics.get("nested_covariates") or []
    nested_note = ""
    if nested_covs:
        pairs_txt = ", ".join(
            f"`{nc['nested_column']}` in `{nc['parent_column']}` ({nc['relationship']})" for nc in nested_covs
        )
        nested_note = f"\n- **Nested / Redundant Covariates Flagged:** {pairs_txt}."

    cand_covs = metrics.get("candidate_blocking_covariates") or metrics.get("candidate_pairing_columns") or []
    cand_txt = (
        ", ".join(f"`{c['column']}` ({c['unique_levels']} levels)" for c in cand_covs)
        if cand_covs
        else "none detected"
    )

    warn_text = (
        "None (`0` unexpected data-integrity warnings)."
        if not metrics["warnings"]
        else "; ".join(metrics["warnings"])
    )

    md = f"""# Step 1.1: RNA-Seq Count Matrix Ingestion, Subsetting & Expression Filtering

## Scientific Rationale & Method
Raw gene-level count matrices require rigorous pre-filtering and metadata synchronization prior to Generalized Linear Model (GLM) fitting in order to eliminate unexpressed features, mitigate discrete count sparsity, and reduce the multiple-testing burden (Love et al., *Genome Biology*, 2014). Non-negative integer verification, identifier deduplication, and {filter_sentence} were executed deterministically.{subset_sentence}{derived_note}

## Key Deterministic Findings
- **Gene Identifier Format & Retention:** Detected input identifier namespace **`{gs['gene_id_format']}`** (column `{inp['gene_column']}`). From `{gs['initial_rows']:,}` initial rows (`{gs['dropped_invalid_ids']}` invalid IDs dropped; `{gs['duplicate_genes_merged']}` duplicate IDs merged), **`{gs['genes_retained']:,}`** of `{gs['genes_before_filtering']:,}` genes (**`{gs['retention_percent']}%`**) passed expression filtering, while `{gs['genes_removed_low_count']:,}` low-abundance genes were excluded.
- **Cohort Alignment & Sequencing Depth:** **`{ss['aligned_samples']}`** samples aligned cleanly between counts and metadata (`{ss['unmatched_in_metadata']}` unmatched metadata rows; `{ss['unmatched_in_counts']}` unaligned count columns dropped). Post-filter sequencing depth ranged from **`{ss['min_library_size']:,}`** to **`{ss['max_library_size']:,}`** reads per sample (median = **`{ss['median_library_size']:,}`** reads).
- **Candidate pairing / blocking covariates:** {cand_txt}.{nested_note}

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | Integer count matrix verified: `{di['was_integer_matrix']}` | Missing cells imputed to zero: `{di['nan_cells_filled']}` | Non-integer override (non-publication): `{di.get('non_publication', False)}`.
- **Subsetting & Alignment Notes:** {warn_text}
"""
    out_path.write_text(md, encoding="utf-8")


def main() -> int:
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Stage 1.1: Dynamic RNA-Seq Counts & Metadata Ingestion, Subsetting & Cleaning",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--counts", required=True, help="Path to raw counts matrix (CSV/TSV)")
    parser.add_argument("--metadata", required=True, help="Path to sample metadata (CSV/TSV)")
    parser.add_argument("--gene-col", default=None, help="Gene ID column name (default: first column)")
    parser.add_argument("--sample-col", default=None, help="Sample ID column in metadata (auto-detected if omitted)")
    parser.add_argument("--group-col", default=None, help="Biological condition column for edgeR filterByExpr (auto-detected if omitted)")
    parser.add_argument("--filter-col", default=None, help="Optional metadata column for multi-group subsetting")
    parser.add_argument("--keep-values", default=None, help="Comma-separated group values in --filter-col to keep")
    parser.add_argument("--exclude-values", default=None, help="Comma-separated group values in --filter-col to exclude")
    parser.add_argument("--extract-col-from", default=None, help="Optional metadata column to extract a covariate from (e.g., title)")
    parser.add_argument("--extract-col-name", default=None, help="Name for the extracted metadata column (e.g., patient_id)")
    parser.add_argument("--extract-regex", default=None, help="Regex with capture group to extract covariate (e.g., '(AMC_\\d+)')")
    parser.add_argument("--derived-group-col", default=None, help="Name of derived consolidated group column created from --group-map-json (e.g., condition)")
    parser.add_argument("--group-map-json", default=None, help="JSON string or path to JSON file mapping source group values (or {\"source_col\": col, \"mapping\": {...}}) to consolidated group labels")
    parser.add_argument("--filter-mode", choices=["edger", "fixed"], default="edger", help="Low-count filter mode: Chen et al. 2016 edgeR::filterByExpr (default) or fixed counts/samples")
    parser.add_argument("--min-count", type=int, default=10, help="Minimum count threshold (default: 10)")
    parser.add_argument("--min-total-count", type=int, default=15, help="Minimum total count across samples for edgeR filter (default: 15)")
    parser.add_argument("--large-n", type=int, default=10, help="edgeR filterByExpr large_n parameter (default: 10)")
    parser.add_argument("--min-prop", type=float, default=0.7, help="edgeR filterByExpr min_prop parameter for n_min > large_n (default: 0.7)")
    parser.add_argument("--min-samples", type=int, default=None, help="Explicit fixed sample-count override; triggers fixed mode when supplied")
    parser.add_argument("--allow-non-integer-counts", action="store_true", help="Explicit override: round fractional estimated counts (e.g. Salmon/tximport) instead of failing; outputs are stamped NON-PUBLICATION because DESeq2 assumes raw integer counts. FPKM/TPM must never be analysed this way")
    parser.add_argument("--dry-run", action="store_true", help="Run pre-flight schema checks and filtering simulation without writing outputs")
    parser.add_argument("--run-dir", default="results/geo_run", help="Root run directory (5-folder standard)")
    args = parser.parse_args()

    counts_path = Path(args.counts)
    meta_path = Path(args.metadata)
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    if not args.dry_run:
        for d in (tables_dir, figures_dir, metrics_dir):
            d.mkdir(parents=True, exist_ok=True)

    if not counts_path.exists():
        sys.exit(f"ERROR: Counts file not found: {counts_path}")
    if not meta_path.exists():
        sys.exit(f"ERROR: Metadata file not found: {meta_path}")

    warnings_list: list[str] = []
    fallbacks_used: list[str] = []

    # 1. Load counts & metadata + pre-flight schema validation
    counts_raw = pd.read_csv(counts_path, sep=detect_sep(counts_path))
    meta_raw = pd.read_csv(meta_path, sep=detect_sep(meta_path))
    if counts_raw.shape[1] < 3:
        sys.exit(f"ERROR: Counts matrix must have >= 1 gene column and >= 2 sample columns (found {counts_raw.shape[1]} columns).")
    if meta_raw.empty:
        sys.exit("ERROR: Metadata table is empty.")
    samples_before_subsetting = int(len(meta_raw))

    # Optional deterministic regex covariate extraction (e.g. patient_id from title)
    derived_col_info = None
    if args.extract_col_from or args.extract_col_name or args.extract_regex:
        if not (args.extract_col_from and args.extract_col_name and args.extract_regex):
            sys.exit(
                "ERROR: --extract-col-from, --extract-col-name, and --extract-regex must all be provided together."
            )
        if args.extract_col_from not in meta_raw.columns:
            sys.exit(
                f"ERROR: --extract-col-from '{args.extract_col_from}' not found in metadata columns: {list(meta_raw.columns)}"
            )
        pattern = re.compile(args.extract_regex)

        def _extract_val(val: str) -> str:
            m = pattern.search(str(val))
            if not m:
                return ""
            return m.group(1) if m.lastindex and m.lastindex >= 1 else m.group(0)

        extracted = meta_raw[args.extract_col_from].apply(_extract_val)
        n_missing_ext = int((extracted == "").sum())
        if n_missing_ext > 0:
            sys.exit(
                f"ERROR: Regex '{args.extract_regex}' failed to match {n_missing_ext} rows in column '{args.extract_col_from}'."
            )
        meta_raw[args.extract_col_name] = extracted
        derived_col_info = {
            "source_column": args.extract_col_from,
            "new_column": args.extract_col_name,
            "regex": args.extract_regex,
            "unique_levels": int(meta_raw[args.extract_col_name].nunique()),
        }

    # Optional deterministic group mapping consolidation (e.g., multi-arm treatment -> binary condition)
    derived_group_info = None
    if args.derived_group_col or args.group_map_json:
        if not (args.derived_group_col and args.group_map_json):
            sys.exit("ERROR: --derived-group-col and --group-map-json must be provided together.")
        gm_raw_str = str(args.group_map_json).strip()
        gm_path = Path(gm_raw_str)
        if gm_path.exists() and gm_path.is_file():
            gm_obj = json.loads(gm_path.read_text(encoding="utf-8"))
        else:
            try:
                gm_obj = json.loads(gm_raw_str)
            except json.JSONDecodeError as exc:
                sys.exit(f"ERROR: Could not parse --group-map-json as file or JSON string: {exc}")
        if not isinstance(gm_obj, dict):
            sys.exit("ERROR: --group-map-json must decode to a JSON object.")

        if "source_col" in gm_obj and "mapping" in gm_obj and isinstance(gm_obj["mapping"], dict):
            src_group_col = str(gm_obj["source_col"]).strip()
            g_mapping = {str(k).strip(): str(v).strip() for k, v in gm_obj["mapping"].items()}
        else:
            src_group_col = args.group_col or args.filter_col
            g_mapping = {str(k).strip(): str(v).strip() for k, v in gm_obj.items()}

        if not src_group_col or src_group_col not in meta_raw.columns:
            sys.exit(
                f"ERROR: Source column '{src_group_col}' for --group-map-json not found in metadata columns: {list(meta_raw.columns)}"
            )
        default_val = g_mapping.pop("__default__", None)
        src_vals = meta_raw[src_group_col].astype(str).str.strip()
        mapped_vals: list[str] = []
        unmapped_vals: set[str] = set()
        for sv in src_vals:
            if sv in g_mapping:
                mapped_vals.append(g_mapping[sv])
            elif default_val is not None:
                mapped_vals.append(default_val)
            else:
                unmapped_vals.add(sv)
                mapped_vals.append("")
        if unmapped_vals:
            sys.exit(
                f"ERROR: Unmapped value(s) in '{src_group_col}' for --group-map-json: {sorted(unmapped_vals)}"
            )
        meta_raw[args.derived_group_col] = mapped_vals
        vc_derived = {str(k): int(v) for k, v in meta_raw[args.derived_group_col].value_counts().items()}
        derived_group_info = {
            "source_column": src_group_col,
            "derived_column": args.derived_group_col,
            "mapping": g_mapping,
            "unique_levels": len(vc_derived),
            "value_counts": vc_derived,
        }

    # Optional deterministic multi-group subsetting BEFORE count alignment
    subsetting_applied = False
    kept_groups: list[str] = []
    excluded_groups: list[str] = []
    if args.filter_col or args.keep_values or args.exclude_values:
        if not args.filter_col:
            sys.exit("ERROR: --filter-col is required when using --keep-values or --exclude-values.")
        if args.filter_col not in meta_raw.columns:
            sys.exit(
                f"ERROR: --filter-col '{args.filter_col}' not found in metadata. "
                f"Available columns: {list(meta_raw.columns)}"
            )
        if args.keep_values and args.exclude_values:
            sys.exit("ERROR: Provide either --keep-values or --exclude-values, not both.")

        col_series = meta_raw[args.filter_col].astype(str).str.strip()
        all_groups = list(dict.fromkeys(col_series.tolist()))

        if args.keep_values:
            req_keep = parse_multi_values(args.keep_values)
            missing_vals = [v for v in req_keep if v not in set(all_groups)]
            if missing_vals:
                sys.exit(
                    f"ERROR: --keep-values {missing_vals} not found in '{args.filter_col}' levels: {all_groups}"
                )
            keep_set = set(req_keep)
            meta_raw = meta_raw.loc[col_series.isin(keep_set)].copy()
            kept_groups = [g for g in all_groups if g in keep_set]
            excluded_groups = [g for g in all_groups if g not in keep_set]
            subsetting_applied = True
        elif args.exclude_values:
            req_excl = parse_multi_values(args.exclude_values)
            missing_vals = [v for v in req_excl if v not in set(all_groups)]
            if missing_vals:
                sys.exit(
                    f"ERROR: --exclude-values {missing_vals} not found in '{args.filter_col}' levels: {all_groups}"
                )
            excl_set = set(req_excl)
            meta_raw = meta_raw.loc[~col_series.isin(excl_set)].copy()
            kept_groups = [g for g in all_groups if g not in excl_set]
            excluded_groups = [g for g in all_groups if g in excl_set]
            subsetting_applied = True

    samples_after_subsetting = int(len(meta_raw))
    samples_excluded_by_subset = samples_before_subsetting - samples_after_subsetting

    # 2. Clean gene IDs & numeric matrix
    gene_col = args.gene_col if args.gene_col else counts_raw.columns[0]
    if gene_col not in counts_raw.columns:
        sys.exit(f"ERROR: Gene column '{gene_col}' not found in counts file.")

    initial_genes = len(counts_raw)
    counts_raw[gene_col] = counts_raw[gene_col].astype(str).str.strip()
    invalid_mask = counts_raw[gene_col].isin(["", "nan", "None", "NA"])
    dropped_invalid_genes = int(invalid_mask.sum())
    if dropped_invalid_genes > 0:
        counts_raw = counts_raw.loc[~invalid_mask].copy()
        warnings_list.append(f"Dropped {dropped_invalid_genes} rows with empty/NaN gene IDs.")

    # S-01: drop HTSeq summary rows before validation/filtering/DE.
    htseq_mask = counts_raw[gene_col].map(is_htseq_summary_row)
    dropped_htseq_rows = sorted(set(counts_raw.loc[htseq_mask, gene_col].astype(str)))
    dropped_htseq_summary = int(htseq_mask.sum())
    if dropped_htseq_summary > 0:
        counts_raw = counts_raw.loc[~htseq_mask].copy()
        print(f"[Step 1.1] Dropped {dropped_htseq_summary} HTSeq summary row(s): {dropped_htseq_rows}")

    # 3. Align samples first, so count validation covers exactly the
    # retained sample columns (annotation columns and excluded-arm sample
    # columns are never analysed and must not trip -- or launder -- the gate).
    sample_col = find_sample_col(meta_raw, args.sample_col)
    meta_raw[sample_col] = meta_raw[sample_col].astype(str).str.strip()
    counts_raw.columns = [str(c).strip() for c in counts_raw.columns]
    gene_col = str(gene_col).strip()

    meta_samples = list(meta_raw[sample_col])
    count_samples = [c for c in counts_raw.columns if c != gene_col]
    common_samples = [s for s in meta_samples if s in set(count_samples)]
    unmatched_meta = [s for s in meta_samples if s not in set(count_samples)]
    unmatched_counts = [s for s in count_samples if s not in set(meta_samples)]

    if len(common_samples) < 2:
        sys.exit(f"ERROR: Only {len(common_samples)} overlapping sample(s) found.")

    # 4. Fail-closed raw-count validation (B-01): DESeq2's NB model assumes
    # raw integer counts. Non-integer (FPKM/TPM/normalized) input, missing/
    # non-numeric cells, infinities and negatives are fatal -- never rounded
    # or zero-imputed silently. The only escape is the explicit
    # --allow-non-integer-counts override, stamped non-publication.
    try:
        counts_df, data_integrity = validate_raw_count_matrix(
            counts_raw.set_index(gene_col)[common_samples],
            allow_non_integer=args.allow_non_integer_counts,
            context="count matrix (Step 1.1 ingest)",
        )
    except CountValidationError as exc:
        if not args.dry_run:
            write_failure_metrics(
                run_dir,
                step_key="step1_1",
                step_name="1.1_data_ingestion_and_cleaning",
                error_message=str(exc),
                started_at_utc=started_at_utc,
                elapsed_seconds=time.monotonic() - t0,
                cli_args=vars(args),
                extra={"data_integrity": exc.stats},
            )
            # Quarantine stale cleaned counts from a prior successful run so
            # downstream steps cannot silently consume them after this failure.
            stale_cleaned = tables_dir / "step1_1_cleaned_counts.csv"
            if stale_cleaned.exists():
                stale_cleaned.replace(
                    stale_cleaned.with_name("step1_1_cleaned_counts.STALE_FAILED_RERUN.csv")
                )
        sys.exit(f"ERROR: {exc}")
    if data_integrity["counts_rounded"]:
        warnings_list.append(
            "NON_PUBLICATION: --allow-non-integer-counts override used; "
            f"{data_integrity['non_integer_cells']} fractional cell(s) rounded. "
            "DESeq2 assumes raw integer counts -- do not publish these results."
        )
    if data_integrity["suspected_tpm"]:
        warnings_list.append(
            "Column sums are ~1e6, consistent with TPM rather than raw counts; "
            "verify the input is genuine raw counts."
        )

    # 5. Merge duplicate gene IDs & detect gene_id_format
    dup_genes = int(counts_df.index.duplicated().sum())
    if dup_genes > 0:
        counts_df = counts_df.groupby(counts_df.index).sum()
        warnings_list.append(f"Merged {dup_genes} duplicate gene IDs by summing counts.")

    gene_id_format = detect_gene_id_format(list(counts_df.index.astype(str)))

    if unmatched_meta:
        warnings_list.append(f"Dropped {len(unmatched_meta)} metadata sample(s) missing in counts.")
    if unmatched_counts:
        if subsetting_applied and len(unmatched_counts) == samples_excluded_by_subset:
            # Expected count-column drop corresponding exactly to excluded metadata subset
            pass
        else:
            warnings_list.append(f"Dropped {len(unmatched_counts)} count column(s) missing in metadata.")

    counts_aligned = counts_df[common_samples].copy()
    meta_aligned = meta_raw.set_index(sample_col).loc[common_samples].reset_index()

    # 5. Low-count filtering (Chen et al. 2016 edgeR::filterByExpr default, or fixed override)
    if args.min_samples is not None or args.filter_mode == "fixed":
        req_samples = args.min_samples if args.min_samples is not None else 2
        effective_min_samples = max(1, min(req_samples, len(common_samples)))
        keep_mask = (counts_aligned >= args.min_count).sum(axis=1) >= effective_min_samples
        filtering_rule = {
            "filter_mode": "fixed",
            "method": "Fixed minimum count in minimum samples",
            "group_column_used": None,
            "n_min": len(common_samples),
            "k_exact": float(effective_min_samples),
            "k_ceil": effective_min_samples,
            "cpm_cutoff": None,
            "median_library_size_pre_filter": int(round(float(np.median(counts_aligned.sum(axis=0))))),
            "min_count": int(args.min_count),
            "min_total_count": None,
            "large_n": None,
            "min_prop": None,
            "effective_min_samples": effective_min_samples,
        }
        filter_desc = f"fixed: counts >= {args.min_count} in >= {effective_min_samples} samples"
    else:
        group_col_override = args.derived_group_col if (args.derived_group_col and args.derived_group_col in meta_aligned.columns) else (args.group_col or args.filter_col)
        group_col_used = resolve_group_col(meta_aligned, sample_col, group_col_override)
        if not group_col_used:
            fallbacks_used.append("edger_filterByExpr_ungrouped_n_samples")
        keep_mask, filtering_rule = compute_edger_filter_mask(
            counts_aligned=counts_aligned,
            meta_aligned=meta_aligned,
            sample_col=sample_col,
            group_col=group_col_used,
            min_count=args.min_count,
            min_total_count=args.min_total_count,
            large_n=args.large_n,
            min_prop=args.min_prop,
        )
        effective_min_samples = filtering_rule["k_ceil"]
        filter_desc = (
            f"edgeR::filterByExpr CPM >= {filtering_rule['cpm_cutoff']:.2f} "
            f"in >= {effective_min_samples} samples (n_min={filtering_rule['n_min']})"
        )

    counts_filtered = counts_aligned.loc[keep_mask].copy()

    genes_after_dedup = len(counts_aligned)
    genes_retained = len(counts_filtered)
    genes_removed_low = genes_after_dedup - genes_retained
    eff_group_col = filtering_rule.get("group_column_used") or (
        args.derived_group_col
        if (args.derived_group_col and args.derived_group_col in meta_aligned.columns)
        else (args.group_col if (args.group_col and args.group_col in meta_aligned.columns) else None)
    )
    group_value_counts: dict[str, int] = {}
    if eff_group_col and eff_group_col in meta_aligned.columns:
        grp_ser = meta_aligned[eff_group_col].astype(str).str.strip()
        group_value_counts = {str(k): int(v) for k, v in grp_ser.value_counts().items()}
        filtering_rule["group_value_counts"] = group_value_counts
        if group_value_counts and (len(group_value_counts) > 2 or min(group_value_counts.values()) < 3):
            warnings_list.append(
                f"MULTI_ARM_OR_TINY_GROUP_WARN: Group column '{eff_group_col}' has {len(group_value_counts)} levels "
                f"with counts {group_value_counts} (smallest group n={min(group_value_counts.values())}). "
                "Consider --derived-group-col / --group-map-json or --filter-col/--keep-values."
            )

    candidate_pairing = detect_candidate_pairing_columns(
        meta_aligned, sample_col, eff_group_col
    )
    nested_covariates = detect_nested_covariates(
        meta_aligned, [c["column"] for c in candidate_pairing]
    )
    if candidate_pairing:
        print(
            "[Step 1.1] Candidate pairing / blocking covariates: "
            + ", ".join(f"{c['column']} ({c['unique_levels']} levels)" for c in candidate_pairing)
        )
    if nested_covariates:
        print(
            "[Step 1.1] Nested / redundant covariates detected: "
            + ", ".join(f"{nc['nested_column']} in {nc['parent_column']}" for nc in nested_covariates)
        )

    if args.dry_run:
        print(
            f"[Step 1.1 DRY-RUN] Mode={filtering_rule['filter_mode']} | Samples={len(common_samples)} | "
            f"Genes={genes_retained:,}/{genes_after_dedup:,} | k_ceil={effective_min_samples}"
        )
        return 1 if genes_retained == 0 else 0

    # 6. Export cleaned CSVs to <run_dir>/tables/
    cleaned_counts_path = tables_dir / "step1_1_cleaned_counts.csv"
    aligned_meta_path = tables_dir / "step1_1_aligned_metadata.csv"
    metrics_path = metrics_dir / "step1_1_metrics.json"
    summary_path = metrics_dir / "step1_1_summary.md"

    counts_filtered.index.name = "gene_id"
    counts_filtered.to_csv(cleaned_counts_path)
    meta_aligned.to_csv(aligned_meta_path, index=False)

    # 7. Generate 300 DPI PNG + SVG publication figures in <run_dir>/figures/
    lib_sizes = counts_filtered.sum(axis=0)
    captions, svg_files = generate_figures(
        figures_dir,
        genes_after_dedup,
        genes_retained,
        genes_removed_low,
        lib_sizes,
        args.min_count,
        effective_min_samples,
        filter_desc=filter_desc,
    )

    qc_status = "PASS" if (genes_retained >= 100 and len(common_samples) >= 4) else "WARN"
    if data_integrity["non_publication"]:
        # Rounded fractional counts can never carry a PASS badge (B-01).
        qc_status = "WARN"
    if genes_retained == 0:
        # B-16: zero genes retained is a pipeline-progression FAIL, not a
        # WARN -- no downstream step can run on an empty count matrix.
        qc_status = "FAIL"
        warnings_list.append(
            "FAIL: 0 genes retained after low-count filtering; downstream "
            "steps cannot run. Relax --min-count/--min-samples or check "
            "that the input is a raw count matrix for the right samples."
        )
    if genes_retained < 100:
        warnings_list.append(f"Low gene retention ({genes_retained} genes).")
    if len(common_samples) < 4:
        warnings_list.append(f"Small sample size ({len(common_samples)} samples).")

    # Deterministic, authentic metrics.json in <run_dir>/metrics/
    metrics = {
        "step": "1.1_data_ingestion_and_cleaning",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 01_ingest_clean.py. Do not manually edit.",
        "inputs": {
            "counts_file": str(counts_path),
            "metadata_file": str(meta_path),
            "gene_column": gene_col,
            "gene_id_format": gene_id_format,
            "sample_column": sample_col,
            "min_count": args.min_count,
            "min_samples": effective_min_samples,
            "filter_mode": filtering_rule["filter_mode"],
            "derived_metadata_column": derived_col_info,
            "derived_group_mapping": derived_group_info,
        },
        "filtering_rule": filtering_rule,
        "candidate_pairing_columns": candidate_pairing,
        "candidate_blocking_covariates": candidate_pairing,
        "nested_covariates": nested_covariates,
        "subsetting": {
            "subsetting_applied": subsetting_applied,
            "filter_column": args.filter_col,
            "kept_groups": kept_groups,
            "excluded_groups": excluded_groups,
            "samples_before_subsetting": samples_before_subsetting,
            "samples_after_subsetting": samples_after_subsetting,
        },
        "gene_stats": {
            "gene_id_format": gene_id_format,
            "initial_rows": initial_genes,
            "dropped_invalid_ids": dropped_invalid_genes,
            "dropped_htseq_summary_rows": dropped_htseq_summary,
            "dropped_htseq_summary_row_ids": dropped_htseq_rows,
            "duplicate_genes_merged": dup_genes,
            "genes_before_filtering": genes_after_dedup,
            "genes_removed_low_count": genes_removed_low,
            "genes_retained": genes_retained,
            "retention_percent": round((genes_retained / genes_after_dedup) * 100, 2) if genes_after_dedup else 0.0,
        },
        "sample_stats": {
            "samples_before_subsetting": samples_before_subsetting,
            "samples_after_subsetting": samples_after_subsetting,
            "excluded_groups": excluded_groups,
            "aligned_samples": len(common_samples),
            "sample_ids": common_samples,
            "unmatched_in_metadata": len(unmatched_meta),
            "unmatched_in_counts": len(unmatched_counts),
            "min_library_size": int(lib_sizes.min()),
            "median_library_size": int(lib_sizes.median()),
            "max_library_size": int(lib_sizes.max()),
        },
        "data_integrity": data_integrity,
        "outputs": {
            "cleaned_counts": str(cleaned_counts_path),
            "aligned_metadata": str(aligned_meta_path),
            "tables": [str(aligned_meta_path), str(cleaned_counts_path)],
            "figures": list(captions.keys()),
            "figure_captions": captions,
            "svg_figures": svg_files,
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("1.1", metrics, run_dir, figure_captions=captions)
    except Exception as exc:
        metrics["warnings"].append(f"Literature grounding skipped: {exc}")

    metrics["execution_telemetry"] = build_execution_telemetry(
        started_at_utc=started_at_utc,
        ended_at_utc=utc_now_iso(),
        elapsed_seconds=time.monotonic() - t0,
        cli_args=vars(args),
        warnings=metrics["warnings"],
        fallbacks_used=fallbacks_used,
        input_files=[counts_path, meta_path],
    )
    collect_reproducibility_manifest(run_dir, raw_inputs=[counts_path, meta_path])

    write_json_atomic(metrics_path, metrics)
    write_step1_1_summary(metrics, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    if qc_status == "FAIL":
        step_status = "FAILED"
    elif qc_status == "WARN" or metrics["warnings"]:
        step_status = "COMPLETED_WITH_WARNINGS"
    else:
        step_status = "COMPLETED"
    update_step_state(
        run_dir,
        "step1_1",
        step_status,
        config_hash=metrics["execution_telemetry"]["config_hash"],
        warnings_count=len(metrics["warnings"]),
        metrics_path=str(metrics_path),
        note=f"{filtering_rule['filter_mode']}: {genes_retained:,}/{genes_after_dedup:,} genes, {len(common_samples)} samples",
    )

    print(
        f"[Step 1.1] Status: {qc_status} | Format: {gene_id_format} | "
        f"Samples: {len(common_samples)}/{samples_before_subsetting} | Genes: {genes_retained:,}/{genes_after_dedup:,}"
    )
    print(f"[Step 1.1] Tables  -> {tables_dir}")
    print(f"[Step 1.1] Figures -> {figures_dir}")
    print(f"[Step 1.1] Metrics -> {metrics_path}")
    return exit_code_for_status(qc_status)


if __name__ == "__main__":
    sys.exit(main())
