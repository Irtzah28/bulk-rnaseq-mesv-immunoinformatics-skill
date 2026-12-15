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
import re
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def detect_sep(filepath: Path) -> str:
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        header = f.readline()
    return "\t" if header.count("\t") > header.count(",") else ","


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
    ax.set_title(
        f"Gene Filtering Summary (min_count >= {min_count} in >= {min_samples} samples)",
        fontsize=10.5,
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
        f"(counts >= {min_count} in at least {min_samples} samples), while {genes_removed:,} low-count "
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


def write_step1_1_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_1_metrics.json."""
    inp = metrics["inputs"]
    gs = metrics["gene_stats"]
    ss = metrics["sample_stats"]
    sub = metrics["subsetting"]
    di = metrics["data_integrity"]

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
            f" Paired donor/batch covariate `{dc['new_column']}` was deterministically extracted from "
            f"`{dc['source_column']}` via regex `{dc['regex']}` (`{dc['unique_levels']}` unique levels)."
        )

    warn_text = (
        "None (`0` unexpected data-integrity warnings)."
        if not metrics["warnings"]
        else "; ".join(metrics["warnings"])
    )

    md = f"""# Step 1.1: RNA-Seq Count Matrix Ingestion, Subsetting & Expression Filtering

## Scientific Rationale & Method
Raw gene-level count matrices require rigorous pre-filtering and metadata synchronization prior to Generalized Linear Model (GLM) fitting in order to eliminate unexpressed features, mitigate discrete count sparsity, and reduce the multiple-testing burden (Love et al., *Genome Biology*, 2014). Non-negative integer verification, identifier deduplication, and low-count filtering (`counts >= {inp['min_count']}` in at least `{inp['min_samples']}` samples) were executed deterministically.{subset_sentence}{derived_note}

## Key Deterministic Findings
- **Gene Identifier Format & Retention:** Detected input identifier namespace **`{gs['gene_id_format']}`** (column `{inp['gene_column']}`). From `{gs['initial_rows']:,}` initial rows (`{gs['dropped_invalid_ids']}` invalid IDs dropped; `{gs['duplicate_genes_merged']}` duplicate IDs merged), **`{gs['genes_retained']:,}`** of `{gs['genes_before_filtering']:,}` genes (**`{gs['retention_percent']}%`**) passed expression filtering, while `{gs['genes_removed_low_count']:,}` low-abundance genes were excluded.
- **Cohort Alignment & Sequencing Depth:** **`{ss['aligned_samples']}`** samples aligned cleanly between counts and metadata (`{ss['unmatched_in_metadata']}` unmatched metadata rows; `{ss['unmatched_in_counts']}` unaligned count columns dropped). Post-filter sequencing depth ranged from **`{ss['min_library_size']:,}`** to **`{ss['max_library_size']:,}`** reads per sample (median = **`{ss['median_library_size']:,}`** reads).

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | Integer count matrix verified: `{di['was_integer_matrix']}` | Missing cells imputed to zero: `{di['nan_cells_filled']}`.
- **Subsetting & Alignment Notes:** {warn_text}
"""
    out_path.write_text(md, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.1: Dynamic RNA-Seq Counts & Metadata Ingestion, Subsetting & Cleaning"
    )
    parser.add_argument("--counts", required=True, help="Path to raw counts matrix (CSV/TSV)")
    parser.add_argument("--metadata", required=True, help="Path to sample metadata (CSV/TSV)")
    parser.add_argument("--gene-col", default=None, help="Gene ID column name (default: first column)")
    parser.add_argument("--sample-col", default=None, help="Sample ID column in metadata (auto-detected if omitted)")
    parser.add_argument("--filter-col", default=None, help="Optional metadata column for multi-group subsetting")
    parser.add_argument("--keep-values", default=None, help="Comma-separated group values in --filter-col to keep")
    parser.add_argument("--exclude-values", default=None, help="Comma-separated group values in --filter-col to exclude")
    parser.add_argument("--extract-col-from", default=None, help="Optional metadata column to extract a covariate from (e.g., title)")
    parser.add_argument("--extract-col-name", default=None, help="Name for the extracted metadata column (e.g., patient_id)")
    parser.add_argument("--extract-regex", default=None, help="Regex with capture group to extract covariate (e.g., '(AMC_\\d+)')")
    parser.add_argument("--min-count", type=int, default=10, help="Minimum count threshold per gene (default: 10)")
    parser.add_argument("--min-samples", type=int, default=2, help="Minimum samples meeting --min-count (default: 2)")
    parser.add_argument("--run-dir", default="results/geo_run", help="Root run directory (5-folder standard)")
    args = parser.parse_args()

    counts_path = Path(args.counts)
    meta_path = Path(args.metadata)
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    if not counts_path.exists():
        sys.exit(f"ERROR: Counts file not found: {counts_path}")
    if not meta_path.exists():
        sys.exit(f"ERROR: Metadata file not found: {meta_path}")

    warnings_list = []

    # 1. Load counts & metadata
    counts_raw = pd.read_csv(counts_path, sep=detect_sep(counts_path))
    meta_raw = pd.read_csv(meta_path, sep=detect_sep(meta_path))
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

    counts_df = counts_raw.set_index(gene_col).apply(pd.to_numeric, errors="coerce")
    nan_cells = int(counts_df.isna().sum().sum())
    if nan_cells > 0:
        counts_df = counts_df.fillna(0)
        warnings_list.append(f"Filled {nan_cells} missing/non-numeric count cells with 0.")

    neg_cells = int((counts_df < 0).sum().sum())
    if neg_cells > 0:
        sys.exit(f"ERROR: Detected {neg_cells} negative values. Raw non-negative counts are required.")

    is_integer_matrix = bool(np.all(np.equal(np.mod(counts_df.values, 1), 0)))
    if not is_integer_matrix:
        counts_df = counts_df.round().astype(int)
        warnings_list.append("Non-integer float counts detected; rounded to nearest integer for PyDESeq2.")
    else:
        counts_df = counts_df.astype(int)

    # 3. Merge duplicate gene IDs & detect gene_id_format
    dup_genes = int(counts_df.index.duplicated().sum())
    if dup_genes > 0:
        counts_df = counts_df.groupby(counts_df.index).sum()
        warnings_list.append(f"Merged {dup_genes} duplicate gene IDs by summing counts.")

    gene_id_format = detect_gene_id_format(list(counts_df.index.astype(str)))

    # 4. Align samples
    sample_col = find_sample_col(meta_raw, args.sample_col)
    meta_raw[sample_col] = meta_raw[sample_col].astype(str).str.strip()
    counts_df.columns = [str(c).strip() for c in counts_df.columns]

    meta_samples = list(meta_raw[sample_col])
    count_samples = list(counts_df.columns)
    common_samples = [s for s in meta_samples if s in set(count_samples)]
    unmatched_meta = [s for s in meta_samples if s not in set(count_samples)]
    unmatched_counts = [s for s in count_samples if s not in set(meta_samples)]

    if len(common_samples) < 2:
        sys.exit(f"ERROR: Only {len(common_samples)} overlapping sample(s) found.")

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

    # 5. Low-count filtering
    effective_min_samples = min(args.min_samples, len(common_samples))
    keep_mask = (counts_aligned >= args.min_count).sum(axis=1) >= effective_min_samples
    counts_filtered = counts_aligned.loc[keep_mask].copy()

    genes_after_dedup = len(counts_aligned)
    genes_retained = len(counts_filtered)
    genes_removed_low = genes_after_dedup - genes_retained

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
    )

    qc_status = "PASS" if (genes_retained >= 100 and len(common_samples) >= 4) else "WARN"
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
            "derived_metadata_column": derived_col_info,
        },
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
        "data_integrity": {
            "was_integer_matrix": is_integer_matrix,
            "nan_cells_filled": nan_cells,
        },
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

    with open(metrics_path, "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2)
    write_step1_1_summary(metrics, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    print(
        f"[Step 1.1] Status: {qc_status} | Format: {gene_id_format} | "
        f"Samples: {len(common_samples)}/{samples_before_subsetting} | Genes: {genes_retained:,}/{genes_after_dedup:,}"
    )
    print(f"[Step 1.1] Tables  -> {tables_dir}")
    print(f"[Step 1.1] Figures -> {figures_dir}")
    print(f"[Step 1.1] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()
