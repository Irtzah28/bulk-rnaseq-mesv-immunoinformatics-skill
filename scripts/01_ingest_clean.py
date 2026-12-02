#!/usr/bin/env python3
"""
Stage 1, Step 1.1: Dynamic RNA-Seq Data Ingestion & Cleaning
Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_1_*.csv
  - <run_dir>/figures/step1_1_*.png + merged captions.json
  - <run_dir>/metrics/step1_1_metrics.json
"""

import argparse
import json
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
) -> dict:
    fig_dir.mkdir(parents=True, exist_ok=True)
    captions = {}

    # Figure 1: Gene Filtering Summary
    fig1_name = "step1_1_gene_filtering.png"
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
    plt.savefig(fig1_path, dpi=300)
    plt.close(fig)

    captions[fig1_name] = (
        f"Figure 1.1A: Low-count gene filtering summary. Out of {genes_before:,} deduplicated genes, "
        f"{genes_retained:,} ({genes_retained / genes_before * 100:.1f}%) met the expression threshold "
        f"(counts >= {min_count} in at least {min_samples} samples), while {genes_removed:,} low-count "
        f"genes were removed prior to downstream normalization."
    )

    # Figure 2: Per-Sample Library Sizes (in Millions)
    fig2_name = "step1_1_library_sizes.png"
    fig2_path = fig_dir / fig2_name
    lib_m = lib_sizes / 1e6
    fig_w = max(7.0, min(14.0, len(lib_m) * 0.55))
    fig, ax = plt.subplots(figsize=(fig_w, 4.5), dpi=300)
    x_pos = np.arange(len(lib_m))
    ax.bar(x_pos, lib_m.values, color="#2563eb", edgecolor="#1e3a8a", linewidth=0.7)
    median_m = float(lib_m.median())
    ax.axhline(median_m, color="#dc2626", linestyle="--", linewidth=1.3, label=f"Median: {median_m:.2f}M reads")
    ax.set_xticks(x_pos)
    ax.set_xticklabels(lib_m.index, rotation=45, ha="right", fontsize=8.5)
    ax.set_ylabel("Total Counts (Millions)", fontsize=10, fontweight="bold")
    ax.set_title(f"Post-Filter Library Size Distribution (n = {len(lib_m)} Samples)", fontsize=11, fontweight="bold", pad=10)
    ax.legend(frameon=True, fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    plt.tight_layout()
    plt.savefig(fig2_path, dpi=300)
    plt.close(fig)

    captions[fig2_name] = (
        f"Figure 1.1B: Sequencing library depth across {len(lib_m)} aligned samples after low-count filtering. "
        f"Library sizes range from {lib_m.min():.2f}M to {lib_m.max():.2f}M reads "
        f"(median = {median_m:.2f}M reads)."
    )

    merge_captions(fig_dir, captions)
    return captions


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.1: Dynamic RNA-Seq Counts & Metadata Ingestion/Cleaning"
    )
    parser.add_argument("--counts", required=True, help="Path to raw counts matrix (CSV/TSV)")
    parser.add_argument("--metadata", required=True, help="Path to sample metadata (CSV/TSV)")
    parser.add_argument("--gene-col", default=None, help="Gene ID column name (default: first column)")
    parser.add_argument("--sample-col", default=None, help="Sample ID column in metadata (auto-detected if omitted)")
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

    warnings_list = []

    # 1. Load counts & metadata
    counts_raw = pd.read_csv(counts_path, sep=detect_sep(counts_path))
    meta_raw = pd.read_csv(meta_path, sep=detect_sep(meta_path))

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

    # 3. Merge duplicate gene IDs
    dup_genes = int(counts_df.index.duplicated().sum())
    if dup_genes > 0:
        counts_df = counts_df.groupby(counts_df.index).sum()
        warnings_list.append(f"Merged {dup_genes} duplicate gene IDs by summing counts.")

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

    counts_filtered.index.name = "gene_id"
    counts_filtered.to_csv(cleaned_counts_path)
    meta_aligned.to_csv(aligned_meta_path, index=False)

    # 7. Generate 300 DPI publication figures in <run_dir>/figures/
    lib_sizes = counts_filtered.sum(axis=0)
    captions = generate_figures(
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
            "sample_column": sample_col,
            "min_count": args.min_count,
            "min_samples": effective_min_samples,
        },
        "gene_stats": {
            "initial_rows": initial_genes,
            "dropped_invalid_ids": dropped_invalid_genes,
            "duplicate_genes_merged": dup_genes,
            "genes_before_filtering": genes_after_dedup,
            "genes_removed_low_count": genes_removed_low,
            "genes_retained": genes_retained,
            "retention_percent": round((genes_retained / genes_after_dedup) * 100, 2) if genes_after_dedup else 0.0,
        },
        "sample_stats": {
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
        },
        "warnings": warnings_list,
    }

    with open(metrics_path, "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2)

    print(f"[Step 1.1] Status: {qc_status} | Samples: {len(common_samples)} | Genes: {genes_retained:,}/{genes_after_dedup:,}")
    print(f"[Step 1.1] Tables  -> {tables_dir}")
    print(f"[Step 1.1] Figures -> {figures_dir}")
    print(f"[Step 1.1] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()