#!/usr/bin/env python3
"""
Stage 1, Step 1.2: Exploratory QC, PCA & Sample Correlation Analysis
Scientifically standardized, peer-reviewed RNA-seq QC:
  - Library-size normalization: log2(CPM + 1)
  - PCA on top 500 most variable genes (DESeq2::plotPCA default; Love et al., 2014)
  - Pairwise Pearson correlation matrix & heatmap (nf-core/rnaseq standard)
  - Non-parametric outlier detection via MAD Robust Z-Score (Z < -3.5; Iglewicz & Hoaglin, 1993)

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_2_*.csv
  - <run_dir>/figures/step1_2_*.png + merged captions.json
  - <run_dir>/metrics/step1_2_metrics.json
"""

import argparse
import json
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def auto_detect_group_col(meta_df: pd.DataFrame, sample_col: str, user_col: str | None) -> str | None:
    """Select grouping column for PCA coloring (explicit or auto-detected)."""
    if user_col:
        if user_col not in meta_df.columns:
            raise ValueError(
                f"Specified --group-col '{user_col}' not found in metadata. "
                f"Available columns: {list(meta_df.columns)}"
            )
        return user_col

    n_samples = len(meta_df)
    priority = [
        "treatment", "condition", "group", "status", "disease",
        "phenotype", "genotype", "tissue", "cell_type", "cell_line",
    ]
    lower_map = {c.lower().strip(): c for c in meta_df.columns if c != sample_col}

    for cand in priority:
        if cand in lower_map:
            col = lower_map[cand]
            n_uniq = meta_df[col].nunique(dropna=True)
            if 2 <= n_uniq <= max(2, n_samples // 2):
                return col

    # Fallback: any non-ID column with 2 <= unique values <= n_samples // 2
    for col in meta_df.columns:
        if col == sample_col or col.lower() == "title":
            continue
        n_uniq = meta_df[col].nunique(dropna=True)
        if 2 <= n_uniq <= max(2, n_samples // 2):
            return col

    return None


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


def compute_pca_svd(expr_samples_x_genes: np.ndarray, n_components: int = 3) -> tuple[np.ndarray, np.ndarray]:
    """Deterministic PCA via NumPy SVD (mathematically identical to sklearn PCA)."""
    n_samples, n_features = expr_samples_x_genes.shape
    k = min(n_components, n_samples, n_features)
    centered = expr_samples_x_genes - np.mean(expr_samples_x_genes, axis=0, keepdims=True)
    u, s, _ = np.linalg.svd(centered, full_matrices=False)
    scores = u[:, :k] * s[:k]
    total_var = np.sum(s ** 2)
    explained_ratio = (s[:k] ** 2) / total_var if total_var > 0 else np.zeros(k)
    return scores, explained_ratio


def plot_pca(
    pca_df: pd.DataFrame,
    explained_pct: list[float],
    group_col: str | None,
    shape_col: str | None,
    out_path: Path,
    n_top_genes: int,
) -> str:
    """Generate 300 DPI PCA scatter plot (PC1 vs PC2) with non-overlapping labels and clean legend."""
    fig, ax = plt.subplots(figsize=(8.0, 5.8), dpi=300)
    palette = [
        "#2563eb", "#dc2626", "#0f766e", "#d97706",
        "#7c3aed", "#db2777", "#0891b2", "#65a30d",
    ]
    markers = ["o", "s", "^", "D", "v", "P", "X", "*"]

    groups = list(pca_df[group_col].astype(str).unique()) if group_col else ["All Samples"]
    shapes = list(pca_df[shape_col].astype(str).unique()) if shape_col else ["Default"]

    for g_idx, grp in enumerate(groups):
        color = palette[g_idx % len(palette)]
        for s_idx, shp in enumerate(shapes):
            marker = markers[s_idx % len(markers)]
            mask = pd.Series(True, index=pca_df.index)
            if group_col:
                mask &= pca_df[group_col].astype(str) == grp
            if shape_col:
                mask &= pca_df[shape_col].astype(str) == shp
            sub = pca_df.loc[mask]
            if sub.empty:
                continue

            ax.scatter(
                sub["PC1"],
                sub["PC2"],
                c=color,
                marker=marker,
                s=85,
                alpha=0.92,
                edgecolors="#0f172a",
                linewidths=0.7,
                zorder=3,
            )

    # Expand axis limits slightly so edge labels never clip
    x_vals = pca_df["PC1"].values.astype(float)
    y_vals = pca_df["PC2"].values.astype(float)
    x_min, x_max = float(x_vals.min()), float(x_vals.max())
    y_min, y_max = float(y_vals.min()), float(y_vals.max())
    x_span = max(x_max - x_min, 1e-6)
    y_span = max(y_max - y_min, 1e-6)
    ax.set_xlim(x_min - 0.16 * x_span, x_max + 0.18 * x_span)
    ax.set_ylim(y_min - 0.16 * y_span, y_max + 0.16 * y_span)

    # Pure-Python deterministic label repulsion to eliminate text overlap
    if len(pca_df) <= 24:
        nx = (x_vals - x_min) / x_span
        ny = (y_vals - y_min) / y_span
        lx = nx.copy()
        ly = ny.copy() + 0.035

        box_w, box_h = 0.19, 0.055
        n_pts = len(nx)
        for _ in range(180):
            # Repel overlapping label boxes
            for i in range(n_pts):
                for j in range(i + 1, n_pts):
                    dx = lx[i] - lx[j]
                    dy = ly[i] - ly[j]
                    if abs(dx) < box_w and abs(dy) < box_h:
                        push_y = (box_h - abs(dy)) * 0.55
                        push_x = (box_w - abs(dx)) * 0.12
                        sy = 1.0 if dy >= 0 else -1.0
                        sx = 1.0 if dx >= 0 else -1.0
                        if abs(dy) < 1e-6:
                            sy = 1.0 if (i % 2 == 0) else -1.0
                        ly[i] += sy * push_y
                        ly[j] -= sy * push_y
                        lx[i] += sx * push_x
                        lx[j] -= sx * push_x

            # Keep labels gently anchored near their dots without sitting on top of them
            for i in range(n_pts):
                lx[i] += (nx[i] - lx[i]) * 0.05
                ly[i] += (ny[i] - ly[i]) * 0.05
                if abs(lx[i] - nx[i]) < 0.05 and abs(ly[i] - ny[i]) < 0.03:
                    ly[i] += 0.025 if ly[i] >= ny[i] else -0.025

        # Clamp within padded axes bounds
        lx = np.clip(lx, -0.10, 1.08)
        ly = np.clip(ly, -0.11, 1.11)

        for i, row in pca_df.reset_index(drop=True).iterrows():
            tx = x_min + lx[i] * x_span
            ty = y_min + ly[i] * y_span
            ax.annotate(
                str(row["sample_id"]),
                xy=(row["PC1"], row["PC2"]),
                xytext=(tx, ty),
                fontsize=7.5,
                color="#1e293b",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.75),
                arrowprops=dict(arrowstyle="-", color="#94a3b8", lw=0.7, shrinkA=0, shrinkB=5),
                zorder=4,
            )

    # Clean 2-part publication legend (Color = group_col, Shape = shape_col)
    legend_handles = []
    if group_col:
        legend_handles.append(Line2D([0], [0], color="none", label=f"{group_col.replace('_', ' ').title()}:"))
        for g_idx, grp in enumerate(groups):
            legend_handles.append(
                Line2D([0], [0], marker="o", color="w", label=f"  {grp}",
                       markerfacecolor=palette[g_idx % len(palette)],
                       markeredgecolor="#0f172a", markersize=8)
            )
    if shape_col:
        if legend_handles:
            legend_handles.append(Line2D([0], [0], color="none", label=""))
        legend_handles.append(Line2D([0], [0], color="none", label=f"{shape_col.replace('_', ' ').title()}:"))
        for s_idx, shp in enumerate(shapes):
            legend_handles.append(
                Line2D([0], [0], marker=markers[s_idx % len(markers)], color="w", label=f"  {shp}",
                       markerfacecolor="#64748b", markeredgecolor="#0f172a", markersize=8)
            )

    pc1_var = explained_pct[0] if len(explained_pct) > 0 else 0.0
    pc2_var = explained_pct[1] if len(explained_pct) > 1 else 0.0
    ax.set_xlabel(f"PC1 ({pc1_var:.1f}% variance explained)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel(f"PC2 ({pc2_var:.1f}% variance explained)", fontsize=10.5, fontweight="bold")
    ax.set_title(f"Principal Component Analysis (Top {n_top_genes} Variable Genes)", fontsize=11.5, fontweight="bold", pad=12)
    ax.axhline(0, color="#cbd5e1", linestyle="--", linewidth=0.9, zorder=1)
    ax.axvline(0, color="#cbd5e1", linestyle="--", linewidth=0.9, zorder=1)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.35, zorder=0)

    if legend_handles:
        leg = ax.legend(handles=legend_handles, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=True, fontsize=8.5)
        for text in leg.get_texts():
            if text.get_text().endswith(":"):
                text.set_fontweight("bold")

    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    grp_note = f"colored by '{group_col}'" if group_col else "uncolored (no grouping column detected)"
    shp_note = f" and shaped by '{shape_col}'" if shape_col else ""
    return (
        f"Figure 1.2A: Principal Component Analysis (PCA) of {len(pca_df)} samples based on log2(CPM + 1) "
        f"expression of the top {n_top_genes} most variable genes ({grp_note}{shp_note}). "
        f"PC1 explains {pc1_var:.1f}% and PC2 explains {pc2_var:.1f}% of total variance."
    )


def plot_correlation_heatmap(
    corr_df: pd.DataFrame,
    out_path: Path,
    min_corr: float,
    median_corr: float,
) -> str:
    """Generate 300 DPI Sample-to-Sample Pearson Correlation Heatmap."""
    n = len(corr_df)
    size = max(6.5, min(14.0, n * 0.48))
    fig, ax = plt.subplots(figsize=(size, size * 0.88), dpi=300)

    vmin = max(0.0, float(np.floor(min_corr * 20) / 20))
    im = ax.imshow(corr_df.values, cmap="YlGnBu", vmin=vmin, vmax=1.0, aspect="auto")
    cbar = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label("Pearson Correlation (r)", fontsize=9.5, fontweight="bold")

    ax.set_xticks(np.arange(n))
    ax.set_yticks(np.arange(n))
    font_sz = 8.5 if n <= 20 else 6.5
    ax.set_xticklabels(corr_df.columns, rotation=45, ha="right", fontsize=font_sz)
    ax.set_yticklabels(corr_df.index, fontsize=font_sz)

    # Annotate values only when n <= 20 to avoid unreadable overlap
    if n <= 20:
        for i in range(n):
            for j in range(n):
                val = corr_df.iloc[i, j]
                txt_color = "white" if val > (vmin + (1.0 - vmin) * 0.65) else "#0f172a"
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.5, color=txt_color)

    ax.set_title(f"Sample-to-Sample Pearson Correlation Heatmap (n = {n})", fontsize=11.5, fontweight="bold", pad=12)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.2B: Pairwise Pearson correlation heatmap across {n} samples computed on log2(CPM + 1) "
        f"normalized expression. Off-diagonal correlations range from r = {min_corr:.4f} to "
        f"r = {corr_df.values[np.triu_indices(n, k=1)].max():.4f} (median r = {median_corr:.4f})."
    )


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.2: Exploratory QC, PCA & Sample Correlation Analysis"
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--counts", default=None, help="Path to cleaned counts CSV (default: <run_dir>/tables/step1_1_cleaned_counts.csv)")
    parser.add_argument("--metadata", default=None, help="Path to aligned metadata CSV (default: <run_dir>/tables/step1_1_aligned_metadata.csv)")
    parser.add_argument("--group-col", default=None, help="Metadata column for PCA coloring (auto-detected if omitted)")
    parser.add_argument("--shape-col", default=None, help="Optional secondary/batch metadata column for PCA point shapes")
    parser.add_argument("--top-genes", type=int, default=500, help="Top variable genes for PCA (default: 500, DESeq2 standard)")
    parser.add_argument("--z-thresh", type=float, default=-3.5, help="MAD Robust Z-score outlier cutoff (default: -3.5, Iglewicz & Hoaglin)")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    counts_path = Path(args.counts) if args.counts else (tables_dir / "step1_1_cleaned_counts.csv")
    meta_path = Path(args.metadata) if args.metadata else (tables_dir / "step1_1_aligned_metadata.csv")

    if not counts_path.exists():
        sys.exit(f"ERROR: Cleaned counts file not found: {counts_path}")
    if not meta_path.exists():
        sys.exit(f"ERROR: Aligned metadata file not found: {meta_path}")

    warnings_list = []

    # 1. Load cleaned counts & aligned metadata
    counts_df = pd.read_csv(counts_path, index_col=0)
    meta_df = pd.read_csv(meta_path)
    sample_col = meta_df.columns[0]
    meta_df[sample_col] = meta_df[sample_col].astype(str).str.strip()
    counts_df.columns = [str(c).strip() for c in counts_df.columns]

    common_samples = [s for s in meta_df[sample_col] if s in counts_df.columns]
    if len(common_samples) < 2:
        sys.exit(f"ERROR: Need at least 2 aligned samples for Exploratory QC (found {len(common_samples)}).")

    counts_df = counts_df[common_samples].astype(float)
    meta_df = meta_df.set_index(sample_col).loc[common_samples].reset_index()

    # 2. Library-size normalization: log2(CPM + 1)
    lib_sizes = counts_df.sum(axis=0)
    if (lib_sizes <= 0).any():
        sys.exit("ERROR: One or more samples have zero total counts.")
    cpm_df = counts_df.div(lib_sizes, axis=1) * 1e6
    log2_cpm_df = np.log2(cpm_df + 1.0)

    # 3. Feature selection: top N most variable genes (exclude zero-variance genes)
    gene_vars = log2_cpm_df.var(axis=1, ddof=1)
    nonzero_vars = gene_vars[gene_vars > 0].sort_values(ascending=False)
    if len(nonzero_vars) < 2:
        sys.exit("ERROR: Fewer than 2 variable genes available for PCA.")

    n_top = min(args.top_genes, len(nonzero_vars))
    top_genes = nonzero_vars.index[:n_top]
    pca_input = log2_cpm_df.loc[top_genes].T.values  # shape: (n_samples, n_top)

    # 4. Compute PCA via SVD
    scores, explained_ratio = compute_pca_svd(pca_input, n_components=3)
    explained_pct = [round(float(x * 100.0), 2) for x in explained_ratio]

    pca_df = pd.DataFrame({"sample_id": common_samples})
    for i in range(scores.shape[1]):
        pca_df[f"PC{i + 1}"] = np.round(scores[:, i], 4)
    if scores.shape[1] < 2:
        pca_df["PC2"] = 0.0
        explained_pct.append(0.0)

    # Attach metadata columns for downstream interpretability
    for col in meta_df.columns:
        if col != sample_col:
            pca_df[col] = meta_df[col].values

    group_col = auto_detect_group_col(meta_df, sample_col, args.group_col)
    if not group_col:
        warnings_list.append("No categorical grouping column auto-detected in metadata; PCA plotted without group colors.")

    shape_col = args.shape_col
    if shape_col and shape_col not in meta_df.columns:
        warnings_list.append(f"Requested --shape-col '{shape_col}' not found in metadata; ignoring shapes.")
        shape_col = None

    # 5. Pairwise Pearson correlation & MAD Robust Z-Score outlier detection
    corr_df = log2_cpm_df.corr(method="pearson")
    n_samples = len(common_samples)
    off_diag = corr_df.values[np.triu_indices(n_samples, k=1)]
    min_corr = float(off_diag.min())
    median_corr = float(np.median(off_diag))
    max_corr = float(off_diag.max())

    # Mean off-diagonal correlation per sample
    mean_corr_per_sample = {}
    for s in common_samples:
        others = [c for c in common_samples if c != s]
        mean_corr_per_sample[s] = float(corr_df.loc[s, others].mean())

    vals = np.array(list(mean_corr_per_sample.values()))
    med_r = float(np.median(vals))
    mad_r = float(np.median(np.abs(vals - med_r)))

    outlier_samples = []
    robust_z_scores = {}
    for s, r_val in mean_corr_per_sample.items():
        z_val = (0.6745 * (r_val - med_r) / mad_r) if mad_r > 1e-12 else 0.0
        robust_z_scores[s] = round(float(z_val), 3)
        if z_val < args.z_thresh:
            outlier_samples.append(s)

    if outlier_samples:
        warnings_list.append(
            f"Statistically flagged {len(outlier_samples)} potential outlier sample(s) "
            f"(MAD Robust Z-score < {args.z_thresh}): {outlier_samples}"
        )

    # 6. Export tables to <run_dir>/tables/
    log2_cpm_path = tables_dir / "step1_2_log2_cpm.csv"
    pca_csv_path = tables_dir / "step1_2_pca_coordinates.csv"
    corr_csv_path = tables_dir / "step1_2_sample_correlation.csv"

    log2_cpm_df.round(4).to_csv(log2_cpm_path)
    pca_df.to_csv(pca_csv_path, index=False)
    corr_df.round(4).to_csv(corr_csv_path)

    # 7. Generate 300 DPI figures in <run_dir>/figures/
    pca_fig_name = "step1_2_pca_plot.png"
    corr_fig_name = "step1_2_correlation_heatmap.png"
    cap_pca = plot_pca(pca_df, explained_pct, group_col, shape_col, figures_dir / pca_fig_name, n_top)
    cap_corr = plot_correlation_heatmap(corr_df, figures_dir / corr_fig_name, min_corr, median_corr)
    merge_captions(figures_dir, {pca_fig_name: cap_pca, corr_fig_name: cap_corr})

    # 8. Export deterministic metrics.json to <run_dir>/metrics/
    qc_status = "WARN" if outlier_samples else "PASS"
    metrics = {
        "step": "1.2_exploratory_qc_pca_correlation",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 02_exploratory_qc.py. Do not manually edit.",
        "scientific_methods": {
            "normalization": "log2(CPM + 1) library-size normalization",
            "pca_feature_selection": f"Top {n_top} most variable genes (DESeq2::plotPCA standard; Love et al., 2014)",
            "correlation_metric": "Pairwise Pearson correlation on log2(CPM + 1) matrix",
            "outlier_detection": f"Non-parametric MAD Robust Z-Score < {args.z_thresh} (Iglewicz & Hoaglin, 1993)",
        },
        "inputs": {
            "counts_file": str(counts_path),
            "metadata_file": str(meta_path),
            "group_column": group_col,
            "shape_column": shape_col,
            "top_variable_genes_used": n_top,
            "samples_analyzed": n_samples,
        },
        "pca_stats": {
            "pc1_variance_percent": explained_pct[0] if len(explained_pct) > 0 else 0.0,
            "pc2_variance_percent": explained_pct[1] if len(explained_pct) > 1 else 0.0,
            "pc3_variance_percent": explained_pct[2] if len(explained_pct) > 2 else 0.0,
            "cumulative_pc1_pc2_percent": round(sum(explained_pct[:2]), 2),
        },
        "correlation_stats": {
            "min_off_diagonal_r": round(min_corr, 4),
            "median_off_diagonal_r": round(median_corr, 4),
            "max_off_diagonal_r": round(max_corr, 4),
            "outlier_samples_flagged": outlier_samples,
            "outlier_count": len(outlier_samples),
        },
        "outputs": {
            "log2_cpm_table": str(log2_cpm_path),
            "pca_coordinates_table": str(pca_csv_path),
            "correlation_matrix_table": str(corr_csv_path),
            "tables": [str(pca_csv_path), str(corr_csv_path)],
            "figures": [pca_fig_name, corr_fig_name],
        },
        "warnings": warnings_list,
    }

    metrics_path = metrics_dir / "step1_2_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print(f"[Step 1.2] Status: {qc_status} | PC1: {explained_pct[0]}%, PC2: {explained_pct[1]}%")
    print(f"[Step 1.2] Median Sample Correlation: r = {median_corr:.4f} | Outliers Flagged: {len(outlier_samples)}")
    print(f"[Step 1.2] Figures -> {figures_dir}")
    print(f"[Step 1.2] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()