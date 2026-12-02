#!/usr/bin/env python3
"""
Stage 1, Step 1.3: Differential Expression Analysis (PyDESeq2)
Peer-reviewed RNA-seq differential expression workflow:
  - Median-of-ratios normalization, NB-GLM, Empirical Bayes dispersion shrinkage,
    Wald test & Benjamini-Hochberg FDR (Love et al., 2014; Muzellec et al., 2023)
  - Supports single-factor (~ condition) and multi-factor batch-adjusted (~ batch + condition) designs
  - Generates 300 DPI Volcano Plot (with label repulsion) & MA Plot + merged captions.json

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_3_deseq2_all_genes.csv
  - <run_dir>/tables/step1_3_significant_degs.csv
  - <run_dir>/figures/step1_3_volcano_plot.png & step1_3_ma_plot.png + merged captions.json
  - <run_dir>/metrics/step1_3_metrics.json
"""

import argparse
import inspect
import json
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
except ImportError:
    sys.exit(
        "ERROR: 'pydeseq2' is not installed in this Python environment.\n"
        "Install it with: pip install pydeseq2"
    )


def auto_detect_condition_col(meta_df: pd.DataFrame, sample_col: str, user_col: str | None) -> str:
    """Auto-detect primary biological condition column if not specified."""
    if user_col:
        if user_col not in meta_df.columns:
            raise ValueError(
                f"Specified --condition-col '{user_col}' not found in metadata. "
                f"Available columns: {list(meta_df.columns)}"
            )
        return user_col

    n_samples = len(meta_df)
    priority = [
        "treatment", "condition", "group", "status", "disease",
        "phenotype", "genotype", "tissue", "cell_type",
    ]
    lower_map = {c.lower().strip(): c for c in meta_df.columns if c != sample_col}
    for cand in priority:
        if cand in lower_map:
            col = lower_map[cand]
            n_uniq = meta_df[col].nunique(dropna=True)
            if 2 <= n_uniq <= max(2, n_samples // 2):
                return col

    for col in meta_df.columns:
        if col == sample_col or col.lower() == "title":
            continue
        n_uniq = meta_df[col].nunique(dropna=True)
        if 2 <= n_uniq <= max(2, n_samples // 2):
            return col

    sys.exit("ERROR: Could not auto-detect a valid condition column with >= 2 groups. Pass --condition-col explicitly.")


def auto_detect_contrast(series: pd.Series, user_case: str | None, user_control: str | None) -> tuple[str, str]:
    """Select (case, control) levels, preferring standard control keywords as reference."""
    levels = [str(x) for x in pd.unique(series.dropna())]
    if len(levels) < 2:
        sys.exit(f"ERROR: Condition column needs at least 2 unique groups (found: {levels}).")

    control = user_control
    if not control:
        control_keywords = ["untreated", "control", "ctrl", "normal", "healthy", "wt", "wildtype", "vehicle", "dmso", "mock"]
        for lvl in levels:
            if any(kw in lvl.lower() for kw in control_keywords):
                control = lvl
                break
        if not control:
            control = levels[0]

    if control not in levels:
        sys.exit(f"ERROR: Control level '{control}' not found in condition levels: {levels}")

    case = user_case
    if not case:
        other_levels = [lvl for lvl in levels if lvl != control]
        case = other_levels[0]

    if case not in levels:
        sys.exit(f"ERROR: Case level '{case}' not found in condition levels: {levels}")
    if case == control:
        sys.exit("ERROR: --case and --control must be different groups.")

    return case, control


def sanitize_factor_values(df: pd.DataFrame, cols: list[str]) -> tuple[pd.DataFrame, dict]:
    """Sanitize factor level strings (spaces/hyphens -> underscores) for formula safety."""
    df = df.copy()
    mapping = {}
    for col in cols:
        orig_vals = df[col].astype(str).str.strip()
        clean_vals = orig_vals.str.replace(r"[^A-Za-z0-9_]+", "_", regex=True).str.strip("_")
        mapping[col] = dict(zip(orig_vals, clean_vals))
        df[col] = clean_vals
    return df, mapping


def check_batch_confounding(meta_df: pd.DataFrame, condition_col: str, batch_col: str) -> bool:
    """Return True if batch and condition are confounded (rank-deficient)."""
    ct = pd.crosstab(meta_df[batch_col], meta_df[condition_col])
    # If every batch appears in only 1 condition, batch is completely confounded with condition
    batches_spanning_multiple = (ct > 0).sum(axis=1) >= 2
    return not bool(batches_spanning_multiple.any())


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


def plot_volcano(
    res_df: pd.DataFrame,
    case: str,
    control: str,
    padj_thresh: float,
    lfc_thresh: float,
    out_path: Path,
    n_up: int,
    n_down: int,
) -> str:
    """Generate 300 DPI Volcano Plot with deterministic non-overlapping top-gene labels."""
    df = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
    nonzero_padj = df.loc[df["padj"] > 0, "padj"]
    min_pos = float(nonzero_padj.min()) if not nonzero_padj.empty else 1e-300
    safe_padj = df["padj"].clip(lower=min_pos * 0.1)
    df["neg_log10_padj"] = -np.log10(safe_padj)

    up_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] >= lfc_thresh)
    down_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] <= -lfc_thresh)
    ns_mask = ~(up_mask | down_mask)

    fig, ax = plt.subplots(figsize=(8.0, 5.8), dpi=300)
    ax.scatter(
        df.loc[ns_mask, "log2FoldChange"], df.loc[ns_mask, "neg_log10_padj"],
        c="#94a3b8", s=14, alpha=0.45, edgecolors="none", label=f"Not Sig ({int(ns_mask.sum()):,})", zorder=1
    )
    ax.scatter(
        df.loc[down_mask, "log2FoldChange"], df.loc[down_mask, "neg_log10_padj"],
        c="#2563eb", s=20, alpha=0.80, edgecolors="none", label=f"Downregulated ({n_down:,})", zorder=2
    )
    ax.scatter(
        df.loc[up_mask, "log2FoldChange"], df.loc[up_mask, "neg_log10_padj"],
        c="#dc2626", s=20, alpha=0.80, edgecolors="none", label=f"Upregulated ({n_up:,})", zorder=2
    )

    ax.axvline(lfc_thresh, color="#475569", linestyle="--", linewidth=0.9, zorder=3)
    ax.axvline(-lfc_thresh, color="#475569", linestyle="--", linewidth=0.9, zorder=3)
    ax.axhline(-np.log10(padj_thresh), color="#475569", linestyle="--", linewidth=0.9, zorder=3)

    # Annotate top 10 most significant DEGs with label repulsion
    sig_df = df.loc[up_mask | down_mask].sort_values("padj").head(10)
    if not sig_df.empty:
        x_min, x_max = float(df["log2FoldChange"].min()), float(df["log2FoldChange"].max())
        y_min, y_max = 0.0, float(df["neg_log10_padj"].max())
        x_span = max(x_max - x_min, 1e-6)
        y_span = max(y_max - y_min, 1e-6)
        ax.set_xlim(x_min - 0.12 * x_span, x_max + 0.12 * x_span)
        ax.set_ylim(-0.04 * y_span, y_max * 1.14)

        sx = sig_df["log2FoldChange"].values.astype(float)
        sy = sig_df["neg_log10_padj"].values.astype(float)
        nx = (sx - x_min) / x_span
        ny = (sy - y_min) / y_span
        lx = nx.copy()
        ly = ny.copy() + 0.035

        box_w, box_h = 0.14, 0.055
        n_pts = len(nx)
        for _ in range(150):
            for i in range(n_pts):
                for j in range(i + 1, n_pts):
                    dx, dy = lx[i] - lx[j], ly[i] - ly[j]
                    if abs(dx) < box_w and abs(dy) < box_h:
                        push_y = (box_h - abs(dy)) * 0.55
                        push_x = (box_w - abs(dx)) * 0.15
                        sign_y = 1.0 if dy >= 0 else -1.0
                        sign_x = 1.0 if dx >= 0 else -1.0
                        if abs(dy) < 1e-6:
                            sign_y = 1.0 if (i % 2 == 0) else -1.0
                        ly[i] += sign_y * push_y
                        ly[j] -= sign_y * push_y
                        lx[i] += sign_x * push_x
                        lx[j] -= sign_x * push_x
            for i in range(n_pts):
                lx[i] += (nx[i] - lx[i]) * 0.05
                ly[i] += (ny[i] - ly[i]) * 0.05

        lx = np.clip(lx, -0.06, 1.06)
        ly = np.clip(ly, 0.03, 1.09)

        for idx_pt, (gene_id, row) in enumerate(sig_df.iterrows()):
            tx = x_min + lx[idx_pt] * x_span
            ty = y_min + ly[idx_pt] * y_span
            ax.annotate(
                str(gene_id),
                xy=(row["log2FoldChange"], row["neg_log10_padj"]),
                xytext=(tx, ty),
                fontsize=7.5,
                fontweight="bold",
                color="#0f172a",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.75),
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.7, shrinkA=0, shrinkB=4),
                zorder=5,
            )

    ax.set_xlabel(r"$\log_2$ Fold Change (" + f"{case} vs {control})", fontsize=10.5, fontweight="bold")
    ax.set_ylabel(r"$-\log_{10}(\mathrm{adjusted\ } p\mathrm{-value})$", fontsize=10.5, fontweight="bold")
    ax.set_title(
        f"Volcano Plot: {case} vs {control} (padj < {padj_thresh}, |log2FC| >= {lfc_thresh})",
        fontsize=11.0,
        fontweight="bold",
        pad=12,
    )
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(frameon=True, fontsize=8.5, loc="upper left")
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.3A: Volcano plot of differential gene expression ({case} vs {control}) computed via PyDESeq2. "
        f"Significant thresholds: Benjamini-Hochberg adjusted p < {padj_thresh} and |log2FoldChange| >= {lfc_thresh}. "
        f"Red points denote upregulated genes (n = {n_up:,}); blue points denote downregulated genes (n = {n_down:,})."
    )


def plot_ma(
    res_df: pd.DataFrame,
    case: str,
    control: str,
    padj_thresh: float,
    lfc_thresh: float,
    out_path: Path,
) -> str:
    """Generate 300 DPI MA Plot (log10(baseMean + 1) vs log2FoldChange)."""
    df = res_df.dropna(subset=["baseMean", "log2FoldChange", "padj"]).copy()
    df["log10_mean"] = np.log10(df["baseMean"].clip(lower=0) + 1.0)

    sig_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"].abs() >= lfc_thresh)
    fig, ax = plt.subplots(figsize=(7.5, 5.0), dpi=300)
    ax.scatter(
        df.loc[~sig_mask, "log10_mean"], df.loc[~sig_mask, "log2FoldChange"],
        c="#94a3b8", s=12, alpha=0.40, edgecolors="none", label=f"Not Sig ({int((~sig_mask).sum()):,})"
    )
    ax.scatter(
        df.loc[sig_mask, "log10_mean"], df.loc[sig_mask, "log2FoldChange"],
        c="#0f766e", s=18, alpha=0.80, edgecolors="none", label=f"Significant DEGs ({int(sig_mask.sum()):,})"
    )
    ax.axhline(0, color="#0f172a", linestyle="-", linewidth=1.0)
    ax.axhline(lfc_thresh, color="#dc2626", linestyle="--", linewidth=0.8)
    ax.axhline(-lfc_thresh, color="#dc2626", linestyle="--", linewidth=0.8)

    ax.set_xlabel(r"$\log_{10}(\mathrm{baseMean} + 1)$", fontsize=10.5, fontweight="bold")
    ax.set_ylabel(r"$\log_2$ Fold Change (" + f"{case} vs {control})", fontsize=10.5, fontweight="bold")
    ax.set_title(f"MA Plot: {case} vs {control}", fontsize=11.5, fontweight="bold", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(frameon=True, fontsize=8.5)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.3B: MA plot showing log2 fold change versus log10(baseMean + 1) across "
        f"{len(df):,} tested genes ({case} vs {control}). Teal points indicate statistically "
        f"significant DEGs (padj < {padj_thresh}, |log2FC| >= {lfc_thresh})."
    )


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.3: Peer-Reviewed Differential Expression Analysis (PyDESeq2)"
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--counts", default=None, help="Cleaned counts CSV (default: <run_dir>/tables/step1_1_cleaned_counts.csv)")
    parser.add_argument("--metadata", default=None, help="Aligned metadata CSV (default: <run_dir>/tables/step1_1_aligned_metadata.csv)")
    parser.add_argument("--condition-col", default=None, help="Primary biological condition column (auto-detected if omitted)")
    parser.add_argument("--case", default=None, help="Case/treatment level (auto-detected if omitted)")
    parser.add_argument("--control", default=None, help="Reference/control level (auto-detected if omitted)")
    parser.add_argument("--batch-col", default=None, help="Optional batch/donor covariate column (e.g., cell_line)")
    parser.add_argument("--padj", type=float, default=0.05, help="BH-adjusted p-value threshold (default: 0.05)")
    parser.add_argument("--lfc", type=float, default=1.0, help="Absolute log2FoldChange threshold (default: 1.0)")
    parser.add_argument("--n-cpus", type=int, default=1, help="CPU cores for PyDESeq2 (default: 1 for Windows stability)")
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

    # 1. Load & align counts (samples x genes) and metadata
    counts_raw = pd.read_csv(counts_path, index_col=0)
    meta_raw = pd.read_csv(meta_path)
    sample_col = meta_raw.columns[0]
    meta_raw[sample_col] = meta_raw[sample_col].astype(str).str.strip()
    counts_raw.columns = [str(c).strip() for c in counts_raw.columns]

    common_samples = [s for s in meta_raw[sample_col] if s in counts_raw.columns]
    if len(common_samples) < 4:
        warnings_list.append(f"Small total sample size ({len(common_samples)} samples); dispersion estimates may have higher variance.")

    counts_mat = counts_raw[common_samples].T.round().astype(int)  # samples x genes
    meta_df = meta_raw.set_index(sample_col).loc[common_samples].copy()

    # 2. Resolve condition, contrast, and optional batch factor
    cond_col = auto_detect_condition_col(meta_df.reset_index(), sample_col, args.condition_col)
    case_orig, ctrl_orig = auto_detect_contrast(meta_df[cond_col], args.case, args.control)

    design_cols = [cond_col]
    used_batch_col = None
    if args.batch_col:
        if args.batch_col not in meta_df.columns:
            warnings_list.append(f"Requested --batch-col '{args.batch_col}' not found in metadata; running single-factor design.")
        elif args.batch_col == cond_col:
            warnings_list.append("--batch-col is identical to --condition-col; running single-factor design.")
        elif meta_df[args.batch_col].nunique(dropna=True) < 2:
            warnings_list.append(f"--batch-col '{args.batch_col}' has < 2 unique levels; ignoring batch factor.")
        elif check_batch_confounding(meta_df, cond_col, args.batch_col):
            warnings_list.append(f"--batch-col '{args.batch_col}' is confounded with '{cond_col}'; ignoring batch factor to prevent rank deficiency.")
        else:
            design_cols = [args.batch_col, cond_col]
            used_batch_col = args.batch_col

    meta_clean, factor_map = sanitize_factor_values(meta_df, design_cols)
    case_clean = factor_map[cond_col][case_orig]
    ctrl_clean = factor_map[cond_col][ctrl_orig]

    n_case = int((meta_clean[cond_col] == case_clean).sum())
    n_ctrl = int((meta_clean[cond_col] == ctrl_clean).sum())
    if n_case < 2 or n_ctrl < 2:
        sys.exit(
            f"ERROR: DESeq2 requires >= 2 biological replicates per group "
            f"(found {case_orig}: {n_case}, {ctrl_orig}: {n_ctrl})."
        )

    # 3. Fit PyDESeq2 model (compatible with both v0.4.x design_factors and v0.5+ design formula)
    design_formula = "~ " + " + ".join(design_cols)
    dds_sig = inspect.signature(DeseqDataSet.__init__).parameters
    dds_kwargs = {
        "counts": counts_mat,
        "metadata": meta_clean[design_cols],
        "refit_cooks": True,
        "n_cpus": args.n_cpus,
    }
    if "design" in dds_sig:
        dds_kwargs["design"] = design_formula
    else:
        dds_kwargs["design_factors"] = design_cols

    print(f"[Step 1.3] Fitting PyDESeq2 model ({design_formula}) on {len(common_samples)} samples x {counts_mat.shape[1]:,} genes...")
    dds = DeseqDataSet(**dds_kwargs)
    dds.deseq2()

    # 4. Run Wald test for specified contrast
    print(f"[Step 1.3] Running Wald test: {case_orig} vs {ctrl_orig} (reference)...")
    stat_res = DeseqStats(
        dds,
        contrast=[cond_col, case_clean, ctrl_clean],
        alpha=args.padj,
        cooks_filter=True,
        independent_filter=True,
        n_cpus=args.n_cpus,
    )
    stat_res.summary()
    res_df = stat_res.results_df.copy()
    res_df.index.name = "gene_id"

    # Sort by adjusted p-value ascending, then |log2FC| descending
    res_df["abs_lfc"] = res_df["log2FoldChange"].abs()
    res_df = res_df.sort_values(by=["padj", "abs_lfc"], ascending=[True, False], na_position="last")
    res_df = res_df.drop(columns=["abs_lfc"])

    # Classify DEGs
    valid_padj = res_df["padj"].notna()
    up_mask = valid_padj & (res_df["padj"] < args.padj) & (res_df["log2FoldChange"] >= args.lfc)
    down_mask = valid_padj & (res_df["padj"] < args.padj) & (res_df["log2FoldChange"] <= -args.lfc)

    res_df["regulation"] = "Not_Significant"
    res_df.loc[up_mask, "regulation"] = "Upregulated"
    res_df.loc[down_mask, "regulation"] = "Downregulated"

    sig_df = res_df.loc[up_mask | down_mask].copy()
    n_tested = int(len(res_df))
    n_na_padj = int(res_df["padj"].isna().sum())
    n_up = int(up_mask.sum())
    n_down = int(down_mask.sum())
    n_sig = int(len(sig_df))

    # 5. Export tables to <run_dir>/tables/
    all_genes_path = tables_dir / "step1_3_deseq2_all_genes.csv"
    sig_degs_path = tables_dir / "step1_3_significant_degs.csv"
    res_df.to_csv(all_genes_path)
    sig_df.to_csv(sig_degs_path)

    # 6. Generate 300 DPI Volcano & MA Plots in <run_dir>/figures/
    volcano_name = "step1_3_volcano_plot.png"
    ma_name = "step1_3_ma_plot.png"
    cap_volcano = plot_volcano(res_df, case_orig, ctrl_orig, args.padj, args.lfc, figures_dir / volcano_name, n_up, n_down)
    cap_ma = plot_ma(res_df, case_orig, ctrl_orig, args.padj, args.lfc, figures_dir / ma_name)
    merge_captions(figures_dir, {volcano_name: cap_volcano, ma_name: cap_ma})

    # Top 5 up & down genes for authentic summary reporting
    top_up = list(res_df.loc[up_mask].head(5).index.astype(str))
    top_down = list(res_df.loc[down_mask].head(5).index.astype(str))

    qc_status = "PASS" if n_sig > 0 else "WARN"
    if n_sig == 0:
        warnings_list.append(
            f"No significant DEGs found at padj < {args.padj} and |log2FC| >= {args.lfc}."
        )

    # 7. Export deterministic metrics.json to <run_dir>/metrics/
    metrics = {
        "step": "1.3_differential_expression_pydeseq2",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 03_differential_expression.py. Do not manually edit.",
        "scientific_methods": {
            "statistical_model": "Negative Binomial GLM with Empirical Bayes dispersion shrinkage (PyDESeq2)",
            "hypothesis_test": "Wald test with Benjamini-Hochberg FDR correction",
            "outlier_and_filtering": "Cook's distance outlier refitting/filtering + independent filtering enabled",
            "references": "Love et al., Genome Biology (2014); Muzellec et al., Bioinformatics (2023)",
        },
        "design": {
            "formula": design_formula,
            "condition_column": cond_col,
            "batch_column": used_batch_col,
            "contrast": f"{case_orig} vs {ctrl_orig}",
            "case_samples": n_case,
            "control_samples": n_ctrl,
            "total_samples_in_model": len(common_samples),
        },
        "thresholds": {
            "padj_cutoff": args.padj,
            "abs_log2fc_cutoff": args.lfc,
        },
        "deg_stats": {
            "total_genes_tested": n_tested,
            "genes_na_padj_filtered": n_na_padj,
            "total_significant_degs": n_sig,
            "upregulated_genes": n_up,
            "downregulated_genes": n_down,
            "top_5_upregulated": top_up,
            "top_5_downregulated": top_down,
        },
        "outputs": {
            "all_genes_table": str(all_genes_path),
            "significant_degs_table": str(sig_degs_path),
            "tables": [str(sig_degs_path), str(all_genes_path)],
            "figures": [volcano_name, ma_name],
        },
        "warnings": warnings_list,
    }

    metrics_path = metrics_dir / "step1_3_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print(f"[Step 1.3] Status: {qc_status} | DEGs: {n_sig:,} (Up: {n_up:,}, Down: {n_down:,}) out of {n_tested:,} genes")
    print(f"[Step 1.3] Tables  -> {tables_dir}")
    print(f"[Step 1.3] Figures -> {figures_dir}")
    print(f"[Step 1.3] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()