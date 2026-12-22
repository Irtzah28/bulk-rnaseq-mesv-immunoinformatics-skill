#!/usr/bin/env python3
"""
Stage 1, Step 1.2: Exploratory QC, PCA & Within-Group Sample Correlation Analysis
Scientifically standardized, peer-reviewed RNA-seq QC:
  - Library-size normalization: log2(CPM + 1)
  - PCA on top 500 most variable genes (DESeq2::plotPCA default; Love et al., 2014)
  - Pairwise Pearson correlation matrix & heatmap (nf-core/rnaseq standard)
  - Within-group non-parametric outlier detection via MAD Robust Z-Score (Z < -3.5;
    Iglewicz & Hoaglin, 1993) with replicate correlation drop guard (>= 0.03) and severe
    low-correlation check (r < 0.80), preventing false flagging of true biological
    case-vs-control divergence along PC1 (global fallback only when group n < 3).

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_2_*.csv
  - <run_dir>/figures/step1_2_*.png (+ .svg) + merged captions.json
  - <run_dir>/metrics/step1_2_metrics.json & step1_2_summary.md
"""

import argparse
import json
import sys
import time
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import f_oneway, pearsonr

from run_state import update_step_state
from stage1_utils import (
    build_execution_telemetry,
    utc_now_iso,
    write_json_atomic,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


def auto_detect_group_col(meta_df: pd.DataFrame, sample_col: str, user_col: str | None) -> str | None:
    """Select grouping column for PCA coloring and within-group QC (explicit or auto-detected)."""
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


def repel_labels_2d(
    px: np.ndarray,
    py: np.ndarray,
    x_min: float,
    x_span: float,
    y_min: float,
    y_span: float,
    box_w: float = 0.19,
    box_h: float = 0.055,
    iters: int = 180,
) -> tuple[np.ndarray, np.ndarray]:
    """Pure-Python deterministic label repulsion in normalized [0, 1] axes coordinates."""
    nx = (px - x_min) / x_span
    ny = (py - y_min) / y_span
    lx = nx.copy()
    ly = ny.copy() + 0.04
    n_pts = len(nx)
    for _ in range(iters):
        for i in range(n_pts):
            for j in range(i + 1, n_pts):
                dx = lx[i] - lx[j]
                dy = ly[i] - ly[j]
                if abs(dx) < box_w and abs(dy) < box_h:
                    push_y = (box_h - abs(dy)) * 0.55
                    push_x = (box_w - abs(dx)) * 0.14
                    sy = 1.0 if dy >= 0 else -1.0
                    sx = 1.0 if dx >= 0 else -1.0
                    if abs(dy) < 1e-6:
                        sy = 1.0 if (i % 2 == 0) else -1.0
                    ly[i] += sy * push_y
                    ly[j] -= sy * push_y
                    lx[i] += sx * push_x
                    lx[j] -= sx * push_x
        for i in range(n_pts):
            lx[i] += (nx[i] - lx[i]) * 0.05
            ly[i] += (ny[i] - ly[i]) * 0.05
            if abs(lx[i] - nx[i]) < 0.05 and abs(ly[i] - ny[i]) < 0.03:
                ly[i] += 0.025 if ly[i] >= ny[i] else -0.025
    lx = np.clip(lx, -0.10, 1.08)
    ly = np.clip(ly, -0.11, 1.11)
    return x_min + lx * x_span, y_min + ly * y_span


def plot_pca(
    pca_df: pd.DataFrame,
    explained_pct: list[float],
    group_col: str | None,
    shape_col: str | None,
    outlier_samples: list[str],
    out_png: Path,
    out_svg: Path,
    n_top_genes: int,
) -> str:
    """Generate 300 DPI PNG + editable SVG PCA scatter plot (PC1 vs PC2)."""
    plt.rcParams["svg.fonttype"] = "none"
    fig, ax = plt.subplots(figsize=(8.2, 5.8), dpi=300)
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

    outlier_set = set(outlier_samples)
    if outlier_set:
        out_sub = pca_df.loc[pca_df["sample_id"].isin(outlier_set)]
        if not out_sub.empty:
            ax.scatter(
                out_sub["PC1"],
                out_sub["PC2"],
                facecolors="none",
                edgecolors="#b91c1c",
                s=190,
                linewidths=1.6,
                linestyles="--",
                zorder=4,
            )

    x_vals = pca_df["PC1"].values.astype(float)
    y_vals = pca_df["PC2"].values.astype(float)
    x_min, x_max = float(x_vals.min()), float(x_vals.max())
    y_min, y_max = float(y_vals.min()), float(y_vals.max())
    x_span = max(x_max - x_min, 1e-6)
    y_span = max(y_max - y_min, 1e-6)
    ax.set_xlim(x_min - 0.16 * x_span, x_max + 0.18 * x_span)
    ax.set_ylim(y_min - 0.16 * y_span, y_max + 0.16 * y_span)

    if len(pca_df) <= 24:
        label_df = pca_df.reset_index(drop=True)
    elif outlier_set:
        label_df = pca_df.loc[pca_df["sample_id"].isin(outlier_set)].reset_index(drop=True)
    else:
        label_df = pd.DataFrame()

    if not label_df.empty:
        tx_arr, ty_arr = repel_labels_2d(
            label_df["PC1"].values.astype(float),
            label_df["PC2"].values.astype(float),
            x_min,
            x_span,
            y_min,
            y_span,
        )
        for i, row in label_df.iterrows():
            is_out = str(row["sample_id"]) in outlier_set
            ax.annotate(
                str(row["sample_id"]),
                xy=(row["PC1"], row["PC2"]),
                xytext=(tx_arr[i], ty_arr[i]),
                fontsize=7.6,
                fontweight="bold" if is_out else "normal",
                color="#991b1b" if is_out else "#1e293b",
                ha="center",
                va="center",
                bbox=dict(
                    boxstyle="round,pad=0.18",
                    facecolor="#fef2f2" if is_out else "white",
                    edgecolor="#dc2626" if is_out else "none",
                    lw=0.7 if is_out else 0.0,
                    alpha=0.85,
                ),
                arrowprops=dict(
                    arrowstyle="-",
                    color="#dc2626" if is_out else "#94a3b8",
                    lw=0.8,
                    shrinkA=0,
                    shrinkB=5,
                ),
                zorder=5,
            )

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
    if outlier_set:
        if legend_handles:
            legend_handles.append(Line2D([0], [0], color="none", label=""))
        legend_handles.append(
            Line2D([0], [0], marker="o", color="w", label="  Within-Group QC Outlier",
                   markerfacecolor="none", markeredgecolor="#b91c1c", markersize=10, markeredgewidth=1.5)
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
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    grp_note = f"colored by '{group_col}'" if group_col else "uncolored (no grouping column detected)"
    shp_note = f" and shaped by '{shape_col}'" if shape_col else ""
    out_note = (
        f" Dashed red rings highlight {len(outlier_set)} within-group outlier sample(s) ({', '.join(outlier_samples)})."
        if outlier_set
        else ""
    )
    return (
        f"Figure 1.2A: Principal Component Analysis (PCA) of {len(pca_df)} samples based on log2(CPM + 1) "
        f"expression of the top {n_top_genes} most variable genes ({grp_note}{shp_note}). "
        f"PC1 explains {pc1_var:.1f}% and PC2 explains {pc2_var:.1f}% of total variance.{out_note}"
    )


def plot_correlation_heatmap(
    corr_df: pd.DataFrame,
    out_png: Path,
    out_svg: Path,
    min_corr: float,
    median_corr: float,
) -> str:
    """Generate 300 DPI PNG + editable SVG Sample-to-Sample Pearson Correlation Heatmap."""
    plt.rcParams["svg.fonttype"] = "none"
    n = len(corr_df)
    size = max(6.5, min(14.0, n * 0.44))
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

    if n <= 20:
        for i in range(n):
            for j in range(n):
                val = corr_df.iloc[i, j]
                txt_color = "white" if val > (vmin + (1.0 - vmin) * 0.65) else "#0f172a"
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=6.5, color=txt_color)

    ax.set_title(f"Sample-to-Sample Pearson Correlation Heatmap (n = {n})", fontsize=11.5, fontweight="bold", pad=12)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.2B: Pairwise Pearson correlation heatmap across {n} samples computed on log2(CPM + 1) "
        f"normalized expression. Global off-diagonal correlations range from r = {min_corr:.4f} to "
        f"r = {corr_df.values[np.triu_indices(n, k=1)].max():.4f} (global median r = {median_corr:.4f})."
    )


# --- B-10: collinearity / estimability guards ---------------------------------
# A covariate that is an exact alias of condition (e.g. GEO `tissue` /
# `source_name` relabelling the same two groups) is not a confounder: adding
# it to the DESeq2 GLM alongside condition makes the design matrix
# rank-deficient, so the condition contrast is no longer identifiable
# (DESeq2 would drop a coefficient / fail with "model matrix not full rank").
# The same applies to covariates nested within condition. Recommendations
# below are therefore only issued after a design-matrix rank check.
P_VALUE_FLOOR = 1e-300
# Minimum MAD scale for correlation robust-z: mean within-group correlations
# of near-identical replicates can have MAD ~1e-3, which turns a trivial
# 0.03-0.10 correlation drop into z=-19..-29. Differences below ~0.01 in
# mean r are technical noise, so the scale is floored at 0.01.
MIN_MAD_SCALE = 0.01
NEAR_ALIAS_CONCORDANCE = 0.95


def floor_p_value(p_val: float) -> float:
    """Floor a p-value at 1e-300; a p-value is never exactly 0."""
    try:
        p = float(p_val)
    except (TypeError, ValueError):
        return 1.0
    if not np.isfinite(p):
        return 1.0
    return min(1.0, max(P_VALUE_FLOOR, p))


def format_p_value(p_val: float) -> str:
    p = floor_p_value(p_val)
    if p <= P_VALUE_FLOOR:
        return "<1e-300"
    return f"{p:.2g}"


def _store_p_value(p_val: float) -> float:
    """Store a floored p-value without rounding tiny values to 0.0."""
    p = floor_p_value(p_val)
    return round(p, 6) if p >= 1e-4 else float(f"{p:.3g}")


def robust_z_score(value: float, median: float, mad: float,
                   min_scale: float = MIN_MAD_SCALE) -> float:
    """MAD robust z (Iglewicz & Hoaglin) with a minimum scale floor."""
    scale = max(float(mad), float(min_scale))
    return 0.6745 * (float(value) - float(median)) / scale


def _as_labels(values) -> list[str]:
    return [str(v).strip() for v in values]


def _majority_concordance(source: list[str], target: list[str]) -> float:
    """Fraction of samples whose target equals the majority target per source level."""
    if not source:
        return 0.0
    correct = 0
    for level in dict.fromkeys(source):
        targets = [t for s, t in zip(source, target) if s == level]
        correct += max(targets.count(t) for t in dict.fromkeys(targets))
    return correct / len(source)


def _determines(source: list[str], target: list[str]) -> bool:
    """True if every source level maps to exactly one target level."""
    mapping: dict[str, str] = {}
    for s, t in zip(source, target):
        if mapping.setdefault(s, t) != t:
            return False
    return bool(mapping)


def is_condition_alias(covariate, condition) -> bool:
    """Exact alias: deterministic mapping both ways (a relabelling)."""
    cov, cond = _as_labels(covariate), _as_labels(condition)
    if len(cov) != len(cond) or len(set(cond)) < 2:
        return False
    return _determines(cov, cond) and _determines(cond, cov)


def _dummy_columns(labels: list[str]) -> list[list[float]]:
    levels = list(dict.fromkeys(labels))
    return [[1.0 if v == lv else 0.0 for v in labels] for lv in levels[1:]]


def covariate_is_estimable(condition, covariate, pairing=None,
                           covariate_is_numeric: bool = False) -> bool:
    """Rank check for ~ covariate (+ pairing) + condition.

    The covariate may only be recommended if the full design matrix is
    full column rank with residual degrees of freedom to spare; otherwise
    the condition contrast is not identifiable in the DESeq2 GLM.
    """
    cond = _as_labels(condition)
    n = len(cond)
    cols: list[list[float]] = [[1.0] * n]
    cols += _dummy_columns(cond)
    if covariate_is_numeric:
        try:
            cols.append([float(v) for v in covariate])
        except (TypeError, ValueError):
            return False
    else:
        cols += _dummy_columns(_as_labels(covariate))
    if pairing is not None:
        cols += _dummy_columns(_as_labels(pairing))
    design = np.array(cols, dtype=float).T
    if design.shape[0] <= design.shape[1]:
        return False
    return int(np.linalg.matrix_rank(design)) == design.shape[1]


def collinearity_with_condition(covariate, condition,
                               covariate_is_numeric: bool = False) -> dict:
    cov, cond = _as_labels(covariate), _as_labels(condition)
    if covariate_is_numeric:
        # Continuous covariate: unique values trivially "determine"
        # condition, so use per-condition value sets / ranges and eta^2.
        try:
            vals = np.array([float(v) for v in covariate], dtype=float)
        except (TypeError, ValueError):
            vals = np.zeros(len(cond))
        per_cond = {lv: vals[[i for i, c in enumerate(cond) if c == lv]]
                    for lv in dict.fromkeys(cond)}
        single_valued = all(len(set(v.tolist())) == 1 for v in per_cond.values())
        distinct = len({float(v[0]) for v in per_cond.values() if len(v)}) == len(per_cond)
        ranges = [(float(v.min()), float(v.max())) for v in per_cond.values() if len(v)]
        disjoint = all(ranges[i][1] < ranges[j][0] or ranges[j][1] < ranges[i][0]
                       for i in range(len(ranges)) for j in range(i + 1, len(ranges)))
        grand = float(vals.mean()) if len(vals) else 0.0
        ss_tot = float(np.sum((vals - grand) ** 2))
        ss_bet = float(sum(len(v) * (float(v.mean()) - grand) ** 2
                           for v in per_cond.values() if len(v)))
        eta2 = ss_bet / ss_tot if ss_tot > 1e-12 else 0.0
        return {
            "condition_alias": bool(single_valued and distinct),
            "determines_condition": bool(disjoint),
            "concordance_with_condition": round(float(eta2), 4),
            "near_collinear_with_condition": bool(eta2 >= 0.98 and not (single_valued and distinct)),
            "estimable_with_condition": covariate_is_estimable(
                cond, covariate, covariate_is_numeric=True),
        }
    alias = is_condition_alias(cov, cond)
    determines = _determines(cov, cond)
    concordance = min(_majority_concordance(cov, cond),
                      _majority_concordance(cond, cov))
    return {
        "condition_alias": alias,
        "determines_condition": determines,
        "concordance_with_condition": round(float(concordance), 4),
        "near_collinear_with_condition": bool(
            not alias and concordance >= NEAR_ALIAS_CONCORDANCE),
        "estimable_with_condition": covariate_is_estimable(
            cond, covariate, covariate_is_numeric=covariate_is_numeric),
    }


def classify_flagged_sample(*, closer_other_centroid: bool, mean_r_own: float,
                            mean_r_best_other: float, library_pct: float,
                            detected_pct: float) -> str:
    """Diagnostic class for a flagged sample.

    POSSIBLE_LABEL_SWAP requires expression-correlation evidence (mean r to
    another group clearly exceeding mean r to its own group), a PC centroid
    closer to that group, and normal depth. PC centroid distance alone only
    earns a cautious classification.
    """
    if library_pct < 25.0 or detected_pct < 75.0:
        return "LOW_DEPTH_OR_DROPOUT"
    if closer_other_centroid and (mean_r_best_other - mean_r_own) >= 0.03:
        return "POSSIBLE_LABEL_SWAP"
    if closer_other_centroid:
        return "PC_CENTROID_CLOSER_TO_OTHER_GROUP_CAUTION"
    return "BIOLOGICAL_HETEROGENEITY_WARN"


def compute_pca_covariate_attribution(
    pca_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    sample_col: str,
    group_col: str | None,
) -> tuple[dict, list[str]]:
    """
    Compute PC1-PC3 variance explained by each metadata covariate:
      - Numeric columns (>=3 unique numeric values): Pearson r^2 + p-value.
      - Categorical columns: one-way ANOVA eta^2 (SS_between / SS_total) + p-value.
    Warns if a non-condition covariate explains R^2 >= 0.50 (p < 0.01) on
    PC1 or PC2, except exact condition aliases, which are excluded. Only
    covariates estimable alongside condition (design-matrix rank check) are
    recommended via --covariate-cols; nested/near-collinear covariates are
    named as not estimable instead (B-10).
    """
    attribution: dict[str, dict] = {}
    confounding_warnings: list[str] = []
    n_samples = len(pca_df)
    if n_samples < 4:
        return attribution, confounding_warnings

    merged = pca_df[["sample_id", "PC1", "PC2", "PC3"]].merge(
        meta_df, left_on="sample_id", right_on=sample_col, how="left"
    )
    skip_cols = {sample_col, "sample_id", "title", "PC1", "PC2", "PC3"}

    for col in meta_df.columns:
        if col in skip_cols or str(col).startswith("within_group_") or str(col).startswith("global_"):
            continue
        raw_s = merged[col]
        valid_mask = raw_s.notna() & (raw_s.astype(str).str.strip() != "")
        s_valid = raw_s.loc[valid_mask]
        if len(s_valid) < 4:
            continue
        n_uniq = int(s_valid.astype(str).str.strip().nunique())
        if n_uniq < 2 or n_uniq >= len(s_valid):
            continue

        num_s = pd.to_numeric(s_valid, errors="coerce")
        is_numeric = bool(num_s.notna().all() and num_s.nunique() >= 3)
        entry: dict = {
            "type": "numeric" if is_numeric else "categorical",
            "unique_levels": n_uniq,
            "is_condition_col": (col == group_col),
        }

        for pc in ("PC1", "PC2", "PC3"):
            y = merged.loc[valid_mask, pc].values.astype(float)
            if float(np.std(y)) < 1e-12:
                entry[pc] = {"r2": 0.0, "p_value": 1.0, "method": "constant_pc"}
                continue
            if is_numeric:
                x = num_s.values.astype(float)
                if float(np.std(x)) < 1e-12:
                    entry[pc] = {"r2": 0.0, "p_value": 1.0, "method": "constant_covariate"}
                    continue
                r_val, p_val = pearsonr(x, y)
                entry[pc] = {
                    "r2": round(float(r_val * r_val), 4),
                    "p_value": _store_p_value(p_val),
                    "method": "pearson_r2",
                }
            else:
                labels = s_valid.astype(str).str.strip().values
                grand_mean = float(np.mean(y))
                ss_tot = float(np.sum((y - grand_mean) ** 2))
                groups = [y[labels == lv] for lv in dict.fromkeys(labels)]
                groups = [g for g in groups if len(g) >= 1]
                ss_bet = float(sum(len(g) * ((float(np.mean(g)) - grand_mean) ** 2) for g in groups))
                eta2 = (ss_bet / ss_tot) if ss_tot > 1e-12 else 0.0
                if len(groups) >= 2 and len(y) > len(groups) and all(len(g) >= 1 for g in groups):
                    _, p_val = f_oneway(*groups)
                    p_out = 1.0 if np.isnan(p_val) else float(p_val)
                else:
                    p_out = 1.0
                entry[pc] = {
                    "r2": round(float(eta2), 4),
                    "p_value": _store_p_value(p_out),
                    "method": "anova_eta2",
                }

        # B-10: classify the covariate's relationship to condition before
        # warning. Exact aliases (tissue/source_name relabelling condition)
        # are excluded entirely; nested / near-collinear covariates are
        # named as not estimable and never recommended, because adding them
        # alongside condition destroys contrast identifiability (rank-
        # deficient DESeq2 design). Only estimable covariates are
        # recommended, validated by a design-matrix rank check that also
        # includes an obvious pairing column when one is present.
        if group_col and col != group_col and group_col in merged.columns:
            cond_valid = merged.loc[valid_mask, group_col].astype(str).str.strip()
            rel = collinearity_with_condition(
                s_valid.astype(str).str.strip().tolist(), cond_valid.tolist(),
                covariate_is_numeric=is_numeric)
            entry.update(rel)
            if rel["condition_alias"]:
                entry["excluded_from_confounding"] = True
                entry["note"] = (
                    f"Exact alias of condition column '{group_col}' "
                    "(deterministic relabelling); not a confounder and must "
                    "not be added as a covariate/pairing column.")
        attribution[str(col)] = entry
        if col != group_col and not entry.get("condition_alias"):
            pc1 = entry["PC1"]
            pc2 = entry["PC2"]
            strong = (pc1["r2"] >= 0.50 and pc1["p_value"] < 0.01) or \
                (pc2["r2"] >= 0.50 and pc2["p_value"] < 0.01)
            if strong:
                stats_txt = (f"PC1 (R2={pc1['r2']:.3f}, p={format_p_value(pc1['p_value'])}) / "
                             f"PC2 (R2={pc2['r2']:.3f}, p={format_p_value(pc2['p_value'])})")
                if entry.get("determines_condition") or not entry.get("estimable_with_condition", True):
                    confounding_warnings.append(
                        f"COVARIATE_NESTED_WITHIN_CONDITION_NOT_ESTIMABLE: Covariate '{col}' explains "
                        f"substantial variance on {stats_txt}, but it is nested within / collinear with "
                        f"condition '{group_col}', so its effect is not separately estimable from the "
                        f"condition contrast: adding it via --covariate-cols/--paired-col would make the "
                        f"Step 1.3 DESeq2 design rank-deficient. Do not adjust for it alongside condition; "
                        f"check whether it is a batch/lineage variable confounded by design and, if so, "
                        f"treat the contrast as confounded rather than modelling it away.")
                elif entry.get("near_collinear_with_condition"):
                    confounding_warnings.append(
                        f"NEAR_COLLINEAR_WITH_CONDITION: Covariate '{col}' explains substantial variance "
                        f"on {stats_txt} and is near-perfectly concordant with condition '{group_col}' "
                        f"(concordance={entry.get('concordance_with_condition')}); adjusting for it would "
                        f"leave the condition contrast barely identifiable with greatly inflated variance. "
                        f"Do not add it as a covariate/pairing column; investigate the discordant samples "
                        f"and whether '{col}' is effectively a relabelling of condition.")
                else:
                    # Validate the recommendation, including an obvious
                    # pairing column if present in the metadata.
                    pairing_col = next(
                        (c for c in meta_df.columns
                         if c not in (col, group_col, sample_col)
                         and any(k in str(c).lower() for k in
                                 ("patient", "donor", "subject", "pair"))),
                        None)
                    estimable = entry.get("estimable_with_condition", True)
                    pairing_note = ""
                    if pairing_col is not None and group_col:
                        pairing_vals = merged.loc[valid_mask, pairing_col].astype(str).str.strip()
                        if pairing_vals.nunique() >= 2:
                            with_pairing = covariate_is_estimable(
                                cond_valid.tolist(),
                                s_valid.astype(str).str.strip().tolist(),
                                pairing=pairing_vals.tolist(),
                                covariate_is_numeric=is_numeric)
                            if not with_pairing:
                                estimable = False
                                pairing_note = (
                                    f" It is estimable with condition alone but not together with "
                                    f"pairing column '{pairing_col}' (rank-deficient combined design).")
                    if estimable:
                        concordance = entry.get("concordance_with_condition", 0.0)
                        issue = (
                            "partially confounded with condition, so unadjusted DE may attribute "
                            "covariate effects to condition; adjustment is estimable but check "
                            "covariate balance across conditions"
                            if concordance >= 0.65 else
                            "crossed with condition (not confounded by design), so it is a "
                            "precision/batch covariate rather than a confounder of the contrast")
                        confounding_warnings.append(
                            f"BATCH_OR_LINEAGE_COVARIATE_DETECTED: Non-condition covariate '{col}' explains "
                            f"substantial variance on {stats_txt}; it is {issue}. If it is a pre-specified "
                            f"batch/technical variable, include it via --covariate-cols {col} in Step 1.3 "
                            f"(design rank checked: estimable alongside condition"
                            f"{' and pairing column ' + repr(pairing_col) if pairing_col else ''}).")
                    else:
                        confounding_warnings.append(
                            f"COVARIATE_NOT_ESTIMABLE_WITH_CONDITION: Covariate '{col}' explains substantial "
                            f"variance on {stats_txt}, but the Step 1.3 design including it would be "
                            f"rank-deficient, so it is not recommended as a covariate.{pairing_note}")

    return attribution, confounding_warnings


def write_step1_2_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_2_metrics.json."""
    inp = metrics["inputs"]
    pca = metrics["pca_stats"]
    glob = metrics["global_correlation_stats"]
    wg = metrics["within_group_correlation_stats"]

    per_grp_lines = []
    for grp_name, ginfo in wg.get("per_group", {}).items():
        outs = ", ".join(f"`{s}`" for s in ginfo["outliers_flagged"]) if ginfo["outliers_flagged"] else "none"
        per_grp_lines.append(
            f"  - **`{grp_name}`** (`n = {ginfo['n_samples']}`, scope: `{ginfo['evaluation_scope']}`): "
            f"median within-group `r = {ginfo['median_off_diagonal_r']}` "
            f"(min per-sample median `r = {ginfo.get('min_per_sample_median_r', ginfo['min_off_diagonal_r'])}`, "
            f"min single-pair `r = {ginfo['min_off_diagonal_r']}`, "
            f"max `r = {ginfo['max_off_diagonal_r']}`) | Within-group outliers: {outs}."
        )
    per_grp_block = "\n".join(per_grp_lines) if per_grp_lines else "  - No biological grouping column provided; evaluated globally."

    wg_out_list = wg["within_group_outlier_samples"]
    wg_out_str = ", ".join(f"`{s}`" for s in wg_out_list) if wg_out_list else "none (`0` within-group outliers)"
    glob_out_str = (
        f"`{glob['global_mad_flagged_count']}` sample(s) diverged from the pooled cohort median "
        f"({', '.join(f'`{s}`' for s in glob['global_mad_flagged_samples'])}), reflecting inter-group biological variance along PC1 rather than technical failure"
        if glob["global_mad_flagged_count"] > len(wg_out_list)
        else f"`{glob['global_mad_flagged_count']}` sample(s) flagged in pooled global correlation"
    )

    md = f"""# Step 1.2: Exploratory Transcriptomic QC — PCA & Within-Group Correlation

## Scientific Rationale & Method
Unsupervised Principal Component Analysis (PCA) and pairwise sample correlation auditing were performed to verify biological group separation, inspect donor/batch structure, and identify genuine technical outliers before parametric differential expression modeling. Raw counts across `{inp['samples_analyzed']}` samples were library-size normalized via `log2(CPM + 1)`, and SVD-based PCA was computed on the top `{inp['top_variable_genes_used']}` highest-variance genes (Love et al., *Genome Biology*, 2014). To avoid conflating strong biological case-versus-control divergence along PC1 with technical failure, non-parametric Median Absolute Deviation (MAD) Robust Z-scores (`Z < {metrics['parameters']['mad_z_threshold']}`; Iglewicz & Hoaglin, 1993) with a minimum replicate correlation drop threshold (`>= {metrics['parameters']['min_corr_drop']}` or severe `within_group_mean_r < {metrics['parameters']['min_within_group_r']}`) were evaluated **within each biological group** (`{inp['group_column'] or 'global'}`), keeping `within_group_median_r` and `within_group_min_r` strictly separated.

## Key Deterministic Findings
- **Principal Component Variance:** **PC1** captured **`{pca['pc1_variance_percent']}%`**, **PC2** captured **`{pca['pc2_variance_percent']}%`**, and **PC3** captured **`{pca['pc3_variance_percent']}%`** of transcriptomic variance (cumulative PC1 + PC2 = **`{pca['cumulative_pc1_pc2_percent']}%`**).
- **Within-Group Replicate Correlation & Outlier Audit:**
{per_grp_block}
- **Global Cohort Correlation (Inter- + Intra-Group):** Off-diagonal Pearson `r` across all `{inp['samples_analyzed']}` samples ranged from `{glob['min_off_diagonal_r']}` to `{glob['max_off_diagonal_r']}` (median `r = {glob['median_off_diagonal_r']}`).
"""

    flagged_rows = metrics.get("flagged_samples_table") or []
    if flagged_rows:
        tbl_lines = [
            "",
            "### Flagged Outlier Sample Diagnostics",
            "",
            "| Sample | Group | Lib Size (% Grp Med) | Detected Genes (% Grp Med) | Within Median r | Within Min r | Robust Z | PC1 / PC2 / PC3 | Diagnostic Classification |",
            "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |",
        ]
        for fr in flagged_rows:
            tbl_lines.append(
                f"| `{fr['sample_id']}` | {fr['group']} | {fr['library_size']:,} ({fr['library_pct_of_group_median']}%) | "
                f"{fr['detected_genes']:,} ({fr['detected_pct_of_group_median']}%) | "
                f"{fr['within_group_median_r']} | {fr['within_group_min_r']} | {fr['robust_z']} | "
                f"{fr['PC1']}, {fr['PC2']}, {fr['PC3']} | `{fr['diagnostic_classification']}` |"
            )
        md += "\n".join(tbl_lines) + "\n"

    pca_attr = metrics.get("pca_covariate_attribution") or {}
    if pca_attr:
        attr_lines = [
            "",
            "### PC1-PC3 Covariate Variance Attribution",
            "",
            "| Covariate | Type | Levels | PC1 R² (p) | PC2 R² (p) | PC3 R² (p) |",
            "| :--- | :---: | :---: | :---: | :---: | :---: |",
        ]
        for cname, cinfo in pca_attr.items():
            if cinfo.get("is_condition_col"):
                tag = f"`{cname}` (condition)"
            elif cinfo.get("condition_alias"):
                tag = f"`{cname}` (condition alias — excluded from confounding)"
            else:
                tag = f"`{cname}`"
            attr_lines.append(
                f"| {tag} | {cinfo['type']} | {cinfo['unique_levels']} | "
                f"{cinfo['PC1']['r2']:.3f} ({format_p_value(cinfo['PC1']['p_value'])}) | "
                f"{cinfo['PC2']['r2']:.3f} ({format_p_value(cinfo['PC2']['p_value'])}) | "
                f"{cinfo['PC3']['r2']:.3f} ({format_p_value(cinfo['PC3']['p_value'])}) |"
            )
        md += "\n".join(attr_lines) + "\n"

    md += f"""
## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | True within-group outliers flagged: **`{wg['within_group_outlier_count']}`** ({wg_out_str}).
- **Within-Group Threshold Scope:** `--min-within-r` (`{metrics['parameters']['min_within_group_r']}`) gates each sample's median/mean within-group Pearson `r` (`min_per_sample_median_r`), not the single-pair minimum (`min_off_diagonal_r`).
- **Within-Group vs. Pooled Global Distinction:** In pooled global comparison, {glob_out_str}. Basing `qc_status` strictly on within-group replicate consistency prevents false rejection of heterogeneous disease/treatment samples while transparently surfacing genuine replicate deviations.
"""
    out_path.write_text(md, encoding="utf-8")


def main() -> int:
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Stage 1.2: Exploratory QC, PCA & Within-Group Sample Correlation Analysis",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--counts", default=None, help="Path to cleaned counts CSV (default: <run_dir>/tables/step1_1_cleaned_counts.csv)")
    parser.add_argument("--metadata", default=None, help="Path to aligned metadata CSV (default: <run_dir>/tables/step1_1_aligned_metadata.csv)")
    parser.add_argument("--group-col", default=None, help="Metadata column for PCA coloring & within-group QC (auto-detected if omitted)")
    parser.add_argument("--shape-col", default=None, help="Optional secondary/batch metadata column for PCA point shapes")
    parser.add_argument("--top-genes", type=int, default=500, help="Top variable genes for PCA (default: 500, DESeq2 standard)")
    parser.add_argument("--z-thresh", type=float, default=-3.5, help="Within-group MAD Robust Z-score outlier cutoff (default: -3.5)")
    parser.add_argument("--min-corr-drop", type=float, default=0.03, help="Minimum correlation drop below group median to flag MAD outlier (default: 0.03)")
    parser.add_argument("--min-within-r", type=float, default=0.80, help="Hard floor for minimum acceptable within-group mean correlation (default: 0.80)")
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

    warnings_list: list[str] = []
    fallbacks_used: list[str] = []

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

    # 3. Feature selection: top N most variable genes
    gene_vars = log2_cpm_df.var(axis=1, ddof=1)
    nonzero_vars = gene_vars[gene_vars > 0].sort_values(ascending=False)
    if len(nonzero_vars) < 2:
        sys.exit("ERROR: Fewer than 2 variable genes available for PCA.")

    n_top = min(args.top_genes, len(nonzero_vars))
    top_genes = nonzero_vars.index[:n_top]
    pca_input = log2_cpm_df.loc[top_genes].T.values

    # 4. Compute PCA via SVD
    scores, explained_ratio = compute_pca_svd(pca_input, n_components=3)
    explained_pct = [round(float(x * 100.0), 2) for x in explained_ratio]

    pca_df = pd.DataFrame({"sample_id": common_samples})
    for i in range(scores.shape[1]):
        pca_df[f"PC{i + 1}"] = np.round(scores[:, i], 4)
    if scores.shape[1] < 2:
        pca_df["PC2"] = 0.0
        explained_pct.append(0.0)
    if "PC3" not in pca_df.columns:
        pca_df["PC3"] = 0.0
    if len(explained_pct) < 3:
        explained_pct.extend([0.0] * (3 - len(explained_pct)))

    for col in meta_df.columns:
        if col != sample_col:
            pca_df[col] = meta_df[col].values

    group_col = auto_detect_group_col(meta_df, sample_col, args.group_col)
    if not group_col:
        warnings_list.append("No categorical grouping column auto-detected in metadata; outlier QC evaluated globally.")

    shape_col = args.shape_col
    if shape_col and shape_col not in meta_df.columns:
        warnings_list.append(f"Requested --shape-col '{shape_col}' not found in metadata; ignoring shapes.")
        shape_col = None

    # 5A. Global Pairwise Pearson correlation (reference stats)
    corr_df = log2_cpm_df.corr(method="pearson")
    n_samples = len(common_samples)
    off_diag = corr_df.values[np.triu_indices(n_samples, k=1)]
    min_corr = float(off_diag.min())
    median_corr = float(np.median(off_diag))
    max_corr = float(off_diag.max())

    global_mean_corr = {}
    for s in common_samples:
        others = [c for c in common_samples if c != s]
        global_mean_corr[s] = float(corr_df.loc[s, others].mean())

    g_vals_all = np.array(list(global_mean_corr.values()))
    g_med_all = float(np.median(g_vals_all))
    g_mad_all = float(np.median(np.abs(g_vals_all - g_med_all)))

    global_z_scores = {}
    global_flagged = []
    for s, r_val in global_mean_corr.items():
        z_val = robust_z_score(r_val, g_med_all, g_mad_all)  # B-10: MAD scale floored
        global_z_scores[s] = round(float(z_val), 3)
        if z_val < args.z_thresh:
            global_flagged.append(s)

    # 5B. Within-Group Pearson correlation & MAD Robust Z-Score outlier detection
    detected_genes_s = (counts_df > 0).sum(axis=0)
    within_mean_corr = {}
    within_median_corr = {}
    within_min_corr = {}
    within_z_scores = {}
    within_group_outliers = []
    low_corr_samples = []
    low_depth_samples = []
    per_group_stats = {}

    if group_col:
        meta_indexed = meta_df.set_index(sample_col)
        for grp_val in dict.fromkeys(meta_df[group_col].astype(str).tolist()):
            grp_samples = [
                s for s in common_samples if str(meta_indexed.loc[s, group_col]) == grp_val
            ]
            g_med_lib = float(np.median([float(lib_sizes[m]) for m in grp_samples])) or 1.0
            g_med_det = float(np.median([float(detected_genes_s[m]) for m in grp_samples])) or 1.0
            if len(grp_samples) >= 3:
                sub_c = corr_df.loc[grp_samples, grp_samples]
                grp_off = sub_c.values[np.triu_indices(len(grp_samples), k=1)]
                for s in grp_samples:
                    peers = [x for x in grp_samples if x != s]
                    peer_rs = sub_c.loc[s, peers].values.astype(float)
                    within_mean_corr[s] = float(np.mean(peer_rs))
                    within_median_corr[s] = float(np.median(peer_rs))
                    within_min_corr[s] = float(np.min(peer_rs))
                grp_means = np.array([within_mean_corr[s] for s in grp_samples])
                med_g = float(np.median(grp_means))
                mad_g = float(np.median(np.abs(grp_means - med_g)))

                grp_outliers = []
                for s in grp_samples:
                    r_val = within_mean_corr[s]
                    z_val = robust_z_score(r_val, med_g, mad_g)  # B-10: MAD scale floored
                    within_z_scores[s] = round(float(z_val), 3)
                    is_mad_out = (z_val < args.z_thresh) and ((med_g - r_val) >= args.min_corr_drop)
                    is_low_r = r_val < args.min_within_r
                    lib_pct_s = (float(lib_sizes[s]) / g_med_lib) * 100.0
                    det_pct_s = (float(detected_genes_s[s]) / g_med_det) * 100.0
                    is_depth_dropout = (lib_pct_s < 25.0) or (det_pct_s < 75.0)
                    if is_mad_out or is_low_r or is_depth_dropout:
                        grp_outliers.append(s)
                        within_group_outliers.append(s)
                    if is_low_r:
                        low_corr_samples.append(s)
                    if is_depth_dropout:
                        low_depth_samples.append(s)

                per_group_stats[grp_val] = {
                    "n_samples": len(grp_samples),
                    "evaluation_scope": "within_group",
                    "min_per_sample_median_r": round(float(min(within_median_corr[s] for s in grp_samples)), 4),
                    "min_off_diagonal_r": round(float(grp_off.min()), 4),
                    "median_off_diagonal_r": round(float(np.median(grp_off)), 4),
                    "max_off_diagonal_r": round(float(grp_off.max()), 4),
                    "outliers_flagged": grp_outliers,
                }
            else:
                # Fallback to global MAD when group has < 3 samples
                fallbacks_used.append(f"global_mad_fallback_group_{grp_val}")
                grp_outliers = []
                if len(grp_samples) == 2:
                    pair_r = float(corr_df.loc[grp_samples[0], grp_samples[1]])
                    g_min, g_med, g_max = pair_r, pair_r, pair_r
                else:
                    g_min = g_med = g_max = global_mean_corr[grp_samples[0]]

                for s in grp_samples:
                    if len(grp_samples) == 2:
                        r_val = float(corr_df.loc[s, [x for x in grp_samples if x != s]].mean())
                        within_median_corr[s] = r_val
                        within_min_corr[s] = r_val
                    else:
                        r_val = global_mean_corr[s]
                        others = [c for c in common_samples if c != s]
                        other_rs = corr_df.loc[s, others].values.astype(float)
                        within_median_corr[s] = float(np.median(other_rs))
                        within_min_corr[s] = float(np.min(other_rs))
                    within_mean_corr[s] = r_val
                    within_z_scores[s] = global_z_scores[s]
                    is_mad_out = (global_z_scores[s] < args.z_thresh) and ((g_med_all - global_mean_corr[s]) >= args.min_corr_drop)
                    is_low_r = r_val < args.min_within_r
                    if is_mad_out or is_low_r:
                        grp_outliers.append(s)
                        within_group_outliers.append(s)
                    if is_low_r:
                        low_corr_samples.append(s)

                per_group_stats[grp_val] = {
                    "n_samples": len(grp_samples),
                    "evaluation_scope": "global_fallback_n_lt_3",
                    "min_per_sample_median_r": round(float(min(within_median_corr[s] for s in grp_samples)), 4),
                    "min_off_diagonal_r": round(float(g_min), 4),
                    "median_off_diagonal_r": round(float(g_med), 4),
                    "max_off_diagonal_r": round(float(g_max), 4),
                    "outliers_flagged": grp_outliers,
                }
    else:
        fallbacks_used.append("global_mad_no_group_col")
        for s in common_samples:
            others = [c for c in common_samples if c != s]
            other_rs = corr_df.loc[s, others].values.astype(float)
            r_val = float(np.mean(other_rs))
            z_val = global_z_scores[s]
            within_mean_corr[s] = r_val
            within_median_corr[s] = float(np.median(other_rs))
            within_min_corr[s] = float(np.min(other_rs))
            within_z_scores[s] = z_val
            if ((z_val < args.z_thresh) and ((g_med_all - r_val) >= args.min_corr_drop)) or (r_val < args.min_within_r):
                within_group_outliers.append(s)
            if r_val < args.min_within_r:
                low_corr_samples.append(s)

    # 5C. Diagnostic table for flagged outlier samples
    pca_indexed = pca_df.set_index("sample_id")
    flagged_samples_table: list[dict] = []

    if within_group_outliers:
        grp_to_samples: dict[str, list[str]] = {}
        if group_col:
            meta_idx2 = meta_df.set_index(sample_col)
            for s in common_samples:
                g = str(meta_idx2.loc[s, group_col])
                grp_to_samples.setdefault(g, []).append(s)
        else:
            grp_to_samples["global"] = list(common_samples)

        for s in within_group_outliers:
            s_grp = (
                str(meta_df.set_index(sample_col).loc[s, group_col])
                if group_col
                else "global"
            )
            g_members = grp_to_samples.get(s_grp, [s])
            g_med_lib = float(np.median([float(lib_sizes[m]) for m in g_members])) or 1.0
            g_med_det = float(np.median([float(detected_genes_s[m]) for m in g_members])) or 1.0
            lib_sz = int(lib_sizes[s])
            det_g = int(detected_genes_s[s])
            lib_pct = round((lib_sz / g_med_lib) * 100.0, 2)
            det_pct = round((det_g / g_med_det) * 100.0, 2)

            pc_vec = pca_indexed.loc[s, ["PC1", "PC2", "PC3"]].values.astype(float)
            own_peers = [m for m in g_members if m != s] or g_members
            own_centroid = pca_indexed.loc[own_peers, ["PC1", "PC2", "PC3"]].values.astype(float).mean(axis=0)
            own_dist = float(np.linalg.norm(pc_vec - own_centroid))

            closer_other = False
            closer_other_group = None
            if len(grp_to_samples) >= 2:
                for og, omems in grp_to_samples.items():
                    if og == s_grp or not omems:
                        continue
                    o_centroid = pca_indexed.loc[omems, ["PC1", "PC2", "PC3"]].values.astype(float).mean(axis=0)
                    o_dist = float(np.linalg.norm(pc_vec - o_centroid))
                    if o_dist < own_dist:
                        closer_other = True
                        closer_other_group = og
                        break

            # B-10: label-swap claims need correlation evidence, not PC
            # centroid distance alone. Compare mean expression correlation
            # to own-group peers vs the best-matching other group.
            mean_r_own = float(corr_df.loc[s, own_peers].mean()) if own_peers else 0.0
            mean_r_best_other = 0.0
            best_other_group = None
            for og, omems in grp_to_samples.items():
                if og == s_grp or not omems:
                    continue
                r_other = float(corr_df.loc[s, omems].mean())
                if best_other_group is None or r_other > mean_r_best_other:
                    mean_r_best_other = r_other
                    best_other_group = og
            diag_cls = classify_flagged_sample(
                closer_other_centroid=closer_other,
                mean_r_own=mean_r_own,
                mean_r_best_other=mean_r_best_other,
                library_pct=lib_pct,
                detected_pct=det_pct,
            )

            flagged_samples_table.append(
                {
                    "sample_id": s,
                    "group": s_grp,
                    "library_size": lib_sz,
                    "library_pct_of_group_median": lib_pct,
                    "detected_genes": det_g,
                    "detected_pct_of_group_median": det_pct,
                    "within_group_median_r": round(within_median_corr[s], 4),
                    "within_group_min_r": round(within_min_corr[s], 4),
                    "robust_z": within_z_scores[s],
                    "PC1": round(float(pc_vec[0]), 4),
                    "PC2": round(float(pc_vec[1]), 4),
                    "PC3": round(float(pc_vec[2]), 4),
                    "diagnostic_classification": diag_cls,
                    "mean_r_own_group": round(mean_r_own, 4),
                    "mean_r_best_other_group": round(mean_r_best_other, 4),
                    "best_other_group": best_other_group,
                    "pc_centroid_closer_to_other_group": closer_other,
                    "pc_centroid_closer_group": closer_other_group,
                }
            )

    # Enrich PCA coordinate table with exact per-sample QC metrics
    pca_df["within_group_mean_r"] = [round(within_mean_corr[s], 4) for s in common_samples]
    pca_df["within_group_median_r"] = [round(within_median_corr[s], 4) for s in common_samples]
    pca_df["within_group_min_r"] = [round(within_min_corr[s], 4) for s in common_samples]
    pca_df["within_group_mad_z"] = [within_z_scores[s] for s in common_samples]
    pca_df["global_mean_r"] = [round(global_mean_corr[s], 4) for s in common_samples]
    pca_df["global_mad_z"] = [global_z_scores[s] for s in common_samples]
    pca_df["within_group_outlier"] = [s in set(within_group_outliers) for s in common_samples]

    if within_group_outliers:
        detail = [
            f"{fr['sample_id']} (median_r={fr['within_group_median_r']:.4f}, min_r={fr['within_group_min_r']:.4f}, "
            f"Z={fr['robust_z']}, diag={fr['diagnostic_classification']})"
            for fr in flagged_samples_table
        ]
        warnings_list.append(
            f"Within-group QC flagged {len(within_group_outliers)} potential outlier sample(s) "
            f"(MAD Z < {args.z_thresh} & drop >= {args.min_corr_drop}, or mean_r < {args.min_within_r}): {', '.join(detail)}"
        )

    # 6. Export tables to <run_dir>/tables/
    log2_cpm_path = tables_dir / "step1_2_log2_cpm.csv"
    pca_csv_path = tables_dir / "step1_2_pca_coordinates.csv"
    corr_csv_path = tables_dir / "step1_2_sample_correlation.csv"

    log2_cpm_df.round(4).to_csv(log2_cpm_path)
    pca_df.to_csv(pca_csv_path, index=False)
    corr_df.round(4).to_csv(corr_csv_path)

    # 7. Generate 300 DPI PNG + editable SVG figures in <run_dir>/figures/
    pca_fig_name = "step1_2_pca_plot.png"
    pca_svg_name = "step1_2_pca_plot.svg"
    corr_fig_name = "step1_2_correlation_heatmap.png"
    corr_svg_name = "step1_2_correlation_heatmap.svg"
    cap_pca = plot_pca(
        pca_df,
        explained_pct,
        group_col,
        shape_col,
        within_group_outliers,
        figures_dir / pca_fig_name,
        figures_dir / pca_svg_name,
        n_top,
    )
    cap_corr = plot_correlation_heatmap(
        corr_df,
        figures_dir / corr_fig_name,
        figures_dir / corr_svg_name,
        min_corr,
        median_corr,
    )
    merge_captions(figures_dir, {pca_fig_name: cap_pca, corr_fig_name: cap_corr})

    # 8. Export deterministic metrics.json & manuscript-ready step1_2_summary.md
    pca_cov_attr, conf_warnings = compute_pca_covariate_attribution(pca_df, meta_df, sample_col, group_col)
    warnings_list.extend(conf_warnings)
    qc_status = "WARN" if (within_group_outliers or low_corr_samples) else "PASS"
    metrics = {
        "step": "1.2_exploratory_qc_pca_correlation",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 02_exploratory_qc.py. Do not manually edit.",
        "scientific_methods": {
            "normalization": "log2(CPM + 1) library-size normalization",
            "pca_feature_selection": f"Top {n_top} most variable genes (DESeq2::plotPCA standard; Love et al., 2014)",
            "correlation_metric": "Pairwise Pearson correlation on log2(CPM + 1) matrix",
            "outlier_detection": (
                f"Within-group MAD Robust Z-Score < {args.z_thresh} (with replicate correlation drop >= {args.min_corr_drop}) "
                f"or severe within-group r < {args.min_within_r}; global fallback only when group n < 3 (Iglewicz & Hoaglin, 1993)"
            ),
        },
        "parameters": {
            "mad_z_threshold": args.z_thresh,
            "min_corr_drop": args.min_corr_drop,
            "min_within_group_r": args.min_within_r,
            "min_mad_scale": MIN_MAD_SCALE,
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
        "pca_covariate_attribution": pca_cov_attr,
        "within_group_correlation_stats": {
            "grouping_column": group_col,
            "threshold_scope_note": "Note: --min-within-r gates each sample's median/mean within-group Pearson r (min_per_sample_median_r), not single-pair min_off_diagonal_r.",
            "within_group_outlier_samples": within_group_outliers,
            "within_group_outlier_count": len(within_group_outliers),
            "severe_low_correlation_samples": low_corr_samples,
            "per_group": per_group_stats,
        },
        "flagged_samples_table": flagged_samples_table,
        "global_correlation_stats": {
            "min_off_diagonal_r": round(min_corr, 4),
            "median_off_diagonal_r": round(median_corr, 4),
            "max_off_diagonal_r": round(max_corr, 4),
            "global_mad_flagged_samples": global_flagged,
            "global_mad_flagged_count": len(global_flagged),
            "interpretation_note": "Global pooled correlation includes biological inter-group divergence along PC1; qc_status is governed by within_group_correlation_stats.",
        },
        "correlation_stats": {
            "min_off_diagonal_r": round(min_corr, 4),
            "median_off_diagonal_r": round(median_corr, 4),
            "max_off_diagonal_r": round(max_corr, 4),
            "outlier_samples_flagged": within_group_outliers,
            "outlier_count": len(within_group_outliers),
        },
        "outputs": {
            "log2_cpm_table": str(log2_cpm_path),
            "pca_coordinates_table": str(pca_csv_path),
            "correlation_matrix_table": str(corr_csv_path),
            "tables": [str(pca_csv_path), str(corr_csv_path)],
            "figures": [pca_fig_name, corr_fig_name],
            "figure_captions": {pca_fig_name: cap_pca, corr_fig_name: cap_corr},
            "svg_figures": [pca_svg_name, corr_svg_name],
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("1.2", metrics, run_dir, figure_captions={pca_fig_name: cap_pca, corr_fig_name: cap_corr})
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

    metrics_path = metrics_dir / "step1_2_metrics.json"
    summary_path = metrics_dir / "step1_2_summary.md"
    write_json_atomic(metrics_path, metrics)
    write_step1_2_summary(metrics, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    step_status = "COMPLETED_WITH_WARNINGS" if (qc_status == "WARN" or metrics["warnings"]) else "COMPLETED"
    update_step_state(
        run_dir,
        "step1_2",
        step_status,
        config_hash=metrics["execution_telemetry"]["config_hash"],
        warnings_count=len(metrics["warnings"]),
        metrics_path=str(metrics_path),
        note=f"PC1+PC2={metrics['pca_stats']['cumulative_pc1_pc2_percent']}%, outliers={len(within_group_outliers)}",
    )

    print(f"[Step 1.2] Status: {qc_status} | PC1: {explained_pct[0]}%, PC2: {explained_pct[1]}%")
    print(
        f"[Step 1.2] Global Median r = {median_corr:.4f} | "
        f"Within-Group Outliers: {len(within_group_outliers)} (Pooled Global MAD Flagged: {len(global_flagged)})"
    )
    print(f"[Step 1.2] Figures -> {figures_dir}")
    print(f"[Step 1.2] Metrics -> {metrics_path}")
    # B-16: QC WARN (outliers/low correlation) is a completed result the
    # researcher must see, not a progression failure -- exit 0, documented.
    return exit_code_for_status(qc_status)


if __name__ == "__main__":
    sys.exit(main())
