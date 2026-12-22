#!/usr/bin/env python3
"""
Stage 2 / Step 2.1b: Healthy Vital-Tissue & Blood/Immune-Cell Safety Audit
100% Pure-Python, Zero-R, Deterministic Immunoinformatics Engine.

Authentic Data Sources (Live-Fetched & Cached in <run_dir>/data/):
  1. Official HPA + GTEx Consensus Tissue Dataset:
     https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip
     -> Exact normal tissue nTPM across 9 critical vital organs:
        Heart muscle, Cerebral cortex, Liver, Kidney, Lung, Bone marrow,
        Skeletal muscle, Spinal cord, Retina.
  2. Official HPA Blood/Immune-Cell Expression Dataset:
     https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip
     -> Exact baseline nTPM across healthy human immune cell populations
        for transparent translational stratification + direct HPA IHC/Immune portal links.

Zero-Fabrication Guarantee:
  - Never fills missing genes with 0.0.
  - Marks genuinely absent genes as UNVERIFIED and excludes them by default.
"""

import argparse
import io
import json
import sys
import time
import zipfile
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from Bio import SeqIO

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from stage2_schema import attach_stage2_telemetry
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status

HPA_TISSUE_CONSENSUS_URL = "https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"
HPA_IMMUNE_CELL_URL = "https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip"

VITAL_ORGANS = [
    "heart muscle",
    "cerebral cortex",
    "liver",
    "kidney",
    "lung",
    "bone marrow",
    "skeletal muscle",
    "spinal cord",
    "retina",
]
VITAL_ORGAN_LABELS = {
    "heart muscle": "Heart",
    "cerebral cortex": "Brain (Cortex)",
    "liver": "Liver",
    "kidney": "Kidney",
    "lung": "Lung",
    "bone marrow": "Bone Marrow",
    "skeletal muscle": "Skeletal Muscle",
    "spinal cord": "Spinal Cord",
    "retina": "Retina",
}

TIER2_ORGANS = [
    "stomach",
    "duodenum",
    "small intestine",
    "colon",
    "rectum",
    "gallbladder",
    "pancreas",
    "thyroid gland",
    "salivary gland",
    "esophagus",
    "skin",
    "smooth muscle",
    "adrenal gland",
]
TIER2_ORGAN_LABELS = {
    "stomach": "Stomach",
    "duodenum": "Duodenum",
    "small intestine": "Small Intestine",
    "colon": "Colon",
    "rectum": "Rectum",
    "gallbladder": "Gallbladder",
    "pancreas": "Pancreas",
    "thyroid gland": "Thyroid Gland",
    "salivary gland": "Salivary Gland",
    "esophagus": "Esophagus",
    "skin": "Skin",
    "smooth muscle": "Smooth Muscle",
    "adrenal gland": "Adrenal Gland",
}
REPRODUCTIVE_EXCLUDED_SOMATIC = {"testis", "placenta"}
ALL_MONITORED_ORGANS = VITAL_ORGANS + TIER2_ORGANS
PAN_SOMATIC_CAUTION_NTPM = 50.0
IMMUNE_HIGH_NTPM = 50.0
IMMUNE_MODERATE_NTPM = 15.0
# Every tier that names a healthy-tissue/immune caution. None of these may
# pass by default (B-04): for a self-antigen vaccine, healthy-tissue
# expression is the therapeutic-window question, and bulk nTPM already
# misses rare vital-cell types and surface-protein abundance. Passing
# 100-350 nTPM mucosal/skin or >1000 nTPM neutrophil expression as "safe"
# invites on-target/off-tumour toxicity. Admission requires the explicit
# --allow-caution override, stamped in every output.
CAUTION_TIERS = {
    "CAUTION",
    "CAUTION_MUCOSAL_OFFTARGET",
    "HIGH_MUCOSAL_RISK_CAUTION",
    "OTHER_SOMATIC_TISSUE_CAUTION",
    "SAFE_WITH_HIGH_IMMUNE_CAUTION",
}
NEVER_PASS_TIERS = {"UNSAFE", "UNVERIFIED", "UNVERIFIED_ABSENT", "NOT_EVALUATED"}


def classify_safety(
    t_map: dict[str, float] | None,
    i_map: dict[str, float] | None,
    *,
    max_vital_ntpm: float = 15.0,
    caution_vital_ntpm: float = 50.0,
    mucosal_caution_ntpm: float = 25.0,
    mucosal_high_ntpm: float = 100.0,
    allow_caution: bool = False,
    exclude_high_mucosal: bool = False,
    exclude_high_immune: bool = False,
    expected_tissues: set[str] | None = None,
    expected_immune_cells: set[str] | None = None,
) -> dict[str, Any]:
    """Fail-closed vital-tissue safety classification for one ectodomain.

    PASS is an allowlist, not the absence of a blocking reason: only a
    clean ``SAFE`` tier passes by default. Caution tiers pass only under
    the explicit ``allow_caution`` override (stamped via
    ``caution_override``); ``UNSAFE``/unverified tiers never pass.
    Incomplete organ/immune coverage yields ``NOT_EVALUATED`` -- a target
    measured in one low-expression organ is not SAFE when heart/brain/
    liver expression is simply unknown.
    """
    if not (0 <= max_vital_ntpm < caution_vital_ntpm):
        raise ValueError(
            f"Thresholds must satisfy 0 <= --max-vital-ntpm ({max_vital_ntpm}) "
            f"< --caution-vital-ntpm ({caution_vital_ntpm})."
        )
    if not (0 <= mucosal_caution_ntpm < mucosal_high_ntpm):
        raise ValueError(
            f"Thresholds must satisfy 0 <= --mucosal-caution-ntpm ({mucosal_caution_ntpm}) "
            f"< --mucosal-high-ntpm ({mucosal_high_ntpm})."
        )
    t_map = t_map or {}
    i_map = i_map or {}
    present_vital = {o: t_map[o] for o in VITAL_ORGANS if o in t_map}
    present_t2 = {o: t_map[o] for o in TIER2_ORGANS if o in t_map}
    present_pan = {
        o: v
        for o, v in t_map.items()
        if o not in ALL_MONITORED_ORGANS and o not in REPRODUCTIVE_EXCLUDED_SOMATIC
    }
    if expected_tissues is not None:
        expected_residual = (
            set(expected_tissues) - set(ALL_MONITORED_ORGANS) - REPRODUCTIVE_EXCLUDED_SOMATIC
        )
    else:
        expected_residual = set(present_pan)
    expected_immune = (
        set(expected_immune_cells) if expected_immune_cells is not None else set(i_map)
    )
    missing_vital = [o for o in VITAL_ORGANS if o not in t_map]
    missing_t2 = [o for o in TIER2_ORGANS if o not in t_map]
    missing_residual = sorted(expected_residual - set(present_pan))
    missing_immune = sorted(expected_immune - set(i_map))
    if not i_map:
        # No immune-cell data at all is missing data, never LOW_IMMUNE/SAFE,
        # even when the caller did not supply the expected universe.
        missing_immune = missing_immune or ["<all immune cells>"]
    missing_organs = missing_vital + missing_t2 + missing_residual

    def _top(d: dict[str, float]) -> tuple[str, float | None]:
        if not d:
            return "", None
        k = max(d, key=d.get)
        return k, round(float(d[k]), 2)

    top_vital, max_v = _top(present_vital)
    top_t2, max_t2 = _top(present_t2)
    top_pan, max_pan = _top(present_pan)
    top_tissue, max_tissue = _top(t_map)
    top_cell, max_i = _top(i_map)
    if max_i is None:
        immune_flag = "UNVERIFIED"
    elif max_i >= IMMUNE_HIGH_NTPM:
        immune_flag = "HIGH_IMMUNE"
    elif max_i >= IMMUNE_MODERATE_NTPM:
        immune_flag = "MODERATE_IMMUNE"
    else:
        immune_flag = "LOW_IMMUNE"

    result: dict[str, Any] = {
        "max_vital_ntpm": max_v,
        "highest_vital_organ": VITAL_ORGAN_LABELS.get(top_vital, top_vital),
        "tier2_max_ntpm": max_t2,
        "tier2_max_organ": TIER2_ORGAN_LABELS.get(top_t2, top_t2),
        "pan_somatic_max_ntpm": max_pan,
        "pan_somatic_max_organ": top_pan,
        # True pan-tissue max over every measured tissue, so the headline
        # number cannot understate off-target expression in monitored organs.
        "pan_tissue_max_ntpm": max_tissue,
        "pan_tissue_max_organ": top_tissue,
        "max_immune_ntpm": max_i,
        "highest_immune_cell": top_cell,
        "immune_expression_flag": immune_flag,
        "vital_organs_observed": len(present_vital),
        "vital_organs_expected": len(VITAL_ORGANS),
        "tier2_organs_observed": len(present_t2),
        "tier2_organs_expected": len(TIER2_ORGANS),
        "immune_cells_observed": len(i_map),
        "immune_cells_expected": len(expected_immune),
        "missing_organs": ";".join(missing_organs),
        "missing_immune_cells": ";".join(missing_immune),
        "caution_override": False,
        "override_source": "",
    }

    if not t_map:
        result.update(
            safety_tier="UNVERIFIED_ABSENT",
            evaluation_status="NOT_EVALUATED",
            status="FAIL",
            reason="Vital-tissue safety UNVERIFIED_ABSENT in HPA+GTEx (gene absent)",
        )
        return result
    if missing_organs or missing_immune:
        parts = []
        if missing_organs:
            parts.append(f"missing tissue data: {', '.join(missing_organs)}")
        if missing_immune:
            parts.append(f"missing immune-cell data: {', '.join(missing_immune)}")
        result.update(
            safety_tier="NOT_EVALUATED",
            evaluation_status="NOT_EVALUATED",
            status="FAIL",
            reason=(
                "Safety NOT_EVALUATED (incomplete healthy-tissue coverage; "
                + "; ".join(parts)
                + "). Missing data is never treated as SAFE."
            ),
        )
        return result

    result["evaluation_status"] = "EVALUATED"
    assert max_v is not None  # completeness guarantees all vital organs present
    if max_v < max_vital_ntpm:
        if max_t2 is not None and max_t2 >= mucosal_high_ntpm:
            tier = "HIGH_MUCOSAL_RISK_CAUTION"
        elif max_t2 is not None and max_t2 >= mucosal_caution_ntpm:
            tier = "CAUTION_MUCOSAL_OFFTARGET"
        elif max_pan is not None and max_pan >= PAN_SOMATIC_CAUTION_NTPM:
            tier = "OTHER_SOMATIC_TISSUE_CAUTION"
        else:
            tier = "SAFE"
    elif max_v < caution_vital_ntpm:
        tier = "CAUTION"
    else:
        tier = "UNSAFE"
    if tier == "SAFE" and immune_flag == "HIGH_IMMUNE":
        tier = "SAFE_WITH_HIGH_IMMUNE_CAUTION"
    result["safety_tier"] = tier

    reasons: list[str] = []
    if tier == "UNSAFE":
        reasons.append(
            f"High vital-organ expression ({result['highest_vital_organ']}: "
            f"{max_v} nTPM >= {caution_vital_ntpm})"
        )
    elif tier in CAUTION_TIERS and not allow_caution:
        detail = {
            "CAUTION": f"{result['highest_vital_organ']}: {max_v} nTPM vital",
            "HIGH_MUCOSAL_RISK_CAUTION": f"{result['tier2_max_organ']}: {max_t2} nTPM Tier-2",
            "CAUTION_MUCOSAL_OFFTARGET": f"{result['tier2_max_organ']}: {max_t2} nTPM Tier-2",
            "OTHER_SOMATIC_TISSUE_CAUTION": f"{top_pan}: {max_pan} nTPM somatic",
            "SAFE_WITH_HIGH_IMMUNE_CAUTION": f"{top_cell}: {max_i} nTPM immune",
        }[tier]
        reasons.append(
            f"Caution-tier healthy-tissue expression ({tier}; {detail}) does not "
            "pass by default; use --allow-caution to explicitly override"
        )
    # Hard vetoes override even --allow-caution.
    if exclude_high_mucosal and tier == "HIGH_MUCOSAL_RISK_CAUTION":
        reasons.append(
            f"High Tier-2 mucosal/endocrine expression ({result['tier2_max_organ']}: "
            f"{max_t2} nTPM >= {mucosal_high_ntpm}) [--exclude-high-mucosal veto]"
        )
    if exclude_high_immune and immune_flag == "HIGH_IMMUNE":
        reasons.append(
            f"High healthy immune-cell expression ({top_cell}: {max_i} nTPM) "
            "[--exclude-high-immune veto]"
        )

    if reasons:
        result.update(status="FAIL", reason="; ".join(reasons))
        return result
    # Allowlist: only SAFE, or a caution tier under explicit override, passes.
    if tier != "SAFE" and tier not in CAUTION_TIERS:
        result.update(status="FAIL", reason=f"Tier {tier} is not pass-eligible")
        return result
    note_parts = [f"Tier-1 vital max={max_v} nTPM ({tier})"]
    if tier in {"HIGH_MUCOSAL_RISK_CAUTION", "CAUTION_MUCOSAL_OFFTARGET"}:
        note_parts.append(f"Tier-2 mucosal/endocrine={result['tier2_max_organ']}:{max_t2} nTPM")
    if immune_flag == "HIGH_IMMUNE":
        note_parts.append(f"high immune={top_cell}:{max_i} nTPM - selectivity assay required")
    reason = " | ".join(note_parts)
    if tier in CAUTION_TIERS:
        result["caution_override"] = True
        result["override_source"] = "--allow-caution"
        reason = f"PASS_WITH_CAUTION_OVERRIDE (--allow-caution): {reason}"
    result.update(status="PASS", reason=reason)
    return result


def download_and_cache(url: str, dest_path: Path, label: str, retries: int = 3) -> Path:
    """Download official HPA zip dataset once into <run_dir>/data/ and reuse if cached."""
    if dest_path.exists() and dest_path.stat().st_size > 10_000:
        print(f"[Step 2.1b] Using cached {label}: {dest_path}")
        return dest_path

    print(f"[Step 2.1b] Downloading official {label} from HPA...")
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=60, stream=True)
            resp.raise_for_status()
            dest_path.parent.mkdir(parents=True, exist_ok=True)
            with open(dest_path, "wb") as f:
                for chunk in resp.iter_content(chunk_size=65536):
                    if chunk:
                        f.write(chunk)
            if dest_path.stat().st_size > 10_000:
                print(f"[Step 2.1b] Saved {label} ({dest_path.stat().st_size / 1e6:.2f} MB) -> {dest_path}")
                return dest_path
        except requests.RequestException as exc:
            print(f"  [Attempt {attempt + 1}/{retries}] Download failed: {exc}")
            time.sleep(1.5 * (attempt + 1))

    sys.exit(f"ERROR: Could not download official {label} from {url}. Check internet connection.")


def read_tsv_from_zip(zip_path: Path) -> pd.DataFrame:
    """Extract and load the TSV file inside an official HPA .tsv.zip archive."""
    with zipfile.ZipFile(zip_path, "r") as zf:
        tsv_names = [n for n in zf.namelist() if n.lower().endswith(".tsv")]
        if not tsv_names:
            sys.exit(f"ERROR: No .tsv file found inside {zip_path}")
        with zf.open(tsv_names[0]) as f:
            return pd.read_csv(io.TextIOWrapper(f, encoding="utf-8"), sep="\t")


def build_tissue_lookup(df: pd.DataFrame) -> tuple[dict[str, dict[str, float]], dict[str, dict[str, float]]]:
    """
    Build fast O(1) lookup dicts for ALL HPA tissues (enabling Tier-1 vital,
    Tier-2 mucosal/endocrine/smooth-muscle, and Pan-Somatic fallback net audits):
      by_ensg[ENSG...] = {organ: nTPM}
      by_gene[SYMBOL]  = {organ: nTPM}
    """
    sub = df.copy()
    sub["Tissue_norm"] = sub["Tissue"].astype(str).str.strip().str.lower()
    sub["Gene_clean"] = sub["Gene"].astype(str).str.strip().str.split(".").str[0]
    sub["Symbol_clean"] = sub["Gene name"].astype(str).str.strip().str.upper()
    sub["nTPM"] = pd.to_numeric(sub["nTPM"], errors="coerce")

    by_ensg: dict[str, dict[str, float]] = {}
    by_gene: dict[str, dict[str, float]] = {}

    for ensg, sym, tissue, val in zip(sub["Gene_clean"], sub["Symbol_clean"], sub["Tissue_norm"], sub["nTPM"]):
        if pd.isna(val):
            continue
        fval = float(val)
        by_ensg.setdefault(ensg, {})[tissue] = fval
        if sym and sym != "NAN":
            by_gene.setdefault(sym, {})[tissue] = fval

    return by_ensg, by_gene


def build_immune_lookup(df: pd.DataFrame) -> tuple[dict[str, dict[str, float]], dict[str, dict[str, float]]]:
    """
    Build O(1) lookup dicts for healthy human blood/immune cell nTPM from HPA Immune Cell TSV.
    """
    df = df.copy()
    cell_col = "Immune cell" if "Immune cell" in df.columns else df.columns[2]
    df["Gene_clean"] = df["Gene"].astype(str).str.strip().str.split(".").str[0]
    df["Symbol_clean"] = df["Gene name"].astype(str).str.strip().str.upper()
    df["Cell_clean"] = df[cell_col].astype(str).str.strip()
    df["nTPM"] = pd.to_numeric(df["nTPM"], errors="coerce")

    by_ensg: dict[str, dict[str, float]] = {}
    by_gene: dict[str, dict[str, float]] = {}

    for ensg, sym, cell, val in zip(df["Gene_clean"], df["Symbol_clean"], df["Cell_clean"], df["nTPM"]):
        if pd.isna(val):
            continue
        fval = float(val)
        by_ensg.setdefault(ensg, {})[cell] = fval
        if sym and sym != "NAN":
            by_gene.setdefault(sym, {})[cell] = fval

    return by_ensg, by_gene


def plot_vital_tissue_heatmap(df: pd.DataFrame, out_path: Path) -> bool:
    """300 DPI publication-ready heatmap of Passed Ectodomains vs 6 Critical Vital Organs."""
    organ_cols = [f"ntpm_{org.replace(' ', '_')}" for org in VITAL_ORGANS]
    plot_df = df.dropna(subset=organ_cols, how="all").copy()
    if plot_df.empty:
        return False

    # Sort SAFE first, then mucosal cautions, CAUTION, UNSAFE; cap at top 35 for crisp legibility
    tier_rank = {
        "SAFE": 0,
        "SAFE_WITH_HIGH_IMMUNE_CAUTION": 1,
        "OTHER_SOMATIC_TISSUE_CAUTION": 2,
        "CAUTION_MUCOSAL_OFFTARGET": 3,
        "HIGH_MUCOSAL_RISK_CAUTION": 4,
        "CAUTION": 5,
        "UNSAFE": 6,
        "UNVERIFIED_ABSENT": 7,
        "UNVERIFIED": 7,
        "NOT_EVALUATED": 7,
    }
    plot_df["_rank"] = plot_df["safety_tier"].map(tier_rank).fillna(6)
    plot_df = plot_df.sort_values(["_rank", "max_vital_ntpm"], ascending=[True, True]).head(35)

    mat = plot_df[organ_cols].values.astype(float)
    mat_log = np.log2(np.where(np.isnan(mat), np.nan, mat + 1.0))

    labels = [
        f"{r.get('segment_id') or r['gene'] or r['uniprot_id']} ({r['safety_tier']})"
        for _, r in plot_df.iterrows()
    ]
    col_labels = [VITAL_ORGAN_LABELS[o] for o in VITAL_ORGANS]

    fig_h = max(5.0, 0.34 * len(labels) + 1.8)
    fig, ax = plt.subplots(figsize=(8.6, fig_h), dpi=300)

    cmap = plt.colormaps["YlOrRd"].with_extremes(bad="#e2e8f0")
    vmax = max(6.0, float(np.nanmax(mat_log)))
    im = ax.imshow(mat_log, aspect="auto", cmap=cmap, vmin=0, vmax=vmax)

    ax.set_xticks(range(len(col_labels)))
    ax.set_xticklabels(col_labels, fontsize=9.5, fontweight="bold", rotation=20, ha="right")
    ax.set_yticks(range(len(labels)))
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_title(
        "Healthy Vital-Tissue Safety Profile (Official HPA + GTEx Consensus)",
        fontsize=11.5, fontweight="bold", pad=12,
    )

    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            val = mat[i, j]
            txt = "NA" if np.isnan(val) else f"{val:.1f}"
            txt_color = "white" if (not np.isnan(val) and mat_log[i, j] > vmax * 0.55) else "#0f172a"
            ax.text(j, i, txt, ha="center", va="center", fontsize=7.2, color=txt_color)

    cbar = fig.colorbar(im, ax=ax, shrink=0.72, pad=0.03)
    cbar.set_label(r"$\log_2(\mathrm{Consensus\ nTPM} + 1)$", fontsize=9.5)

    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True


def plot_safety_tier_summary(
    df: pd.DataFrame, max_safe: float, max_caution: float, out_path: Path
) -> bool:
    """300 DPI 2-panel summary: (A) Vital-Tissue Safety Tiers, (B) Vital vs Immune-Cell Expression."""
    if df.empty:
        return False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.6, 5.2), dpi=300)

    # Panel A: Safety Tier Bar Chart (Two-Tier Vital + Mucosal)
    tiers = [
        "SAFE",
        "SAFE_WITH_HIGH_IMMUNE_CAUTION",
        "OTHER_SOMATIC_TISSUE_CAUTION",
        "CAUTION_MUCOSAL_OFFTARGET",
        "HIGH_MUCOSAL_RISK_CAUTION",
        "CAUTION",
        "UNSAFE",
        "UNVERIFIED_ABSENT",
        "NOT_EVALUATED",
    ]
    short_labels = ["SAFE", "IMM_WARN", "SOM_WARN", "MUC_WARN", "HIGH_MUC", "CAUTION", "UNSAFE", "UNVER", "NOT_EVAL"]
    tier_colors = ["#10b981", "#34d399", "#a3e635", "#fbbf24", "#ea580c", "#f59e0b", "#ef4444", "#94a3b8", "#64748b"]
    counts = [int((df["safety_tier"] == t).sum()) for t in tiers]

    bars = ax1.bar(range(len(short_labels)), counts, color=tier_colors, edgecolor="#0f172a", width=0.58)
    for bar, cnt in zip(bars, counts):
        ax1.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height() + max(0.2, max(counts) * 0.03),
            str(cnt), ha="center", va="bottom", fontsize=9.5, fontweight="bold",
        )
    ax1.set_xticks(range(len(short_labels)))
    ax1.set_xticklabels(short_labels, fontsize=7.6, rotation=22, ha="right")
    ax1.set_ylabel("Candidate Ectodomain Count", fontsize=10, fontweight="bold")
    ax1.set_title("A. Two-Tier Safety Classification (HPA+GTEx)", fontsize=11, fontweight="bold", pad=10)
    ax1.set_ylim(0, max(counts) * 1.2 + 1)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Max Vital-Organ nTPM vs Max Immune-Cell nTPM (log10(x+1) scale)
    valid = df.dropna(subset=["max_vital_ntpm"]).copy()
    if not valid.empty:
        x_vals = np.log10(valid["max_vital_ntpm"].astype(float) + 1.0)
        y_vals = np.log10(valid["max_immune_ntpm"].fillna(0.0).astype(float) + 1.0)
        color_map = {
            "SAFE": "#10b981",
            "SAFE_WITH_HIGH_IMMUNE_CAUTION": "#34d399",
            "OTHER_SOMATIC_TISSUE_CAUTION": "#a3e635",
            "CAUTION_MUCOSAL_OFFTARGET": "#fbbf24",
            "HIGH_MUCOSAL_RISK_CAUTION": "#ea580c",
            "CAUTION": "#f59e0b",
            "UNSAFE": "#ef4444",
            "UNVERIFIED_ABSENT": "#94a3b8",
            "UNVERIFIED": "#94a3b8",
            "NOT_EVALUATED": "#64748b",
        }

        for tier in tiers:
            mask = valid["safety_tier"] == tier
            if mask.any():
                ax2.scatter(
                    x_vals[mask], y_vals[mask],
                    s=70, c=color_map[tier], edgecolors="#0f172a",
                    label=tier, alpha=0.88, zorder=3,
                )

        # Deterministic non-overlapping label placement with leader lines for SAFE / Tier-1-safe targets
        safe_sub = valid[valid["safety_tier"].isin({"SAFE", "CAUTION_MUCOSAL_OFFTARGET", "HIGH_MUCOSAL_RISK_CAUTION"})].copy()
        safe_sub["_x"] = np.log10(safe_sub["max_vital_ntpm"].astype(float) + 1.0)
        safe_sub["_y"] = np.log10(safe_sub["max_immune_ntpm"].fillna(0.0).astype(float) + 1.0)
        safe_sub = safe_sub.sort_values(["_x", "_y"]).head(18)

        x_span = max(1.0, float(x_vals.max() - x_vals.min()))
        y_span = max(1.0, float(y_vals.max() - y_vals.min()))
        min_dx = 0.13 * x_span
        min_dy = 0.055 * y_span

        placed: list[tuple[float, float]] = []
        candidate_offsets = [
            (0.0, 0.08 * y_span),
            (0.0, 0.16 * y_span),
            (0.0, 0.24 * y_span),
            (0.0, -0.09 * y_span),
            (0.06 * x_span, 0.12 * y_span),
            (-0.06 * x_span, 0.12 * y_span),
            (0.08 * x_span, 0.22 * y_span),
            (-0.08 * x_span, 0.22 * y_span),
            (0.0, 0.32 * y_span),
            (0.0, 0.40 * y_span),
            (0.0, -0.17 * y_span),
            (0.10 * x_span, 0.30 * y_span),
        ]

        for _, r in safe_sub.iterrows():
            xv, yv = float(r["_x"]), float(r["_y"])
            label = r["gene"] or r["uniprot_id"]
            chosen_x, chosen_y = xv, yv + 0.08 * y_span
            for dx, dy in candidate_offsets:
                tx, ty = xv + dx, yv + dy
                if tx < -0.02:
                    continue
                if all(abs(tx - px) > min_dx or abs(ty - py) > min_dy for px, py in placed):
                    chosen_x, chosen_y = tx, ty
                    break
            else:
                nearby = [py for px, py in placed if abs(xv - px) <= min_dx]
                chosen_x = xv
                chosen_y = (max(nearby) + min_dy * 1.15) if nearby else (yv + 0.08 * y_span)

            placed.append((chosen_x, chosen_y))
            ax2.annotate(
                label,
                xy=(xv, yv),
                xytext=(chosen_x, chosen_y),
                fontsize=7.2,
                fontweight="bold",
                color="#0f172a",
                ha="center",
                va="center",
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.65, shrinkA=0, shrinkB=4),
                zorder=4,
            )

        ax2.axvline(np.log10(max_safe + 1.0), color="#10b981", linestyle="--", linewidth=1.2, label=f"Safe (<{max_safe})")
        ax2.axvline(np.log10(max_caution + 1.0), color="#ef4444", linestyle="--", linewidth=1.2, label=f"Unsafe (>={max_caution})")
        ax2.set_ylim(bottom=min(-0.25, min((py for _, py in placed), default=0.0) - 0.12))
        ax2.legend(fontsize=7.6, frameon=True, loc="upper left")
    else:
        ax2.text(0.5, 0.5, "No verified HPA nTPM data to plot", ha="center", va="center", transform=ax2.transAxes)

    ax2.set_xlabel(r"$\log_{10}(\mathrm{Max\ Vital\ Organ\ nTPM} + 1)$", fontsize=9.8, fontweight="bold")
    ax2.set_ylabel(r"$\log_{10}(\mathrm{Max\ Immune\ Cell\ nTPM} + 1)$", fontsize=9.8, fontweight="bold")
    ax2.set_title("B. Vital-Organ vs. Healthy Immune-Cell Expression", fontsize=11, fontweight="bold", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True


def main() -> int:
    start_time = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Step 2.1b: Healthy Vital-Tissue & Blood/Immune-Cell Safety Audit (Official HPA+GTEx Consensus).",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--ectodomains-csv", default=None, help="Input CSV from Step 2.1a (auto-detected if omitted)")
    parser.add_argument("--ectodomains-fasta", default=None, help="Input FASTA from Step 2.1a (auto-detected if omitted)")
    parser.add_argument("--max-vital-ntpm", type=float, default=15.0, help="SAFE cutoff for max vital-organ nTPM (default: 15.0)")
    parser.add_argument("--caution-vital-ntpm", type=float, default=50.0, help="UNSAFE cutoff for max vital-organ nTPM (default: 50.0)")
    parser.add_argument("--allow-caution", action="store_true", help="Explicit override: admit caution-tier targets (vital CAUTION, mucosal/other-somatic caution, high-immune caution) into the safe FASTA; stamped as caution_override in CSV/FASTA/metrics. UNSAFE and NOT_EVALUATED never pass")
    parser.add_argument("--exclude-high-immune", action="store_true", help="Also exclude targets with high healthy immune-cell expression (>=50 nTPM)")
    parser.add_argument("--mucosal-caution-ntpm", type=float, default=25.0, help="Tier-2 mucosal/endocrine CAUTION threshold (default: 25.0 nTPM)")
    parser.add_argument("--mucosal-high-ntpm", type=float, default=100.0, help="Tier-2 mucosal/endocrine HIGH_MUCOSAL_RISK_CAUTION threshold (default: 100.0 nTPM)")
    parser.add_argument("--exclude-high-mucosal", action="store_true", help="Exclude HIGH_MUCOSAL_RISK_CAUTION targets from safe FASTA")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    data_dir = run_dir / "data"
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (data_dir, tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    ecto_csv = Path(args.ectodomains_csv) if args.ectodomains_csv else (tables_dir / "step2_1a_ectodomains.csv")
    ecto_fasta = Path(args.ectodomains_fasta) if args.ectodomains_fasta else (tables_dir / "step2_1a_ectodomains.fasta")
    if not ecto_csv.exists() or not ecto_fasta.exists():
        sys.exit(
            f"ERROR: Step 2.1a outputs not found ('{ecto_csv}' / '{ecto_fasta}'). "
            f"Run Step 2.1a (06_ectodomain_extraction.py) first."
        )

    # 1. Load Step 2.1a passed ectodomains
    in_df = pd.read_csv(ecto_csv)
    passed_df = in_df[in_df["status"] == "PASS"].copy()
    if passed_df.empty:
        sys.exit("ERROR: 0 passed ectodomains in step2_1a_ectodomains.csv.")

    # Map segment_id (or UniProt ID for legacy inputs) -> (header, seq) from Step 2.1a FASTA
    fasta_map: dict[str, tuple[str, str]] = {}
    for rec in SeqIO.parse(str(ecto_fasta), "fasta"):
        first_tok = rec.description.split("|")[0].strip()
        fasta_map[first_tok] = (rec.description, str(rec.seq))

    # 2. Download & Parse Official HPA Consensus Datasets
    tissue_zip = download_and_cache(
        HPA_TISSUE_CONSENSUS_URL,
        data_dir / "hpa_rna_tissue_consensus.tsv.zip",
        "HPA+GTEx Tissue Consensus TSV",
    )
    immune_zip = download_and_cache(
        HPA_IMMUNE_CELL_URL,
        data_dir / "hpa_rna_immune_cell.tsv.zip",
        "HPA Blood/Immune-Cell TSV",
    )

    tissue_df = read_tsv_from_zip(tissue_zip)
    immune_df = read_tsv_from_zip(immune_zip)
    tissue_by_ensg, tissue_by_gene = build_tissue_lookup(tissue_df)
    immune_by_ensg, immune_by_gene = build_immune_lookup(immune_df)
    # Expected coverage universes from the datasets themselves: a gene
    # missing any expected tissue/immune population is NOT_EVALUATED (B-04),
    # never classified SAFE on the subset that happens to be present.
    expected_tissues = {
        str(t).strip().lower() for t in tissue_df["Tissue"].astype(str)
    }
    _cell_col = "Immune cell" if "Immune cell" in immune_df.columns else immune_df.columns[2]
    expected_immune_cells = {
        str(c).strip() for c in immune_df[_cell_col].astype(str)
    }

    # Load optional Stage 1 priority_score and log2FoldChange_shrunk for UX-V2-04 carry-forward
    s1_lookup: dict[str, dict[str, Any]] = {}
    s1_csv = tables_dir / "step1_4_prioritized_surface_targets.csv"
    if s1_csv.exists():
        try:
            s1_df = pd.read_csv(s1_csv)
            for _, srow in s1_df.iterrows():
                rec_s1 = {
                    "priority_score": pd.to_numeric(srow.get("priority_score"), errors="coerce"),
                    "log2FoldChange_shrunk": pd.to_numeric(
                        srow.get("log2FoldChange_shrunk", srow.get("log2FoldChange")), errors="coerce"
                    ),
                }
                uid_k = str(srow.get("uniprot_id") or "").strip().upper()
                sym_k = str(srow.get("gene_symbol") or "").strip().upper()
                if uid_k:
                    s1_lookup[uid_k] = rec_s1
                if sym_k and sym_k not in s1_lookup:
                    s1_lookup[sym_k] = rec_s1
        except Exception:
            s1_lookup = {}

    # 3. Audit every passed ectodomain
    warnings_list: list[str] = []
    audit_rows: list[dict[str, Any]] = []
    safe_fasta_entries: list[tuple[str, str]] = []
    has_glyc_shield = "glyc_shield_flag" in passed_df.columns

    for _, r in passed_df.iterrows():
        uid = str(r.get("uniprot_id", "")).strip()
        parent_gene = (
            str(r.get("parent_gene", "")).strip()
            if ("parent_gene" in passed_df.columns and pd.notna(r.get("parent_gene")))
            else ""
        )
        gene = str(r.get("gene", "")).strip() if pd.notna(r.get("gene")) else parent_gene
        if not parent_gene:
            parent_gene = gene or uid
        seg_id = (
            str(r.get("segment_id", "")).strip()
            if ("segment_id" in passed_df.columns and pd.notna(r.get("segment_id")))
            else uid
        )
        ecto_coords = (
            str(r.get("ectodomain_coords", "")).strip()
            if ("ectodomain_coords" in passed_df.columns and pd.notna(r.get("ectodomain_coords")))
            else ""
        )
        ensg = str(r.get("ensembl_gene_id", "")).strip() if pd.notna(r.get("ensembl_gene_id")) else ""
        ensg_clean = ensg.split(".")[0] if ensg else ""
        gene_upper = (parent_gene or gene).upper()

        # Vital-tissue + Tier-2 mucosal lookup (Ensembl primary, HGNC symbol fallback)
        t_map = tissue_by_ensg.get(ensg_clean) or tissue_by_gene.get(gene_upper)
        t_source = (
            "HPA_GTEX_ENSG" if ensg_clean in tissue_by_ensg
            else ("HPA_GTEX_SYMBOL" if gene_upper in tissue_by_gene else "UNVERIFIED")
        )

        # Immune-cell lookup
        i_map = immune_by_ensg.get(ensg_clean) or immune_by_gene.get(gene_upper)

        s1_meta = s1_lookup.get(uid.upper()) or s1_lookup.get(gene_upper) or {}
        row: dict[str, Any] = {
            "segment_id": seg_id,
            "parent_gene": parent_gene,
            "uniprot_id": uid,
            "gene": gene or parent_gene,
            "ensembl_gene_id": ensg_clean,
            "ectodomain_coords": ecto_coords,
            "ectodomain_len": int(r.get("ectodomain_len", 0)),
            "priority_score": float(s1_meta["priority_score"]) if pd.notna(s1_meta.get("priority_score")) else np.nan,
            "log2FoldChange_shrunk": float(s1_meta["log2FoldChange_shrunk"]) if pd.notna(s1_meta.get("log2FoldChange_shrunk")) else np.nan,
            "hpa_tissue_source": t_source,
            "max_vital_ntpm": np.nan,
            "highest_vital_organ": "",
            "tier2_max_ntpm": np.nan,
            "tier2_max_organ": "",
            "pan_somatic_max_ntpm": np.nan,
            "pan_somatic_max_organ": "",
            "safety_tier": "UNVERIFIED_ABSENT",
            "max_immune_ntpm": np.nan,
            "highest_immune_cell": "",
            "immune_expression_flag": "UNVERIFIED",
            "hpa_tissue_url": f"https://www.proteinatlas.org/{ensg_clean}-{parent_gene}/tissue" if ensg_clean else "",
            "hpa_immune_url": f"https://www.proteinatlas.org/{ensg_clean}-{parent_gene}/immune+cell" if ensg_clean else "",
            "status": "FAIL",
            "reason": "",
        }
        if has_glyc_shield:
            row["glyc_shield_flag"] = r.get("glyc_shield_flag")

        for org in VITAL_ORGANS:
            col_key = f"ntpm_{org.replace(' ', '_')}"
            row[col_key] = round(t_map[org], 2) if (t_map and org in t_map) else np.nan

        # Fail-closed classification (B-04): allowlist PASS, caution tiers
        # only under stamped --allow-caution override, incomplete coverage
        # is NOT_EVALUATED rather than SAFE.
        cls = classify_safety(
            t_map,
            i_map,
            max_vital_ntpm=args.max_vital_ntpm,
            caution_vital_ntpm=args.caution_vital_ntpm,
            mucosal_caution_ntpm=args.mucosal_caution_ntpm,
            mucosal_high_ntpm=args.mucosal_high_ntpm,
            allow_caution=args.allow_caution,
            exclude_high_mucosal=args.exclude_high_mucosal,
            exclude_high_immune=args.exclude_high_immune,
            expected_tissues=expected_tissues,
            expected_immune_cells=expected_immune_cells,
        )
        for _k in (
            "max_vital_ntpm", "highest_vital_organ", "tier2_max_ntpm",
            "tier2_max_organ", "pan_somatic_max_ntpm", "pan_somatic_max_organ",
            "safety_tier", "max_immune_ntpm", "highest_immune_cell",
            "immune_expression_flag", "status", "reason",
        ):
            row[_k] = cls[_k] if cls[_k] is not None else np.nan
        # Appended completeness/override columns (after ntpm_*; prefix stable).
        for _k in (
            "pan_tissue_max_ntpm", "pan_tissue_max_organ", "caution_override",
            "override_source", "evaluation_status", "vital_organs_observed",
            "vital_organs_expected", "tier2_organs_observed",
            "tier2_organs_expected", "immune_cells_observed",
            "immune_cells_expected", "missing_organs", "missing_immune_cells",
        ):
            row[_k] = cls[_k] if cls[_k] is not None else np.nan
        if cls["safety_tier"] in CAUTION_TIERS or cls["safety_tier"] in NEVER_PASS_TIERS:
            warnings_list.append(f"{seg_id} ({uid}): {cls['safety_tier']} -- {cls['reason']}")
        if cls["status"] == "PASS":
            fasta_key = seg_id if seg_id in fasta_map else (uid if uid in fasta_map else None)
            if fasta_key:
                orig_hdr, seq = fasta_map[fasta_key]
                new_hdr = (
                    f"{orig_hdr}|safety={row['safety_tier']}|"
                    f"max_vital_ntpm={row['max_vital_ntpm']}|tier2_max={row['tier2_max_organ']}:{row['tier2_max_ntpm']}|immune={row['immune_expression_flag']}"
                )
                if cls["caution_override"]:
                    new_hdr += "|caution_override=allow-caution"
                safe_fasta_entries.append((new_hdr, seq))
            else:
                warnings_list.append(
                    f"{seg_id} ({uid}): PASS but no sequence in Step 2.1a FASTA; "
                    "excluded from safe FASTA (CSV/FASTA count divergence)."
                )

        audit_rows.append(row)

    # 4. Export Tables & Safe Ectodomains FASTA (sorted by safety_tier_rank, -priority_score, max_vital_ntpm)
    audit_df = pd.DataFrame(audit_rows)
    tier_sort_map = {
        "SAFE": 0,
        "SAFE_WITH_HIGH_IMMUNE_CAUTION": 1,
        "OTHER_SOMATIC_TISSUE_CAUTION": 2,
        "CAUTION_MUCOSAL_OFFTARGET": 3,
        "HIGH_MUCOSAL_RISK_CAUTION": 4,
        "CAUTION": 5,
        "UNSAFE": 6,
        "UNVERIFIED_ABSENT": 7,
        "UNVERIFIED": 7,
        "NOT_EVALUATED": 7,
    }
    if not audit_df.empty:
        audit_df["_st_rank"] = audit_df["safety_tier"].map(tier_sort_map).fillna(8)
        audit_df["_neg_prio"] = -audit_df["priority_score"].fillna(-1e9)
        audit_df = audit_df.sort_values(
            ["status", "_st_rank", "_neg_prio", "max_vital_ntpm"],
            ascending=[False, True, True, True],
            na_position="last",
        ).drop(columns=["_st_rank", "_neg_prio"])
    csv_path = tables_dir / "step2_1b_vital_tissue_safety.csv"
    audit_df.to_csv(csv_path, index=False)

    fasta_out = tables_dir / "step2_1b_safe_ectodomains.fasta"
    with open(fasta_out, "w", encoding="utf-8") as f:
        for hdr, seq in safe_fasta_entries:
            f.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")

    # 5. Generate 300 DPI Figures & Update captions.json
    fig_list: list[str] = []
    captions_path = figures_dir / "captions.json"
    captions = {}
    if captions_path.exists():
        try:
            captions = json.loads(captions_path.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    heatmap_path = figures_dir / "step2_1b_vital_tissue_safety_heatmap.png"
    if plot_vital_tissue_heatmap(audit_df, heatmap_path):
        fig_list.append(str(heatmap_path))
        captions[heatmap_path.name] = (
            "Step 2.1b Healthy Vital-Tissue Safety Heatmap (Official HPA + GTEx Consensus). "
            "Exact normalized transcript expression (nTPM) across 6 life-critical organs "
            "(Heart, Brain Cortex, Liver, Kidney, Lung, Bone Marrow) for candidate ectodomains."
        )

    summary_path = figures_dir / "step2_1b_safety_tier_summary.png"
    if plot_safety_tier_summary(audit_df, args.max_vital_ntpm, args.caution_vital_ntpm, summary_path):
        fig_list.append(str(summary_path))
        captions[summary_path.name] = (
            "Step 2.1b Safety Stratification Summary. (A) Vital-tissue safety tier breakdown; "
            "(B) Maximum healthy vital-organ nTPM versus maximum healthy blood/immune-cell nTPM."
        )

    captions_path.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    # 6. Export Deterministic step2_1b_metrics.json
    n_passed = len(safe_fasta_entries)
    safety_counts = audit_df["safety_tier"].value_counts().to_dict() if not audit_df.empty else {}
    immune_counts = audit_df["immune_expression_flag"].value_counts().to_dict() if not audit_df.empty else {}
    mucosal_high_rows = audit_df[audit_df["safety_tier"] == "HIGH_MUCOSAL_RISK_CAUTION"]
    mucosal_caut_rows = audit_df[audit_df["safety_tier"] == "CAUTION_MUCOSAL_OFFTARGET"]
    clean_passed = (
        int(((audit_df["status"] == "PASS") & (~audit_df["caution_override"].astype(bool))).sum())
        if not audit_df.empty else 0
    )
    override_passed_rows = (
        audit_df[(audit_df["status"] == "PASS") & (audit_df["caution_override"].astype(bool))]
        if not audit_df.empty else audit_df
    )
    # PASS badge requires at least one clean SAFE target; an override-only
    # pass set is WARN so the override can never masquerade as clean safety.
    # B-16: zero targets passing the safety gate is a progression FAIL
    # (exit 1, metrics written), never a silent WARN/exit 0.
    qc_status = "PASS" if clean_passed >= 1 else ("WARN" if n_passed >= 1 else "FAIL")
    if n_passed == 0:
        warnings_list.append(
            "FAIL: 0 targets passed strict Step 2.1b vital-tissue safety filters. "
            "Consider --allow-caution if biologically justified (explicit, stamped)."
        )
    elif clean_passed == 0:
        warnings_list.append(
            "All passed targets are caution-tier overrides (--allow-caution); "
            "no clean SAFE target passed."
        )

    metrics = {
        "step": "2.1b_vital_tissue_safety",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 07_vital_tissue_safety.py using official HPA+GTEx consensus TSVs (Tier-1 vital + Tier-2 mucosal/endocrine). Do not manually edit.",
        "data_sources": {
            "vital_tissues": "Human Protein Atlas + GTEx Consensus (rna_tissue_consensus.tsv.zip)",
            "immune_cells": "Human Protein Atlas Blood/Immune-Cell Atlas (rna_immune_cell.tsv.zip)",
        },
        "parameters": {
            "max_vital_ntpm_safe": args.max_vital_ntpm,
            "caution_vital_ntpm_unsafe": args.caution_vital_ntpm,
            "mucosal_caution_ntpm": args.mucosal_caution_ntpm,
            "mucosal_high_ntpm": args.mucosal_high_ntpm,
            "allow_caution": args.allow_caution,
            "exclude_high_immune": args.exclude_high_immune,
            "exclude_high_mucosal": args.exclude_high_mucosal,
        },
        "counts": {
            "input_ectodomains": len(audit_df),
            "safe_targets_passed": n_passed,
            "safe_clean_passed": clean_passed,
            "caution_override_passed": int(len(override_passed_rows)),
            "caution_override_segment_ids": [
                str(s) for s in override_passed_rows.get("segment_id", [])
            ],
            "not_evaluated_count": int(
                (audit_df["safety_tier"] == "NOT_EVALUATED").sum()
            ) if not audit_df.empty else 0,
            "high_mucosal_risk_caution_count": int(len(mucosal_high_rows)),
            "caution_mucosal_offtarget_count": int(len(mucosal_caut_rows)),
            "safe_with_high_immune_flag": int(
                ((audit_df["status"] == "PASS") & (audit_df["immune_expression_flag"] == "HIGH_IMMUNE")).sum()
            ),
        },
        "safety_breakdown": safety_counts,
        "tier2_mucosal_summary": {
            "tier2_organs_monitored": TIER2_ORGANS,
            "high_mucosal_risk_caution_targets": [
                {
                    "segment_id": str(r["segment_id"]),
                    "gene": str(r["gene"]),
                    "tier2_max_organ": str(r["tier2_max_organ"]),
                    "tier2_max_ntpm": float(r["tier2_max_ntpm"]),
                }
                for _, r in mucosal_high_rows.iterrows()
            ],
            "caution_mucosal_offtarget_targets": [
                {
                    "segment_id": str(r["segment_id"]),
                    "gene": str(r["gene"]),
                    "tier2_max_organ": str(r["tier2_max_organ"]),
                    "tier2_max_ntpm": float(r["tier2_max_ntpm"]),
                }
                for _, r in mucosal_caut_rows.iterrows()
            ],
        },
        "immune_breakdown": immune_counts,
        "outputs": {
            "vital_tissue_safety_csv": str(csv_path),
            "safe_ectodomains_fasta": str(fasta_out),
            "tables": [str(csv_path)],
            "figures": fig_list,
        },
        "warnings": sorted(set(warnings_list)),
    }

    metrics_path = metrics_dir / "step2_1b_metrics.json"
    attach_stage2_telemetry(
        metrics,
        start_time,
        fallbacks_used=[],
        step_id="step2_1b",
        run_dir=run_dir,
        summary=f"{n_passed}/{len(audit_df)} safe ectodomains",
    )
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print(f"[Step 2.1b] COMPLETE ({qc_status}): {n_passed}/{len(audit_df)} ectodomains passed vital-tissue safety.")
    print(f"  - Table:   {csv_path}")
    print(f"  - FASTA:   {fasta_out}")
    print(f"  - Metrics: {metrics_path}")
    print(f"[NEXT] Refresh Stage 2 Dashboard: python scripts/stage2_report_builder.py --run-dir {run_dir}")
    return exit_code_for_status(qc_status)


if __name__ == "__main__":
    sys.exit(main())