#!/usr/bin/env python3
"""
Stage 1, Step 1.3: Differential Expression Analysis (PyDESeq2) & Official Gene Symbol Mapping
Peer-reviewed RNA-seq differential expression workflow:
  - Median-of-ratios normalization, NB-GLM, Empirical Bayes dispersion shrinkage,
    Wald test & Benjamini-Hochberg FDR (Love et al., 2014; Muzellec et al., 2023)
  - Supports single-factor (~ condition) and multi-factor paired/batch (~ batch + condition)
    designs with collision-safe formula sanitization for spaces/hyphens/special characters
  - Auto-detects Entrez GeneID / Ensembl IDs (stripping .version) and deterministically maps
    to official species Gene Symbols via MyGene.info v3 batched POST API (zero fabrication)
  - Generates 300 DPI PNG + editable vector SVG Volcano & MA Plots labeled strictly with
    human-readable Gene Symbols (never raw numeric Entrez IDs) + manuscript-ready step1_3_summary.md

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_3_deseq2_all_genes.csv & step1_3_significant_degs.csv
  - <run_dir>/figures/step1_3_volcano_plot.png (+.svg) & step1_3_ma_plot.png (+.svg) + captions.json
  - <run_dir>/metrics/step1_3_metrics.json & step1_3_summary.md
"""

import argparse
import inspect
import json
import os
import re
import sys
import time
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

from run_state import update_step_state
from stage1_utils import (
    CountValidationError,
    build_execution_telemetry,
    utc_now_iso,
    validate_raw_count_matrix,
    write_failure_metrics,
    write_json_atomic,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status

try:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    try:
        from pydeseq2.default_inference import DefaultInference
    except ImportError:
        DefaultInference = None  # type: ignore[assignment]
except ImportError:
    sys.exit(
        "ERROR: 'pydeseq2' is not installed in this Python environment.\n"
        "Install it with: pip install pydeseq2"
    )

MYGENE_QUERY_URL = "https://mygene.info/v3/query"

ENSEMBL_PREFIX_TAXON = {
    "ENSG": 9606,
    "ENSMUSG": 10090,
    "ENSRNOG": 10116,
    "ENSDARG": 7955,
    "ENSGALG": 9031,
    "ENSBTAG": 9913,
    "ENSSSCG": 9823,
    "ENSMMUG": 9544,
    "ENSCAFG": 9615,
}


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


def strip_ensembl_version(gid: str) -> str:
    s = str(gid).strip()
    if re.match(r"^ENS[A-Z0-9]*\d+\.\d+$", s, flags=re.IGNORECASE):
        return re.sub(r"\.\d+$", "", s)
    return s


def resolve_taxon_id(run_dir: Path, cli_taxon: int | None, sample_ids: list[str]) -> int | None:
    """Resolve species NCBI Taxonomy ID from CLI, Step 0.0 metrics, Ensembl prefix.

    B-08 (fail-closed species identity): every available source must AGREE.
    Entrez GeneIDs overlap numerically across species, so a silent human (or
    any-species) fallback attaches the wrong organism's symbols/proteins to
    these loci. Returns None only when no source identifies the species --
    the caller must then fail and ask for an explicit --taxon-id, never
    query MyGene with species="all".
    """
    sources: dict[str, int] = {}
    if cli_taxon is not None:
        if int(cli_taxon) <= 0:
            raise ValueError(f"Invalid --taxon-id {cli_taxon}: must be a positive NCBI Taxonomy ID.")
        sources["--taxon-id"] = int(cli_taxon)
    m0_path = run_dir / "metrics" / "step0_0_metrics.json"
    if m0_path.exists():
        try:
            m0 = json.loads(m0_path.read_text(encoding="utf-8"))
        except Exception as exc:
            raise ValueError(f"Unreadable Step 0.0 metrics {m0_path} ({exc}); cannot validate species.") from exc
        if m0.get("suggested_taxon_id"):
            sources["step0_0_metrics"] = int(m0["suggested_taxon_id"])
        build_taxon = {"GRCh38.p13": 9606, "GRCm39": 10090}.get(str(m0.get("genome_build") or ""))
        if build_taxon:
            sources["step0_0_genome_build"] = build_taxon
    prefix_taxa = set()
    for gid in sample_ids:
        u = str(gid).strip().upper()
        # Longest prefix first so ENSMUSG is not shadowed by a shorter match.
        for pref, tax in sorted(ENSEMBL_PREFIX_TAXON.items(), key=lambda kv: -len(kv[0])):
            if u.startswith(pref):
                prefix_taxa.add(tax)
                break
    if len(prefix_taxa) > 1:
        raise ValueError(
            f"Mixed Ensembl species prefixes in gene IDs (taxa {sorted(prefix_taxa)}); "
            "refusing to annotate a mixed-species matrix as one organism (B-08)."
        )
    if prefix_taxa:
        sources["ensembl_id_prefix"] = prefix_taxa.pop()
    distinct = set(sources.values())
    if len(distinct) > 1:
        raise ValueError(
            f"Species/taxon mismatch across sources {sources}; refusing to pick "
            "one silently -- fix --taxon-id / Step 0.0 metrics so they agree (B-08)."
        )
    return distinct.pop() if distinct else None


def map_ids_to_gene_symbols(
    gene_ids: list[str],
    id_format: str,
    taxon_id: int | None,
    cache_dir: Path,
    warnings_list: list[str],
) -> tuple[dict[str, str], dict[str, str], int, float, str]:
    """
    Deterministically map Entrez/Ensembl IDs to official species Gene Symbols and gene biotypes
    via MyGene.info v3 POST API (`fields=symbol,type_of_gene,taxid`, zero extra API calls).
    Zero Fabrication: IDs without an official symbol retain their original ID cleanly.
    Returns (id_to_symbol, id_to_biotype, mapped_official_count, mapping_rate_pct, source_description).
    """
    total = len(gene_ids)
    if total == 0:
        return {}, {}, 0, 0.0, "Empty gene list"

    if taxon_id is None or int(taxon_id) <= 0:
        # Never species="all": an Entrez ID valid in mouse is a different
        # gene in human, so unscoped mapping corrupts annotation (B-08).
        raise ValueError(
            "A validated NCBI taxon ID is required for MyGene symbol mapping; "
            "pass --taxon-id or run Step 0.0 first (refusing species='all')."
        )
    if id_format == "gene_symbol":
        direct = {g: g for g in gene_ids}
        unknown_bt = {g: "" for g in gene_ids}
        return direct, unknown_bt, total, 100.0, "Native input Gene Symbols (no ID conversion required)"

    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / "step1_3_mygene_symbols.json"
    cache_data: dict[str, str | dict[str, str | None] | None] = {}
    if cache_file.exists():
        try:
            cache_data = json.loads(cache_file.read_text(encoding="utf-8"))
        except Exception:
            cache_data = {}

    tax_key = str(int(taxon_id))
    clean_map = {g: strip_ensembl_version(g) for g in gene_ids}
    unique_clean = list(dict.fromkeys(clean_map.values()))

    def _cache_needs_query(cid: str) -> bool:
        key = f"{tax_key}:{cid}"
        if key not in cache_data:
            return True
        val = cache_data.get(key)
        if isinstance(val, str):
            return True  # legacy string-only entry: no taxid provenance
        if isinstance(val, dict) and val.get("taxid") is None:
            return True  # pre-B-08 entry: species of the hit was never verified
        if isinstance(val, dict) and int(val["taxid"]) != int(taxon_id):
            return True  # cached hit from another species: re-query scoped
        return False

    to_query = [cid for cid in unique_clean if _cache_needs_query(cid)]

    if to_query:
        print(
            f"[Step 1.3] Mapping {len(to_query):,} {id_format} identifiers to official Gene Symbols & biotypes "
            f"via MyGene.info REST API (species={tax_key})..."
        )
        batch_size = 1000
        api_ok = True
        for i in range(0, len(to_query), batch_size):
            chunk = to_query[i : i + batch_size]
            payload = {
                "q": chunk,
                # Single namespace per ID format: no cross-namespace collisions.
                "scopes": "entrezgene" if id_format == "entrez_id" else "ensembl.gene",
                "fields": "symbol,type_of_gene,taxid",
                "species": tax_key,
            }
            resp_json = None
            for attempt in range(3):
                try:
                    resp = requests.post(MYGENE_QUERY_URL, json=payload, timeout=45)
                    resp.raise_for_status()
                    resp_json = resp.json()
                    break
                except Exception as exc:
                    if attempt == 2:
                        warnings_list.append(
                            f"MyGene.info symbol lookup failed on batch {i // batch_size + 1} ({exc}); "
                            "retaining original gene IDs for unmapped batch."
                        )
                        api_ok = False
                    else:
                        time.sleep(1.5 * (attempt + 1))

            if isinstance(resp_json, list):
                best_for_q: dict[str, tuple[float, str, str]] = {}
                rejected_taxid = 0
                for hit in resp_json:
                    if not isinstance(hit, dict) or hit.get("notfound"):
                        continue
                    # B-08: validate the RETURNED taxid, not just the query
                    # scope. A hit from another species (or with no taxid to
                    # verify) must never supply this locus's symbol.
                    hit_taxid = hit.get("taxid")
                    try:
                        hit_taxid_ok = hit_taxid is not None and int(hit_taxid) == int(taxon_id)
                    except (TypeError, ValueError):
                        hit_taxid_ok = False
                    if not hit_taxid_ok:
                        rejected_taxid += 1
                        continue
                    q_str = str(hit.get("query", "")).strip()
                    sym = str(hit.get("symbol", "")).strip()
                    btype = str(hit.get("type_of_gene", "") or "").strip()
                    sc = float(hit.get("_score", 0.0) or 0.0)
                    if q_str and (sym or btype):
                        if q_str not in best_for_q or sc > best_for_q[q_str][0]:
                            best_for_q[q_str] = (sc, sym, btype)
                if rejected_taxid:
                    warnings_list.append(
                        f"MyGene.info returned {rejected_taxid} hit(s) whose taxid did not "
                        f"match validated taxon {taxon_id}; those hits were rejected (B-08)."
                    )
                for cid in chunk:
                    if cid in best_for_q:
                        _, sym_v, bt_v = best_for_q[cid]
                        cache_data[f"{tax_key}:{cid}"] = {
                            "symbol": sym_v or None, "type_of_gene": bt_v, "taxid": int(taxon_id),
                        }
                    else:
                        cache_data[f"{tax_key}:{cid}"] = None
            elif not api_ok:
                break

        try:
            cache_file.write_text(json.dumps(cache_data, indent=2), encoding="utf-8")
        except Exception:
            pass

    id_to_symbol: dict[str, str] = {}
    id_to_biotype: dict[str, str] = {}
    mapped_count = 0
    for orig_id in gene_ids:
        cid = clean_map[orig_id]
        entry = cache_data.get(f"{tax_key}:{cid}")
        if isinstance(entry, dict):
            if entry.get("taxid") is not None and int(entry["taxid"]) != int(taxon_id):
                entry = None  # cached hit from another species: never use it
                sym, btype = None, ""
            else:
                sym = entry.get("symbol")
                btype = str(entry.get("type_of_gene") or "").strip()
        else:
            sym = entry
            btype = ""
        if sym and str(sym).strip():
            id_to_symbol[orig_id] = str(sym).strip()
            mapped_count += 1
        else:
            id_to_symbol[orig_id] = orig_id
        id_to_biotype[orig_id] = btype

    rate_pct = round((mapped_count / total) * 100.0, 2) if total else 0.0
    src_desc = f"MyGene.info v3 Official Gene Annotation API (species={tax_key})"
    return id_to_symbol, id_to_biotype, mapped_count, rate_pct, src_desc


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
    levels = [str(x).strip() for x in pd.unique(series.dropna())]
    if len(levels) < 2:
        sys.exit(f"ERROR: Condition column needs at least 2 unique groups (found: {levels}).")

    control = user_control.strip() if user_control else None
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

    case = user_case.strip() if user_case else None
    if not case:
        other_levels = [lvl for lvl in levels if lvl != control]
        case = other_levels[0]

    if case not in levels:
        sys.exit(f"ERROR: Case level '{case}' not found in condition levels: {levels}")
    if case == control:
        sys.exit("ERROR: --case and --control must be different groups.")

    return case, control


def sanitize_design_matrix(df: pd.DataFrame, cols: list[str]) -> tuple[pd.DataFrame, dict[str, str], dict[str, dict[str, str]]]:
    """
    Collision-safe sanitization of both column names and factor level values so spaces,
    hyphens, punctuation, or leading digits never break formulaic / PyDESeq2.
    Returns (clean_df, col_name_map, factor_value_map_by_orig_col).
    """
    clean_df = pd.DataFrame(index=df.index)
    col_map: dict[str, str] = {}
    used_col_names: set[str] = set()
    val_map: dict[str, dict[str, str]] = {}

    for col in cols:
        safe_col = re.sub(r"[^A-Za-z0-9_]+", "_", str(col).strip()).strip("_")
        if not safe_col or not re.match(r"^[A-Za-z]", safe_col):
            safe_col = f"f_{safe_col or 'factor'}"
        base_col = safe_col
        k = 2
        while safe_col in used_col_names:
            safe_col = f"{base_col}_{k}"
            k += 1
        used_col_names.add(safe_col)
        col_map[col] = safe_col

        orig_series = df[col].astype(str).str.strip()
        uniq_orig = list(dict.fromkeys(orig_series.tolist()))
        this_map: dict[str, str] = {}
        used_vals: set[str] = set()
        for u in uniq_orig:
            sv = re.sub(r"[^A-Za-z0-9_]+", "_", u).strip("_")
            if not sv or not re.match(r"^[A-Za-z]", sv):
                sv = f"lvl_{sv or '0'}"
            base_v = sv
            idx_v = 2
            while sv in used_vals:
                sv = f"{base_v}_{idx_v}"
                idx_v += 1
            used_vals.add(sv)
            this_map[u] = sv

        val_map[col] = this_map
        clean_df[safe_col] = orig_series.map(this_map)

    return clean_df, col_map, val_map


def check_batch_confounding(meta_df: pd.DataFrame, condition_col: str, batch_col: str) -> bool:
    """Return True if batch and condition are completely confounded (rank-deficient)."""
    ct = pd.crosstab(meta_df[batch_col].astype(str).str.strip(), meta_df[condition_col].astype(str).str.strip())
    batches_spanning_multiple = (ct > 0).sum(axis=1) >= 2
    return not bool(batches_spanning_multiple.any())


def check_design_full_rank(meta_df: pd.DataFrame, cols: list[str]) -> tuple[bool, int, int]:
    """Verify design matrix with intercept has full column rank before PyDESeq2 fitting."""
    X_parts = [np.ones((len(meta_df), 1), dtype=float)]
    for col in cols:
        dummies = pd.get_dummies(meta_df[col].astype(str), drop_first=True, dtype=float)
        if not dummies.empty:
            X_parts.append(dummies.values)
    X = np.hstack(X_parts)
    rank = int(np.linalg.matrix_rank(X))
    return (rank == X.shape[1]), rank, int(X.shape[1])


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


def is_readable_symbol(sym: str) -> bool:
    """Return True if sym is a human-readable gene symbol (not a bare numeric Entrez ID)."""
    s = str(sym).strip()
    return bool(s) and not bool(re.fullmatch(r"\d+", s))


def select_balanced_plot_labels(df: pd.DataFrame, up_mask: pd.Series, down_mask: pd.Series, per_side: int = 6) -> pd.DataFrame:
    """Select top upregulated and downregulated DEGs with human-readable gene_symbols for plot labeling."""
    up_df = df.loc[up_mask].sort_values("padj")
    down_df = df.loc[down_mask].sort_values("padj")

    up_sym = up_df.loc[up_df["gene_symbol"].apply(is_readable_symbol)].head(per_side)
    down_sym = down_df.loc[down_df["gene_symbol"].apply(is_readable_symbol)].head(per_side)
    return pd.concat([up_sym, down_sym], axis=0)


def repel_plot_labels(
    sx: np.ndarray,
    sy: np.ndarray,
    x_min: float,
    x_span: float,
    y_min: float,
    y_span: float,
    box_w: float = 0.145,
    box_h: float = 0.058,
    iters: int = 200,
) -> tuple[np.ndarray, np.ndarray]:
    """Deterministic 2D bounding-box label repulsion in normalized plot coordinates."""
    nx = (sx - x_min) / x_span
    ny = (sy - y_min) / y_span
    lx = nx.copy()
    ly = ny.copy() + np.where(ny >= 0.5, 0.04, -0.04)

    n_pts = len(nx)
    for _ in range(iters):
        for i in range(n_pts):
            for j in range(i + 1, n_pts):
                dx, dy = lx[i] - lx[j], ly[i] - ly[j]
                if abs(dx) < box_w and abs(dy) < box_h:
                    push_y = (box_h - abs(dy)) * 0.56
                    push_x = (box_w - abs(dx)) * 0.18
                    sign_y = 1.0 if dy >= 0 else -1.0
                    sign_x = 1.0 if dx >= 0 else -1.0
                    if abs(dy) < 1e-6:
                        sign_y = 1.0 if (i % 2 == 0) else -1.0
                    ly[i] += sign_y * push_y
                    ly[j] -= sign_y * push_y
                    lx[i] += sign_x * push_x
                    lx[j] -= sign_x * push_x
        for i in range(n_pts):
            lx[i] += (nx[i] - lx[i]) * 0.045
            ly[i] += (ny[i] - ly[i]) * 0.045
            if abs(lx[i] - nx[i]) < 0.035 and abs(ly[i] - ny[i]) < 0.03:
                ly[i] += 0.028 if ly[i] >= ny[i] else -0.028

    lx = np.clip(lx, -0.05, 1.05)
    ly = np.clip(ly, 0.04, 1.05)
    return x_min + lx * x_span, y_min + ly * y_span


def plot_volcano(
    res_df: pd.DataFrame,
    case: str,
    control: str,
    padj_thresh: float,
    lfc_thresh: float,
    out_png: Path,
    out_svg: Path,
    n_up: int,
    n_down: int,
) -> str:
    """Generate 300 DPI PNG + editable SVG Volcano Plot labeled with human-readable Gene Symbols."""
    plt.rcParams["svg.fonttype"] = "none"
    df = res_df.dropna(subset=["log2FoldChange", "padj"]).copy()
    safe_padj = df["padj"].clip(lower=1e-300)
    df["neg_log10_padj"] = -np.log10(safe_padj)

    up_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] >= lfc_thresh)
    down_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] <= -lfc_thresh)
    ns_mask = ~(up_mask | down_mask)

    fig, ax = plt.subplots(figsize=(8.4, 6.0), dpi=300)
    ax.scatter(
        df.loc[ns_mask, "log2FoldChange"], df.loc[ns_mask, "neg_log10_padj"],
        c="#94a3b8", s=13, alpha=0.42, edgecolors="none", label=f"Not Significant ({int(ns_mask.sum()):,})", zorder=1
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

    x_min, x_max = float(df["log2FoldChange"].min()), float(df["log2FoldChange"].max())
    y_min, y_max = 0.0, float(df["neg_log10_padj"].max())
    x_span = max(x_max - x_min, 1e-6)
    y_span = max(y_max - y_min, 1e-6)
    ax.set_xlim(x_min - 0.13 * x_span, x_max + 0.13 * x_span)
    ax.set_ylim(-0.04 * y_span, y_max * 1.22)

    lbl_df = select_balanced_plot_labels(df, up_mask, down_mask, per_side=6)
    if not lbl_df.empty:
        tx_arr, ty_arr = repel_plot_labels(
            lbl_df["log2FoldChange"].values.astype(float),
            lbl_df["neg_log10_padj"].values.astype(float),
            x_min,
            x_span,
            y_min,
            y_span,
        )
        for idx_pt, (_, row) in enumerate(lbl_df.iterrows()):
            is_up = float(row["log2FoldChange"]) > 0
            ax.annotate(
                str(row["gene_symbol"]),
                xy=(row["log2FoldChange"], row["neg_log10_padj"]),
                xytext=(tx_arr[idx_pt], ty_arr[idx_pt]),
                fontsize=7.8,
                fontweight="bold",
                color="#991b1b" if is_up else "#1e3a8a",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#cbd5e1", lw=0.6, alpha=0.88),
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.75, shrinkA=0, shrinkB=4),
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
    ax.legend(frameon=True, fontsize=8.3, loc="upper center", ncol=3)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.3A: Volcano plot of differential gene expression ({case} vs {control}) computed via PyDESeq2. "
        f"Significant thresholds: Benjamini-Hochberg adjusted p < {padj_thresh} and |log2FoldChange| >= {lfc_thresh}. "
        f"Red points denote upregulated genes (n = {n_up:,}); blue points denote downregulated genes (n = {n_down:,}), "
        f"annotated with top official Gene Symbols."
    )


def plot_ma(
    res_df: pd.DataFrame,
    case: str,
    control: str,
    padj_thresh: float,
    lfc_thresh: float,
    out_png: Path,
    out_svg: Path,
    n_up: int,
    n_down: int,
) -> str:
    """Generate 300 DPI PNG + editable SVG MA Plot labeled with human-readable Gene Symbols."""
    plt.rcParams["svg.fonttype"] = "none"
    df = res_df.dropna(subset=["baseMean", "log2FoldChange", "padj"]).copy()
    df["log10_mean"] = np.log10(df["baseMean"].clip(lower=0) + 1.0)

    up_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] >= lfc_thresh)
    down_mask = (df["padj"] < padj_thresh) & (df["log2FoldChange"] <= -lfc_thresh)
    ns_mask = ~(up_mask | down_mask)

    fig, ax = plt.subplots(figsize=(8.2, 5.5), dpi=300)
    ax.scatter(
        df.loc[ns_mask, "log10_mean"], df.loc[ns_mask, "log2FoldChange"],
        c="#94a3b8", s=12, alpha=0.40, edgecolors="none", label=f"Not Significant ({int(ns_mask.sum()):,})", zorder=1
    )
    ax.scatter(
        df.loc[down_mask, "log10_mean"], df.loc[down_mask, "log2FoldChange"],
        c="#2563eb", s=18, alpha=0.80, edgecolors="none", label=f"Downregulated ({n_down:,})", zorder=2
    )
    ax.scatter(
        df.loc[up_mask, "log10_mean"], df.loc[up_mask, "log2FoldChange"],
        c="#dc2626", s=18, alpha=0.80, edgecolors="none", label=f"Upregulated ({n_up:,})", zorder=2
    )
    ax.axhline(0, color="#0f172a", linestyle="-", linewidth=1.0, zorder=3)
    ax.axhline(lfc_thresh, color="#475569", linestyle="--", linewidth=0.85, zorder=3)
    ax.axhline(-lfc_thresh, color="#475569", linestyle="--", linewidth=0.85, zorder=3)

    x_min, x_max = float(df["log10_mean"].min()), float(df["log10_mean"].max())
    y_min, y_max = float(df["log2FoldChange"].min()), float(df["log2FoldChange"].max())
    x_span = max(x_max - x_min, 1e-6)
    y_span = max(y_max - y_min, 1e-6)
    ax.set_xlim(max(0.0, x_min - 0.08 * x_span), x_max + 0.14 * x_span)
    ax.set_ylim(y_min - 0.14 * y_span, y_max + 0.14 * y_span)

    lbl_df = select_balanced_plot_labels(df, up_mask, down_mask, per_side=5)
    if not lbl_df.empty:
        tx_arr, ty_arr = repel_plot_labels(
            lbl_df["log10_mean"].values.astype(float),
            lbl_df["log2FoldChange"].values.astype(float),
            x_min,
            x_span,
            y_min,
            y_span,
            box_w=0.15,
            box_h=0.06,
        )
        for idx_pt, (_, row) in enumerate(lbl_df.iterrows()):
            is_up = float(row["log2FoldChange"]) > 0
            ax.annotate(
                str(row["gene_symbol"]),
                xy=(row["log10_mean"], row["log2FoldChange"]),
                xytext=(tx_arr[idx_pt], ty_arr[idx_pt]),
                fontsize=7.6,
                fontweight="bold",
                color="#991b1b" if is_up else "#1e3a8a",
                ha="center",
                va="center",
                bbox=dict(boxstyle="round,pad=0.18", facecolor="white", edgecolor="#cbd5e1", lw=0.6, alpha=0.88),
                arrowprops=dict(arrowstyle="-", color="#64748b", lw=0.75, shrinkA=0, shrinkB=4),
                zorder=5,
            )

    contrast_lbl = f"{case} vs {control}"
    if len(contrast_lbl) > 42:
        ylabel_txt = r"$\log_2$ Fold Change" + f"\n({contrast_lbl})"
    else:
        ylabel_txt = r"$\log_2$ Fold Change (" + f"{contrast_lbl})"
    ax.set_xlabel(r"$\log_{10}(\mathrm{baseMean} + 1)$", fontsize=10.5, fontweight="bold")
    ax.set_ylabel(ylabel_txt, fontsize=10.0, fontweight="bold")
    ax.set_title(f"MA Plot: {case} vs {control}", fontsize=11.5, fontweight="bold", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(frameon=True, fontsize=8.5, loc="upper right")
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.3B: MA plot showing log2 fold change versus log10(baseMean + 1) across "
        f"{len(df):,} tested genes ({case} vs {control}). Red = upregulated DEGs (n = {n_up:,}), "
        f"blue = downregulated DEGs (n = {n_down:,}) at padj < {padj_thresh} and |log2FC| >= {lfc_thresh}, "
        f"annotated with top official Gene Symbols."
    )


def format_top_deg_records(sub_df: pd.DataFrame, k: int = 5) -> list[dict]:
    records = []
    for gid, row in sub_df.head(k).iterrows():
        rec = {
            "gene_id": str(gid),
            "gene_symbol": str(row["gene_symbol"]),
            "log2FoldChange": round(float(row["log2FoldChange"]), 4),
            "padj": float(f"{float(row['padj']):.4e}"),
            "baseMean": round(float(row["baseMean"]), 2),
        }
        if "log2FoldChange_raw" in row and pd.notna(row["log2FoldChange_raw"]):
            rec["log2FoldChange_raw"] = round(float(row["log2FoldChange_raw"]), 4)
        if "log2FoldChange_shrunk" in row and pd.notna(row["log2FoldChange_shrunk"]):
            rec["log2FoldChange_shrunk"] = round(float(row["log2FoldChange_shrunk"]), 4)
        records.append(rec)
    return records


def write_step1_3_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_3_metrics.json."""
    des = metrics["design"]
    thr = metrics["thresholds"]
    ds = metrics["deg_stats"]
    lfc_info = metrics.get("lfc_shrinkage") or {}

    batch_clause = (
        f" while controlling for paired/blocking variation across `{des['batch_levels_count']}` `{des['batch_column']}` levels"
        if des["batch_column"]
        else " under a single-factor generalized linear model"
    )
    shrink_clause = (
        " Effect sizes were stabilized via **apeGLM** LFC shrinkage (`PyDESeq2` `lfc_shrink`; Zhu et al., *Bioinformatics*, 2019), retaining both `log2FoldChange_raw` and `log2FoldChange_shrunk` while keeping Wald `pvalue`/`padj` unchanged."
        if lfc_info.get("applied")
        else f" Unshrunk MLE log2 fold changes were retained (`{lfc_info.get('status', 'unshrunk')}`)."
    )

    up_bullets = "\n".join(
        f"  - **`{r['gene_symbol']}`** (GeneID `{r['gene_id']}`): `log2FC = +{r['log2FoldChange']}`, `padj = {r['padj']:.2e}`, `baseMean = {r['baseMean']}`"
        for r in ds["top_5_upregulated"]
    ) or "  - None met significance threshold."

    down_bullets = "\n".join(
        f"  - **`{r['gene_symbol']}`** (GeneID `{r['gene_id']}`): `log2FC = {r['log2FoldChange']}`, `padj = {r['padj']:.2e}`, `baseMean = {r['baseMean']}`"
        for r in ds["top_5_downregulated"]
    ) or "  - None met significance threshold."

    warn_txt = "None (`0` warnings)." if not metrics["warnings"] else "; ".join(metrics["warnings"])

    md = f"""# Step 1.3: Differential Gene Expression Analysis (`PyDESeq2`)

## Scientific Rationale & Method
Differential gene expression for **`{des['contrast']}`** (`n = {des['case_samples']}` case vs. `n = {des['control_samples']}` reference samples; `{des['total_samples_in_model']}` total modeled samples) was estimated using **`PyDESeq2`** Negative Binomial Generalized Linear Modeling (`{des['formula']}`){batch_clause} with median-of-ratios size-factor normalization, Empirical Bayes dispersion shrinkage, Cook's distance outlier refitting/filtering, independent expression filtering, and two-sided Wald hypothesis testing with Benjamini-Hochberg False Discovery Rate (BH-FDR) control (`padj < {thr['padj_cutoff']}`, `|log2FoldChange| >= {thr['abs_log2fc_cutoff']}`; Love et al., *Genome Biology*, 2014; Muzellec et al., *Bioinformatics*, 2023).{shrink_clause} Input **`{ds['detected_gene_id_format']}`** identifiers were deterministically mapped to official species Gene Symbols via `{ds['symbol_mapping_source']}` without synthetic fallback names.

## Key Deterministic Findings
- **Global Differential Expression Burden:** Out of **`{ds['total_genes_tested']:,}`** tested genes (`{ds['genes_with_valid_padj']:,}` passing independent/Cook's filtering; `{ds['genes_na_padj_filtered']:,}` filtered as `NA` `padj`), **`{ds['total_significant_degs']:,}`** genes reached statistical and biological significance: **`{ds['upregulated_genes']:,}`** upregulated and **`{ds['downregulated_genes']:,}`** downregulated (median significant `|log2FC| = {ds['median_abs_log2fc_significant']}`; range `{ds['min_down_log2fc']}` to `+{ds['max_up_log2fc']}`).
- **Top 5 Upregulated Genes (`{des['case_level']}` vs. `{des['control_level']}`):**
{up_bullets}
- **Top 5 Downregulated Genes (`{des['case_level']}` vs. `{des['control_level']}`):**
{down_bullets}

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | Warnings: {warn_txt}
- **Gene Symbol Annotation Transparency:** **`{ds['genes_mapped_to_official_symbol']:,}`** of `{ds['total_genes_tested']:,}` genes (**`{ds['symbol_mapping_rate_percent']}%`**) mapped to official HGNC/species Gene Symbols (Taxonomy ID: `{ds['taxon_id_used']}`); the remaining `{ds['genes_unmapped_retained_original_id']:,}` uncharacterized/non-coding loci retained their exact original identifiers with zero fabrication.
"""
    out_path.write_text(md, encoding="utf-8")


def main() -> int:
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Stage 1.3: Peer-Reviewed Differential Expression Analysis (PyDESeq2) with Official Symbol Mapping",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--counts", default=None, help="Cleaned counts CSV (default: <run_dir>/tables/step1_1_cleaned_counts.csv)")
    parser.add_argument("--metadata", default=None, help="Aligned metadata CSV (default: <run_dir>/tables/step1_1_aligned_metadata.csv)")
    parser.add_argument("--condition-col", default=None, help="Primary biological condition column (auto-detected if omitted)")
    parser.add_argument("--case", default=None, help="Case/treatment level (auto-detected if omitted)")
    parser.add_argument("--control", default=None, help="Reference/control level (auto-detected if omitted)")
    parser.add_argument("--batch-col", default=None, help="Optional paired donor/batch covariate column (e.g., patient_id, cell_line)")
    parser.add_argument("--paired-col", default=None, help="Optional paired donor/patient column (placed before condition in design formula)")
    parser.add_argument("--covariate-cols", default=None, help="Comma-separated additional adjustment covariate columns")
    parser.add_argument("--drop-unpaired", action="store_true", help="Drop singleton donors lacking paired conditions when --paired-col/--batch-col is set")
    parser.add_argument("--no-lfc-shrink", action="store_true", help="Disable apeGLM LFC shrinkage and retain raw MLE log2FoldChange")
    parser.add_argument("--taxon-id", type=int, default=None, help="NCBI Taxonomy ID for Gene Symbol lookup (from Step 0.0/Ensembl prefix if omitted; REQUIRED if species cannot be validated -- never defaults to human or species=all)")
    parser.add_argument("--padj", type=float, default=0.05, help="BH-adjusted p-value threshold (default: 0.05)")
    parser.add_argument("--lfc", type=float, default=1.0, help="Absolute log2FoldChange threshold (default: 1.0)")
    parser.add_argument("--n-cpus", default="auto", help="CPU cores for PyDESeq2: 'auto' (min(4, os.cpu_count()) on Windows) or integer (default: auto)")
    parser.add_argument("--allow-non-integer-counts", action="store_true", help="Explicit override: round fractional estimated counts instead of failing; outputs stamped NON-PUBLICATION (DESeq2 assumes raw integer counts)")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    cache_dir = run_dir / "cache"
    for d in (tables_dir, figures_dir, metrics_dir, cache_dir):
        d.mkdir(parents=True, exist_ok=True)

    counts_path = Path(args.counts) if args.counts else (tables_dir / "step1_1_cleaned_counts.csv")
    meta_path = Path(args.metadata) if args.metadata else (tables_dir / "step1_1_aligned_metadata.csv")
    if not counts_path.exists():
        sys.exit(f"ERROR: Cleaned counts file not found: {counts_path}")
    if not meta_path.exists():
        sys.exit(f"ERROR: Aligned metadata file not found: {meta_path}")

    warnings_list: list[str] = []
    fallbacks_used: list[str] = []

    # 1. Load & align counts (samples x genes) and metadata
    counts_raw = pd.read_csv(counts_path, index_col=0)
    counts_raw.index = counts_raw.index.astype(str).str.strip()
    meta_raw = pd.read_csv(meta_path)
    sample_col = meta_raw.columns[0]
    meta_raw[sample_col] = meta_raw[sample_col].astype(str).str.strip()
    counts_raw.columns = [str(c).strip() for c in counts_raw.columns]

    common_samples = [s for s in meta_raw[sample_col] if s in counts_raw.columns]
    if len(common_samples) < 4:
        warnings_list.append(f"Small total sample size ({len(common_samples)} samples); dispersion estimates may have higher variance.")

    # Fail-closed raw-count validation (B-01), repeated here so bypassing
    # Step 1.1 with a direct --counts FPKM/TPM table cannot reach PyDESeq2.
    try:
        counts_validated, data_integrity = validate_raw_count_matrix(
            counts_raw[common_samples],
            allow_non_integer=args.allow_non_integer_counts,
            context="count matrix (Step 1.3 differential expression)",
        )
    except CountValidationError as exc:
        write_failure_metrics(
            run_dir,
            step_key="step1_3",
            step_name="1.3_differential_expression_pydeseq2",
            error_message=str(exc),
            started_at_utc=started_at_utc,
            elapsed_seconds=time.monotonic() - t0,
            cli_args=vars(args),
            extra={"data_integrity": exc.stats},
        )
        sys.exit(f"ERROR: {exc}")
    counts_mat = counts_validated.T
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
    # Provenance: counts already rounded by a Step 1.1 override are integers
    # here and undetectable, so inherit its non-publication stamp.
    step1_1_metrics_path = metrics_dir / "step1_1_metrics.json"
    if step1_1_metrics_path.exists():
        try:
            upstream_di = json.loads(
                step1_1_metrics_path.read_text(encoding="utf-8")
            ).get("data_integrity", {})
        except Exception:
            upstream_di = {}
        if upstream_di.get("non_publication"):
            data_integrity["non_publication"] = True
            data_integrity["inherited_non_publication_from_step1_1"] = True
            warnings_list.append(
                "NON_PUBLICATION: Step 1.1 used --allow-non-integer-counts; "
                "stamp inherited -- do not publish these results."
            )
    meta_df = meta_raw.set_index(sample_col).loc[common_samples].copy()

    # B-08: validate species identity up front (before the DE fit). Unknown
    # or conflicting taxon fails here instead of annotating loci with
    # another species' symbols via MyGene species="all".
    try:
        taxon_used = resolve_taxon_id(run_dir, args.taxon_id, list(counts_raw.index))
        if taxon_used is None:
            raise ValueError(
                "Species/taxon could not be validated from --taxon-id, Step 0.0 "
                "metrics, or Ensembl ID prefixes; pass --taxon-id explicitly. "
                "Refusing to default to human (9606) or MyGene species='all'."
            )
    except ValueError as exc:
        write_failure_metrics(
            run_dir,
            step_key="step1_3",
            step_name="1.3_differential_expression_pydeseq2",
            error_message=str(exc),
            started_at_utc=started_at_utc,
            elapsed_seconds=time.monotonic() - t0,
            cli_args=vars(args),
            extra={"species_validation": {"status": "FAILED", "reason": str(exc)}},
        )
        sys.exit(f"ERROR: {exc}")

    # 2. Resolve condition, contrast, pairing, and adjustment covariates
    cond_col = auto_detect_condition_col(meta_df.reset_index(), sample_col, args.condition_col)
    case_orig, ctrl_orig = auto_detect_contrast(meta_df[cond_col], args.case, args.control)

    requested_covs: list[str] = []
    primary_pair_col = args.paired_col or args.batch_col
    if primary_pair_col:
        requested_covs.append(primary_pair_col)
    if args.batch_col and args.batch_col not in requested_covs:
        requested_covs.append(args.batch_col)
    if args.covariate_cols:
        for c in [x.strip() for x in args.covariate_cols.split(",") if x.strip()]:
            if c not in requested_covs:
                requested_covs.append(c)

    # Pre-flight pairing / blocking audit on primary paired/batch column
    pairing_audit: dict = {
        "paired_column": None,
        "paired_donors": 0,
        "paired_or_blocking_groups": 0,
        "blocking_levels": 0,
        "singleton_donors": 0,
        "dropped_unpaired_samples": 0,
    }
    if primary_pair_col and primary_pair_col in meta_df.columns and primary_pair_col != cond_col:
        pair_series = meta_df[primary_pair_col].astype(str).str.strip()
        cond_series = meta_df[cond_col].astype(str).str.strip()
        ct_pair = pd.crosstab(pair_series, cond_series)
        paired_levels = set(ct_pair.index[(ct_pair > 0).sum(axis=1) >= 2].tolist())
        singleton_levels = set(ct_pair.index[(ct_pair > 0).sum(axis=1) < 2].tolist())
        pairing_audit["paired_column"] = primary_pair_col
        pairing_audit["paired_donors"] = len(paired_levels)
        pairing_audit["paired_or_blocking_groups"] = len(paired_levels)
        pairing_audit["blocking_levels"] = len(paired_levels) + len(singleton_levels)
        pairing_audit["singleton_donors"] = len(singleton_levels)

        if singleton_levels:
            if args.drop_unpaired:
                keep_idx = meta_df.index[pair_series.isin(paired_levels)]
                sub_meta = meta_df.loc[keep_idx]
                sub_n_case = int((sub_meta[cond_col].astype(str).str.strip() == case_orig).sum())
                sub_n_ctrl = int((sub_meta[cond_col].astype(str).str.strip() == ctrl_orig).sum())
                if sub_n_case >= 2 and sub_n_ctrl >= 2:
                    dropped_cnt = len(meta_df) - len(sub_meta)
                    meta_df = sub_meta.copy()
                    counts_mat = counts_mat.loc[meta_df.index].copy()
                    common_samples = list(meta_df.index)
                    pairing_audit["dropped_unpaired_samples"] = dropped_cnt
                    warnings_list.append(
                        f"Dropped {dropped_cnt} sample(s) from {len(singleton_levels)} singleton donor(s) in '{primary_pair_col}' (--drop-unpaired)."
                    )
                else:
                    warnings_list.append(
                        f"--drop-unpaired skipped because remaining replicates ({sub_n_case} vs {sub_n_ctrl}) would be < 2."
                    )
            else:
                warnings_list.append(
                    f"Paired column '{primary_pair_col}' has {len(paired_levels)} paired donor(s) and "
                    f"{len(singleton_levels)} singleton donor(s) (pass --drop-unpaired to restrict to paired donors)."
                )

    valid_adj_cols: list[str] = []
    for cov in requested_covs:
        if cov not in meta_df.columns:
            warnings_list.append(f"Requested covariate '{cov}' not found in metadata; skipping.")
            continue
        if cov == cond_col:
            warnings_list.append(f"Covariate '{cov}' is identical to --condition-col; skipping.")
            continue
        if meta_df[cov].nunique(dropna=True) < 2:
            warnings_list.append(f"Covariate '{cov}' has < 2 unique levels; skipping.")
            continue
        if check_batch_confounding(meta_df, cond_col, cov):
            warnings_list.append(f"Covariate '{cov}' is confounded with '{cond_col}'; skipping to prevent rank deficiency.")
            fallbacks_used.append(f"dropped_confounded_covariate_{cov}")
            continue
        # Verify incremental rank with existing design columns + condition
        candidate_cols = valid_adj_cols + [cov, cond_col]
        is_full, _, _ = check_design_full_rank(meta_df, candidate_cols)
        if not is_full:
            warnings_list.append(f"Covariate '{cov}' causes rank deficiency in design matrix; skipping.")
            fallbacks_used.append(f"dropped_rank_deficient_covariate_{cov}")
            continue
        valid_adj_cols.append(cov)

    # PyDESeq2 best practice: adjustment covariates placed BEFORE variable of interest
    design_cols = valid_adj_cols + [cond_col]
    used_batch_col = valid_adj_cols[0] if valid_adj_cols else None
    batch_levels_count = int(meta_df[used_batch_col].nunique(dropna=True)) if used_batch_col else 0

    meta_clean, col_map, factor_map = sanitize_design_matrix(meta_df, design_cols)
    cond_col_safe = col_map[cond_col]
    safe_design_cols = [col_map[c] for c in design_cols]
    case_clean = factor_map[cond_col][case_orig]
    ctrl_clean = factor_map[cond_col][ctrl_orig]

    # Pin control level as Categorical reference so formulaic/lfc_shrink treats case vs control cleanly
    cond_levels_ordered = [ctrl_clean] + [v for v in dict.fromkeys(meta_clean[cond_col_safe].tolist()) if v != ctrl_clean]
    meta_clean[cond_col_safe] = pd.Categorical(meta_clean[cond_col_safe], categories=cond_levels_ordered)

    n_case = int((meta_clean[cond_col_safe] == case_clean).sum())
    n_ctrl = int((meta_clean[cond_col_safe] == ctrl_clean).sum())
    if n_case < 2 or n_ctrl < 2:
        sys.exit(
            f"ERROR: DESeq2 requires >= 2 biological replicates per group "
            f"(found {case_orig}: {n_case}, {ctrl_orig}: {n_ctrl})."
        )

    # 3. Resolve CPU count & fit PyDESeq2 model (with automatic unadjusted fallback if design still fails rank/fitting)
    raw_cpus = str(args.n_cpus).strip().lower()
    if raw_cpus == "auto":
        n_cpus_used = min(4, os.cpu_count() or 1)
    else:
        try:
            n_cpus_used = max(1, int(raw_cpus))
        except ValueError:
            sys.exit(f"ERROR: Invalid --n-cpus value '{args.n_cpus}'. Use 'auto' or a positive integer.")

    display_formula = "~ " + " + ".join(design_cols)
    internal_formula = "~ " + " + ".join(safe_design_cols)
    dds_sig = inspect.signature(DeseqDataSet.__init__).parameters
    ds_sig = inspect.signature(DeseqStats.__init__).parameters
    inference_obj = DefaultInference(n_cpus=n_cpus_used) if DefaultInference is not None else None

    def _make_dds(m_df: pd.DataFrame, d_cols_safe: list[str], f_str: str) -> DeseqDataSet:
        kw = {
            "counts": counts_mat,
            "metadata": m_df[d_cols_safe],
            "refit_cooks": True,
        }
        if inference_obj is not None and "inference" in dds_sig:
            kw["inference"] = inference_obj
        else:
            kw["n_cpus"] = n_cpus_used
        if "design" in dds_sig:
            kw["design"] = f_str
        else:
            kw["design_factors"] = d_cols_safe
        return DeseqDataSet(**kw)

    print(
        f"[Step 1.3] Fitting PyDESeq2 model ({display_formula}) on {len(common_samples)} samples x "
        f"{counts_mat.shape[1]:,} genes (n_cpus={n_cpus_used})..."
    )
    t_fit_start = time.monotonic()
    try:
        dds = _make_dds(meta_clean, safe_design_cols, internal_formula)
        dds.deseq2()
    except Exception as exc:
        if len(design_cols) > 1:
            warnings_list.append(f"Adjusted design '{display_formula}' failed ({exc}); falling back to unadjusted '~ {cond_col}'.")
            fallbacks_used.append("unadjusted_design_fallback")
            design_cols = [cond_col]
            used_batch_col = None
            batch_levels_count = 0
            display_formula = f"~ {cond_col}"
            internal_formula = f"~ {cond_col_safe}"
            dds = _make_dds(meta_clean, [cond_col_safe], internal_formula)
            dds.deseq2()
        else:
            raise

    # 4. Run Wald test + apeGLM LFC shrinkage (Zhu et al., 2019)
    print(f"[Step 1.3] Running Wald test: {case_orig} vs {ctrl_orig} (reference)...")
    ds_kw = {
        "contrast": [cond_col_safe, case_clean, ctrl_clean],
        "alpha": args.padj,
        "cooks_filter": True,
        "independent_filter": True,
    }
    if inference_obj is not None and "inference" in ds_sig:
        ds_kw["inference"] = inference_obj
    else:
        ds_kw["n_cpus"] = n_cpus_used
    stat_res = DeseqStats(dds, **ds_kw)
    stat_res.summary()
    fit_seconds = round(time.monotonic() - t_fit_start, 4)
    raw_df = stat_res.results_df.copy()
    raw_lfc_series = raw_df["log2FoldChange"].copy()

    lfc_shrinkage_info = {
        "method": "apeglm (Zhu et al., Bioinformatics 2019)",
        "requested": not args.no_lfc_shrink,
        "applied": False,
        "coeff_used": None,
        "status": "disabled_by_flag" if args.no_lfc_shrink else "pending",
    }
    shrinkage_diagnostics: dict = {
        "pct_genes_inflated_after_shrink": 0.0,
        "max_positive_delta": 0.0,
        "median_abs_shrink_ratio": None,
        "inflated_top_genes": [],
    }
    shrink_seconds = 0.0

    if not args.no_lfc_shrink:
        target_coeff = f"{cond_col_safe}[T.{case_clean}]"
        avail_coeffs = list(getattr(getattr(stat_res, "LFC", None), "columns", []))
        coeff_arg = target_coeff if target_coeff in avail_coeffs else None
        t_shrink_start = time.monotonic()
        try:
            stat_res.lfc_shrink(coeff=coeff_arg)
            shrink_seconds = round(time.monotonic() - t_shrink_start, 4)
            shrunk_df = stat_res.results_df.copy()
            shrunk_lfc_series = shrunk_df["log2FoldChange"].copy()
            lfc_shrinkage_info["applied"] = True
            lfc_shrinkage_info["coeff_used"] = coeff_arg or target_coeff
            lfc_shrinkage_info["status"] = "applied"
            res_df = raw_df.copy()
            res_df["log2FoldChange_raw"] = raw_lfc_series
            res_df["log2FoldChange_shrunk"] = shrunk_lfc_series
            res_df["log2FoldChange"] = shrunk_lfc_series

            # BIO-V2-03: Shrinkage sanity diagnostic
            valid_cmp = (
                raw_lfc_series.notna()
                & shrunk_lfc_series.notna()
                & np.isfinite(raw_lfc_series.values)
                & np.isfinite(shrunk_lfc_series.values)
                & (raw_lfc_series.abs() > 1e-6)
            )
            if bool(valid_cmp.any()):
                abs_raw = raw_lfc_series.loc[valid_cmp].abs()
                abs_sh = shrunk_lfc_series.loc[valid_cmp].abs()
                delta = abs_sh - abs_raw
                pct_infl = round(float((delta > 1e-6).mean() * 100.0), 2)
                max_pos_d = round(float(delta.max()), 4)
                med_ratio = round(float((abs_sh / abs_raw).median()), 4)
                top_infl_idx = delta[delta > 0].sort_values(ascending=False).head(5).index
                top_infl = [
                    {
                        "gene_id": str(gid),
                        "lfc_raw": round(float(raw_lfc_series.loc[gid]), 4),
                        "lfc_shrunk": round(float(shrunk_lfc_series.loc[gid]), 4),
                        "delta_abs": round(float(delta.loc[gid]), 4),
                    }
                    for gid in top_infl_idx
                ]
                shrinkage_diagnostics = {
                    "pct_genes_inflated_after_shrink": pct_infl,
                    "max_positive_delta": max_pos_d,
                    "median_abs_shrink_ratio": med_ratio,
                    "inflated_top_genes": top_infl,
                }
                if max_pos_d > 0.25:
                    warnings_list.append(
                        f"Multi-factor MAP shrinkage diagnostic: max |LFC| upward shift = +{max_pos_d:.3f} "
                        f"({pct_infl:.2f}% genes shifted upward). Multi-factor MAP shrinkage can slightly shift "
                        "LFC upward on sparse genes when unpenalized nuisance covariates re-optimize."
                    )
        except Exception as exc:
            shrink_seconds = round(time.monotonic() - t_shrink_start, 4)
            warnings_list.append(f"apeGLM lfc_shrink failed ({exc}); retaining raw MLE log2FoldChange.")
            fallbacks_used.append("raw_lfc_fallback_shrink_error")
            lfc_shrinkage_info["status"] = f"fallback_raw ({exc})"
            res_df = raw_df.copy()
            res_df["log2FoldChange_raw"] = raw_lfc_series
            res_df["log2FoldChange_shrunk"] = np.nan
    else:
        res_df = raw_df.copy()
        res_df["log2FoldChange_raw"] = raw_lfc_series
        res_df["log2FoldChange_shrunk"] = np.nan

    lfc_shrinkage_info["shrinkage_diagnostics"] = shrinkage_diagnostics

    res_df.index = res_df.index.astype(str).str.strip()
    res_df.index.name = "gene_id"

    # 5. Deterministic Gene ID -> Official Gene Symbol & Biotype Mapping
    all_gene_ids = list(res_df.index)
    id_format = detect_gene_id_format(all_gene_ids)
    try:
        id_to_sym, id_to_biotype, mapped_sym_count, sym_rate_pct, sym_source = map_ids_to_gene_symbols(
            all_gene_ids, id_format, taxon_used, cache_dir, warnings_list
        )
    except ValueError as exc:
        write_failure_metrics(
            run_dir,
            step_key="step1_3",
            step_name="1.3_differential_expression_pydeseq2",
            error_message=str(exc),
            started_at_utc=started_at_utc,
            elapsed_seconds=time.monotonic() - t0,
            cli_args=vars(args),
            extra={"species_validation": {"status": "FAILED", "reason": str(exc)}},
        )
        sys.exit(f"ERROR: {exc}")
    res_df.insert(0, "gene_symbol", [id_to_sym.get(g, g) for g in all_gene_ids])
    res_df.insert(1, "gene_biotype", [id_to_biotype.get(g, "") for g in all_gene_ids])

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
    n_valid_padj = n_tested - n_na_padj
    n_up = int(up_mask.sum())
    n_down = int(down_mask.sum())
    n_sig = int(len(sig_df))

    # 6. Export tables to <run_dir>/tables/
    all_genes_path = tables_dir / "step1_3_deseq2_all_genes.csv"
    sig_degs_path = tables_dir / "step1_3_significant_degs.csv"
    res_df.to_csv(all_genes_path)
    sig_df.to_csv(sig_degs_path)

    # 7. Generate 300 DPI PNG + editable SVG Volcano & MA Plots in <run_dir>/figures/
    volcano_name = "step1_3_volcano_plot.png"
    volcano_svg = "step1_3_volcano_plot.svg"
    ma_name = "step1_3_ma_plot.png"
    ma_svg = "step1_3_ma_plot.svg"
    cap_volcano = plot_volcano(
        res_df, case_orig, ctrl_orig, args.padj, args.lfc,
        figures_dir / volcano_name, figures_dir / volcano_svg, n_up, n_down
    )
    cap_ma = plot_ma(
        res_df, case_orig, ctrl_orig, args.padj, args.lfc,
        figures_dir / ma_name, figures_dir / ma_svg, n_up, n_down
    )
    merge_captions(figures_dir, {volcano_name: cap_volcano, ma_name: cap_ma})

    # Rich structured top-5 up & down DEGs
    top_up = format_top_deg_records(res_df.loc[up_mask], k=5)
    top_down = format_top_deg_records(res_df.loc[down_mask], k=5)

    med_abs_lfc = round(float(sig_df["log2FoldChange"].abs().median()), 4) if n_sig > 0 else 0.0
    max_up_lfc = round(float(res_df.loc[up_mask, "log2FoldChange"].max()), 4) if n_up > 0 else 0.0
    min_down_lfc = round(float(res_df.loc[down_mask, "log2FoldChange"].min()), 4) if n_down > 0 else 0.0

    qc_status = "PASS" if n_sig > 0 else "WARN"
    if data_integrity.get("non_publication"):
        qc_status = "WARN"
    if n_sig == 0:
        # B-16 judgement call: a valid model with zero DEGs is a legitimate
        # biological result, but for THIS pipeline it is a progression
        # FAIL -- Steps 1.4/1.5/2.x have no input. Exit 1 (metrics and the
        # full results table are written first) so set -e orchestration
        # stops instead of failing obscurely downstream; relax
        # --padj/--lfc explicitly to continue.
        qc_status = "FAIL"
        warnings_list.append(
            f"FAIL: No significant DEGs found at padj < {args.padj} and "
            f"|log2FC| >= {args.lfc}. The model itself is valid; the "
            "pipeline cannot progress to target prioritization on zero "
            "DEGs. Relax thresholds explicitly if this contrast is "
            "expected to be weak."
        )

    # 8. Export deterministic metrics.json & manuscript-ready step1_3_summary.md
    metrics = {
        "step": "1.3_differential_expression_pydeseq2",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 03_differential_expression.py. Do not manually edit.",
        "scientific_methods": {
            "statistical_model": "Negative Binomial GLM with Empirical Bayes dispersion shrinkage (PyDESeq2)",
            "hypothesis_test": "Two-sided Wald test with Benjamini-Hochberg FDR correction",
            "lfc_shrinkage": lfc_shrinkage_info["method"],
            "outlier_and_filtering": "Cook's distance outlier refitting/filtering + independent filtering enabled",
            "gene_symbol_annotation": sym_source,
            "references": "Love et al., Genome Biology (2014); Zhu et al., Bioinformatics (2019); Muzellec et al., Bioinformatics (2023)",
        },
        "design": {
            "formula": display_formula,
            "condition_column": cond_col,
            "batch_column": used_batch_col,
            "adjustment_covariates": valid_adj_cols,
            "batch_levels_count": batch_levels_count,
            "contrast": f"{case_orig} vs {ctrl_orig}",
            "case_level": case_orig,
            "control_level": ctrl_orig,
            "case_samples": n_case,
            "control_samples": n_ctrl,
            "total_samples_in_model": len(common_samples),
        },
        "pairing_audit": pairing_audit,
        "data_integrity": data_integrity,
        "lfc_shrinkage": lfc_shrinkage_info,
        "shrinkage_diagnostics": shrinkage_diagnostics,
        "thresholds": {
            "padj_cutoff": args.padj,
            "abs_log2fc_cutoff": args.lfc,
        },
        "deg_stats": {
            "detected_gene_id_format": id_format,
            "taxon_id_used": taxon_used,
            "species_validation": {"status": "PASS", "taxon_id": taxon_used, "mygene_species_scope": str(taxon_used)},
            "symbol_mapping_source": sym_source,
            "genes_mapped_to_official_symbol": mapped_sym_count,
            "genes_unmapped_retained_original_id": n_tested - mapped_sym_count,
            "symbol_mapping_rate_percent": sym_rate_pct,
            "total_genes_tested": n_tested,
            "genes_with_valid_padj": n_valid_padj,
            "genes_na_padj_filtered": n_na_padj,
            "cooks_refit_enabled": True,
            "independent_filtering_enabled": True,
            "total_significant_degs": n_sig,
            "upregulated_genes": n_up,
            "downregulated_genes": n_down,
            "median_abs_log2fc_significant": med_abs_lfc,
            "max_up_log2fc": max_up_lfc,
            "min_down_log2fc": min_down_lfc,
            "top_5_upregulated": top_up,
            "top_5_downregulated": top_down,
        },
        "outputs": {
            "all_genes_table": str(all_genes_path),
            "significant_degs_table": str(sig_degs_path),
            "tables": [str(sig_degs_path), str(all_genes_path)],
            "figures": [volcano_name, ma_name],
            "figure_captions": {volcano_name: cap_volcano, ma_name: cap_ma},
            "svg_figures": [volcano_svg, ma_svg],
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("1.3", metrics, run_dir, figure_captions={volcano_name: cap_volcano, ma_name: cap_ma})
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
    metrics["execution_telemetry"]["n_cpus_used"] = n_cpus_used
    metrics["execution_telemetry"]["fit_seconds"] = fit_seconds
    metrics["execution_telemetry"]["shrink_seconds"] = shrink_seconds

    metrics_path = metrics_dir / "step1_3_metrics.json"
    summary_path = metrics_dir / "step1_3_summary.md"
    write_json_atomic(metrics_path, metrics)
    write_step1_3_summary(metrics, summary_path)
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
        "step1_3",
        step_status,
        config_hash=metrics["execution_telemetry"]["config_hash"],
        warnings_count=len(metrics["warnings"]),
        metrics_path=str(metrics_path),
        note=f"{n_sig:,} DEGs ({n_up:,} Up, {n_down:,} Down), shrink={lfc_shrinkage_info['applied']}",
    )

    print(
        f"[Step 1.3] Status: {qc_status} | DEGs: {n_sig:,} (Up: {n_up:,}, Down: {n_down:,}) "
        f"out of {n_tested:,} genes | Symbol Mapping: {sym_rate_pct}%"
    )
    print(f"[Step 1.3] Tables  -> {tables_dir}")
    print(f"[Step 1.3] Figures -> {figures_dir}")
    print(f"[Step 1.3] Metrics -> {metrics_path}")
    return exit_code_for_status(qc_status)


if __name__ == "__main__":
    sys.exit(main())
