#!/usr/bin/env python3
"""
Stage 1, Step 1.5: Functional Enrichment Analysis (GO:BP, GO:MF, GO:CC, KEGG & Reactome)
Peer-reviewed Over-Representation Analysis (ORA) via official g:Profiler REST API
(Kolberg et al., Nucleic Acids Research, 2023):
  - Pure Python (zero R dependencies; uses standard requests/pandas/numpy/matplotlib)
  - Queries GO:BP, GO:MF, GO:CC, KEGG, and Reactome in a single deterministic run
  - Supports BH-FDR (default), g:SCS, or Bonferroni multiple-testing correction
  - Supports standard annotated organism background or custom expressed-gene background
  - Exports full enrichment tables (with exact overlapping genes), 300 DPI Dot Plots,
    merged captions.json, and deterministic step1_5_metrics.json.

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_5_enrichment_all.csv
  - <run_dir>/tables/step1_5_kegg_reactome_pathways.csv
  - <run_dir>/figures/step1_5_go_enrichment_dotplot.png
  - <run_dir>/figures/step1_5_pathway_enrichment_dotplot.png
  - <run_dir>/metrics/step1_5_metrics.json
"""

import argparse
import json
import sys
import time
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests

GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
DEFAULT_SOURCES = ["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"]


def load_query_genes(run_dir: Path, input_path: str | None, direction: str) -> tuple[list[str], Path]:
    """Load foreground DEG list from Step 1.4 (preferred) or Step 1.3 (fallback)."""
    tables_dir = run_dir / "tables"
    if input_path:
        src_path = Path(input_path)
    elif (tables_dir / "step1_4_annotated_degs.csv").exists():
        src_path = tables_dir / "step1_4_annotated_degs.csv"
    elif (tables_dir / "step1_3_significant_degs.csv").exists():
        src_path = tables_dir / "step1_3_significant_degs.csv"
    else:
        sys.exit(
            f"ERROR: No DEG file found in {tables_dir}. "
            "Run Step 1.3/1.4 first or pass --input explicitly."
        )

    if not src_path.exists():
        sys.exit(f"ERROR: Input file not found: {src_path}")

    df = pd.read_csv(src_path)
    if "log2FoldChange" in df.columns:
        if direction == "up":
            df = df.loc[df["log2FoldChange"] > 0].copy()
        elif direction == "down":
            df = df.loc[df["log2FoldChange"] < 0].copy()

    if df.empty:
        sys.exit(f"ERROR: No genes remain after direction='{direction}' filter in {src_path}.")

    # Prefer official gene_symbol if present, fallback to first column (gene_id)
    if "gene_symbol" in df.columns:
        raw = df["gene_symbol"].dropna().astype(str).str.strip()
        genes = [g for g in dict.fromkeys(raw.tolist()) if g and g.lower() not in ("nan", "none", "")]
    else:
        col0 = df.columns[0]
        raw = df[col0].dropna().astype(str).str.strip()
        genes = [g for g in dict.fromkeys(raw.tolist()) if g and g.lower() not in ("nan", "none", "")]

    return genes, src_path


def load_custom_background(run_dir: Path) -> list[str]:
    """Load all tested genes from Step 1.3 as custom statistical background."""
    bg_path = run_dir / "tables" / "step1_3_deseq2_all_genes.csv"
    if not bg_path.exists():
        return []
    df = pd.read_csv(bg_path, usecols=[0])
    raw = df.iloc[:, 0].dropna().astype(str).str.strip()
    return [g for g in dict.fromkeys(raw.tolist()) if g and g.lower() not in ("nan", "none", "")]


def query_gprofiler(
    genes: list[str],
    organism: str,
    sources: list[str],
    threshold: float,
    correction: str,
    background: list[str] | None = None,
) -> dict:
    """Query official g:Profiler REST API with retry logic."""
    payload = {
        "organism": organism,
        "query": genes,
        "sources": sources,
        "user_threshold": threshold,
        "significance_threshold_method": correction,
        "all_results": False,
        "ordered": False,
        "no_evidences": False,
        "no_iea": False,
        "domain_scope": "custom_annotated" if background else "annotated",
    }
    if background:
        payload["background"] = background

    for attempt in range(3):
        try:
            resp = requests.post(GPROFILER_URL, json=payload, timeout=90)
            resp.raise_for_status()
            return resp.json()
        except Exception as exc:
            if attempt == 2:
                raise RuntimeError(f"g:Profiler API request failed after 3 attempts: {exc}") from exc
            time.sleep(2 * (attempt + 1))
    return {}


def parse_gprofiler_results(api_json: dict) -> pd.DataFrame:
    """Convert g:Profiler JSON response into a clean, publication-ready DataFrame."""
    results = api_json.get("result", [])
    query_order = (
        api_json.get("meta", {})
        .get("genes_metadata", {})
        .get("query", {})
        .get("query_1", {})
        .get("ensgs", [])
    )
    orig_mapping = (
        api_json.get("meta", {})
        .get("genes_metadata", {})
        .get("query", {})
        .get("query_1", {})
        .get("mapping", {})
    )
    # Reverse map ENSG -> original query gene symbol/ID for human-readable gene lists
    ensg_to_sym = {}
    for orig_gene, ensg_list in orig_mapping.items():
        for e in ensg_list:
            ensg_to_sym.setdefault(e, orig_gene)

    rows = []
    for item in results:
        inter_size = int(item.get("intersection_size", 0))
        query_size = int(item.get("query_size", 1))
        term_size = int(item.get("term_size", 1))
        eff_domain = int(item.get("effective_domain_size", 1))
        pval = float(item.get("p_value", 1.0))

        gene_ratio = inter_size / query_size if query_size > 0 else 0.0
        bg_ratio = term_size / eff_domain if eff_domain > 0 else 0.0
        fold_enrich = (gene_ratio / bg_ratio) if bg_ratio > 0 else 0.0

        # Extract exact overlapping genes from evidences list
        evidences = item.get("intersections", [])
        hit_genes = []
        if query_order and len(evidences) == len(query_order):
            for ensg, ev in zip(query_order, evidences):
                if ev:
                    hit_genes.append(ensg_to_sym.get(ensg, ensg))

        rows.append({
            "source": item.get("source", ""),
            "term_id": item.get("native", ""),
            "term_name": item.get("name", ""),
            "padj": pval,
            "neg_log10_padj": round(float(-np.log10(max(pval, 1e-300))), 4),
            "intersection_size": inter_size,
            "term_size": term_size,
            "query_size": query_size,
            "gene_ratio": round(gene_ratio, 4),
            "fold_enrichment": round(fold_enrich, 3),
            "overlapping_genes": "; ".join(hit_genes),
        })

    if not rows:
        return pd.DataFrame(columns=[
            "source", "term_id", "term_name", "padj", "neg_log10_padj",
            "intersection_size", "term_size", "query_size", "gene_ratio",
            "fold_enrichment", "overlapping_genes",
        ])

    df = pd.DataFrame(rows).sort_values(by=["padj", "intersection_size"], ascending=[True, False])
    return df.reset_index(drop=True)


def truncate_label(text: str, max_len: int = 52) -> str:
    text = str(text).strip()
    return text if len(text) <= max_len else text[: max_len - 3] + "..."


def merge_captions(fig_dir: Path, new_captions: dict) -> None:
    cap_path = fig_dir / "captions.json"
    existing = {}
    if cap_path.exists():
        try:
            existing = json.loads(cap_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}
    existing.update(new_captions)
    cap_path.write_text(json.dumps(existing, indent=2), encoding="utf-8")


def plot_enrichment_dotplot(
    df: pd.DataFrame,
    out_path: Path,
    title: str,
    fig_label: str,
    max_per_source: int = 7,
) -> str:
    """Generate 300 DPI publication Bubble/Dot Plot (X=GeneRatio, Size=Count, Color=-log10(padj))."""
    if df.empty:
        fig, ax = plt.subplots(figsize=(7.5, 4.0), dpi=300)
        ax.text(0.5, 0.5, f"No statistically significant terms found\n({title})", ha="center", va="center", fontsize=11)
        ax.axis("off")
        plt.savefig(out_path, dpi=300, bbox_inches="tight")
        plt.close(fig)
        return f"{fig_label}: No statistically significant enriched terms met the significance cutoff."

    # Pick top terms per source while preserving source grouping
    selected = []
    for src in df["source"].unique():
        selected.append(df.loc[df["source"] == src].head(max_per_source))
    plot_df = pd.concat(selected, ignore_index=True)
    plot_df = plot_df.iloc[::-1].reset_index(drop=True)

    y_labels = [f"[{r['source']}] {truncate_label(r['term_name'])}" for _, r in plot_df.iterrows()]
    x_vals = plot_df["gene_ratio"].values.astype(float)
    counts_arr = plot_df["intersection_size"].values.astype(float)
    min_cnt = int(counts_arr.min())
    max_cnt = int(counts_arr.max())

    def scale_size(val: float) -> float:
        if max_cnt == min_cnt:
            return 140.0
        return 50.0 + ((val - min_cnt) / (max_cnt - min_cnt)) * (260.0 - 50.0)

    sizes = np.array([scale_size(c) for c in counts_arr])
    colors = plot_df["neg_log10_padj"].values.astype(float)

    fig_h = max(4.8, len(plot_df) * 0.38 + 1.2)
    fig, ax = plt.subplots(figsize=(9.5, fig_h), dpi=300)
    sc = ax.scatter(
        x_vals,
        np.arange(len(plot_df)),
        s=sizes,
        c=colors,
        cmap="viridis_r",
        edgecolors="#0f172a",
        linewidths=0.7,
        alpha=0.92,
        zorder=3,
    )

    cbar = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.03)
    cbar.set_label(r"$-\log_{10}(\mathrm{adjusted\ } p\mathrm{-value})$", fontsize=9.5, fontweight="bold")

    # Size legend for gene counts
    mid_cnt = int(round((min_cnt + max_cnt) / 2))
    legend_counts = sorted(set([min_cnt, mid_cnt, max_cnt]))
    handles = [
        plt.scatter([], [], s=scale_size(c), c="#64748b", edgecolors="#0f172a", label=f"{c} genes")
        for c in legend_counts
    ]
    ax.legend(
        handles=handles,
        title="Gene Count",
        loc="lower right",
        frameon=True,
        fontsize=8.0,
        title_fontsize=8.5,
        labelspacing=1.5,
        borderpad=1.0,
        handletextpad=0.9,
    )

    ax.set_yticks(np.arange(len(plot_df)))
    ax.set_yticklabels(y_labels, fontsize=8.5)
    ax.set_xlabel("Gene Ratio (Overlapping Genes / Query Genes)", fontsize=10.0, fontweight="bold")
    ax.set_title(title, fontsize=11.5, fontweight="bold", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.4, zorder=0)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)

    return (
        f"{fig_label}: Functional enrichment bubble plot displaying top {len(plot_df)} significant terms "
        f"({title}). Dot position indicates Gene Ratio, dot size reflects overlapping gene count, and "
        f"color encodes -log10(adjusted p-value)."
    )


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.5: GO (BP/MF/CC), KEGG & Reactome Pathway Enrichment (g:Profiler)"
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--input", default=None, help="Optional DEG CSV (default: Step 1.4 annotated DEGs, fallback Step 1.3)")
    parser.add_argument("--direction", choices=["up", "down", "both"], default="up", help="DEG direction (default: up)")
    parser.add_argument("--organism", default="hsapiens", help="g:Profiler organism code (default: hsapiens; e.g., mmusculus)")
    parser.add_argument("--padj", type=float, default=0.05, help="Adjusted p-value cutoff (default: 0.05)")
    parser.add_argument("--correction", choices=["fdr", "g_SCS", "bonferroni"], default="fdr", help="Multiple-testing correction (default: fdr)")
    parser.add_argument("--background-mode", choices=["annotated", "custom"], default="annotated", help="Statistical background scope (default: annotated)")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    warnings_list = []
    query_genes, src_path = load_query_genes(run_dir, args.input, args.direction)
    if len(query_genes) < 3:
        sys.exit(f"ERROR: At least 3 genes are required for enrichment analysis (found {len(query_genes)}).")

    background = None
    if args.background_mode == "custom":
        background = load_custom_background(run_dir)
        if not background:
            warnings_list.append("Custom background requested but step1_3_deseq2_all_genes.csv not found; using organism annotated background.")
            background = None

    print(
        f"[Step 1.5] Running g:Profiler ORA ({args.organism}, {args.correction} < {args.padj}) "
        f"on {len(query_genes):,} {args.direction}-regulated genes..."
    )
    api_json = query_gprofiler(
        genes=query_genes,
        organism=args.organism,
        sources=DEFAULT_SOURCES,
        threshold=args.padj,
        correction=args.correction,
        background=background,
    )
    enr_df = parse_gprofiler_results(api_json)

    go_df = enr_df.loc[enr_df["source"].isin(["GO:BP", "GO:MF", "GO:CC"])].copy()
    pw_df = enr_df.loc[enr_df["source"].isin(["KEGG", "REAC"])].copy()

    # Export CSV tables
    all_csv = tables_dir / "step1_5_enrichment_all.csv"
    pw_csv = tables_dir / "step1_5_kegg_reactome_pathways.csv"
    enr_df.to_csv(all_csv, index=False)
    pw_df.to_csv(pw_csv, index=False)

    # Generate 300 DPI Dot Plots
    go_fig = "step1_5_go_enrichment_dotplot.png"
    pw_fig = "step1_5_pathway_enrichment_dotplot.png"
    cap_go = plot_enrichment_dotplot(
        go_df,
        figures_dir / go_fig,
        f"GO Enrichment (BP / MF / CC) — {args.direction.upper()} DEGs",
        "Figure 1.5A",
        max_per_source=6,
    )
    cap_pw = plot_enrichment_dotplot(
        pw_df,
        figures_dir / pw_fig,
        f"KEGG & Reactome Pathway Enrichment — {args.direction.upper()} DEGs",
        "Figure 1.5B",
        max_per_source=10,
    )
    merge_captions(figures_dir, {go_fig: cap_go, pw_fig: cap_pw})

    n_total = len(enr_df)
    n_bp = int((enr_df["source"] == "GO:BP").sum())
    n_mf = int((enr_df["source"] == "GO:MF").sum())
    n_cc = int((enr_df["source"] == "GO:CC").sum())
    n_kegg = int((enr_df["source"] == "KEGG").sum())
    n_reac = int((enr_df["source"] == "REAC").sum())

    if n_total == 0:
        warnings_list.append(f"No significantly enriched GO/KEGG/Reactome terms found at {args.correction} < {args.padj}.")
    qc_status = "PASS" if n_total > 0 else "WARN"

    top_5_gobp = list(enr_df.loc[enr_df["source"] == "GO:BP", "term_name"].head(5))
    top_5_pathways = [
        f"[{r['source']}] {r['term_name']}" for _, r in pw_df.head(5).iterrows()
    ]

    metrics = {
        "step": "1.5_functional_pathway_enrichment",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 05_pathway_enrichment.py. Do not manually edit.",
        "scientific_methods": {
            "enrichment_engine": "g:Profiler REST API (Over-Representation Analysis; Fisher's Exact / Hypergeometric test)",
            "databases": DEFAULT_SOURCES,
            "multiple_testing_correction": args.correction,
            "background_scope": "custom_expressed_genes" if background else "organism_annotated_genes",
            "reference": "Kolberg et al., Nucleic Acids Research (2023)",
        },
        "inputs": {
            "source_file": str(src_path),
            "organism": args.organism,
            "direction_filter": args.direction,
            "padj_cutoff": args.padj,
            "query_genes_count": len(query_genes),
        },
        "enrichment_stats": {
            "total_significant_terms": n_total,
            "go_bp_terms": n_bp,
            "go_mf_terms": n_mf,
            "go_cc_terms": n_cc,
            "kegg_pathways": n_kegg,
            "reactome_pathways": n_reac,
            "top_5_go_bp": top_5_gobp,
            "top_5_kegg_reactome": top_5_pathways,
        },
        "outputs": {
            "all_enrichment_table": str(all_csv),
            "pathways_table": str(pw_csv),
            "tables": [str(pw_csv), str(all_csv)],
            "figures": [go_fig, pw_fig],
        },
        "warnings": warnings_list,
    }

    metrics_path = metrics_dir / "step1_5_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print(
        f"[Step 1.5] Status: {qc_status} | Total Terms: {n_total:,} "
        f"(GO:BP={n_bp}, GO:MF={n_mf}, GO:CC={n_cc}, KEGG={n_kegg}, REAC={n_reac})"
    )
    print(f"[Step 1.5] Tables  -> {tables_dir}")
    print(f"[Step 1.5] Figures -> {figures_dir}")
    print(f"[Step 1.5] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()