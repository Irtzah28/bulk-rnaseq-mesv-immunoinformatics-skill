#!/usr/bin/env python3
"""
Stage 1, Step 1.5: Functional Enrichment Analysis (GO:BP, GO:MF, GO:CC, KEGG & Reactome)
Peer-reviewed Over-Representation Analysis (ORA) via official g:Profiler REST API
(Kolberg et al., Nucleic Acids Research, 2023):
  - Pure Python (zero R dependencies; uses standard requests/pandas/numpy/matplotlib)
  - Reads mapped Gene Symbols directly from Step 1.3 significant DEGs (fallback: Step 1.4)
    so protein-coding DEGs are never unnecessarily lost before pathway enrichment
  - Uses the tested/expressed gene universe (tables/step1_3_deseq2_all_genes.csv) via
    g:Profiler domain_scope="custom_annotated" by default to eliminate tissue-expression bias
  - Filters ultra-generic parent GO terms (--max-go-term-size 2000) in dotplots & top_5_go_bp
    while preserving 100% of significant terms in step1_5_enrichment_all.csv
  - Exports 300 DPI PNG + editable SVG figures, captions.json, step1_5_metrics.json, and
    manuscript-ready step1_5_summary.md.

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_5_enrichment_all.csv & step1_5_kegg_reactome_pathways.csv
  - <run_dir>/figures/step1_5_go_enrichment_dotplot.png (+.svg) & step1_5_pathway_enrichment_dotplot.png (+.svg)
  - <run_dir>/metrics/step1_5_metrics.json & step1_5_summary.md
"""

import argparse
import json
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
    build_execution_telemetry,
    utc_now_iso,
    write_failure_metrics,
    write_json_atomic,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status

GPROFILER_URL = "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"
DEFAULT_SOURCES = ["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC"]


# NCBI taxon -> g:Profiler organism code for the species Step 0.0 can detect.
TAXON_TO_GPROFILER = {
    9606: "hsapiens", 10090: "mmusculus", 10116: "rnorvegicus", 7955: "drerio",
    7227: "dmelanogaster", 6239: "celegans", 559292: "scerevisiae",
    9823: "sscrofa", 9913: "btaurus", 9031: "ggallus", 9544: "mmulatta",
    9615: "cfamiliaris", 3702: "athaliana",
}


def resolve_organism(run_dir: Path, cli_org: str | None) -> str:
    """Resolve g:Profiler organism from CLI / Step 0.0 / Step 1.3 taxon.

    B-08 (fail-closed species identity): all available sources must agree
    and at least one must identify the organism. Enriching mouse DEGs
    against hsapiens (the old silent fallback) fabricates pathway results
    for the wrong species, so unknown/mismatched organism raises instead.
    """
    sources: dict[str, str] = {}
    if cli_org:
        code = cli_org.strip()
        if not re.fullmatch(r"[a-z][a-z0-9_]*", code):
            raise ValueError(f"Invalid --organism '{cli_org}': expected a g:Profiler code like 'hsapiens'.")
        sources["--organism"] = code
    for fname, key in (("step0_0_metrics.json", "suggested_gprofiler_organism"),):
        m_path = run_dir / "metrics" / fname
        if m_path.exists():
            try:
                m = json.loads(m_path.read_text(encoding="utf-8"))
            except Exception as exc:
                raise ValueError(f"Unreadable {fname} ({exc}); cannot validate organism.") from exc
            if m.get(key):
                sources[fname] = str(m[key]).strip()
            taxon = m.get("suggested_taxon_id")
            if taxon and int(taxon) in TAXON_TO_GPROFILER:
                sources[f"{fname}:taxon"] = TAXON_TO_GPROFILER[int(taxon)]
    m13_path = run_dir / "metrics" / "step1_3_metrics.json"
    if m13_path.exists():
        try:
            m13 = json.loads(m13_path.read_text(encoding="utf-8"))
        except Exception as exc:
            raise ValueError(f"Unreadable step1_3_metrics.json ({exc}); cannot validate organism.") from exc
        taxon = (m13.get("deg_stats") or {}).get("taxon_id_used")
        if taxon and int(taxon) in TAXON_TO_GPROFILER:
            sources["step1_3_taxon"] = TAXON_TO_GPROFILER[int(taxon)]
        elif taxon and not sources:
            raise ValueError(
                f"Step 1.3 taxon {taxon} has no known g:Profiler organism code; "
                "pass --organism explicitly (refusing hsapiens fallback, B-08)."
            )
    distinct = set(sources.values())
    if len(distinct) > 1:
        raise ValueError(
            f"Organism mismatch across sources {sources}; refusing to enrich "
            "against a guessed species -- make --organism / Step 0.0 / Step 1.3 agree (B-08)."
        )
    if not distinct:
        raise ValueError(
            "Organism could not be validated from --organism, Step 0.0 metrics, "
            "or Step 1.3 taxon; pass --organism explicitly. Refusing to default "
            "to hsapiens (human) for an unidentified species (B-08)."
        )
    return distinct.pop()


def extract_clean_gene_list(df: pd.DataFrame) -> list[str]:
    """
    Extract deduplicated valid gene identifiers from a DEG or background table.
    When both a numeric Entrez gene_id column and a mapped gene_symbol column exist,
    uses official non-numeric gene_symbols so overlapping_genes are strictly human-readable.
    """
    col0 = df.columns[0]
    col0_vals = df[col0].dropna().astype(str).str.strip().tolist()
    col0_is_entrez = bool(col0_vals) and (
        sum(1 for x in col0_vals[:100] if re.fullmatch(r"\d+", x)) >= len(col0_vals[:100]) * 0.8
    )

    if "gene_symbol" in df.columns:
        raw_syms = df["gene_symbol"].dropna().astype(str).str.strip().tolist()
        valid = [s for s in raw_syms if s and s.lower() not in ("nan", "none", "")]
        non_num = [s for s in valid if not re.fullmatch(r"\d+", s)]
        if col0_is_entrez and len(non_num) >= max(3, int(len(valid) * 0.3)):
            return list(dict.fromkeys(non_num))
        return list(dict.fromkeys(valid))

    cleaned = []
    for x in col0_vals:
        if not x or x.lower() in ("nan", "none"):
            continue
        if re.match(r"^ENS[A-Z0-9]*\d+\.\d+$", x, flags=re.IGNORECASE):
            x = re.sub(r"\.\d+$", "", x)
        cleaned.append(x)
    return list(dict.fromkeys(cleaned))


def load_query_genes(run_dir: Path, input_path: str | None, direction: str) -> tuple[list[str], int, Path]:
    """Load foreground DEG list directly from Step 1.3 (preferred) or Step 1.4 (fallback)."""
    tables_dir = run_dir / "tables"
    if input_path:
        src_path = Path(input_path)
    elif (tables_dir / "step1_3_significant_degs.csv").exists():
        src_path = tables_dir / "step1_3_significant_degs.csv"
    elif (tables_dir / "step1_4_annotated_degs.csv").exists():
        src_path = tables_dir / "step1_4_annotated_degs.csv"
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

    input_degs_count = int(len(df))
    genes = extract_clean_gene_list(df)
    return genes, input_degs_count, src_path


def load_expressed_background(
    run_dir: Path, background_file: str | None, query_genes: list[str]
) -> tuple[list[str], Path | None]:
    """Load tested/expressed gene universe from Step 1.3 (or explicit --background-file)."""
    if background_file:
        bg_path = Path(background_file)
        if not bg_path.exists():
            sys.exit(f"ERROR: Specified --background-file not found: {bg_path}")
    else:
        candidate = run_dir / "tables" / "step1_3_deseq2_all_genes.csv"
        bg_path = candidate if candidate.exists() else None

    if bg_path is None:
        return [], None

    df = pd.read_csv(bg_path)
    bg_genes = extract_clean_gene_list(df)
    if not bg_genes:
        return [], None
    # Guarantee foreground query is strictly a subset of the custom statistical background
    merged_bg = list(dict.fromkeys(bg_genes + query_genes))
    return merged_bg, bg_path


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


def parse_gprofiler_results(api_json: dict) -> tuple[pd.DataFrame, int, int]:
    """Convert g:Profiler JSON response into a DataFrame + (recognized_query_genes, effective_domain_size)."""
    results = api_json.get("result", [])
    query_meta = (
        api_json.get("meta", {})
        .get("genes_metadata", {})
        .get("query", {})
        .get("query_1", {})
    )
    query_order = query_meta.get("ensgs", [])
    orig_mapping = query_meta.get("mapping", {})

    ensg_to_sym = {}
    for orig_gene, ensg_list in orig_mapping.items():
        for e in ensg_list:
            ensg_to_sym.setdefault(e, orig_gene)

    eff_domain_obs = 0
    rows = []
    for item in results:
        inter_size = int(item.get("intersection_size", 0))
        query_size = int(item.get("query_size", 1))
        term_size = int(item.get("term_size", 1))
        eff_domain = int(item.get("effective_domain_size", 1))
        if eff_domain > eff_domain_obs:
            eff_domain_obs = eff_domain
        pval = float(item.get("p_value", 1.0))

        gene_ratio = inter_size / query_size if query_size > 0 else 0.0
        bg_ratio = term_size / eff_domain if eff_domain > 0 else 0.0
        fold_enrich = (gene_ratio / bg_ratio) if bg_ratio > 0 else 0.0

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
        empty_df = pd.DataFrame(columns=[
            "source", "term_id", "term_name", "padj", "neg_log10_padj",
            "intersection_size", "term_size", "query_size", "gene_ratio",
            "fold_enrichment", "overlapping_genes",
        ])
        return empty_df, len(query_order), eff_domain_obs

    df = pd.DataFrame(rows).sort_values(by=["padj", "intersection_size"], ascending=[True, False])
    return df.reset_index(drop=True), len(query_order), eff_domain_obs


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
    out_png: Path,
    out_svg: Path,
    title: str,
    fig_label: str,
    max_per_source: int = 7,
) -> str:
    """Generate 300 DPI PNG + editable SVG Bubble/Dot Plot (X=GeneRatio, Size=Count, Color=-log10(padj))."""
    plt.rcParams["svg.fonttype"] = "none"
    if df.empty:
        fig, ax = plt.subplots(figsize=(7.5, 4.0), dpi=300)
        ax.text(0.5, 0.5, f"No statistically significant terms found\n({title})", ha="center", va="center", fontsize=11)
        ax.axis("off")
        fig.savefig(out_png, dpi=300, bbox_inches="tight")
        fig.savefig(out_svg, bbox_inches="tight")
        plt.close(fig)
        return f"{fig_label}: No statistically significant enriched terms met the significance cutoff."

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
    fig, ax = plt.subplots(figsize=(9.6, fig_h), dpi=300)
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

    x_min, x_max = float(x_vals.min()), float(x_vals.max())
    x_span = max(x_max - x_min, 0.02)
    ax.set_xlim(max(0.0, x_min - 0.08 * x_span), x_max + 0.30 * x_span)
    ax.set_yticks(np.arange(len(plot_df)))
    ax.set_yticklabels(y_labels, fontsize=8.5)
    ax.set_xlabel("Gene Ratio (Overlapping Genes / Query Genes)", fontsize=10.0, fontweight="bold")
    ax.set_title(title, fontsize=11.5, fontweight="bold", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, linestyle=":", alpha=0.4, zorder=0)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"{fig_label}: Functional enrichment bubble plot displaying top {len(plot_df)} significant terms "
        f"({title}). Dot position indicates Gene Ratio, dot size reflects overlapping gene count, and "
        f"color encodes -log10(adjusted p-value)."
    )


def format_term_records(df: pd.DataFrame, k: int = 5) -> list[dict]:
    recs = []
    for _, r in df.head(k).iterrows():
        recs.append({
            "source": str(r["source"]),
            "term_id": str(r["term_id"]),
            "term_name": str(r["term_name"]),
            "padj": float(f"{float(r['padj']):.4e}"),
            "intersection_size": int(r["intersection_size"]),
            "term_size": int(r["term_size"]),
            "fold_enrichment": round(float(r["fold_enrichment"]), 3),
        })
    return recs


def write_step1_5_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_5_metrics.json."""
    sm = metrics["scientific_methods"]
    inp = metrics["inputs"]
    es = metrics["enrichment_stats"]

    gobp_bullets = "\n".join(
        f"  - **`{r['term_name']}`** (`{r['term_id']}`): `FDR = {r['padj']:.2e}`, overlap = `{r['intersection_size']}/{r['term_size']}` genes (`{r['fold_enrichment']}x` enrichment)"
        for r in es["top_5_go_bp_detailed"]
    ) or "  - None met significance cutoff."

    pw_bullets = "\n".join(
        f"  - **`[{r['source']}] {r['term_name']}`** (`{r['term_id']}`): `FDR = {r['padj']:.2e}`, overlap = `{r['intersection_size']}/{r['term_size']}` genes (`{r['fold_enrichment']}x` enrichment)"
        for r in es["top_5_kegg_reactome_detailed"]
    ) or "  - None met significance cutoff."

    bg_desc = (
        f"a custom tissue-expressed statistical background of **`{inp['background_genes_count']:,}`** tested genes "
        f"(`domain_scope = custom_annotated`, effective annotated domain = `{es['effective_domain_size']:,}` genes from `{inp['background_file']}`)"
        if sm["domain_scope"] == "custom_annotated"
        else f"the organism-wide annotated gene background (`domain_scope = annotated`, effective domain = `{es['effective_domain_size']:,}` genes)"
    )

    warn_txt = "None (`0` warnings)." if not metrics["warnings"] else "; ".join(metrics["warnings"])

    md = f"""# Step 1.5: Functional & Pathway Over-Representation Analysis (`g:Profiler`)

## Scientific Rationale & Method
To characterize the biological pathways driving the `{inp['direction_filter']}`-regulated transcriptional program without tissue-expression inflation bias, Over-Representation Analysis (ORA; one-sided Fisher's exact / hypergeometric test) was executed across Gene Ontology (`GO:BP`, `GO:MF`, `GO:CC`), **KEGG**, and **Reactome** (`REAC`) databases via the official **`g:Profiler`** REST API (`{inp['organism']}`, `{sm['multiple_testing_correction'].upper()} < {inp['padj_cutoff']}`; Kolberg et al., *Nucleic Acids Research*, 2023) against {bg_desc}. Ultra-broad parent GO terms (`term_size > {inp['max_go_term_size']}`) were excluded from top-term visualization and summary ranking while remaining fully preserved in `step1_5_enrichment_all.csv`.

## Key Deterministic Findings
- **Enriched Functional Landscape:** Across **`{inp['unique_valid_query_genes']:,}`** unique mapped query gene symbols (`{es['gprofiler_recognized_query_genes']:,}` recognized in g:Profiler functional namespaces), **`{es['total_significant_terms']:,}`** terms reached significance (`GO:BP = {es['go_bp_terms']}`, `GO:MF = {es['go_mf_terms']}`, `GO:CC = {es['go_cc_terms']}`, `KEGG = {es['kegg_pathways']}`, `REAC = {es['reactome_pathways']}`).
- **Top 5 Specific `GO:BP` Biological Processes (`term_size <= {inp['max_go_term_size']}`):**
{gobp_bullets}
- **Top 5 `KEGG` & `Reactome` Signaling / Metabolic Pathways:**
{pw_bullets}

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | Warnings: {warn_txt}
- **Query & Background Accounting Transparency:** From `{inp['input_degs_count']:,}` directional DEG rows in `{inp['source_file']}`, `{inp['unique_valid_query_genes']:,}` unique official gene symbols were queried (`{inp['unmapped_or_dropped_count']:,}` unannotated/non-coding loci or duplicate-symbol isoforms excluded prior to ORA). Filtering `{es['go_terms_excluded_from_plots_gt_max_size']:,}` ultra-generic GO terms (`term_size > {inp['max_go_term_size']}`) from dotplots highlights specific disease mechanisms while retaining all `{es['total_significant_terms']:,}` terms in the full output table.
"""
    out_path.write_text(md, encoding="utf-8")


def main() -> int:
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Stage 1.5: GO (BP/MF/CC), KEGG & Reactome Pathway Enrichment (g:Profiler)",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--input", default=None, help="Optional DEG CSV (default: Step 1.3 significant DEGs, fallback Step 1.4)")
    parser.add_argument("--direction", choices=["up", "down", "both"], default="up", help="DEG direction (default: up)")
    parser.add_argument("--organism", default=None, help="g:Profiler organism code (from Step 0.0/Step 1.3 taxon if omitted; REQUIRED if species cannot be validated -- never defaults to hsapiens)")
    parser.add_argument("--padj", type=float, default=0.05, help="Adjusted p-value cutoff (default: 0.05)")
    parser.add_argument("--correction", choices=["fdr", "g_SCS", "bonferroni"], default="fdr", help="Multiple-testing correction (default: fdr)")
    parser.add_argument(
        "--background-mode",
        choices=["auto", "custom", "annotated"],
        default="auto",
        help="Statistical background scope: 'auto'/'custom' uses expressed genes from Step 1.3; 'annotated' uses whole genome (default: auto)",
    )
    parser.add_argument(
        "--background-file",
        default=None,
        help="Optional custom background gene CSV (default: <run_dir>/tables/step1_3_deseq2_all_genes.csv when present)",
    )
    parser.add_argument(
        "--max-go-term-size",
        type=int,
        default=2000,
        help="Maximum GO term_size shown in GO dotplot and top_5_go_bp summary to filter ultra-generic parent terms (default: 2000)",
    )
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    try:
        organism = resolve_organism(run_dir, args.organism)
    except ValueError as exc:
        write_failure_metrics(
            run_dir,
            step_key="step1_5",
            step_name="1.5_functional_pathway_enrichment",
            error_message=str(exc),
            started_at_utc=started_at_utc,
            elapsed_seconds=time.monotonic() - t0,
            cli_args=vars(args),
            extra={"species_validation": {"status": "FAILED", "reason": str(exc)}},
        )
        sys.exit(f"ERROR: {exc}")
    warnings_list: list[str] = []
    fallbacks_used: list[str] = []
    query_genes, input_degs_count, src_path = load_query_genes(run_dir, args.input, args.direction)
    if len(query_genes) < 3:
        sys.exit(f"ERROR: At least 3 valid mapped genes are required for enrichment analysis (found {len(query_genes)}).")

    unmapped_or_dropped = max(0, input_degs_count - len(query_genes))

    background: list[str] | None = None
    bg_path_used: Path | None = None
    if args.background_mode in ("auto", "custom"):
        bg_list, bg_path_used = load_expressed_background(run_dir, args.background_file, query_genes)
        if bg_list:
            background = bg_list
        elif args.background_mode == "custom":
            warnings_list.append(
                "Custom expressed-gene background requested, but Step 1.3 all-genes table was not found; falling back to organism annotated background."
            )
            fallbacks_used.append("organism_annotated_background_fallback")

    domain_scope = "custom_annotated" if background else "annotated"
    bg_label = f"custom_expressed_genes ({len(background):,} genes)" if background else "organism_annotated_genes"
    print(
        f"[Step 1.5] Running g:Profiler ORA ({organism}, {args.correction} < {args.padj}, scope={domain_scope}) "
        f"on {len(query_genes):,} {args.direction}-regulated genes..."
    )
    api_json = query_gprofiler(
        genes=query_genes,
        organism=organism,
        sources=DEFAULT_SOURCES,
        threshold=args.padj,
        correction=args.correction,
        background=background,
    )
    enr_df, recognized_q_count, eff_domain_size = parse_gprofiler_results(api_json)

    go_df_all = enr_df.loc[enr_df["source"].isin(["GO:BP", "GO:MF", "GO:CC"])].copy()
    go_df_specific = go_df_all.loc[go_df_all["term_size"] <= args.max_go_term_size].copy()
    go_plot_df = go_df_specific if not go_df_specific.empty else go_df_all
    n_go_generic_filtered = int(len(go_df_all) - len(go_df_specific))

    pw_df = enr_df.loc[enr_df["source"].isin(["KEGG", "REAC"])].copy()

    # Export FULL CSV tables (keeping 100% of significant terms in step1_5_enrichment_all.csv)
    all_csv = tables_dir / "step1_5_enrichment_all.csv"
    pw_csv = tables_dir / "step1_5_kegg_reactome_pathways.csv"
    enr_df.to_csv(all_csv, index=False)
    pw_df.to_csv(pw_csv, index=False)

    # Generate 300 DPI PNG + editable SVG Dot Plots
    go_fig = "step1_5_go_enrichment_dotplot.png"
    go_svg = "step1_5_go_enrichment_dotplot.svg"
    pw_fig = "step1_5_pathway_enrichment_dotplot.png"
    pw_svg = "step1_5_pathway_enrichment_dotplot.svg"
    cap_go = plot_enrichment_dotplot(
        go_plot_df,
        figures_dir / go_fig,
        figures_dir / go_svg,
        f"Specific GO Enrichment (term_size <= {args.max_go_term_size}) — {args.direction.upper()} DEGs",
        "Figure 1.5A",
        max_per_source=6,
    )
    cap_pw = plot_enrichment_dotplot(
        pw_df,
        figures_dir / pw_fig,
        figures_dir / pw_svg,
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
    # B-16: zero enriched terms is defensible biology (no enrichment at the
    # chosen FDR), not a gate failure -- WARN, exit 0, never PASS. Unlike
    # zero DEGs/targets, no downstream step consumes enrichment terms.
    qc_status = "PASS" if n_total > 0 else "WARN"

    gobp_specific_df = go_plot_df.loc[go_plot_df["source"] == "GO:BP"]
    if gobp_specific_df.empty:
        gobp_specific_df = enr_df.loc[enr_df["source"] == "GO:BP"]

    top_5_gobp = list(gobp_specific_df["term_name"].head(5))
    top_5_gobp_detailed = format_term_records(gobp_specific_df, k=5)
    top_5_pathways = [f"[{r['source']}] {r['term_name']}" for _, r in pw_df.head(5).iterrows()]
    top_5_pathways_detailed = format_term_records(pw_df, k=5)

    metrics = {
        "step": "1.5_functional_pathway_enrichment",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 05_pathway_enrichment.py. Do not manually edit.",
        "scientific_methods": {
            "enrichment_engine": "g:Profiler REST API (Over-Representation Analysis; Fisher's Exact / Hypergeometric test)",
            "databases": DEFAULT_SOURCES,
            "multiple_testing_correction": args.correction,
            "domain_scope": domain_scope,
            "background_scope": bg_label,
            "go_specificity_filter": f"Plots & top_5_go_bp filtered to term_size <= {args.max_go_term_size} (all terms retained in CSV)",
            "reference": "Kolberg et al., Nucleic Acids Research (2023)",
        },
        "inputs": {
            "source_file": str(src_path),
            "background_file": str(bg_path_used) if bg_path_used else None,
            "organism": organism,
            "species_validation": {"status": "PASS", "gprofiler_organism": organism},
            "direction_filter": args.direction,
            "padj_cutoff": args.padj,
            "max_go_term_size": args.max_go_term_size,
            "input_degs_count": input_degs_count,
            "unique_valid_query_genes": len(query_genes),
            "unmapped_or_dropped_count": unmapped_or_dropped,
            "query_genes_count": len(query_genes),
            "background_genes_count": len(background) if background else 0,
        },
        "enrichment_stats": {
            "gprofiler_recognized_query_genes": recognized_q_count,
            "effective_domain_size": eff_domain_size,
            "total_significant_terms": n_total,
            "go_bp_terms": n_bp,
            "go_mf_terms": n_mf,
            "go_cc_terms": n_cc,
            "go_terms_excluded_from_plots_gt_max_size": n_go_generic_filtered,
            "kegg_pathways": n_kegg,
            "reactome_pathways": n_reac,
            "top_5_go_bp": top_5_gobp,
            "top_5_go_bp_detailed": top_5_gobp_detailed,
            "top_5_kegg_reactome": top_5_pathways,
            "top_5_kegg_reactome_detailed": top_5_pathways_detailed,
        },
        "outputs": {
            "all_enrichment_table": str(all_csv),
            "pathways_table": str(pw_csv),
            "tables": [str(pw_csv), str(all_csv)],
            "figures": [go_fig, pw_fig],
            "figure_captions": {go_fig: cap_go, pw_fig: cap_pw},
            "svg_figures": [go_svg, pw_svg],
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("1.5", metrics, run_dir, figure_captions={go_fig: cap_go, pw_fig: cap_pw})
    except Exception as exc:
        metrics["warnings"].append(f"Literature grounding skipped: {exc}")

    input_files_list = [src_path] + ([bg_path_used] if bg_path_used else [])
    metrics["execution_telemetry"] = build_execution_telemetry(
        started_at_utc=started_at_utc,
        ended_at_utc=utc_now_iso(),
        elapsed_seconds=time.monotonic() - t0,
        cli_args=vars(args),
        warnings=metrics["warnings"],
        fallbacks_used=fallbacks_used,
        input_files=input_files_list,
    )

    metrics_path = metrics_dir / "step1_5_metrics.json"
    summary_path = metrics_dir / "step1_5_summary.md"
    write_json_atomic(metrics_path, metrics)
    write_step1_5_summary(metrics, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    step_status = "COMPLETED_WITH_WARNINGS" if (qc_status == "WARN" or metrics["warnings"]) else "COMPLETED"
    update_step_state(
        run_dir,
        "step1_5",
        step_status,
        config_hash=metrics["execution_telemetry"]["config_hash"],
        warnings_count=len(metrics["warnings"]),
        metrics_path=str(metrics_path),
        note=f"{n_total:,} enriched terms (GO:BP={n_bp}, KEGG={n_kegg}, REAC={n_reac})",
    )

    print(
        f"[Step 1.5] Status: {qc_status} | Total Terms: {n_total:,} "
        f"(GO:BP={n_bp}, GO:MF={n_mf}, GO:CC={n_cc}, KEGG={n_kegg}, REAC={n_reac})"
    )
    print(f"[Step 1.5] Tables  -> {tables_dir}")
    print(f"[Step 1.5] Figures -> {figures_dir}")
    print(f"[Step 1.5] Metrics -> {metrics_path}")
    return exit_code_for_status(qc_status)


if __name__ == "__main__":
    sys.exit(main())
