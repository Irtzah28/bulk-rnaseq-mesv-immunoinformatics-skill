#!/usr/bin/env python3
"""
Stage 1, Step 1.4: Gene-to-Protein Annotation, Surfaceome Prioritization & FASTA Retrieval
Peer-reviewed, multi-species, dual-purpose RNA-seq & Reverse Vaccinology target discovery:
  - Smoothly auto-detects Gene ID type (Entrez GeneID, Ensembl, or Gene Symbol) with
    secondary Gene Symbol fallback and auto-detected species Taxonomy ID
  - Maps DEGs to Reviewed (Swiss-Prot) canonical proteins via official UniProtKB REST API
  - Extracts Subcellular Localization, Transmembrane Helices, Signal Peptides & GPI-anchors
  - Supports --target-class (all | membrane_only | secreted_only) for flexible Stage 2 handoff
  - Separately reports top_5_cell_membrane_targets and top_5_secreted_targets in metrics.json
  - Exports annotated tables, Stage 2 handoff FASTA, 300 DPI PNG + editable SVG figures,
    and manuscript-ready step1_4_summary.md

Routes outputs to the 5-folder standard:
  - <run_dir>/tables/step1_4_annotated_degs.csv & step1_4_prioritized_surface_targets.csv
  - <run_dir>/tables/step1_4_target_proteins.fasta
  - <run_dir>/figures/step1_4_*.png (+ .svg) + merged captions.json
  - <run_dir>/metrics/step1_4_metrics.json & step1_4_summary.md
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

UNIPROT_RUN_URL = "https://rest.uniprot.org/idmapping/run"
UNIPROT_STATUS_URL = "https://rest.uniprot.org/idmapping/status/{job_id}"
UNIPROT_STREAM_URL = "https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{job_id}"


def detect_id_type(ids: list[str]) -> str:
    """Auto-detect UniProt 'from' database name from DEG gene IDs."""
    sample = [str(x).strip() for x in ids[:50] if str(x).strip()]
    if not sample:
        sys.exit("ERROR: No valid gene IDs found in DEG table.")
    if sum(1 for x in sample if re.fullmatch(r"\d+", x)) >= len(sample) * 0.8:
        return "GeneID"
    if sum(1 for x in sample if x.upper().startswith("ENS")) >= len(sample) * 0.6:
        return "Ensembl"
    return "Gene_Name"


def clean_ensembl_ids(ids: list[str]) -> list[str]:
    """Strip Ensembl version suffixes (e.g., ENSG000001234.5 -> ENSG000001234)."""
    return [re.sub(r"\.\d+$", "", str(x).strip()) for x in ids]


def resolve_taxon_id(run_dir: Path, cli_taxon: int | None) -> int:
    """Resolve species NCBI Taxonomy ID from CLI flag or Step 0.0 metrics (fallback: 9606)."""
    if cli_taxon is not None:
        return int(cli_taxon)
    m0_path = run_dir / "metrics" / "step0_0_metrics.json"
    if m0_path.exists():
        try:
            m0 = json.loads(m0_path.read_text(encoding="utf-8"))
            if m0.get("suggested_taxon_id"):
                return int(m0["suggested_taxon_id"])
        except Exception:
            pass
    return 9606


def uniprot_map_batch(ids: list[str], from_db: str, taxon_id: int) -> list[dict]:
    """Submit a batch of IDs to UniProt ID Mapping API and stream JSON results with full job-level retry."""
    payload = {
        "from": from_db,
        "to": "UniProtKB",
        "ids": ",".join(ids),
    }
    if from_db == "Gene_Name":
        payload["taxId"] = str(taxon_id)

    max_attempts = 4
    for attempt in range(max_attempts):
        try:
            resp = requests.post(UNIPROT_RUN_URL, data=payload, timeout=30)
            resp.raise_for_status()
            job_id = resp.json()["jobId"]

            data = {}
            for _ in range(60):
                st = requests.get(UNIPROT_STATUS_URL.format(job_id=job_id), timeout=30)
                if st.status_code == 400:
                    try:
                        err_body = st.json()
                    except Exception:
                        err_body = {}
                    if err_body.get("jobStatus") == "ERROR":
                        raise RuntimeError(f"UniProt backend transient job ERROR for {job_id}: {err_body.get('errors', '')}")
                st.raise_for_status()
                data = st.json()
                if "results" in data or "failedIds" in data or data.get("jobStatus") == "FINISHED":
                    break
                if data.get("jobStatus") == "ERROR":
                    raise RuntimeError(f"UniProt mapping job {job_id} returned ERROR.")
                time.sleep(1.5)

            res = requests.get(
                UNIPROT_STREAM_URL.format(job_id=job_id),
                params={"format": "json", "compressed": "false"},
                timeout=60,
            )
            if res.status_code == 404:
                return data.get("results", [])
            res.raise_for_status()
            return res.json().get("results", [])
        except Exception as exc:
            if attempt == max_attempts - 1:
                raise RuntimeError(f"UniProt batch mapping failed after {max_attempts} attempts: {exc}") from exc
            wait_s = 2.5 * (attempt + 1)
            print(f"  [Step 1.4] Transient UniProt API error (attempt {attempt + 1}/{max_attempts}); retrying in {wait_s:.1f}s...")
            time.sleep(wait_s)
    return []


def parse_uniprot_entry(entry: dict) -> dict:
    """Extract canonical protein metadata, localization, topology, and sequence."""
    acc = entry.get("primaryAccession", "")
    entry_type = entry.get("entryType", "")
    is_reviewed = "reviewed" in entry_type.lower()
    org_taxon = entry.get("organism", {}).get("taxonId")

    gene_symbol = ""
    genes = entry.get("genes", [])
    if genes and "geneName" in genes[0]:
        gene_symbol = genes[0]["geneName"].get("value", "")

    prot_desc = entry.get("proteinDescription", {})
    prot_name = (
        prot_desc.get("recommendedName", {}).get("fullName", {}).get("value")
        or (prot_desc.get("submissionNames", [{}])[0].get("fullName", {}).get("value") if prot_desc.get("submissionNames") else "")
        or "Uncharacterized protein"
    )

    locations = []
    for c in entry.get("comments", []):
        if c.get("commentType") == "SUBCELLULAR LOCATION":
            for sl in c.get("subcellularLocations", []):
                loc_val = sl.get("location", {}).get("value")
                if loc_val:
                    locations.append(loc_val)
    loc_str = "; ".join(dict.fromkeys(locations)) if locations else "Unknown"
    loc_lower = loc_str.lower()

    tm_count = 0
    has_signal = False
    is_gpi = False
    for f in entry.get("features", []):
        ftype = f.get("type", "")
        if ftype == "Transmembrane":
            tm_count += 1
        elif ftype == "Signal":
            has_signal = True
        elif ftype == "Lipidation" and "gpi" in f.get("description", "").lower():
            is_gpi = True

    is_membrane = any(
        kw in loc_lower for kw in ("cell membrane", "plasma membrane", "cell surface", "apical", "basolateral")
    )
    is_secreted = any(kw in loc_lower for kw in ("secreted", "extracellular"))

    if is_membrane or is_gpi:
        surface_class = "Cell_Membrane"
    elif is_secreted:
        surface_class = "Secreted_Extracellular"
    elif loc_str == "Unknown":
        surface_class = "Unknown"
    else:
        surface_class = "Intracellular"

    is_surface_accessible = surface_class in ("Cell_Membrane", "Secreted_Extracellular")
    seq_obj = entry.get("sequence", {})
    seq = seq_obj.get("value", "")
    seq_len = int(seq_obj.get("length", len(seq)))

    return {
        "uniprot_id": acc,
        "reviewed_swissprot": is_reviewed,
        "taxon_id": org_taxon,
        "gene_symbol": gene_symbol,
        "protein_name": prot_name,
        "subcellular_location": loc_str,
        "surface_class": surface_class,
        "is_surface_accessible": is_surface_accessible,
        "transmembrane_helices": tm_count,
        "has_signal_peptide": has_signal,
        "is_gpi_anchored": is_gpi,
        "protein_length_aa": seq_len,
        "sequence": seq,
    }


def query_uniprot_batches(query_ids: list[str], from_db: str, taxon_id: int) -> dict[str, dict]:
    """Query UniProtKB in polite batches of 150 and retain best Reviewed Swiss-Prot canonical hit."""
    best_hits: dict[str, dict] = {}
    batch_size = 150
    for i in range(0, len(query_ids), batch_size):
        chunk = query_ids[i : i + batch_size]
        results = uniprot_map_batch(chunk, from_db, taxon_id)
        for item in results:
            qid = str(item.get("from", "")).strip()
            entry = item.get("to", {})
            if not isinstance(entry, dict):
                continue
            parsed = parse_uniprot_entry(entry)
            if parsed["taxon_id"] != taxon_id:
                continue
            if not parsed["reviewed_swissprot"]:
                continue
            if qid not in best_hits or parsed["protein_length_aa"] > best_hits[qid]["protein_length_aa"]:
                best_hits[qid] = parsed
        time.sleep(0.3)
    return best_hits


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


def plot_localization_summary(annot_df: pd.DataFrame, out_png: Path, out_svg: Path, direction: str) -> str:
    """Generate 300 DPI PNG + editable SVG bar chart of subcellular localization classes."""
    plt.rcParams["svg.fonttype"] = "none"
    order = ["Cell_Membrane", "Secreted_Extracellular", "Intracellular", "Unknown"]
    labels = ["Cell Membrane\n(Surface)", "Secreted /\nExtracellular", "Intracellular", "Unknown /\nUnannotated"]
    colors = ["#dc2626", "#d97706", "#2563eb", "#94a3b8"]
    counts = [int((annot_df["surface_class"] == k).sum()) for k in order]

    fig, ax = plt.subplots(figsize=(7.5, 4.8), dpi=300)
    bars = ax.bar(labels, counts, color=colors, edgecolor="#0f172a", linewidth=0.8, width=0.58)
    max_c = max(counts) if counts else 1
    for bar, val in zip(bars, counts):
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            val + max_c * 0.02,
            f"{val:,}",
            ha="center",
            va="bottom",
            fontsize=9.5,
            fontweight="bold",
            color="#0f172a",
        )

    ax.set_ylabel("Number of Mapped Proteins (Reviewed Swiss-Prot)", fontsize=10, fontweight="bold")
    ax.set_title(f"Subcellular Localization of Mapped DEGs (Direction: {direction.upper()})", fontsize=11.5, fontweight="bold", pad=12)
    ax.set_ylim(0, max_c * 1.18)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.4)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.4A: Subcellular localization classification of {len(annot_df):,} Reviewed Swiss-Prot "
        f"proteins mapped from {direction}-regulated DEGs via UniProtKB. "
        f"Cell Membrane: {counts[0]:,}, Secreted/Extracellular: {counts[1]:,}, "
        f"Intracellular: {counts[2]:,}, Unknown: {counts[3]:,}."
    )


def plot_top_targets(targets_df: pd.DataFrame, out_png: Path, out_svg: Path, target_mode: str, target_class: str, gene_col: str) -> str:
    """Generate 300 DPI PNG + editable SVG horizontal bar chart of top prioritized targets."""
    plt.rcParams["svg.fonttype"] = "none"
    top = targets_df.head(15).copy()
    if top.empty:
        fig, ax = plt.subplots(figsize=(7.0, 4.0), dpi=300)
        ax.text(0.5, 0.5, "No prioritized targets met criteria", ha="center", va="center", fontsize=11)
        ax.axis("off")
        fig.savefig(out_png, dpi=300, bbox_inches="tight")
        fig.savefig(out_svg, bbox_inches="tight")
        plt.close(fig)
        return "Figure 1.4B: No prioritized targets met the selected filtering criteria."

    top = top.iloc[::-1]
    y_labels = [
        f"{row['gene_symbol'] or row[gene_col]} ({row['uniprot_id']})"
        for _, row in top.iterrows()
    ]
    colors = [
        "#dc2626" if row["surface_class"] == "Cell_Membrane"
        else "#d97706" if row["surface_class"] == "Secreted_Extracellular"
        else "#2563eb"
        for _, row in top.iterrows()
    ]

    fig, ax = plt.subplots(figsize=(8.4, max(4.6, len(top) * 0.38)), dpi=300)
    bars = ax.barh(y_labels, top["log2FoldChange"], color=colors, edgecolor="#0f172a", linewidth=0.6)
    for bar, (_, row) in zip(bars, top.iterrows()):
        lfc_val = float(row["log2FoldChange"])
        tm_txt = f"TM={int(row['transmembrane_helices'])}"
        offset = 0.08 if lfc_val >= 0 else -0.08
        ha = "left" if lfc_val >= 0 else "right"
        ax.text(
            lfc_val + offset,
            bar.get_y() + bar.get_height() / 2,
            f"{lfc_val:.2f} ({tm_txt})",
            va="center",
            ha=ha,
            fontsize=8.0,
            color="#1e293b",
        )

    x_min, x_max = float(top["log2FoldChange"].min()), float(top["log2FoldChange"].max())
    pad = max(abs(x_max - x_min), abs(x_max), 1.0) * 0.28
    ax.set_xlim(min(0.0, x_min - pad), max(0.0, x_max + pad))
    ax.axvline(0, color="#475569", linewidth=0.9)
    ax.set_xlabel(r"$\log_2$ Fold Change", fontsize=10.5, fontweight="bold")
    if target_mode == "surfaceome":
        cls_tag = {
            "all": "Cell Membrane & Secreted",
            "membrane_only": "Cell Membrane Only",
            "secreted_only": "Secreted / Extracellular Only",
        }.get(target_class, "Surfaceome")
        title_lbl = f"Top Prioritized Targets ({cls_tag})"
    else:
        title_lbl = "Top Prioritized Annotated DEGs"
    ax.set_title(f"{title_lbl} — Ranked by padj & Fold Change", fontsize=11.0, fontweight="bold", pad=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle=":", alpha=0.4)
    plt.tight_layout()
    fig.savefig(out_png, dpi=300, bbox_inches="tight")
    fig.savefig(out_svg, bbox_inches="tight")
    plt.close(fig)

    return (
        f"Figure 1.4B: Top {len(top)} prioritized candidate targets ({target_mode}, class={target_class}) ranked by "
        f"statistical significance and log2 fold change. Red = Cell Membrane, Amber = Secreted/Extracellular; "
        f"TM = UniProt transmembrane helix count."
    )


def format_target_records(df: pd.DataFrame, gene_col: str, k: int = 5) -> list[dict]:
    records = []
    for _, r in df.head(k).iterrows():
        records.append({
            "gene_symbol": str(r["gene_symbol"] or r[gene_col]),
            "uniprot_id": str(r["uniprot_id"]),
            "log2FoldChange": round(float(r["log2FoldChange"]), 4),
            "padj": float(f"{float(r['padj']):.4e}"),
            "tm_helices": int(r["transmembrane_helices"]),
        })
    return records


def write_step1_4_summary(metrics: dict, out_path: Path) -> None:
    """Write manuscript-ready Methods & Results summary grounded strictly in step1_4_metrics.json."""
    inp = metrics["inputs"]
    st = metrics["annotation_stats"]

    mem_bullets = "\n".join(
        f"  - **`{r['gene_symbol']}`** (`{r['uniprot_id']}`): `log2FC = {r['log2FoldChange']:+.4f}`, `padj = {r['padj']:.2e}`, `TM helices = {r['tm_helices']}`"
        for r in st["top_5_cell_membrane_targets"]
    ) or "  - None identified."

    sec_bullets = "\n".join(
        f"  - **`{r['gene_symbol']}`** (`{r['uniprot_id']}`): `log2FC = {r['log2FoldChange']:+.4f}`, `padj = {r['padj']:.2e}`, `TM helices = {r['tm_helices']}`"
        for r in st["top_5_secreted_targets"]
    ) or "  - None identified."

    warn_txt = "None (`0` warnings)." if not metrics["warnings"] else "; ".join(metrics["warnings"])

    md = f"""# Step 1.4: Proteomic Annotation & Surfaceome Target Prioritization (`UniProtKB Swiss-Prot`)

## Scientific Rationale & Method
Because antibody-accessible vaccines and surface-targeted therapeutics require extracellular exposure on intact target cells or within the tumor/tissue microenvironment, `{inp['input_degs_count']:,}` `{inp['direction_filter']}`-regulated differentially expressed genes (detected ID namespace: `{inp['detected_id_type']}`, NCBI Taxonomy ID: `{inp['taxon_id']}`) were mapped against manually curated **UniProtKB Reviewed (Swiss-Prot)** canonical entries via the official UniProt REST API. Subcellular localization annotations, signal peptides, GPI-anchor motifs, and transmembrane (`TM`) helix topologies were parsed to stratify proteins into **Cell Membrane** versus **Secreted / Extracellular** classes (`target_mode = {metrics['scientific_methods']['target_mode']}`, `target_class = {inp['target_class']}`).

## Key Deterministic Findings
- **Swiss-Prot Proteome Coverage & Compartmentalization:** **`{st['mapped_reviewed_swissprot']:,}`** of `{inp['input_degs_count']:,}` input DEGs (**`{st['mapping_rate_percent']}%`**) mapped to canonical Reviewed Swiss-Prot proteins (`{st['unmapped_noncoding_or_trembl_excluded']:,}` non-coding RNAs, pseudogenes, or unreviewed TrEMBL-only entries excluded). Among mapped proteins, **`{st['cell_membrane_proteins']:,}`** localized to the cell membrane and **`{st['secreted_extracellular_proteins']:,}`** were secreted/extracellular (**`{st['total_surface_accessible_targets']:,}`** total surface-accessible targets; **`{st['fasta_sequences_exported']:,}`** FASTA sequences exported for Stage 2).
- **Top 5 Cell-Membrane Surface Targets:**
{mem_bullets}
- **Top 5 Secreted / Extracellular Microenvironment Targets:**
{sec_bullets}

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}` | Warnings: {warn_txt}
- **Swiss-Prot Curation Transparency:** Unmapped DEGs (`{st['unmapped_noncoding_or_trembl_excluded']:,}` entries) correspond to lncRNAs, pseudogenes, or unreviewed transcripts lacking Swiss-Prot topological curation; restricting Stage 2 handoff strictly to Reviewed Swiss-Prot entries prevents unverified sequence coordinates downstream.
"""
    out_path.write_text(md, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(
        description="Stage 1.4: Gene-to-Protein Annotation, Surfaceome Prioritization & FASTA Export"
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--degs", default=None, help="Significant DEGs CSV (default: <run_dir>/tables/step1_3_significant_degs.csv)")
    parser.add_argument("--direction", choices=["up", "down", "both"], default="up", help="DEG direction to annotate (default: up)")
    parser.add_argument("--target-mode", choices=["surfaceome", "all"], default="surfaceome", help="Prioritize surface/secreted targets or all annotated DEGs (default: surfaceome)")
    parser.add_argument(
        "--target-class",
        choices=["all", "membrane_only", "secreted_only"],
        default="all",
        help="Sub-filter surfaceome targets to all (membrane+secreted), membrane_only, or secreted_only (default: all)",
    )
    parser.add_argument("--taxon-id", type=int, default=None, help="NCBI Taxonomy ID (auto-detected from Step 0.0 if omitted; fallback: 9606)")
    parser.add_argument(
        "--max-fasta",
        type=int,
        default=None,
        help="Optional cap on top prioritized protein sequences exported to FASTA (default: None = export ALL qualifying targets)",
    )
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    degs_path = Path(args.degs) if args.degs else (tables_dir / "step1_3_significant_degs.csv")
    if not degs_path.exists():
        sys.exit(f"ERROR: Significant DEGs file not found: {degs_path}")

    taxon_id = resolve_taxon_id(run_dir, args.taxon_id)
    warnings_list = []
    degs_df = pd.read_csv(degs_path)
    gene_col = degs_df.columns[0]
    degs_df[gene_col] = degs_df[gene_col].astype(str).str.strip()

    # Filter by regulation direction
    if args.direction == "up":
        sub_df = degs_df.loc[degs_df["log2FoldChange"] > 0].copy()
    elif args.direction == "down":
        sub_df = degs_df.loc[degs_df["log2FoldChange"] < 0].copy()
    else:
        sub_df = degs_df.copy()

    if sub_df.empty:
        sys.exit(f"ERROR: No DEGs found for direction='{args.direction}' in {degs_path}.")

    # Preserve Step 1.3 gene_symbol cleanly without column collision on merge
    has_input_symbol = "gene_symbol" in sub_df.columns and gene_col != "gene_symbol"
    if has_input_symbol:
        sub_df = sub_df.rename(columns={"gene_symbol": "_input_gene_symbol"})

    raw_ids = list(dict.fromkeys(sub_df[gene_col].tolist()))
    from_db = detect_id_type(raw_ids)
    query_ids = clean_ensembl_ids(raw_ids) if from_db == "Ensembl" else raw_ids
    sub_df["_query_id"] = clean_ensembl_ids(sub_df[gene_col].tolist()) if from_db == "Ensembl" else sub_df[gene_col]

    print(f"[Step 1.4] Detected ID type: {from_db} | Mapping {len(query_ids):,} {args.direction}-regulated DEGs via UniProtKB (Taxon {taxon_id})...")
    best_hits = query_uniprot_batches(query_ids, from_db, taxon_id)

    # Secondary fallback via official Gene Symbol for any unmapped GeneID/Ensembl rows
    if has_input_symbol and from_db in ("GeneID", "Ensembl"):
        unmapped_rows = sub_df.loc[~sub_df["_query_id"].isin(best_hits)]
        sym_to_qids: dict[str, list[str]] = {}
        noncoding_pat = re.compile(r"^(LOC\d+|LINC\d+|MIR\d+|SNORD\d+|SNORA\d+|RNU\d+|RN7S)", re.IGNORECASE)
        for _, r in unmapped_rows.iterrows():
            sym = str(r["_input_gene_symbol"]).strip()
            qid = str(r["_query_id"]).strip()
            if (
                sym
                and sym.lower() not in ("nan", "none")
                and not re.fullmatch(r"\d+", sym)
                and not noncoding_pat.match(sym)
            ):
                sym_to_qids.setdefault(sym, []).append(qid)
        if sym_to_qids:
            try:
                fb_hits = query_uniprot_batches(list(sym_to_qids.keys()), "Gene_Name", taxon_id)
                for sym_key, parsed_entry in fb_hits.items():
                    for qid in sym_to_qids.get(sym_key, []):
                        if qid not in best_hits:
                            best_hits[qid] = parsed_entry
            except Exception as exc:
                warnings_list.append(f"Optional secondary Gene_Name UniProt fallback skipped after retries: {exc}")

    if not best_hits:
        sys.exit(
            f"ERROR: UniProtKB returned 0 Reviewed Swiss-Prot matches for taxon {taxon_id}. "
            f"Check --taxon-id or gene ID format."
        )

    mapped_df = pd.DataFrame.from_dict(best_hits, orient="index")
    mapped_df.index.name = "_query_id"
    mapped_df = mapped_df.reset_index()

    annot_df = sub_df.merge(mapped_df, on="_query_id", how="inner").drop(columns=["_query_id"])
    if has_input_symbol:
        annot_df["gene_symbol"] = np.where(
            annot_df["gene_symbol"].fillna("").astype(str).str.strip() != "",
            annot_df["gene_symbol"],
            annot_df["_input_gene_symbol"],
        )
        annot_df = annot_df.drop(columns=["_input_gene_symbol"])

    annot_df["abs_lfc"] = annot_df["log2FoldChange"].abs()
    annot_df = annot_df.sort_values(by=["padj", "abs_lfc"], ascending=[True, False]).drop(columns=["abs_lfc"])

    # Separate Cell Membrane and Secreted subsets for reporting
    membrane_df = annot_df.loc[annot_df["surface_class"] == "Cell_Membrane"].copy()
    secreted_df = annot_df.loc[annot_df["surface_class"] == "Secreted_Extracellular"].copy()

    # Apply target_mode and target_class filtering
    if args.target_mode == "surfaceome":
        if args.target_class == "membrane_only":
            targets_df = membrane_df.copy()
        elif args.target_class == "secreted_only":
            targets_df = secreted_df.copy()
        else:
            targets_df = annot_df.loc[annot_df["is_surface_accessible"]].copy()

        if targets_df.empty:
            warnings_list.append(
                f"No targets matched target_mode='surfaceome' with target_class='{args.target_class}'; falling back to all annotated DEGs."
            )
            targets_df = annot_df.copy()
    else:
        targets_df = annot_df.copy()

    # Export CSVs
    annot_csv = tables_dir / "step1_4_annotated_degs.csv"
    targets_csv = tables_dir / "step1_4_prioritized_surface_targets.csv"
    fasta_path = tables_dir / "step1_4_target_proteins.fasta"

    annot_df.drop(columns=["sequence"]).to_csv(annot_csv, index=False)
    targets_df.drop(columns=["sequence"]).to_csv(targets_csv, index=False)

    # Export Stage 2 Handoff FASTA
    export_df = targets_df.head(args.max_fasta) if (args.max_fasta is not None and args.max_fasta > 0) else targets_df
    fasta_records = []
    for _, row in export_df.iterrows():
        seq = str(row["sequence"]).strip()
        if not seq:
            continue
        sym = row["gene_symbol"] or row[gene_col]
        header = (
            f">{row['uniprot_id']}|{sym}|loc={row['surface_class']}|"
            f"TM={int(row['transmembrane_helices'])}|log2FC={float(row['log2FoldChange']):.2f}"
        )
        wrapped = "\n".join(seq[k : k + 60] for k in range(0, len(seq), 60))
        fasta_records.append(f"{header}\n{wrapped}")
    fasta_path.write_text("\n".join(fasta_records) + ("\n" if fasta_records else ""), encoding="utf-8")

    # Generate 300 DPI PNG + editable SVG Figures
    loc_fig = "step1_4_subcellular_localization.png"
    loc_svg = "step1_4_subcellular_localization.svg"
    top_fig = "step1_4_top_surface_targets.png"
    top_svg = "step1_4_top_surface_targets.svg"
    cap_loc = plot_localization_summary(annot_df, figures_dir / loc_fig, figures_dir / loc_svg, args.direction)
    cap_top = plot_top_targets(targets_df, figures_dir / top_fig, figures_dir / top_svg, args.target_mode, args.target_class, gene_col)
    merge_captions(figures_dir, {loc_fig: cap_loc, top_fig: cap_top})

    n_input = len(query_ids)
    n_mapped = len(annot_df)
    n_membrane = len(membrane_df)
    n_secreted = len(secreted_df)
    n_surface_total = n_membrane + n_secreted

    top_5_targets = [
        f"{r['gene_symbol'] or r[gene_col]} ({r['uniprot_id']})"
        for _, r in targets_df.head(5).iterrows()
    ]
    top_5_membrane = format_target_records(membrane_df, gene_col, k=5)
    top_5_secreted = format_target_records(secreted_df, gene_col, k=5)

    qc_status = "PASS" if len(fasta_records) > 0 else "WARN"
    metrics = {
        "step": "1.4_target_annotation_surfaceome_prioritization",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 04_target_prioritization.py. Do not manually edit.",
        "scientific_methods": {
            "annotation_database": "UniProtKB Reviewed (Swiss-Prot) canonical entries via official REST API",
            "surfaceome_classification": "Subcellular localization (Cell membrane / Plasma membrane / Secreted / Extracellular / GPI-anchor) + topology features (Transmembrane helices, Signal peptide)",
            "target_mode": args.target_mode,
            "target_class": args.target_class,
        },
        "inputs": {
            "degs_file": str(degs_path),
            "detected_id_type": from_db,
            "direction_filter": args.direction,
            "target_class": args.target_class,
            "taxon_id": taxon_id,
            "input_degs_count": n_input,
            "max_fasta_cap": args.max_fasta if (args.max_fasta is not None and args.max_fasta > 0) else "ALL",
        },
        "annotation_stats": {
            "mapped_reviewed_swissprot": n_mapped,
            "unmapped_noncoding_or_trembl_excluded": max(0, n_input - n_mapped),
            "mapping_rate_percent": round((n_mapped / n_input) * 100.0, 2) if n_input else 0.0,
            "cell_membrane_proteins": n_membrane,
            "secreted_extracellular_proteins": n_secreted,
            "total_surface_accessible_targets": n_surface_total,
            "selected_targets_matching_class": len(targets_df),
            "fasta_sequences_exported": len(fasta_records),
            "top_5_prioritized_targets": top_5_targets,
            "top_5_cell_membrane_targets": top_5_membrane,
            "top_5_secreted_targets": top_5_secreted,
        },
        "outputs": {
            "annotated_degs_table": str(annot_csv),
            "prioritized_targets_table": str(targets_csv),
            "stage2_handoff_fasta": str(fasta_path),
            "tables": [str(targets_csv), str(annot_csv)],
            "figures": [loc_fig, top_fig],
            "figure_captions": {loc_fig: cap_loc, top_fig: cap_top},
            "svg_figures": [loc_svg, top_svg],
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("1.4", metrics, run_dir, figure_captions={loc_fig: cap_loc, top_fig: cap_top})
    except Exception as exc:
        metrics["warnings"].append(f"Literature grounding skipped: {exc}")

    metrics_path = metrics_dir / "step1_4_metrics.json"
    summary_path = metrics_dir / "step1_4_summary.md"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    write_step1_4_summary(metrics, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    print(
        f"[Step 1.4] Status: {qc_status} | Mapped: {n_mapped:,}/{n_input:,} Swiss-Prot | "
        f"Membrane: {n_membrane:,} | Secreted: {n_secreted:,} | Exported ({args.target_class}): {len(fasta_records):,}"
    )
    print(f"[Step 1.4] Exported {len(fasta_records)} sequences -> {fasta_path}")
    print(f"[Step 1.4] Metrics -> {metrics_path}")


if __name__ == "__main__":
    main()
