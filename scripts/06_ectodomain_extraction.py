#!/usr/bin/env python3
"""
Stage 2 / Step 2.1a: Sequence QC, UniProt Topology & Extracellular Ectodomain Extraction
100% Pure-Python, Zero-R, Deterministic Immunoinformatics Engine.

Single Responsibility:
  1. Ingest all qualifying target proteins from Stage 1 FASTA (no arbitrary cap) or direct FASTA/UniProt IDs.
  2. Perform strict Sequence QC (deduplication, length >= 30 aa, non-standard AA <= 5%).
  3. Query official UniProtKB REST API for exact Signal, Propeptide, Transmembrane,
     Topological domain (Extracellular), and N-linked Glycosylation coordinates.
  4. Extract exposed extracellular ectodomains/loops (>= min_ectodomain_len).
  5. Never fabricate missing topology coordinates (marks unverified and excludes by default).
"""

import argparse
import json
import re
import sys
import time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import requests
from Bio import SeqIO

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
UNIPROT_ACC_RE = re.compile(
    r"\b([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b"
)


def extract_uniprot_id(header: str) -> str | None:
    parts = header.split("|")
    if len(parts) >= 2 and UNIPROT_ACC_RE.fullmatch(parts[1].strip()):
        return parts[1].strip()
    m = UNIPROT_ACC_RE.search(header)
    return m.group(1) if m else None


def fetch_uniprot_entry(accession: str, retries: int = 3) -> dict[str, Any] | None:
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=30)
            if resp.status_code == 200:
                return resp.json()
            if resp.status_code == 404:
                return None
        except requests.RequestException:
            pass
        time.sleep(0.5 * (attempt + 1))
    return None


def parse_uniprot_topology(entry: dict[str, Any], full_seq: str, min_ecto_len: int) -> dict[str, Any]:
    seq_len = len(full_seq)
    gene_name = ""
    genes = entry.get("genes", [])
    if genes and "geneName" in genes[0]:
        gene_name = genes[0]["geneName"].get("value", "")

    ensembl_gene_id = ""
    for xref in entry.get("uniProtKBCrossReferences", []):
        if xref.get("database") == "Ensembl":
            for prop in xref.get("properties", []):
                if prop.get("key") == "GeneId" and prop.get("value", "").startswith("ENSG"):
                    ensembl_gene_id = prop["value"].split(".")[0]
                    break
        if ensembl_gene_id:
            break

    tm_regions: list[tuple[int, int]] = []
    ecto_regions: list[tuple[int, int]] = []
    signal_regions: list[tuple[int, int]] = []
    uniprot_glyc_positions: list[int] = []

    for feat in entry.get("features", []):
        ftype = feat.get("type", "")
        desc = feat.get("description", "")
        loc = feat.get("location", {})
        start = loc.get("start", {}).get("value")
        end = loc.get("end", {}).get("value")
        if start is None or end is None:
            continue
        start, end = int(start), int(end)

        if ftype == "Transmembrane":
            tm_regions.append((start, end))
        elif ftype == "Topological domain":
            if "extracellular" in desc.lower() or "lumenal" in desc.lower():
                ecto_regions.append((start, end))
        elif ftype in ("Signal", "Propeptide"):
            signal_regions.append((start, end))
        elif ftype == "Glycosylation" and "n-linked" in desc.lower():
            uniprot_glyc_positions.append(start)

    is_secreted_comment = False
    for comment in entry.get("comments", []):
        if comment.get("commentType") == "SUBCELLULAR LOCATION":
            for sl in comment.get("subcellularLocations", []):
                loc_val = sl.get("location", {}).get("value", "").lower()
                if "secreted" in loc_val:
                    is_secreted_comment = True

    tm_count = len(tm_regions)
    extracted_segments: list[tuple[int, int, str]] = []

    if tm_count == 1:
        topo_class = "Single-pass membrane"
        for s, e in ecto_regions:
            sub = full_seq[s - 1 : e]
            if len(sub) >= min_ecto_len:
                extracted_segments.append((s, e, sub))
    elif tm_count > 1:
        topo_class = f"Multi-pass membrane ({tm_count} TM)"
        for s, e in ecto_regions:
            sub = full_seq[s - 1 : e]
            if len(sub) >= min_ecto_len:
                extracted_segments.append((s, e, sub))
    elif is_secreted_comment or (len(signal_regions) > 0 and tm_count == 0):
        topo_class = "Secreted / SASP"
        mature_start = max((e for _, e in signal_regions), default=0) + 1
        if mature_start <= seq_len:
            sub = full_seq[mature_start - 1 :]
            if len(sub) >= min_ecto_len:
                extracted_segments.append((mature_start, seq_len, sub))
    else:
        topo_class = "Intracellular / Non-TM"

    uniprot_glyc_in_ecto = sum(
        1 for pos in uniprot_glyc_positions
        if any(s <= pos <= e for s, e, _ in extracted_segments)
    )

    excluded_positions: set[int] = set()
    for s, e in tm_regions + signal_regions:
        excluded_positions.update(range(s, e + 1))
    ecto_positions: set[int] = set()
    for s, e, _ in extracted_segments:
        ecto_positions.update(range(s, e + 1))
    tm_sp_overlap_aa = len(ecto_positions & excluded_positions)

    return {
        "gene": gene_name,
        "ensembl_gene_id": ensembl_gene_id,
        "topology_class": topo_class,
        "tm_count": tm_count,
        "segments": extracted_segments,
        "uniprot_glyc_in_ecto": uniprot_glyc_in_ecto,
        "tm_sp_overlap_aa": tm_sp_overlap_aa,
    }


def count_nglyc_motifs(seq: str) -> int:
    return len(re.findall(r"N[^P][ST]", seq))


def plot_ectodomain_overview(df: pd.DataFrame, out_path: Path) -> bool:
    if df.empty:
        return False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=300)

    # Panel A: Topology Class Breakdown
    topo_counts = df["topology_class"].value_counts()
    colors = ["#2563eb", "#7c3aed", "#059669", "#d97706", "#64748b", "#dc2626"]
    bars = ax1.barh(
        topo_counts.index[::-1],
        topo_counts.values[::-1],
        color=colors[: len(topo_counts)],
        edgecolor="#0f172a",
        height=0.6,
    )
    for bar, cnt in zip(bars, topo_counts.values[::-1]):
        ax1.text(
            bar.get_width() + 0.15,
            bar.get_y() + bar.get_height() / 2.0,
            str(cnt), va="center", ha="left", fontsize=9.5, fontweight="bold",
        )
    ax1.set_xlabel("Protein Count", fontsize=10, fontweight="bold")
    ax1.set_title("A. UniProtKB Membrane Topology Breakdown", fontsize=11, fontweight="bold", pad=10)
    ax1.set_xlim(0, max(topo_counts.values) * 1.2 + 1)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Passed Ectodomain Lengths & Glycosylation Shielding
    passed = df[df["status"] == "PASS"].sort_values("ectodomain_len", ascending=True).tail(25)
    if not passed.empty:
        labels = [f"{r['gene'] or r['uniprot_id']}" for _, r in passed.iterrows()]
        bar_colors = ["#ef4444" if flag else "#10b981" for flag in passed["glyc_shield_flag"]]
        ax2.barh(labels, passed["ectodomain_len"], color=bar_colors, edgecolor="#0f172a", height=0.62)
        for i, (_, r) in enumerate(passed.iterrows()):
            ax2.text(
                r["ectodomain_len"] + max(5, passed["ectodomain_len"].max() * 0.02),
                i, f"{int(r['ectodomain_len'])} aa ({int(r['nglyc_motif_count'])} N-glyc)",
                va="center", ha="left", fontsize=8,
            )
        ax2.set_xlim(0, passed["ectodomain_len"].max() * 1.38 + 20)
        from matplotlib.patches import Patch
        ax2.legend(
            handles=[
                Patch(facecolor="#10b981", edgecolor="#0f172a", label="Low Glycosylation (<=5 / 100 aa)"),
                Patch(facecolor="#ef4444", edgecolor="#0f172a", label="Heavily Shielded (>5 / 100 aa)"),
            ],
            fontsize=8, loc="lower right",
        )
    else:
        ax2.text(0.5, 0.5, "No passed ectodomains to display", ha="center", va="center", transform=ax2.transAxes)

    ax2.set_xlabel("Extracted Ectodomain Length (aa)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Passed Extracellular Ectodomains", fontsize=11, fontweight="bold", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True


def main():
    parser = argparse.ArgumentParser(
        description="Step 2.1a: Sequence QC, UniProt Topology & Extracellular Ectodomain Extraction."
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--fasta", default=None, help="Input FASTA (auto-detects tables/step1_4_target_proteins.fasta if omitted)")
    parser.add_argument("--uniprot-ids", default=None, help="Comma-separated UniProt IDs for direct Mode B runs")
    parser.add_argument("--min-ectodomain-len", type=int, default=20, help="Minimum ectodomain/loop length in aa (default: 20)")
    parser.add_argument("--include-secreted", action="store_true", help="Include Secreted / SASP proteins (default: membrane-only)")
    parser.add_argument("--allow-unverified-topology", action="store_true", help="Allow custom FASTA without UniProt topology verification")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    warnings_list: list[str] = []
    input_records: list[dict[str, Any]] = []

    if args.uniprot_ids:
        raw_ids = [x.strip() for x in args.uniprot_ids.split(",") if x.strip()]
        print(f"[Step 2.1a] Fetching {len(raw_ids)} UniProt accessions...")
        for acc in raw_ids:
            entry = fetch_uniprot_entry(acc)
            if not entry:
                warnings_list.append(f"UniProt accession '{acc}' could not be fetched.")
                continue
            seq = entry.get("sequence", {}).get("value", "")
            input_records.append({"header": f"sp|{acc}", "uniprot_id": acc, "seq": seq, "entry": entry})
    else:
        fasta_path = Path(args.fasta) if args.fasta else (tables_dir / "step1_4_target_proteins.fasta")
        if not fasta_path.exists():
            sys.exit(f"ERROR: Input FASTA not found at '{fasta_path}'. Provide --fasta or --uniprot-ids.")
        print(f"[Step 2.1a] Loading sequences from {fasta_path}...")
        for rec in SeqIO.parse(str(fasta_path), "fasta"):
            uid = extract_uniprot_id(rec.description)
            input_records.append({"header": rec.description, "uniprot_id": uid, "seq": str(rec.seq), "entry": None})

    if not input_records:
        sys.exit("ERROR: No valid input protein sequences found.")

    seen_seqs: set[str] = set()
    rows: list[dict[str, Any]] = []
    passed_fasta: list[tuple[str, str]] = []

    for rec in input_records:
        raw_seq = rec["seq"].strip().upper().rstrip("*")
        uid = rec["uniprot_id"] or ""
        header = rec["header"]

        if raw_seq in seen_seqs:
            continue
        seen_seqs.add(raw_seq)

        non_std = sum(1 for aa in raw_seq if aa not in STANDARD_AA)
        non_std_frac = non_std / len(raw_seq) if raw_seq else 1.0
        qc_pass = len(raw_seq) >= 30 and non_std_frac <= 0.05

        row: dict[str, Any] = {
            "uniprot_id": uid or "CUSTOM",
            "gene": "",
            "ensembl_gene_id": "",
            "full_len": len(raw_seq),
            "qc_pass": qc_pass,
            "topology_class": "Unknown",
            "tm_count": 0,
            "ectodomain_coords": "",
            "ectodomain_len": 0,
            "tm_sp_overlap_aa": 0,
            "nglyc_motif_count": 0,
            "uniprot_nglyc_count": 0,
            "nglyc_density_per_100aa": 0.0,
            "glyc_shield_flag": False,
            "status": "FAIL",
            "reason": "",
        }

        if not qc_pass:
            row["reason"] = f"Sequence QC fail (len={len(raw_seq)}, non_std={non_std_frac:.1%})"
            rows.append(row)
            continue

        entry = rec["entry"]
        if uid and entry is None:
            entry = fetch_uniprot_entry(uid)

        if entry:
            topo = parse_uniprot_topology(entry, raw_seq, args.min_ectodomain_len)
            row["gene"] = topo["gene"]
            row["ensembl_gene_id"] = topo["ensembl_gene_id"]
            row["topology_class"] = topo["topology_class"]
            row["tm_count"] = topo["tm_count"]
            row["uniprot_nglyc_count"] = topo["uniprot_glyc_in_ecto"]
            row["tm_sp_overlap_aa"] = topo["tm_sp_overlap_aa"]
            segments = topo["segments"]
            if row["tm_sp_overlap_aa"] > 0:
                warnings_list.append(
                    f"{row['gene'] or row['uniprot_id']}: Extracted ectodomain overlaps TM/Signal/Propeptide by {row['tm_sp_overlap_aa']} aa."
                )
        else:
            row["topology_class"] = "topology_unverified"
            warnings_list.append(f"{header[:40]}: UniProt topology unavailable.")
            segments = [(1, len(raw_seq), raw_seq)] if args.allow_unverified_topology else []

        if not segments:
            row["reason"] = f"No verified exposed ectodomain >= {args.min_ectodomain_len} aa ({row['topology_class']})"
            rows.append(row)
            continue

        segments.sort(key=lambda x: len(x[2]), reverse=True)
        ecto_seq = "".join(seg[2] for seg in segments)
        ecto_coords = ";".join(f"{s}-{e}" for s, e, _ in segments)
        row["ectodomain_coords"] = ecto_coords
        row["ectodomain_len"] = len(ecto_seq)

        nglyc_cnt = count_nglyc_motifs(ecto_seq)
        nglyc_dens = round((nglyc_cnt / len(ecto_seq)) * 100.0, 2)
        row["nglyc_motif_count"] = nglyc_cnt
        row["nglyc_density_per_100aa"] = nglyc_dens
        row["glyc_shield_flag"] = nglyc_dens > 5.0

        reasons = []
        if row["topology_class"] == "Secreted / SASP" and not args.include_secreted:
            reasons.append("Secreted/SASP excluded (use --include-secreted to include)")
        if row["topology_class"] == "Intracellular / Non-TM":
            reasons.append("Intracellular / non-surface protein")
        if row["topology_class"] == "topology_unverified" and not args.allow_unverified_topology:
            reasons.append("UniProt topology unverified")

        if not reasons:
            row["status"] = "PASS"
            row["reason"] = "Verified exposed ectodomain extracted"
            fasta_hdr = (
                f"{row['uniprot_id']}|{row['gene'] or 'NA'}|"
                f"ensg={row['ensembl_gene_id'] or 'NA'}|ecto={ecto_coords}|len={len(ecto_seq)}"
                f"|glyc_shield={row['glyc_shield_flag']}"
            )
            passed_fasta.append((fasta_hdr, ecto_seq))
        else:
            row["status"] = "FAIL"
            row["reason"] = "; ".join(reasons)

        rows.append(row)

    df = pd.DataFrame(rows)
    csv_path = tables_dir / "step2_1a_ectodomains.csv"
    df.to_csv(csv_path, index=False)

    fasta_out = tables_dir / "step2_1a_ectodomains.fasta"
    with open(fasta_out, "w", encoding="utf-8") as f:
        for hdr, seq in passed_fasta:
            f.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")

    fig_list: list[str] = []
    captions_path = figures_dir / "captions.json"
    captions = {}
    if captions_path.exists():
        try:
            with open(captions_path, "r", encoding="utf-8") as f:
                captions = json.load(f)
        except json.JSONDecodeError:
            captions = {}

    fig_path = figures_dir / "step2_1a_ectodomain_overview.png"
    if plot_ectodomain_overview(df, fig_path):
        fig_list.append(str(fig_path))
        captions[fig_path.name] = (
            "Step 2.1a UniProtKB Topology & Extracellular Ectodomain Extraction. "
            "(A) Membrane topology breakdown of candidate proteins; "
            "(B) Extracted extracellular ectodomain lengths and N-linked glycosylation shielding flags."
        )
    with open(captions_path, "w", encoding="utf-8") as f:
        json.dump(captions, f, indent=2)

    n_passed = len(passed_fasta)
    qc_status = "PASS" if n_passed >= 1 else "WARN"
    if n_passed == 0:
        warnings_list.append("0 ectodomains passed Step 2.1a. Check input FASTA or flags.")

    metrics = {
        "step": "2.1a_ectodomain_extraction",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 06_ectodomain_extraction.py. Do not manually edit.",
        "parameters": {
            "min_ectodomain_len": args.min_ectodomain_len,
            "include_secreted": args.include_secreted,
            "allow_unverified_topology": args.allow_unverified_topology,
        },
        "counts": {
            "input_unique_proteins": len(df),
            "qc_passed": int(df["qc_pass"].sum()) if not df.empty else 0,
            "ectodomains_extracted": n_passed,
            "tm_sp_overlap_count": int((df["tm_sp_overlap_aa"] > 0).sum()) if not df.empty else 0,
        },
        "topology_breakdown": df["topology_class"].value_counts().to_dict() if not df.empty else {},
        "outputs": {
            "ectodomains_csv": str(csv_path),
            "ectodomains_fasta": str(fasta_out),
            "tables": [str(csv_path)],
            "figures": fig_list,
        },
        "warnings": warnings_list,
    }

    metrics_path = metrics_dir / "step2_1a_metrics.json"
    with open(metrics_path, "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2)

    print(f"[Step 2.1a] COMPLETE ({qc_status}): {n_passed}/{len(df)} ectodomains extracted.")
    print(f"  - Table:   {csv_path}")
    print(f"  - FASTA:   {fasta_out}")
    print(f"  - Metrics: {metrics_path}")


if __name__ == "__main__":
    main()