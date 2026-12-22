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
  6. Tier 2 secreted targets (B-09) are carried through BY DEFAULT: secreted
     TAAs / SASP factors are legitimate vaccine antigens, so silently dropping
     them (the old membrane-only default) changed the biology downstream.
     Their mature secreted sequence (signal peptide removed) is extracted as
     the ectodomain-equivalent segment, labelled tier2_secreted; downstream
     safety screening decides their fate. --exclude-secreted is the explicit,
     counted opt-out (--include-secreted remains accepted for compatibility).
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

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from stage2_schema import attach_stage2_telemetry
from exit_codes import EXIT_CODE_EPILOG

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


def parse_header_tier(header: str) -> str:
    """Stage 1 tier label from a handoff FASTA header (tier=Tier_2_Secreted)."""
    m = re.search(r"(?:^|\|)tier=([^|\s]+)", header or "")
    return m.group(1).strip() if m else ""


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


def parse_uniprot_topology(
    entry: dict[str, Any], full_seq: str, min_ecto_len: int, header_hint: str = ""
) -> dict[str, Any]:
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
    propeptide_regions: list[tuple[int, int]] = []
    chain_regions: list[tuple[int, int]] = []
    uniprot_glyc_positions: list[int] = []
    is_gpi_anchored = "gpi_surface" in header_hint.lower()

    for kw in entry.get("keywords", []) or []:
        kw_id = str(kw.get("id", "")).upper()
        kw_name = str(kw.get("name", "")).lower()
        if kw_id == "KW-0336" or "gpi-anchor" in kw_name or "gpi anchor" in kw_name:
            is_gpi_anchored = True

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
        elif ftype == "Signal":
            signal_regions.append((start, end))
        elif ftype == "Propeptide":
            propeptide_regions.append((start, end))
        elif ftype == "Chain":
            chain_regions.append((start, end))
        elif ftype == "Lipidation" and ("gpi-anchor" in desc.lower() or "gpi anchor" in desc.lower()):
            is_gpi_anchored = True
        elif ftype == "Glycosylation" and "n-linked" in desc.lower():
            uniprot_glyc_positions.append(start)

    is_secreted_comment = False
    for comment in entry.get("comments", []):
        if comment.get("commentType") == "SUBCELLULAR LOCATION":
            for sl in comment.get("subcellularLocations", []):
                loc_obj = sl.get("location", {}) or {}
                loc_val = str(loc_obj.get("value", "")).lower()
                loc_id = str(loc_obj.get("id", "")).upper()
                if "secreted" in loc_val:
                    is_secreted_comment = True
                if "gpi-anchor" in loc_val or "gpi anchor" in loc_val or loc_id == "SL-9902":
                    is_gpi_anchored = True
                top_obj = sl.get("topology", {}) or {}
                top_val = str(top_obj.get("value", "")).lower()
                top_id = str(top_obj.get("id", "")).upper()
                if "gpi-anchor" in top_val or "gpi anchor" in top_val or top_id == "SL-9902":
                    is_gpi_anchored = True

    tm_count = len(tm_regions)
    extracted_segments: list[tuple[int, int, str]] = []
    excluded_regions_list = tm_regions + signal_regions + propeptide_regions

    if is_gpi_anchored and tm_count == 0:
        topo_class = "GPI_Surface_Ectodomain"
        if chain_regions:
            cs, ce = max(chain_regions, key=lambda r: r[1] - r[0])
            mature_start, mature_end = cs, ce
        else:
            mature_start = max((e for _, e in signal_regions), default=0) + 1
            c_term_propeps = [s for s, e in propeptide_regions if s > mature_start and e >= seq_len - 5]
            mature_end = (min(c_term_propeps) - 1) if c_term_propeps else seq_len
            # Also handle N-terminal propeptide if present
            n_term_propeps = [e for s, e in propeptide_regions if s <= mature_start + 5 and e < mature_end]
            if n_term_propeps:
                mature_start = max(mature_start, max(n_term_propeps) + 1)
        if mature_start <= mature_end <= seq_len:
            sub = full_seq[mature_start - 1 : mature_end]
            if len(sub) >= min_ecto_len:
                extracted_segments.append((mature_start, mature_end, sub))
    elif tm_count == 1:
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
        # B-09: mature secreted sequence = signal peptide removed (plus a
        # contiguous N-terminal propeptide). Without a verified signal
        # peptide the mature N-terminus is unknown, so no segment is
        # fabricated; the caller counts/logs it as unprocessable.
        if signal_regions:
            mature_start = max(e for _, e in signal_regions) + 1
            for ps, pe in sorted(propeptide_regions):
                if ps <= mature_start + 5 and pe >= mature_start:
                    mature_start = max(mature_start, pe + 1)
            if mature_start <= seq_len:
                sub = full_seq[mature_start - 1 :]
                if len(sub) >= min_ecto_len:
                    extracted_segments.append((mature_start, seq_len, sub))
    else:
        topo_class = "Intracellular / Non-TM"

    if topo_class == "Secreted / SASP":
        segment_type = "tier2_secreted_mature"
    elif topo_class == "GPI_Surface_Ectodomain":
        segment_type = "gpi_ectodomain"
    elif "membrane" in topo_class:
        segment_type = "ectodomain"
    else:
        segment_type = "none"

    uniprot_glyc_in_ecto = sum(
        1 for pos in uniprot_glyc_positions
        if any(s <= pos <= e for s, e, _ in extracted_segments)
    )

    excluded_positions: set[int] = set()
    for s, e in excluded_regions_list:
        excluded_positions.update(range(s, e + 1))
    ecto_positions: set[int] = set()
    for s, e, _ in extracted_segments:
        ecto_positions.update(range(s, e + 1))
    tm_sp_overlap_aa = len(ecto_positions & excluded_positions)

    return {
        "gene": gene_name,
        "ensembl_gene_id": ensembl_gene_id,
        "topology_class": topo_class,
        "topology_type": topo_class,
        "tm_count": tm_count,
        "segments": extracted_segments,
        "uniprot_glyc_positions": uniprot_glyc_positions,
        "excluded_positions": excluded_positions,
        "uniprot_glyc_in_ecto": uniprot_glyc_in_ecto,
        "tm_sp_overlap_aa": tm_sp_overlap_aa,
        "segment_type": segment_type,
        "is_secreted": topo_class == "Secreted / SASP",
        "has_signal_peptide": bool(signal_regions),
        "signal_regions": signal_regions,
    }


def count_nglyc_motifs(seq: str) -> int:
    return len(re.findall(r"N[^P][ST]", seq))


def plot_ectodomain_overview(df: pd.DataFrame, out_path: Path) -> bool:
    if df.empty:
        return False

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.0, 4.8), dpi=300)

    # Panel A: Protein-level Topology Class Breakdown (deduplicate multi-segment parents)
    prot_df = df.drop_duplicates(subset=["uniprot_id", "parent_gene"]) if "parent_gene" in df.columns else df
    topo_counts = prot_df["topology_class"].value_counts()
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
    ax1.set_xlabel("Parent Protein Count", fontsize=10, fontweight="bold")
    ax1.set_title("A. UniProtKB Membrane Topology Breakdown", fontsize=11, fontweight="bold", pad=10)
    ax1.set_xlim(0, max(topo_counts.values) * 1.2 + 1)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Passed Ectodomain Segment Lengths & Glycosylation Shielding
    passed = df[df["status"] == "PASS"].sort_values("ectodomain_len", ascending=True).tail(25)
    if not passed.empty:
        labels = [
            f"{r.get('segment_id') or r['gene'] or r['uniprot_id']} ({r['ectodomain_coords']})"
            for _, r in passed.iterrows()
        ]
        bar_colors = ["#ef4444" if flag else "#10b981" for flag in passed["glyc_shield_flag"]]
        ax2.barh(labels, passed["ectodomain_len"], color=bar_colors, edgecolor="#0f172a", height=0.62)
        for i, (_, r) in enumerate(passed.iterrows()):
            ax2.text(
                r["ectodomain_len"] + max(5, passed["ectodomain_len"].max() * 0.02),
                i, f"{int(r['ectodomain_len'])} aa ({int(r['nglyc_motif_count'])} N-glyc)",
                va="center", ha="left", fontsize=8,
            )
        ax2.set_xlim(0, passed["ectodomain_len"].max() * 1.42 + 20)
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

    ax2.set_xlabel("Extracted Ectodomain Segment Length (aa)", fontsize=10, fontweight="bold")
    ax2.set_title("B. Independent Extracellular Segments (No Concatenation)", fontsize=11, fontweight="bold", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True



def resolve_input_fasta(run_dir: Path, tables_dir: Path, include_secreted: bool):
    """S-03: resolve Stage 1 handoff FASTA without silently dropping
    Tier-2 secreted targets. Default is the combined Tier1+Tier2 handoff.
    A legacy Tier-1-only recommended_fasta (pre-fix senolytic handoffs) is
    overridden to the combined file when secreted inclusion is on, with a
    loud warning carrying the Tier-2 count; if the combined file is
    missing, the warning states exactly how many Tier-2 parents are being
    excluded. Returns (fasta_path, warnings)."""
    warnings: list[str] = []
    combined = tables_dir / "step1_4_target_proteins.fasta"
    fasta_path = combined
    handoff_path = run_dir / "stage1_handoff.json"
    if handoff_path.exists():
        try:
            targets = (json.loads(handoff_path.read_text(encoding="utf-8")).get("targets") or {})
        except Exception:
            targets = {}
        tier2_count = int(targets.get("tier2_count") or 0)
        def _resolve(raw):
            if not raw:
                return None
            rp = Path(str(raw))
            if rp.exists():
                return rp
            alt = tables_dir / rp.name
            return alt if alt.exists() else None
        combined_handoff = _resolve(targets.get("combined_handoff_fasta")) or (combined if combined.exists() else None)
        recommended = _resolve(targets.get("recommended_fasta"))
        if include_secreted and tier2_count > 0:
            if combined_handoff is not None:
                if recommended is not None and recommended != combined_handoff:
                    warnings.append(
                        f"S-03: handoff recommended_fasta is Tier-1-only; using combined "
                        f"Tier1+Tier2 handoff instead so {tier2_count} Tier-2 secreted "
                        f"target(s) are not silently dropped."
                    )
                fasta_path = combined_handoff
            elif recommended is not None:
                warnings.append(
                    f"S-03 WARNING: combined Tier1+Tier2 handoff FASTA missing; falling back to "
                    f"Tier-1-only recommended_fasta, EXCLUDING {tier2_count} Tier-2 secreted "
                    f"target(s). Re-run Step 1.4/handoff or pass --fasta explicitly."
                )
                fasta_path = recommended
        elif recommended is not None:
            fasta_path = recommended
            if tier2_count > 0 and not include_secreted:
                warnings.append(
                    f"Tier-2 secreted targets excluded by explicit --exclude-secreted "
                    f"({tier2_count} parent(s) in handoff)."
                )
    return fasta_path, warnings


def main() -> int:
    start_time = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Step 2.1a: Sequence QC, UniProt Topology & Extracellular Ectodomain Extraction.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--fasta", default=None, help="Input FASTA (auto-detects tables/step1_4_target_proteins.fasta if omitted)")
    parser.add_argument("--uniprot-ids", default=None, help="Comma-separated UniProt IDs for direct Mode B runs")
    parser.add_argument("--min-ectodomain-len", type=int, default=20, help="Minimum ectodomain/loop length in aa (default: 20)")
    parser.add_argument("--include-secreted", action="store_true", help="Include Tier 2 Secreted / SASP proteins as mature secreted segments (DEFAULT since B-09 fix; kept for backward compatibility)")
    parser.add_argument("--exclude-secreted", action="store_true", help="Explicit opt-out: exclude Tier 2 Secreted / SASP proteins (counted in metrics tier_counts; default is to include them for downstream safety screening)")
    parser.add_argument("--allow-unverified-topology", action="store_true", help="Allow custom FASTA without UniProt topology verification")
    args = parser.parse_args()
    if args.include_secreted and args.exclude_secreted:
        parser.error("--include-secreted and --exclude-secreted are mutually exclusive")
    # B-09: secreted Tier 2 targets are included unless explicitly excluded.
    include_secreted = not args.exclude_secreted

    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    warnings_list: list[str] = []
    info_notes: list[str] = []
    input_records: list[dict[str, Any]] = []
    selected_fasta_str = ""

    def _fail_with_metrics(message: str, handoff_status: str) -> None:
        """Write FAILED metrics/run-state + empty outputs, then exit non-zero.

        An empty Stage 1 handoff (B-08) must be detectable downstream from
        metrics/run-state alone, not only from a missing file or traceback.
        """
        empty_csv = tables_dir / "step2_1a_ectodomains.csv"
        empty_fasta = tables_dir / "step2_1a_ectodomains.fasta"
        pd.DataFrame(columns=[
            "segment_id", "parent_gene", "gene", "uniprot_id", "surface_tier",
            "segment_type", "topology_class", "status", "reason",
        ]).to_csv(empty_csv, index=False)
        empty_fasta.write_text("", encoding="utf-8")
        metrics = {
            "step": "2.1a_ectodomain_extraction",
            "qc_status": "FAILED",
            "handoff_status": handoff_status,
            "error_message": message,
            "parameters": {
                "input_fasta": selected_fasta_str,
                "min_ectodomain_len": args.min_ectodomain_len,
                "include_secreted": include_secreted,
                "exclude_secreted": bool(args.exclude_secreted),
                "allow_unverified_topology": args.allow_unverified_topology,
            },
            "counts": {"input_unique_proteins": 0, "ectodomain_segments_extracted": 0},
            "tier_counts": {
                "tier1_input_parents": 0, "tier2_secreted_input_parents": 0,
                "tier1_passed_parents": 0, "tier2_secreted_passed_parents": 0,
                "tier2_secreted_excluded_by_flag_parents": 0,
                "tier2_secreted_unprocessable_parents": 0,
            },
            "outputs": {"ectodomains_csv": str(empty_csv), "ectodomains_fasta": str(empty_fasta),
                        "tables": [str(empty_csv)], "figures": []},
            "warnings": sorted(set(warnings_list + [message])),
            "info_notes": [],
        }
        attach_stage2_telemetry(metrics, start_time, fallbacks_used=[], step_id="step2_1a",
                                run_dir=run_dir, summary=message, status="FAILED")
        with open(metrics_dir / "step2_1a_metrics.json", "w", encoding="utf-8") as f:
            json.dump(metrics, f, indent=2)
        sys.exit(f"ERROR: {message}")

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
        if args.fasta:
            fasta_path = Path(args.fasta)
            if "tier1" in fasta_path.name.lower() and include_secreted:
                warnings_list.append(
                    "S-03 WARNING: explicit --fasta looks Tier-1-only while secreted "
                    "inclusion is on; Tier-2 secreted targets in the handoff will not "
                    "enter Step 2.1a unless the combined FASTA is supplied."
                )
        else:
            fasta_path, handoff_warnings = resolve_input_fasta(run_dir, tables_dir, include_secreted)
            warnings_list.extend(handoff_warnings)
            for w in handoff_warnings:
                print(f"[Step 2.1a] {w}")
            print(f"[Step 2.1a] Using Stage 1 handoff FASTA: {fasta_path}")
        if not fasta_path.exists():
            selected_fasta_str = str(fasta_path)
            _fail_with_metrics(
                f"Input FASTA not found at '{fasta_path}'. Provide --fasta or --uniprot-ids.",
                "FAILED_INPUT_FASTA_MISSING",
            )
        selected_fasta_str = str(fasta_path)
        print(f"[Step 2.1a] Loading sequences from {fasta_path}...")
        for rec in SeqIO.parse(str(fasta_path), "fasta"):
            uid = extract_uniprot_id(rec.description)
            input_records.append({"header": rec.description, "uniprot_id": uid, "seq": str(rec.seq), "entry": None})

    if not input_records:
        _fail_with_metrics(
            "No valid input protein sequences found (empty Stage 1 handoff? "
            "see Step 1.4 handoff_status). Refusing to fabricate segments.",
            "FAILED_EMPTY_INPUT",
        )

    seen_seqs: set[str] = set()
    rows: list[dict[str, Any]] = []
    passed_fasta: list[tuple[str, str]] = []
    input_proteins_count = 0
    duplicate_sequences_skipped = 0

    for rec in input_records:
        raw_seq = rec["seq"].strip().upper().rstrip("*")
        uid = rec["uniprot_id"] or ""
        header = rec["header"]

        if raw_seq in seen_seqs:
            duplicate_sequences_skipped += 1
            continue
        seen_seqs.add(raw_seq)
        input_proteins_count += 1

        non_std = sum(1 for aa in raw_seq if aa not in STANDARD_AA)
        non_std_frac = non_std / len(raw_seq) if raw_seq else 1.0
        qc_pass = len(raw_seq) >= 30 and non_std_frac <= 0.05

        hdr_parts = [p.strip() for p in header.split("|") if p.strip()]
        fallback_gene = (
            hdr_parts[1]
            if (len(hdr_parts) >= 2 and hdr_parts[0] == uid and "=" not in hdr_parts[1])
            else (hdr_parts[0].split()[0] if hdr_parts else "")
        )

        base_row: dict[str, Any] = {
            "segment_id": f"{fallback_gene or uid or 'CUSTOM'}_EC0",
            "parent_gene": fallback_gene or uid or "CUSTOM",
            "gene": "",
            "uniprot_id": uid or "CUSTOM",
            "ensembl_gene_id": "",
            "full_len": len(raw_seq),
            "qc_pass": qc_pass,
            "surface_tier": parse_header_tier(header),
            "segment_type": "none",
            "topology_class": "Unknown",
            "topology_type": "Unknown",
            "tm_count": 0,
            "segment_index": 0,
            "segment_count": 0,
            "segment_start": 0,
            "segment_end": 0,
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
            base_row["reason"] = f"Sequence QC fail (len={len(raw_seq)}, non_std={non_std_frac:.1%})"
            rows.append(base_row)
            continue

        entry = rec["entry"]
        if uid and entry is None:
            entry = fetch_uniprot_entry(uid)

        uniprot_glyc_positions: list[int] = []
        excluded_positions: set[int] = set()
        topo: dict[str, Any] = {}
        if entry:
            topo = parse_uniprot_topology(entry, raw_seq, args.min_ectodomain_len, header_hint=header)
            parent_gene = topo["gene"] or fallback_gene or uid or "CUSTOM"
            base_row["gene"] = topo["gene"]
            base_row["parent_gene"] = parent_gene
            base_row["ensembl_gene_id"] = topo["ensembl_gene_id"]
            base_row["topology_class"] = topo["topology_class"]
            base_row["topology_type"] = topo["topology_type"]
            base_row["tm_count"] = topo["tm_count"]
            base_row["segment_type"] = topo.get("segment_type", "none")
            # Preserve the Stage 1 tier label; infer it only for direct
            # FASTA/UniProt-ID inputs that carry no tier= header (B-09).
            if not base_row["surface_tier"]:
                if topo.get("is_secreted"):
                    base_row["surface_tier"] = "Tier_2_Secreted"
                elif topo["topology_class"] in ("GPI_Surface_Ectodomain",) or "membrane" in topo["topology_class"]:
                    base_row["surface_tier"] = "Tier_1_Surface"
                else:
                    base_row["surface_tier"] = "Unknown"
            elif (base_row["surface_tier"] == "Tier_2_Secreted") != bool(topo.get("is_secreted")):
                warnings_list.append(
                    f"{parent_gene} ({base_row['uniprot_id']}): Stage 1 tier "
                    f"'{base_row['surface_tier']}' vs UniProt topology "
                    f"'{topo['topology_class']}' mismatch; tier label preserved, "
                    "topology decides segment extraction."
                )
            segments = list(topo["segments"])
            uniprot_glyc_positions = list(topo.get("uniprot_glyc_positions", []))
            excluded_positions = set(topo.get("excluded_positions", set()))
        else:
            parent_gene = fallback_gene or uid or "CUSTOM"
            base_row["gene"] = fallback_gene
            base_row["parent_gene"] = parent_gene
            base_row["topology_class"] = "topology_unverified"
            base_row["segment_type"] = "unverified_full_length" if args.allow_unverified_topology else "none"
            if not base_row["surface_tier"]:
                base_row["surface_tier"] = "Unknown"
            warnings_list.append(f"{header[:40]}: UniProt topology unavailable.")
            segments = [(1, len(raw_seq), raw_seq)] if args.allow_unverified_topology else []

        if not segments:
            base_row["segment_id"] = f"{parent_gene}_EC0"
            if topo.get("is_secreted") and not topo.get("has_signal_peptide"):
                base_row["reason"] = (
                    "Tier 2 secreted unprocessable: no verified UniProt signal peptide, "
                    "so the mature secreted N-terminus cannot be determined (counted, not dropped)"
                )
            elif topo.get("is_secreted"):
                base_row["reason"] = (
                    f"Tier 2 secreted unprocessable: mature secreted sequence "
                    f"(signal peptide removed) < {args.min_ectodomain_len} aa (counted, not dropped)"
                )
            else:
                base_row["reason"] = f"No verified exposed ectodomain >= {args.min_ectodomain_len} aa ({base_row['topology_class']})"
            rows.append(base_row)
            continue

        # BIO-S2-04: Never concatenate loops; sort by native UniProt start position and emit independently.
        segments.sort(key=lambda x: x[0])
        seg_total = len(segments)
        if seg_total > 1:
            info_notes.append(
                f"{parent_gene} ({base_row['uniprot_id']}): {seg_total} independent extracellular segments exported without concatenation."
            )

        reasons: list[str] = []
        if base_row["topology_class"] == "Secreted / SASP" and not include_secreted:
            reasons.append("Tier 2 secreted excluded by explicit --exclude-secreted opt-out (counted in tier_counts)")
        if base_row["topology_class"] == "Intracellular / Non-TM":
            reasons.append("Intracellular / non-surface protein")
        if base_row["topology_class"] == "topology_unverified" and not args.allow_unverified_topology:
            reasons.append("UniProt topology unverified")

        for seg_idx, (s_pos, e_pos, seg_seq) in enumerate(segments, start=1):
            seg_row = dict(base_row)
            seg_id = f"{parent_gene}_EC{seg_idx}"
            coords_str = f"{s_pos}-{e_pos}"
            seg_overlap = len(set(range(s_pos, e_pos + 1)) & excluded_positions)
            if seg_overlap > 0:
                warnings_list.append(
                    f"{seg_id} ({coords_str}): Extracted ectodomain overlaps TM/Signal/Propeptide by {seg_overlap} aa."
                )

            nglyc_cnt = count_nglyc_motifs(seg_seq)
            nglyc_dens = round((nglyc_cnt / len(seg_seq)) * 100.0, 2) if seg_seq else 0.0
            uniprot_ng = sum(1 for pos in uniprot_glyc_positions if s_pos <= pos <= e_pos)

            seg_row.update(
                {
                    "segment_id": seg_id,
                    "parent_gene": parent_gene,
                    "segment_index": seg_idx,
                    "segment_count": seg_total,
                    "segment_start": s_pos,
                    "segment_end": e_pos,
                    "ectodomain_coords": coords_str,
                    "ectodomain_len": len(seg_seq),
                    "tm_sp_overlap_aa": seg_overlap,
                    "nglyc_motif_count": nglyc_cnt,
                    "uniprot_nglyc_count": uniprot_ng,
                    "nglyc_density_per_100aa": nglyc_dens,
                    "glyc_shield_flag": nglyc_dens > 5.0,
                }
            )

            if not reasons:
                seg_row["status"] = "PASS"
                if seg_row["segment_type"] == "tier2_secreted_mature":
                    seg_row["reason"] = (
                        f"Tier 2 secreted mature segment {seg_idx}/{seg_total} ({coords_str}; "
                        "signal peptide removed) carried for downstream safety screening"
                    )
                else:
                    seg_row["reason"] = f"Verified independent extracellular segment {seg_idx}/{seg_total} ({coords_str})"
                fasta_hdr = (
                    f"{seg_id}|{seg_row['uniprot_id']}|parent_gene={parent_gene}|"
                    f"ensg={seg_row['ensembl_gene_id'] or 'NA'}|ecto={coords_str}|"
                    f"len={len(seg_seq)}|glyc_shield={seg_row['glyc_shield_flag']}|"
                    f"tier={seg_row['surface_tier']}|segment_type={seg_row['segment_type']}"
                )
                passed_fasta.append((fasta_hdr, seg_seq))
            else:
                seg_row["status"] = "FAIL"
                seg_row["reason"] = "; ".join(reasons)

            rows.append(seg_row)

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
    passed_parents = (
        int(df.loc[df["status"] == "PASS", "parent_gene"].nunique())
        if not df.empty and "parent_gene" in df.columns
        else n_passed
    )
    multi_seg_parents = (
        int(df.loc[df["segment_count"] > 1, "parent_gene"].nunique())
        if not df.empty and "segment_count" in df.columns
        else 0
    )
    prot_df = df.drop_duplicates(subset=["uniprot_id", "parent_gene"]) if not df.empty else df
    qc_pass_prots = int(prot_df["qc_pass"].sum()) if not prot_df.empty else 0

    # B-09 tier in/out accounting: every Tier 1/Tier 2 parent entering 2.1a
    # is accounted as passed, explicitly excluded, or unprocessable -- the
    # old default silently FAILed all 128 Tier 2 secreted parents.
    def _parents(mask) -> int:
        if df.empty:
            return 0
        sub = df.loc[mask]
        return int(sub.drop_duplicates(subset=["uniprot_id", "parent_gene"]).shape[0]) if not sub.empty else 0

    if not df.empty:
        is_tier1 = df["surface_tier"] == "Tier_1_Surface"
        is_tier2 = (df["surface_tier"] == "Tier_2_Secreted") | (df["topology_class"] == "Secreted / SASP")
        passed_mask = df["status"] == "PASS"
        excluded_flag_mask = df["reason"].str.contains("--exclude-secreted", na=False)
        tier2_unproc_mask = is_tier2 & ~passed_mask & ~excluded_flag_mask
        tier_counts = {
            "tier1_input_parents": _parents(is_tier1),
            "tier2_secreted_input_parents": _parents(is_tier2),
            "other_or_unknown_tier_input_parents": _parents(~is_tier1 & ~is_tier2),
            "tier1_passed_parents": _parents(is_tier1 & passed_mask),
            "tier2_secreted_passed_parents": _parents(is_tier2 & passed_mask),
            "tier1_passed_segments": int((is_tier1 & passed_mask).sum()),
            "tier2_secreted_passed_segments": int((is_tier2 & passed_mask).sum()),
            "tier2_secreted_excluded_by_flag_parents": _parents(is_tier2 & excluded_flag_mask),
            "tier2_secreted_unprocessable_parents": _parents(tier2_unproc_mask),
            "tier2_secreted_unprocessable": [
                {"parent_gene": str(r["parent_gene"]), "uniprot_id": str(r["uniprot_id"]),
                 "reason": str(r["reason"])}
                for _, r in df.loc[tier2_unproc_mask].drop_duplicates(
                    subset=["uniprot_id", "parent_gene"]).iterrows()
            ],
            "duplicate_sequences_skipped": duplicate_sequences_skipped,
        }
        if tier_counts["tier2_secreted_unprocessable_parents"]:
            warnings_list.append(
                f"{tier_counts['tier2_secreted_unprocessable_parents']} Tier 2 secreted parent(s) "
                "could not be processed (see tier_counts.tier2_secreted_unprocessable); counted, not silently dropped."
            )
        if tier_counts["tier2_secreted_excluded_by_flag_parents"]:
            warnings_list.append(
                f"{tier_counts['tier2_secreted_excluded_by_flag_parents']} Tier 2 secreted parent(s) "
                "excluded by explicit --exclude-secreted opt-out."
            )
    else:
        tier_counts = {"duplicate_sequences_skipped": duplicate_sequences_skipped}

    qc_status = "PASS" if n_passed >= 1 else "FAILED"
    handoff_status = "READY" if n_passed >= 1 else "FAILED_NO_SEGMENTS_PASSED"
    if n_passed == 0:
        warnings_list.append(
            "0 segments passed Step 2.1a (FAILED). Check input FASTA, tier_counts, and flags; "
            "downstream Stage 2 must not proceed on an empty segment set."
        )

    metrics = {
        "step": "2.1a_ectodomain_extraction",
        "qc_status": qc_status,
        "handoff_status": handoff_status,
        "authenticity_note": "Deterministically computed by 06_ectodomain_extraction.py. Multi-pass loops are exported independently without concatenation. Tier 2 secreted mature segments are included by default (B-09).",
        "parameters": {
            "input_fasta": selected_fasta_str,
            "min_ectodomain_len": args.min_ectodomain_len,
            "include_secreted": include_secreted,
            "include_secreted_flag_passed": bool(args.include_secreted),
            "exclude_secreted": bool(args.exclude_secreted),
            "secreted_included_by_default": True,
            "allow_unverified_topology": args.allow_unverified_topology,
            "concatenate_multipass_loops": False,
        },
        "counts": {
            "input_unique_proteins": input_proteins_count,
            "qc_passed": qc_pass_prots,
            "passed_parent_proteins": passed_parents,
            "multi_segment_parents_count": multi_seg_parents,
            "ectodomain_segments_extracted": n_passed,
            "ectodomains_extracted": n_passed,
            "tm_sp_overlap_count": int((df["tm_sp_overlap_aa"] > 0).sum()) if not df.empty else 0,
        },
        "tier_counts": tier_counts,
        "topology_breakdown": prot_df["topology_class"].value_counts().to_dict() if not prot_df.empty else {},
        "outputs": {
            "ectodomains_csv": str(csv_path),
            "ectodomains_fasta": str(fasta_out),
            "tables": [str(csv_path)],
            "figures": fig_list,
        },
        "warnings": sorted(set(warnings_list)),
        "info_notes": sorted(set(info_notes)),
    }

    metrics_path = metrics_dir / "step2_1a_metrics.json"
    attach_stage2_telemetry(
        metrics,
        start_time,
        fallbacks_used=[],
        step_id="step2_1a",
        run_dir=run_dir,
        summary=f"{n_passed} ectodomain segment(s) from {passed_parents} parent(s)",
    )
    with open(metrics_path, "w", encoding="utf-8") as f:
        json.dump(metrics, f, indent=2)

    print(
        f"[Step 2.1a] COMPLETE ({qc_status}): {n_passed} independent segments "
        f"from {passed_parents}/{input_proteins_count} proteins "
        f"(Tier1 passed parents={tier_counts.get('tier1_passed_parents', 0)}, "
        f"Tier2-secreted passed parents={tier_counts.get('tier2_secreted_passed_parents', 0)}, "
        f"Tier2 excluded-by-flag={tier_counts.get('tier2_secreted_excluded_by_flag_parents', 0)}, "
        f"Tier2 unprocessable={tier_counts.get('tier2_secreted_unprocessable_parents', 0)})."
    )
    print(f"  - Table:   {csv_path}")
    print(f"  - FASTA:   {fasta_out}")
    print(f"  - Metrics: {metrics_path}")
    if qc_status == "FAILED":
        # Zero passed segments: existing validation-style exit 2 kept (B-16).
        sys.exit(2)
    return 0


if __name__ == "__main__":
    sys.exit(main())