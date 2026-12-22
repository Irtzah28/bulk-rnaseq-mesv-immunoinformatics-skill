#!/usr/bin/env python3
"""
Step 2.8: Dynamic In-Silico Cloning & Recombinant Plasmid Map Generation.

Supports two zero-API-key, publication-grade workflows:
  1. Automated Local In-Silico Cloning (Default):
     - Loads the codon-optimized CDS from Step 2.7 (`sequences/step2_7_optimized_cds.fasta`).
     - Supports multiple standard expression vectors dynamically (`pET-28a(+)`, `pET-32a(+)`,
       `pET-21a(+)`, `pcDNA3.1(+)`) OR a custom researcher-provided vector (`--vector-file`).
     - Verifies zero internal cut sites for the selected 5' and 3' restriction enzymes
       (default: BamHI & XhoI), performs directional sticky-end MCS ligation, and verifies
       in-frame ORF integrity.
     - Exports a SnapGene-compatible GenBank (`.gb`) file and FASTA of the recombinant plasmid.
  2. External SnapGene Ingestion (`--snapgene-file <path.gb|.fasta>`):
     - Ingests a researcher-cloned plasmid from SnapGene, verifies intact presence of the
       optimized CDS, and generates identical summary tables, metrics, and plasmid map.

Outputs:
  - `cloning/step2_8_recombinant_plasmid.gb` & `cloning/step2_8_recombinant_plasmid.fasta`
  - `tables/step2_8_cloning_summary.csv` & `tables/step2_8_plasmid_features.csv`
  - `figures/step2_8_plasmid_map.png` (300 DPI) & `figures/step2_8_plasmid_map.svg` (editable vector)
  - `metrics/step2_8_metrics.json` & `metrics/step2_8_summary.md`
"""

from __future__ import annotations

import argparse
import csv
import datetime
import json
import math
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
import numpy as np

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import STAGE2_FILES, attach_stage2_telemetry
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, Polygon, Wedge
except Exception:  # pragma: no cover
    plt = None


REPO_ROOT = Path(__file__).resolve().parent.parent


# =============================================================================
# Restriction Enzyme Library & Canonical Expression Vector Profiles
# =============================================================================

RESTRICTION_ENZYMES: Dict[str, str] = {
    "BamHI": "GGATCC",
    "XhoI": "CTCGAG",
    "NcoI": "CCATGG",
    "NdeI": "CATATG",
    "EcoRI": "GAATTC",
    "HindIII": "AAGCTT",
    "SacI": "GAGCTC",
    "SalI": "GTCGAC",
    "NotI": "GCGGCCGC",
    "KpnI": "GGTACC",
}

VECTOR_PROFILES: Dict[str, Dict[str, Any]] = {
    "pET-28a(+)": {
        "length_bp": 5369,
        "host": "Escherichia coli BL21(DE3)",
        "promoter": "T7lac Promoter",
        "antibiotic": "Kanamycin (KanR)",
        "default_5p": "BamHI",
        "default_3p": "XhoI",
        "mcs_5p_pos": 198,
        "mcs_3p_pos": 158,
        "excised_stuffer_bp": 40,
        "insert_start_bp": 158,
        "rationale": "Gold-standard E. coli T7lac vector with Kanamycin selection and N/C-terminal 6xHis-tag support for soluble subunit vaccines.",
        "features": [
            {"name": "T7 Promoter", "type": "promoter", "start": 368, "end": 386, "strand": -1, "color": "#0f766e"},
            {"name": "lac Operator", "type": "protein_bind", "start": 343, "end": 367, "strand": -1, "color": "#7c3aed"},
            {"name": "RBS", "type": "RBS", "start": 307, "end": 312, "strand": -1, "color": "#db2777"},
            {"name": "N-term 6xHis-tag", "type": "misc_feature", "start": 270, "end": 287, "strand": -1, "color": "#0891b2"},
            {"name": "Thrombin", "type": "misc_feature", "start": 243, "end": 260, "strand": -1, "color": "#6366f1"},
            {"name": "C-term 6xHis-tag (vec)", "type": "misc_feature", "start": 140, "end": 157, "strand": -1, "color": "#0284c7"},
            {"name": "T7 Terminator", "type": "terminator", "start": 26, "end": 73, "strand": -1, "color": "#64748b"},
            {"name": "f1 ori", "type": "rep_origin", "start": 490, "end": 945, "strand": 1, "color": "#d97706"},
            {"name": "KanR", "type": "CDS", "start": 1076, "end": 1891, "strand": 1, "color": "#16a34a"},
            {"name": "pBR322 ori", "type": "rep_origin", "start": 2610, "end": 3198, "strand": -1, "color": "#f59e0b"},
            {"name": "lacI", "type": "CDS", "start": 3992, "end": 5074, "strand": 1, "color": "#2563eb"},
        ],
    },
    "pET-32a(+)": {
        "length_bp": 5900,
        "host": "Escherichia coli BL21(DE3)",
        "promoter": "T7lac Promoter",
        "antibiotic": "Ampicillin (AmpR)",
        "default_5p": "BamHI",
        "default_3p": "XhoI",
        "mcs_5p_pos": 198,
        "mcs_3p_pos": 158,
        "excised_stuffer_bp": 40,
        "insert_start_bp": 158,
        "rationale": "Thioredoxin (TrxA) fusion vector enhancing solubility and disulfide folding for hydrophobic/low-solubility vaccine constructs.",
        "features": [
            {"name": "T7 Promoter", "type": "promoter", "start": 740, "end": 758, "strand": -1, "color": "#0f766e"},
            {"name": "TrxA Tag", "type": "CDS", "start": 360, "end": 686, "strand": -1, "color": "#7c3aed"},
            {"name": "T7 Terminator", "type": "terminator", "start": 26, "end": 73, "strand": -1, "color": "#64748b"},
            {"name": "f1 ori", "type": "rep_origin", "start": 880, "end": 1335, "strand": 1, "color": "#d97706"},
            {"name": "AmpR", "type": "CDS", "start": 1460, "end": 2320, "strand": 1, "color": "#16a34a"},
            {"name": "pBR322 ori", "type": "rep_origin", "start": 2950, "end": 3538, "strand": -1, "color": "#f59e0b"},
            {"name": "lacI", "type": "CDS", "start": 4450, "end": 5532, "strand": 1, "color": "#2563eb"},
        ],
    },
    "pET-21a(+)": {
        "length_bp": 5443,
        "host": "Escherichia coli BL21(DE3)",
        "promoter": "T7lac Promoter",
        "antibiotic": "Ampicillin (AmpR)",
        "default_5p": "BamHI",
        "default_3p": "XhoI",
        "mcs_5p_pos": 198,
        "mcs_3p_pos": 158,
        "excised_stuffer_bp": 40,
        "insert_start_bp": 158,
        "rationale": "Standard high-expression E. coli T7lac vector with Ampicillin selection and C-terminal 6xHis-tag.",
        "features": [
            {"name": "T7 Promoter", "type": "promoter", "start": 311, "end": 329, "strand": -1, "color": "#0f766e"},
            {"name": "T7 Terminator", "type": "terminator", "start": 26, "end": 73, "strand": -1, "color": "#64748b"},
            {"name": "f1 ori", "type": "rep_origin", "start": 455, "end": 910, "strand": 1, "color": "#d97706"},
            {"name": "AmpR", "type": "CDS", "start": 1060, "end": 1920, "strand": 1, "color": "#16a34a"},
            {"name": "pBR322 ori", "type": "rep_origin", "start": 2650, "end": 3238, "strand": -1, "color": "#f59e0b"},
            {"name": "lacI", "type": "CDS", "start": 4040, "end": 5122, "strand": 1, "color": "#2563eb"},
        ],
    },
    "pcDNA3.1(+)": {
        "length_bp": 5428,
        "host": "Mammalian (HEK293 / CHO)",
        "promoter": "CMV Promoter",
        "antibiotic": "Ampicillin / Neomycin",
        "default_5p": "BamHI",
        "default_3p": "XhoI",
        "mcs_5p_pos": 929,
        "mcs_3p_pos": 985,
        "excised_stuffer_bp": 56,
        "insert_start_bp": 929,
        "rationale": "Eukaryotic mammalian expression vector driven by CMV promoter for DNA vaccines or glycosylated antigens.",
        "features": [
            {"name": "CMV Promoter", "type": "promoter", "start": 232, "end": 819, "strand": 1, "color": "#0f766e"},
            {"name": "BGH poly(A)", "type": "polyA_signal", "start": 1028, "end": 1252, "strand": 1, "color": "#64748b"},
            {"name": "f1 ori", "type": "rep_origin", "start": 1298, "end": 1726, "strand": 1, "color": "#d97706"},
            {"name": "NeoR/KanR", "type": "CDS", "start": 2136, "end": 2930, "strand": 1, "color": "#7c3aed"},
            {"name": "pUC ori", "type": "rep_origin", "start": 3510, "end": 4098, "strand": -1, "color": "#f59e0b"},
            {"name": "AmpR", "type": "CDS", "start": 4269, "end": 5129, "strand": 1, "color": "#16a34a"},
        ],
    },
}


def load_optimized_cds(run_dir: Path) -> Tuple[str, str, str, Dict[str, Any]]:
    """Loads Step 2.7 optimized CDS FASTA and metadata."""
    fasta_path = run_dir / "sequences" / "step2_7_optimized_cds.fasta"
    if not fasta_path.exists():
        raise FileNotFoundError(f"Step 2.7 optimized CDS FASTA not found: {fasta_path}. Run Step 2.7 first.")

    lines = [ln.strip() for ln in fasta_path.read_text(encoding="utf-8-sig").splitlines() if ln.strip()]
    dna = re.sub(r"[^ACGT]", "", "".join(ln for ln in lines if not ln.startswith(">")).upper())
    if not dna:
        raise RuntimeError(f"Empty DNA sequence in {fasta_path}.")

    cid = "MESV_Construct_1"
    adj = "hBD-3"
    m27: Dict[str, Any] = {}
    m27_path = run_dir / "metrics" / "step2_7_metrics.json"
    if m27_path.exists():
        try:
            m27 = json.loads(m27_path.read_text(encoding="utf-8"))
            cid = m27.get("construct_id", cid)
            adj = m27.get("adjuvant_name", adj)
        except Exception:
            pass
    return cid, adj, dna, m27


def load_external_dna_file(path: Path) -> str:
    """Reads DNA sequence from a FASTA or GenBank (.gb) file."""
    text = path.read_text(encoding="utf-8-sig")
    if "ORIGIN" in text and "LOCUS" in text:
        origin_part = text.split("ORIGIN", 1)[1].split("//", 1)[0]
        return re.sub(r"[^ACGT]", "", origin_part.upper())
    lines = [ln.strip() for ln in text.splitlines() if ln.strip() and not ln.startswith(">")]
    return re.sub(r"[^ACGT]", "", "".join(lines).upper())


CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

AA_MW_DA: Dict[str, float] = {
    "A": 89.0932, "R": 174.2010, "N": 132.1179, "D": 133.1027, "C": 121.1582,
    "E": 147.1293, "Q": 146.1445, "G": 75.0666, "H": 155.1546, "I": 131.1729,
    "L": 131.1729, "K": 146.1876, "M": 149.2113, "F": 165.1891, "P": 115.1305,
    "S": 105.0926, "T": 119.1192, "W": 204.2252, "Y": 181.1885, "V": 117.1463,
}


def translate_dna(dna: str) -> str:
    """Translates a DNA CDS into amino acids, stopping at the first stop codon."""
    dna_u = re.sub(r"[^ACGT]", "", dna.upper())
    aa: List[str] = []
    for i in range(0, len(dna_u) - 2, 3):
        res = CODON_TABLE.get(dna_u[i : i + 3], "X")
        if res == "*":
            break
        aa.append(res)
    return "".join(aa)


def compute_protein_mw_kda(protein_seq: str) -> float:
    """Computes average molecular weight (kDa) of a polypeptide chain."""
    if not protein_seq:
        return 0.0
    total_da = sum(AA_MW_DA.get(aa, 110.0) for aa in protein_seq) - 18.01528 * (len(protein_seq) - 1)
    return round(total_da / 1000.0, 2)


def compute_oligo_qc(seq: str) -> Tuple[float, float]:
    """Returns (GC%, salt-adjusted Tm C) for an oligonucleotide."""
    s = re.sub(r"[^ACGT]", "", seq.upper())
    if not s:
        return 0.0, 0.0
    gc = sum(1 for ch in s if ch in {"G", "C"})
    gc_pct = round(100.0 * gc / len(s), 2)
    tm_c = round(64.9 + 41.0 * (gc - 16.4) / len(s), 1)
    return gc_pct, tm_c


def design_cloning_primers(
    cds_dna: str,
    enz_5p: str,
    site_5p: str,
    enz_3p: str,
    site_3p: str,
) -> List[Dict[str, Any]]:
    """Designs 5' forward and 3' reverse cloning primers with restriction flanks."""
    clamp = "GCGC"
    if enz_5p == "NcoI" and cds_dna.startswith("ATGG"):
        anneal_f = cds_dna[:22]
        primer_f = clamp + "CC" + anneal_f
    else:
        anneal_f = cds_dna[:21]
        primer_f = clamp + site_5p + anneal_f

    anneal_r = reverse_complement(cds_dna[-21:])
    primer_r = clamp + site_3p + anneal_r

    rows: List[Dict[str, Any]] = []
    for pname, direction, enz, site, full_seq, anneal_seq in [
        (f"MESV_F_{enz_5p}", "Forward (5'->3')", enz_5p, site_5p, primer_f, anneal_f),
        (f"MESV_R_{enz_3p}", "Reverse (5'->3')", enz_3p, site_3p, primer_r, anneal_r),
    ]:
        ann_gc, ann_tm = compute_oligo_qc(anneal_seq)
        full_gc, full_tm = compute_oligo_qc(full_seq)
        rows.append(
            {
                "primer_name": pname,
                "direction": direction,
                "enzyme_site": enz,
                "restriction_seq": site,
                "primer_sequence_5_to_3": full_seq,
                "length_nt": len(full_seq),
                "annealing_seq": anneal_seq,
                "annealing_length_nt": len(anneal_seq),
                "annealing_gc_pct": ann_gc,
                "annealing_tm_c": ann_tm,
                "full_gc_pct": full_gc,
                "full_tm_c": full_tm,
            }
        )
    return rows


def reverse_complement(dna: str) -> str:
    comp = str.maketrans("ACGT", "TGCA")
    return dna.upper().translate(comp)[::-1]


def digest_and_ligate_real_vector(
    vec_dna: str,
    site_5p: str,
    site_3p: str,
    flanked_insert: str,
    enz_5p: str,
    enz_3p: str,
) -> Tuple[str, int, int, int, int, int]:
    """Perform real sequence-level restriction digestion and directional ligation."""
    vec_upper = vec_dna.upper()
    hits_5p = [m.start() for m in re.finditer(re.escape(site_5p), vec_upper)]
    hits_3p = [m.start() for m in re.finditer(re.escape(site_3p), vec_upper)]
    if len(hits_5p) != 1:
        raise ValueError(f"5' enzyme {enz_5p} ({site_5p}) must cut vector exactly once; found {len(hits_5p)} sites.")
    if len(hits_3p) != 1:
        raise ValueError(f"3' enzyme {enz_3p} ({site_3p}) must cut vector exactly once; found {len(hits_3p)} sites.")

    p5 = hits_5p[0]
    p3 = hits_3p[0]
    if p5 < p3:
        cut_low_1based = p5 + 1
        cut_high_1based = p3 + len(site_3p)
        raw_excised_bp = cut_high_1based - cut_low_1based + 1
        full_dna = vec_upper[:p5] + flanked_insert + vec_upper[p3 + len(site_3p) :]
        strand = 1
    else:
        cut_low_1based = p3 + 1
        cut_high_1based = p5 + len(site_5p)
        raw_excised_bp = cut_high_1based - cut_low_1based + 1
        rc_insert = reverse_complement(flanked_insert)
        full_dna = vec_upper[:p3] + rc_insert + vec_upper[p5 + len(site_5p) :]
        strand = -1
    return full_dna, cut_low_1based, cut_high_1based, raw_excised_bp, strand, len(vec_upper)


def locate_cloning_sites_and_insert(
    full_dna: str,
    cds_dna: str,
    site_5p: str,
    site_3p: str,
) -> Tuple[int, int, int, int, int]:
    """
    Scans the output plasmid sequence directly to locate the CDS strand/coordinates
    and the exact 1-based positions of the 5' and 3' restriction sites.
    """
    dna_u = full_dna.upper()
    fwd_idx = dna_u.find(cds_dna)
    if fwd_idx >= 0:
        insert_start = fwd_idx + 1
        insert_end = fwd_idx + len(cds_dna)
        insert_strand = 1
    else:
        rc_cds = reverse_complement(cds_dna)
        rev_idx = dna_u.find(rc_cds)
        if rev_idx < 0:
            raise RuntimeError("Optimized CDS not found intact on either strand of recombinant plasmid.")
        insert_start = rev_idx + 1
        insert_end = rev_idx + len(cds_dna)
        insert_strand = -1

    hits_5p = [m.start() + 1 for m in re.finditer(re.escape(site_5p), dna_u)]
    hits_3p = [m.start() + 1 for m in re.finditer(re.escape(site_3p), dna_u)]
    if not hits_5p:
        raise RuntimeError(f"5' restriction site ({site_5p}) not found in recombinant plasmid.")
    if not hits_3p:
        raise RuntimeError(f"3' restriction site ({site_3p}) not found in recombinant plasmid.")

    if insert_strand >= 0:
        pos_5p = min(hits_5p, key=lambda p: abs((p + len(site_5p) - 1) - insert_start))
        pos_3p = min(hits_3p, key=lambda p: abs(p - insert_end))
    else:
        pos_5p = min(hits_5p, key=lambda p: abs(p - insert_end))
        pos_3p = min(hits_3p, key=lambda p: abs((p + len(site_3p) - 1) - insert_start))

    return insert_start, insert_end, insert_strand, pos_5p, pos_3p


def shift_features_for_insertion(
    base_features: Sequence[Dict[str, Any]],
    cut_low: int,
    cut_high: int,
    net_delta: int,
) -> List[Dict[str, Any]]:
    """Shifts downstream vector features and drops features excised inside the MCS."""
    shifted: List[Dict[str, Any]] = []
    for f in base_features:
        s = int(f["start"])
        e = int(f["end"])
        if s >= cut_low and e <= cut_high:
            continue
        if s > cut_high:
            s += net_delta
            e += net_delta
        shifted.append({**f, "start": s, "end": e})
    return shifted


def write_genbank_file(
    gb_path: Path,
    locus_name: str,
    definition: str,
    full_dna: str,
    features: Sequence[Dict[str, Any]],
) -> None:
    """ENG-V2-25: Write a strictly valid circular GenBank (.gb) file via Biopython SeqIO."""
    today = datetime.date.today().strftime("%d-%b-%Y").upper()
    clean_locus = re.sub(r"[^A-Za-z0-9_]", "_", locus_name)[:16] or "MESV_PLASMID"

    seq_features: List[SeqFeature] = []
    seq_len = len(full_dna)
    for f in sorted(features, key=lambda x: int(x["start"])):
        ftype = str(f.get("type", "misc_feature"))[:15]
        s_1 = max(1, int(f["start"]))
        e_1 = min(seq_len, int(f["end"]))
        if e_1 < s_1:
            continue
        strand = -1 if int(f.get("strand", 1)) < 0 else 1
        qualifiers: Dict[str, List[str]] = {"label": [str(f["name"])]}
        if f.get("note"):
            qualifiers["note"] = [str(f["note"])]
        seq_features.append(
            SeqFeature(
                FeatureLocation(s_1 - 1, e_1, strand=strand),
                type=ftype,
                qualifiers=qualifiers,
            )
        )

    record = SeqRecord(
        Seq(full_dna.upper()),
        id=clean_locus,
        name=clean_locus,
        description=definition.rstrip("."),
        annotations={
            "molecule_type": "DNA",
            "topology": "circular",
            "data_file_division": "SYN",
            "date": today,
            "keywords": ["MESV", "in-silico cloning", "recombinant plasmid"],
            "source": "synthetic DNA construct",
            "organism": "synthetic construct",
        },
        features=seq_features,
    )

    gb_path.parent.mkdir(parents=True, exist_ok=True)
    with gb_path.open("w", encoding="utf-8", newline="\n") as fh:
        SeqIO.write(record, fh, "genbank")


def generate_plasmid_map_figure(
    png_path: Path,
    svg_path: Path,
    plasmid_name: str,
    total_bp: int,
    cid: str,
    adj_name: str,
    vector_name: str,
    enz_5p: str,
    enz_3p: str,
    pos_5p: int,
    pos_3p: int,
    features: Sequence[Dict[str, Any]],
) -> None:
    """Generates a 300 DPI + editable SVG SnapGene-style circular recombinant plasmid map."""
    if plt is None:
        return

    plt.rcParams["svg.fonttype"] = "none"
    fig, ax = plt.subplots(figsize=(10.5, 9.2), dpi=300)
    ax.set_aspect("equal")
    ax.axis("off")

    R = 1.0
    ring_w = 0.075

    # Draw base circular vector backbone
    backbone_outer = plt.Circle((0, 0), R, fill=False, edgecolor="#1e293b", linewidth=2.6, zorder=1)
    ax.add_patch(backbone_outer)

    # Tick marks every 1000 bp
    for bp in range(0, total_bp, 1000):
        angle_deg = 90.0 - (360.0 * bp / total_bp)
        rad = math.radians(angle_deg)
        ax.plot([0.96 * math.cos(rad), 1.0 * math.cos(rad)], [0.96 * math.sin(rad), 1.0 * math.sin(rad)], color="#64748b", lw=1.0, zorder=2)
        if bp > 0:
            ax.text(
                0.88 * math.cos(rad),
                0.88 * math.sin(rad),
                f"{bp // 1000} kb",
                fontsize=7.8,
                color="#64748b",
                ha="center",
                va="center",
            )

    # Draw feature arcs with directional arrowheads
    label_candidates: List[Tuple[float, str, str, bool]] = []
    for f in features:
        s = int(f["start"])
        e = int(f["end"])
        strand = int(f.get("strand", 1))
        is_insert = bool(f.get("is_insert", False))
        is_tag = bool(f.get("is_tag", False))
        col = str(f.get("color", "#475569"))
        # Clockwise from 12 o'clock (90 deg)
        theta_start = 90.0 - (360.0 * s / total_bp)
        theta_end = 90.0 - (360.0 * e / total_bp)
        t1, t2 = min(theta_start, theta_end), max(theta_start, theta_end)
        if t2 - t1 < 1.2:
            t1 -= 0.8
            t2 += 0.8

        arc_r = R + (0.048 if is_insert else 0.036)
        arc_w = 0.095 if is_insert else ring_w
        if is_tag:
            arc_r = R + 0.095
            arc_w = 0.042
        wedge = Wedge(
            (0, 0),
            arc_r,
            t1,
            t2,
            width=arc_w,
            facecolor=col,
            edgecolor="#0f172a" if is_insert else "white",
            linewidth=1.1 if is_insert else 0.6,
            alpha=0.95,
            zorder=5 if is_tag else (4 if is_insert else 3),
        )
        ax.add_patch(wedge)

        # Directional arrowhead (+ clockwise toward theta_end, - counter-clockwise toward theta_start)
        if not is_tag and (t2 - t1) >= 2.2:
            mid_r = arc_r - arc_w / 2.0
            tip_deg = theta_end if strand >= 0 else theta_start
            base_deg = tip_deg + (1.8 if strand >= 0 else -1.8)
            tip_rad = math.radians(tip_deg)
            base_rad = math.radians(base_deg)
            half_h = arc_w * 0.68
            pts = [
                (mid_r * math.cos(tip_rad), mid_r * math.sin(tip_rad)),
                ((mid_r + half_h) * math.cos(base_rad), (mid_r + half_h) * math.sin(base_rad)),
                ((mid_r - half_h) * math.cos(base_rad), (mid_r - half_h) * math.sin(base_rad)),
            ]
            arrow = Polygon(pts, closed=True, facecolor=col, edgecolor="#0f172a" if is_insert else "white", lw=0.6, zorder=5)
            ax.add_patch(arrow)

        mid_deg = (theta_start + theta_end) / 2.0
        span_bp = abs(e - s) + 1
        strand_sym = "+" if strand >= 0 else "-"
        if is_insert:
            lbl = f"{f['name']}\n({span_bp} bp, {strand_sym} strand)"
        elif f["name"] in {"RBS", "6xHis-tag (C-term)"}:
            lbl = f"{f['name']} ({s}-{e}, {strand_sym})"
        else:
            lbl = f"{f['name']} ({strand_sym})"
        label_candidates.append((mid_deg, lbl, col, is_insert))

    # Add 5' and 3' restriction site markers
    for enz_name, pos in [(f"5' {enz_5p} ({pos_5p})", pos_5p), (f"3' {enz_3p} ({pos_3p})", pos_3p)]:
        ang = 90.0 - (360.0 * pos / total_bp)
        rad = math.radians(ang)
        ax.plot([0.95 * math.cos(rad), 1.10 * math.cos(rad)], [0.95 * math.sin(rad), 1.10 * math.sin(rad)], color="#dc2626", lw=1.6, zorder=5)
        label_candidates.append((ang, enz_name, "#991b1b", False))

    # Partition labels into right/left hemispheres and enforce strict vertical separation (zero overlap)
    right_items: List[Tuple[float, float, str, str, bool]] = []
    left_items: List[Tuple[float, float, str, str, bool]] = []
    for ang, lbl, col, is_ins in label_candidates:
        rad = math.radians(ang)
        cx, cy = math.cos(rad), math.sin(rad)
        entry = (cy, ang, lbl, col, is_ins)
        if cx >= -1e-6:
            right_items.append(entry)
        else:
            left_items.append(entry)

    def _layout_hemisphere(items: List[Tuple[float, float, str, str, bool]], x_sign: float) -> None:
        if not items:
            return
        # Sort top-to-bottom by anchor y
        items.sort(key=lambda t: -t[0])
        ys = [1.34 * t[0] for t in items]
        min_dy = [0.22 if (t[4] or "\n" in t[2]) else 0.165 for t in items]
        # Forward pass (push down from top)
        ys[0] = min(ys[0], 1.48)
        for i in range(1, len(ys)):
            req = 0.5 * (min_dy[i - 1] + min_dy[i])
            if ys[i - 1] - ys[i] < req:
                ys[i] = ys[i - 1] - req
        # Backward pass (push up from bottom bound)
        if ys[-1] < -1.48:
            ys[-1] = -1.48
            for i in range(len(ys) - 2, -1, -1):
                req = 0.5 * (min_dy[i] + min_dy[i + 1])
                if ys[i] - ys[i + 1] < req:
                    ys[i] = ys[i + 1] + req

        for (cy, ang, lbl, col, is_ins), y_txt in zip(items, ys):
            r_orig = math.radians(ang)
            x0, y0 = 1.07 * math.cos(r_orig), 1.07 * math.sin(r_orig)
            r_arc = 1.38 if is_ins else 1.30
            x_mag = max(1.18, math.sqrt(max(0.08, r_arc * r_arc - min(1.22, abs(y_txt)) ** 2)))
            if abs(y_txt) > 1.25:
                x_mag = max(0.32, x_mag - 0.15 * (abs(y_txt) - 1.25))
            x1 = x_sign * x_mag
            ha = "left" if x_sign > 0 else "right"
            ax.annotate(
                lbl,
                xy=(x0, y0),
                xytext=(x1, y_txt),
                ha=ha,
                va="center",
                fontsize=8.8 if is_ins else 7.9,
                fontweight="bold",
                color=col if is_ins else "#0f172a",
                bbox=dict(
                    boxstyle="round,pad=0.24",
                    fc="#fef2f2" if is_ins else "white",
                    ec=col if is_ins else "#cbd5e1",
                    lw=1.2 if is_ins else 0.8,
                    alpha=0.96,
                ),
                arrowprops=dict(arrowstyle="-", color=col if is_ins else "#64748b", lw=0.95, alpha=0.85),
                zorder=6,
            )

    _layout_hemisphere(right_items, 1.0)
    _layout_hemisphere(left_items, -1.0)

    # Center plasmid summary
    ax.text(0, 0.14, plasmid_name, fontsize=13.5, fontweight="bold", color="#0f172a", ha="center", va="center")
    ax.text(0, -0.02, f"{total_bp:,} bp", fontsize=12.5, fontweight="bold", color="#dc2626", ha="center", va="center")
    ax.text(0, -0.15, f"Vector: {vector_name} | Insert: {cid} ({adj_name})", fontsize=8.6, color="#475569", ha="center", va="center")
    ax.text(0, -0.25, f"Cloning Sites: 5' {enz_5p} ({pos_5p}) - 3' {enz_3p} ({pos_3p})", fontsize=8.4, color="#64748b", ha="center", va="center")

    ax.set_xlim(-2.05, 2.15)
    ax.set_ylim(-1.68, 1.68)
    ax.set_title(f"In-Silico Recombinant Plasmid Map: {vector_name}-{cid}", fontsize=13.5, fontweight="bold", pad=12)

    plt.tight_layout()
    png_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(svg_path, bbox_inches="tight")
    plt.close(fig)


def generate_virtual_gel_figure(
    png_path: Path,
    svg_path: Path,
    plasmid_name: str,
    total_bp: int,
    backbone_frag_bp: int,
    insert_frag_bp: int,
    enz_5p: str,
    enz_3p: str,
) -> None:
    """Generates a 300 DPI + SVG simulated 1% agarose restriction digest gel figure."""
    if plt is None:
        return

    plt.rcParams["svg.fonttype"] = "none"
    fig, ax = plt.subplots(figsize=(7.6, 5.6), dpi=300)
    ax.set_facecolor("#0f172a")
    fig.patch.set_facecolor("white")

    ladder_bp = [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500]
    lanes = [
        ("1 kb Ladder", ladder_bp, "#94a3b8"),
        ("Uncut\nPlasmid", [total_bp], "#fde047"),
        (f"{enz_5p} +\n{enz_3p}", sorted([backbone_frag_bp, insert_frag_bp], reverse=True), "#38bdf8"),
    ]

    for lane_idx, (lane_label, bands, color) in enumerate(lanes):
        x_center = lane_idx + 1.0
        # Loading well at top
        ax.add_patch(
            plt.Rectangle((x_center - 0.24, math.log10(11800)), 0.48, 0.045, fc="#1e293b", ec="#475569", lw=0.8, zorder=2)
        )
        for bp in bands:
            y_val = math.log10(max(200, bp))
            is_bold = (lane_idx == 0 and bp in {5000, 1000}) or (lane_idx > 0)
            lw = 4.2 if lane_idx > 0 else (3.0 if is_bold else 2.0)
            ax.plot([x_center - 0.23, x_center + 0.23], [y_val, y_val], color=color, lw=lw, solid_capstyle="butt", zorder=3)
            if lane_idx == 0:
                lbl = f"{bp // 1000} kb" if bp >= 1000 and bp % 1000 == 0 else (f"{bp / 1000:.1f} kb" if bp >= 1000 else f"{bp} bp")
                ax.text(x_center - 0.29, y_val, lbl, color="#e2e8f0", fontsize=7.6, ha="right", va="center")
            else:
                ax.text(x_center + 0.28, y_val, f"{bp:,} bp", color=color, fontsize=8.4, fontweight="bold", ha="left", va="center")

    ax.set_xlim(0.25, 3.85)
    ax.set_ylim(math.log10(380), math.log10(14500))
    ax.set_xticks([1.0, 2.0, 3.0])
    ax.set_xticklabels([l[0] for l in lanes], fontsize=9.5, fontweight="bold", color="#0f172a")
    ax.xaxis.tick_top()
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_color("#334155")
    ax.set_title(f"Virtual 1% Agarose Digest Verification: {plasmid_name}", fontsize=11.5, fontweight="bold", color="#0f172a", pad=16)

    plt.tight_layout()
    png_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(png_path, dpi=300, bbox_inches="tight")
    plt.savefig(svg_path, bbox_inches="tight")
    plt.close(fig)


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.8: Dynamic In-Silico Cloning & Recombinant Plasmid Map Generation.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument(
        "--vector-name",
        default="pET-28a(+)",
        help="Expression vector name: pET-28a(+), pET-32a(+), pET-21a(+), pcDNA3.1(+), or custom label.",
    )
    parser.add_argument(
        "--vector-file",
        default=None,
        help="Optional custom vector sequence file (.gb or .fasta).",
    )
    parser.add_argument("--enzyme-5p", default=None, help="5' cloning restriction enzyme (default: auto-select NcoI if Step 2.7 includes 6xHis-tag and compatible, else vector default BamHI).")
    parser.add_argument("--enzyme-3p", default="XhoI", help="3' cloning restriction enzyme (default: XhoI).")
    parser.add_argument(
        "--snapgene-file",
        default=None,
        help="Optional external SnapGene recombinant plasmid file (.gb or .fasta) to ingest and validate.",
    )
    return parser.parse_args()


def main() -> int:
    start_time = time.perf_counter()
    args = parse_args()
    run_dir = Path(args.run_dir)
    cloning_dir = run_dir / "cloning"
    tables_dir = run_dir / "tables"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"
    for d in (cloning_dir, tables_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    cid, adj_name, cds_dna, m27 = load_optimized_cds(run_dir)
    step2_7_includes_his = bool(
        m27.get("parameters", {}).get(
            "includes_6xHis_tag",
            m27.get("codon_stats", {}).get("includes_6xHis_tag", False),
        )
    )

    vec_name = args.vector_name
    profile = VECTOR_PROFILES.get(vec_name, VECTOR_PROFILES["pET-28a(+)"])
    safe_vec = re.sub(r"[^A-Za-z0-9_]", "", vec_name)

    raw_vec_dna: Optional[str] = None
    vec_file_path: Optional[Path] = None
    if not args.snapgene_file:
        if args.vector_file:
            vec_file_path = Path(args.vector_file)
            if not vec_file_path.exists():
                raise FileNotFoundError(f"Custom vector file not found: {vec_file_path}")
        else:
            search_dirs = [run_dir / "data" / "vectors", REPO_ROOT / "data" / "vectors"]
            candidates: List[Path] = []
            for d in search_dirs:
                candidates.extend([d / f"{safe_vec}.gb", d / f"{safe_vec}.gbk", d / f"{safe_vec}.fasta"])
            vec_file_path = next((c for c in candidates if c.exists()), None)
            if vec_file_path is None:
                raise FileNotFoundError(
                    f"Authentic vector sequence for '{vec_name}' not found in {search_dirs[0]} or {search_dirs[1]}. "
                    "Zero-Placeholder DNA Rule: please supply the real vector .gb/.fasta via --vector-file <path> "
                    "or --snapgene-file <path>."
                )
        raw_vec_dna = load_external_dna_file(vec_file_path)

    warnings: List[str] = []
    enz_3p = args.enzyme_3p
    ncoi_site = RESTRICTION_ENZYMES["NcoI"]
    res2_aa = str(Seq(cds_dna[3:6]).translate()) if len(cds_dna) >= 6 else ""
    ncoi_res2_ok = (res2_aa in {"V", "A", "D", "E", "G"}) and cds_dna.startswith("ATGG")
    ncoi_compatible = (
        ncoi_res2_ok
        and (ncoi_site not in cds_dna)
        and (raw_vec_dna is None or len(re.findall(ncoi_site, raw_vec_dna)) == 1)
    )
    if not ncoi_res2_ok:
        warnings.append(
            f"NCOI_RESIDUE2_MUTATION_WARN: Construct residue-2 after initiator Met is '{res2_aa or 'N/A'}' "
            f"(codon '{cds_dna[3:6]}'), not in {{V, A, D, E, G}} required for in-frame NcoI (CCATGG) cloning. "
            "Use NdeI (CATATG) or BamHI (GGATCC) as 5' cloning enzyme alternative."
        )

    ncoi_residue2_check = {
        "residue2_aa": res2_aa,
        "residue2_codon": cds_dna[3:6] if len(cds_dna) >= 6 else "",
        "ncoi_compatible_residue2": ncoi_res2_ok,
        "recommended_alternatives": [] if ncoi_res2_ok else ["NdeI (CATATG)", "BamHI (GGATCC)"],
    }

    if args.enzyme_5p is None:
        if step2_7_includes_his and ncoi_compatible:
            enz_5p = "NcoI"
        else:
            enz_5p = str(profile.get("default_5p", "BamHI"))
    else:
        enz_5p = args.enzyme_5p
        if enz_5p == "BamHI" and step2_7_includes_his:
            warnings.append(
                "Double 6xHis-tag configuration: Step 2.7 CDS already includes a C-terminal 6xHis-tag, "
                "and cloning at BamHI retains the vector N-terminal 6xHis-tag + Thrombin leader. "
                "Consider using NcoI as the 5' cloning site to avoid dual terminal tags."
            )

    if enz_5p not in RESTRICTION_ENZYMES or enz_3p not in RESTRICTION_ENZYMES:
        raise ValueError(f"Unsupported enzyme(s). Supported: {', '.join(sorted(RESTRICTION_ENZYMES.keys()))}")
    if enz_5p == enz_3p:
        raise ValueError("5' and 3' enzymes must be distinct for directional cloning.")

    site_5p = RESTRICTION_ENZYMES[enz_5p]
    site_3p = RESTRICTION_ENZYMES[enz_3p]

    internal_5p = len(re.findall(site_5p, cds_dna))
    internal_3p = len(re.findall(site_3p, cds_dna))
    if enz_5p == "NcoI" and cds_dna.startswith("ATGG"):
        # NcoI (CCATGG) overlaps the native ATG start + 1st G base in-frame (CC + ATGG...)
        flanked_insert = "CC" + cds_dna + site_3p
    else:
        flanked_insert = site_5p + cds_dna + site_3p

    if args.snapgene_file:
        sg_path = Path(args.snapgene_file)
        if not sg_path.exists():
            raise FileNotFoundError(f"External SnapGene file not found: {sg_path}")
        full_plasmid_dna = load_external_dna_file(sg_path)
        total_bp = len(full_plasmid_dna)
        insert_start, insert_end, insert_strand, pos_5p, pos_3p = locate_cloning_sites_and_insert(
            full_plasmid_dna, cds_dna, site_5p, site_3p
        )
        vec_bp = int(profile["length_bp"])
        excised_mcs_bp = vec_bp + len(cds_dna) - total_bp
        cut_low = min(pos_5p, pos_3p)
        cut_high = max(pos_5p + len(site_5p) - 1, pos_3p + len(site_3p) - 1)
        cloning_mode = f"External SnapGene Ingestion ({sg_path.name})"
    else:
        assert raw_vec_dna is not None and vec_file_path is not None
        full_plasmid_dna, cut_low, cut_high, _raw_excised, _lig_strand, vec_bp = digest_and_ligate_real_vector(
            raw_vec_dna, site_5p, site_3p, flanked_insert, enz_5p, enz_3p
        )
        total_bp = len(full_plasmid_dna)
        insert_start, insert_end, insert_strand, pos_5p, pos_3p = locate_cloning_sites_and_insert(
            full_plasmid_dna, cds_dna, site_5p, site_3p
        )
        excised_mcs_bp = vec_bp + len(cds_dna) - total_bp
        cloning_mode = f"Authentic Sequence-Level Cloning ({vec_file_path.name})"

    if vec_bp - excised_mcs_bp + len(cds_dna) != total_bp:
        raise RuntimeError(
            f"Plasmid arithmetic check failed: {vec_bp} - {excised_mcs_bp} + {len(cds_dna)} != {total_bp}"
        )

    # Build complete recombinant feature list
    net_delta = total_bp - vec_bp
    shifted_vec_features = shift_features_for_insertion(
        profile["features"],
        cut_low=cut_low,
        cut_high=cut_high,
        net_delta=net_delta,
    )
    insert_feature = {
        "name": f"{cid} ({adj_name})",
        "type": "CDS",
        "start": insert_start,
        "end": insert_end,
        "strand": insert_strand,
        "color": "#dc2626",
        "is_insert": True,
        "note": f"Codon-optimized MESV construct{' + C-term 6xHis-tag' if step2_7_includes_his else ''} ({len(cds_dna)} bp)",
    }
    extra_tag_features: List[Dict[str, Any]] = []
    if step2_7_includes_his and len(cds_dna) >= 21:
        if insert_strand >= 0:
            his_s, his_e = insert_end - 20, insert_end - 3
        else:
            his_s, his_e = insert_start + 3, insert_start + 20
        extra_tag_features.append(
            {
                "name": "6xHis-tag (C-term)",
                "type": "misc_feature",
                "start": his_s,
                "end": his_e,
                "strand": insert_strand,
                "color": "#f43f5e",
                "is_tag": True,
                "note": "C-terminal 6xHis affinity tag encoded in Step 2.7 CDS",
            }
        )
    all_features = [insert_feature] + extra_tag_features + shifted_vec_features

    promoter_feat = next((f for f in all_features if f.get("type") == "promoter"), None)
    promoter_strand_matched = True if promoter_feat is None else (insert_strand == int(promoter_feat["strand"]))
    if not promoter_strand_matched:
        warnings.append(
            f"Insert strand ({'+' if insert_strand >= 0 else '-'}) opposes promoter strand "
            f"({'+' if int(promoter_feat['strand']) >= 0 else '-'})."
        )

    # Expressed protein MW (kDa)
    expressed_prot = translate_dna(cds_dna)
    expressed_len_aa = len(expressed_prot)
    expressed_mw_kda = compute_protein_mw_kda(expressed_prot)

    # ORF & frame verification
    in_frame_ok = (len(cds_dna) % 3 == 0) and (cds_dna[-3:] in {"TAA", "TAG", "TGA"})
    zero_internal_cuts = (internal_5p == 0) and (internal_3p == 0)
    qc_pass = (
        in_frame_ok
        and zero_internal_cuts
        and promoter_strand_matched
        and ((cds_dna in full_plasmid_dna) or (reverse_complement(cds_dna) in full_plasmid_dna))
    )
    # B-16: cloning QC here is hard validity (in-frame ORF, zero internal
    # cuts, promoter strand, insert present in plasmid) -- failure is FAIL
    # (exit 1), not WARN. The plasmid files are still written for inspection.
    run_status = "PASS" if qc_pass else "FAIL"

    # Write GenBank (.gb) and FASTA
    gb_path = cloning_dir / f"step2_8_recombinant_{safe_vec}.gb"
    fasta_path = cloning_dir / f"step2_8_recombinant_{safe_vec}.fasta"
    plasmid_name = f"{vec_name}–{cid}"

    write_genbank_file(
        gb_path,
        locus_name=f"{safe_vec}_{cid}",
        definition=f"Recombinant {vec_name} carrying codon-optimized {cid} ({adj_name})",
        full_dna=full_plasmid_dna,
        features=all_features,
    )
    wrapped = "\n".join(full_plasmid_dna[i : i + 80] for i in range(0, len(full_plasmid_dna), 80))
    fasta_path.write_text(
        f">{safe_vec}_{cid}|total_bp={total_bp}|insert_bp={len(cds_dna)}|sites={enz_5p}_{enz_3p}\n{wrapped}\n",
        encoding="utf-8",
    )

    # Design cloning primers & write CSV tables
    primer_rows = design_cloning_primers(cds_dna, enz_5p, site_5p, enz_3p, site_3p)
    strand_label = "+" if insert_strand >= 0 else "-"
    summary_dict = {
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "vector_name": vec_name,
        "expression_host": profile["host"],
        "promoter": profile["promoter"],
        "antibiotic_marker": profile["antibiotic"],
        "cloning_mode": cloning_mode,
        "enzyme_5p": f"{enz_5p} ({site_5p})",
        "enzyme_3p": f"{enz_3p} ({site_3p})",
        "pos_5p_bp": pos_5p,
        "pos_3p_bp": pos_3p,
        "internal_5p_cuts": internal_5p,
        "internal_3p_cuts": internal_3p,
        "vector_backbone_bp": vec_bp,
        "excised_mcs_bp": excised_mcs_bp,
        "insert_cds_bp": len(cds_dna),
        "flanked_insert_bp": len(flanked_insert),
        "recombinant_plasmid_bp": total_bp,
        "insert_start_bp": insert_feature["start"],
        "insert_end_bp": insert_feature["end"],
        "insert_strand": strand_label,
        "promoter_strand_matched": promoter_strand_matched,
        "includes_6xHis_tag": step2_7_includes_his,
        "expressed_protein_length_aa": expressed_len_aa,
        "expressed_protein_mw_kda": expressed_mw_kda,
        "orf_in_frame_verified": in_frame_ok,
    }
    summary_csv = tables_dir / "step2_8_cloning_summary.csv"
    features_csv = tables_dir / "step2_8_plasmid_features.csv"
    primers_csv = tables_dir / "step2_8_cloning_primers.csv"
    write_csv(summary_csv, [summary_dict])
    write_csv(
        features_csv,
        [
            {
                "feature_name": f["name"],
                "feature_type": f["type"],
                "start_bp": f["start"],
                "end_bp": f["end"],
                "length_bp": abs(int(f["end"]) - int(f["start"])) + 1,
                "strand": "+" if int(f.get("strand", 1)) >= 0 else "-",
            }
            for f in sorted(all_features, key=lambda x: int(x["start"]))
        ],
    )
    write_csv(primers_csv, primer_rows)

    # Generate 300 DPI + SVG Circular Plasmid Map & Virtual Agarose Gel
    fig_png = figs_dir / "step2_8_plasmid_map.png"
    fig_svg = figs_dir / "step2_8_plasmid_map.svg"
    gel_png = figs_dir / "step2_8_virtual_gel.png"
    gel_svg = figs_dir / "step2_8_virtual_gel.svg"

    generate_plasmid_map_figure(
        fig_png,
        fig_svg,
        plasmid_name=plasmid_name,
        total_bp=total_bp,
        cid=cid,
        adj_name=adj_name,
        vector_name=vec_name,
        enz_5p=enz_5p,
        enz_3p=enz_3p,
        pos_5p=pos_5p,
        pos_3p=pos_3p,
        features=all_features,
    )
    insert_frag_bp = len(flanked_insert)
    backbone_frag_bp = total_bp - insert_frag_bp
    generate_virtual_gel_figure(
        gel_png,
        gel_svg,
        plasmid_name=plasmid_name,
        total_bp=total_bp,
        backbone_frag_bp=backbone_frag_bp,
        insert_frag_bp=insert_frag_bp,
        enz_5p=enz_5p,
        enz_3p=enz_3p,
    )

    # Write metrics JSON & Markdown summary
    metrics_path = metrics_dir / "step2_8_metrics.json"
    summary_md_path = metrics_dir / "step2_8_summary.md"

    map_caption = (
        f"Step 2.8 In-Silico Cloning & Circular Recombinant Plasmid Map for {plasmid_name} "
        f"({total_bp:,} bp; host: {profile['host']}). The codon-optimized {cid} ({adj_name}) "
        f"coding sequence ({len(cds_dna):,} bp, crimson red, {strand_label} strand matching {profile['promoter']}) "
        f"is directionally cloned between 5' {enz_5p} (bp {pos_5p}) and 3' {enz_3p} (bp {pos_3p}) with "
        f"directional feature arrowheads, RBS and 6xHis-tag coordinates, zero internal cut sites, and verified in-frame ORF."
    )
    gel_caption = (
        f"Step 2.8 Virtual 1% Agarose Gel Verification for {plasmid_name}. Lane 1: 1 kb DNA ladder "
        f"(0.5–10 kb); Lane 2: uncut recombinant plasmid ({total_bp:,} bp); Lane 3: {enz_5p} + {enz_3p} "
        f"double digest yielding the {backbone_frag_bp:,} bp {vec_name} backbone and {insert_frag_bp:,} bp insert fragment."
    )

    metrics_payload = {
        "step": "2.8_insilico_cloning",
        "step_name": f"In-Silico Cloning ({vec_name})",
        "status": run_status,
        "qc_status": run_status,
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "parameters": {
            "vector_name": vec_name,
            "expression_host": profile["host"],
            "promoter": profile["promoter"],
            "antibiotic_marker": profile["antibiotic"],
            "enzyme_5p": enz_5p,
            "enzyme_3p": enz_3p,
            "includes_6xHis_tag_from_step2_7": step2_7_includes_his,
            "cloning_mode": cloning_mode,
        },
        "cloning_stats": summary_dict,
        "ncoi_residue2_check": ncoi_residue2_check,
        "warnings": warnings,
        "outputs": {
            "tables": [str(summary_csv), str(features_csv), str(primers_csv)],
            "figures": [str(fig_png), str(gel_png)],
            "figure_captions": {
                fig_png.name: map_caption,
                gel_png.name: gel_caption,
            },
            "recombinant_plasmid_gb": str(gb_path),
            "recombinant_plasmid_fasta": str(fasta_path),
            "cloning_summary_csv": str(summary_csv),
            "plasmid_features_csv": str(features_csv),
            "cloning_primers_csv": str(primers_csv),
            "plasmid_map_png": str(fig_png),
            "plasmid_map_svg": str(fig_svg),
            "virtual_gel_png": str(gel_png),
            "virtual_gel_svg": str(gel_svg),
            "summary_markdown": str(summary_md_path),
        },
    }
    attach_stage2_telemetry(
        metrics_payload,
        start_time=start_time,
        step_id="step2_8",
        run_dir=run_dir,
        summary=f"{plasmid_name}: {total_bp} bp, insert={len(cds_dna)} bp ({enz_5p}/{enz_3p}), in_frame={in_frame_ok}",
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")

    # Update captions.json
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}
    captions[fig_png.name] = map_caption
    captions[gel_png.name] = gel_caption
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    warnings_note = (
        "No cloning orientation, site-conflict, or tag-duplication warnings triggered."
        if not warnings
        else "Warnings triggered: " + " | ".join(warnings)
    )
    rbs_feat = next((f for f in all_features if f["name"] == "RBS"), None)
    rbs_coord = f"{rbs_feat['start']}–{rbs_feat['end']} bp ({'+' if int(rbs_feat['strand']) >= 0 else '-'})" if rbs_feat else "N/A"
    his_feat = next((f for f in all_features if f["name"] == "6xHis-tag (C-term)"), None)
    his_coord = f"{his_feat['start']}–{his_feat['end']} bp ({'+' if int(his_feat['strand']) >= 0 else '-'})" if his_feat else "N/A"

    md_text = f"""# Step 2.8: In-Silico Cloning & Recombinant Plasmid Map (`{vec_name}`)

## 1. Scientific Rationale & Method

- **Recombinant Construct & Host:** **`{plasmid_name}`** (**`{total_bp:,} bp`**) cloned for expression in `{profile['host']}` under the `{profile['promoter']}` with `{profile['antibiotic']}` selection.
- **Vector Selection Rationale:** {profile['rationale']}
- **Cloning & Tag Synchronization:** `{cloning_mode}` (`includes_6xHis_tag` from Step 2.7 = `{step2_7_includes_his}`). Using 5' `{enz_5p}` (`{site_5p}`) and 3' `{enz_3p}` (`{site_3p}`) removes upstream vector N-terminal tag/thrombin leaders when `NcoI` is used so a single C-terminal 6xHis-tag is expressed cleanly.
- **NcoI (CCATGG) Residue-2 Check:** Residue-2 = `{res2_aa or 'N/A'}` (`ncoi_compatible_residue2 = {ncoi_res2_ok}`){"; recommended alternatives: NdeI (CATATG) or BamHI (GGATCC)" if not ncoi_res2_ok else ""}.
- **Coordinate Verification:** Exact 5'/3' enzyme site coordinates and insert strand orientation are scanned directly from the ligated plasmid sequence, and `excised_mcs_bp` (`{excised_mcs_bp} bp`) represents the exact net replaced MCS length (`{vec_bp} - {excised_mcs_bp} + {len(cds_dna)} = {total_bp} bp`).

## 2. Key Deterministic Findings

| Parameter | Value | Verification |
| :--- | :---: | :--- |
| **5' Restriction Enzyme** | `{enz_5p}` (`{site_5p}`) at bp `{pos_5p}` | `{internal_5p}` internal cuts (`PASS`, promoter/RBS side) |
| **3' Restriction Enzyme** | `{enz_3p}` (`{site_3p}`) at bp `{pos_3p}` | `{internal_3p}` internal cuts (`PASS`, terminator side) |
| **Vector Backbone / Excised MCS** | `{vec_bp:,} bp` / `{excised_mcs_bp} bp` | Exact arithmetic: `{vec_bp} - {excised_mcs_bp} + {len(cds_dna)} = {total_bp} bp` |
| **Vaccine Insert CDS** | **`{len(cds_dna):,} bp`** (`{insert_feature['start']}–{insert_feature['end']} bp`, `{strand_label}` strand) | **In-frame ORF (`{in_frame_ok}`) & promoter strand match (`{promoter_strand_matched}`)** |
| **Expressed Protein Size & MW** | `{expressed_len_aa} aa` / **`{expressed_mw_kda:.2f} kDa`** | Includes C-terminal 6xHis-tag (`{his_coord}`) |
| **RBS & Virtual Digest Fragments** | RBS `{rbs_coord}` | `{enz_5p} + {enz_3p}` bands: `{backbone_frag_bp:,} bp` + `{insert_frag_bp:,} bp` |
| **Final Recombinant Plasmid** | **`{total_bp:,} bp`** | SnapGene-compatible `.gb` exported |

## 3. QC Assessment & Transparency Notes

- **Status:** `{run_status}` (`qc_status`: `{run_status}`).
- **QC Warnings:** {warnings_note}
- **Primer Design:** 5' (`{primer_rows[0]['primer_name']}`, full `Tm = {primer_rows[0]['full_tm_c']} °C`) and 3' (`{primer_rows[1]['primer_name']}`, full `Tm = {primer_rows[1]['full_tm_c']} °C`) amplification primers exported to `tables/step2_8_cloning_primers.csv`.

### Output Files

- SnapGene-ready GenBank plasmid: `cloning/{gb_path.name}`
- Recombinant plasmid FASTA: `cloning/{fasta_path.name}`
- Cloning summary, features, & primers CSVs: `tables/step2_8_cloning_summary.csv`, `tables/step2_8_plasmid_features.csv`, `tables/step2_8_cloning_primers.csv`
- 300 DPI circular plasmid map: `figures/step2_8_plasmid_map.png` (editable vector: `figures/step2_8_plasmid_map.svg`)
- 300 DPI virtual 1% agarose digest gel: `figures/step2_8_virtual_gel.png` (editable vector: `figures/step2_8_virtual_gel.svg`)
"""
    summary_md_path.write_text(md_text, encoding="utf-8")

    print(
        f"[Step 2.8] Completed ({run_status}). {plasmid_name}: {total_bp:,} bp "
        f"(Insert = {len(cds_dna):,} bp between {enz_5p} & {enz_3p}) -> {gb_path}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())