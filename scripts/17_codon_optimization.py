#!/usr/bin/env python3
"""
Step 2.7: Codon Optimization & Expression Readiness Analysis (E. coli K-12).

Supports two zero-API-key, publication-grade workflows:
  1. Built-in JCat-Standard Optimization (Default, 100% Local):
     - Uses Sharp & Li (1987) / Grote et al. (2005, JCat) E. coli K-12 highly-expressed-gene
       relative adaptiveness weights (w_i) to back-translate the confirmed winning MESV
       construct (+ optional C-terminal 6xHis-tag + stop codon).
     - Performs synonymous avoidance of internal cloning restriction sites (BamHI, XhoI,
       NcoI, NdeI, EcoRI, HindIII) and internal Shine-Dalgarno RBS motifs (AGGAGG).
  2. External JCat Server Ingestion (`--jcat-dna <path>`):
     - Ingests an optimized DNA sequence downloaded from https://www.jcat.de/, validates
       100% exact translation against the vaccine construct, and computes identical CAI,
       GC%, and restriction/RBS QC metrics.

Outputs:
  - `sequences/step2_7_optimized_cds.fasta` (and baseline unoptimized reference)
  - `tables/step2_7_codon_optimization_summary.csv` & `tables/step2_7_sliding_window_profile.csv`
  - `figures/step2_7_codon_optimization.png` (300 DPI) & `.svg` (editable vector)
  - `metrics/step2_7_metrics.json` & `metrics/step2_7_summary.md`
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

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
except Exception:  # pragma: no cover
    plt = None


# =============================================================================
# E. coli K-12 Relative Adaptiveness (w_i) — Sharp & Li (1987) / JCat (2005)
# =============================================================================

ECOLI_K12_WEIGHTS: Dict[str, Dict[str, float]] = {
    "F": {"TTC": 1.000, "TTT": 0.296},
    "L": {"CTG": 1.000, "CTT": 0.042, "CTC": 0.037, "TTA": 0.020, "TTG": 0.020, "CTA": 0.007},
    "I": {"ATC": 1.000, "ATT": 0.185, "ATA": 0.003},
    "M": {"ATG": 1.000},
    "V": {"GTT": 1.000, "GTA": 0.495, "GTG": 0.221, "GTC": 0.066},
    "S": {"TCT": 1.000, "TCC": 0.744, "AGC": 0.410, "AGT": 0.085, "TCA": 0.077, "TCG": 0.017},
    "P": {"CCG": 1.000, "CCA": 0.135, "CCT": 0.070, "CCC": 0.012},
    "T": {"ACC": 1.000, "ACT": 0.965, "ACG": 0.099, "ACA": 0.076},
    "A": {"GCT": 1.000, "GCA": 0.586, "GCG": 0.424, "GCC": 0.122},
    "Y": {"TAC": 1.000, "TAT": 0.239},
    "H": {"CAC": 1.000, "CAT": 0.291},
    "Q": {"CAG": 1.000, "CAA": 0.124},
    "N": {"AAC": 1.000, "AAT": 0.051},
    "K": {"AAA": 1.000, "AAG": 0.253},
    "D": {"GAC": 1.000, "GAT": 0.434},
    "E": {"GAA": 1.000, "GAG": 0.259},
    "C": {"TGC": 1.000, "TGT": 0.500},
    "W": {"TGG": 1.000},
    "R": {"CGT": 1.000, "CGC": 0.356, "CGA": 0.004, "CGG": 0.004, "AGA": 0.004, "AGG": 0.002},
    "G": {"GGT": 1.000, "GGC": 0.724, "GGG": 0.019, "GGA": 0.010},
}

STOP_CODONS = {"TAA", "TAG", "TGA"}

CODON_TO_AA: Dict[str, str] = {
    codon: aa for aa, cmap in ECOLI_K12_WEIGHTS.items() for codon in cmap
}
CODON_TO_WEIGHT: Dict[str, float] = {
    codon: w for cmap in ECOLI_K12_WEIGHTS.values() for codon, w in cmap.items()
}

DEFAULT_AVOID_MOTIFS: Dict[str, str] = {
    "BamHI": "GGATCC",
    "XhoI": "CTCGAG",
    "NcoI": "CCATGG",
    "NdeI": "CATATG",
    "EcoRI": "GAATTC",
    "HindIII": "AAGCTT",
    "RBS_SD": "AGGAGG",
}

BASELINE_METHOD_NAME = "deterministic_uniform_nonrare_synonymous_w_ge_0.10"
# Standard E. coli K-12 low-weight / rare codons (w_i < 0.20)
ECOLI_RARE_CODONS = {
    codon for codon, w in CODON_TO_WEIGHT.items() if w < 0.20
}
LOW_WEIGHT_THRESHOLD = 0.20


def compute_rare_codon_fraction(dna: str) -> float:
    """BIO-V2-33: Fraction of sense codons with E. coli K-12 relative adaptiveness w_i < 0.20."""
    dna_u = re.sub(r"[^ACGT]", "", dna.upper()).replace("U", "T")
    total = 0
    rare = 0
    for i in range(0, len(dna_u) - 2, 3):
        codon = dna_u[i : i + 3]
        if codon in STOP_CODONS:
            break
        total += 1
        w = CODON_TO_WEIGHT.get(codon)
        if w is not None and w < LOW_WEIGHT_THRESHOLD:
            rare += 1
    return round(rare / max(1, total), 4)
MRNA_5P_WINDOW_NT = 54
MRNA_5P_DG_WARN_THRESHOLD = -15.0

# Turner-2004 nearest-neighbor RNA base-pair and stacking parameters (37 C, kcal/mol)
RNA_CANONICAL_PAIRS = {("A", "U"), ("U", "A"), ("G", "C"), ("C", "G"), ("G", "U"), ("U", "G")}
RNA_STACK_DG: Dict[Tuple[str, str, str, str], float] = {
    ("A", "U", "A", "U"): -0.9, ("A", "U", "U", "A"): -1.1, ("A", "U", "C", "G"): -2.2,
    ("A", "U", "G", "C"): -2.1, ("A", "U", "G", "U"): -0.6, ("A", "U", "U", "G"): -1.4,
    ("U", "A", "A", "U"): -1.3, ("U", "A", "U", "A"): -0.9, ("U", "A", "C", "G"): -2.4,
    ("U", "A", "G", "C"): -2.1, ("U", "A", "G", "U"): -1.0, ("U", "A", "U", "G"): -1.3,
    ("C", "G", "A", "U"): -2.1, ("C", "G", "U", "A"): -2.2, ("C", "G", "C", "G"): -3.3,
    ("C", "G", "G", "C"): -2.4, ("C", "G", "G", "U"): -1.4, ("C", "G", "U", "G"): -2.1,
    ("G", "C", "A", "U"): -2.4, ("G", "C", "U", "A"): -2.1, ("G", "C", "C", "G"): -3.4,
    ("G", "C", "G", "C"): -3.3, ("G", "C", "G", "U"): -1.5, ("G", "C", "U", "G"): -2.5,
    ("G", "U", "A", "U"): -1.3, ("G", "U", "U", "A"): -1.4, ("G", "U", "C", "G"): -2.5,
    ("G", "U", "G", "C"): -2.1, ("G", "U", "G", "U"): -0.5, ("G", "U", "U", "G"): -1.3,
    ("U", "G", "A", "U"): -1.0, ("U", "G", "U", "A"): -0.6, ("U", "G", "C", "G"): -1.5,
    ("U", "G", "G", "C"): -1.4, ("U", "G", "G", "U"): 0.3,  ("U", "G", "U", "G"): -0.5,
}
RNA_HAIRPIN_INIT_DG: Dict[int, float] = {
    3: 5.4, 4: 5.6, 5: 5.7, 6: 5.4, 7: 6.0, 8: 5.5, 9: 6.4,
}

DOMAIN_BAND_STYLE: Dict[str, Tuple[str, str]] = {
    "Adjuvant": ("Adjuvant", "#0ea5e9"),
    "PADRE": ("PADRE", "#8b5cf6"),
    "MHC-I": ("MHC-I (CTL)", "#10b981"),
    "MHC-II": ("MHC-II (HTL)", "#f59e0b"),
    "Linear-B-cell": ("B-cell", "#ec4899"),
}


def load_winning_construct(run_dir: Path, construct_id: Optional[str] = None) -> Tuple[str, str, str]:
    """Loads the confirmed winning construct from Step 2.5 metrics + Step 2.4 eligible FASTA."""
    fasta_path = run_dir / "sequences" / "step2_4_eligible_constructs.fasta"
    if not fasta_path.exists():
        raise FileNotFoundError(f"Step 2.4 eligible FASTA not found: {fasta_path}")

    target_cid = construct_id
    m25_path = run_dir / "metrics" / "step2_5_metrics.json"
    if target_cid is None and m25_path.exists():
        try:
            target_cid = json.loads(m25_path.read_text(encoding="utf-8")).get("construct_id")
        except Exception:
            pass

    records: List[Tuple[str, str, str]] = []
    cur_h: Optional[str] = None
    cur_s: List[str] = []

    def _flush() -> None:
        if cur_h is None:
            return
        seq = re.sub(r"\s+", "", "".join(cur_s)).upper()
        if not seq:
            return
        parts = cur_h.split("|")
        cid = parts[0].strip()
        adj = "Unknown"
        for tok in parts[1:]:
            if tok.startswith("adjuvant="):
                adj = tok.split("=", 1)[1].strip()
        records.append((cid, adj, seq))

    for line in fasta_path.read_text(encoding="utf-8-sig").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            _flush()
            cur_h = s[1:]
            cur_s = []
        else:
            cur_s.append(s)
    _flush()

    if not records:
        raise RuntimeError(f"No sequences found in {fasta_path}.")
    if target_cid:
        for rec in records:
            if rec[0].lower() == target_cid.lower():
                return rec
    return records[0]


def translate_dna(dna: str) -> str:
    """Translates a DNA coding sequence into amino acids (stops at first stop codon)."""
    dna_clean = re.sub(r"[^ACGT]", "", dna.upper())
    aa_list: List[str] = []
    for i in range(0, len(dna_clean) - 2, 3):
        codon = dna_clean[i : i + 3]
        if codon in STOP_CODONS:
            break
        aa_list.append(CODON_TO_AA.get(codon, "X"))
    return "".join(aa_list)


def compute_cai(dna: str) -> float:
    """Computes exact Sharp & Li (1987) / JCat CAI (geometric mean of w_i over sense codons)."""
    dna_clean = re.sub(r"[^ACGT]", "", dna.upper())
    log_vals: List[float] = []
    for i in range(0, len(dna_clean) - 2, 3):
        codon = dna_clean[i : i + 3]
        if codon in STOP_CODONS:
            break
        w = CODON_TO_WEIGHT.get(codon)
        if w is not None and w > 0:
            log_vals.append(math.log(w))
    if not log_vals:
        return 0.0
    return round(math.exp(sum(log_vals) / len(log_vals)), 4)


def compute_gc_pct(dna: str) -> float:
    dna_clean = re.sub(r"[^ACGT]", "", dna.upper())
    if not dna_clean:
        return 0.0
    gc = sum(1 for b in dna_clean if b in {"G", "C"})
    return round(100.0 * gc / len(dna_clean), 2)


def find_avoided_motifs(dna: str, motifs: Dict[str, str]) -> Dict[str, List[int]]:
    dna_u = dna.upper()
    hits: Dict[str, List[int]] = {}
    for name, seq in motifs.items():
        positions = [m.start() + 1 for m in re.finditer(seq, dna_u)]
        if positions:
            hits[name] = positions
    return hits


def build_baseline_unoptimized_dna(protein_seq: str) -> str:
    """Deterministic uniform non-rare synonymous baseline (w_i >= 0.10) for before/after comparison."""
    codons: List[str] = []
    for idx, aa in enumerate(protein_seq):
        if aa not in ECOLI_K12_WEIGHTS:
            raise ValueError(f"Unsupported amino acid '{aa}' in construct sequence.")
        ranked = sorted(ECOLI_K12_WEIGHTS[aa].items(), key=lambda kv: (-kv[1], kv[0]))
        viable = [c for c, w in ranked if w >= 0.10]
        if not viable:
            viable = [ranked[0][0]]
        codons.append(viable[idx % len(viable)])
    return "".join(codons) + "TAA"


def compute_mrna_5p_dg(dna: str, window_nt: int = MRNA_5P_WINDOW_NT) -> float:
    """
    Deterministic Nussinov/Turner-2004 nearest-neighbor 5' mRNA folding free energy (kcal/mol)
    over the first `window_nt` coding nucleotides (default: 54 nt / 18 codons).
    """
    dna_clean = re.sub(r"[^ACGT]", "", dna.upper())
    rna = dna_clean[:window_nt].replace("T", "U")
    n = len(rna)
    if n < 5:
        return 0.0

    inf = 1e9
    v_dp = [[inf] * n for _ in range(n)]
    w_dp = [[0.0] * n for _ in range(n)]

    for span in range(4, n):
        for i in range(n - span):
            j = i + span
            if (rna[i], rna[j]) in RNA_CANONICAL_PAIRS:
                hp_len = j - i - 1
                best = RNA_HAIRPIN_INIT_DG.get(hp_len, 6.4 + 0.1 * max(0, hp_len - 9))
                if (rna[i + 1], rna[j - 1]) in RNA_CANONICAL_PAIRS and v_dp[i + 1][j - 1] < inf:
                    stack_dg = RNA_STACK_DG.get((rna[i], rna[j], rna[i + 1], rna[j - 1]), -1.0)
                    best = min(best, stack_dg + v_dp[i + 1][j - 1])
                for p in range(i + 1, min(j - 3, i + 7)):
                    for q in range(max(p + 4, j - 6 + (p - i - 1)), j):
                        unpaired = (p - i - 1) + (j - q - 1)
                        if 0 < unpaired <= 6 and v_dp[p][q] < inf:
                            best = min(best, v_dp[p][q] + 2.2 + 0.4 * unpaired)
                for k in range(i + 1, j - 1):
                    best = min(best, w_dp[i + 1][k] + w_dp[k + 1][j - 1] + 4.6)
                v_dp[i][j] = best

            w_val = min(w_dp[i + 1][j], w_dp[i][j - 1], v_dp[i][j])
            for k in range(i, j):
                cand = w_dp[i][k] + w_dp[k + 1][j]
                if cand < w_val:
                    w_val = cand
            w_dp[i][j] = w_val

    return round(min(0.0, w_dp[0][n - 1]), 2)


def compute_sequence_qc_metrics(
    dna: str,
    mrna_5p_window_nt: int = MRNA_5P_WINDOW_NT,
) -> Dict[str, Any]:
    """Computes deterministic sequence QC metrics for expression readiness."""
    dna_u = re.sub(r"[^ACGT]", "", dna.upper())
    homopolymer_runs = len(re.findall(r"(A{6,}|C{6,}|G{6,}|T{6,})", dna_u))
    chi_sites = len(re.findall(r"(?=GCTGGTGG)", dna_u))

    low_weight_count = 0
    low_weight_clusters = 0
    in_low_run = 0
    for i in range(0, len(dna_u) - 2, 3):
        codon = dna_u[i : i + 3]
        if codon in STOP_CODONS:
            break
        w = CODON_TO_WEIGHT.get(codon)
        if w is not None and w < 0.2:
            low_weight_count += 1
            in_low_run += 1
            if in_low_run == 2:
                low_weight_clusters += 1
        else:
            in_low_run = 0

    return {
        "mrna_5p_dG_kcal_mol": compute_mrna_5p_dg(dna_u, window_nt=mrna_5p_window_nt),
        "gc_5p_window_pct": compute_gc_pct(dna_u[:mrna_5p_window_nt]),
        "homopolymer_runs_ge6": homopolymer_runs,
        "chi_site_gctggtgg_count": chi_sites,
        "low_weight_codons_lt_0_2": low_weight_count,
        "low_weight_codon_clusters": low_weight_clusters,
    }


def break_tandem_low_weight_clusters(
    codons: List[str],
    protein_seq: str,
) -> int:
    """BIO-V2-33: Replace codons inside tandem (>=2) low-weight (w < 0.20) clusters with higher-w synonymous codons."""
    subs = 0
    for ci in range(1, len(codons)):
        w_prev = CODON_TO_WEIGHT.get(codons[ci - 1], 1.0)
        w_cur = CODON_TO_WEIGHT.get(codons[ci], 1.0)
        if w_prev < LOW_WEIGHT_THRESHOLD and w_cur < LOW_WEIGHT_THRESHOLD:
            # Prefer upgrading the codon with the highest-weight synonymous alternative
            best_target: Optional[Tuple[float, int, str]] = None
            for idx in (ci, ci - 1):
                aa = protein_seq[idx]
                cur_c = codons[idx]
                for alt_c, alt_w in ECOLI_K12_WEIGHTS[aa].items():
                    if alt_c != cur_c and alt_w >= LOW_WEIGHT_THRESHOLD:
                        if best_target is None or alt_w > best_target[0]:
                            best_target = (alt_w, idx, alt_c)
            if best_target is not None:
                _, idx, alt_c = best_target
                codons[idx] = alt_c
                subs += 1
    return subs


def break_homopolymer_runs(
    codons: List[str],
    protein_seq: str,
    avoid_motifs: Dict[str, str],
    prefer_non_rare: bool = True,
    max_iters: int = 80,
) -> int:
    """BIO-V2-34: Break >=6 nt homopolymer runs (AAAAAA, TTTTTT, GGGGGG, CCCCCC) via synonymous substitutions."""
    hp_re = re.compile(r"(A{6,}|T{6,}|G{6,}|C{6,})")

    def _hp_cost(seq: str) -> Tuple[int, int]:
        runs = hp_re.findall(seq)
        return (sum(len(r) - 5 for r in runs), max((len(r) for r in runs), default=0))

    subs = 0
    for _ in range(max_iters):
        dna = "".join(codons) + "TAA"
        m = hp_re.search(dna)
        if not m:
            break
        cur_excess, cur_maxlen = _hp_cost(dna)
        cur_motif_cnt = len(find_avoided_motifs(dna, avoid_motifs))
        start_nt, end_nt = m.start(), m.end()
        c_start = max(0, start_nt // 3)
        c_end = min(len(codons) - 1, (end_nt - 1) // 3)
        best_choice: Optional[Tuple[int, int, int, float, int, str]] = None
        for ci in range(c_start, c_end + 1):
            aa = protein_seq[ci]
            cur_c = codons[ci]
            for alt_c, alt_w in sorted(ECOLI_K12_WEIGHTS[aa].items(), key=lambda kv: -kv[1]):
                if alt_c == cur_c:
                    continue
                if prefer_non_rare and alt_w < LOW_WEIGHT_THRESHOLD:
                    continue
                trial = codons.copy()
                trial[ci] = alt_c
                trial_dna = "".join(trial) + "TAA"
                new_excess, new_maxlen = _hp_cost(trial_dna)
                if not (new_excess < cur_excess or new_maxlen < cur_maxlen):
                    continue
                if len(find_avoided_motifs(trial_dna, avoid_motifs)) > cur_motif_cnt:
                    continue
                # Avoid creating a tandem low-weight cluster
                w_left = CODON_TO_WEIGHT.get(trial[ci - 1], 1.0) if ci > 0 else 1.0
                w_right = CODON_TO_WEIGHT.get(trial[ci + 1], 1.0) if ci + 1 < len(trial) else 1.0
                cluster_pen = 1 if (alt_w < LOW_WEIGHT_THRESHOLD and (w_left < LOW_WEIGHT_THRESHOLD or w_right < LOW_WEIGHT_THRESHOLD)) else 0
                cand_key = (-cluster_pen, -(new_excess), -(new_maxlen), alt_w)
                if best_choice is None or cand_key > best_choice[:4]:
                    best_choice = (*cand_key, ci, alt_c)
        if best_choice is not None:
            _, _, _, _, ci, alt_c = best_choice
            codons[ci] = alt_c
            subs += 1
        else:
            break
    return subs


def optimize_sequence_jcat(
    protein_seq: str,
    avoid_motifs: Dict[str, str],
    balanced_sampling: bool = False,
    seed: int = 42,
) -> Tuple[str, int]:
    """
    JCat-standard E. coli K-12 optimization:
      1. Assigns highest-w_i codon to every residue (or samples proportionally to w_i
         when `balanced_sampling=True`).
      2. Iteratively eliminates any internal restriction sites / RBS motifs using the
         highest-w_i synonymous substitution at overlapping codon positions.
    """
    rng = random.Random(seed) if balanced_sampling else None
    codons: List[str] = []
    for aa in protein_seq:
        if aa not in ECOLI_K12_WEIGHTS:
            raise ValueError(f"Unsupported amino acid '{aa}' in construct sequence.")
        if balanced_sampling and rng is not None:
            items = sorted(ECOLI_K12_WEIGHTS[aa].items(), key=lambda kv: kv[0])
            choices = [c for c, _ in items]
            weights = [w for _, w in items]
            picked = rng.choices(choices, weights=weights, k=1)[0]
            codons.append(picked)
        else:
            best_codon = max(ECOLI_K12_WEIGHTS[aa].items(), key=lambda kv: (kv[1], kv[0]))[0]
            codons.append(best_codon)

    substitutions = 0
    for _ in range(50):
        dna = "".join(codons) + "TAA"
        hits = find_avoided_motifs(dna, avoid_motifs)
        if not hits:
            break
        fixed_any = False
        for motif_name, pos_list in hits.items():
            motif_len = len(avoid_motifs[motif_name])
            for pos1 in pos_list:
                start_nt = pos1 - 1
                end_nt = start_nt + motif_len
                c_start = max(0, start_nt // 3)
                c_end = min(len(codons) - 1, (end_nt - 1) // 3)

                best_choice: Optional[Tuple[float, int, str]] = None
                for ci in range(c_start, c_end + 1):
                    aa = protein_seq[ci]
                    cur_c = codons[ci]
                    for alt_c, w in sorted(ECOLI_K12_WEIGHTS[aa].items(), key=lambda kv: -kv[1]):
                        if alt_c == cur_c:
                            continue
                        trial = codons.copy()
                        trial[ci] = alt_c
                        trial_dna = "".join(trial) + "TAA"
                        local_slice = trial_dna[max(0, start_nt - 6) : min(len(trial_dna), end_nt + 6)]
                        if avoid_motifs[motif_name] not in local_slice:
                            if best_choice is None or w > best_choice[0]:
                                best_choice = (w, ci, alt_c)
                            break
                if best_choice is not None:
                    _, ci, alt_c = best_choice
                    codons[ci] = alt_c
                    substitutions += 1
                    fixed_any = True
                    break
            if fixed_any:
                break
        if not fixed_any:
            break

    substitutions += break_tandem_low_weight_clusters(codons, protein_seq)
    substitutions += break_homopolymer_runs(codons, protein_seq, avoid_motifs, prefer_non_rare=True)
    return "".join(codons) + "TAA", substitutions


def optimize_sequence_harmonized(
    protein_seq: str,
    avoid_motifs: Dict[str, str],
    seed: int = 42,
) -> Tuple[str, int]:
    """
    Harmonized E. coli K-12 codon sampling (deterministic seed) targeting:
      - 0.80 <= CAI <= 0.92
      - rare-codon fraction < 5% (AGG, AGA, ATA/AUA, CTA/CUA, CGA, CCC)
      - GC content 45-58%
      - 0 internal cloning restriction sites / avoided motifs
    """
    rng = random.Random(seed)
    codons: List[str] = []
    for aa in protein_seq:
        if aa not in ECOLI_K12_WEIGHTS:
            raise ValueError(f"Unsupported amino acid '{aa}' in construct sequence.")
        items = [(c, w) for c, w in sorted(ECOLI_K12_WEIGHTS[aa].items()) if c not in ECOLI_RARE_CODONS]
        if not items:
            items = sorted(ECOLI_K12_WEIGHTS[aa].items())
        choices = [c for c, _ in items]
        weights = [w ** 1.35 for _, w in items]
        codons.append(rng.choices(choices, weights=weights, k=1)[0])

    # Tune CAI into [0.80, 0.92] and GC% into [45.0, 58.0] without introducing rare codons
    for _ in range(len(codons) * 3):
        dna_now = "".join(codons) + "TAA"
        cur_cai = compute_cai(dna_now)
        cur_gc = compute_gc_pct(dna_now)
        if 0.80 <= cur_cai <= 0.92 and 45.0 <= cur_gc <= 58.0:
            break

        changed = False
        indices = list(range(len(codons)))
        rng.shuffle(indices)
        for ci in indices:
            aa = protein_seq[ci]
            cur_c = codons[ci]
            cur_w = ECOLI_K12_WEIGHTS[aa][cur_c]
            cur_c_gc = cur_c.count("G") + cur_c.count("C")
            alts = [(c, w) for c, w in ECOLI_K12_WEIGHTS[aa].items() if c != cur_c and c not in ECOLI_RARE_CODONS]
            if not alts:
                continue

            best_alt = None
            if cur_cai < 0.80:
                higher = [(w, c) for c, w in alts if w > cur_w]
                if higher:
                    higher.sort(reverse=True)
                    best_alt = higher[0][1]
            elif cur_cai > 0.92:
                lower = [(w, c) for c, w in alts if 0.25 <= w < cur_w]
                if lower:
                    lower.sort(reverse=True)
                    best_alt = lower[0][1]
            elif cur_gc < 45.0:
                gc_up = [(c.count("G") + c.count("C"), w, c) for c, w in alts if (c.count("G") + c.count("C")) > cur_c_gc and w >= 0.25]
                if gc_up:
                    gc_up.sort(reverse=True)
                    best_alt = gc_up[0][2]
            elif cur_gc > 58.0:
                gc_dn = [(c.count("G") + c.count("C"), -w, c) for c, w in alts if (c.count("G") + c.count("C")) < cur_c_gc and w >= 0.25]
                if gc_dn:
                    gc_dn.sort()
                    best_alt = gc_dn[0][2]

            if best_alt is not None:
                codons[ci] = best_alt
                changed = True
                break
        if not changed:
            break

    # Eliminate avoided cloning restriction sites & RBS motifs
    substitutions = 0
    for _ in range(50):
        dna = "".join(codons) + "TAA"
        hits = find_avoided_motifs(dna, avoid_motifs)
        if not hits:
            break
        fixed_any = False
        for motif_name, pos_list in hits.items():
            motif_len = len(avoid_motifs[motif_name])
            for pos1 in pos_list:
                start_nt = pos1 - 1
                end_nt = start_nt + motif_len
                c_start = max(0, start_nt // 3)
                c_end = min(len(codons) - 1, (end_nt - 1) // 3)

                best_choice: Optional[Tuple[float, int, str]] = None
                for ci in range(c_start, c_end + 1):
                    aa = protein_seq[ci]
                    cur_c = codons[ci]
                    for alt_c, w in sorted(ECOLI_K12_WEIGHTS[aa].items(), key=lambda kv: -kv[1]):
                        if alt_c == cur_c or alt_c in ECOLI_RARE_CODONS:
                            continue
                        trial = codons.copy()
                        trial[ci] = alt_c
                        trial_dna = "".join(trial) + "TAA"
                        local_slice = trial_dna[max(0, start_nt - 6) : min(len(trial_dna), end_nt + 6)]
                        if avoid_motifs[motif_name] not in local_slice:
                            if best_choice is None or w > best_choice[0]:
                                best_choice = (w, ci, alt_c)
                            break
                if best_choice is not None:
                    _, ci, alt_c = best_choice
                    codons[ci] = alt_c
                    substitutions += 1
                    fixed_any = True
                    break
            if fixed_any:
                break
        if not fixed_any:
            break

    substitutions += break_tandem_low_weight_clusters(codons, protein_seq)
    substitutions += break_homopolymer_runs(codons, protein_seq, avoid_motifs, prefer_non_rare=True)
    return "".join(codons) + "TAA", substitutions


def compute_sliding_window_profile(
    dna_before: str,
    dna_after: str,
    window_codons: int = 20,
    step_codons: int = 5,
) -> List[Dict[str, Any]]:
    """Computes sliding-window CAI and GC% along the coding sequence, including the exact tail window."""
    n_codons = min(len(dna_before), len(dna_after)) // 3
    rows: List[Dict[str, Any]] = []
    if n_codons == 0:
        return rows
    starts = list(range(0, max(1, n_codons - window_codons + 1), step_codons))
    if not starts or starts[-1] + window_codons < n_codons:
        starts.append(max(0, n_codons - window_codons))

    for start_c in starts:
        end_c = min(n_codons, start_c + window_codons)
        sub_b = dna_before[start_c * 3 : end_c * 3]
        sub_a = dna_after[start_c * 3 : end_c * 3]
        rows.append(
            {
                "window_start_bp": start_c * 3 + 1,
                "window_end_bp": end_c * 3,
                "window_mid_bp": (start_c * 3 + end_c * 3) // 2,
                "before_cai": compute_cai(sub_b),
                "after_cai": compute_cai(sub_a),
                "before_gc_pct": compute_gc_pct(sub_b),
                "after_gc_pct": compute_gc_pct(sub_a),
            }
        )
    return rows


def load_domain_bands(run_dir: Path, construct_id: str) -> List[Dict[str, Any]]:
    """Loads construct domain intervals (bp) from Step 2.3 components table for figure shading."""
    comp_path = run_dir / "tables" / "step2_3_construct_components.csv"
    if not comp_path.exists():
        return []

    grouped: Dict[str, Tuple[int, int]] = {}
    try:
        with comp_path.open("r", encoding="utf-8-sig", newline="") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                if row.get("construct_id", "").strip().lower() != construct_id.lower():
                    continue
                ctype = row.get("component_type", "").strip()
                if ctype not in DOMAIN_BAND_STYLE:
                    continue
                s_aa = int(row["start_pos"])
                e_aa = int(row["end_pos"])
                if ctype not in grouped:
                    grouped[ctype] = (s_aa, e_aa)
                else:
                    prev_s, prev_e = grouped[ctype]
                    grouped[ctype] = (min(prev_s, s_aa), max(prev_e, e_aa))
    except Exception:
        return []

    bands: List[Dict[str, Any]] = []
    for ctype, (s_aa, e_aa) in grouped.items():
        label, color = DOMAIN_BAND_STYLE[ctype]
        bands.append(
            {
                "component_type": ctype,
                "label": label,
                "color": color,
                "start_bp": (s_aa - 1) * 3 + 1,
                "end_bp": e_aa * 3,
            }
        )
    bands.sort(key=lambda b: b["start_bp"])
    return bands


def generate_codon_optimization_figure(
    png_path: Path,
    svg_path: Path,
    cid: str,
    adj_name: str,
    profile_rows: Sequence[Dict[str, Any]],
    summary: Dict[str, Any],
    domain_bands: Sequence[Dict[str, Any]] = (),
) -> None:
    if plt is None or not profile_rows:
        return

    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.4), dpi=300)

    x_bp = [int(r["window_mid_bp"]) for r in profile_rows]
    b_cai = [float(r["before_cai"]) for r in profile_rows]
    a_cai = [float(r["after_cai"]) for r in profile_rows]
    b_gc = [float(r["before_gc_pct"]) for r in profile_rows]
    a_gc = [float(r["after_gc_pct"]) for r in profile_rows]
    x_max = int(summary.get("optimized_length_bp", max(x_bp)))

    def _add_domain_bands(ax: Any, y_text: float, va: str = "bottom") -> None:
        for b in domain_bands:
            ax.axvspan(b["start_bp"], b["end_bp"], color=b["color"], alpha=0.11, zorder=0)
            if (b["end_bp"] - b["start_bp"]) >= 60:
                ax.text(
                    0.5 * (b["start_bp"] + b["end_bp"]),
                    y_text,
                    b["label"],
                    ha="center",
                    va=va,
                    fontsize=7.0,
                    color="#475569",
                    alpha=0.90,
                )

    # --- Panel A: Codon Adaptation Index (CAI) Profile ---
    ax0 = axes[0]
    _add_domain_bands(ax0, y_text=0.025, va="bottom")
    ax0.axhspan(0.80, 1.05, color="#dcfce7", alpha=0.55, label="Optimal Expression Zone (>= 0.80)")
    ax0.plot(x_bp, b_cai, color="#64748b", lw=1.6, ls="--", label=f"Baseline Reference (CAI = {summary['baseline_cai']:.4f})")
    ax0.plot(x_bp, a_cai, color="#0f766e", lw=2.2, label=f"Optimized CDS (CAI = {summary['optimized_cai']:.4f})")
    ax0.axhline(0.80, color="#15803d", lw=1.0, ls=":")
    ax0.set_xlim(1, x_max)
    ax0.set_ylim(0.0, 1.06)
    ax0.set_xlabel("Coding Sequence Position (bp)")
    ax0.set_ylabel("Codon Adaptation Index (CAI)")
    ax0.set_title(f"A. E. coli K-12 CAI Profile ({cid} - {adj_name})")
    ax0.legend(
        frameon=True,
        facecolor="white",
        edgecolor="#e2e8f0",
        framealpha=0.92,
        fontsize=8.2,
        loc="center right",
        bbox_to_anchor=(0.985, 0.52),
    )
    ax0.grid(True, linestyle=":", alpha=0.4)

    # --- Panel B: Sliding-Window GC Content (%) Profile ---
    ax1 = axes[1]
    _add_domain_bands(ax1, y_text=82.8, va="top")
    ax1.axhspan(30.0, 70.0, color="#e0f2fe", alpha=0.55, label="Acceptable GC Range (30%-70%)")
    ax1.axhspan(45.0, 60.0, color="#bae6fd", alpha=0.45, label="Ideal E. coli GC Band (45%-60%)")
    ax1.plot(x_bp, b_gc, color="#64748b", lw=1.5, ls="--", label=f"Baseline GC ({summary['baseline_gc_pct']:.2f}%)")
    ax1.plot(x_bp, a_gc, color="#1d4ed8", lw=2.1, label=f"Optimized GC ({summary['optimized_gc_pct']:.2f}%)")
    ax1.set_xlim(1, x_max)
    ax1.set_ylim(15.0, 85.0)
    ax1.set_xlabel("Coding Sequence Position (bp)")
    ax1.set_ylabel("GC Content (%)")
    ax1.set_title(f"B. Sliding-Window GC Content ({summary['optimized_length_bp']} bp)")
    ax1.legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", framealpha=0.92, fontsize=8.2, loc="lower right")
    ax1.grid(True, linestyle=":", alpha=0.4)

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
        description="Step 2.7: Codon Optimization & Expression Readiness Analysis (E. coli K-12).",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument("--construct-id", default=None, help="Optional construct ID override.")
    parser.add_argument(
        "--jcat-dna",
        default=None,
        help="Optional path to external JCat-optimized DNA FASTA/TXT file (if omitted, runs built-in JCat algorithm).",
    )
    parser.add_argument(
        "--append-his-tag",
        action="store_true",
        default=True,
        help="Append C-terminal 6xHis-tag (HHHHHH) prior to stop codon (default: enabled).",
    )
    parser.add_argument(
        "--no-his-tag",
        action="store_true",
        help="Disable C-terminal 6xHis-tag.",
    )
    parser.add_argument("--min-cai", type=float, default=0.80, help="Minimum CAI for PASS (default: 0.80).")
    parser.add_argument(
        "--cai-mode",
        choices=["harmonized", "max"],
        default="harmonized",
        help="Codon optimization mode: 'harmonized' (weighted sampling targeting CAI 0.80-0.92, GC 45-58%%, <5%% rare codons) or 'max' (highest-frequency codon selection) (default: harmonized).",
    )
    parser.add_argument(
        "--balanced-sampling",
        action="store_true",
        default=False,
        help="Sample synonymous codons proportionally to E. coli K-12 weights instead of strict greedy max-w_i.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Deterministic RNG seed used when --balanced-sampling is enabled (default: 42).",
    )
    return parser.parse_args()


def main() -> int:
    start_time = time.perf_counter()
    args = parse_args()
    run_dir = Path(args.run_dir)
    seqs_dir = run_dir / "sequences"
    tables_dir = run_dir / "tables"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"
    for d in (seqs_dir, tables_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    cid, adj_name, raw_prot = load_winning_construct(run_dir, args.construct_id)
    use_his = not args.no_his_tag
    target_prot = raw_prot + ("HHHHHH" if use_his else "")

    baseline_dna = build_baseline_unoptimized_dna(target_prot)

    if args.jcat_dna:
        jcat_path = Path(args.jcat_dna)
        if not jcat_path.exists():
            raise FileNotFoundError(f"External JCat DNA file not found: {jcat_path}")
        lines = [ln.strip() for ln in jcat_path.read_text(encoding="utf-8-sig").splitlines() if ln.strip() and not ln.startswith(">")]
        optimized_dna = re.sub(r"[^ACGT]", "", "".join(lines).upper())
        source_mode = f"External JCat Server ({jcat_path.name})"
        avoidance_subs = 0
        resolved_cai_mode = "external"
    elif args.cai_mode == "harmonized" and not args.balanced_sampling:
        optimized_dna, avoidance_subs = optimize_sequence_harmonized(
            target_prot,
            DEFAULT_AVOID_MOTIFS,
            seed=args.seed,
        )
        resolved_cai_mode = "harmonized"
        source_mode = f"Built-in Harmonized Codon Sampling (seed={args.seed}, target CAI 0.80-0.92, GC 45-58%, E. coli K-12)"
    else:
        optimized_dna, avoidance_subs = optimize_sequence_jcat(
            target_prot,
            DEFAULT_AVOID_MOTIFS,
            balanced_sampling=args.balanced_sampling,
            seed=args.seed,
        )
        resolved_cai_mode = "max" if not args.balanced_sampling else "balanced_sampling"
        if args.balanced_sampling:
            source_mode = f"Built-in JCat Balanced Sampling (w_i-proportional, seed={args.seed}, E. coli K-12)"
        else:
            source_mode = "Built-in JCat Algorithm (Sharp & Li 1987 / Grote et al. 2005 E. coli K-12)"

    translated_check = translate_dna(optimized_dna)
    translation_exact = (translated_check == target_prot) or (translated_check == raw_prot)
    if not translation_exact:
        raise RuntimeError(
            f"Translation verification FAILED! Translated length {len(translated_check)} aa "
            f"does not match target construct ({len(target_prot)} aa)."
        )

    base_cai = compute_cai(baseline_dna)
    opt_cai = compute_cai(optimized_dna)
    base_gc = compute_gc_pct(baseline_dna)
    opt_gc = compute_gc_pct(optimized_dna)
    rare_codon_fraction = compute_rare_codon_fraction(optimized_dna)
    remaining_motifs = find_avoided_motifs(optimized_dna, DEFAULT_AVOID_MOTIFS)
    internal_site_counts = {name: len(pos_list) for name, pos_list in remaining_motifs.items()}
    qc_metrics = compute_sequence_qc_metrics(optimized_dna, mrna_5p_window_nt=MRNA_5P_WINDOW_NT)

    # Save optimized CDS FASTA
    cds_fasta = seqs_dir / "step2_7_optimized_cds.fasta"
    wrapped = "\n".join(optimized_dna[i : i + 80] for i in range(0, len(optimized_dna), 80))
    cds_fasta.write_text(
        f">{cid}_optimized_EcoliK12|len={len(optimized_dna)}bp|CAI={opt_cai}|GC={opt_gc}%|HisTag={use_his}\n{wrapped}\n",
        encoding="utf-8",
    )

    profile_rows = compute_sliding_window_profile(baseline_dna, optimized_dna)
    domain_bands = load_domain_bands(run_dir, cid)
    summary_dict = {
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "host_organism": "Escherichia coli (strain K-12)",
        "cai_mode": resolved_cai_mode,
        "optimization_source": source_mode,
        "protein_length_aa": len(target_prot),
        "includes_6xHis_tag": use_his,
        "optimized_length_bp": len(optimized_dna),
        "baseline_cai": base_cai,
        "optimized_cai": opt_cai,
        "rare_codon_fraction": rare_codon_fraction,
        "baseline_gc_pct": base_gc,
        "optimized_gc_pct": opt_gc,
        "gc_5p_window_pct": qc_metrics["gc_5p_window_pct"],
        "motif_avoidance_substitutions": avoidance_subs,
        "internal_cloning_sites_remaining": len(remaining_motifs),
        "translation_verified_100pct": translation_exact,
        "mrna_5p_dG_kcal_mol": qc_metrics["mrna_5p_dG_kcal_mol"],
        "homopolymer_runs_ge6": qc_metrics["homopolymer_runs_ge6"],
        "chi_site_gctggtgg_count": qc_metrics["chi_site_gctggtgg_count"],
        "low_weight_codons_lt_0_2": qc_metrics["low_weight_codons_lt_0_2"],
        "low_weight_codon_clusters": qc_metrics["low_weight_codon_clusters"],
    }

    summary_csv = tables_dir / "step2_7_codon_optimization_summary.csv"
    profile_csv = tables_dir / "step2_7_sliding_window_profile.csv"
    fig_png = figs_dir / "step2_7_codon_optimization.png"
    fig_svg = figs_dir / "step2_7_codon_optimization.svg"
    metrics_path = metrics_dir / "step2_7_metrics.json"
    summary_md_path = metrics_dir / "step2_7_summary.md"

    write_csv(summary_csv, [summary_dict])
    write_csv(profile_csv, profile_rows)
    generate_codon_optimization_figure(
        fig_png,
        fig_svg,
        cid,
        adj_name,
        profile_rows,
        summary_dict,
        domain_bands=domain_bands,
    )

    gc_low, gc_high = (45.0, 58.0) if resolved_cai_mode == "harmonized" else (30.0, 70.0)
    gc_target_range_str = f"{gc_low:.1f}-{gc_high:.1f}"

    warnings: List[str] = []
    if qc_metrics["mrna_5p_dG_kcal_mol"] < MRNA_5P_DG_WARN_THRESHOLD:
        warnings.append(
            f"5' mRNA secondary structure (first {MRNA_5P_WINDOW_NT} nt) is stable "
            f"(dG = {qc_metrics['mrna_5p_dG_kcal_mol']:.2f} kcal/mol < {MRNA_5P_DG_WARN_THRESHOLD:.1f} kcal/mol), "
            "which may impede translation initiation."
        )
    if opt_cai < args.min_cai:
        warnings.append(f"Optimized CAI ({opt_cai:.4f}) is below target threshold ({args.min_cai:.2f}).")
    if not (gc_low <= opt_gc <= gc_high):
        warnings.append(f"Optimized GC content ({opt_gc:.2f}%) is outside the {gc_low:.1f}%–{gc_high:.1f}% target range.")
    if qc_metrics["low_weight_codon_clusters"] >= 1:
        warnings.append(
            f"Detected {qc_metrics['low_weight_codon_clusters']} tandem low-weight codon cluster(s) "
            "(>= 2 consecutive codons with w_i < 0.20), which may cause ribosome pausing."
        )
    if qc_metrics["homopolymer_runs_ge6"] >= 1:
        warnings.append(
            f"Detected {qc_metrics['homopolymer_runs_ge6']} homopolymer run(s) (>= 6 nt: AAAAAA/TTTTTT/GGGGGG/CCCCCC), "
            "which may increase polymerase slippage or synthesis difficulty."
        )
    if remaining_motifs:
        warnings.append(f"Unresolved avoided motifs remaining: {', '.join(sorted(remaining_motifs.keys()))}.")

    qc_pass = (opt_cai >= args.min_cai) and (gc_low <= opt_gc <= gc_high) and translation_exact and (len(remaining_motifs) == 0)
    # B-16: a CDS that does not back-translate exactly is an identity FAIL
    # (exit 1); CAI/GC/motif shortfalls are WARN (exit 0, completed result).
    if not translation_exact:
        run_status = "FAIL"
        warnings.append(
            "FAIL: optimized CDS does not back-translate exactly to the "
            "target protein; do not clone this sequence.")
    else:
        run_status = "PASS" if qc_pass else "WARN"

    fig_caption = (
        f"Step 2.7 Codon Optimization Profile for {cid} ({adj_name}) in Escherichia coli K-12 "
        f"({len(optimized_dna)} bp including {'C-terminal 6xHis-tag + ' if use_his else ''}stop codon; "
        f"method: {source_mode}; baseline: {BASELINE_METHOD_NAME}). Panel A shows the sliding-window Codon Adaptation Index (CAI) "
        f"improvement from baseline ({base_cai:.4f}) to optimized CDS ({opt_cai:.4f}; benchmark >= 0.80) across shaded construct domains. "
        f"Panel B displays the sliding-window GC content profile (optimized GC = {opt_gc:.2f}%, target "
        f"{gc_low:.1f}%–{gc_high:.1f}%, 5' {MRNA_5P_WINDOW_NT}-nt window GC = {qc_metrics['gc_5p_window_pct']:.2f}%; "
        f"{len(remaining_motifs)} internal cloning-site/RBS conflicts; "
        f"5' mRNA dG = {qc_metrics['mrna_5p_dG_kcal_mol']:.2f} kcal/mol)."
    )

    metrics_payload = {
        "step": "2.7_codon_optimization",
        "step_name": "Codon Optimization (E. coli K-12)",
        "status": run_status,
        "qc_status": run_status,
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "cai_mode": resolved_cai_mode,
        "cai": opt_cai,
        "rare_codon_fraction": rare_codon_fraction,
        "gc_content": opt_gc,
        "gc_5p_window_pct": qc_metrics["gc_5p_window_pct"],
        "internal_restriction_site_counts": internal_site_counts,
        "parameters": {
            "host_organism": "Escherichia coli (strain K-12)",
            "cai_mode": resolved_cai_mode,
            "optimization_source": source_mode,
            "baseline_method": BASELINE_METHOD_NAME,
            "balanced_sampling": bool(args.balanced_sampling),
            "includes_6xHis_tag": use_his,
            "min_cai_threshold": args.min_cai,
            "gc_target_range_pct": gc_target_range_str,
            "mrna_5p_window_nt": MRNA_5P_WINDOW_NT,
            "avoided_motifs": list(DEFAULT_AVOID_MOTIFS.keys()),
        },
        "codon_stats": summary_dict,
        "remaining_motif_hits": remaining_motifs,
        "warnings": warnings,
        "outputs": {
            "tables": [str(summary_csv), str(profile_csv)],
            "figures": [str(fig_png)],
            "figure_captions": {
                fig_png.name: fig_caption,
            },
            "optimized_cds_fasta": str(cds_fasta),
            "codon_summary_csv": str(summary_csv),
            "sliding_window_csv": str(profile_csv),
            "summary_figure_png": str(fig_png),
            "summary_figure_svg": str(fig_svg),
            "summary_markdown": str(summary_md_path),
        },
    }
    attach_stage2_telemetry(
        metrics_payload,
        start_time=start_time,
        step_id="step2_7",
        run_dir=run_dir,
        summary=f"{cid}: CAI={opt_cai:.4f}, GC={opt_gc:.2f}%, rare={rare_codon_fraction:.4f}, hp={qc_metrics['homopolymer_runs_ge6']}",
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
    captions[fig_png.name] = fig_caption
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    warnings_note = (
        "No sequence QC or expression readiness warnings triggered."
        if not warnings
        else "Warnings triggered: " + " | ".join(warnings)
    )
    his_desc = f"6xHis-tag (HHHHHH) -> {len(target_prot)} aa" if use_his else "no His-tag"

    md_text = f"""# Step 2.7: Codon Optimization & Expression Readiness (*E. coli* K-12)

## 1. Scientific Rationale & Method

- **Construct & Host:** **{cid}** (`{adj_name}`, `{len(raw_prot)} aa` + `{his_desc}`; `{len(optimized_dna)} bp` including stop codon) optimized for expression in *Escherichia coli* (strain K-12).
- **Optimization Engine:** `{source_mode}` using Sharp & Li (1987) / JCat (Grote et al., 2005) relative adaptiveness weights (`w_i`), with synonymous avoidance of internal cloning restriction sites (`BamHI`, `XhoI`, `NcoI`, `NdeI`, `EcoRI`, `HindIII`) and internal Shine-Dalgarno RBS motifs (`AGGAGG`).
- **Reference Baseline & QC:** Compared against `{BASELINE_METHOD_NAME}` (uniform cycling over non-rare synonymous codons with `w_i >= 0.10`), plus deterministic 5' mRNA folding free energy (`first {MRNA_5P_WINDOW_NT} nt`, Turner-2004 nearest-neighbor DP), homopolymer (`>= 6` nt), Chi site (`GCTGGTGG`), and rare-codon cluster (`w_i < 0.2`) QC checks.

## 2. Key Deterministic Findings

| Metric | Baseline Reference | Optimized CDS (*E. coli* K-12) | Publication Benchmark / Scope |
| :--- | :---: | :---: | :--- |
| **Codon Adaptation Index (CAI)** | {base_cai:.4f} | **{opt_cai:.4f}** | `>= 0.80` (ideal `0.95–1.00`) |
| **GC Content (%)** | {base_gc:.2f}% | **{opt_gc:.2f}%** | `30.0% – 70.0%` (ideal `45–60%`) |
| **5' mRNA Folding ΔG (`{MRNA_5P_WINDOW_NT}` nt)** | — | **{qc_metrics['mrna_5p_dG_kcal_mol']:.2f} kcal/mol** | Warn if `< -15.0 kcal/mol` (initiation steric block) |
| **Homopolymer Runs (`>= 6` nt)** | — | **`{qc_metrics['homopolymer_runs_ge6']}`** | `0` preferred (polymerase slippage risk) |
| **Chi Sites (`GCTGGTGG`)** | — | **`{qc_metrics['chi_site_gctggtgg_count']}`** | `0` preferred (RecBCD recombination hotspot) |
| **Low-Weight Codons / Clusters (`w_i < 0.2`)** | — | **`{qc_metrics['low_weight_codons_lt_0_2']}` / `{qc_metrics['low_weight_codon_clusters']}`** | Minimal rare codons and zero clusters (`>= 2` contiguous) |
| **Internal Cloning Sites / RBS Conflicts** | — | **`{len(remaining_motifs)}`** | `0` (`{avoidance_subs}` synonymous avoidance substitutions) |
| **Exact Amino Acid Translation** | — | **100% Match** | Exact back-translation verified (`{len(target_prot)} aa`) |

## 3. QC Assessment & Transparency Notes

- **Status:** `{run_status}` (`qc_status`: `{run_status}` | `balanced_sampling`: `{bool(args.balanced_sampling)}`).
- **QC Warnings:** {warnings_note}
- **Sliding-Window Coverage:** `tables/step2_7_sliding_window_profile.csv` spans `1–{len(optimized_dna)} bp` across `{len(profile_rows)}` windows, including the terminal tail window to `{profile_rows[-1]['window_end_bp']} bp`, with domain shading bands mapped from `tables/step2_3_construct_components.csv`.

### Output Files

- Optimized DNA CDS FASTA: `sequences/step2_7_optimized_cds.fasta`
- Codon optimization summary CSV: `tables/step2_7_codon_optimization_summary.csv`
- Sliding-window CAI & GC% profile CSV: `tables/step2_7_sliding_window_profile.csv`
- 300 DPI CAI & GC% figure: `figures/step2_7_codon_optimization.png` (editable vector: `figures/step2_7_codon_optimization.svg`)
"""
    summary_md_path.write_text(md_text, encoding="utf-8")

    print(
        f"[Step 2.7] Completed ({run_status}). {cid}: {len(optimized_dna)} bp | "
        f"CAI {base_cai:.4f} -> {opt_cai:.4f} | GC = {opt_gc:.2f}% | "
        f"Internal motif conflicts = {len(remaining_motifs)} | CDS -> {cds_fasta}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())