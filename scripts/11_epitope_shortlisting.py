#!/usr/bin/env python3
"""
Step 2.2c: Adaptive Antigen-Balanced Final Epitope Shortlisting & Master Table.

Supports two execution modes:
1. Option 1 — Automated Top-Ranked & Adaptive Antigen-Balanced Selection (Default):
   - Reads safe, non-allergenic, non-toxic, off-target-free, antigenic candidates from
     `tables/step2_2b_epitope_screening_passed.csv` (ranked by `final_priority_score`).
   - Enforces within-class non-overlapping coordinates/substrings (CTL vs CTL, HTL vs HTL,
     B-cell vs B-cell) so redundant shifted variants within the same class are excluded
     while allowing biologically beneficial cross-class T-cell/B-cell colocalization.
   - Dynamically adapts per-protein caps (`ceil(class_target / N_qualifying_proteins)`)
     so that:
     * When few parent proteins exist (e.g., 2-3 proteins), multiple top non-overlapping
       epitopes per protein are selected to build a strong, full-strength construct.
     * When many parent proteins exist (e.g., 12-15 proteins), each qualifying protein
       contributes its highest-scoring epitope(s) up to the class budget without any
       single large antigen dominating the construct.
2. Option 2 — Researcher-Selected Epitopes / Custom Budgets:
   - Accepts explicit researcher-chosen epitope sequences (`--selected-epitopes` or
     `--selected-file` containing one sequence per line or a CSV with an `epitope` column),
     verifies their Step 2.2b safety/antigenicity status, and compiles the Master Table.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from stage1_utils import build_execution_telemetry, utc_now_iso, write_json_atomic
from stage2_schema import attach_stage2_telemetry
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None


PARENT_ID_SPLIT_RE = re.compile(r";(?=[A-Z0-9_.-]+\|[A-Z0-9])", re.IGNORECASE)
UNIPROT_ACC_TOKEN_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
    re.IGNORECASE,
)

# Built-in IEDB/AFND Global Reference Panel Allele Frequencies (allele frequency p in [0, 1])
# Used for greedy HLA diversity optimization and diploid Hardy-Weinberg coverage estimation (Bui et al. 2006).
AFND_MHC_I_ALLELE_FREQS: Dict[str, float] = {
    "HLA-A*02:01": 0.245, "HLA-A*01:01": 0.105, "HLA-A*03:01": 0.095, "HLA-A*24:02": 0.145,
    "HLA-A*11:01": 0.115, "HLA-A*23:01": 0.032, "HLA-A*26:01": 0.035, "HLA-A*30:01": 0.028,
    "HLA-A*30:02": 0.022, "HLA-A*31:01": 0.034, "HLA-A*32:01": 0.026, "HLA-A*33:01": 0.030,
    "HLA-A*68:01": 0.035, "HLA-A*68:02": 0.022, "HLA-A*02:03": 0.018, "HLA-A*02:06": 0.038,
    "HLA-B*07:02": 0.092, "HLA-B*08:01": 0.068, "HLA-B*15:01": 0.055, "HLA-B*35:01": 0.072,
    "HLA-B*40:01": 0.065, "HLA-B*44:02": 0.052, "HLA-B*44:03": 0.044, "HLA-B*51:01": 0.060,
    "HLA-B*53:01": 0.025, "HLA-B*57:01": 0.031, "HLA-B*58:01": 0.042,
}
AFND_MHC_II_ALLELE_FREQS: Dict[str, float] = {
    "HLA-DRB1*01:01": 0.075, "HLA-DRB1*03:01": 0.095, "HLA-DRB1*04:01": 0.065, "HLA-DRB1*04:05": 0.055,
    "HLA-DRB1*07:01": 0.115, "HLA-DRB1*08:02": 0.032, "HLA-DRB1*09:01": 0.062, "HLA-DRB1*11:01": 0.090,
    "HLA-DRB1*12:01": 0.045, "HLA-DRB1*13:02": 0.048, "HLA-DRB1*15:01": 0.125,
    "HLA-DRB3*01:01": 0.140, "HLA-DRB3*02:02": 0.160, "HLA-DRB4*01:01": 0.210, "HLA-DRB5*01:01": 0.120,
    "HLA-DQA1*05:01/DQB1*02:01": 0.110, "HLA-DQA1*05:01/DQB1*03:01": 0.145,
    "HLA-DQA1*03:01/DQB1*03:02": 0.095, "HLA-DQA1*04:01/DQB1*04:02": 0.042,
    "HLA-DQA1*01:01/DQB1*05:01": 0.105, "HLA-DQA1*01:02/DQB1*06:02": 0.115,
    "HLA-DPA1*02:01/DPB1*01:01": 0.085, "HLA-DPA1*01:03/DPB1*02:01": 0.175,
    "HLA-DPA1*01:03/DPB1*04:01": 0.265, "HLA-DPA1*03:01/DPB1*04:02": 0.145,
    "HLA-DPA1*02:01/DPB1*05:01": 0.155, "HLA-DPA1*02:01/DPB1*14:01": 0.040,
}


@dataclass
class PassedEpitopeCandidate:
    final_class_rank: int
    epitope_type: str  # MHC-I | MHC-II | Linear-B-cell
    epitope: str
    length: int
    parent_count: int
    parent_ids: List[str]
    parent_accessions: List[str]
    gene_symbols: List[str]
    parent_positions: str
    parsed_spans: List[Tuple[str, int, int]]  # (parent_acc, start, end)
    bound_alleles_count: int
    allele_panel_coverage_pct: float
    bound_alleles: str
    min_percentile_rank: Optional[float]
    mean_percentile_rank: Optional[float]
    mean_binding_or_bepipred_score: float
    allergenicity_status: str
    toxicity_status: str
    mimicry_status: str
    antigenicity_status: str
    antigenicity_score: float
    final_priority_score: float
    predictor: str
    ifng_score: Optional[float] = None
    ifng_verdict: str = ""
    th1_bias_note: str = ""
    proteasome_score: Optional[float] = None
    tap_score: Optional[float] = None
    processing_readiness: str = ""
    overlaps_nglyc_motif: bool = False
    conservancy_note: str = ""


@dataclass
class SelectedEpitopeEntry:
    selection_order: int
    class_selection_rank: int
    candidate: PassedEpitopeCandidate
    primary_parent_id: str
    primary_accession: str
    primary_gene: str
    selection_reason: str


def _safe_float(val: Any) -> Optional[float]:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in {"na", "nan", "none", "null", "-"}:
        return None
    try:
        v = float(s)
        return None if math.isnan(v) or math.isinf(v) else v
    except ValueError:
        return None


def _safe_int(val: Any, default: int = 0) -> int:
    try:
        return int(float(str(val).strip()))
    except (ValueError, TypeError):
        return default


def _split_parent_ids(raw_parent_ids: str) -> List[str]:
    if not raw_parent_ids:
        return []
    parts = [p.strip() for p in PARENT_ID_SPLIT_RE.split(raw_parent_ids) if p.strip()]
    if len(parts) == 1 and ";" in parts[0] and "|" not in parts[0]:
        parts = [p.strip() for p in parts[0].split(";") if p.strip()]
    return parts


def _parse_parent_token(token: str) -> Tuple[str, str]:
    parts = [p.strip() for p in token.split("|") if p.strip()]
    acc = ""
    gene = ""
    for p in parts:
        if p.lower().startswith("parent_gene="):
            gene = p.split("=", 1)[1].strip()
        elif not acc and UNIPROT_ACC_TOKEN_RE.match(p):
            acc = p.upper()
    if not acc and parts:
        acc = parts[0].upper()
    if not gene:
        if len(parts) >= 2 and not UNIPROT_ACC_TOKEN_RE.match(parts[1]) and "=" not in parts[1]:
            gene = parts[1]
        elif parts and "_EC" in parts[0].upper():
            gene = re.sub(r"_EC\d+$", "", parts[0], flags=re.IGNORECASE)
        elif len(parts) >= 2:
            gene = parts[1]
        else:
            gene = acc
    return acc, gene


def _parse_alleles_set(raw_alleles: str) -> Set[str]:
    if not raw_alleles:
        return set()
    return {a.strip() for a in re.split(r"[;,\s]+", raw_alleles) if a.strip() and a.strip().startswith("HLA-")}


def _allele_locus(allele: str) -> str:
    a = allele.upper()
    if a.startswith("HLA-A"):
        return "HLA-A"
    if a.startswith("HLA-B"):
        return "HLA-B"
    if a.startswith("HLA-C"):
        return "HLA-C"
    if a.startswith("HLA-DRB1"):
        return "HLA-DRB1"
    if a.startswith("HLA-DRB"):
        return "HLA-DRB345"
    if "DQ" in a:
        return "HLA-DQ"
    if "DP" in a:
        return "HLA-DP"
    return "OTHER"


def estimate_population_coverage(
    alleles_i: Set[str],
    alleles_ii: Set[str],
) -> Dict[str, Any]:
    """
    Locus-separated diploid Hardy-Weinberg selection proxy (Bui et al., 2006):
      1 - prod_locus((1 - p_locus)^2)
    No arbitrary 100% clamping; verified authoritatively in Step 2.2d via IEDB AFND.
    """
    def _class_cov(alleles: Set[str], freq_map: Dict[str, float]) -> float:
        if not alleles:
            return 0.0
        by_locus: Dict[str, float] = defaultdict(float)
        for al in alleles:
            f = freq_map.get(al)
            if f is None:
                f = next((v for k, v in freq_map.items() if k.upper() == al.upper()), 0.025)
            by_locus[_allele_locus(al)] += f
        p_uncovered = 1.0
        for p_sum in by_locus.values():
            p_locus = min(1.0, max(0.0, p_sum))
            p_uncovered *= (1.0 - p_locus) ** 2
        return round((1.0 - p_uncovered) * 100.0, 2)

    c1_pct = _class_cov(alleles_i, AFND_MHC_I_ALLELE_FREQS)
    c2_pct = _class_cov(alleles_ii, AFND_MHC_II_ALLELE_FREQS)
    comb_pct = round((1.0 - (1.0 - c1_pct / 100.0) * (1.0 - c2_pct / 100.0)) * 100.0, 2)
    return {
        "class_i_pct": c1_pct,
        "class_ii_pct": c2_pct,
        "combined_pct": comb_pct,
        "covered_class_i_alleles_count": len(alleles_i),
        "covered_class_ii_alleles_count": len(alleles_ii),
        "covered_class_i_alleles": sorted(alleles_i),
        "covered_class_ii_alleles": sorted(alleles_ii),
        "method": "Greedy selection proxy (verified in Step 2.2d via IEDB AFND)",
    }


def _load_handoff_and_roles(
    run_dir: Path,
    allow_stale_handoff: bool,
    cli_context: Optional[str],
) -> Tuple[str, Dict[str, str], List[str], Optional[Dict[str, Any]]]:
    """
    Loads stage1_handoff.json (when present), enforces stale/failed gate unless waived,
    and resolves parent accession/gene -> 'membrane_cytotoxic' | 'secreted_neutralizing'.
    """
    warnings_out: List[str] = []
    handoff_path = run_dir / "stage1_handoff.json"
    handoff_data: Optional[Dict[str, Any]] = None
    vaccine_context = cli_context or "cancer_taa"

    if handoff_path.exists():
        handoff_data = json.loads(handoff_path.read_text(encoding="utf-8"))
        st = str(handoff_data.get("run_state_status") or "").upper()
        step_statuses = handoff_data.get("step_statuses") or {}
        bad_steps = [k for k, v in step_statuses.items() if str(v).upper() in {"STALE", "FAILED"}]
        if st == "BLOCKED_STALE_OR_FAILED" or bad_steps:
            msg = (
                f"Stage 1 handoff gate blocked execution in {handoff_path} "
                f"(status={st}, blocked_steps={bad_steps}). Re-run Stage 1 or pass --allow-stale-handoff."
            )
            if not allow_stale_handoff:
                raise RuntimeError(msg)
            warnings_out.append(f"OVERRIDE (--allow-stale-handoff): {msg}")
        if not cli_context and handoff_data.get("vaccine_context"):
            vaccine_context = str(handoff_data["vaccine_context"]).strip()

    roles: Dict[str, str] = {}
    s1_csv = run_dir / "tables" / "step1_4_prioritized_surface_targets.csv"
    if s1_csv.exists():
        with s1_csv.open("r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh):
                acc = str(row.get("uniprot_id") or "").strip().upper()
                gene = str(row.get("gene_symbol") or "").strip().upper()
                stier = str(row.get("surface_tier") or "").strip()
                role = "secreted_neutralizing" if "Tier_2" in stier or "Secreted" in stier else "membrane_cytotoxic"
                if acc:
                    roles[acc] = role
                if gene:
                    roles[gene] = role

    ecto_csv = run_dir / "tables" / "step2_1a_ectodomains.csv"
    if ecto_csv.exists():
        with ecto_csv.open("r", encoding="utf-8-sig", newline="") as fh:
            for row in csv.DictReader(fh):
                acc = str(row.get("uniprot_id") or "").strip().upper()
                gene = str(row.get("parent_gene") or row.get("gene") or "").strip().upper()
                tcls = str(row.get("topology_class") or "").strip()
                if "Secreted" in tcls:
                    role = "secreted_neutralizing"
                elif "membrane" in tcls.lower():
                    role = "membrane_cytotoxic"
                else:
                    continue
                if acc and acc not in roles:
                    roles[acc] = role
                if gene and gene not in roles:
                    roles[gene] = role

    return vaccine_context, roles, warnings_out, handoff_data


def _parse_position_spans(raw_positions: str) -> List[Tuple[str, int, int]]:
    """
    Parses strings like 'Q9HCM2|PLXNA4|...:120-128;P22888|LHCGR|...:45-53'
    into [(accession, start, end), ...].
    """
    spans: List[Tuple[str, int, int]] = []
    if not raw_positions:
        return spans
    for m in re.finditer(r"([A-Z0-9]{6,10})[^:;]*:(\d+)-(\d+)", raw_positions, flags=re.IGNORECASE):
        acc = m.group(1).upper()
        s_pos = int(m.group(2))
        e_pos = int(m.group(3))
        spans.append((acc, min(s_pos, e_pos), max(s_pos, e_pos)))
    return spans


def _safe_bool(val: Any) -> bool:
    if isinstance(val, bool):
        return val
    s = str(val or "").strip().lower()
    return s in {"true", "1", "yes"}


def load_passed_epitopes_csv(csv_path: Path) -> List[PassedEpitopeCandidate]:
    if not csv_path.exists():
        raise FileNotFoundError(
            f"Step 2.2b passed epitopes file not found: {csv_path}. Run scripts/10_epitope_screening.py first."
        )

    items: List[PassedEpitopeCandidate] = []
    with csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            status = str(raw.get("overall_status") or "PASS").strip().upper()
            if status != "PASS":
                continue
            epitope = str(raw.get("epitope") or "").strip().upper()
            if not epitope:
                continue

            parent_ids = _split_parent_ids(str(raw.get("parent_ids") or "").strip())
            accs: List[str] = []
            genes: List[str] = []
            for pid in parent_ids:
                acc, gene = _parse_parent_token(pid)
                if acc not in accs:
                    accs.append(acc)
                if gene not in genes:
                    genes.append(gene)

            raw_genes = [g.strip() for g in str(raw.get("gene_symbols") or "").split(";") if g.strip()]
            if raw_genes:
                genes = raw_genes

            pos_str = str(raw.get("parent_positions") or "").strip()
            spans = _parse_position_spans(pos_str)

            items.append(
                PassedEpitopeCandidate(
                    final_class_rank=_safe_int(raw.get("final_class_rank"), 0),
                    epitope_type=str(raw.get("epitope_type") or "").strip(),
                    epitope=epitope,
                    length=_safe_int(raw.get("length"), len(epitope)),
                    parent_count=_safe_int(raw.get("parent_count"), max(1, len(parent_ids))),
                    parent_ids=parent_ids,
                    parent_accessions=accs,
                    gene_symbols=genes,
                    parent_positions=pos_str,
                    parsed_spans=spans,
                    bound_alleles_count=_safe_int(raw.get("bound_alleles_count"), 1),
                    allele_panel_coverage_pct=_safe_float(raw.get("allele_panel_coverage_pct")) or 0.0,
                    bound_alleles=str(raw.get("bound_alleles") or "").strip(),
                    min_percentile_rank=_safe_float(raw.get("min_percentile_rank")),
                    mean_percentile_rank=_safe_float(raw.get("mean_percentile_rank")),
                    mean_binding_or_bepipred_score=_safe_float(raw.get("mean_binding_or_bepipred_score")) or 0.0,
                    allergenicity_status=str(raw.get("allergenicity_status") or "PASS").strip(),
                    toxicity_status=str(raw.get("toxicity_status") or "PASS").strip(),
                    mimicry_status=str(raw.get("mimicry_status") or "PASS").strip(),
                    antigenicity_status=str(raw.get("antigenicity_status") or "PASS").strip(),
                    antigenicity_score=_safe_float(raw.get("antigenicity_score")) or 0.0,
                    final_priority_score=_safe_float(raw.get("final_priority_score")) or 0.0,
                    predictor=str(raw.get("predictor") or "").strip(),
                    ifng_score=_safe_float(raw.get("ifng_score")),
                    ifng_verdict=str(raw.get("ifng_verdict") or "").strip(),
                    th1_bias_note=str(raw.get("th1_bias_note") or "").strip(),
                    proteasome_score=_safe_float(raw.get("proteasome_score")),
                    tap_score=_safe_float(raw.get("tap_score")),
                    processing_readiness=str(raw.get("processing_readiness") or "").strip(),
                    overlaps_nglyc_motif=_safe_bool(raw.get("overlaps_nglyc_motif")),
                    conservancy_note=str(raw.get("conservancy_note") or "").strip(),
                )
            )
    return items


def load_all_parent_proteins(run_dir: Path, passed_items: Sequence[PassedEpitopeCandidate]) -> List[Tuple[str, str, str]]:
    """
    Returns sorted list of (parent_id, uniprot_accession, gene_symbol) across the run
    so proteins with 0 selected epitopes are still visible in the summary table.
    """
    seen: Dict[str, Tuple[str, str, str]] = {}

    waterfall_csv = run_dir / "tables" / "step2_2b_screening_waterfall.csv"
    if waterfall_csv.exists():
        with waterfall_csv.open("r", newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                pid = str(r.get("parent_id") or "").strip()
                acc = str(r.get("uniprot_accession") or "").strip().upper()
                gene = str(r.get("gene_symbol") or "").strip()
                if acc and acc not in seen:
                    seen[acc] = (pid or f"{acc}|{gene}", acc, gene or acc)

    for item in passed_items:
        for pid, acc, gene in zip(item.parent_ids, item.parent_accessions, item.gene_symbols):
            if acc not in seen:
                seen[acc] = (pid, acc, gene)

    return sorted(seen.values(), key=lambda x: (x[2], x[1]))


def _is_overlapping_with_selected(
    cand: PassedEpitopeCandidate,
    same_class_selected: Sequence[SelectedEpitopeEntry],
    min_shared_kmer: int = 6,
) -> bool:
    """
    Checks if `cand` overlaps with any already-selected epitope in the SAME immune class by:
    1. Exact sequence containment or shared >= `min_shared_kmer` contiguous substring, OR
    2. Overlapping residue coordinates (`[start, end]`) on the same parent protein accession.
    """
    pep = cand.epitope
    cand_kmers = (
        {pep[i : i + min_shared_kmer] for i in range(len(pep) - min_shared_kmer + 1)}
        if len(pep) >= min_shared_kmer
        else {pep}
    )

    for entry in same_class_selected:
        other = entry.candidate
        o_pep = other.epitope
        if pep == o_pep or pep in o_pep or o_pep in pep:
            return True

        if len(o_pep) >= min_shared_kmer:
            for i in range(len(o_pep) - min_shared_kmer + 1):
                if o_pep[i : i + min_shared_kmer] in cand_kmers:
                    return True

        for acc1, s1, e1 in cand.parsed_spans:
            for acc2, s2, e2 in other.parsed_spans:
                if acc1 == acc2 and not (e1 < s2 or s1 > e2):
                    return True

    return False


def parse_researcher_selected_sequences(
    seq_arg: Optional[str],
    file_arg: Optional[str],
) -> List[str]:
    seqs: List[str] = []
    seen: Set[str] = set()

    def _add_seq(raw_s: str) -> None:
        cleaned = re.sub(r"[^A-Za-z]", "", raw_s).upper()
        if cleaned and cleaned not in seen:
            seen.add(cleaned)
            seqs.append(cleaned)

    if seq_arg:
        for token in re.split(r"[,;\s]+", seq_arg.strip()):
            if token:
                _add_seq(token)

    if file_arg:
        fpath = Path(file_arg)
        if not fpath.exists():
            raise FileNotFoundError(f"Researcher-selected epitopes file not found: {fpath}")
        if fpath.suffix.lower() == ".csv":
            with fpath.open("r", newline="", encoding="utf-8-sig") as fh:
                reader = csv.DictReader(fh)
                for row in reader:
                    val = row.get("epitope") or row.get("peptide") or row.get("sequence") or ""
                    if val:
                        _add_seq(str(val))
        else:
            for line in fpath.read_text(encoding="utf-8-sig").splitlines():
                s = line.strip()
                if not s or s.startswith("#") or s.startswith(">"):
                    continue
                first_col = s.split(",")[0].split("\t")[0].strip()
                _add_seq(first_col)

    return seqs


def shortlist_automated_adaptive(
    passed_items: Sequence[PassedEpitopeCandidate],
    targets: Dict[str, int],
    explicit_max_per_protein: int,
    allow_overlap: bool,
    parent_roles: Optional[Dict[str, str]] = None,
    min_bcell_per_membrane_target: int = 1,
    exclude_nglyc_bcell: bool = True,
) -> Tuple[List[SelectedEpitopeEntry], Dict[str, int], Dict[str, str]]:
    """
    Adaptive Antigen-Balanced Shortlisting with:
    - Greedy HLA allele-diversity optimization (using IEDB/AFND reference allele frequencies) for CTL/HTL
    - N-glycosylation shielding penalty (-0.20) & optional B-cell exclusion with fallback
    - Membrane target B-cell guarantee (min_bcell_per_membrane_target >= 1 when passing B-cell candidates exist)
    - Within-class non-overlapping enforcement
    """
    classes = ["MHC-I", "MHC-II", "Linear-B-cell"]
    selected_all: List[SelectedEpitopeEntry] = []
    applied_caps: Dict[str, int] = {}
    roles_map = parent_roles or {}
    unmet_balance_notes: Dict[str, str] = {}

    def _eff_score(c: PassedEpitopeCandidate) -> float:
        return c.final_priority_score - (0.20 if c.overlaps_nglyc_motif else 0.0)

    for etype in classes:
        budget = max(0, targets.get(etype, 0))
        if budget == 0:
            applied_caps[etype] = 0
            continue

        pool = [c for c in passed_items if c.epitope_type == etype]
        if etype == "Linear-B-cell" and exclude_nglyc_bcell and pool:
            clean_pool = [c for c in pool if not c.overlaps_nglyc_motif]
            if clean_pool:
                pool = clean_pool
            else:
                unmet_balance_notes["bcell_nglyc_fallback"] = (
                    "WARNING: Zero N-glycosylation-free Linear B-cell epitopes available; fell back to N-glyc overlapping candidates with -0.20 penalty."
                )
        pool.sort(
            key=lambda c: (
                -_eff_score(c),
                -c.antigenicity_score,
                -c.bound_alleles_count,
                c.epitope,
            )
        )

        qualifying_accs: Set[str] = set()
        for c in pool:
            qualifying_accs.update(c.parent_accessions)
        n_qual = max(1, len(qualifying_accs))

        per_prot_cap = (
            explicit_max_per_protein
            if explicit_max_per_protein > 0
            else max(1, math.ceil(budget / float(n_qual)))
        )
        applied_caps[etype] = per_prot_cap

        class_selected: List[SelectedEpitopeEntry] = []
        used_peptides: Set[str] = set()
        prot_usage: Dict[str, int] = defaultdict(int)
        covered_alleles: Set[str] = set()

        def _pick_primary_parent(cand: PassedEpitopeCandidate, respect_cap: bool) -> Optional[Tuple[str, str, str]]:
            eligible_idx: Optional[int] = None
            best_usage = 10**9
            for i, acc in enumerate(cand.parent_accessions):
                if respect_cap and prot_usage[acc] >= per_prot_cap:
                    continue
                if prot_usage[acc] < best_usage:
                    best_usage = prot_usage[acc]
                    eligible_idx = i
            if eligible_idx is None:
                return None
            p_id = cand.parent_ids[eligible_idx] if eligible_idx < len(cand.parent_ids) else cand.parent_accessions[eligible_idx]
            p_acc = cand.parent_accessions[eligible_idx]
            p_gene = cand.gene_symbols[eligible_idx] if eligible_idx < len(cand.gene_symbols) else p_acc
            return p_id, p_acc, p_gene

        # Pre-pass for Linear B-cell: guarantee >= min_bcell_per_membrane_target for membrane_cytotoxic proteins
        if etype == "Linear-B-cell" and min_bcell_per_membrane_target > 0 and pool:
            membrane_accs = [
                acc
                for acc in sorted(qualifying_accs)
                if roles_map.get(acc, "membrane_cytotoxic") == "membrane_cytotoxic"
            ]
            for m_acc in membrane_accs:
                if len(class_selected) >= budget:
                    break
                if prot_usage[m_acc] >= min_bcell_per_membrane_target:
                    continue
                m_cands = [
                    c for c in pool
                    if m_acc in c.parent_accessions
                    and c.epitope not in used_peptides
                    and (allow_overlap or not _is_overlapping_with_selected(c, class_selected))
                ]
                if not m_cands:
                    unmet_balance_notes[m_acc] = "No non-overlapping Linear B-cell candidate passed Step 2.2b for this membrane target"
                    continue
                chosen = m_cands[0]
                idx_m = chosen.parent_accessions.index(m_acc)
                p_id = chosen.parent_ids[idx_m] if idx_m < len(chosen.parent_ids) else m_acc
                p_gene = chosen.gene_symbols[idx_m] if idx_m < len(chosen.gene_symbols) else m_acc
                prot_usage[m_acc] += 1
                used_peptides.add(chosen.epitope)
                class_selected.append(
                    SelectedEpitopeEntry(
                        selection_order=0,
                        class_selection_rank=len(class_selected) + 1,
                        candidate=chosen,
                        primary_parent_id=p_id,
                        primary_accession=m_acc,
                        primary_gene=p_gene,
                        selection_reason="Membrane-target B-cell minimum coverage guarantee",
                    )
                )

        # Pass 1: Greedy HLA diversity + adaptive balanced selection under per_prot_cap
        freq_map = AFND_MHC_I_ALLELE_FREQS if etype == "MHC-I" else AFND_MHC_II_ALLELE_FREQS
        while len(class_selected) < budget:
            best_cand: Optional[PassedEpitopeCandidate] = None
            best_parent: Optional[Tuple[str, str, str]] = None
            best_obj = -1e9
            for cand in pool:
                if cand.epitope in used_peptides:
                    continue
                if not allow_overlap and _is_overlapping_with_selected(cand, class_selected):
                    continue
                parent_pick = _pick_primary_parent(cand, respect_cap=True)
                if parent_pick is None:
                    continue
                if etype in {"MHC-I", "MHC-II"}:
                    cand_als = _parse_alleles_set(cand.bound_alleles)
                    new_als = cand_als - covered_alleles
                    marg_gain = sum(freq_map.get(al, 0.02) for al in new_als)
                    norm_gain = min(1.0, marg_gain / 0.35) if marg_gain > 0 else 0.0
                    obj = (0.75 * _eff_score(cand)) + (0.25 * norm_gain)
                else:
                    obj = _eff_score(cand)
                if obj > best_obj:
                    best_obj = obj
                    best_cand = cand
                    best_parent = parent_pick
            if best_cand is None or best_parent is None:
                break
            p_id, p_acc, p_gene = best_parent
            prot_usage[p_acc] += 1
            used_peptides.add(best_cand.epitope)
            if etype in {"MHC-I", "MHC-II"}:
                covered_alleles.update(_parse_alleles_set(best_cand.bound_alleles))
            class_selected.append(
                SelectedEpitopeEntry(
                    selection_order=0,
                    class_selection_rank=len(class_selected) + 1,
                    candidate=best_cand,
                    primary_parent_id=p_id,
                    primary_accession=p_acc,
                    primary_gene=p_gene,
                    selection_reason=(
                        f"Greedy HLA-diverse & antigen-balanced (cap={per_prot_cap}/protein)"
                        if etype in {"MHC-I", "MHC-II"}
                        else f"Adaptive balanced top-ranked (cap={per_prot_cap}/protein)"
                    ),
                )
            )

        # Pass 2: Fill remaining budget slots with next best non-overlapping safe candidates
        if len(class_selected) < budget:
            for cand in pool:
                if len(class_selected) >= budget:
                    break
                if cand.epitope in used_peptides:
                    continue
                if not allow_overlap and _is_overlapping_with_selected(cand, class_selected):
                    continue

                p_id = cand.parent_ids[0] if cand.parent_ids else "UNKNOWN"
                p_acc = cand.parent_accessions[0] if cand.parent_accessions else "UNKNOWN"
                p_gene = cand.gene_symbols[0] if cand.gene_symbols else p_acc

                prot_usage[p_acc] += 1
                used_peptides.add(cand.epitope)
                class_selected.append(
                    SelectedEpitopeEntry(
                        selection_order=0,
                        class_selection_rank=len(class_selected) + 1,
                        candidate=cand,
                        primary_parent_id=p_id,
                        primary_accession=p_acc,
                        primary_gene=p_gene,
                        selection_reason="Top-ranked non-overlapping budget fill",
                    )
                )

        selected_all.extend(class_selected)

    for idx, entry in enumerate(selected_all, start=1):
        entry.selection_order = idx

    return selected_all, applied_caps, unmet_balance_notes


def shortlist_researcher_custom(
    passed_items: Sequence[PassedEpitopeCandidate],
    raw_csv_path: Path,
    requested_seqs: Sequence[str],
) -> List[SelectedEpitopeEntry]:
    passed_map: Dict[str, PassedEpitopeCandidate] = {c.epitope: c for c in passed_items}
    raw_status_map: Dict[str, str] = {}
    if raw_csv_path.exists():
        with raw_csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                pep = str(r.get("epitope") or "").strip().upper()
                if pep:
                    raw_status_map[pep] = f"{r.get('overall_status')} (failed_gate={r.get('failed_gate')})"

    missing_or_failed: List[str] = []
    for seq in requested_seqs:
        if seq not in passed_map:
            detail = raw_status_map.get(seq, "not found in Step 2.2a/2.2b outputs")
            missing_or_failed.append(f"{seq}: {detail}")

    if missing_or_failed:
        raise ValueError(
            "One or more researcher-requested epitopes did not pass Step 2.2b safety/antigenicity gates:\n  - "
            + "\n  - ".join(missing_or_failed)
        )

    type_order = {"MHC-I": 0, "MHC-II": 1, "Linear-B-cell": 2}
    chosen_cands = [passed_map[s] for s in requested_seqs]
    chosen_cands.sort(key=lambda c: (type_order.get(c.epitope_type, 9), -c.final_priority_score, c.epitope))

    selected: List[SelectedEpitopeEntry] = []
    class_counters: Dict[str, int] = defaultdict(int)
    for idx, cand in enumerate(chosen_cands, start=1):
        class_counters[cand.epitope_type] += 1
        p_id = cand.parent_ids[0] if cand.parent_ids else "UNKNOWN"
        p_acc = cand.parent_accessions[0] if cand.parent_accessions else "UNKNOWN"
        p_gene = cand.gene_symbols[0] if cand.gene_symbols else p_acc
        selected.append(
            SelectedEpitopeEntry(
                selection_order=idx,
                class_selection_rank=class_counters[cand.epitope_type],
                candidate=cand,
                primary_parent_id=p_id,
                primary_accession=p_acc,
                primary_gene=p_gene,
                selection_reason="Option 2: Researcher-selected sequence",
            )
        )
    return selected


def compute_protein_selection_summary(
    all_parents: Sequence[Tuple[str, str, str]],
    passed_items: Sequence[PassedEpitopeCandidate],
    selected_entries: Sequence[SelectedEpitopeEntry],
    parent_roles: Optional[Dict[str, str]] = None,
    excluded_senolytic_accs: Optional[Set[str]] = None,
    allow_overlap: bool = False,
) -> List[Dict[str, Any]]:
    avail: Dict[Tuple[str, str], int] = defaultdict(int)
    for c in passed_items:
        for acc in set(c.parent_accessions):
            avail[(acc, c.epitope_type)] += 1

    sel_primary: Dict[Tuple[str, str], int] = defaultdict(int)
    sel_peptides: Dict[str, List[str]] = defaultdict(list)
    sel_by_class: Dict[str, List[SelectedEpitopeEntry]] = defaultdict(list)
    for e in selected_entries:
        sel_primary[(e.primary_accession, e.candidate.epitope_type)] += 1
        sel_peptides[e.primary_accession].append(f"{e.candidate.epitope} ({e.candidate.epitope_type})")
        sel_by_class[e.candidate.epitope_type].append(e)

    roles_map = parent_roles or {}
    excl_sen = excluded_senolytic_accs or set()
    rows: List[Dict[str, Any]] = []
    for pid, acc, gene in all_parents:
        s_i = sel_primary[(acc, "MHC-I")]
        s_ii = sel_primary[(acc, "MHC-II")]
        s_b = sel_primary[(acc, "Linear-B-cell")]
        tot_sel = s_i + s_ii + s_b
        role = roles_map.get(acc.upper()) or roles_map.get(gene.upper()) or "membrane_cytotoxic"

        zero_reasons: List[str] = []
        for etype, sel_cnt in (("MHC-I", s_i), ("MHC-II", s_ii), ("Linear-B-cell", s_b)):
            if sel_cnt > 0:
                continue
            if acc.upper() in excl_sen:
                zero_reasons.append(f"{etype}: Excluded in senolytic mode (Tier 2 secreted; pass --allow-secreted-senolytic)")
            elif avail[(acc, etype)] == 0:
                zero_reasons.append(f"{etype}: 0 candidates passed Step 2.2b safety/prediction gates")
            else:
                non_ov_left = [
                    c for c in passed_items
                    if c.epitope_type == etype and acc in c.parent_accessions
                    and (allow_overlap or not _is_overlapping_with_selected(c, sel_by_class[etype]))
                ]
                if not non_ov_left:
                    zero_reasons.append(f"{etype}: Passing candidate(s) overlapped an already-selected higher-scoring epitope")
                else:
                    zero_reasons.append(f"{etype}: Outranked under class budget cap ({avail[(acc, etype)]} available)")

        rows.append(
            {
                "parent_id": pid,
                "uniprot_accession": acc,
                "gene_symbol": gene,
                "mechanism_role": role,
                "safe_passed_mhc_i": avail[(acc, "MHC-I")],
                "selected_mhc_i": s_i,
                "safe_passed_mhc_ii": avail[(acc, "MHC-II")],
                "selected_mhc_ii": s_ii,
                "safe_passed_bcell": avail[(acc, "Linear-B-cell")],
                "selected_bcell": s_b,
                "total_selected_epitopes": tot_sel,
                "contributed_to_vaccine": "YES" if tot_sel > 0 else "NO",
                "zero_epitope_reasons": " | ".join(zero_reasons) if zero_reasons else "All classes represented",
                "selected_epitope_sequences": "; ".join(sel_peptides[acc]),
            }
        )
    return rows


def load_external_epitope_scores(csv_path: Path) -> Dict[str, Dict[str, str]]:
    if not csv_path.exists():
        raise FileNotFoundError(f"External epitope scores CSV not found: {csv_path}")
    out: Dict[str, Dict[str, str]] = {}
    with csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            lower = {str(k).strip().lower(): str(v or "").strip() for k, v in row.items() if k}
            pep = (lower.get("epitope") or lower.get("peptide") or lower.get("sequence") or "").upper()
            if pep:
                out[pep] = lower
    return out


def _pick_ext_field(row: Dict[str, str], keys: Tuple[str, ...]) -> str:
    for k in keys:
        val = row.get(k, "")
        if val and val.lower() not in {"nan", "none", "null", "na", "-"}:
            return val
    return ""


def write_master_selected_csv(
    path: Path,
    selected: Sequence[SelectedEpitopeEntry],
    external_map: Optional[Dict[str, Dict[str, str]]] = None,
) -> None:
    fieldnames = [
        "selection_order",
        "class_selection_rank",
        "epitope_type",
        "epitope",
        "length",
        "primary_uniprot_accession",
        "primary_gene_symbol",
        "all_parent_ids",
        "all_gene_symbols",
        "ectodomain_positions",
        "bound_alleles_count",
        "allele_panel_coverage_pct",
        "bound_alleles",
        "min_percentile_rank",
        "mean_percentile_rank",
        "mean_binding_or_bepipred_score",
        "antigenicity_score",
        "allergenicity_status",
        "toxicity_status",
        "mimicry_status",
        "final_priority_score",
        "step2_2b_class_rank",
        "selection_reason",
        "predictor",
        "ifng_score",
        "ifng_verdict",
        "proteasome_score",
        "tap_score",
        "processing_readiness",
        "overlaps_nglyc_motif",
    ]
    if external_map is not None:
        fieldnames.extend(
            [
                "external_antigenicity_score",
                "external_antigenicity_verdict",
                "external_antigenicity_method",
                "external_allergenicity_score",
                "external_allergenicity_verdict",
                "external_allergenicity_method",
                "external_toxicity_score",
                "external_toxicity_verdict",
                "external_toxicity_method",
            ]
        )
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for e in selected:
            c = e.candidate
            row_dict: Dict[str, Any] = {
                "selection_order": e.selection_order,
                "class_selection_rank": e.class_selection_rank,
                "epitope_type": c.epitope_type,
                "epitope": c.epitope,
                "length": c.length,
                "primary_uniprot_accession": e.primary_accession,
                "primary_gene_symbol": e.primary_gene,
                "all_parent_ids": ";".join(c.parent_ids),
                "all_gene_symbols": ";".join(c.gene_symbols),
                "ectodomain_positions": c.parent_positions,
                "bound_alleles_count": c.bound_alleles_count,
                "allele_panel_coverage_pct": c.allele_panel_coverage_pct,
                "bound_alleles": c.bound_alleles,
                "min_percentile_rank": c.min_percentile_rank if c.min_percentile_rank is not None else "",
                "mean_percentile_rank": c.mean_percentile_rank if c.mean_percentile_rank is not None else "",
                "mean_binding_or_bepipred_score": c.mean_binding_or_bepipred_score,
                "antigenicity_score": c.antigenicity_score,
                "allergenicity_status": c.allergenicity_status,
                "toxicity_status": c.toxicity_status,
                "mimicry_status": c.mimicry_status,
                "final_priority_score": c.final_priority_score,
                "step2_2b_class_rank": c.final_class_rank,
                "selection_reason": e.selection_reason,
                "predictor": c.predictor,
                "ifng_score": c.ifng_score if c.ifng_score is not None else "",
                "ifng_verdict": c.ifng_verdict,
                "proteasome_score": c.proteasome_score if c.proteasome_score is not None else "",
                "tap_score": c.tap_score if c.tap_score is not None else "",
                "processing_readiness": c.processing_readiness,
                "overlaps_nglyc_motif": c.overlaps_nglyc_motif,
            }
            if external_map is not None:
                ext = external_map.get(c.epitope.upper(), {})
                row_dict.update(
                    {
                        "external_antigenicity_score": _pick_ext_field(ext, ("antigenicity_score", "vaxijen_score", "vaxigen_score")),
                        "external_antigenicity_verdict": _pick_ext_field(ext, ("antigenicity_verdict", "antigenicity_status", "antigen_verdict")),
                        "external_antigenicity_method": _pick_ext_field(ext, ("antigenicity_method",)),
                        "external_allergenicity_score": _pick_ext_field(ext, ("allergenicity_score", "algpred_score", "allergen_score")),
                        "external_allergenicity_verdict": _pick_ext_field(ext, ("allergenicity_verdict", "allergenicity_status", "allertop_verdict", "allergen_verdict")),
                        "external_allergenicity_method": _pick_ext_field(ext, ("allergenicity_method",)),
                        "external_toxicity_score": _pick_ext_field(ext, ("toxicity_score", "toxinpred_score")),
                        "external_toxicity_verdict": _pick_ext_field(ext, ("toxicity_verdict", "toxicity_status", "toxin_verdict")),
                        "external_toxicity_method": _pick_ext_field(ext, ("toxicity_method",)),
                    }
                )
            writer.writerow(row_dict)


def write_protein_summary_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def write_selected_fasta(path: Path, selected: Sequence[SelectedEpitopeEntry]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for e in selected:
            c = e.candidate
            header = (
                f">{c.epitope_type}_sel{e.class_selection_rank}|{c.epitope}"
                f"|gene={e.primary_gene}|acc={e.primary_accession}"
                f"|alleles={c.bound_alleles_count}|antigenicity={c.antigenicity_score:.4f}"
                f"|priority={c.final_priority_score:.4f}"
            )
            fh.write(f"{header}\n{c.epitope}\n")


def generate_shortlisting_figure(
    fig_path: Path,
    protein_rows: Sequence[Dict[str, Any]],
    selected: Sequence[SelectedEpitopeEntry],
) -> None:
    if plt is None:
        return

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.5), dpi=160)

    # Panel A: Stacked bar of selected epitopes per parent protein by immune class
    genes = [r["gene_symbol"] for r in protein_rows]
    ctl_vals = [r["selected_mhc_i"] for r in protein_rows]
    htl_vals = [r["selected_mhc_ii"] for r in protein_rows]
    bc_vals = [r["selected_bcell"] for r in protein_rows]

    x = list(range(len(genes)))
    axes[0].bar(x, ctl_vals, label="MHC-I (CTL)", color="#0f766e")
    axes[0].bar(x, htl_vals, bottom=ctl_vals, label="MHC-II (HTL)", color="#b45309")
    bottom_bc = [ctl_vals[i] + htl_vals[i] for i in x]
    axes[0].bar(x, bc_vals, bottom=bottom_bc, label="Linear B-Cell", color="#1d4ed8")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(genes, rotation=35, ha="right", fontsize=8.5)
    axes[0].set_ylabel("Selected Epitope Count")
    axes[0].set_title("A. Antigen-Balanced Epitope Contribution per Protein")
    axes[0].legend(frameon=False, fontsize=8.5)
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Compact Multi-Class Scatter / Bubble Plot showing 100% of selected epitopes
    if selected:
        all_xs = [e.candidate.antigenicity_score for e in selected]
        all_ys = [e.candidate.final_priority_score for e in selected]
        x_min, x_max = min(all_xs), max(all_xs)
        y_min, y_max = min(all_ys), max(all_ys)
        x_span = max(0.05, x_max - x_min)
        y_span = max(0.10, y_max - y_min)
        x_mid = (x_min + x_max) / 2.0

        axes[1].set_xlim(x_min - 0.10 * x_span, x_max + 0.14 * x_span)
        axes[1].set_ylim(y_min - 0.12 * y_span, y_max + 0.12 * y_span)

        class_specs = [
            ("MHC-I", "MHC-I (CTL)", "#0f766e", "o"),
            ("MHC-II", "MHC-II (HTL)", "#b45309", "s"),
            ("Linear-B-cell", "Linear B-Cell", "#1d4ed8", "^"),
        ]
        counts_by_class: Dict[str, int] = {}

        for c_key, c_label, c_color, c_marker in class_specs:
            subset = [e for e in selected if e.candidate.epitope_type == c_key]
            counts_by_class[c_key] = len(subset)
            if not subset:
                continue

            xs = [e.candidate.antigenicity_score for e in subset]
            ys = [e.candidate.final_priority_score for e in subset]
            if c_key == "Linear-B-cell":
                sizes = [max(75.0, min(260.0, 90.0 + (e.candidate.mean_binding_or_bepipred_score * 320.0))) for e in subset]
            else:
                sizes = [max(65.0, min(300.0, 65.0 + (e.candidate.allele_panel_coverage_pct * 3.2))) for e in subset]

            axes[1].scatter(
                xs,
                ys,
                s=sizes,
                c=c_color,
                marker=c_marker,
                alpha=0.84,
                edgecolors="#ffffff",
                linewidths=0.9,
                label=f"{c_label} (n={len(subset)})",
                zorder=3,
            )

            # Annotate top 2 leaders per class; align right-side points to the left so labels stay inside plot bounds
            leaders = sorted(subset, key=lambda e: (-e.candidate.final_priority_score, -e.candidate.antigenicity_score))[:2]
            for l_idx, entry in enumerate(leaders):
                on_right = entry.candidate.antigenicity_score >= x_mid
                dx = -9 if on_right else 9
                ha = "right" if on_right else "left"
                dy = 8 if l_idx == 0 else -14
                axes[1].annotate(
                    f"{entry.candidate.epitope} ({entry.primary_gene})",
                    xy=(entry.candidate.antigenicity_score, entry.candidate.final_priority_score),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    ha=ha,
                    va="center",
                    fontsize=7.3,
                    color=c_color,
                    fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=c_color, alpha=0.88, lw=0.6),
                    zorder=4,
                )

        summary_badge = (
            f"All Selected: {len(selected)} total\n"
            f"CTL: {counts_by_class.get('MHC-I', 0)} | "
            f"HTL: {counts_by_class.get('MHC-II', 0)} | "
            f"B-Cell: {counts_by_class.get('Linear-B-cell', 0)}\n"
            f"(Bubble size = HLA coverage / BepiPred)"
        )
        axes[1].text(
            0.98,
            0.03,
            summary_badge,
            transform=axes[1].transAxes,
            fontsize=7.8,
            va="bottom",
            ha="right",
            bbox=dict(boxstyle="round,pad=0.35", fc="#f8fafc", ec="#cbd5e1", alpha=0.94),
            zorder=5,
        )
        axes[1].set_xlabel("Antigenicity Score (Step 2.2b)")
        axes[1].set_ylabel("Final Composite Priority Score")
        axes[1].set_title("B. All Selected Vaccine Epitopes Across Immune Classes")
        axes[1].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="upper left")
        axes[1].grid(True, linestyle="--", alpha=0.35, zorder=0)
    else:
        axes[1].text(0.5, 0.5, "No epitopes selected", ha="center", va="center")
        axes[1].set_axis_off()

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)


def update_figure_captions_json(
    figs_dir: Path,
    fig_filename: str,
    metrics_payload: Dict[str, Any],
) -> None:
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    c = metrics_payload["counts"]
    p = metrics_payload["parameters"]
    overlap_note = "within-class non-overlapping enforced" if not p["allow_overlap"] else "overlapping allowed"
    captions[fig_filename] = (
        f"Step 2.2c Final Vaccine Epitope Shortlisting ({p['selection_mode']}). "
        f"Selected {c['total_selected_epitopes']} vaccine-ready epitopes "
        f"({c['selected_mhc_i']} MHC-I/CTL, {c['selected_mhc_ii']} MHC-II/HTL, {c['selected_bcell']} Linear B-Cell) "
        f"across {c['contributing_proteins_count']} of {c['total_parent_proteins']} target proteins "
        f"from {c['input_safe_passed_epitopes']:,} Step 2.2b safe candidates ({overlap_note}; "
        f"adaptive per-protein caps: CTL={p['applied_cap_mhc_i']}, HTL={p['applied_cap_mhc_ii']}, B-Cell={p['applied_cap_bcell']}). "
        f"Panel A shows stacked per-protein epitope contributions across all three immune classes. "
        f"Panel B displays 100% of selected epitopes by Antigenicity Score (x-axis) versus Final Priority Score (y-axis), "
        f"with marker color/shape denoting immune class, bubble size reflecting HLA allele panel coverage or BepiPred-3.0 score, "
        f"and annotations highlighting the top two leaders per class."
    )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
    protein_rows: Sequence[Dict[str, Any]],
) -> None:
    c = metrics_payload["counts"]
    p = metrics_payload["parameters"]

    table_lines = [
        "| Parent Protein | Safe MHC-I (Sel / Avail) | Safe MHC-II (Sel / Avail) | Linear B-Cell (Sel / Avail) | Total Selected |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for r in protein_rows:
        label = f"`{r['uniprot_accession']}` ({r['gene_symbol']})" if r["uniprot_accession"] != r["gene_symbol"] else f"`{r['gene_symbol']}`"
        table_lines.append(
            f"| {label} | **{r['selected_mhc_i']}** / {r['safe_passed_mhc_i']} | "
            f"**{r['selected_mhc_ii']}** / {r['safe_passed_mhc_ii']} | "
            f"**{r['selected_bcell']}** / {r['safe_passed_bcell']} | "
            f"**{r['total_selected_epitopes']}** |"
        )
    prot_table_md = "\n".join(table_lines)

    ext_info = metrics_payload.get("external_server_verification")
    ext_md = ""
    if ext_info:
        ext_md = (
            f"\n- **External Server Verification:** `{ext_info['external_scores_csv']}` "
            f"(Matched `{ext_info['matched_selected_epitopes']}/{c['total_selected_epitopes']}` selected epitopes; "
            f"Antigenicity={ext_info['external_antigenicity_populated']}, "
            f"Allergenicity={ext_info['external_allergenicity_populated']}, "
            f"Toxicity={ext_info['external_toxicity_populated']})."
        )

    sq = metrics_payload.get("sequence_quality_summary", {})
    cov = metrics_payload.get("estimated_population_coverage", {})
    zero_lines = [
        f"- **{r['gene_symbol']} (`{r['uniprot_accession']}`, {r.get('mechanism_role', 'membrane_cytotoxic')}):** {r.get('zero_epitope_reasons', '')}"
        for r in protein_rows
        if r.get("zero_epitope_reasons") and r.get("zero_epitope_reasons") != "All classes represented"
    ]
    zero_md = "\n".join(zero_lines) if zero_lines else "- Every target contributed epitopes in all 3 classes."

    md_text = f"""# Step 2.2c: Final Vaccine Epitope Shortlisting & Master Table

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`) | **Vaccine Context:** `{p.get('vaccine_context', 'cancer_taa')}`.
- **Selection Mode:** `{p['selection_mode']}`.
- **Selected Vaccine-Ready Epitopes:** **MHC-I (CTL): {c['selected_mhc_i']}**, **MHC-II (HTL): {c['selected_mhc_ii']}**, **Linear B-Cell: {c['selected_bcell']}** (Total: **{c['total_selected_epitopes']}** epitopes across **{c['contributing_proteins_count']}** / {c['total_parent_proteins']} parent proteins).
- **Estimated Global HLA Population Coverage (Greedy AFND/IEDB):** Class I = **{cov.get('class_i_pct', 0.0)}%** | Class II = **{cov.get('class_ii_pct', 0.0)}%** | Combined = **{cov.get('combined_pct', 0.0)}%**.
- **Adaptive Per-Protein Caps Applied:** MHC-I max `{p['applied_cap_mhc_i']}`/protein; MHC-II max `{p['applied_cap_mhc_ii']}`/protein; Linear B-Cell max `{p['applied_cap_bcell']}`/protein (within-class non-overlapping enforced: `{not p['allow_overlap']}`).
- **Selected Epitope Sequence Quality Summary:** MHC-II IFN-g Inducers **{sq.get('selected_mhc_ii_ifng_inducers', 0)}/{c['selected_mhc_ii']}** (**{sq.get('selected_mhc_ii_ifng_inducer_pct', 0.0)}%**); MHC-I High Processing Readiness **{sq.get('selected_mhc_i_high_processing', 0)}/{c['selected_mhc_i']}** (**{sq.get('selected_mhc_i_high_processing_pct', 0.0)}%**, Moderate: {sq.get('selected_mhc_i_moderate_processing', 0)}); N-glycosylation (`N[^P][ST]`) motif overlap **{sq.get('selected_nglyc_overlap_count', 0)}/{c['total_selected_epitopes']}** (**{sq.get('selected_nglyc_overlap_pct', 0.0)}%**).{ext_md}

## Per-Protein Epitope Contribution Breakdown

{prot_table_md}

## Zero-Epitope Class Audit Reasons

{zero_md}

## Output Files (Handoff to Step 2.2d & Step 2.3)

- Master selected epitopes table: `tables/step2_2c_master_selected_epitopes.csv`
- Per-protein selection breakdown: `tables/step2_2c_protein_selection_summary.csv`
- Selected vaccine epitopes FASTA: `sequences/step2_2c_selected_vaccine_epitopes.fasta`
- Summary figure: `figures/step2_2c_epitope_shortlisting.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.2c: Adaptive antigen-balanced final epitope shortlisting & Master Table generation.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument(
        "--run-dir",
        required=True,
        help="Active run directory (e.g. results/GSE52778_run).",
    )
    parser.add_argument(
        "--passed-csv",
        default=None,
        help="Optional path to step2_2b_epitope_screening_passed.csv (default: <run-dir>/tables/step2_2b_epitope_screening_passed.csv).",
    )
    parser.add_argument(
        "--max-ctl",
        "--target-ctl",
        dest="target_ctl",
        type=int,
        default=6,
        help="Compact MHC-I (CTL) epitope budget in Option 1 (default: 6).",
    )
    parser.add_argument(
        "--max-htl",
        "--target-htl",
        dest="target_htl",
        type=int,
        default=6,
        help="Compact MHC-II (HTL) epitope budget in Option 1 (default: 6).",
    )
    parser.add_argument(
        "--max-bcell",
        "--target-bcell",
        dest="target_bcell",
        type=int,
        default=4,
        help="Compact Linear B-cell epitope budget in Option 1 (default: 4).",
    )
    parser.add_argument(
        "--min-bcell-per-membrane-target",
        type=int,
        default=1,
        help="Minimum Linear B-cell epitopes guaranteed per membrane_cytotoxic target when passing candidates exist (default: 1).",
    )
    parser.add_argument(
        "--exclude-nglyc-bcell",
        dest="exclude_nglyc_bcell",
        action="store_true",
        default=True,
        help="Exclude N-glycosylation-overlapping Linear B-cell epitopes by default (falls back with warning if zero clean remain).",
    )
    parser.add_argument(
        "--no-exclude-nglyc-bcell",
        dest="exclude_nglyc_bcell",
        action="store_false",
        help="Allow N-glycosylation-overlapping Linear B-cell epitopes (still penalized by -0.20).",
    )
    parser.add_argument(
        "--vaccine-context",
        choices=["cancer_taa", "senolytic", "host_surfaceome"],
        default=None,
        help="Override vaccine context (otherwise inherited from stage1_handoff.json or defaults to cancer_taa).",
    )
    parser.add_argument(
        "--allow-secreted-senolytic",
        action="store_true",
        help="In senolytic mode, allow Tier 2 secreted_neutralizing targets (default: restricted to Tier 1 membrane targets).",
    )
    parser.add_argument(
        "--allow-stale-handoff",
        action="store_true",
        help="Allow proceeding even if stage1_handoff.json reports STALE or FAILED Stage 1 steps.",
    )
    parser.add_argument(
        "--max-per-protein-per-class",
        type=int,
        default=0,
        help="Optional explicit cap per protein per class (default: 0 = adaptive ceil(target / N_qualifying_proteins)).",
    )
    parser.add_argument(
        "--allow-overlap",
        action="store_true",
        help="Allow overlapping peptides within the same class in Option 1 (default: False; enforces within-class non-overlap).",
    )
    parser.add_argument(
        "--selected-epitopes",
        default=None,
        help="Option 2: Comma-separated list of researcher-chosen epitope sequences.",
    )
    parser.add_argument(
        "--selected-file",
        default=None,
        help="Option 2: Path to researcher-provided .txt (one sequence per line) or .csv (`epitope` column) file.",
    )
    parser.add_argument(
        "--external-scores",
        "--external-scores-csv",
        dest="external_scores",
        default=None,
        help="Optional CSV of live external server verification scores (VaxiJen tumour manual-only / ANTIGENpro, AllerCatPro 2.0, ToxinPred v1 peptides) to attach to the Step 2.2c Master Table.",
    )
    parser.add_argument(
        "--external-warning",
        action="append",
        default=[],
        help="Optional transparent warning (e.g. HTTP/timeout error from an external server) recorded in step2_2c_metrics.json.",
    )
    return parser.parse_args()


def main() -> int:
    start_time = time.perf_counter()
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    args = parse_args()
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"

    for d in (tables_dir, seqs_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    vaccine_context, parent_roles, handoff_warns, handoff_data = _load_handoff_and_roles(
        run_dir=run_dir,
        allow_stale_handoff=args.allow_stale_handoff,
        cli_context=args.vaccine_context,
    )

    passed_csv = Path(args.passed_csv) if args.passed_csv else (tables_dir / "step2_2b_epitope_screening_passed.csv")
    raw_csv = tables_dir / "step2_2b_epitope_screening_raw.csv"

    all_passed_items = load_passed_epitopes_csv(passed_csv)
    if not all_passed_items:
        raise RuntimeError(f"No passed epitopes found in {passed_csv}.")

    all_parents = load_all_parent_proteins(run_dir, all_passed_items)

    # In senolytic mode, restrict default pool to Tier 1 membrane_cytotoxic targets unless --allow-secreted-senolytic
    excluded_senolytic_accs: Set[str] = set()
    if vaccine_context == "senolytic" and not args.allow_secreted_senolytic:
        for _, acc, gene in all_parents:
            role = parent_roles.get(acc.upper()) or parent_roles.get(gene.upper()) or "membrane_cytotoxic"
            if role == "secreted_neutralizing":
                excluded_senolytic_accs.add(acc.upper())
        passed_items = [
            c for c in all_passed_items
            if any(a.upper() not in excluded_senolytic_accs for a in c.parent_accessions)
        ]
        if excluded_senolytic_accs:
            handoff_warns.append(
                f"Senolytic Tier-1 membrane lock excluded {len(excluded_senolytic_accs)} Tier-2 secreted target(s) "
                f"(pass --allow-secreted-senolytic to include): {', '.join(sorted(excluded_senolytic_accs))}"
            )
    else:
        passed_items = all_passed_items

    custom_seqs = parse_researcher_selected_sequences(args.selected_epitopes, args.selected_file)
    unmet_balance_notes: Dict[str, str] = {}
    if custom_seqs:
        print(
            f"[Step 2.2c] Option 2: Verifying {len(custom_seqs)} researcher-selected epitope sequences...",
            flush=True,
        )
        selected_entries = shortlist_researcher_custom(all_passed_items, raw_csv, custom_seqs)
        applied_caps = {"MHC-I": 0, "MHC-II": 0, "Linear-B-cell": 0}
        mode_label = "Option 2: Researcher-Selected Sequences (Verified Against Step 2.2b)"
    else:
        targets = {
            "MHC-I": args.target_ctl,
            "MHC-II": args.target_htl,
            "Linear-B-cell": args.target_bcell,
        }
        print(
            f"[Step 2.2c] Option 1 ({vaccine_context}): Greedy HLA-diverse & membrane-balanced shortlisting "
            f"(max CTL={args.target_ctl}, HTL={args.target_htl}, B-cell={args.target_bcell})...",
            flush=True,
        )
        selected_entries, applied_caps, unmet_balance_notes = shortlist_automated_adaptive(
            passed_items=passed_items,
            targets=targets,
            explicit_max_per_protein=args.max_per_protein_per_class,
            allow_overlap=args.allow_overlap,
            parent_roles=parent_roles,
            min_bcell_per_membrane_target=args.min_bcell_per_membrane_target,
            exclude_nglyc_bcell=args.exclude_nglyc_bcell,
        )
        mode_label = "Option 1: Automated Greedy HLA-Diverse & Membrane-Balanced Shortlisting"

    protein_rows = compute_protein_selection_summary(
        all_parents,
        all_passed_items,
        selected_entries,
        parent_roles=parent_roles,
        excluded_senolytic_accs=excluded_senolytic_accs,
        allow_overlap=args.allow_overlap,
    )

    master_csv = tables_dir / "step2_2c_master_selected_epitopes.csv"
    prot_summary_csv = tables_dir / "step2_2c_protein_selection_summary.csv"
    selected_fasta = seqs_dir / "step2_2c_selected_vaccine_epitopes.fasta"
    fig_path = figs_dir / "step2_2c_epitope_shortlisting.png"
    metrics_path = metrics_dir / "step2_2c_metrics.json"
    summary_md_path = metrics_dir / "step2_2c_summary.md"

    external_map: Optional[Dict[str, Dict[str, str]]] = None
    ext_verification_summary: Optional[Dict[str, Any]] = None
    if args.external_scores:
        ext_path = Path(args.external_scores)
        external_map = load_external_epitope_scores(ext_path)
        matched = [e for e in selected_entries if e.candidate.epitope.upper() in external_map]
        ant_pop = sum(1 for e in matched if _pick_ext_field(external_map[e.candidate.epitope.upper()], ("antigenicity_score", "vaxijen_score", "vaxigen_score")))
        alg_pop = sum(1 for e in matched if _pick_ext_field(external_map[e.candidate.epitope.upper()], ("allergenicity_verdict", "allergenicity_status", "allertop_verdict", "allergen_verdict")))
        tox_pop = sum(1 for e in matched if _pick_ext_field(external_map[e.candidate.epitope.upper()], ("toxicity_verdict", "toxicity_status", "toxin_verdict")))
        ext_verification_summary = {
            "external_scores_csv": str(ext_path),
            "matched_selected_epitopes": len(matched),
            "external_antigenicity_populated": ant_pop,
            "external_allergenicity_populated": alg_pop,
            "external_toxicity_populated": tox_pop,
        }

    write_master_selected_csv(master_csv, selected_entries, external_map=external_map)
    write_protein_summary_csv(prot_summary_csv, protein_rows)
    write_selected_fasta(selected_fasta, selected_entries)
    generate_shortlisting_figure(fig_path, protein_rows, selected_entries)

    sel_ctl = sum(1 for e in selected_entries if e.candidate.epitope_type == "MHC-I")
    sel_htl = sum(1 for e in selected_entries if e.candidate.epitope_type == "MHC-II")
    sel_bc = sum(1 for e in selected_entries if e.candidate.epitope_type == "Linear-B-cell")
    contrib_prots = sum(1 for r in protein_rows if r["total_selected_epitopes"] > 0)

    sel_mhc_i = [e for e in selected_entries if e.candidate.epitope_type == "MHC-I"]
    sel_mhc_ii = [e for e in selected_entries if e.candidate.epitope_type == "MHC-II"]
    alleles_i_cov: Set[str] = set()
    for e in sel_mhc_i:
        alleles_i_cov.update(_parse_alleles_set(e.candidate.bound_alleles))
    alleles_ii_cov: Set[str] = set()
    for e in sel_mhc_ii:
        alleles_ii_cov.update(_parse_alleles_set(e.candidate.bound_alleles))
    est_pop_cov = estimate_population_coverage(alleles_i_cov, alleles_ii_cov)

    n_ifng_ind = sum(1 for e in sel_mhc_ii if e.candidate.ifng_verdict == "Inducer")
    n_high_proc = sum(1 for e in sel_mhc_i if e.candidate.processing_readiness == "High")
    n_mod_proc = sum(1 for e in sel_mhc_i if e.candidate.processing_readiness == "Moderate")
    n_nglyc = sum(1 for e in selected_entries if e.candidate.overlaps_nglyc_motif)

    sequence_quality_summary = {
        "selected_mhc_ii_ifng_inducers": n_ifng_ind,
        "selected_mhc_ii_ifng_inducer_pct": round((n_ifng_ind / len(sel_mhc_ii)) * 100.0, 2) if sel_mhc_ii else 0.0,
        "selected_mhc_i_high_processing": n_high_proc,
        "selected_mhc_i_high_processing_pct": round((n_high_proc / len(sel_mhc_i)) * 100.0, 2) if sel_mhc_i else 0.0,
        "selected_mhc_i_moderate_processing": n_mod_proc,
        "selected_nglyc_overlap_count": n_nglyc,
        "selected_nglyc_overlap_pct": round((n_nglyc / len(selected_entries)) * 100.0, 2) if selected_entries else 0.0,
    }

    # B-16: zero epitopes selected = progression FAIL (exit 1).
    run_status = "PASS" if len(selected_entries) > 0 else "FAIL"
    warnings_list: List[str] = handoff_warns + [str(w).strip() for w in (args.external_warning or []) if str(w).strip()]
    if len(selected_entries) == 0:
        warnings_list.append("FAIL: 0 epitopes selected in Step 2.2c; construct assembly has no input.")
    for m_acc, b_note in unmet_balance_notes.items():
        warnings_list.append(f"Membrane B-cell balancing ({m_acc}): {b_note}")
    bcell_nglyc = [
        e.candidate.epitope
        for e in selected_entries
        if e.candidate.epitope_type == "Linear-B-cell" and e.candidate.overlaps_nglyc_motif
    ]
    if bcell_nglyc:
        warnings_list.append(
            f"{len(bcell_nglyc)} shortlisted Linear B-cell epitope(s) contain an N-glycosylation motif (N[^P][ST]): "
            f"{', '.join(bcell_nglyc)}. Eukaryotic glycosylation may partially shield native B-cell accessibility."
        )

    tables_list = [
        str(prot_summary_csv),
        str(master_csv),
    ]
    if ext_verification_summary is not None:
        tables_list.append(ext_verification_summary["external_scores_csv"])

    zero_epitope_reasons = {
        r["gene_symbol"]: r["zero_epitope_reasons"]
        for r in protein_rows
        if r.get("zero_epitope_reasons") and r.get("zero_epitope_reasons") != "All classes represented"
    }

    metrics_payload: Dict[str, Any] = {
        "step": "2.2c_epitope_shortlisting",
        "step_name": "Final Vaccine Epitope Shortlisting & Master Table",
        "status": run_status,
        "qc_status": run_status,
        "input_passed_csv": str(passed_csv),
        "parameters": {
            "selection_mode": mode_label,
            "vaccine_context": vaccine_context,
            "allow_secreted_senolytic": bool(args.allow_secreted_senolytic),
            "target_ctl": args.target_ctl,
            "target_htl": args.target_htl,
            "target_bcell": args.target_bcell,
            "min_bcell_per_membrane_target": args.min_bcell_per_membrane_target,
            "explicit_max_per_protein_per_class": args.max_per_protein_per_class,
            "applied_cap_mhc_i": applied_caps["MHC-I"],
            "applied_cap_mhc_ii": applied_caps["MHC-II"],
            "applied_cap_bcell": applied_caps["Linear-B-cell"],
            "allow_overlap": args.allow_overlap,
        },
        "counts": {
            "input_safe_passed_epitopes": len(all_passed_items),
            "eligible_after_context_filter": len(passed_items),
            "total_parent_proteins": len(protein_rows),
            "contributing_proteins_count": contrib_prots,
            "selected_mhc_i": sel_ctl,
            "selected_mhc_ii": sel_htl,
            "selected_bcell": sel_bc,
            "total_selected_epitopes": len(selected_entries),
        },
        "estimated_population_coverage": est_pop_cov,
        "zero_epitope_reasons": zero_epitope_reasons,
        "sequence_quality_summary": sequence_quality_summary,
        "outputs": {
            "tables": tables_list,
            "figures": [str(fig_path)],
            "protein_selection_summary_csv": str(prot_summary_csv),
            "master_selected_epitopes_csv": str(master_csv),
            "selected_vaccine_epitopes_fasta": str(selected_fasta),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
        },
        "warnings": warnings_list,
    }
    if ext_verification_summary is not None:
        metrics_payload["external_server_verification"] = ext_verification_summary
    attach_stage2_telemetry(
        metrics_payload,
        start_time,
        fallbacks_used=[],
        step_id="step2_2c",
        run_dir=run_dir,
        summary=f"{len(selected_entries)} selected (CTL={sel_ctl}, HTL={sel_htl}, B={sel_bc})",
        cli_args=vars(args),
        input_files=[passed_csv],
    )

    write_json_atomic(metrics_path, metrics_payload)
    update_figure_captions_json(figs_dir, fig_path.name, metrics_payload)
    write_step_summary_markdown(summary_md_path, metrics_payload, protein_rows)
    print(
        f"[Step 2.2c] Completed. Selected {len(selected_entries)} vaccine epitopes "
        f"(MHC-I={sel_ctl}, MHC-II={sel_htl}, B-cell={sel_bc}) across {contrib_prots}/{len(protein_rows)} proteins | "
        f"Master table -> {master_csv}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())