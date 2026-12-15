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
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None


PARENT_ID_SPLIT_RE = re.compile(r";(?=[A-Z0-9]{6,10}\|)", re.IGNORECASE)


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
    if len(parts) >= 2:
        return parts[0].upper(), parts[1]
    clean = token.strip()
    return clean.upper(), clean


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
) -> Tuple[List[SelectedEpitopeEntry], Dict[str, int]]:
    """
    Adaptive Antigen-Balanced Shortlisting:
    - Computes per-protein cap per class:
      If `explicit_max_per_protein > 0`, uses that exact cap; otherwise computes
      `max(1, math.ceil(class_target / N_qualifying_proteins_for_class))` so few proteins
      contribute multiple top epitopes while many proteins contribute 1 best epitope each.
    - Enforces within-class non-overlap (CTL vs CTL, HTL vs HTL, B-cell vs B-cell) so
      T-cell selections do not block biologically valid B-cell epitopes.
    - Pass 1 selects top non-overlapping candidates respecting the per-protein cap.
    - Pass 2 fills any remaining class budget slots from top non-overlapping candidates
      if some proteins lacked non-overlapping peptides.
    """
    classes = ["MHC-I", "MHC-II", "Linear-B-cell"]
    selected_all: List[SelectedEpitopeEntry] = []
    applied_caps: Dict[str, int] = {}

    for etype in classes:
        budget = max(0, targets.get(etype, 0))
        if budget == 0:
            applied_caps[etype] = 0
            continue

        pool = [c for c in passed_items if c.epitope_type == etype]
        pool.sort(
            key=lambda c: (
                -c.final_priority_score,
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

        # Pass 1: Diversity-balanced selection under per_prot_cap (within-class non-overlap)
        for cand in pool:
            if len(class_selected) >= budget:
                break
            if cand.epitope in used_peptides:
                continue
            if not allow_overlap and _is_overlapping_with_selected(cand, class_selected):
                continue

            eligible_idx: Optional[int] = None
            best_usage = 10**9
            for i, acc in enumerate(cand.parent_accessions):
                if prot_usage[acc] < per_prot_cap and prot_usage[acc] < best_usage:
                    best_usage = prot_usage[acc]
                    eligible_idx = i

            if eligible_idx is None:
                continue

            p_id = cand.parent_ids[eligible_idx] if eligible_idx < len(cand.parent_ids) else cand.parent_accessions[eligible_idx]
            p_acc = cand.parent_accessions[eligible_idx]
            p_gene = cand.gene_symbols[eligible_idx] if eligible_idx < len(cand.gene_symbols) else p_acc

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
                    selection_reason=f"Adaptive balanced top-ranked (cap={per_prot_cap}/protein)",
                )
            )

        # Pass 2: Fill remaining budget slots with next best non-overlapping safe candidates in same class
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

    return selected_all, applied_caps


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
) -> List[Dict[str, Any]]:
    avail: Dict[Tuple[str, str], int] = defaultdict(int)
    for c in passed_items:
        for acc in set(c.parent_accessions):
            avail[(acc, c.epitope_type)] += 1

    sel_primary: Dict[Tuple[str, str], int] = defaultdict(int)
    sel_peptides: Dict[str, List[str]] = defaultdict(list)
    for e in selected_entries:
        sel_primary[(e.primary_accession, e.candidate.epitope_type)] += 1
        sel_peptides[e.primary_accession].append(f"{e.candidate.epitope} ({e.candidate.epitope_type})")

    rows: List[Dict[str, Any]] = []
    for pid, acc, gene in all_parents:
        s_i = sel_primary[(acc, "MHC-I")]
        s_ii = sel_primary[(acc, "MHC-II")]
        s_b = sel_primary[(acc, "Linear-B-cell")]
        tot_sel = s_i + s_ii + s_b
        rows.append(
            {
                "parent_id": pid,
                "uniprot_accession": acc,
                "gene_symbol": gene,
                "safe_passed_mhc_i": avail[(acc, "MHC-I")],
                "selected_mhc_i": s_i,
                "safe_passed_mhc_ii": avail[(acc, "MHC-II")],
                "selected_mhc_ii": s_ii,
                "safe_passed_bcell": avail[(acc, "Linear-B-cell")],
                "selected_bcell": s_b,
                "total_selected_epitopes": tot_sel,
                "contributed_to_vaccine": "YES" if tot_sel > 0 else "NO",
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
                    fontweight="semibold",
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
    md_text = f"""# Step 2.2c: Final Vaccine Epitope Shortlisting & Master Table

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`).
- **Selection Mode:** `{p['selection_mode']}`.
- **Selected Vaccine-Ready Epitopes:** **MHC-I (CTL): {c['selected_mhc_i']}**, **MHC-II (HTL): {c['selected_mhc_ii']}**, **Linear B-Cell: {c['selected_bcell']}** (Total: **{c['total_selected_epitopes']}** epitopes across **{c['contributing_proteins_count']}** / {c['total_parent_proteins']} parent proteins).
- **Adaptive Per-Protein Caps Applied:** MHC-I max `{p['applied_cap_mhc_i']}`/protein; MHC-II max `{p['applied_cap_mhc_ii']}`/protein; Linear B-Cell max `{p['applied_cap_bcell']}`/protein (within-class non-overlapping enforced: `{not p['allow_overlap']}`).
- **Selected Epitope Sequence Quality Summary:** MHC-II IFN-γ Inducers **{sq.get('selected_mhc_ii_ifng_inducers', 0)}/{c['selected_mhc_ii']}** (**{sq.get('selected_mhc_ii_ifng_inducer_pct', 0.0)}%**); MHC-I High Processing Readiness **{sq.get('selected_mhc_i_high_processing', 0)}/{c['selected_mhc_i']}** (**{sq.get('selected_mhc_i_high_processing_pct', 0.0)}%**, Moderate: {sq.get('selected_mhc_i_moderate_processing', 0)}); N-glycosylation (`N[^P][ST]`) motif overlap **{sq.get('selected_nglyc_overlap_count', 0)}/{c['total_selected_epitopes']}** (**{sq.get('selected_nglyc_overlap_pct', 0.0)}%**).{ext_md}

## Per-Protein Epitope Contribution Breakdown

{prot_table_md}

## Output Files (Handoff to Step 2.2d & Step 2.3)

- Master selected epitopes table: `tables/step2_2c_master_selected_epitopes.csv`
- Per-protein selection breakdown: `tables/step2_2c_protein_selection_summary.csv`
- Selected vaccine epitopes FASTA: `sequences/step2_2c_selected_vaccine_epitopes.fasta`
- Summary figure: `figures/step2_2c_epitope_shortlisting.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.2c: Adaptive antigen-balanced final epitope shortlisting & Master Table generation."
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
        "--target-ctl",
        type=int,
        default=10,
        help="Target number of non-overlapping MHC-I (CTL) epitopes in Option 1 (default: 10).",
    )
    parser.add_argument(
        "--target-htl",
        type=int,
        default=10,
        help="Target number of non-overlapping MHC-II (HTL) epitopes in Option 1 (default: 10).",
    )
    parser.add_argument(
        "--target-bcell",
        type=int,
        default=6,
        help="Target number of non-overlapping Linear B-cell epitopes in Option 1 (default: 6).",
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
        help="Optional CSV of live external server verification scores (VaxiGen/VaxiJen, AlgPred 2.0, ToxinPred 3.0) to attach to the Step 2.2c Master Table.",
    )
    parser.add_argument(
        "--external-warning",
        action="append",
        default=[],
        help="Optional transparent warning (e.g. HTTP/timeout error from an external server) recorded in step2_2c_metrics.json.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"

    for d in (tables_dir, seqs_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    passed_csv = Path(args.passed_csv) if args.passed_csv else (tables_dir / "step2_2b_epitope_screening_passed.csv")
    raw_csv = tables_dir / "step2_2b_epitope_screening_raw.csv"

    passed_items = load_passed_epitopes_csv(passed_csv)
    if not passed_items:
        raise RuntimeError(f"No passed epitopes found in {passed_csv}.")

    all_parents = load_all_parent_proteins(run_dir, passed_items)

    custom_seqs = parse_researcher_selected_sequences(args.selected_epitopes, args.selected_file)
    if custom_seqs:
        print(
            f"[Step 2.2c] Option 2: Verifying {len(custom_seqs)} researcher-selected epitope sequences...",
            flush=True,
        )
        selected_entries = shortlist_researcher_custom(passed_items, raw_csv, custom_seqs)
        applied_caps = {"MHC-I": 0, "MHC-II": 0, "Linear-B-cell": 0}
        mode_label = "Option 2: Researcher-Selected Sequences (Verified Against Step 2.2b)"
    else:
        targets = {
            "MHC-I": args.target_ctl,
            "MHC-II": args.target_htl,
            "Linear-B-cell": args.target_bcell,
        }
        print(
            f"[Step 2.2c] Option 1: Running adaptive antigen-balanced shortlisting "
            f"(targets: CTL={args.target_ctl}, HTL={args.target_htl}, B-cell={args.target_bcell})...",
            flush=True,
        )
        selected_entries, applied_caps = shortlist_automated_adaptive(
            passed_items=passed_items,
            targets=targets,
            explicit_max_per_protein=args.max_per_protein_per_class,
            allow_overlap=args.allow_overlap,
        )
        mode_label = "Option 1: Automated Top-Ranked & Adaptive Antigen-Balanced Shortlisting"

    protein_rows = compute_protein_selection_summary(all_parents, passed_items, selected_entries)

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

    run_status = "PASS" if len(selected_entries) > 0 else "WARN"
    warnings_list: List[str] = [str(w).strip() for w in (args.external_warning or []) if str(w).strip()]
    if len(selected_entries) == 0:
        warnings_list.append("0 epitopes selected in Step 2.2c.")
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

    metrics_payload = {
        "step": "2.2c_epitope_shortlisting",
        "step_name": "Final Vaccine Epitope Shortlisting & Master Table",
        "status": run_status,
        "qc_status": run_status,
        "input_passed_csv": str(passed_csv),
        "parameters": {
            "selection_mode": mode_label,
            "target_ctl": args.target_ctl,
            "target_htl": args.target_htl,
            "target_bcell": args.target_bcell,
            "explicit_max_per_protein_per_class": args.max_per_protein_per_class,
            "applied_cap_mhc_i": applied_caps["MHC-I"],
            "applied_cap_mhc_ii": applied_caps["MHC-II"],
            "applied_cap_bcell": applied_caps["Linear-B-cell"],
            "allow_overlap": args.allow_overlap,
        },
        "counts": {
            "input_safe_passed_epitopes": len(passed_items),
            "total_parent_proteins": len(protein_rows),
            "contributing_proteins_count": contrib_prots,
            "selected_mhc_i": sel_ctl,
            "selected_mhc_ii": sel_htl,
            "selected_bcell": sel_bc,
            "total_selected_epitopes": len(selected_entries),
        },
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

    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    update_figure_captions_json(figs_dir, fig_path.name, metrics_payload)
    write_step_summary_markdown(summary_md_path, metrics_payload, protein_rows)
    print(
        f"[Step 2.2c] Completed. Selected {len(selected_entries)} vaccine epitopes "
        f"(MHC-I={sel_ctl}, MHC-II={sel_htl}, B-cell={sel_bc}) across {contrib_prots}/{len(protein_rows)} proteins | "
        f"Master table -> {master_csv}",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())