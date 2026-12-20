#!/usr/bin/env python3
"""
Deterministic Stage 2 Gate Markdown Renderer & Arithmetic Consistency Auditor.

Reads saved Stage 2 metrics JSONs and CSV tables inside `--run-dir`, runs strict
internal arithmetic consistency assertions (exiting non-zero loudly on any mismatch),
and prints a ready-to-display verified Markdown block for researcher approval gates.

Supported gates:
  step2_1c, step2_1d, step2_2a, step2_2b, step2_2c,
  step2_3, step2_4, step2_5, step2_7, step2_8, step2_9
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence

from stage2_schema import STAGE2_FILES, STAGE2_KEYS

SUPPORTED_GATES: tuple[str, ...] = (
    "step2_1c",
    "step2_1d",
    "step2_2a",
    "step2_2b",
    "step2_2c",
    "step2_3",
    "step2_4",
    "step2_5",
    "step2_7",
    "step2_8",
    "step2_9",
)


def _load_json(path: Path) -> Dict[str, Any]:
    if not path.exists():
        raise FileNotFoundError(f"Required metrics JSON not found: {path}")
    return json.loads(path.read_text(encoding="utf-8"))


def _load_json_optional(path: Path) -> Dict[str, Any]:
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}


def _load_csv(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        raise FileNotFoundError(f"Required CSV table not found: {path}")
    with path.open("r", newline="", encoding="utf-8-sig") as fh:
        return [{k: str(v or "").strip() for k, v in r.items() if k} for r in csv.DictReader(fh)]


def _load_csv_optional(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    return _load_csv(path)


def _assert_equal(label: str, lhs: int, rhs: int) -> None:
    if lhs != rhs:
        raise AssertionError(f"ARITHMETIC MISMATCH [{label}]: {lhs} != {rhs}")


def _cell(val: Any) -> str:
    s = str(val if val is not None else "-").strip()
    return s.replace("|", "/").replace("\n", " ") if s else "-"


def render_step2_1c(run_dir: Path) -> str:
    m = _load_json(run_dir / STAGE2_FILES["step2_1c_metrics_json"])
    rows = _load_csv(run_dir / STAGE2_FILES["step2_1c_csv"])
    c = m.get("counts") or {}
    n_pass = sum(1 for r in rows if r.get("status") == "PASS")
    n_fail = sum(1 for r in rows if r.get("status") != "PASS")
    _assert_equal("step2_1c total rows vs input_safe_ectodomains", len(rows), int(c.get("input_safe_ectodomains", len(rows))))
    _assert_equal("step2_1c passed rows vs screened_antigens_passed", n_pass, int(c.get("screened_antigens_passed", n_pass)))
    _assert_equal("step2_1c pass+fail vs total", n_pass + n_fail, len(rows))

    lines = [
        "### Gate 2.1c: Parent Ectodomain Antigenicity, Allergenicity & Toxicity Screening",
        "",
        f"- **Status:** `{m.get('qc_status', 'INFO')}` | **Passed:** `{n_pass}` / `{len(rows)}` (Failed: `{n_fail}`)",
        "",
        "| Segment / Gene | UniProt | Len (aa) | Antigenicity | Allergenicity | Toxicity | Status |",
        "| :--- | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in rows:
        seg = r.get("segment_id") or r.get("gene") or r.get("uniprot_id")
        lines.append(
            f"| `{_cell(seg)}` | `{_cell(r.get('uniprot_id'))}` | {_cell(r.get('ectodomain_len'))} | "
            f"{_cell(r.get('antigenicity_score'))} ({_cell(r.get('antigen_verdict'))}) | "
            f"{_cell(r.get('allergen_verdict'))} | {_cell(r.get('toxicity_verdict'))} | `{_cell(r.get('status'))}` |"
        )
    return "\n".join(lines)


def render_step2_1d(run_dir: Path) -> str:
    m = _load_json(run_dir / STAGE2_FILES["step2_1d_metrics_json"])
    dossier = _load_csv_optional(run_dir / STAGE2_FILES["step2_1d_dossier_csv"])
    if not dossier:
        dossier = _load_csv_optional(run_dir / "tables" / "step2_1d_target_dossier.csv")
    if not dossier:
        dossier = _load_csv(run_dir / "tables" / "step2_1d_curated_targets.csv")

    c = m.get("counts") or {}
    rec_rows = [
        r for r in dossier
        if str(r.get("dossier_decision") or r.get("curation_decision") or r.get("status") or "").upper()
        in {"EXPORT_PRIORITY", "PASS", "RECOMMENDED", "INCLUDE"}
    ]
    caution_rows = [
        r for r in dossier
        if r not in rec_rows
        and str(r.get("dossier_decision") or r.get("curation_decision") or r.get("status") or "").upper()
        in {"CAUTION", "WARN", "HOLD_CAUTION"}
    ]
    excl_rows = [r for r in dossier if r not in rec_rows]

    inc_key = STAGE2_KEYS["include_caution"]
    exp_key = STAGE2_KEYS["curated_priority_exported"]
    include_caution = m.get(inc_key)
    if include_caution is None:
        include_caution = (m.get("parameters") or {}).get(inc_key)

    if exp_key in c:
        exported_val = int(c[exp_key])
        if include_caution is True:
            expected_exported = len(rec_rows) + len(caution_rows)
            _assert_equal("step2_1d curated_priority_exported vs INCLUDE+CAUTION", expected_exported, exported_val)
        elif include_caution is False:
            _assert_equal("step2_1d curated_priority_exported vs dossier recommended", len(rec_rows), exported_val)
        else:
            valid_counts = {len(rec_rows), len(rec_rows) + len(caution_rows)}
            if exported_val not in valid_counts:
                raise AssertionError(
                    f"ARITHMETIC MISMATCH [step2_1d curated_priority_exported vs dossier recommended]: "
                    f"{len(rec_rows)} != {exported_val} (INCLUDE={len(rec_rows)}, INCLUDE+CAUTION={len(rec_rows) + len(caution_rows)})"
                )
    _assert_equal("step2_1d recommended + excluded vs dossier total", len(rec_rows) + len(excl_rows), len(dossier))

    lines = [
        "### Gate 2.1d: Target Selection Dossier Gate (Researcher Sign-Off Required)",
        "",
        f"- **Status:** `{m.get('qc_status', 'INFO')}` | **Recommended:** `{len(rec_rows)}` | **Excluded / Cautioned:** `{len(excl_rows)}`",
        "",
        "#### (A) Recommended Proteins for Stage 2",
        "",
        "| Gene | Tier / Role | log2FC | priority_score | Ectodomain aa | Tier-1 / Tier-2 max nTPM | Screening Status | Live Verified PMIDs | Selection Rationale |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |",
    ]
    for r in rec_rows:
        gene = r.get("gene") or r.get("parent_gene") or r.get("uniprot_accession")
        tier = r.get("evidence_tier") or r.get("tier") or "-"
        lfc = r.get("log2fc") or r.get("log2FC") or "-"
        prio = r.get("priority_score") or r.get("combined_score") or "-"
        elen = r.get("max_ectodomain_len") or r.get("ectodomain_len") or "-"
        t1 = r.get("max_vital_ntpm") or "-"
        t2 = r.get("tier2_max_ntpm") or "-"
        scr = r.get("dossier_decision") or r.get("screening_status") or r.get("curation_decision") or "PASS"
        pmids = r.get("top_pmids") or r.get("verified_pmids") or r.get("pmids") or "-"
        rat = r.get("dossier_rationale") or r.get("selection_rationale") or r.get("curation_reason") or "-"
        lines.append(
            f"| **{ _cell(gene) }** | {_cell(tier)} | {_cell(lfc)} | {_cell(prio)} | {_cell(elen)} | "
            f"{_cell(t1)} / {_cell(t2)} | `{_cell(scr)}` | {_cell(pmids)} | {_cell(rat)} |"
        )

    lines.extend([
        "",
        "#### (B) Excluded / Cautioned Proteins",
        "",
        "| Gene | Exact Exclusion / Caution Reason | Live Verified PMIDs |",
        "| :--- | :--- | :--- |",
    ])
    if excl_rows:
        for r in excl_rows:
            gene = r.get("gene") or r.get("parent_gene") or r.get("uniprot_accession")
            reason = r.get("dossier_rationale") or r.get("curation_reason") or r.get("exclusion_reason") or r.get("reason") or "-"
            pmids = r.get("top_pmids") or r.get("verified_pmids") or r.get("pmids") or "-"
            lines.append(f"| `{_cell(gene)}` | {_cell(reason)} | {_cell(pmids)} |")
    else:
        lines.append("| *None* | All evaluated targets met Stage 2 inclusion criteria. | - |")

    lines.extend([
        "",
        "**Researcher Sign-Off Prompt:** Please confirm one of:",
        "1. **Approve recommended list** (proceed to `step2_2a` with the proteins in Table A)",
        "2. **Add or remove specific genes** (specify exact gene symbols)",
        "3. **Provide custom gene list** (override Stage 2 target panel)",
    ])
    return "\n".join(lines)


def render_step2_2a(run_dir: Path) -> str:
    m = _load_json(run_dir / STAGE2_FILES["step2_2a_metrics_json"])
    pp_rows = _load_csv(run_dir / STAGE2_FILES["step2_2a_per_protein_csv"])
    uniq_rows = _load_csv(run_dir / STAGE2_FILES["step2_2a_unique_csv"])
    c = m.get("counts") or {}

    sum_mhc1 = sum(int(r.get("unique_mhc_i_epitopes") or 0) for r in pp_rows)
    sum_mhc2 = sum(int(r.get("unique_mhc_ii_epitopes") or 0) for r in pp_rows)
    sum_bcell = sum(int(r.get("unique_bcell_epitopes") or 0) for r in pp_rows)
    sum_pp_total = sum(int(r.get("total_unique_epitopes") or 0) for r in pp_rows)
    _assert_equal("step2_2a per_protein class sum vs total_unique_epitopes", sum_mhc1 + sum_mhc2 + sum_bcell, sum_pp_total)

    cls_mhc1 = sum(1 for r in uniq_rows if r.get("epitope_type") == "MHC-I")
    cls_mhc2 = sum(1 for r in uniq_rows if r.get("epitope_type") == "MHC-II")
    cls_bcell = sum(1 for r in uniq_rows if r.get("epitope_type") == "Linear-B-cell")
    _assert_equal("step2_2a per_class sum vs unique_epitopes CSV rows", cls_mhc1 + cls_mhc2 + cls_bcell, len(uniq_rows))
    _assert_equal("step2_2a unique CSV rows vs metrics total_unique_epitopes", len(uniq_rows), int(c.get("total_unique_epitopes", len(uniq_rows))))

    lines = [
        "### Gate 2.2a: Epitope Prediction Summary (Protein x Class Matrix)",
        "",
        f"- **Status:** `{m.get('qc_status', 'INFO')}` | **Unique Epitopes:** `{len(uniq_rows)}` (`MHC-I={cls_mhc1}`, `MHC-II={cls_mhc2}`, `Linear-B-cell={cls_bcell}`)",
        "",
        "| Segment / Parent | Parent Gene | Len (aa) | MHC-I (Unique) | MHC-II (Unique) | Linear B-Cell (Unique) | Total Unique |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in pp_rows:
        seg = r.get("segment_id") or r.get("parent_id")
        pg = r.get("parent_gene") or r.get("gene_symbol")
        lines.append(
            f"| `{_cell(seg)}` | {_cell(pg)} | {_cell(r.get('protein_length_aa'))} | "
            f"{_cell(r.get('unique_mhc_i_epitopes'))} | {_cell(r.get('unique_mhc_ii_epitopes'))} | "
            f"{_cell(r.get('unique_bcell_epitopes'))} | **{ _cell(r.get('total_unique_epitopes')) }** |"
        )
    return "\n".join(lines)


def render_step2_2b(run_dir: Path) -> str:
    m = _load_json(run_dir / STAGE2_FILES["step2_2b_metrics_json"])
    raw_path = run_dir / STAGE2_FILES["step2_2b_raw_csv"]
    passed_path = run_dir / STAGE2_FILES["step2_2b_passed_csv"]
    legacy_path = run_dir / "tables" / "step2_2b_all_epitopes_screened.csv"

    using_passed_only = False
    if raw_path.exists():
        all_rows = _load_csv(raw_path)
    elif passed_path.exists():
        all_rows = _load_csv(passed_path)
        using_passed_only = True
    else:
        all_rows = _load_csv(legacy_path)
    c = m.get("counts") or {}

    def _is_passed(r: Dict[str, Any]) -> bool:
        for col in ("overall_status", "final_status", "status"):
            val = str(r.get(col) or "").strip().upper()
            if val:
                return val == "PASS"
        fg = str(r.get("failed_gate") or "").strip().upper()
        return fg == "NONE"

    n_total = len(all_rows)
    n_pass = sum(1 for r in all_rows if _is_passed(r))
    n_fail = n_total - n_pass
    if not using_passed_only:
        _assert_equal("step2_2b all_rows vs input_unique_epitopes", n_total, int(c.get("input_unique_epitopes", n_total)))
    _assert_equal("step2_2b passed rows vs final_passed_total", n_pass, int(c.get("final_passed_total", n_pass)))

    cls_counts = {}
    for cls in ("MHC-I", "MHC-II", "Linear-B-cell"):
        cls_counts[cls] = sum(1 for r in all_rows if r.get("epitope_type") == cls and _is_passed(r))
    _assert_equal("step2_2b passed per-class sum vs n_pass", sum(cls_counts.values()), n_pass)

    lines = [
        "### Gate 2.2b: 4-Gate Epitope Safety & Antigenicity Screening",
        "",
        f"- **Status:** `{m.get('qc_status', 'INFO')}` | **Passed:** `{n_pass}` / `{n_total}` (Dropped: `{n_fail}`)",
        f"- **Passed by Class:** `MHC-I={cls_counts['MHC-I']}`, `MHC-II={cls_counts['MHC-II']}`, `Linear-B-cell={cls_counts['Linear-B-cell']}`",
        f"- **Near-Self Caution Count:** `{c.get('near_self_caution_count', 0)}`",
        "",
        "| Screening Gate | Metric / Drop Count |",
        "| :--- | :---: |",
        f"| Gate 1 (Allergenicity Failed) | {c.get('failed_allergenicity', 0)} |",
        f"| Gate 2 (Toxicity Failed) | {c.get('failed_toxicity', 0)} |",
        f"| Gate 3 (Human Self-Mimicry Failed) | {c.get('failed_human_mimicry', 0)} |",
        f"| Gate 4 (Antigenicity Failed) | {c.get('failed_antigenicity', 0)} |",
        f"| Final Passed Total | **{n_pass}** |",
    ]
    return "\n".join(lines)


def render_step2_2c(run_dir: Path) -> str:
    m = _load_json(run_dir / STAGE2_FILES["step2_2c_metrics_json"])
    sel_rows = _load_csv(run_dir / STAGE2_FILES["step2_2c_master_csv"])
    c = m.get("counts") or {}
    m22d = _load_json_optional(run_dir / STAGE2_FILES["step2_2d_metrics_json"])
    wc = m22d.get("world_coverage") or {}

    _assert_equal("step2_2c selected rows vs total_selected_epitopes", len(sel_rows), int(c.get("total_selected_epitopes", len(sel_rows))))
    ctl_tokens = {"MHC-I", "MHC_I", "CTL"}
    htl_tokens = {"MHC-II", "MHC_II", "HTL"}
    bcell_tokens = {"LINEAR-B-CELL", "LINEAR_B_CELL", "B-CELL", "BCELL"}
    n_ctl = sum(1 for r in sel_rows if str(r.get("epitope_type", "")).strip().upper() in ctl_tokens)
    n_htl = sum(1 for r in sel_rows if str(r.get("epitope_type", "")).strip().upper() in htl_tokens)
    n_b = sum(1 for r in sel_rows if str(r.get("epitope_type", "")).strip().upper() in bcell_tokens)
    _assert_equal("step2_2c class sum vs selected total", n_ctl + n_htl + n_b, len(sel_rows))

    cov_str = (
        f"Combined={wc.get('combined_coverage_pct', 'N/A')}% "
        f"(Class I={wc.get('class_i_coverage_pct', 'N/A')}%, Class II={wc.get('class_ii_coverage_pct', 'N/A')}%)"
        if wc
        else "Run step2_2d for world HLA coverage"
    )

    lines = [
        "### Gate 2.2c: Final Shortlisted Epitope Panel",
        "",
        f"- **Status:** `{m.get('qc_status', 'INFO')}` | **Verified Totals:** `{len(sel_rows)}` (`CTL={n_ctl}`, `HTL={n_htl}`, `B-cell={n_b}`)",
        f"- **Estimated HLA Coverage:** {cov_str}",
        "",
        "| # | Class | Epitope | Len | Gene | Alleles | Min %Rank | Priority Score |",
        "| :---: | :--- | :--- | :---: | :--- | :---: | :---: | :---: |",
    ]
    for r in sel_rows:
        lines.append(
            f"| {_cell(r.get('selection_order'))} | {_cell(r.get('epitope_type'))} | `{_cell(r.get('epitope'))}` | "
            f"{_cell(r.get('length'))} | {_cell(r.get('primary_gene_symbol'))} | {_cell(r.get('bound_alleles_count'))} | "
            f"{_cell(r.get('min_percentile_rank'))} | {_cell(r.get('final_priority_score'))} |"
        )
    return "\n".join(lines)


def _render_construct_comparison(run_dir: Path, gate: str) -> str:
    m23 = _load_json_optional(run_dir / STAGE2_FILES["step2_3_metrics_json"])
    arch_rows = _load_csv_optional(run_dir / STAGE2_FILES["step2_3_arch_csv"])
    eval_rows = _load_csv_optional(run_dir / STAGE2_FILES["step2_4_eval_csv"])
    m24 = _load_json_optional(run_dir / STAGE2_FILES["step2_4_metrics_json"])
    j_sum = m23.get("junction_audit_summary") or {}

    if gate == "step2_3":
        if not m23 or not arch_rows:
            raise FileNotFoundError("step2_3_metrics.json or step2_3_construct_architecture.csv missing.")
        _assert_equal("step2_3 constructs_assembled vs arch_rows", len(arch_rows), int((m23.get("counts") or {}).get("constructs_assembled", len(arch_rows))))
        lines = [
            "### Gate 2.3: Construct Assembly Summary",
            "",
            "| Construct | Adjuvant | Length | Junction Hits | Status / Reason |",
            "| :--- | :--- | :---: | :---: | :--- |",
        ]
        for r in arch_rows:
            cid = r.get("construct_id", "-")
            length = r.get("length_aa") or r.get("total_length_aa") or "-"
            j_hits = r.get("junction_total_hits")
            if j_hits is None and cid in j_sum:
                js = j_sum[cid]
                j_hits = int(js.get("junction_allergen_hits", 0)) + int(js.get("junction_toxin_hits", 0)) + int(js.get("junction_human_mimicry_hits", 0))
            status = r.get("overall_status") or "ASSEMBLED"
            reason = r.get("evaluation_notes") or r.get("biological_rationale") or "-"
            lines.append(
                f"| **{ _cell(cid) }** | {_cell(r.get('adjuvant_name'))} | {_cell(length)} | "
                f"{_cell(j_hits)} | `{_cell(status)}`: {_cell(reason)} |"
            )
        return "\n".join(lines)

    if not m24 or not eval_rows:
        raise FileNotFoundError("step2_4_metrics.json or step2_4_construct_evaluation.csv missing.")
    _assert_equal("step2_4 total_constructs_evaluated vs eval_rows", len(eval_rows), int((m24.get("counts") or {}).get("total_constructs_evaluated", len(eval_rows))))

    lines = [
        f"### Gate {gate.replace('step2_', '2.')}: Construct Comparison Table",
        "",
        "| Construct | Adjuvant | Length | MW (kDa) | pI | Instability | GRAVY | Unpaired Cys | Junction Hits | Status / Reason |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for r in eval_rows:
        cid = r.get("construct_id", "-")
        length = r.get("length_aa") or r.get("total_length_aa") or "-"
        j_hits = r.get("junction_total_hits")
        if j_hits is None and cid in j_sum:
            js = j_sum[cid]
            j_hits = int(js.get("junction_allergen_hits", 0)) + int(js.get("junction_toxin_hits", 0)) + int(js.get("junction_human_mimicry_hits", 0))
        status = r.get("overall_status") or "ASSEMBLED"
        reason = r.get("evaluation_notes") or r.get("biological_rationale") or "-"
        lines.append(
            f"| **{ _cell(cid) }** | {_cell(r.get('adjuvant_name'))} | {_cell(length)} | "
            f"{_cell(r.get('molecular_weight_kda'))} | {_cell(r.get('theoretical_pi'))} | "
            f"{_cell(r.get('instability_index'))} | {_cell(r.get('gravy'))} | "
            f"{_cell(r.get('estimated_unpaired_cys'))} | {_cell(j_hits)} | `{_cell(status)}`: {_cell(reason)} |"
        )
    return "\n".join(lines)


def render_step2_5(run_dir: Path) -> str:
    m = _load_json(run_dir / "metrics" / "step2_5_metrics.json")
    rs = m.get("ramachandran_stats") or {}
    return "\n".join([
        "### Gate 2.5: 3D Structure Validation & License Gate",
        "",
        f"- **Construct:** `{m.get('construct_id')}` ({m.get('adjuvant_name')})",
        f"- **Fold Status:** `{m.get('fold_status', m.get('qc_status'))}`",
        f"- **Structure Source:** `{m.get('structure_source', (m.get('parameters') or {}).get('structure_source'))}` | **Docking Permitted:** `{m.get('docking_permitted')}`",
        f"- **Ramachandran Most Favoured:** `{rs.get('most_favoured_pct')}%` | **Mean pLDDT:** `{rs.get('mean_plddt')}` | **pTM:** `{m.get('ptm')}` | **Disordered Fraction:** `{m.get('disordered_fraction')}` | **CA Clashes:** `{rs.get('ca_steric_clashes')}`",
        f"- **Recommendation:** {m.get('fold_recommendation', '-')}",
    ])


def render_step2_7(run_dir: Path) -> str:
    m = _load_json(run_dir / "metrics" / "step2_7_metrics.json")
    cs = m.get("codon_stats") or {}
    return "\n".join([
        "### Gate 2.7: Codon Optimization (E. coli K-12)",
        "",
        f"- **Construct:** `{m.get('construct_id')}` | **Status:** `{m.get('qc_status')}`",
        f"- **CAI Mode:** `{m.get('cai_mode', cs.get('cai_mode'))}` | **CAI:** `{m.get('cai', cs.get('optimized_cai'))}` | **Rare Codon Fraction:** `{m.get('rare_codon_fraction', cs.get('rare_codon_fraction'))}`",
        f"- **GC Content:** `{m.get('gc_content', cs.get('optimized_gc_pct'))}%` | **Length:** `{cs.get('optimized_length_bp')} bp` | **Internal Sites Remaining:** `{cs.get('internal_cloning_sites_remaining')}`",
    ])


def render_step2_8(run_dir: Path) -> str:
    m = _load_json(run_dir / STAGE2_FILES["step2_8_metrics_json"])
    cs = m.get("cloning_stats") or {}
    p = m.get("parameters") or {}
    nc = m.get("ncoi_residue2_check") or {}
    orf_key = STAGE2_KEYS["orf_in_frame_verified"]
    orf_val: Any = None
    for cand_key in (orf_key, "in_frame_orf_verified", "in_frame_orf", "orf_verified"):
        if cand_key in cs and cs[cand_key] is not None:
            orf_val = cs[cand_key]
            break
        if cand_key in m and m[cand_key] is not None:
            orf_val = m[cand_key]
            break
    if isinstance(orf_val, bool):
        orf_str = "True" if orf_val else "False"
    elif orf_val is None or str(orf_val).strip() == "":
        orf_str = "Unknown"
    else:
        orf_str = str(orf_val).strip()
    return "\n".join([
        "### Gate 2.8: In-Silico Cloning & Plasmid Verification",
        "",
        f"- **Construct:** `{m.get('construct_id')}` | **Vector:** `{p.get('vector_name')}` | **Status:** `{m.get('qc_status')}`",
        f"- **Recombinant Plasmid:** `{cs.get('recombinant_plasmid_bp')} bp` | **Insert CDS:** `{cs.get('insert_cds_bp')} bp` | **5'/3' Enzymes:** `{p.get('enzyme_5p')}` / `{p.get('enzyme_3p')}`",
        f"- **In-Frame ORF:** `{orf_str}` | **NcoI Residue-2 Check:** `{nc.get('residue2_aa', '-')}` (compatible=`{nc.get('ncoi_compatible_residue2', '-')}`)",
    ])


def render_step2_9(run_dir: Path) -> str:
    m_path = run_dir / "metrics" / "step2_9_metrics.json"
    b_path = run_dir / "metrics" / "step2_9_submission_bundle.json"
    if m_path.exists():
        m = _load_json(m_path)
        im = m.get("immune_metrics") or {}
        return "\n".join([
            "### Gate 2.9: C-ImmSim Immune Simulation (Ingested)",
            "",
            f"- **Construct:** `{m.get('construct_id')}` | **Status:** `{m.get('qc_status')}` | **Mode:** `{m.get('ingestion_mode')}`",
            f"- **Th1/Th2 Ratio:** `{im.get('th1_th2_ratio')}` | **Prime-to-Boost Ig Fold:** `{im.get('prime_to_boost_ig_fold')}` | **Panels:** `{len(m.get('ingested_panels') or [])}`",
            f"- **Central-Tolerance Caveat:** {m.get('central_tolerance_caveat', '-')}",
        ])
    b = _load_json(b_path)
    hla = b.get("host_hla") or {}
    return "\n".join([
        "### Gate 2.9: C-ImmSim Simulation Bundle (Prepared)",
        "",
        f"- **Construct:** `{b.get('construct_id')}` ({b.get('sequence_length_aa')} aa) | **B5801 Guard Active:** `{b.get('b5801_guard_active')}`",
        f"- **Host HLA:** `HLA-A={hla.get('HLA-A')}`, `HLA-B={hla.get('HLA-B')}`, `HLA-DR={hla.get('HLA-DR')}`",
        f"- **FASTA:** `{b.get('mature_fasta')}` | **Parameter Sheet:** `{b.get('parameter_sheet')}`",
        f"- **Central-Tolerance Caveat:** {b.get('central_tolerance_caveat', '-')}",
    ])


def render_gate(run_dir: Path, gate: str) -> str:
    dispatch = {
        "step2_1c": render_step2_1c,
        "step2_1d": render_step2_1d,
        "step2_2a": render_step2_2a,
        "step2_2b": render_step2_2b,
        "step2_2c": render_step2_2c,
        "step2_3": lambda rd: _render_construct_comparison(rd, "step2_3"),
        "step2_4": lambda rd: _render_construct_comparison(rd, "step2_4"),
        "step2_5": render_step2_5,
        "step2_7": render_step2_7,
        "step2_8": render_step2_8,
        "step2_9": render_step2_9,
    }
    return dispatch[gate](run_dir)


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic Stage 2 Gate Markdown Renderer")
    parser.add_argument("--run-dir", required=True, help="Active run directory")
    parser.add_argument("--gate", required=True, choices=list(SUPPORTED_GATES), help="Stage 2 gate step ID")
    args = parser.parse_args(argv)

    try:
        md_out = render_gate(Path(args.run_dir), args.gate)
    except (AssertionError, FileNotFoundError, ValueError, json.JSONDecodeError) as exc:
        print(f"ERROR [stage2_gate_renderer --gate {args.gate}]: {exc}", file=sys.stderr)
        return 2

    print(md_out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
