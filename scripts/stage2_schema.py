#!/usr/bin/env python3
"""
Canonical Stage 2 Schema, Artifact Filenames, Metric Keys & Shared Telemetry Helpers.

Single source of truth imported by Stage 2 scripts, `stage2_gate_renderer.py`,
`stage2_report_builder.py`, and `run_state.py` to prevent filename/key drift.
"""

from __future__ import annotations

import json
import os
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence

STAGE2_STEP_IDS: tuple[str, ...] = (
    "step2_1a",
    "step2_1b",
    "step2_1c",
    "step2_1d",
    "step2_2a",
    "step2_2b",
    "step2_2c",
    "step2_2d",
    "step2_3",
    "step2_4",
    "step2_5",
    "step2_6",
    "step2_6b",
    "step2_7",
    "step2_8",
    "step2_9",
    "stage2_report",
)

STAGE2_FILES: Dict[str, str] = {
    # Step 2.1a: Ectodomain Extraction
    "step2_1a_csv": "tables/step2_1a_ectodomains.csv",
    "step2_1a_fasta": "tables/step2_1a_ectodomains.fasta",
    "step2_1a_metrics_json": "metrics/step2_1a_metrics.json",
    # Step 2.1b: Vital-Tissue Safety
    "step2_1b_csv": "tables/step2_1b_vital_tissue_safety.csv",
    "step2_1b_safe_fasta": "tables/step2_1b_safe_ectodomains.fasta",
    "step2_1b_metrics_json": "metrics/step2_1b_metrics.json",
    # Step 2.1c: Antigen Screening
    "step2_1c_csv": "tables/step2_1c_antigen_screening.csv",
    "step2_1c_screened_fasta": "tables/step2_1c_screened_antigens.fasta",
    "step2_1c_external_template_csv": "tables/step2_1c_external_template.csv",
    "step2_1c_metrics_json": "metrics/step2_1c_metrics.json",
    # Step 2.1d: Target Evidence Curation
    "step2_1d_curation_csv": "tables/step2_1d_target_evidence_curation.csv",
    "step2_1d_dossier_csv": "tables/step2_1d_target_selection_dossier.csv",
    "step2_1d_priority_fasta": "sequences/step2_1d_curated_priority_targets.fasta",
    "step2_1d_metrics_json": "metrics/step2_1d_metrics.json",
    # Step 2.2a: Epitope Prediction
    "step2_2a_raw_csv": "tables/step2_2a_predictions_raw.csv",
    "step2_2a_per_protein_csv": "tables/step2_2a_per_protein_summary.csv",
    "step2_2a_unique_csv": "tables/step2_2a_unique_epitopes.csv",
    "step2_2a_unique_fasta": "sequences/step2_2a_unique_epitopes.fasta",
    "step2_2a_bcell_regions_csv": "tables/step2_2a_bcell_regions.csv",
    "step2_2a_metrics_json": "metrics/step2_2a_metrics.json",
    # Step 2.2b: Epitope Screening
    "step2_2b_raw_csv": "tables/step2_2b_epitope_screening_raw.csv",
    "step2_2b_passed_csv": "tables/step2_2b_epitope_screening_passed.csv",
    "step2_2b_waterfall_csv": "tables/step2_2b_screening_waterfall.csv",
    "step2_2b_screened_fasta": "sequences/step2_2b_screened_epitopes.fasta",
    "step2_2b_external_template_csv": "tables/step2_2b_external_template.csv",
    "step2_2b_metrics_json": "metrics/step2_2b_metrics.json",
    # Step 2.2c: Epitope Shortlisting
    "step2_2c_master_csv": "tables/step2_2c_master_selected_epitopes.csv",
    "step2_2c_protein_summary_csv": "tables/step2_2c_protein_selection_summary.csv",
    "step2_2c_selected_fasta": "sequences/step2_2c_selected_vaccine_epitopes.fasta",
    "step2_2c_metrics_json": "metrics/step2_2c_metrics.json",
    # Step 2.2d: Population Coverage
    "step2_2d_coverage_csv": "tables/step2_2d_population_coverage.csv",
    "step2_2d_summary_csv": "tables/step2_2d_population_coverage_summary.csv",
    "step2_2d_allele_csv": "tables/step2_2d_allele_contribution.csv",
    "step2_2d_metrics_json": "metrics/step2_2d_metrics.json",
    # Step 2.3: Construct Assembly
    "step2_3_arch_csv": "tables/step2_3_construct_architecture.csv",
    "step2_3_components_csv": "tables/step2_3_construct_components.csv",
    "step2_3_junction_csv": "tables/step2_3_junction_audit.csv",
    "step2_3_consensus_csv": "tables/step2_3_merged_consensus_provenance.csv",
    "step2_3_constructs_fasta": "tables/step2_3_mesv_constructs.fasta",
    "step2_3_metrics_json": "metrics/step2_3_metrics.json",
    # Step 2.4: Construct Evaluation
    "step2_4_eval_csv": "tables/step2_4_construct_evaluation.csv",
    "step2_4_eligible_fasta": "tables/step2_4_eligible_constructs.fasta",
    "step2_4_external_template_csv": "tables/step2_4_external_template.csv",
    "step2_4_metrics_json": "metrics/step2_4_metrics.json",
    # Step 2.5 / 2.5b: 3D Structure Validation & Refinement
    "step2_5_pdb": "structures/step2_5_final_vaccine.pdb",
    "step2_5_summary_csv": "tables/step2_5_structure_summary.csv",
    "step2_5_ramachandran_csv": "tables/step2_5_ramachandran_residues.csv",
    "step2_5_metrics_json": "metrics/step2_5_metrics.json",
    "step2_5b_pdb": "structures/step2_5b_refined_vaccine.pdb",
    "step2_5b_metrics_json": "metrics/step2_5b_metrics.json",
    # Step 2.6 / 2.6b: Docking & NMA Dynamics
    "step2_6_complex_pdb": "structures/step2_6_docked_complex.pdb",
    "step2_6_summary_csv": "tables/step2_6_docking_summary.csv",
    "step2_6_interactions_csv": "tables/step2_6_interface_interactions.csv",
    "step2_6_metrics_json": "metrics/step2_6_metrics.json",
    "step2_6b_summary_csv": "tables/step2_6b_nma_summary.csv",
    "step2_6b_fluctuations_csv": "tables/step2_6b_residue_fluctuations.csv",
    "step2_6b_metrics_json": "metrics/step2_6b_metrics.json",
    # Step 2.7: Codon Optimization
    "step2_7_summary_csv": "tables/step2_7_codon_optimization_summary.csv",
    "step2_7_cds_fasta": "tables/step2_7_optimized_cds.fasta",
    "step2_7_profile_csv": "tables/step2_7_sliding_window_profile.csv",
    "step2_7_metrics_json": "metrics/step2_7_metrics.json",
    # Step 2.8: In-Silico Cloning
    "step2_8_summary_csv": "tables/step2_8_cloning_summary.csv",
    "step2_8_primers_csv": "tables/step2_8_cloning_primers.csv",
    "step2_8_features_csv": "tables/step2_8_plasmid_features.csv",
    "step2_8_plasmid_fasta": "cloning/step2_8_recombinant_plasmid.fasta",
    "step2_8_plasmid_gb": "cloning/step2_8_recombinant_plasmid.gb",
    "step2_8_metrics_json": "metrics/step2_8_metrics.json",
    # Step 2.9: C-ImmSim Immune Simulation
    "step2_9_summary_csv": "tables/step2_9_immune_summary.csv",
    "step2_9_timecourse_csv": "tables/step2_9_timecourse_peaks.csv",
    "step2_9_vaccine_fasta": "immune_sim/step2_9_vaccine_for_cimmsim.fasta",
    "step2_9_guide_md": "immune_sim/step2_9_cimmsim_submission_guide.md",
    "step2_9_bundle_json": "metrics/step2_9_submission_bundle.json",
    "step2_9_metrics_json": "metrics/step2_9_metrics.json",
    # Stage 2 Report
    "stage2_report_html": "reports/stage2_mesv_report.html",
    "stage2_report_metrics_json": "metrics/stage2_report_metrics.json",
}

STAGE2_KEYS: Dict[str, str] = {
    "orf_in_frame_verified": "orf_in_frame_verified",
    "curated_priority_exported": "curated_priority_exported",
    "include_caution": "include_caution",
    "fold_status": "fold_status",
    "docking_permitted": "docking_permitted",
    "structure_source": "structure_source",
    "execution_telemetry": "execution_telemetry",
    "elapsed_seconds": "elapsed_seconds",
    "fallbacks_used": "fallbacks_used",
}


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _compute_elapsed(start_time: float | None) -> float:
    if start_time is None:
        return 0.0
    if start_time > 1e9:
        return round(max(0.0, time.time() - start_time), 3)
    return round(max(0.0, time.perf_counter() - start_time), 3)


def _write_json_atomic(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp_path, path)


def _derive_run_state_status(metrics: Dict[str, Any], explicit_status: str | None = None) -> str:
    cand = str(explicit_status or "").strip().upper()
    if cand in {"FAIL", "FAILED"}:
        return "FAILED"
    if cand in {"COMPLETED", "COMPLETED_WITH_WARNINGS", "SKIPPED", "STALE", "AWAITING_USER_GATE", "RUNNING", "PENDING"}:
        return cand
    qc = str(metrics.get("qc_status") or "").strip().upper()
    top_st = str(metrics.get("status") or "").strip().upper()
    if qc in {"FAIL", "FAILED"} or top_st in {"FAIL", "FAILED"}:
        return "FAILED"
    if qc == "WARN" or bool(metrics.get("warnings")):
        return "COMPLETED_WITH_WARNINGS"
    return "COMPLETED"


def attach_stage2_telemetry(
    metrics: Dict[str, Any],
    start_time: float,
    fallbacks_used: Sequence[str] | None = None,
    step_id: str | None = None,
    run_dir: Path | str | None = None,
    summary: str = "",
    status: str | None = None,
    cli_args: Dict[str, Any] | None = None,
    input_files: Sequence[Path | str] = (),
) -> Dict[str, Any]:
    """
    Attach top-level `elapsed_seconds` and `execution_telemetry` to a Stage 2 metrics dict,
    and optionally update `<run_dir>/run_state.json` via `run_state.py`.
    """
    elapsed_seconds = _compute_elapsed(start_time)
    ended_at = _utc_now_iso()
    warnings_list = [str(w) for w in (metrics.get("warnings") or [])]
    fb_list = [str(f) for f in (fallbacks_used or [])]
    args_dict = dict(cli_args or metrics.get("parameters") or {})

    try:
        from stage1_utils import build_execution_telemetry

        telemetry = build_execution_telemetry(
            started_at_utc=ended_at,
            ended_at_utc=ended_at,
            elapsed_seconds=elapsed_seconds,
            cli_args=args_dict,
            warnings=warnings_list,
            fallbacks_used=fb_list,
            input_files=input_files,
        )
    except Exception:
        telemetry = {
            "started_at_utc": ended_at,
            "ended_at_utc": ended_at,
            "elapsed_seconds": elapsed_seconds,
            "cli_args": args_dict,
            "warnings": warnings_list,
            "fallbacks_used": fb_list,
            "config_hash": "",
        }

    metrics[STAGE2_KEYS["elapsed_seconds"]] = elapsed_seconds
    metrics[STAGE2_KEYS["execution_telemetry"]] = telemetry

    if step_id and run_dir is not None:
        try:
            from run_state import update_step_state

            rd = Path(run_dir)
            mpath = rd / STAGE2_FILES.get(f"{step_id}_metrics_json", f"metrics/{step_id}_metrics.json")
            derived_status = _derive_run_state_status(metrics, explicit_status=status)
            note = summary or str(metrics.get("qc_status") or "")
            update_step_state(
                rd,
                step_id,
                derived_status,
                config_hash=str(telemetry.get("config_hash") or ""),
                warnings_count=len(warnings_list),
                metrics_path=str(mpath),
                note=note[:240],
            )
        except Exception:
            pass

    return metrics


def write_stage2_failure_metrics(
    run_dir: Path | str,
    step_id: str,
    error_message: str,
    start_time: float | None = None,
    error_url: str | None = None,
    warnings: Sequence[str] | None = None,
    fallbacks_used: Sequence[str] | None = None,
    extra: Dict[str, Any] | None = None,
) -> Path:
    """
    Atomically write `metrics/<step_id>_metrics.json` with `status="FAILED"` and
    `qc_status="FAILED"`, attach telemetry, and mark `step_id` as `FAILED` in `run_state.json`.
    """
    rd = Path(run_dir)
    metrics_path = rd / STAGE2_FILES.get(f"{step_id}_metrics_json", f"metrics/{step_id}_metrics.json")
    err_str = str(error_message)
    warn_list = [str(w) for w in (warnings or [])]
    if err_str and err_str not in warn_list:
        warn_list.append(err_str)

    elapsed_seconds = _compute_elapsed(start_time)
    ended_at = _utc_now_iso()
    fb_list = [str(f) for f in (fallbacks_used or [])]

    try:
        from stage1_utils import build_execution_telemetry

        telemetry = build_execution_telemetry(
            started_at_utc=ended_at,
            ended_at_utc=ended_at,
            elapsed_seconds=elapsed_seconds,
            cli_args={},
            warnings=warn_list,
            fallbacks_used=fb_list,
            input_files=[],
        )
    except Exception:
        telemetry = {
            "started_at_utc": ended_at,
            "ended_at_utc": ended_at,
            "elapsed_seconds": elapsed_seconds,
            "cli_args": {},
            "warnings": warn_list,
            "fallbacks_used": fb_list,
            "config_hash": "",
        }

    payload: Dict[str, Any] = {
        "step": step_id,
        "status": "FAILED",
        "qc_status": "FAILED",
        "error_message": err_str,
        "error_url": str(error_url or ""),
        STAGE2_KEYS["elapsed_seconds"]: elapsed_seconds,
        "warnings": warn_list,
        STAGE2_KEYS["execution_telemetry"]: telemetry,
    }
    if extra:
        payload.update(extra)

    _write_json_atomic(metrics_path, payload)

    try:
        from run_state import update_step_state

        update_step_state(
            rd,
            step_id,
            "FAILED",
            config_hash=str(telemetry.get("config_hash") or ""),
            warnings_count=len(warn_list),
            metrics_path=str(metrics_path),
            note=err_str[:240],
        )
    except Exception:
        pass

    return metrics_path
