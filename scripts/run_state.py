#!/usr/bin/env python3
"""
Persistent Stage 1 Run-State, Staleness Propagation & Handoff Manager.

Maintains:
  - <run_dir>/run_state.json (atomic updates via .tmp -> os.replace)
  - <run_dir>/RUN_PROGRESS.md (concise human-readable status, decisions, pending actions)
  - <run_dir>/stage1_handoff.json (clean Stage 1 -> Stage 2 handoff contract)
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict, List, Sequence

from stage1_utils import (
    VALID_VACCINE_CONTEXTS,
    utc_now_iso,
    write_json_atomic,
    write_text_atomic,
)
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG, EXIT_FAIL, EXIT_OK

ALLOWED_STATUSES: tuple[str, ...] = (
    "PENDING",
    "RUNNING",
    "COMPLETED",
    "COMPLETED_WITH_WARNINGS",
    "AWAITING_USER_GATE",
    "STALE",
    "FAILED",
    "SKIPPED",
)

STAGE1_STEPS: tuple[str, ...] = (
    "step0_0",
    "step1_1",
    "step1_2",
    "step1_3",
    "step1_4",
    "step1_5",
    "stage1_report",
)

STAGE2_STEPS: tuple[str, ...] = (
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

ALL_STEPS: tuple[str, ...] = STAGE1_STEPS + STAGE2_STEPS

REQUIRED_STAGE2_STEPS: tuple[str, ...] = (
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
    "step2_7",
    "step2_8",
    "step2_9",
    "stage2_report",
)

STEP_LABELS: Dict[str, str] = {
    "step0_0": "0.0 Fetch GEO Dataset",
    "step1_1": "1.1 Ingestion & Filtering",
    "step1_2": "1.2 Exploratory QC & PCA",
    "step1_3": "1.3 Differential Expression",
    "step1_4": "1.4 Surfaceome Prioritization",
    "step1_5": "1.5 Pathway Enrichment",
    "stage1_report": "Stage 1 Dashboard & Handoff",
    "step2_1a": "2.1a Ectodomain Extraction",
    "step2_1b": "2.1b Vital-Tissue Safety",
    "step2_1c": "2.1c Antigenicity & Allergenicity",
    "step2_1d": "2.1d Target Evidence Curation",
    "step2_2a": "2.2a Epitope Prediction (IEDB)",
    "step2_2b": "2.2b Epitope Screening (4-Gate)",
    "step2_2c": "2.2c Epitope Shortlisting",
    "step2_2d": "2.2d Population Coverage",
    "step2_3": "2.3 Construct Assembly",
    "step2_4": "2.4 Construct Evaluation",
    "step2_5": "2.5 3D Structure Validation",
    "step2_6": "2.6 Molecular Docking",
    "step2_6b": "2.6b NMA Dynamics Stability",
    "step2_7": "2.7 Codon Optimization",
    "step2_8": "2.8 In-Silico Cloning",
    "step2_9": "2.9 C-ImmSim Immune Simulation",
    "stage2_report": "Stage 2 MESV Dashboard",
}

STEP_DEPENDENTS: Dict[str, tuple[str, ...]] = {
    "step0_0": ("step1_1",),
    "step1_1": ("step1_2",),
    "step1_2": ("step1_3",),
    "step1_3": ("step1_4", "step1_5"),
    "step1_4": ("stage1_report", "step2_1a"),
    "step1_5": ("stage1_report",),
    "stage1_report": (),
    "step2_1a": ("step2_1b",),
    "step2_1b": ("step2_1c",),
    "step2_1c": ("step2_1d",),
    "step2_1d": ("step2_2a",),
    "step2_2a": ("step2_2b",),
    "step2_2b": ("step2_2c",),
    "step2_2c": ("step2_2d", "step2_3"),
    "step2_2d": ("stage2_report",),
    "step2_3": ("step2_4",),
    "step2_4": ("step2_5",),
    "step2_5": ("step2_6", "step2_6b", "step2_7", "step2_9"),
    "step2_6": ("step2_6b", "stage2_report"),
    "step2_6b": ("stage2_report",),
    "step2_7": ("step2_8",),
    "step2_8": ("stage2_report",),
    "step2_9": ("stage2_report",),
    "stage2_report": (),
}


def _default_state(run_dir: Path) -> Dict[str, Any]:
    return {
        "run_id": run_dir.name,
        "created_at_utc": utc_now_iso(),
        "updated_at_utc": utc_now_iso(),
        "execution_mode": "guided",
        "vaccine_context": "cancer_taa",
        "steps": {
            k: {
                "status": "PENDING",
                "config_hash": "",
                "warnings_count": 0,
                "metrics_path": "",
                "updated_at_utc": "",
                "note": "",
            }
            for k in ALL_STEPS
        },
        "decisions": [],
    }


def load_run_state(run_dir: Path) -> Dict[str, Any]:
    state_path = run_dir / "run_state.json"
    if state_path.exists():
        try:
            data = json.loads(state_path.read_text(encoding="utf-8"))
            if isinstance(data, dict) and isinstance(data.get("steps"), dict):
                base = _default_state(run_dir)
                base.update({k: v for k, v in data.items() if k != "steps"})
                for sk in ALL_STEPS:
                    if sk in data["steps"] and isinstance(data["steps"][sk], dict):
                        base["steps"][sk].update(data["steps"][sk])
                return base
        except Exception:
            pass
    return _default_state(run_dir)


def _transitive_dependents(step_key: str) -> List[str]:
    visited: List[str] = []
    queue = list(STEP_DEPENDENTS.get(step_key, ()))
    seen = set()
    while queue:
        cur = queue.pop(0)
        if cur in seen:
            continue
        seen.add(cur)
        visited.append(cur)
        queue.extend(STEP_DEPENDENTS.get(cur, ()))
    return visited


def _propagate_stale(state: Dict[str, Any], source_step: str, reason: str) -> List[str]:
    marked: List[str] = []
    for dep in _transitive_dependents(source_step):
        entry = state["steps"].get(dep)
        if not entry:
            continue
        if entry["status"] not in ("PENDING", "SKIPPED"):
            entry["status"] = "STALE"
            entry["note"] = reason
            marked.append(dep)
    return marked


def render_run_progress_md(run_dir: Path, state: Dict[str, Any]) -> str:
    lines = [
        f"# Run Progress: `{state.get('run_id', run_dir.name)}`",
        "",
        f"- **Updated (UTC):** `{state.get('updated_at_utc', '')}`",
        f"- **Execution Mode:** `{state.get('execution_mode', 'guided')}`",
        f"- **Vaccine Context:** `{state.get('vaccine_context', 'cancer_taa')}`",
        "",
        "## Stage 1 Step Status",
        "",
        "| Step | Status | Warnings | Config Hash | Note |",
        "| :--- | :--- | :---: | :--- | :--- |",
    ]
    for sk in STAGE1_STEPS:
        entry = state["steps"][sk]
        ch = entry.get("config_hash", "")[:10] or "—"
        note = str(entry.get("note", "") or "—").replace("|", "/")
        lines.append(
            f"| {STEP_LABELS.get(sk, sk)} (`{sk}`) | `{entry['status']}` | {entry.get('warnings_count', 0)} | `{ch}` | {note} |"
        )

    lines.extend(["", "## Stage 2 Step Status", "", "| Step | Status | Warnings | Config Hash | Note |", "| :--- | :--- | :---: | :--- | :--- |"])
    for sk in STAGE2_STEPS:
        entry = state["steps"][sk]
        ch = entry.get("config_hash", "")[:10] or "-"
        note = str(entry.get("note", "") or "-").replace("|", "/")
        lines.append(
            f"| {STEP_LABELS.get(sk, sk)} (`{sk}`) | `{entry['status']}` | {entry.get('warnings_count', 0)} | `{ch}` | {note} |"
        )

    lines.extend(["", "## Decisions & Overrides Log", ""])
    decisions = state.get("decisions") or []
    if decisions:
        for d in decisions[-20:]:
            lines.append(f"- `{d.get('timestamp_utc', '')}` [`{d.get('step', 'general')}`]: {d.get('decision', '')}")
    else:
        lines.append("- None recorded yet.")

    lines.extend(["", "## Pending / Stale Next Actions", ""])
    pending_or_stale = [
        sk for sk in ALL_STEPS if state["steps"][sk]["status"] in ("PENDING", "STALE", "FAILED", "AWAITING_USER_GATE")
    ]
    if pending_or_stale:
        for sk in pending_or_stale:
            st = state["steps"][sk]["status"]
            lines.append(f"- **`{sk}`** (`{st}`): {STEP_LABELS.get(sk, sk)}")
    else:
        lines.append("- All Stage 1 and Stage 2 steps completed cleanly.")

    return "\n".join(lines) + "\n"


def save_run_state(run_dir: Path, state: Dict[str, Any]) -> Dict[str, Any]:
    state["updated_at_utc"] = utc_now_iso()
    write_json_atomic(run_dir / "run_state.json", state)
    write_text_atomic(run_dir / "RUN_PROGRESS.md", render_run_progress_md(run_dir, state))
    return state


def update_step_state(
    run_dir: Path,
    step_key: str,
    status: str,
    config_hash: str = "",
    warnings_count: int = 0,
    metrics_path: str = "",
    note: str = "",
) -> Dict[str, Any]:
    if status not in ALLOWED_STATUSES:
        raise ValueError(f"Invalid status '{status}'. Expected one of {ALLOWED_STATUSES}")
    if step_key not in ALL_STEPS:
        raise ValueError(f"Unknown step '{step_key}'. Expected one of {ALL_STEPS}")
    if status == "SKIPPED" and step_key in REQUIRED_STAGE2_STEPS:
        raise ValueError(f"Required Stage 2 step '{step_key}' cannot be silently skipped.")

    state = load_run_state(run_dir)
    entry = state["steps"][step_key]
    prev_hash = entry.get("config_hash", "")
    hash_changed = bool(prev_hash and config_hash and prev_hash != config_hash)

    entry["status"] = status
    if config_hash:
        entry["config_hash"] = config_hash
    entry["warnings_count"] = int(warnings_count)
    if metrics_path:
        entry["metrics_path"] = str(metrics_path)
    entry["updated_at_utc"] = utc_now_iso()
    entry["note"] = note

    if hash_changed and status in ("COMPLETED", "COMPLETED_WITH_WARNINGS"):
        _propagate_stale(state, step_key, f"Upstream {step_key} config_hash changed")

    return save_run_state(run_dir, state)


def set_mode(run_dir: Path, mode: str) -> Dict[str, Any]:
    if mode not in ("guided", "autopilot"):
        raise ValueError("Mode must be 'guided' or 'autopilot'")
    state = load_run_state(run_dir)
    state["execution_mode"] = mode
    state["decisions"].append(
        {"timestamp_utc": utc_now_iso(), "step": "orchestration", "decision": f"Set execution_mode={mode}"}
    )
    return save_run_state(run_dir, state)


def set_context(run_dir: Path, vaccine_context: str) -> Dict[str, Any]:
    if vaccine_context not in VALID_VACCINE_CONTEXTS:
        raise ValueError(f"Invalid vaccine_context '{vaccine_context}'. Allowed: {VALID_VACCINE_CONTEXTS}")
    state = load_run_state(run_dir)
    prev_ctx = state.get("vaccine_context", "")
    state["vaccine_context"] = vaccine_context
    state["decisions"].append(
        {"timestamp_utc": utc_now_iso(), "step": "scope", "decision": f"Set vaccine_context={vaccine_context}"}
    )
    if prev_ctx and prev_ctx != vaccine_context:
        for sk in ("step1_4", "stage1_report"):
            if state["steps"][sk]["status"] not in ("PENDING", "SKIPPED"):
                state["steps"][sk]["status"] = "STALE"
                state["steps"][sk]["note"] = f"vaccine_context changed to {vaccine_context}"
    return save_run_state(run_dir, state)


def record_decision(
    run_dir: Path,
    step_key: str,
    decision_text: str,
    propagate_stale: bool = True,
) -> Dict[str, Any]:
    state = load_run_state(run_dir)
    state["decisions"].append(
        {"timestamp_utc": utc_now_iso(), "step": step_key, "decision": decision_text}
    )
    if propagate_stale and step_key in STEP_DEPENDENTS:
        _propagate_stale(state, step_key, f"Decision recorded on {step_key}")
    return save_run_state(run_dir, state)


def mark_workaround(
    run_dir: Path,
    step_key: str,
    reason: str,
    artifacts: Sequence[str | Path],
) -> Dict[str, Any]:
    """
    Verify workaround artifacts exist and are non-empty on disk, then transition a step
    (typically FAILED) to COMPLETED_WITH_WARNINGS while logging the decision.
    """
    if step_key not in ALL_STEPS:
        raise ValueError(f"Unknown step '{step_key}'. Expected one of {ALL_STEPS}")
    reason_clean = str(reason or "").strip()
    if not reason_clean:
        raise ValueError("--reason must be non-empty for --mark-workaround.")
    raw_items = [str(a).strip() for a in artifacts if str(a).strip()]
    if not raw_items:
        raise ValueError("--artifacts must list at least one non-empty artifact file.")

    verified_names: List[str] = []
    missing_or_empty: List[str] = []
    for raw in raw_items:
        p = Path(raw)
        if not p.is_absolute() and not p.exists():
            p = run_dir / raw
        if not p.exists() or not p.is_file() or p.stat().st_size == 0:
            missing_or_empty.append(str(raw))
        else:
            verified_names.append(p.name)

    if missing_or_empty:
        raise ValueError(
            f"Workaround artifact verification failed (missing or empty): {', '.join(missing_or_empty)}"
        )

    state = load_run_state(run_dir)
    entry = state["steps"][step_key]
    prev_status = entry.get("status", "PENDING")
    note_msg = f"WORKAROUND: {reason_clean} (artifacts: {', '.join(verified_names)})"

    entry["status"] = "COMPLETED_WITH_WARNINGS"
    entry["warnings_count"] = max(1, int(entry.get("warnings_count", 0)))
    entry["updated_at_utc"] = utc_now_iso()
    entry["note"] = note_msg

    state["decisions"].append(
        {
            "timestamp_utc": utc_now_iso(),
            "step": step_key,
            "decision": f"Marked workaround ({prev_status} -> COMPLETED_WITH_WARNINGS): {note_msg}",
        }
    )
    return save_run_state(run_dir, state)


def sync_vaccine_context(run_dir: Path, vaccine_context: str) -> Dict[str, Any]:
    """Record the context a step ACTUALLY ran with (S-04). Unlike
    set_context (a researcher scope change that stales downstream steps),
    this only corrects the label to match completed work, with a decision
    log entry; it never stales anything."""
    if vaccine_context not in VALID_VACCINE_CONTEXTS:
        raise ValueError(f"Invalid vaccine_context '{vaccine_context}'. Allowed: {VALID_VACCINE_CONTEXTS}")
    state = load_run_state(run_dir)
    prev_ctx = state.get("vaccine_context", "")
    if prev_ctx != vaccine_context:
        state["vaccine_context"] = vaccine_context
        state["decisions"].append({
            "timestamp_utc": utc_now_iso(), "step": "scope",
            "decision": f"Synced vaccine_context label {prev_ctx} -> {vaccine_context} (actual Step 1.4 context; S-04)",
        })
        return save_run_state(run_dir, state)
    return state


def supersede_step0_with_local_counts(
    run_dir: Path, counts_source: str, integer_verification: str,
) -> Dict[str, Any]:
    """S-02: explicit, provenance-stamped supersede of a FAILED Step 0.0
    when NCBI counts are unavailable but the researcher supplied verified
    local integer counts to Step 1.1 (the path Step 0.0's own error
    instructs). Fail-closed: requires Step 0.0 FAILED, Step 1.1 completed,
    and non-empty counts source + integer-verification provenance. Never
    silent: decision-logged and stamped in the step note."""
    source = str(counts_source or "").strip()
    verification = str(integer_verification or "").strip()
    if not source:
        raise ValueError("--counts-source must name the local counts provenance (file/accession) for supersede.")
    if not verification:
        raise ValueError("--integer-verification must state how integer raw counts were verified for supersede.")
    state = load_run_state(run_dir)
    s0 = state["steps"]["step0_0"]["status"]
    s11 = state["steps"]["step1_1"]["status"]
    if s0 != "FAILED":
        raise ValueError(f"Supersede applies only when step0_0 is FAILED (current: {s0}).")
    if s11 not in ("COMPLETED", "COMPLETED_WITH_WARNINGS"):
        raise ValueError(f"Supersede requires step1_1 completed with local counts (current: {s11}).")
    note = (f"SUPERSEDED_LOCAL_COUNTS: Step 0.0 FAILED (NCBI counts unavailable) superseded by "
            f"verified local counts; source={source}; integer_verification={verification}")
    entry = state["steps"]["step0_0"]
    entry["status"] = "COMPLETED_WITH_WARNINGS"
    entry["warnings_count"] = max(1, int(entry.get("warnings_count", 0)))
    entry["updated_at_utc"] = utc_now_iso()
    entry["note"] = note
    state["decisions"].append({
        "timestamp_utc": utc_now_iso(), "step": "step0_0",
        "decision": f"Superseded FAILED step0_0 with verified local counts (S-02): source={source}; integer_verification={verification}",
    })
    return save_run_state(run_dir, state)


def format_status_snapshot(run_dir: Path) -> str:
    state = load_run_state(run_dir)
    lines = [
        f"Run: {state['run_id']} | Mode: {state['execution_mode']} | Context: {state['vaccine_context']}",
        f"Updated: {state['updated_at_utc']}",
        "--- Stage 1 Steps ---",
    ]
    for sk in STAGE1_STEPS:
        e = state["steps"][sk]
        lines.append(
            f"  {sk:14s} | {e['status']:23s} | warns={e['warnings_count']} | {e.get('note', '')}"
        )
    s2_non_pending = [sk for sk in STAGE2_STEPS if state["steps"][sk]["status"] != "PENDING"]
    if not s2_non_pending:
        lines.append(f"--- Stage 2: 0/{len(STAGE2_STEPS)} started (all PENDING) ---")
    else:
        s2_counts: Dict[str, int] = {}
        for sk in STAGE2_STEPS:
            st = state["steps"][sk]["status"]
            s2_counts[st] = s2_counts.get(st, 0) + 1
        summary_str = ", ".join(f"{k}={v}" for k, v in sorted(s2_counts.items()))
        lines.append(f"--- Stage 2 ({summary_str}) ---")
        for sk in s2_non_pending:
            e = state["steps"][sk]
            lines.append(
                f"  {sk:14s} | {e['status']:23s} | warns={e['warnings_count']} | {e.get('note', '')}"
            )
    recent_dec = (state.get("decisions") or [])[-3:]
    if recent_dec:
        lines.append("--- Recent Decisions ---")
        for d in recent_dec:
            lines.append(f"  [{d.get('step')}] {d.get('decision')}")
    return "\n".join(lines)


def write_stage1_handoff(run_dir: Path) -> Dict[str, Any]:
    """
    Export <run_dir>/stage1_handoff.json summarizing Stage 1 target sets and gate readiness.
    Refuses to mark 'CLEAN' if any Stage 1 step is STALE or FAILED.
    """
    state = load_run_state(run_dir)
    metrics_dir = run_dir / "metrics"
    tables_dir = run_dir / "tables"

    unresolved_warnings: List[str] = []
    for sk in STAGE1_STEPS:
        mpath = state["steps"][sk].get("metrics_path")
        p = Path(mpath) if mpath else (metrics_dir / f"{sk}_metrics.json")
        if p.exists():
            try:
                md = json.loads(p.read_text(encoding="utf-8"))
                for w in md.get("warnings") or []:
                    unresolved_warnings.append(f"[{sk}] {w}")
            except Exception:
                pass

    m14_path = metrics_dir / "step1_4_metrics.json"
    m14: Dict[str, Any] = {}
    if m14_path.exists():
        try:
            m14 = json.loads(m14_path.read_text(encoding="utf-8"))
        except Exception:
            m14 = {}

    ann = m14.get("annotation_stats") or {}
    v_ctx = (m14.get("inputs") or {}).get("vaccine_context") or state.get("vaccine_context", "cancer_taa")

    # step0_0 == SKIPPED or COMPLETED_WITH_WARNINGS is intentionally non-blocking
    # when step1_1..step1_4 are completed.
    statuses = {sk: state["steps"][sk]["status"] for sk in STAGE1_STEPS}
    has_bad = any(st in ("STALE", "FAILED") for st in statuses.values())
    has_missing = any(statuses[sk] in ("PENDING", "AWAITING_USER_GATE") for sk in ("step0_0", "step1_1", "step1_2", "step1_3", "step1_4"))

    if has_bad:
        run_state_status = "BLOCKED_STALE_OR_FAILED"
    elif has_missing:
        run_state_status = "INCOMPLETE"
    elif unresolved_warnings:
        run_state_status = "CLEAN_WITH_WARNINGS"
    else:
        run_state_status = "CLEAN"

    combined_fasta = str(tables_dir / "step1_4_target_proteins.fasta")
    tier1_fasta = str(tables_dir / "step1_4_tier1_surface_targets.fasta")
    tier2_fasta = str(tables_dir / "step1_4_tier2_secreted_targets.fasta")
    tier3_new = tables_dir / "step1_4_excluded_tier3_membrane_unverified.csv"
    tier3_compat = tables_dir / "step1_4_excluded_peripheral_membrane.csv"
    excluded_tier3_csv = str(tier3_new if tier3_new.exists() else tier3_compat)
    # S-03: recommended handoff is ALWAYS the combined Tier1+Tier2 FASTA
    # (B-09 include-secreted default). Labelling Tier-1-only as recommended
    # for senolytic silently dropped 330 secreted/SASP targets on GSE268487.
    recommended_fasta = combined_fasta
    if state.get("vaccine_context") != v_ctx:
        sync_vaccine_context(run_dir, v_ctx)  # S-04 label correction

    handoff = {
        "generated_at_utc": utc_now_iso(),
        "run_id": state["run_id"],
        "vaccine_context": v_ctx,
        "run_state_status": run_state_status,
        "step_statuses": statuses,
        "targets": {
            "recommended_fasta": recommended_fasta,
            "combined_handoff_fasta": combined_fasta,
            "tier1_surface_fasta": tier1_fasta,
            "tier2_secreted_fasta": tier2_fasta,
            "excluded_tier3_csv": excluded_tier3_csv,
            "tier1_count": int(ann.get("tier1_surface_count", 0)),
            "tier2_count": int(ann.get("tier2_secreted_count", 0)),
            "excluded_tier3_count": int(ann.get("excluded_tier3_peripheral_count", 0)),
            "exported_total": int(ann.get("fasta_sequences_exported", 0)),
        },
        "unresolved_warnings": unresolved_warnings,
    }
    write_json_atomic(run_dir / "stage1_handoff.json", handoff)
    return handoff


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Manage persistent Stage 1 run_state.json & RUN_PROGRESS.md",
        epilog=EXIT_CODE_EPILOG + " For --status: 1 if any step is "
        "STALE/FAILED (BLOCKED_STALE_OR_FAILED), else 3 if any step is "
        "AWAITING_USER_GATE, else 0.",
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory")
    parser.add_argument("--status", action="store_true", help="Print concise ~15-25 line run status snapshot")
    parser.add_argument("--set-mode", choices=["guided", "autopilot"], help="Set orchestration mode")
    parser.add_argument("--set-context", choices=list(VALID_VACCINE_CONTEXTS), help="Set host vaccine context")
    parser.add_argument("--record-decision", default=None, help="Record a user/agent decision")
    parser.add_argument("--step", default="general", help="Step key associated with --record-decision")
    parser.add_argument("--no-propagate-stale", action="store_true", help="Do not propagate STALE on decision")
    parser.add_argument("--update-step", default=None, help="Update status of a Stage 1/2 step key")
    parser.add_argument("--set-status", default=None, choices=list(ALLOWED_STATUSES), help="Status for --update-step")
    parser.add_argument("--note", default="", help="Optional note for --update-step")
    parser.add_argument("--mark-workaround", default=None, help="Transition a step (e.g. FAILED) to COMPLETED_WITH_WARNINGS after verifying artifacts")
    parser.add_argument("--reason", default="", help="Reason note for --mark-workaround")
    parser.add_argument("--artifacts", default="", help="Comma-separated artifact file paths to verify for --mark-workaround")
    parser.add_argument("--write-handoff", action="store_true", help="Generate stage1_handoff.json")
    parser.add_argument("--supersede-step0-local-counts", action="store_true",
                        help="S-02: supersede FAILED step0_0 with verified local counts (requires --counts-source and --integer-verification; step1_1 must be completed)")
    parser.add_argument("--counts-source", default="", help="Local counts provenance for --supersede-step0-local-counts")
    parser.add_argument("--integer-verification", default="", help="How integer raw counts were verified, for --supersede-step0-local-counts")
    args = parser.parse_args(argv)

    run_dir = Path(args.run_dir)
    if args.set_mode:
        set_mode(run_dir, args.set_mode)
    if args.set_context:
        set_context(run_dir, args.set_context)
    if args.update_step:
        if not args.set_status:
            raise ValueError("--set-status is required when --update-step is provided.")
        update_step_state(run_dir, args.update_step, args.set_status, note=args.note)
    if args.mark_workaround:
        artifact_list = [x.strip() for x in str(args.artifacts or "").split(",") if x.strip()]
        try:
            mark_workaround(run_dir, args.mark_workaround, args.reason, artifact_list)
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
    if args.record_decision:
        record_decision(run_dir, args.step, args.record_decision, propagate_stale=not args.no_propagate_stale)
    if args.supersede_step0_local_counts:
        try:
            supersede_step0_with_local_counts(run_dir, args.counts_source, args.integer_verification)
            print("[run_state] step0_0 superseded with verified local counts (COMPLETED_WITH_WARNINGS).")
        except ValueError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1
    if args.write_handoff:
        handoff = write_stage1_handoff(run_dir)
        print(f"Handoff written: {run_dir / 'stage1_handoff.json'} (status={handoff['run_state_status']})")
    if args.status or not any(
        [args.set_mode, args.set_context, args.update_step, args.mark_workaround, args.record_decision, args.write_handoff, args.supersede_step0_local_counts]
    ):
        print(format_status_snapshot(run_dir))
        # B-16: --status exit code reflects pipeline state so set -e
        # orchestration cannot proceed past a blocked/awaiting run.
        # BLOCKED (STALE/FAILED) = 1 takes precedence over AWAITING = 3.
        state = load_run_state(run_dir)
        statuses = [str((v or {}).get("status") or "") for v in state["steps"].values()]
        if any(s in ("STALE", "FAILED") for s in statuses):
            return EXIT_FAIL
        if any(s == "AWAITING_USER_GATE" for s in statuses):
            return EXIT_AWAITING
        return EXIT_OK
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
