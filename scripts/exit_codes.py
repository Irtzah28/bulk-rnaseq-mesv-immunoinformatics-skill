#!/usr/bin/env python3
"""Canonical exit-code / status discipline for every pipeline script (B-16).

Exit-code standard (also documented in README.md and SKILL.md):

  0  PASS / WARN / CONDITIONAL completed. The step finished and downstream
     orchestration may proceed (WARN/CONDITIONAL caveats are in metrics).
  1  FAIL / FAILED / error. The step did not produce a usable result for
     pipeline progression -- including zero candidates passing a safety or
     screening gate, zero genes retained, and zero DEGs at the chosen
     thresholds. Metrics are still written before exiting.
  2  Validation / identity / input errors, where a script already used 2
     (e.g. docking identity mismatch, empty Stage 2.1a handoff, report
     builder required metrics missing/corrupt). Existing 2s are kept.
  3  AWAITING external/user gate: the export/prepare half of a two-phase
     step completed and a researcher action is required before the step can
     finish. Awaiting is NOT success: ``set -e`` orchestration must stop
     and resume with the ingest invocation, it must not proceed downstream.

Unknown/unrecognised statuses are never treated as success (exit 1, badge
``unknown``): a status this module does not know cannot be pass-styled.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable, Sequence

EXIT_OK = 0
EXIT_FAIL = 1
EXIT_VALIDATION = 2
EXIT_AWAITING = 3
# Back-compat alias used by stage2_gate_renderer (B-11).
EXIT_AWAITING_EXTERNAL_GATE = EXIT_AWAITING
EXIT_ERROR = EXIT_VALIDATION

EXIT_CODE_EPILOG = (
    "Exit codes: 0=PASS/WARN/CONDITIONAL completed; 1=FAIL/FAILED/error "
    "(incl. zero candidates passing a gate); 2=validation/identity/input "
    "error where already used; 3=AWAITING external/user gate (export done, "
    "researcher action required -- not success for set -e orchestration)."
)

_OK_STATUSES = {
    "PASS", "WARN", "WARNING", "CONDITIONAL", "COMPLETED",
    "COMPLETED_WITH_WARNINGS", "READY", "SKIPPED",
}
_FAIL_PREFIXES = ("FAIL", "BLOCKED", "NOT_EVALUATED", "ERROR", "EMPTY_")


def _norm(status: Any) -> str:
    return str(status or "").strip().upper()


def exit_code_for_status(status: Any) -> int:
    """Map a qc/run status string to the standard exit code.

    AWAITING* -> 3; PASS/WARN/CONDITIONAL*/COMPLETED* -> 0;
    FAIL*/FAILED/NOT_EVALUATED/BLOCKED*/unknown/empty -> 1.
    """
    s = _norm(status)
    if s.startswith("AWAITING"):
        return EXIT_AWAITING
    if s in _OK_STATUSES or s.startswith("CONDITIONAL") or s.startswith("PASS"):
        return EXIT_OK
    # FAIL*, FAILED, BLOCKED*, NOT_EVALUATED, STALE, UNKNOWN, "" and every
    # unrecognised status fail closed.
    return EXIT_FAIL


def resolve_badge(qc_raw: Any, warnings_list: Sequence[Any] | None = None) -> tuple[str, str]:
    """Explicit status -> (badge_css_class, badge_text) mapping (B-16).

    Classes: pass | warn | fail | awaiting | stale | unknown. Unknown,
    awaiting, stale and failed statuses are never pass-styled, regardless
    of whether the warnings list is empty.
    """
    qc = _norm(qc_raw)
    warnings = list(warnings_list or [])
    if qc.startswith("AWAITING"):
        return "awaiting", qc
    if qc == "STALE":
        return "stale", "STALE"
    if qc.startswith(_FAIL_PREFIXES):
        return "fail", qc
    if qc == "PASS":
        return ("warn", "PASS (WARN)") if warnings else ("pass", "PASS")
    if qc in ("WARN", "WARNING", "COMPLETED_WITH_WARNINGS"):
        return "warn", "WARN"
    if qc.startswith("CONDITIONAL"):
        return "warn", qc
    if qc in ("COMPLETED", "READY"):
        return ("warn", "PASS (WARN)") if warnings else ("pass", qc)
    # UNKNOWN / INFO / empty / anything unrecognised.
    return "unknown", qc or "UNKNOWN"


def run_state_problem_steps(
    run_dir: Path, step_prefixes: Iterable[str] = ("step",)
) -> tuple[list[str], list[str], list[str], str | None]:
    """Read run_state.json once for report banners.

    Returns (stale_or_failed, awaiting, waived_or_other, corrupt_error).
    Entries are ``"step_key (STATUS)"`` strings. A corrupt run_state.json
    is reported, never silently ignored.
    """
    path = Path(run_dir) / "run_state.json"
    if not path.exists():
        return [], [], [], None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        steps = data.get("steps") or {}
        if not isinstance(steps, dict):
            raise ValueError("run_state.json 'steps' is not an object")
    except Exception as exc:
        return [], [], [], f"run_state.json is corrupt/unreadable: {exc}"
    decisions_txt = " ".join(
        str(d.get("decision") or "") for d in (data.get("decisions") or [])
        if isinstance(d, dict)
    ).lower()
    bad: list[str] = []
    awaiting: list[str] = []
    for sk, sv in steps.items():
        if not any(str(sk).startswith(p) for p in step_prefixes):
            continue
        status = _norm((sv or {}).get("status") if isinstance(sv, dict) else "")
        if status in ("STALE", "FAILED") and f"waive {sk}".lower() not in decisions_txt:
            bad.append(f"{sk} ({status})")
        elif status == "AWAITING_USER_GATE":
            awaiting.append(f"{sk} ({status})")
    return sorted(bad), sorted(awaiting), [], None


def run_state_step_statuses(run_dir: Path) -> dict[str, str]:
    """step_key -> STATUS from run_state.json ({} if absent/corrupt)."""
    path = Path(run_dir) / "run_state.json"
    if not path.exists():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        steps = data.get("steps") or {}
        return {
            str(k): _norm((v or {}).get("status"))
            for k, v in steps.items() if isinstance(v, dict)
        }
    except Exception:
        return {}


def stale_metrics_reasons(
    metric_files: Sequence[Path],
    step_keys: Sequence[str],
    outputs_list: Sequence[Sequence[str]],
    run_dir: Path,
    grace_seconds: float = 2.0,
) -> list[str]:
    """Detect stale metrics beyond run_state flags, where detectable.

    A step's metrics are stale when (a) an earlier step's metrics file was
    regenerated after this step's metrics (upstream rerun), or (b) one of
    this step's own listed output files is newer than its metrics file.
    Returns human-readable reason strings for the report banner.
    """
    reasons: list[str] = []
    mtimes: list[float] = []
    for mf in metric_files:
        try:
            mtimes.append(Path(mf).stat().st_mtime)
        except OSError:
            mtimes.append(0.0)
    for i, (mf, key) in enumerate(zip(metric_files, step_keys)):
        for j in range(i):
            if mtimes[j] > mtimes[i] + grace_seconds:
                reasons.append(
                    f"{key}: metrics ({Path(mf).name}) predate upstream "
                    f"{step_keys[j]} metrics -- upstream was rerun after this step"
                )
                break
        for raw in outputs_list[i] if i < len(outputs_list) else []:
            p = Path(str(raw))
            cand = p if p.is_absolute() else Path(run_dir) / p
            if not cand.exists():
                cand = Path(run_dir) / "tables" / p.name
            try:
                if cand.exists() and cand.stat().st_mtime > mtimes[i] + grace_seconds:
                    reasons.append(
                        f"{key}: output {cand.name} is newer than metrics "
                        f"({Path(mf).name})"
                    )
                    break
            except OSError:
                continue
    return reasons


def report_integrity_banner(
    run_dir: Path,
    step_prefixes: Iterable[str],
    metric_files: Sequence[Path] = (),
    step_keys: Sequence[str] = (),
    outputs_list: Sequence[Sequence[str]] = (),
) -> str:
    """HTML banner for stale/failed/awaiting/corrupt run state (B-16).

    Empty string when everything is clean. Awaiting/stale/failed steps are
    bannered, never silently compiled as if current; the report builder
    still exits 0 for stale/awaiting (the report itself succeeded).
    """
    import html as _html

    bad, awaiting, _other, corrupt = run_state_problem_steps(run_dir, step_prefixes)
    stale_reasons = stale_metrics_reasons(
        metric_files, step_keys, outputs_list, Path(run_dir))
    parts: list[str] = []
    if corrupt:
        parts.append(
            f"<strong>Run-State Integrity Warning:</strong> {_html.escape(corrupt)}. "
            "Step states could not be verified; treat badges as unverified.")
    if bad:
        parts.append(
            "<strong>Run-State Integrity Warning:</strong> the following step(s) "
            "are <code>STALE</code> or <code>FAILED</code> in "
            f"<code>run_state.json</code>: <code>{_html.escape(', '.join(bad))}</code>. "
            "Their metrics below may not reflect current inputs. Re-run "
            "stale/failed steps or record an explicit waiver in "
            "<code>run_state.py</code>.")
    if awaiting:
        parts.append(
            "<strong>Awaiting External/User Gate:</strong> the following step(s) "
            "are <code>AWAITING_USER_GATE</code> (export done, researcher action "
            f"required): <code>{_html.escape(', '.join(awaiting))}</code>. "
            "Awaiting is not a completed result.")
    if stale_reasons:
        items = "".join(f"<li>{_html.escape(r)}</li>" for r in stale_reasons)
        parts.append(
            "<strong>Stale Metrics Warning:</strong> metrics predate newer "
            f"upstream/output files:<ul>{items}</ul>")
    if not parts:
        return ""
    return '<div class="warn-box">' + "<br/>".join(parts) + "</div>"
