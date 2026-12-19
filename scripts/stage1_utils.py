#!/usr/bin/env python3
"""
Shared Stage 1 Utilities:
  - Atomic JSON/text writes (Windows-safe with spaces in path)
  - Input-aware config_hash + execution_telemetry builder
  - Reproducibility manifest collector (run_manifest.json)
  - Metadata candidate pairing / batch column detector
  - Strict host-derived vaccine context constants
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import platform
import re
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence

import pandas as pd

VALID_VACCINE_CONTEXTS: tuple[str, ...] = ("cancer_taa", "senolytic", "host_surfaceome")


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write_text_atomic(path: Path, text: str, encoding: str = "utf-8") -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp_path.write_text(text, encoding=encoding)
    os.replace(tmp_path, path)


def write_json_atomic(path: Path, payload: Any, indent: int = 2) -> None:
    write_text_atomic(path, json.dumps(payload, indent=indent, ensure_ascii=False), encoding="utf-8")


def sha256_file(path: Path | str) -> str:
    p = Path(path)
    if not p.exists() or not p.is_file():
        return ""
    h = hashlib.sha256()
    with p.open("rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _normalize_cli_value(val: Any) -> Any:
    if isinstance(val, Path):
        return str(val)
    if isinstance(val, (list, tuple)):
        return [_normalize_cli_value(x) for x in val]
    if isinstance(val, dict):
        return {str(k): _normalize_cli_value(v) for k, v in sorted(val.items())}
    return val


def compute_config_hash(
    cli_args: Dict[str, Any],
    input_files: Sequence[Path | str] = (),
) -> str:
    """Compute SHA-256 hash over normalized CLI args AND SHA-256 digests of direct upstream inputs."""
    norm_args = {
        str(k): _normalize_cli_value(v)
        for k, v in sorted(cli_args.items())
        if k != "run_dir"
    }
    input_records = []
    seen: set[str] = set()
    for raw_p in input_files:
        if not raw_p:
            continue
        p = Path(raw_p)
        key = str(p)
        if key in seen:
            continue
        seen.add(key)
        input_records.append({"name": p.name, "sha256": sha256_file(p)})

    payload = json.dumps({"cli_args": norm_args, "inputs": input_records}, sort_keys=True)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def build_execution_telemetry(
    started_at_utc: str,
    ended_at_utc: str,
    elapsed_seconds: float,
    cli_args: Dict[str, Any],
    warnings: Sequence[str],
    fallbacks_used: Sequence[str],
    input_files: Sequence[Path | str] = (),
) -> Dict[str, Any]:
    return {
        "started_at_utc": started_at_utc,
        "ended_at_utc": ended_at_utc,
        "elapsed_seconds": round(float(elapsed_seconds), 4),
        "cli_args": _normalize_cli_value(cli_args),
        "warnings": [str(w) for w in warnings],
        "fallbacks_used": [str(f) for f in fallbacks_used],
        "config_hash": compute_config_hash(cli_args, input_files),
    }


def write_failure_metrics(
    run_dir: Path,
    step_key: str,
    step_name: str,
    error_message: str,
    started_at_utc: str,
    elapsed_seconds: float,
    cli_args: Dict[str, Any],
    error_url: str = "",
    extra: Dict[str, Any] | None = None,
) -> Path:
    """
    Write structured failure metrics JSON (`qc_status: "FAILED"`) and mark `run_state.json`
    as FAILED before a step exits non-zero.
    """
    metrics_dir = run_dir / "metrics"
    metrics_dir.mkdir(parents=True, exist_ok=True)
    metrics_path = metrics_dir / f"{step_key}_metrics.json"
    ended_at = utc_now_iso()
    telemetry = build_execution_telemetry(
        started_at_utc=started_at_utc,
        ended_at_utc=ended_at,
        elapsed_seconds=elapsed_seconds,
        cli_args=cli_args,
        warnings=[str(error_message)],
        fallbacks_used=[],
        input_files=[],
    )
    payload: Dict[str, Any] = {
        "step": step_name,
        "qc_status": "FAILED",
        "error_message": str(error_message),
        "error_url": str(error_url),
        "elapsed_seconds": round(float(elapsed_seconds), 4),
        "warnings": [str(error_message)],
        "execution_telemetry": telemetry,
    }
    if extra:
        payload.update(extra)
    write_json_atomic(metrics_path, payload)
    try:
        from run_state import update_step_state

        update_step_state(
            run_dir,
            step_key,
            "FAILED",
            config_hash=telemetry["config_hash"],
            warnings_count=1,
            metrics_path=str(metrics_path),
            note=str(error_message)[:240],
        )
    except Exception:
        pass
    return metrics_path


def _safe_pkg_version(pkg: str) -> str:
    try:
        return importlib.metadata.version(pkg)
    except Exception:
        return "not_installed"


def _get_git_commit(repo_root: Path) -> str:
    try:
        proc = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            timeout=5,
        )
        if proc.returncode == 0:
            return proc.stdout.strip()
    except Exception:
        pass
    return ""


def collect_reproducibility_manifest(
    run_dir: Path,
    dataset_id: str = "",
    raw_inputs: Sequence[Path | str] = (),
) -> Dict[str, Any]:
    """Write/update <run_dir>/run_manifest.json with environment versions, git commit, and raw input SHA-256s."""
    manifest_path = run_dir / "run_manifest.json"
    existing: Dict[str, Any] = {}
    if manifest_path.exists():
        try:
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        except Exception:
            existing = {}

    raw_hashes = dict(existing.get("raw_input_sha256") or {})
    for raw_p in raw_inputs:
        if not raw_p:
            continue
        p = Path(raw_p)
        digest = sha256_file(p)
        if digest:
            raw_hashes[p.name] = digest

    repo_root = Path(__file__).resolve().parent.parent
    manifest = {
        "updated_at_utc": utc_now_iso(),
        "dataset_id": dataset_id or existing.get("dataset_id", ""),
        "python_version": platform.python_version(),
        "platform": platform.platform(),
        "git_commit": _get_git_commit(repo_root) or existing.get("git_commit", ""),
        "packages": {
            "pydeseq2": _safe_pkg_version("pydeseq2"),
            "pandas": _safe_pkg_version("pandas"),
            "numpy": _safe_pkg_version("numpy"),
            "scipy": _safe_pkg_version("scipy"),
            "requests": _safe_pkg_version("requests"),
            "matplotlib": _safe_pkg_version("matplotlib"),
        },
        "raw_input_sha256": raw_hashes,
    }
    write_json_atomic(manifest_path, manifest)
    return manifest


def detect_candidate_pairing_columns(
    meta_df: pd.DataFrame,
    sample_col: str,
    condition_col: str | None = None,
) -> List[Dict[str, Any]]:
    """
    Inspect metadata columns for candidate donor/patient/batch pairing variables.
    Returns structured summary with paired_donors vs singleton_donors counts.
    """
    n_samples = len(meta_df)
    if n_samples < 4:
        return []

    candidates: List[Dict[str, Any]] = []
    name_pat = re.compile(r"(patient|donor|subject|pair|individual|case_id|batch|replicate)", re.I)

    for col in meta_df.columns:
        if col == sample_col or col == condition_col or col.lower() in {"title", "sample_id"}:
            continue
        vals = meta_df[col].dropna().astype(str).str.strip()
        vals = vals[vals != ""]
        if vals.empty:
            continue
        vc = vals.value_counts()
        n_uniq = int(len(vc))
        if not (2 <= n_uniq <= max(2, n_samples // 2) or name_pat.search(str(col))):
            continue
        if n_uniq < 2 or n_uniq == n_samples:
            continue

        if condition_col and condition_col in meta_df.columns:
            ct = pd.crosstab(vals, meta_df.loc[vals.index, condition_col].astype(str).str.strip())
            paired = int((ct.gt(0).sum(axis=1) >= 2).sum())
            singleton = int(n_uniq - paired)
        else:
            paired = int((vc >= 2).sum())
            singleton = int((vc < 2).sum())

        if paired >= 1:
            candidates.append(
                {
                    "column": str(col),
                    "unique_levels": n_uniq,
                    "paired_donors": paired,
                    "singleton_donors": singleton,
                    "sample_count": int(len(vals)),
                }
            )

    candidates.sort(key=lambda r: (-r["paired_donors"], r["singleton_donors"], r["column"]))
    return candidates
