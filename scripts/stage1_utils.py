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

import numpy as np
import pandas as pd

VALID_VACCINE_CONTEXTS: tuple[str, ...] = ("cancer_taa", "senolytic", "host_surfaceome")


class CountValidationError(ValueError):
    """Raised when a count matrix is not valid raw integer counts.

    Carries the computed ``stats`` dict so callers can stamp the failure
    into metrics/run_state instead of losing the evidence.
    """

    def __init__(self, message: str, stats: Dict[str, Any]):
        super().__init__(message)
        self.stats = stats


def validate_raw_count_matrix(
    counts_df: pd.DataFrame,
    *,
    allow_non_integer: bool = False,
    context: str = "count matrix",
) -> tuple[pd.DataFrame, Dict[str, Any]]:
    """Validate that ``counts_df`` holds raw integer counts; fail closed.

    DESeq2's negative-binomial mean-variance model, size factors and
    dispersion shrinkage assume raw integer counts proportional to
    sequencing depth. FPKM/TPM/normalized values have already divided out
    library size (FPKM also gene length); silently rounding them destroys
    low-expression signal and fabricates dispersion, invalidating every
    downstream p-value. This gate therefore refuses non-integer input
    unless the researcher explicitly opts in with ``allow_non_integer``
    (for fractional estimated counts, e.g. Salmon/tximport), in which case
    values are rounded and the returned stats stamp the run as
    non-publication. Missing/non-numeric, infinite and negative cells are
    fatal even with the override: a missing value is "not measured", not
    a measured zero, and is never imputed.

    Returns ``(int_counts_df, stats)``. Raises :class:`CountValidationError`.
    """
    numeric = counts_df.apply(pd.to_numeric, errors="coerce")
    values = numeric.to_numpy(dtype=float)
    finite = np.isfinite(values)
    missing_cells = int(np.isnan(values).sum())
    infinite_cells = int((~finite & ~np.isnan(values)).sum())
    negative_cells = int((values[finite] < 0).sum()) if finite.any() else 0
    deviation = np.zeros_like(values)
    deviation[finite] = np.abs(values[finite] - np.round(values[finite]))
    non_integer_mask = finite & (deviation > 1e-6)
    non_integer_cells = int(non_integer_mask.sum())
    nonzero_cells = int((finite & (values != 0)).sum())
    col_sums = np.nansum(np.where(finite, values, 0.0), axis=0) if values.size else np.array([])
    median_col_sum = float(np.median(col_sums)) if col_sums.size else 0.0
    # Advisory only: TPM columns sum to ~1e6 by construction. Integer TPM
    # rounded upstream is undetectable here, and shallow raw libraries can
    # legitimately sum near 1e6, so this never fails a matrix by itself.
    suspected_tpm = bool(
        col_sums.size and np.all(np.abs(col_sums - 1e6) / 1e6 < 0.01)
    )
    examples: list[Dict[str, Any]] = []
    if non_integer_cells:
        rows, cols = np.nonzero(non_integer_mask)
        for r, c in list(zip(rows, cols))[:5]:
            examples.append(
                {
                    "gene": str(numeric.index[r]),
                    "sample": str(numeric.columns[c]),
                    "value": float(values[r, c]),
                }
            )
    stats: Dict[str, Any] = {
        "was_integer_matrix": non_integer_cells == 0,
        "non_integer_cells": non_integer_cells,
        "non_integer_fraction_nonzero": (
            round(non_integer_cells / nonzero_cells, 6) if nonzero_cells else 0.0
        ),
        "missing_or_non_numeric_cells": missing_cells,
        "infinite_cells": infinite_cells,
        "negative_cells": negative_cells,
        "nan_cells_filled": 0,
        "allow_non_integer_counts": bool(allow_non_integer),
        "counts_rounded": False,
        "non_publication": False,
        "suspected_tpm": suspected_tpm,
        "median_column_sum": median_col_sum,
        "max_fractional_deviation": (
            float(deviation[non_integer_mask].max()) if non_integer_cells else 0.0
        ),
        "non_integer_examples": examples,
    }
    problems: list[str] = []
    if missing_cells:
        problems.append(
            f"{missing_cells} missing/non-numeric cell(s) (never imputed to zero: "
            "a missing value is not a measured zero)"
        )
    if infinite_cells:
        problems.append(f"{infinite_cells} infinite cell(s)")
    if negative_cells:
        problems.append(f"{negative_cells} negative value(s)")
    if problems:
        raise CountValidationError(
            f"Invalid {context}: " + "; ".join(problems)
            + ". Raw non-negative integer counts are required.",
            stats,
        )
    if non_integer_cells and not allow_non_integer:
        hint = (
            " Column sums are ~1e6, consistent with TPM."
            if suspected_tpm
            else " This pattern is consistent with FPKM/TPM/normalized values."
        )
        raise CountValidationError(
            f"Invalid {context}: {non_integer_cells} non-integer cell(s) "
            f"({stats['non_integer_fraction_nonzero']:.2%} of non-zero cells; "
            f"examples: {examples}).{hint} DESeq2 requires raw integer counts; "
            "normalized values must not be rounded and analysed as counts. "
            "Provide raw counts, or pass --allow-non-integer-counts to round "
            "fractional estimated counts with outputs stamped non-publication.",
            stats,
        )
    if non_integer_cells:
        stats["counts_rounded"] = True
        stats["non_publication"] = True
        return numeric.round().astype(int), stats
    return numeric.astype(int), stats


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
    error_class: str = "",
    phase: str = "",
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
        "error_class": str(error_class or (extra or {}).get("error_class") or "code"),
        "phase": str(phase or (extra or {}).get("phase") or ""),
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


# Columns that describe the experimental condition itself (or a deterministic
# relabelling of it) can never be a donor/pairing/blocking variable: using
# one as a pairing column or covariate is collinear with condition (B-10/B-12).
_CONDITION_DESCRIPTOR_NAMES = {
    "condition", "group", "treatment", "tissue", "source_name", "source",
    "diagnosis", "disease", "disease_status", "phenotype", "sample_type",
    "cell_type", "organ", "genotype", "status", "arm", "cohort_group",
}
_CONDITION_LIKE_PAT = re.compile(
    r"^(condition|group|treatment|diagnosis|disease|phenotype|sample_type|arm)(_|$)", re.I
)


def _is_deterministic_alias(a: pd.Series, b: pd.Series) -> bool:
    """True when columns a and b induce the identical sample partition.

    Each level of a co-occurs with exactly one level of b and vice versa,
    so a is a relabelling of b (e.g. tissue tumor/normal vs condition
    cancer/normal) and carries no independent pairing information.
    """
    pairs = pd.DataFrame({"a": a.astype(str).str.strip(), "b": b.astype(str).str.strip()})
    pairs = pairs[(pairs["a"] != "") & (pairs["b"] != "")]
    if pairs.empty or pairs["a"].nunique() < 2:
        return False
    return bool(
        (pairs.groupby("a")["b"].nunique() == 1).all()
        and (pairs.groupby("b")["a"].nunique() == 1).all()
    )


def detect_candidate_pairing_columns(
    meta_df: pd.DataFrame,
    sample_col: str,
    condition_col: str | None = None,
) -> List[Dict[str, Any]]:
    """
    Inspect metadata columns for candidate donor/patient/batch pairing variables.
    Returns structured summary with paired_donors vs singleton_donors counts.

    Condition-descriptor columns (tissue, source_name, diagnosis, ...) and
    columns that are deterministic aliases (identical partition) of the
    condition/group column are excluded: they are the condition under
    another name, not a pairing variable (B-10 evidence, Step 0.0).
    """
    n_samples = len(meta_df)
    if n_samples < 4:
        return []

    # Resolve the condition column: explicit, else a condition-like name.
    cond_col = condition_col if condition_col in meta_df.columns else None
    if cond_col is None:
        for col in meta_df.columns:
            if str(col).lower() in {"condition", "group", "treatment"}:
                cond_col = col
                break
    # Reference partitions a candidate must not merely relabel: the
    # condition column plus any condition-descriptor column present.
    alias_refs = [
        c for c in meta_df.columns
        if c == cond_col or str(c).lower() in _CONDITION_DESCRIPTOR_NAMES
        or _CONDITION_LIKE_PAT.search(str(c))
    ]

    candidates: List[Dict[str, Any]] = []
    name_pat = re.compile(r"(patient|donor|subject|pair|individual|case_id|batch|replicate)", re.I)

    for col in meta_df.columns:
        if col == sample_col or col == cond_col or col.lower() in {"title", "sample_id"}:
            continue
        if str(col).lower() in _CONDITION_DESCRIPTOR_NAMES or _CONDITION_LIKE_PAT.search(str(col)):
            continue
        if any(ref != col and _is_deterministic_alias(meta_df[col], meta_df[ref])
               for ref in alias_refs):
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

        if cond_col and cond_col in meta_df.columns:
            ct = pd.crosstab(vals, meta_df.loc[vals.index, cond_col].astype(str).str.strip())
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
