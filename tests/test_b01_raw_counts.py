"""B-01: FPKM/TPM must never be silently rounded into DESeq2 raw counts."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from stage1_utils import CountValidationError, validate_raw_count_matrix

REPO = Path(__file__).resolve().parents[1]


def test_integer_valued_floats_pass():
    df = pd.DataFrame({"S1": [50.0, 0.0], "S2": [46.0, 3.0]})
    out, stats = validate_raw_count_matrix(df)
    assert stats["was_integer_matrix"] is True
    assert out.values.tolist() == [[50, 46], [0, 3]]


def test_fpkm_like_non_integer_fails_closed():
    df = pd.DataFrame({"S1": [684.93, 1.25], "S2": [630.14, 0.75]})
    with pytest.raises(CountValidationError, match="non-integer"):
        validate_raw_count_matrix(df)


def test_tolerance_boundary():
    ok = pd.DataFrame({"S1": [50.0000001]})
    validate_raw_count_matrix(ok)  # within 1e-6 representation tolerance
    bad = pd.DataFrame({"S1": [50.001]})
    with pytest.raises(CountValidationError):
        validate_raw_count_matrix(bad)


@pytest.mark.parametrize("value", [np.nan, np.inf, -1.0, "not_a_number"])
def test_missing_infinite_negative_text_always_fatal_even_with_override(value):
    df = pd.DataFrame({"S1": [10.0, value], "S2": [12.0, 9.0]})
    with pytest.raises(CountValidationError):
        validate_raw_count_matrix(df, allow_non_integer=True)


def test_override_rounds_but_stamps_non_publication():
    df = pd.DataFrame({"S1": [10.4, 0.6], "S2": [12.5, 9.49]})
    out, stats = validate_raw_count_matrix(df, allow_non_integer=True)
    assert stats["counts_rounded"] is True
    assert stats["non_publication"] is True
    assert stats["nan_cells_filled"] == 0
    assert out["S1"].tolist() == [10, 1]


def test_tpm_like_column_sums_flagged_advisory():
    df = pd.DataFrame({"S1": [600000, 400000], "S2": [500000, 500000]})
    _out, stats = validate_raw_count_matrix(df)
    assert stats["suspected_tpm"] is True


def _write_counts(path, non_integer):
    rows = ["GeneID,S1,S2,S3,S4,S5,S6"]
    for i in range(200):
        vals = [50 + (i % 7)] * 6
        if non_integer:
            vals = [v + 0.37 for v in vals]
        rows.append(f"{1000+i}," + ",".join(str(v) for v in vals))
    path.write_text("\n".join(rows) + "\n")
    meta = path.parent / "meta.csv"
    meta.write_text("sample_id,condition\nS1,case\nS2,case\nS3,case\nS4,control\nS5,control\nS6,control\n")
    return meta


def _run_ingest(tmp_path, non_integer, extra=()):
    counts = tmp_path / "counts.csv"
    meta = _write_counts(counts, non_integer)
    run_dir = tmp_path / "run"
    proc = subprocess.run(
        [sys.executable, str(REPO / "scripts/01_ingest_clean.py"),
         "--counts", str(counts), "--metadata", str(meta),
         "--run-dir", str(run_dir), *extra],
        capture_output=True, text=True,
    )
    return proc, run_dir


def test_ingest_cli_fpkm_exits_nonzero_no_cleaned_counts(tmp_path):
    proc, run_dir = _run_ingest(tmp_path, non_integer=True)
    assert proc.returncode != 0
    assert "non-integer" in (proc.stdout + proc.stderr)
    assert not list(run_dir.rglob("step1_1_cleaned_counts.csv"))
    metrics = json.loads((run_dir / "metrics/step1_1_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED"


def test_ingest_cli_integer_passes(tmp_path):
    proc, run_dir = _run_ingest(tmp_path, non_integer=False)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert list(run_dir.rglob("step1_1_cleaned_counts.csv"))


def test_ingest_cli_override_warns_and_stamps(tmp_path):
    proc, run_dir = _run_ingest(tmp_path, non_integer=True,
                                 extra=("--allow-non-integer-counts",))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    metrics = json.loads((run_dir / "metrics/step1_1_metrics.json").read_text())
    assert metrics["qc_status"] == "WARN"
    assert metrics["data_integrity"]["non_publication"] is True
