"""B-13: IEDB fail-fast canary, failure metrics/state, partial persistence, resume."""
import json
import time
from urllib.error import URLError

import pytest

from conftest import load_script

m09 = load_script("09_epitope_prediction.py")
m12 = load_script("12_population_coverage.py")
schema = load_script("stage2_schema.py")


def _fasta(tmp_path):
    p = tmp_path / "in.fasta"
    p.write_text(">P1|GENE1\nACDEFGHIKLMNPQRSTVWYACDEFGHIK\n")
    return p


def test_09_unreachable_canary_fast_metrics_failed_state(tmp_path, monkeypatch, capsys):
    calls = []

    def dead(req, timeout=None):
        calls.append(timeout)
        raise URLError("connection closed")

    monkeypatch.setattr(m09, "urlopen", dead)
    monkeypatch.setattr(m09.time, "sleep", lambda s: None)
    run = tmp_path / "run"
    t0 = time.monotonic()
    rc = m09.main(["--input-fasta", str(_fasta(tmp_path)), "--output-dir", str(run)])
    elapsed = time.monotonic() - t0
    assert rc == 1 and elapsed < 60
    assert len(calls) == 2  # fail-fast: 2 attempts on first canary group, then stop
    assert all(t <= 20 for t in calls)  # short canary timeout, not 180s
    metrics = json.loads((run / "metrics/step2_2a_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED" and metrics["status"] == "FAILED"
    assert metrics["error_class"] == "network"
    assert metrics["phase"] == "preflight_canary"
    state = json.loads((run / "run_state.json").read_text())
    assert state["steps"]["step2_2a"]["status"] == "FAILED"
    assert state["steps"]["step2_2a"]["note"]
    out = capsys.readouterr()
    assert "Traceback" not in (out.out + out.err)


def test_09_canary_budget_configurable(tmp_path, monkeypatch):
    calls = []

    def dead(req, timeout=None):
        calls.append(timeout)
        raise URLError("down")

    monkeypatch.setattr(m09, "urlopen", dead)
    monkeypatch.setattr(m09.time, "sleep", lambda s: None)
    rc = m09.main(["--input-fasta", str(_fasta(tmp_path)), "--output-dir", str(tmp_path / "r"),
                   "--canary-timeout", "3", "--canary-attempts", "1",
                   "--canary-budget-seconds", "20"])
    assert rc == 1 and calls == [3]
    args = m09.parse_args(["--output-dir", "x"])
    assert args.canary_budget_seconds <= 120 and args.canary_timeout <= 30  # fail-fast vs ~19min original; 20s/90s calibrated to real IEDB canary latency (13s job observed)
    assert args.canary_attempts <= 3


def test_09_partial_completion_persists_and_reports(tmp_path, monkeypatch, capsys):
    monkeypatch.setattr(m09, "run_api_preflight_canary", lambda **kw: None)
    hit = m09.RawPredictionHit(
        epitope_type="MHC-I", parent_id="P1", parent_header="P1|GENE1",
        epitope="ACDEFGHIK", start=1, end=9, length=9, allele="HLA-A*02:01",
        score=0.9, percentile_rank=0.5, threshold=1.0, predictor="netmhcpan_el",
        source_table="peptide_table", segment_id="P1", parent_gene="GENE1")
    monkeypatch.setattr(m09, "predict_mhc_class_i", lambda **kw: [hit])

    def boom(**kw):
        raise m09.IEDBNetworkError("IEDB unreachable during MHC-II")

    monkeypatch.setattr(m09, "predict_mhc_class_ii", boom)
    run = tmp_path / "run"
    rc = m09.main(["--input-fasta", str(_fasta(tmp_path)), "--output-dir", str(run)])
    assert rc == 1
    metrics = json.loads((run / "metrics/step2_2a_metrics.json").read_text())
    assert metrics["error_class"] == "network" and metrics["phase"] == "mhc_ii"
    assert metrics["completed_sections"] == ["mhc_i"]
    partial = run / "tables/step2_2a_partial_predictions_raw.csv"
    assert partial.exists() and "ACDEFGHIK" in partial.read_text()
    assert metrics["partial_outputs"]
    state = json.loads((run / "run_state.json").read_text())
    assert state["steps"]["step2_2a"]["status"] == "FAILED"
    assert "Traceback" not in capsys.readouterr().err


def test_09_cache_resume_skips_api_and_rebinds_parent(tmp_path, monkeypatch):
    cache = tmp_path / "cache"
    rec1 = m09.FastaRecord(header="P1|GENE1", seq_id="P1",
                           sequence="ACDEFGHIKLMNPQRSTVWY", segment_id="P1", parent_gene="GENE1")
    resp = {"results": [{"type": "peptide_table",
                         "table_columns": [{"name": "peptide"}, {"name": "allele"},
                                           {"name": "percentile_rank"}, {"name": "score"},
                                           {"name": "start"}, {"name": "end"}],
                         "table_data": [["ACDEFGHIK", "HLA-A*02:01", 0.5, 0.9, 1, 9]]}]}
    calls = []
    monkeypatch.setattr(m09, "run_iedb_pipeline_and_poll",
                        lambda *a, **kw: calls.append(1) or resp)
    kw = dict(alleles=["HLA-A*02:01"], length_range=(9, 9), predictor="netmhcpan_el",
              max_percentile_rank=1.0, timeout=5, max_wait_seconds=30,
              cache_dir=cache, no_cache=False)
    _, hits1 = m09._predict_single_mhc_i(1, 1, rec1, **kw)
    assert len(hits1) == 1 and len(calls) == 1
    # Same sequence, different parent: cache keyed by seq+params, hits rebound.
    rec2 = m09.FastaRecord(header="P2|GENE2", seq_id="P2",
                           sequence=rec1.sequence, segment_id="P2", parent_gene="GENE2")
    monkeypatch.setattr(m09, "run_iedb_pipeline_and_poll",
                        lambda *a, **kw: (_ for _ in ()).throw(AssertionError("API re-queried")))
    _, hits2 = m09._predict_single_mhc_i(1, 1, rec2, **kw)
    assert hits2[0].parent_id == "P2" and hits2[0].parent_gene == "GENE2"
    # Different params -> different cache key -> API queried again.
    monkeypatch.setattr(m09, "run_iedb_pipeline_and_poll",
                        lambda *a, **kw: calls.append(1) or resp)
    m09._predict_single_mhc_i(1, 1, rec1, **{**kw, "max_percentile_rank": 0.1})
    assert len(calls) == 2


def test_error_classification():
    assert schema.classify_failure_error(URLError("x")) == "network"
    assert schema.classify_failure_error(TimeoutError("x")) == "network"
    assert schema.classify_failure_error(
        RuntimeError("Preflight canary failed for MHC-I: no output tables parsed")) == "schema"
    assert schema.classify_failure_error(
        RuntimeError("IEDB API did not return a result_id: {}")) == "schema"
    assert schema.classify_failure_error(ValueError("bad shift")) == "code"
    assert schema.classify_failure_error(KeyError("x")) == "code"


def _master(tmp_path):
    run = tmp_path / "run"
    (run / "tables").mkdir(parents=True)
    (run / "tables/step2_2c_master_selected_epitopes.csv").write_text(
        "epitope_type,epitope,bound_alleles\nMHC-I,GILGFVFTL,HLA-A*02:01\n")
    return run


def test_12_unreachable_canary_fast_metrics_failed_state(tmp_path, monkeypatch, capsys):
    calls = []

    def dead(req, timeout=None):
        calls.append(timeout)
        raise URLError("connection closed")

    monkeypatch.setattr(m12.urllib.request, "urlopen", dead)
    monkeypatch.setattr(m12.time, "sleep", lambda s: None)
    run = _master(tmp_path)
    t0 = time.monotonic()
    rc = m12.main(["--run-dir", str(run)])
    assert rc == 1 and time.monotonic() - t0 < 60
    assert len(calls) == 2 and all(t <= 20 for t in calls)
    metrics = json.loads((run / "metrics/step2_2d_metrics.json").read_text())
    assert metrics["qc_status"] == "FAILED" and metrics["error_class"] == "network"
    assert metrics["phase"] == "preflight_canary"
    state = json.loads((run / "run_state.json").read_text())
    assert state["steps"]["step2_2d"]["status"] == "FAILED"
    assert "Traceback" not in capsys.readouterr().err
    # Completed local artifacts persist.
    assert (run / "tables/step2_2d_iedb_input.tsv").exists()
    args = m12.parse_args(["--run-dir", "x"])
    assert args.canary_budget_seconds <= 120 and args.canary_attempts <= 3


def test_09_schema_failure_classified_in_metrics(tmp_path, monkeypatch):
    monkeypatch.setattr(m09, "run_iedb_pipeline_and_poll", lambda *a, **kw: {"results": []})
    run = tmp_path / "run"
    rc = m09.main(["--input-fasta", str(_fasta(tmp_path)), "--output-dir", str(run)])
    assert rc == 1
    metrics = json.loads((run / "metrics/step2_2a_metrics.json").read_text())
    assert metrics["error_class"] == "schema" and metrics["phase"] == "preflight_canary"
