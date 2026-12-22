"""S-01..S-04: loopholes found by the GSE268487 senolytic benchmark.

S-01 HTSeq summary rows (__ambiguous etc.) reached DE as significant DEGs.
S-02 Verified local-counts path could never clear a Step 0.0 FAILED state.
S-03 Senolytic handoff recommended Tier-1-only FASTA, dropping 330 Tier-2
     secreted/SASP targets before Step 2.1a.
S-04 run_state context label stayed cancer_taa after a senolytic Step 1.4.
"""
import json
import sys

import pandas as pd
import pytest

import run_state
from conftest import load_script

m01 = load_script("01_ingest_clean.py")
m06 = load_script("06_ectodomain_extraction.py")


# ---------------- S-01 ----------------

@pytest.mark.parametrize("gid", ["__no_feature", "__ambiguous", "__too_low_aQual",
                                 "__not_aligned", "__alignment_not_unique", "__custom_summary"])
def test_s01_htseq_summary_rows_detected(gid):
    assert m01.is_htseq_summary_row(gid)


@pytest.mark.parametrize("gid", ["ENSG00000141510", "TP53", "_private", "ERCC-00002"])
def test_s01_real_genes_not_dropped(gid):
    assert not m01.is_htseq_summary_row(gid)


def test_s01_ingest_drops_htseq_rows_and_counts_them(tmp_path, monkeypatch):
    samples = [f"S{i}" for i in range(6)]
    rows = {f"ENSG{i:011d}": [100 + i] * 6 for i in range(150)}
    rows["__ambiguous"] = [10_000_000] * 6
    rows["__alignment_not_unique"] = [20_000_000] * 6
    rows["__no_feature"] = [5_000_000] * 6
    counts = pd.DataFrame(rows, index=samples).T
    counts.index.name = "gene_id"
    counts_path = tmp_path / "counts.csv"
    counts.to_csv(counts_path)
    meta = pd.DataFrame({"sample_id": samples,
                         "condition": ["senescent"] * 3 + ["proliferating"] * 3})
    meta_path = tmp_path / "meta.csv"
    meta.to_csv(meta_path, index=False)
    run = tmp_path / "run"
    monkeypatch.setattr(sys, "argv", ["01", "--counts", str(counts_path),
                                      "--metadata", str(meta_path),
                                      "--group-col", "condition",
                                      "--run-dir", str(run)])
    assert m01.main() == 0
    cleaned = pd.read_csv(run / "tables" / "step1_1_cleaned_counts.csv", index_col=0)
    assert not any(str(g).startswith("__") for g in cleaned.index)
    metrics = json.loads((run / "metrics" / "step1_1_metrics.json").read_text())
    assert metrics["gene_stats"]["dropped_htseq_summary_rows"] == 3
    assert set(metrics["gene_stats"]["dropped_htseq_summary_row_ids"]) == {
        "__ambiguous", "__alignment_not_unique", "__no_feature"}


# ---------------- S-02 ----------------

def _state_with(tmp_path, s0="FAILED", s11="COMPLETED"):
    run = tmp_path / "run"
    run.mkdir()
    run_state.update_step_state(run, "step0_0", s0, note="NCBI counts 404")
    run_state.update_step_state(run, "step1_1", s11)
    for sk in ("step1_2", "step1_3", "step1_4"):
        run_state.update_step_state(run, sk, "COMPLETED")
    return run


def test_s02_supersede_requires_provenance(tmp_path):
    run = _state_with(tmp_path)
    with pytest.raises(ValueError):
        run_state.supersede_step0_with_local_counts(run, "", "0 non-integer cells")
    with pytest.raises(ValueError):
        run_state.supersede_step0_with_local_counts(run, "submitter counts.txt", "")
    assert run_state.load_run_state(run)["steps"]["step0_0"]["status"] == "FAILED"


def test_s02_supersede_requires_completed_ingest(tmp_path):
    run = _state_with(tmp_path, s11="PENDING")
    with pytest.raises(ValueError):
        run_state.supersede_step0_with_local_counts(run, "counts.txt", "verified integer")


def test_s02_supersede_unblocks_handoff_with_stamp(tmp_path):
    run = _state_with(tmp_path)
    assert run_state.write_stage1_handoff(run)["run_state_status"] == "BLOCKED_STALE_OR_FAILED"
    run_state.supersede_step0_with_local_counts(
        run, "GSE268487 submitter HTSeq counts", "59,531 rows, 0 non-integer, 0 negative")
    state = run_state.load_run_state(run)
    assert state["steps"]["step0_0"]["status"] == "COMPLETED_WITH_WARNINGS"
    assert "SUPERSEDED_LOCAL_COUNTS" in state["steps"]["step0_0"]["note"]
    assert any("S-02" in d["decision"] for d in state["decisions"])
    assert run_state.write_stage1_handoff(run)["run_state_status"] != "BLOCKED_STALE_OR_FAILED"


# ---------------- S-03 ----------------

def _handoff_run(tmp_path, recommended="tier1", tier2=330, combined_exists=True):
    run = tmp_path / "run"
    (run / "tables").mkdir(parents=True)
    (run / "metrics").mkdir()
    (run / "tables" / "step1_4_tier1_surface_targets.fasta").write_text(">T1\nAAAA\n")
    if combined_exists:
        (run / "tables" / "step1_4_target_proteins.fasta").write_text(">T1\nAAAA\n>T2\nCCCC\n")
    rec = ("step1_4_tier1_surface_targets.fasta" if recommended == "tier1"
           else "step1_4_target_proteins.fasta")
    (run / "stage1_handoff.json").write_text(json.dumps({"targets": {
        "recommended_fasta": str(run / "tables" / rec),
        "combined_handoff_fasta": str(run / "tables" / "step1_4_target_proteins.fasta"),
        "tier1_count": 587, "tier2_count": tier2}}))
    return run


def test_s03_legacy_tier1_recommended_overridden_to_combined(tmp_path):
    run = _handoff_run(tmp_path)
    path, warnings = m06.resolve_input_fasta(run, run / "tables", include_secreted=True)
    assert path.name == "step1_4_target_proteins.fasta"
    assert any("330" in w and "S-03" in w for w in warnings)


def test_s03_missing_combined_warns_loudly_with_count(tmp_path):
    run = _handoff_run(tmp_path, combined_exists=False)
    path, warnings = m06.resolve_input_fasta(run, run / "tables", include_secreted=True)
    assert path.name == "step1_4_tier1_surface_targets.fasta"
    assert any("EXCLUDING 330" in w for w in warnings)


def test_s03_exclude_secreted_is_explicit_and_counted(tmp_path):
    run = _handoff_run(tmp_path)
    path, warnings = m06.resolve_input_fasta(run, run / "tables", include_secreted=False)
    assert path.name == "step1_4_tier1_surface_targets.fasta"
    assert any("330" in w for w in warnings)


def test_s03_handoff_recommended_is_combined_even_for_senolytic(tmp_path):
    run = tmp_path / "run"
    (run / "metrics").mkdir(parents=True)
    (run / "tables").mkdir()
    (run / "metrics" / "step1_4_metrics.json").write_text(json.dumps({
        "inputs": {"vaccine_context": "senolytic"},
        "annotation_stats": {"tier1_surface_count": 587, "tier2_secreted_count": 330,
                             "fasta_sequences_exported": 917}}))
    handoff = run_state.write_stage1_handoff(run)
    assert handoff["targets"]["recommended_fasta"].endswith("step1_4_target_proteins.fasta")
    assert handoff["targets"]["tier2_count"] == 330


# ---------------- S-04 ----------------

def test_s04_context_label_syncs_to_actual_senolytic(tmp_path):
    run = tmp_path / "run"
    (run / "metrics").mkdir(parents=True)
    (run / "tables").mkdir()
    assert run_state.load_run_state(run)["vaccine_context"] == "cancer_taa"
    (run / "metrics" / "step1_4_metrics.json").write_text(json.dumps({
        "inputs": {"vaccine_context": "senolytic"}, "annotation_stats": {}}))
    run_state.write_stage1_handoff(run)
    assert run_state.load_run_state(run)["vaccine_context"] == "senolytic"
    assert "Context: senolytic" in run_state.format_status_snapshot(run)


def test_s04_sync_does_not_stale_steps(tmp_path):
    run = _state_with(tmp_path, s0="COMPLETED")
    run_state.sync_vaccine_context(run, "senolytic")
    state = run_state.load_run_state(run)
    assert state["vaccine_context"] == "senolytic"
    assert all(e["status"] != "STALE" for e in state["steps"].values())
