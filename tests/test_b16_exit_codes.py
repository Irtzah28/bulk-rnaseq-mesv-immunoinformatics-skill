"""B-16: exit-code/status discipline + UniProt cache + mimicry zero-scan.

Standard: 0=PASS/WARN/CONDITIONAL completed; 1=FAIL/FAILED/error;
2=validation/identity/input (where already used); 3=AWAITING external/user
gate (export done, researcher action required; NOT success for set -e).
"""
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import load_script

REPO = Path(__file__).resolve().parents[1]
SCRIPTS = REPO / "scripts"


def run_cli(script, *args):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / script), *args],
        capture_output=True, text=True, timeout=300,
    )


# ---------------------------------------------------------------- mapping
def test_exit_code_for_status_mapping():
    from exit_codes import exit_code_for_status

    for s in ("PASS", "WARN", "CONDITIONAL", "CONDITIONAL_REFINABLE",
              "COMPLETED", "COMPLETED_WITH_WARNINGS", "PASS (WARN)"):
        assert exit_code_for_status(s) == 0, s
    for s in ("FAIL", "FAILED", "FAIL_LOW_CONFIDENCE_FOLD", "NOT_EVALUATED",
              "BLOCKED_STALE_OR_FAILED", "UNKNOWN", "", None):
        assert exit_code_for_status(s) == 1, s
    for s in ("AWAITING_EXTERNAL_SCREENING", "AWAITING_EXTERNAL_STRUCTURE",
              "AWAITING_CIMMSIM_RESULTS", "AWAITING_USER_GATE"):
        assert exit_code_for_status(s) == 3, s


@pytest.mark.parametrize("builder", ["report_builder.py", "stage2_report_builder.py"])
@pytest.mark.parametrize("qc,warnings,cls", [
    ("PASS", [], "pass"),
    ("PASS", ["w"], "warn"),
    ("WARN", [], "warn"),
    ("CONDITIONAL", [], "warn"),
    ("FAIL", [], "fail"),
    ("FAILED", [], "fail"),
    ("FAIL_LOW_CONFIDENCE_FOLD", [], "fail"),
    ("AWAITING_EXTERNAL_SCREENING", [], "awaiting"),
    ("AWAITING_USER_GATE", [], "awaiting"),
    ("STALE", [], "stale"),
    ("UNKNOWN", [], "unknown"),
    ("INFO", [], "unknown"),
    ("", [], "unknown"),
    ("SOMETHING_ELSE", [], "unknown"),
    ("NOT_EVALUATED", [], "fail"),
])
def test_badge_mapping_never_pass_styles_unknown_awaiting_failed(builder, qc, warnings, cls):
    mod = load_script(builder)
    badge_cls, badge_text = mod.resolve_badge(qc, warnings)
    assert badge_cls == cls, (builder, qc, badge_cls, badge_text)
    if cls != "pass":
        assert badge_cls != "pass"


# ---------------------------------------------------------------- awaiting
def _write_08_fixture(run_dir: Path):
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "tables/step2_1b_vital_tissue_safety.csv").write_text(
        "segment_id,uniprot_id,gene,status,ectodomain_len\n"
        "GENE1_EC1,P00001,GENE1,PASS,100\n")
    seq = "ACDEFGHIKLMNPQRSTVWY" * 5
    (run_dir / "tables/step2_1b_safe_ectodomains.fasta").write_text(
        f">GENE1_EC1|P00001|GENE1\n{seq}\n")


def test_awaiting_export_08_exits_3(tmp_path):
    run_dir = tmp_path / "run"
    _write_08_fixture(run_dir)
    proc = run_cli("08_antigen_screening.py", "--run-dir", str(run_dir))
    assert proc.returncode == 3, proc.stdout + proc.stderr
    metrics = json.loads((run_dir / "metrics/step2_1c_metrics.json").read_text())
    assert metrics["qc_status"] == "AWAITING_EXTERNAL_SCREENING"


def test_zero_pass_screening_08_exits_1_fail(tmp_path):
    run_dir = tmp_path / "run"
    _write_08_fixture(run_dir)
    proc = run_cli("08_antigen_screening.py", "--run-dir", str(run_dir),
                   "--local-prescreen-only", "--kt-threshold", "99")
    assert proc.returncode == 1, proc.stdout + proc.stderr
    metrics = json.loads((run_dir / "metrics/step2_1c_metrics.json").read_text())
    assert metrics["qc_status"] == "FAIL"
    assert metrics["counts"]["screened_antigens_passed"] == 0


def test_export_guide_15b_exits_3(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "structures").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "structures/step2_5_final_vaccine.pdb").write_text("END\n")
    (run_dir / "metrics/step2_5_metrics.json").write_text("{}")
    proc = run_cli("15b_structure_refinement.py", "--run-dir", str(run_dir),
                   "--export-guide")
    assert proc.returncode == 3, proc.stdout + proc.stderr


def test_prepare_19_exits_3(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "sequences").mkdir(parents=True)
    seq = "ACDEFGHIKLMNPQRSTVWY" * 10
    (run_dir / "sequences/step2_4_eligible_constructs.fasta").write_text(
        f">MESV_Construct_1|hBD-3\n{seq}\n")
    proc = run_cli("19_immune_simulation.py", "--run-dir", str(run_dir),
                   "--prepare-simulation")
    assert proc.returncode == 3, proc.stdout + proc.stderr
    metrics = json.loads((run_dir / "metrics/step2_9_metrics.json").read_text())
    assert metrics["qc_status"].startswith("AWAITING")


# ---------------------------------------------------------------- zero genes
def test_zero_gene_ingest_exits_1_fail_metrics_written(tmp_path):
    counts = tmp_path / "counts.csv"
    rows = ["GeneID,S1,S2,S3,S4,S5,S6"]
    rows += [f"{1000+i},1,1,1,1,1,1" for i in range(200)]
    counts.write_text("\n".join(rows) + "\n")
    meta = tmp_path / "meta.csv"
    meta.write_text("sample_id,condition\nS1,case\nS2,case\nS3,case\n"
                    "S4,control\nS5,control\nS6,control\n")
    run_dir = tmp_path / "run"
    proc = run_cli("01_ingest_clean.py", "--counts", str(counts),
                   "--metadata", str(meta), "--run-dir", str(run_dir))
    assert proc.returncode == 1, proc.stdout + proc.stderr
    metrics = json.loads((run_dir / "metrics/step1_1_metrics.json").read_text())
    assert metrics["qc_status"] == "FAIL"
    assert metrics["gene_stats"]["genes_retained"] == 0


# ---------------------------------------------------------------- run_state
def test_run_state_status_exit_codes(tmp_path):
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    proc = run_cli("run_state.py", "--run-dir", str(run_dir), "--status")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    run_cli("run_state.py", "--run-dir", str(run_dir),
            "--update-step", "step2_5", "--set-status", "AWAITING_USER_GATE")
    proc = run_cli("run_state.py", "--run-dir", str(run_dir), "--status")
    assert proc.returncode == 3, proc.stdout + proc.stderr
    run_cli("run_state.py", "--run-dir", str(run_dir),
            "--update-step", "step1_3", "--set-status", "FAILED")
    proc = run_cli("run_state.py", "--run-dir", str(run_dir), "--status")
    assert proc.returncode == 1, proc.stdout + proc.stderr


# ---------------------------------------------------------------- mimicry
def _epitope_row(mod, pep="ACDEFGHIK"):
    return mod.UniqueEpitopeRow(
        class_rank_2_2a=1, epitope_type="MHC-I", epitope=pep, length=len(pep),
        parent_count=1, parent_ids=[], parent_accessions=["P99999"],
        parent_genes=["GENE1"], parent_positions="", bound_alleles_count=1,
        allele_panel_coverage_pct=0.0, bound_alleles="",
        min_percentile_rank=None, mean_percentile_rank=None, mean_score=0.0,
        threshold_2_2a=None, binding_priority_score=0.0, predictor="test")


def test_mimicry_corrupt_cache_zero_scan_fails_closed(tmp_path):
    mod = load_script("10_epitope_screening.py")
    corrupt = tmp_path / "human.json.gz"
    corrupt.write_bytes(b"not gzip at all")
    with pytest.raises((ValueError, RuntimeError), match="(?i)mimicry|proteome|zero|0 proteins"):
        mod.scan_human_proteome_exact_and_near_self(
            [_epitope_row(mod)], json_cache_path=corrupt, fasta_gz_fallback=None)


def test_mimicry_empty_cache_and_missing_fasta_fails_closed(tmp_path):
    mod = load_script("10_epitope_screening.py")
    empty = tmp_path / "human.json.gz"
    with gzip.open(empty, "wt", encoding="utf-8") as gz:
        json.dump({"entries": {}}, gz)
    with pytest.raises((ValueError, RuntimeError)):
        mod.scan_human_proteome_exact_and_near_self(
            [_epitope_row(mod)], json_cache_path=empty,
            fasta_gz_fallback=tmp_path / "missing.fasta.gz")


def test_mimicry_scan_reports_proteins_and_residues(tmp_path):
    mod = load_script("10_epitope_screening.py")
    cache = tmp_path / "human.json.gz"
    payload = {"entries": {
        "P00001": {"sequence": "ACDEFGHIKLMNPQRSTVWYACDE", "gene_symbol": "OTHER"},
        "P00002": {"sequence": "MMMMMMMMMM", "gene_symbol": "OTHER2"},
    }}
    with gzip.open(cache, "wt", encoding="utf-8") as gz:
        json.dump(payload, gz)
    exact, near, n_prots, n_residues, label = mod.scan_human_proteome_exact_and_near_self(
        [_epitope_row(mod)], json_cache_path=cache, fasta_gz_fallback=None)
    assert n_prots == 2
    assert n_residues == 24 + 10
    assert exact["ACDEFGHIK"] == {"P00001|OTHER"}


# ---------------------------------------------------------------- UniProt cache (04)
def _cache_entry(acc, gene):
    return {
        "uniprot_id": acc, "reviewed_swissprot": True, "taxon_id": 9606,
        "gene_symbol": gene, "protein_name": f"{gene} protein",
        "subcellular_location": "Cell membrane", "surface_tier": "Tier 1",
        "tier_num": 1, "surface_class": "Transmembrane_Surface",
        "is_surface_accessible": True, "transmembrane_helices": 1,
        "ec_domain_count": 1, "max_ec_domain_len": 50,
        "has_signal_peptide": False, "is_gpi_anchored": False,
        "taa_keyword_hits": "", "protein_length_aa": 20,
        "sequence": "ACDEFGHIKLMNPQRSTVWY",
    }


def test_cache_missing_genes_always_rest_queried_and_merged(tmp_path, monkeypatch):
    mod = load_script("04_target_prioritization.py")
    run_dir = tmp_path / "run"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "tables/step1_3_significant_degs.csv").write_text(
        "gene,log2FoldChange,padj\nAAA,2.0,0.001\nBBB,2.5,0.001\n")
    cache_path = run_dir / "cache/uniprot_human_reviewed_9606.json.gz"
    cache_path.parent.mkdir(parents=True)
    payload = {
        "cache_schema_version": mod.CACHE_SCHEMA_VERSION, "taxon_id": 9606,
        "created_at_utc": "2026-12-21T00:00:00Z", "entry_count": 1,
        "entries": {"P00001": _cache_entry("P00001", "AAA")},
        "by_gene_id": {}, "by_ensembl": {}, "by_gene_name": {"AAA": "P00001"},
    }
    mod._write_gzip_json_atomic(cache_path, payload)

    queried = {}

    def fake_rest(ids, from_db, taxon_id, stats):
        queried["ids"] = list(ids)
        return {"BBB": _cache_entry("P00002", "BBB")}

    monkeypatch.setattr(mod, "query_uniprot_batches", fake_rest)
    rc = mod.main(["--run-dir", str(run_dir), "--taxon-id", "9606",
                   "--uniprot-cache-path", str(cache_path)])
    assert rc == 0
    assert queried["ids"] == ["BBB"], "cache hit must not suppress REST for missing genes"
    metrics = json.loads((run_dir / "metrics/step1_4_metrics.json").read_text())
    tele = metrics["scientific_methods"]["uniprot_cache"]
    assert tele["cache_missing_queried_via_rest"] == 1
    assert tele["cache_provenance"]["entries_sha256"]
    with gzip.open(cache_path, "rt", encoding="utf-8") as gz:
        merged = json.load(gz)
    assert "P00002" in merged["entries"]
    assert merged["by_gene_name"]["BBB"] == "P00002"


def test_corrupt_uniprot_cache_loud_warning_and_rest_fallback(tmp_path, monkeypatch, capsys):
    mod = load_script("04_target_prioritization.py")
    cache_path = tmp_path / "cache.json.gz"
    cache_path.write_bytes(b"corrupt")

    def boom(*a, **k):
        raise RuntimeError("offline")

    monkeypatch.setattr(mod.requests, "get", boom)
    payload, telemetry = mod.load_or_build_human_uniprot_cache(cache_path)
    assert payload is None  # caller falls back to chunked REST, never silent empty
    assert telemetry["cache_corrupt"] is True
    assert "WARNING" in capsys.readouterr().out


def test_default_uniprot_cache_is_run_dir_scoped(tmp_path, monkeypatch):
    mod = load_script("04_target_prioritization.py")
    run_dir = tmp_path / "run"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "tables/step1_3_significant_degs.csv").write_text(
        "gene,log2FoldChange,padj\nAAA,2.0,0.001\n")
    seen = {}

    def fake_load(path, ttl_days=30, refresh=False):
        seen["path"] = Path(path)
        return None, {"cache_path": str(path), "cache_hit": False,
                      "cache_age_days": None,
                      "cache_schema_version": mod.CACHE_SCHEMA_VERSION,
                      "stream_refreshed": False}

    monkeypatch.setattr(mod, "load_or_build_human_uniprot_cache", fake_load)
    monkeypatch.setattr(mod, "query_uniprot_batches",
                        lambda ids, f, t, s: {"AAA": _cache_entry("P00001", "AAA")})
    rc = mod.main(["--run-dir", str(run_dir), "--taxon-id", "9606"])
    assert rc == 0
    assert seen["path"] == run_dir / "cache/uniprot_human_reviewed_9606.json.gz"


# ---------------------------------------------------------------- report builders
def test_stage2_report_missing_metrics_exits_2(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metrics").mkdir(parents=True)
    proc = run_cli("stage2_report_builder.py", "--run-dir", str(run_dir))
    assert proc.returncode == 2, proc.stdout + proc.stderr


def test_stage1_report_corrupt_metrics_exits_2(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "metrics/step1_1_metrics.json").write_text("{not json")
    proc = run_cli("report_builder.py", "--run-dir", str(run_dir))
    assert proc.returncode == 2, proc.stdout + proc.stderr


def test_stage2_report_stale_banner_and_badge_exit_0(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "metrics/step2_1a_metrics.json").write_text(json.dumps({
        "step": "2.1a_ectodomain_extraction", "qc_status": "PASS",
        "counts": {}, "outputs": {"tables": [], "figures": []}, "warnings": []}))
    (run_dir / "run_state.json").write_text(json.dumps({
        "steps": {"step2_1a": {"status": "STALE"}}}))
    proc = run_cli("stage2_report_builder.py", "--run-dir", str(run_dir))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    html = (run_dir / "reports/stage2_mesv_report.html").read_text()
    assert "STALE" in html
    assert "badge stale" in html
    assert "badge pass" not in html.split("2.1a")[1][:400]


def test_stage1_report_awaiting_failed_not_pass_and_qc_not_hardcoded(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "metrics/step1_4_metrics.json").write_text(json.dumps({
        "step": "1.4_target_annotation_surfaceome_prioritization",
        "qc_status": "FAILED", "outputs": {"tables": [], "figures": []},
        "warnings": []}))
    proc = run_cli("report_builder.py", "--run-dir", str(run_dir))
    assert proc.returncode == 0, proc.stdout + proc.stderr
    html = (run_dir / "reports/pipeline_report.html").read_text()
    assert "badge fail" in html
    report_metrics = json.loads(
        (run_dir / "metrics/stage1_report_metrics.json").read_text())
    assert report_metrics["qc_status"] == "FAIL"


def test_3dmol_vendored_checksummed_no_cdn_download(tmp_path, monkeypatch):
    mod = load_script("stage2_report_builder.py")
    asset = REPO / "assets/3Dmol-min.js"
    assert asset.exists() and asset.stat().st_size > 50_000
    digest = hashlib.sha256(asset.read_bytes()).hexdigest()
    assert digest == mod.THREEDMOL_SHA256
    tag = mod.ensure_3dmol_script_tag()
    assert "cdn" not in tag.lower() and "http" not in tag[:200].lower()
    # Missing vendored asset: honest placeholder, never a CDN <script src>.
    monkeypatch.setattr(mod, "THREEDMOL_ASSET", tmp_path / "missing.js")
    tag = mod.ensure_3dmol_script_tag()
    assert "src=" not in tag
    assert "unavailable offline" in tag


# ---------------------------------------------------------------- docs
def test_docs_exit_codes_and_python_range():
    readme = (REPO / "README.md").read_text()
    skill = (REPO / "SKILL.md").read_text()
    for doc in (readme, skill):
        assert "3.10" not in doc.replace("not verified on", "").replace(
            "NOT verified on", "") or "3.12" in doc
        assert "Python 3.12" in doc
    assert "3.10-3.12" not in readme and "3.10–3.12" not in readme
    assert "exit" in readme.lower() and "awaiting" in readme.lower()
    assert "exit code 3" in skill.lower() or "exit 3" in skill.lower()


def test_prepare_docking_16_exits_3(tmp_path):
    run_dir = tmp_path / "run"
    for d in ("structures", "metrics"):
        (run_dir / d).mkdir(parents=True)

    def write_ala_pdb(path, chain, n=12):
        lines = []
        for i in range(1, n + 1):
            lines.append(
                f"ATOM  {i:5d}  CA  ALA {chain}{i:4d}    "
                f"{i * 3.8:8.3f}{0.0:8.3f}{0.0:8.3f}  1.00 50.00           C")
        lines.append("END")
        path.write_text("\n".join(lines) + "\n")

    write_ala_pdb(run_dir / "structures/step2_5_final_vaccine.pdb", "A")
    receptor = tmp_path / "receptor.pdb"
    write_ala_pdb(receptor, "A")
    (run_dir / "metrics/step2_5_metrics.json").write_text(json.dumps({
        "construct_id": "MESV_Construct_1", "adjuvant_name": "TestAdj",
        "fold_status": "PASS", "docking_permitted": True}))
    proc = run_cli("16_molecular_docking.py", "--run-dir", str(run_dir),
                   "--prepare-docking", "--receptor-file", str(receptor))
    assert proc.returncode == 3, proc.stdout + proc.stderr
    metrics = json.loads((run_dir / "metrics/step2_6_metrics.json").read_text())
    assert metrics["qc_status"] == "AWAITING_EXTERNAL_DOCKING"
