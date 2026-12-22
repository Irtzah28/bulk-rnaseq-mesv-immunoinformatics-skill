"""B-07: confirmed crashes in Step 2.2a (09) and Step 2.7 (17).

- 09 --refresh-metadata-only raised NameError: start_time (also run_dir /
  aggregated_epitopes undefined in that scope).
- 09 main path referenced undefined run_dir at the metrics write, i.e. it
  would crash after all IEDB jobs completed.
- 17 --cai-mode max and --balanced-sampling raised
  AttributeError: 'list' object has no attribute 'upper' because
  optimize_sequence_jcat returned a codon list instead of a CDS string.
  Only the harmonized default worked.
"""
import csv
import json
import subprocess
import sys
from pathlib import Path

from conftest import SCRIPTS, load_script

epi = load_script("09_epitope_prediction.py")
codon = load_script("17_codon_optimization.py")

# ---------------------------------------------------------------- 09 refresh

PER_PROTEIN_HEADER = [
    "parent_id", "segment_id", "parent_gene", "uniprot_accession",
    "gene_symbol", "protein_length_aa", "raw_mhc_i_hits",
    "unique_mhc_i_epitopes", "raw_mhc_ii_hits", "unique_mhc_ii_epitopes",
    "raw_bcell_hits", "unique_bcell_epitopes", "total_unique_epitopes",
]


def _write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def _make_refresh_run(tmp_path):
    """Existing Step 2.2a run dir: 5 raw hits -> 3 unique epitopes."""
    run = tmp_path / "run"
    tables = run / "tables"
    _write_csv(
        tables / "step2_2a_predictions_raw.csv",
        ["epitope_type", "epitope"],
        [["MHC-I", "AYFTTINAE"], ["MHC-I", "AYFTTINAE"],
         ["MHC-II", "AYFTTINAEELLLSN"], ["Linear-B-cell", "AYFTTINAEELL"],
         ["Linear-B-cell", "YFTTINAEELL"]],
    )
    _write_csv(
        tables / "step2_2a_unique_epitopes.csv",
        ["epitope_type", "epitope"],
        [["MHC-I", "AYFTTINAE"], ["MHC-II", "AYFTTINAEELLLSN"],
         ["Linear-B-cell", "AYFTTINAEELL"]],
    )
    _write_csv(
        tables / "step2_2a_per_protein_summary.csv",
        PER_PROTEIN_HEADER,
        [["SLC7A11_EC2|Q9UPY5", "SLC7A11_EC2", "SLC7A11", "Q9UPY5",
          "SLC7A11", 120, 2, 1, 1, 1, 2, 1, 3]],
    )
    return run


def test_refresh_metadata_only_cli(tmp_path):
    run = _make_refresh_run(tmp_path)
    proc = subprocess.run(
        [sys.executable, str(SCRIPTS / "09_epitope_prediction.py"),
         "--output-dir", str(run), "--refresh-metadata-only"],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert "NameError" not in proc.stderr
    metrics = json.loads(
        (run / "metrics" / "step2_2a_metrics.json").read_text(encoding="utf-8"))
    assert metrics["status"] == "PASS"
    assert metrics["counts"] == {
        "raw_mhc_i_hits": 2, "raw_mhc_ii_hits": 1, "raw_bcell_hits": 2,
        "total_raw_hits": 5, "unique_mhc_i_epitopes": 1,
        "unique_mhc_ii_epitopes": 1, "unique_bcell_epitopes": 1,
        "total_unique_epitopes": 3,
    }
    assert metrics["input_sequences_count"] == 1
    # Telemetry attached with a real start_time / run_dir (= output dir).
    assert metrics["elapsed_seconds"] >= 0
    assert (run / "metrics" / "step2_2a_summary.md").exists()
    assert (run / "run_state.json").exists()


# ------------------------------------------------------------- 09 main path

def _hit(epitope_type, epitope, allele, rank=0.5):
    return epi.RawPredictionHit(
        epitope_type=epitope_type, parent_id="SLC7A11_EC2|Q9UPY5",
        parent_header="SLC7A11_EC2|Q9UPY5", epitope=epitope, start=1,
        end=len(epitope), length=len(epitope), allele=allele, score=0.9,
        percentile_rank=rank, threshold=1.0, predictor="stub",
        source_table="stub", segment_id="SLC7A11_EC2", parent_gene="SLC7A11",
    )


def test_main_path_metrics_write_with_stubbed_iedb(tmp_path, monkeypatch):
    """Full main() except live IEDB: predictors stubbed, aggregation,
    CSV/FASTA/figure writers, telemetry and metrics write run for real.
    Regression: metrics write referenced undefined run_dir."""
    fasta = tmp_path / "antigens.fasta"
    fasta.write_text(
        ">SLC7A11_EC2|Q9UPY5\nAYFTTINAEELLLSNGPGPGYHGCPSECTCSRASQGPGPG\n",
        encoding="utf-8")
    out = tmp_path / "run"

    # Same MHC-I peptide on two alleles must deduplicate to 1 unique epitope.
    monkeypatch.setattr(epi, "predict_mhc_class_i", lambda **kw: [
        _hit("MHC-I", "AYFTTINAE", "HLA-A*02:01"),
        _hit("MHC-I", "AYFTTINAE", "HLA-A*24:02"),
    ])
    monkeypatch.setattr(epi, "predict_mhc_class_ii", lambda **kw: [
        _hit("MHC-II", "AYFTTINAEELLLSN", "HLA-DRB1*01:01", rank=5.0),
    ])
    monkeypatch.setattr(epi, "predict_linear_bcell", lambda **kw: (
        [_hit("Linear-B-cell", "AYFTTINAEELL", "")], [], 0.1512))
    monkeypatch.setattr(sys, "argv", [
        "09_epitope_prediction.py", "--input-fasta", str(fasta),
        "--output-dir", str(out), "--skip-preflight",
    ])

    assert epi.main() == 0

    metrics = json.loads(
        (out / "metrics" / "step2_2a_metrics.json").read_text(encoding="utf-8"))
    assert metrics["status"] == "PASS"
    assert metrics["counts"]["total_raw_hits"] == 4
    assert metrics["counts"]["total_unique_epitopes"] == 3
    assert metrics["counts"]["unique_mhc_i_epitopes"] == 1
    assert metrics["elapsed_seconds"] >= 0
    # run_dir passed to telemetry is the output dir: run_state lands there.
    run_state = json.loads((out / "run_state.json").read_text(encoding="utf-8"))
    assert "step2_2a" in json.dumps(run_state)
    assert (out / "tables" / "step2_2a_unique_epitopes.csv").exists()


# ------------------------------------------------------------------- 17 CDS

# Diverse probe construct (all 20 aa, no stop), ~200 aa.
PROTEIN = (
    "MGIINTLQKYYCRVRGGRCAVLSCLPKEEQIGKCSTRGRKCCRRKKEAAAKAKFVAAWTLKAA"
    "AEAAAKTLHPFWEDVAAYSSTTELTSPAAYGMVYVVQVRAAYLMEFVYKNQAAYAYFTTINAE"
    "ELLLSNGPGPGWEVVGSWEQQTLRLKYGPGPGYHGCPSECTCSRASQGPGPGAGLGYLVSTVR"
    "ALDSGPGPGCRVSISSLWAHTPYTGPGPGGERGASAVLFDITEDGPGPGHIGDVSIYTYVSKK"
)

# Independent standard-genetic-code translation (not the script's table).
_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_TABLE = {
    a + b + c: _AAS[i * 16 + j * 4 + k]
    for i, a in enumerate(_BASES) for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}


def _translate(dna):
    return "".join(_CODON_TABLE[dna[i:i + 3]] for i in range(0, len(dna), 3))


def _assert_valid_cds(dna, protein):
    assert isinstance(dna, str)
    assert set(dna) <= set("ACGT")
    assert len(dna) == 3 * (len(protein) + 1)  # + stop codon
    assert dna.endswith("TAA")
    assert _translate(dna) == protein + "*"


def test_jcat_max_returns_cds_string():
    dna, subs = codon.optimize_sequence_jcat(
        PROTEIN, codon.DEFAULT_AVOID_MOTIFS, balanced_sampling=False)
    _assert_valid_cds(dna, PROTEIN)
    assert subs >= 0
    assert codon.compute_cai(dna) > 0.85
    assert 0.0 < codon.compute_gc_pct(dna) < 100.0


def test_jcat_balanced_sampling_returns_cds_string():
    dna, subs = codon.optimize_sequence_jcat(
        PROTEIN, codon.DEFAULT_AVOID_MOTIFS, balanced_sampling=True, seed=42)
    _assert_valid_cds(dna, PROTEIN)
    assert subs >= 0
    assert 0.0 < codon.compute_cai(dna) <= 1.0
    assert 0.0 < codon.compute_gc_pct(dna) < 100.0


def test_harmonized_still_works():
    dna, _ = codon.optimize_sequence_harmonized(
        PROTEIN, codon.DEFAULT_AVOID_MOTIFS, seed=42)
    _assert_valid_cds(dna, PROTEIN)


def _make_codon_run(tmp_path):
    run = tmp_path / "run"
    seqs = run / "sequences"
    seqs.mkdir(parents=True)
    wrapped = "\n".join(PROTEIN[i:i + 80] for i in range(0, len(PROTEIN), 80))
    (seqs / "step2_4_eligible_constructs.fasta").write_text(
        f">MESV_Construct_1|adjuvant=hBD-3|len={len(PROTEIN)}aa\n{wrapped}\n",
        encoding="utf-8")
    return run


def _run_codon_cli(tmp_path, *extra):
    run = _make_codon_run(tmp_path)
    proc = subprocess.run(
        [sys.executable, str(SCRIPTS / "17_codon_optimization.py"),
         "--run-dir", str(run), *extra],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    assert "AttributeError" not in proc.stderr
    cds_lines = (run / "sequences" / "step2_7_optimized_cds.fasta") \
        .read_text(encoding="utf-8").splitlines()
    dna = "".join(ln.strip() for ln in cds_lines if not ln.startswith(">"))
    # CLI appends C-terminal 6xHis by default.
    _assert_valid_cds(dna, PROTEIN + "HHHHHH")
    metrics = json.loads(
        (run / "metrics" / "step2_7_metrics.json").read_text(encoding="utf-8"))
    return dna, metrics


def test_codon_cli_max_mode(tmp_path):
    _, metrics = _run_codon_cli(tmp_path, "--cai-mode", "max")
    assert metrics["cai_mode"] == "max"
    assert metrics["codon_stats"]["translation_verified_100pct"] is True
    assert metrics["cai"] > 0.85 and 0.0 < metrics["gc_content"] < 100.0


def test_codon_cli_balanced_sampling_mode(tmp_path):
    _, metrics = _run_codon_cli(tmp_path, "--balanced-sampling")
    assert metrics["cai_mode"] == "balanced_sampling"
    assert metrics["codon_stats"]["translation_verified_100pct"] is True


def test_codon_cli_harmonized_mode(tmp_path):
    _, metrics = _run_codon_cli(tmp_path, "--cai-mode", "harmonized")
    assert metrics["cai_mode"] == "harmonized"
    assert metrics["codon_stats"]["translation_verified_100pct"] is True
