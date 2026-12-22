"""B-02: screening ingest must derive verdicts from scores and fail closed
on missing/blank/contradictory/duplicate/extra evidence."""
import pytest

from stage2_schema import derive_gate_status, validate_exact_id_set
from conftest import load_script


@pytest.mark.parametrize("gate,score,verdict,thr,direction", [
    ("antigenicity", "0.01", "Antigen", 0.4, "ge"),
    ("antigenicity", "0.90", "Non-Antigen", 0.4, "ge"),
    ("allergenicity", "0.90", "Non-Allergen", 0.3, "lt"),
    ("allergenicity", "0.01", "Allergen", 0.3, "lt"),
    ("toxicity", "1.50", "Non-Toxin", 0.0, "lt"),
    ("toxicity", "-1.50", "Toxin", 0.0, "lt"),
])
def test_verdict_score_contradiction_is_error(gate, score, verdict, thr, direction):
    status, _score, err = derive_gate_status(
        gate, score_raw=score, verdict_raw=verdict,
        threshold=thr, score_passes_when=direction)
    assert err is not None and "contradict" in err.lower()


@pytest.mark.parametrize("gate,score,thr,direction,expected", [
    ("antigenicity", "0.4", 0.4, "ge", "PASS"),
    ("antigenicity", "0.399", 0.4, "ge", "FAIL"),
    ("allergenicity", "0.3", 0.3, "lt", "FAIL"),
    ("allergenicity", "0.299", 0.3, "lt", "PASS"),
    ("toxicity", "0.0", 0.0, "lt", "FAIL"),
    ("toxicity", "-0.001", 0.0, "lt", "PASS"),
])
def test_score_boundaries(gate, score, thr, direction, expected):
    status, _s, err = derive_gate_status(
        gate, score_raw=score, verdict_raw="",
        threshold=thr, score_passes_when=direction)
    assert err is None and status == expected


@pytest.mark.parametrize("verdict", ["yes", "no", "PASS", "FAIL", "safe", "maybe"])
def test_ambiguous_verdicts_rejected(verdict):
    _status, _s, err = derive_gate_status(
        "toxicity", score_raw="", verdict_raw=verdict,
        threshold=0.0, score_passes_when="lt")
    assert err is not None


def test_blank_evidence_is_none_not_pass():
    status, score, err = derive_gate_status(
        "toxicity", score_raw="", verdict_raw="",
        threshold=0.0, score_passes_when="lt")
    assert status is None and score is None and err is None


def test_exact_id_set_duplicates_extras_missing_blank():
    errors = validate_exact_id_set(["A", "B", "C"], ["A", "A", "FAKE", ""])
    text = " ".join(errors)
    assert "duplicate" in text and "FAKE" in text and "B" in text and "blank" in text
    # fill-missing excuses missing only, never duplicates/extras
    errors = validate_exact_id_set(["A", "B"], ["A", "A", "FAKE"], allow_missing=True)
    assert any("duplicate" in e for e in errors)
    assert any("FAKE" in e for e in errors)
    assert validate_exact_id_set(["A", "B"], ["B", "A"]) == []


def test_construct_evaluation_ingest_validation():
    mod = load_script("14_construct_evaluation.py")
    constructs = [mod.ConstructInput("MESV_Construct_1", "Adj", "P00000", "ACDEFGHIKLMNPQRSTVWY" * 3)]
    good = {"MESV_Construct_1": {
        "antigenicity_score": "0.9", "antigen_verdict": "Antigen",
        "allergen_score": "0.1", "allergen_verdict": "Non-Allergen",
        "toxin_score": "-1.0", "toxin_verdict": "Non-Toxin",
        "protein_sol_score": "0.6", "tools_used": "VaxiJen; AlgPred2; ToxinPred2; Protein-Sol",
    }}
    mod.validate_external_constructs(
        constructs, good, fill_missing_local=False,
        vaxijen_threshold=0.4, algpred_threshold=0.3)

    # Original B-02 pattern: contradictory antigenicity + blank toxin.
    bad = {"MESV_Construct_1": dict(good["MESV_Construct_1"],
                                    antigenicity_score="0.01",
                                    toxin_score="", toxin_verdict="")}
    with pytest.raises(ValueError) as exc:
        mod.validate_external_constructs(
            constructs, bad, fill_missing_local=False,
            vaxijen_threshold=0.4, algpred_threshold=0.3)
    assert "contradict" in str(exc.value).lower()
    assert "toxicity" in str(exc.value).lower()

    # Blank Protein-Sol in strict mode must not silently use the local proxy.
    bad2 = {"MESV_Construct_1": dict(good["MESV_Construct_1"], protein_sol_score="")}
    with pytest.raises(ValueError, match="protein_sol_score"):
        mod.validate_external_constructs(
            constructs, bad2, fill_missing_local=False,
            vaxijen_threshold=0.4, algpred_threshold=0.3)

    # Extra construct row rejected.
    bad3 = dict(good)
    bad3["FAKE_X"] = dict(good["MESV_Construct_1"])
    with pytest.raises(ValueError, match="FAKE_X"):
        mod.validate_external_constructs(
            constructs, bad3, fill_missing_local=False,
            vaxijen_threshold=0.4, algpred_threshold=0.3)


def test_eligible_fasta_excludes_conditional(tmp_path):
    mod = load_script("14_construct_evaluation.py")
    rows = [{
        "construct_id": "C1", "overall_status": "CONDITIONAL",
        "gate1_safety_antigenicity": "PASS", "construct_rank": 1,
        "adjuvant_name": "Adj", "length_aa": 10,
        "molecular_weight_kda": 1.0, "theoretical_pi": 7.0,
        "instability_index": 30.0, "aliphatic_index": 80.0,
        "gravy": -0.5, "antigenicity_score": 0.9,
    }]
    out = tmp_path / "eligible.fasta"
    n = mod.write_eligible_fasta(out, rows, {"C1": "ACDEFGHIKL"})
    assert n == 0
    assert out.read_text() == ""
