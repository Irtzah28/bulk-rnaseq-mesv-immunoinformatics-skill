"""B-17/B-18: genuine external-server output must ingest correctly.

B-17: the pipeline export directs researchers to ToxinPred2 (hybrid
score, server threshold 0.6), but ingest applied the ToxinPred v1 SVM
threshold (0.0), so genuine Non-Toxin scores like 0.32 manufactured
verdict/score contradictions. Threshold must follow the named method.

B-18: AllerCatPro contaminates the last record of a multipart batch
(reported length > submitted). The helper appends a sacrificial dummy
and verifies reported lengths fail-closed.
"""
from stage2_schema import derive_gate_status, resolve_toxin_threshold
from conftest import load_script


def test_toxin_threshold_follows_named_method():
    assert resolve_toxin_threshold("ToxinPred2 hybrid") > 0.6
    assert resolve_toxin_threshold("ToxinPred 3.0") > 0.6
    assert resolve_toxin_threshold("ToxinPred SVM") == 0.0
    assert resolve_toxin_threshold("") == 0.0


def test_genuine_toxinpred2_scores_ingest():
    # Real 2026-12-21 construct scores: 0.27 / -0.26 / 0.32 Non-Toxin.
    for score in ("0.27", "-0.26", "0.32", "0.60"):
        status, _s, err = derive_gate_status(
            "toxicity", score_raw=score, verdict_raw="Non-Toxin",
            threshold=resolve_toxin_threshold("ToxinPred2"),
            score_passes_when="lt")
        assert err is None and status == "PASS", (score, err)
    status, _s, err = derive_gate_status(
        "toxicity", score_raw="0.85", verdict_raw="Toxin",
        threshold=resolve_toxin_threshold("ToxinPred2"),
        score_passes_when="lt")
    assert err is None and status == "FAIL"
    # Contradiction still caught under the correct threshold.
    _st, _s, err = derive_gate_status(
        "toxicity", score_raw="0.85", verdict_raw="Non-Toxin",
        threshold=resolve_toxin_threshold("ToxinPred2"),
        score_passes_when="lt")
    assert err is not None


def test_construct_ingest_accepts_toxinpred2_row():
    mod = load_script("14_construct_evaluation.py")
    constructs = [mod.ConstructInput(
        "MESV_Construct_3", "RS09", "N/A", "ACDEFGHIKLMNPQRSTVWY" * 3)]
    row = {"MESV_Construct_3": {
        "antigenicity_score": "0.9", "antigen_verdict": "Antigen",
        "antigenicity_method": "VaxiJen v2.0 tumour",
        "allergen_verdict": "no evidence",
        "allergenicity_method": "AllerCatPro 2.0",
        "toxin_score": "0.32", "toxin_verdict": "Non-Toxin",
        "toxicity_method": "ToxinPred2 hybrid",
        "protein_sol_score": "0.491",
        "tools_used": "VaxiJen; AllerCatPro 2.0; ToxinPred2; Protein-Sol",
    }}
    mod.validate_external_constructs(
        constructs, row, fill_missing_local=False,
        vaxijen_threshold=0.4, algpred_threshold=0.3)


def test_allercatpro_dummy_and_length_guard(monkeypatch):
    fx = load_script("fetch_external_screening.py")
    captured = {}

    class Resp:
        status_code = 200
        url = fx.ALLERCATPRO_URL
        text = ('<a href="AllerCatPro2_prediction_1.csv">csv</a>')

        def raise_for_status(self):
            pass

    class CsvResp:
        status_code = 200
        text = (
            '"Protein","Sequence Length","Result","Comment"\n'
            '"C1","9","no evidence","no hits"\n'
            '"TRAILING_DUMMY_IGNORE","45","no evidence","no hits"\n'
        )

        def raise_for_status(self):
            pass

    def fake_post(url, files=None, data=None, headers=None, timeout=None):
        captured["payload"] = files["seqfile"][1].decode()
        return Resp()

    monkeypatch.setattr(fx.requests, "post", fake_post)
    monkeypatch.setattr(fx.requests, "get", lambda *a, **k: CsvResp())
    out = fx.query_allercatpro([("C1", "ACDEFGHIK")], retries=1)
    assert "TRAILING_DUMMY_IGNORE" in captured["payload"]
    assert list(out) == ["C1"]

    # Contaminated length for a real record must fail closed.
    CsvResp.text = (
        '"Protein","Sequence Length","Result","Comment"\n'
        '"C1","24","no evidence","no hits"\n'
        '"TRAILING_DUMMY_IGNORE","45","no evidence","no hits"\n'
    )
    try:
        fx.query_allercatpro([("C1", "ACDEFGHIK")], retries=1)
        raise AssertionError("length mismatch was not rejected")
    except RuntimeError as exc:
        assert "length mismatch" in str(exc)
