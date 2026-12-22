"""IFNepitope external IFN-gamma filter for HTL/MHC-II epitopes (Step 2.2b).

IFNepitope (Dhanda, Vir & Raghava, Biology Direct 2013, 8:30) predicts
IFN-gamma induction for MHC class II / T-helper epitopes only. Verified
live 2026-12-21 (hybrid method, main model): SHH AKKVFYVIETREPRE MERCI
POSITIVE score 1; five other GSE50760 HTL epitopes SVM NEGATIVE. The
local ifng_verdict composition heuristic called all six "Inducer", so
the external result must override that claim, and a missing result is
NOT_EVALUATED -- never an assumed inducer. Older external CSVs without
ifnepitope_* columns must keep ingesting unchanged.
"""
import csv

import pytest

from stage2_schema import external_guidance_lines, validate_ifnepitope_evidence
from conftest import load_script


def test_guidance_names_ifnepitope_htl_only():
    joined = " ".join(external_guidance_lines("step2_2b"))
    for token in ("IFNepitope", "HTL/MHC-II ONLY", "hybrid", "main",
                  "MERCI", "hyphenated", "result_page.php",
                  "NOT_EVALUATED", "never assumed inducer",
                  "10.1186/1745-6150-8-30", ">30"):
        assert token in joined, token


def test_real_gse50760_results_validate():
    verdict, score, method, err = validate_ifnepitope_evidence(
        {"ifnepitope_score": "1", "ifnepitope_verdict": "POSITIVE",
         "ifnepitope_method": "MERCI"}, "MHC-II", "AKKVFYVIETREPRE")
    assert (verdict, score, method, err) == ("POSITIVE", 1.0, "MERCI", None)
    verdict, score, method, err = validate_ifnepitope_evidence(
        {"ifnepitope_score": "-0.13028443", "ifnepitope_verdict": "NEGATIVE",
         "ifnepitope_method": "SVM"}, "MHC-II", "NGFRINLAKPRPGDP")
    assert verdict == "NEGATIVE" and score == -0.13028443 and err is None


def test_missing_evidence_is_not_evaluated_not_error():
    # No columns at all (older CSVs) and blank template cells alike.
    assert validate_ifnepitope_evidence({}, "MHC-II", "AKKVFYVIETREPRE") == (
        "NOT_EVALUATED", None, "", None)
    assert validate_ifnepitope_evidence(
        {"ifnepitope_score": "", "ifnepitope_verdict": "",
         "ifnepitope_method": ""}, "MHC-II")[0] == "NOT_EVALUATED"


def test_contradictions_and_partial_evidence_fail_closed():
    cases = [
        # POSITIVE with a negative score / NEGATIVE with positive score.
        {"ifnepitope_score": "-0.2", "ifnepitope_verdict": "POSITIVE",
         "ifnepitope_method": "SVM"},
        {"ifnepitope_score": "0.5", "ifnepitope_verdict": "NEGATIVE",
         "ifnepitope_method": "SVM"},
        # Zero is ambiguous; garbage verdict; partial evidence.
        {"ifnepitope_score": "0", "ifnepitope_verdict": "POSITIVE",
         "ifnepitope_method": "MERCI"},
        {"ifnepitope_score": "1", "ifnepitope_verdict": "Inducer",
         "ifnepitope_method": "MERCI"},
        {"ifnepitope_verdict": "POSITIVE"},
        {"ifnepitope_score": "1", "ifnepitope_verdict": "POSITIVE"},
        # Wrong model / unknown returned method.
        {"ifnepitope_score": "1", "ifnepitope_verdict": "POSITIVE",
         "ifnepitope_method": "MERCI", "ifnepitope_model": "rest"},
        {"ifnepitope_score": "1", "ifnepitope_verdict": "POSITIVE",
         "ifnepitope_method": "guess"},
    ]
    for ext in cases:
        verdict, _s, _m, err = validate_ifnepitope_evidence(
            ext, "MHC-II", "AKKVFYVIETREPRE")
        assert err is not None and verdict == "NOT_EVALUATED", ext


def test_evidence_rejected_for_ctl_and_bcell_and_long_peptides():
    ext = {"ifnepitope_score": "1", "ifnepitope_verdict": "POSITIVE",
           "ifnepitope_method": "MERCI"}
    for etype in ("MHC-I", "Linear-B-cell"):
        _v, _s, _m, err = validate_ifnepitope_evidence(ext, etype, "AKKVFYVIE")
        assert err is not None and "HTL/MHC-II" in err
    _v, _s, _m, err = validate_ifnepitope_evidence(ext, "MHC-II", "A" * 31)
    assert err is not None and ">30" in err


def _epitope(mod, etype, pep):
    return mod.UniqueEpitopeRow(
        epitope_type=etype, epitope=pep, length=len(pep), parent_count=1,
        parent_ids=["Q15465"], parent_genes=["SHH"], parent_accessions=["Q15465"],
        parent_positions="", bound_alleles_count=1,
        allele_panel_coverage_pct=10.0, bound_alleles="HLA-DRB1*01:01",
        min_percentile_rank=1.0, mean_percentile_rank=2.0, mean_score=0.9,
        class_rank_2_2a=1, predictor="NetMHCIIpan", threshold_2_2a=10.0,
        binding_priority_score=0.9)


def _ext_row(**over):
    row = {"allergenicity_status": "Non-Allergen",
           "allergenicity_method": "AllerCatPro 2.0",
           "toxicity_score": "-0.5", "toxicity_status": "Non-Toxin",
           "toxicity_method": "ToxinPred v1",
           "tools_used": "AllerCatPro 2.0; ToxinPred v1"}
    row.update(over)
    return row


def test_ingest_validation_htl_filter():
    mod = load_script("10_epitope_screening.py")
    eps = [_epitope(mod, "MHC-II", "AKKVFYVIETREPRE")]
    # Older CSV without ifnepitope columns still validates.
    mod.validate_external_map(
        eps, {("MHC-II", "AKKVFYVIETREPRE"): _ext_row()},
        fill_missing_local=False, algpred_threshold=0.3, vaxijen_threshold=0.4)
    # Genuine POSITIVE validates; contradictory NEGATIVE/+score blocks.
    mod.validate_external_map(
        eps, {("MHC-II", "AKKVFYVIETREPRE"): _ext_row(
            ifnepitope_score="1", ifnepitope_verdict="POSITIVE",
            ifnepitope_method="MERCI")},
        fill_missing_local=False, algpred_threshold=0.3, vaxijen_threshold=0.4)
    with pytest.raises(ValueError, match="IFNepitope"):
        mod.validate_external_map(
            eps, {("MHC-II", "AKKVFYVIETREPRE"): _ext_row(
                ifnepitope_score="0.5", ifnepitope_verdict="NEGATIVE",
                ifnepitope_method="SVM")},
            fill_missing_local=False, algpred_threshold=0.3,
            vaxijen_threshold=0.4)


def test_template_carries_ifnepitope_columns(tmp_path):
    mod = load_script("10_epitope_screening.py")
    eps = [_epitope(mod, "MHC-II", "AKKVFYVIETREPRE")]
    tpl, _fa = mod.export_external_template(tmp_path, tmp_path, eps, 0)
    with tpl.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        assert {"ifnepitope_score", "ifnepitope_verdict",
                "ifnepitope_method"} <= set(reader.fieldnames)
        rows = list(reader)
    assert rows[0]["ifnepitope_verdict"] == ""
