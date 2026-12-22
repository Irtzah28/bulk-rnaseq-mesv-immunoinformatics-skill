"""ANTIGENpro antigenicity alternative + external-server guidance sync.

ANTIGENpro (SCRATCH) probability >=0.5 and VaxiJen v2.0 tumour >=0.4 are
different models/scales. Ingest must apply the threshold of the method
named for the score (same pattern as B-17 toxin thresholds), never the
VaxiJen cutoff to an ANTIGENpro probability. The shared guidance constant
must keep naming every gate's server/options/automation status so
code-emitted instructions cannot drift from SKILL.md/README.md.
"""
import pytest

from stage2_schema import (
    EXTERNAL_SERVER_GUIDANCE,
    derive_gate_status,
    external_guidance_lines,
    resolve_antigenicity_threshold,
)
from conftest import load_script


def test_antigenicity_threshold_follows_named_method():
    assert resolve_antigenicity_threshold("ANTIGENpro (SCRATCH)") == 0.5
    assert resolve_antigenicity_threshold("antigenpro") == 0.5
    assert resolve_antigenicity_threshold("VaxiJen v2.0 tumour") == 0.4
    assert resolve_antigenicity_threshold("") == 0.4
    # Method column is authoritative over the tools list.
    assert resolve_antigenicity_threshold(
        "VaxiJen v2.0 tumour", "ANTIGENpro; AllerCatPro 2.0") == 0.4
    assert resolve_antigenicity_threshold(
        "ANTIGENpro", "VaxiJen; AllerCatPro 2.0") == 0.5
    # No method: tools naming ANTIGENpro (even ambiguously with VaxiJen)
    # uses the stricter 0.5 fail-closed until the method disambiguates.
    assert resolve_antigenicity_threshold("", "ANTIGENpro; ToxinPred2") == 0.5
    assert resolve_antigenicity_threshold("", "VaxiJen; ANTIGENpro") == 0.5
    # Custom VaxiJen cutoff still honoured for VaxiJen rows only.
    assert resolve_antigenicity_threshold(
        "VaxiJen", vaxijen_threshold=0.5) == 0.5
    assert resolve_antigenicity_threshold(
        "ANTIGENpro", vaxijen_threshold=0.3) == 0.5


def test_antigenpro_probability_not_passed_at_vaxijen_cutoff():
    # 0.45 would PASS at the VaxiJen 0.4 cutoff but is below the
    # ANTIGENpro 0.5 convention: verdict must follow the named model.
    status, _s, err = derive_gate_status(
        "antigenicity", score_raw="0.45", verdict_raw="Non-Antigen",
        threshold=resolve_antigenicity_threshold("ANTIGENpro"),
        score_passes_when="ge")
    assert err is None and status == "FAIL"
    status, _s, err = derive_gate_status(
        "antigenicity", score_raw="0.45", verdict_raw="Antigen",
        threshold=resolve_antigenicity_threshold("ANTIGENpro"),
        score_passes_when="ge")
    assert err is not None  # contradiction under the correct threshold
    status, _s, err = derive_gate_status(
        "antigenicity", score_raw="0.50", verdict_raw="Antigen",
        threshold=resolve_antigenicity_threshold("ANTIGENpro"),
        score_passes_when="ge")
    assert err is None and status == "PASS"


def _construct_row(antigenicity_score, verdict, method):
    return {"MESV_Construct_3": {
        "antigenicity_score": antigenicity_score,
        "antigen_verdict": verdict,
        "antigenicity_method": method,
        "allergen_verdict": "no evidence",
        "allergenicity_method": "AllerCatPro 2.0",
        "toxin_score": "0.32", "toxin_verdict": "Non-Toxin",
        "toxicity_method": "ToxinPred2 hybrid",
        "protein_sol_score": "0.491",
        "tools_used": "ANTIGENpro; AllerCatPro 2.0; ToxinPred2; Protein-Sol",
    }}


def test_construct_ingest_antigenpro_row():
    mod = load_script("14_construct_evaluation.py")
    constructs = [mod.ConstructInput(
        "MESV_Construct_3", "RS09", "N/A", "ACDEFGHIKLMNPQRSTVWY" * 3)]
    # Genuine ANTIGENpro-style probability above 0.5 ingests cleanly.
    mod.validate_external_constructs(
        constructs, _construct_row("0.72", "Antigen", "ANTIGENpro (SCRATCH)"),
        fill_missing_local=False, vaxijen_threshold=0.4,
        algpred_threshold=0.3)
    # 0.45 + Antigen verdict contradicts the ANTIGENpro 0.5 threshold.
    with pytest.raises(ValueError, match="contradiction"):
        mod.validate_external_constructs(
            constructs,
            _construct_row("0.45", "Antigen", "ANTIGENpro (SCRATCH)"),
            fill_missing_local=False, vaxijen_threshold=0.4,
            algpred_threshold=0.3)
    # The same 0.45 as a named VaxiJen tumour score is a legitimate PASS.
    mod.validate_external_constructs(
        constructs, _construct_row("0.45", "Antigen", "VaxiJen v2.0 tumour"),
        fill_missing_local=False, vaxijen_threshold=0.4,
        algpred_threshold=0.3)


def test_epitope_gate_antigenpro_threshold():
    mod = load_script("10_epitope_screening.py")
    ext = {"antigenicity_score": "0.45",
           "antigenicity_status": "Non-Antigen",
           "antigenicity_method": "ANTIGENpro",
           "tools_used": "ANTIGENpro; AllerCatPro 2.0"}
    status, score, _method = mod._external_gate(
        ext, "antigenicity", algpred_threshold=0.3, vaxijen_threshold=0.4)
    assert status == "FAIL" and score == 0.45
    ext["antigenicity_status"] = "Antigen"
    with pytest.raises(ValueError, match="contradiction"):
        mod._external_gate(ext, "antigenicity", algpred_threshold=0.3,
                           vaxijen_threshold=0.4)


def test_guidance_covers_every_gate_and_automation_status():
    for step in ("step2_1c", "step2_2b", "step2_4", "step2_5",
                 "step2_6", "step2_6b", "step2_9",
                 "fetch_external_screening"):
        assert step in EXTERNAL_SERVER_GUIDANCE, step
        joined = " ".join(external_guidance_lines(step))
        # Provenance + never-fabricate instruction on every gate.
        assert "SHA-256" in joined and "never fabricate" in joined, step
    screening = " ".join(
        external_guidance_lines("step2_1c")
        + external_guidance_lines("step2_2b")
        + external_guidance_lines("step2_4"))
    for token in ("VaxiJen", "tumour", "0.4", "Cloudflare",
                  "ANTIGENpro", "0.5", "scratch.proteomics.igb.uci.edu",
                  "AllerCatPro", "ToxinPred2", "0.6", "Protein-Sol",
                  "0.45"):
        assert token in screening, token
    folding = " ".join(external_guidance_lines("step2_5"))
    for token in ("ESMFold2", "MIT", "no PAE", "410", "MSA-only",
                  "esmfold2"):
        assert token in folding, token
    docking = " ".join(external_guidance_lines("step2_6"))
    assert "HDOCK" in docking and "account" in docking
    cimmsim = " ".join(external_guidance_lines("step2_9"))
    assert "account-gated" in cimmsim and "prepare-only" in cimmsim


def test_esmfold2_structure_source():
    mod = load_script("15_structure_validation.py")
    from pathlib import Path
    assert "esmfold2" in mod.STRUCTURE_SOURCES
    assert "esmfold2" in mod.PLDDT_BFACTOR_SOURCES
    assert "esmfold2" in mod.OPEN_DOCKING_SOURCES
    assert mod.infer_structure_source(
        None, False, Path("construct_esmfold2.pdb"), None) == "esmfold2"
    assert mod.docking_permitted_for_source("esmfold2", False) is True
