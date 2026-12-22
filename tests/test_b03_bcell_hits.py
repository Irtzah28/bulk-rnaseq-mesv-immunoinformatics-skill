"""B-03: B-cell allergen/toxin hits must FAIL, never CAUTION/PASS.

Allergenicity is most directly relevant to B-cell/antibody epitopes
(IgE-mediated allergy); downgrading those hits was immunologically
backwards.
"""
from conftest import load_script

mod = load_script("10_epitope_screening.py")


def _epitope(epitope_type, pep):
    return mod.UniqueEpitopeRow(
        class_rank_2_2a=1, epitope_type=epitope_type, epitope=pep,
        length=len(pep), parent_count=1, parent_ids=["SEG1"],
        parent_accessions=["P00000"], parent_genes=["GENE1"],
        parent_positions="1-15", bound_alleles_count=1,
        allele_panel_coverage_pct=10.0, bound_alleles="HLA-A*02:01",
        min_percentile_rank=0.5, mean_percentile_rank=0.5,
        mean_score=0.9, threshold_2_2a=2.0,
        binding_priority_score=0.9, predictor="test",
    )


def _screen(row, allergen=None, toxin=None):
    screened, *_ = mod.screen_epitopes(
        [row],
        allergen_6mers=allergen or {},
        toxin_6mers=toxin or {},
        human_9mers={},
        kt_threshold=0.0,  # isolate allergen/toxin gates from KT
        vaxijen_threshold=0.4,
        algpred_threshold=0.3,
        external_map=None,
        fill_missing_local=False,
        weights=(0.25, 0.25, 0.25, 0.25),
    )
    return screened[0]


PEP = "ACDEFGHIKLMNPQR"  # contains 7-mer ACDEFGH


def test_bcell_allergen_hit_fails_overall():
    s = _screen(_epitope("Linear-B-cell", PEP),
                allergen={"ACDEFGH": {"P99999"}})
    assert s.allergenicity_status == "FAIL"
    assert s.overall_status == "FAIL"
    assert s.failed_gate == "GATE1_ALLERGEN"


def test_bcell_toxin_hit_fails_overall():
    s = _screen(_epitope("Linear-B-cell", PEP),
                toxin={"ACDEFGH": {"P88888"}})
    assert s.toxicity_status == "FAIL"
    assert s.overall_status == "FAIL"
    assert s.failed_gate == "GATE2_TOXIN"


def test_tcell_hits_still_fail():
    for etype in ("MHC-I", "MHC-II"):
        s = _screen(_epitope(etype, PEP), allergen={"ACDEFGH": {"P99999"}})
        assert s.allergenicity_status == "FAIL"
        assert s.overall_status == "FAIL"


def test_clean_bcell_passes_and_tcell_antigenicity_not_faked():
    s = _screen(_epitope("Linear-B-cell", PEP))
    assert s.overall_status == "PASS"
    t = _screen(_epitope("MHC-I", "ACDEFGHIK"))
    # Absent external T-cell antigenicity is NOT_GATED, not a fabricated PASS.
    assert t.antigenicity_status == "NOT_GATED"
