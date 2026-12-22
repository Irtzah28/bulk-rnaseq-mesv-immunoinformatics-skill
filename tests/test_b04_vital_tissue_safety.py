"""B-04: caution tiers must not pass by default; partial data is never SAFE."""
import pytest

from conftest import load_script

mod = load_script("07_vital_tissue_safety.py")


def complete_tissues(**overrides):
    t = {o: 1.0 for o in mod.VITAL_ORGANS + mod.TIER2_ORGANS}
    t["pancreatic islets"] = 1.0  # residual somatic tissue
    t.update(overrides)
    return t


def complete_immune(**overrides):
    i = {"neutrophil": 1.0, "t-cell": 1.0, "b-cell": 1.0}
    i.update(overrides)
    return i


def classify(t=None, i=None, **kw):
    kw.setdefault("expected_tissues", set(complete_tissues()))
    kw.setdefault("expected_immune_cells", set(complete_immune()))
    return mod.classify_safety(
        complete_tissues() if t is None else t,
        complete_immune() if i is None else i, **kw)


def test_clean_safe_passes():
    r = classify()
    assert r["safety_tier"] == "SAFE" and r["status"] == "PASS"
    assert r["caution_override"] is False


@pytest.mark.parametrize("overrides,immune,tier", [
    ({"heart muscle": 20.0}, None, "CAUTION"),
    ({"stomach": 293.9}, None, "HIGH_MUCOSAL_RISK_CAUTION"),   # CA9-like
    ({"skin": 110.2}, None, "HIGH_MUCOSAL_RISK_CAUTION"),      # NECTIN4-like
    ({"skin": 30.0}, None, "CAUTION_MUCOSAL_OFFTARGET"),
    ({"pancreatic islets": 80.0}, None, "OTHER_SOMATIC_TISSUE_CAUTION"),
    (None, {"neutrophil": 1477.6}, "SAFE_WITH_HIGH_IMMUNE_CAUTION"),  # CXCR1-like
])
def test_caution_tiers_fail_by_default(overrides, immune, tier):
    t = complete_tissues(**(overrides or {}))
    i = complete_immune(**(immune or {}))
    r = classify(t, i)
    assert r["safety_tier"] == tier
    assert r["status"] == "FAIL"
    assert r["caution_override"] is False


def test_allow_caution_passes_with_stamp():
    r = classify(complete_tissues(stomach=293.9), allow_caution=True)
    assert r["status"] == "PASS"
    assert r["caution_override"] is True
    assert r["override_source"] == "--allow-caution"
    assert "PASS_WITH_CAUTION_OVERRIDE" in r["reason"]
    # Headline pan-tissue max must not understate the stomach value.
    assert r["pan_tissue_max_ntpm"] == 293.9
    assert r["pan_tissue_max_organ"] == "stomach"


def test_exclude_vetoes_override_allow_caution():
    r = classify(complete_tissues(stomach=293.9),
                 allow_caution=True, exclude_high_mucosal=True)
    assert r["status"] == "FAIL"
    r = classify(i=complete_immune(neutrophil=500.0),
                 allow_caution=True, exclude_high_immune=True)
    assert r["status"] == "FAIL"


def test_unsafe_never_passes_even_with_override():
    r = classify(complete_tissues(**{"heart muscle": 80.0}), allow_caution=True)
    assert r["safety_tier"] == "UNSAFE" and r["status"] == "FAIL"


@pytest.mark.parametrize("drop_tissue,drop_immune", [
    ("heart muscle", None), ("stomach", None),
    ("pancreatic islets", None), (None, "neutrophil"),
])
def test_partial_data_is_not_evaluated_never_safe(drop_tissue, drop_immune):
    t, i = complete_tissues(), complete_immune()
    if drop_tissue:
        del t[drop_tissue]
    if drop_immune:
        del i[drop_immune]
    r = classify(t, i, allow_caution=True)
    assert r["safety_tier"] == "NOT_EVALUATED"
    assert r["status"] == "FAIL"


def test_absent_gene_and_absent_immune_fail():
    r = classify({}, complete_immune())
    assert r["safety_tier"] == "UNVERIFIED_ABSENT" and r["status"] == "FAIL"
    r = mod.classify_safety(complete_tissues(), {})
    assert r["safety_tier"] == "NOT_EVALUATED" and r["status"] == "FAIL"


@pytest.mark.parametrize("organ,value,tier,status", [
    ("heart muscle", 14.99, "SAFE", "PASS"),
    ("heart muscle", 15.0, "CAUTION", "FAIL"),
    ("heart muscle", 49.99, "CAUTION", "FAIL"),
    ("heart muscle", 50.0, "UNSAFE", "FAIL"),
    ("stomach", 24.99, "SAFE", "PASS"),
    ("stomach", 25.0, "CAUTION_MUCOSAL_OFFTARGET", "FAIL"),
    ("stomach", 99.99, "CAUTION_MUCOSAL_OFFTARGET", "FAIL"),
    ("stomach", 100.0, "HIGH_MUCOSAL_RISK_CAUTION", "FAIL"),
])
def test_threshold_boundaries(organ, value, tier, status):
    r = classify(complete_tissues(**{organ: value}))
    assert r["safety_tier"] == tier and r["status"] == status


def test_threshold_ordering_validated():
    with pytest.raises(ValueError):
        classify(max_vital_ntpm=50.0, caution_vital_ntpm=15.0)
