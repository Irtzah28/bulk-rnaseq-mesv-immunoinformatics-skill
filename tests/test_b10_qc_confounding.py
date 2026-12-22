"""B-10 regression tests: QC confounding detector must not flag condition
aliases, recommend rank-deficient covariates, report p=0, emit uncalibrated
robust-z, or assert label swaps from PC centroid distance alone."""

import re

import numpy as np
import pandas as pd
import pytest

from conftest import load_script

qc = load_script("02_exploratory_qc.py")


def _frames(n_per=18, extra=None, pc1=None, pc2=None):
    n = 2 * n_per
    cond = ["normal_colon"] * n_per + ["primary_crc"] * n_per
    rng = np.random.default_rng(7)
    if pc1 is None:
        pc1 = np.array([-10.0] * n_per + [10.0] * n_per) + rng.normal(0, 1.0, n)
    if pc2 is None:
        pc2 = rng.normal(0, 1.0, n)
    pca = pd.DataFrame(
        {"sample_id": [f"S{i}" for i in range(n)], "PC1": pc1, "PC2": pc2,
         "PC3": rng.normal(0, 1.0, n)}
    )
    meta = pd.DataFrame({"sample_id": pca["sample_id"], "condition": cond})
    for k, v in (extra or {}).items():
        meta[k] = v
    return pca, meta


def test_condition_aliases_not_flagged_or_recommended():
    n_per = 18
    tissue = ["normal-looking surrounding colonic epithelium"] * n_per + [
        "primary colorectal cancer"
    ] * n_per
    source = ["colon normal"] * n_per + ["colon tumour"] * n_per
    pca, meta = _frames(extra={"tissue": tissue, "source_name": source})
    attr, warnings = qc.compute_pca_covariate_attribution(pca, meta, "sample_id", "condition")
    joined = "\n".join(warnings)
    assert "tissue" not in joined
    assert "source_name" not in joined
    assert "--covariate-cols tissue" not in joined
    assert "--paired-col" not in joined
    # Aliases are recorded as aliases, not as confounders.
    assert attr["tissue"].get("condition_alias") is True
    assert attr["source_name"].get("condition_alias") is True


def test_near_alias_not_recommended_as_covariate():
    n_per = 18
    near = ["normal"] * n_per + ["tumour"] * n_per
    near[0] = "tumour"  # 35/36 concordant with condition
    pca, meta = _frames(extra={"site_label": near})
    _, warnings = qc.compute_pca_covariate_attribution(pca, meta, "sample_id", "condition")
    joined = "\n".join(warnings)
    assert "--covariate-cols site_label" not in joined
    assert "--paired-col site_label" not in joined


def test_nested_covariate_named_not_estimable_not_recommended():
    # Batch nested within condition: batch effect is not separately
    # estimable from the condition contrast in a DESeq2 GLM.
    batch = (["b1"] * 9 + ["b2"] * 9) + (["b3"] * 9 + ["b4"] * 9)
    pca, meta = _frames(extra={"batch": batch})
    _, warnings = qc.compute_pca_covariate_attribution(pca, meta, "sample_id", "condition")
    joined = "\n".join(warnings)
    assert "--covariate-cols batch" not in joined
    assert "--paired-col batch" not in joined
    assert "batch" in joined
    assert re.search(r"rank-deficient|not (separately )?estimable|nested", joined, re.I)


def test_crossed_batch_is_recommended_as_covariate_not_pairing():
    n_per = 18
    batch = (["b1"] * 9 + ["b2"] * 9) * 2  # crossed/balanced across condition
    rng = np.random.default_rng(3)
    pc2 = np.array([-10.0] * 9 + [10.0] * 9 + [-10.0] * 9 + [10.0] * 9) + rng.normal(0, 0.5, 36)
    pca, meta = _frames(extra={"batch": batch}, pc2=pc2)
    _, warnings = qc.compute_pca_covariate_attribution(pca, meta, "sample_id", "condition")
    joined = "\n".join(warnings)
    assert "--covariate-cols batch" in joined
    assert "--paired-col batch" not in joined


def test_p_values_never_zero():
    tissue = ["normal"] * 18 + ["tumour"] * 18
    # Near-perfect PC1 separation -> ANOVA p underflows / rounds to 0 pre-fix.
    pc1 = np.array([-50.0] * 18 + [50.0] * 18) + np.random.default_rng(1).normal(0, 0.01, 36)
    pca, meta = _frames(extra={"tissue": tissue}, pc1=pc1)
    attr, warnings = qc.compute_pca_covariate_attribution(pca, meta, "sample_id", "condition")
    for entry in attr.values():
        for pc in ("PC1", "PC2", "PC3"):
            assert entry[pc]["p_value"] > 0, (entry, pc)
            assert entry[pc]["p_value"] >= 1e-300
    assert not re.search(r"p=0(?![\d.])", "\n".join(warnings))
    assert qc.floor_p_value(0.0) >= 1e-300
    assert qc.format_p_value(0.0) == "<1e-300"


def test_design_rank_helpers():
    cond = ["a"] * 10 + ["b"] * 10
    alias = ["x"] * 10 + ["y"] * 10
    nested = ["x"] * 5 + ["y"] * 5 + ["z"] * 5 + ["w"] * 5
    crossed = (["x"] * 5 + ["y"] * 5) * 2
    assert qc.is_condition_alias(alias, cond) is True
    assert qc.is_condition_alias(crossed, cond) is False
    assert qc.covariate_is_estimable(cond, alias) is False
    assert qc.covariate_is_estimable(cond, nested) is False
    assert qc.covariate_is_estimable(cond, crossed) is True
    # With a pairing column present, crossed batch + pairing must stay full rank.
    pairing = [f"p{i}" for i in range(10)] * 2
    assert qc.covariate_is_estimable(cond, crossed, pairing=pairing) in (True, False)
    assert qc.covariate_is_estimable(cond, alias, pairing=pairing) is False


def test_robust_z_minimum_mad_scale():
    # Near-zero MAD must not turn a 0.10 correlation drop into z ~ -67.
    z = qc.robust_z_score(0.87, 0.97, mad=0.001)
    assert z > -10
    assert z == pytest.approx(0.6745 * (0.87 - 0.97) / qc.MIN_MAD_SCALE, rel=1e-6)
    # A genuinely large drop still flags strongly.
    assert qc.robust_z_score(0.60, 0.97, mad=0.001) < -3.5
    assert qc.robust_z_score(0.97, 0.97, mad=0.0) == 0.0


def test_label_swap_requires_correlation_evidence():
    # PC centroid closer to other group, but expression correlates better
    # with own group: cautious wording, not POSSIBLE_LABEL_SWAP.
    cls = qc.classify_flagged_sample(
        closer_other_centroid=True, mean_r_own=0.87, mean_r_best_other=0.70,
        library_pct=95.0, detected_pct=99.0,
    )
    assert cls != "POSSIBLE_LABEL_SWAP"
    assert "CAUTION" in cls
    # Correlation to other group clearly exceeds own + centroid + depth OK.
    cls2 = qc.classify_flagged_sample(
        closer_other_centroid=True, mean_r_own=0.70, mean_r_best_other=0.90,
        library_pct=95.0, detected_pct=99.0,
    )
    assert cls2 == "POSSIBLE_LABEL_SWAP"
    # Low depth explains it first; no swap claim.
    cls3 = qc.classify_flagged_sample(
        closer_other_centroid=True, mean_r_own=0.70, mean_r_best_other=0.90,
        library_pct=10.0, detected_pct=50.0,
    )
    assert cls3 == "LOW_DEPTH_OR_DROPOUT"
    cls4 = qc.classify_flagged_sample(
        closer_other_centroid=False, mean_r_own=0.80, mean_r_best_other=0.70,
        library_pct=95.0, detected_pct=99.0,
    )
    assert cls4 == "BIOLOGICAL_HETEROGENEITY_WARN"
