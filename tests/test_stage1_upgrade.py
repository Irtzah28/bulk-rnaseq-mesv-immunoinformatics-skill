import gzip
import json
import subprocess
import sys
import time
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import run_state  # noqa: E402
import stage1_utils  # noqa: E402


def _make_uniprot_entry(
    acc: str,
    gene_symbol: str,
    gene_id: str,
    loc: str,
    tm_count: int = 0,
    ec_len: int = 0,
    signal: bool = False,
    gpi_feature: bool = False,
    gpi_kw: bool = False,
    seq_len: int = 120,
) -> dict:
    features = []
    if signal:
        features.append({"type": "Signal", "description": "", "location": {"start": {"value": 1}, "end": {"value": 20}}})
    for idx in range(tm_count):
        s = 30 + idx * 25
        features.append({"type": "Transmembrane", "description": "Helical", "location": {"start": {"value": s}, "end": {"value": s + 20}}})
    if ec_len > 0:
        features.append(
            {
                "type": "Topological domain",
                "description": "Extracellular",
                "location": {"start": {"value": 21}, "end": {"value": 20 + ec_len}},
            }
        )
    if gpi_feature:
        features.append({"type": "Lipidation", "description": "GPI-anchor amidated", "location": {"start": {"value": seq_len}, "end": {"value": seq_len}}})

    keywords = [{"id": "KW-0336", "name": "GPI-anchor"}] if gpi_kw else []
    return {
        "primaryAccession": acc,
        "entryType": "UniProtKB reviewed (Swiss-Prot)",
        "organism": {"taxonId": 9606},
        "genes": [{"geneName": {"value": gene_symbol}}],
        "proteinDescription": {"recommendedName": {"fullName": {"value": f"Protein {gene_symbol}"}}},
        "comments": [{"commentType": "SUBCELLULAR LOCATION", "subcellularLocations": [{"location": {"value": loc}}]}],
        "keywords": keywords,
        "features": features,
        "uniProtkbCrossReferences": [{"database": "GeneID", "id": gene_id}],
        "sequence": {"value": "M" + ("A" * (seq_len - 1)), "length": seq_len},
    }


def _write_synthetic_human_cache(cache_path: Path, entries: list[dict]) -> None:
    import importlib.util

    spec = importlib.util.spec_from_file_location("s14", SCRIPTS_DIR / "04_target_prioritization.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    payload = mod._build_human_cache_payload(entries)
    mod._write_gzip_json_atomic(cache_path, payload)


# 1. Scope guardrail (ARCH-01)
def test_arch01_host_two_vaccine_scope_guardrail():
    assert stage1_utils.VALID_VACCINE_CONTEXTS == ("cancer_taa", "senolytic", "host_surfaceome")
    assert "infectious" not in stage1_utils.VALID_VACCINE_CONTEXTS

    skill_txt = (REPO_ROOT / "SKILL.md").read_text(encoding="utf-8")
    assert "Scope Guardrail" in skill_txt
    assert "Cancer TAA" in skill_txt and "Senolytic" in skill_txt

    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "04_target_prioritization.py"),
            "--run-dir",
            str(REPO_ROOT / "tests"),
            "--vaccine-context",
            "infectious",
        ],
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0


# 2, 3, 5, 10. Topology tiering, composite score, warm cache speed, unmapped biotypes & senolytic mode
def test_step14_topology_ranking_cache_biotype_and_senolytic(tmp_path: Path):
    run_dir = tmp_path / "gse133624_run"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "cache").mkdir(parents=True)

    # Pre-seed NCBI biotype cache so test is 100% offline-deterministic
    (run_dir / "cache" / "ncbi_gene_biotypes.json").write_text(
        json.dumps({"999901": "ncRNA", "999902": "pseudo"}),
        encoding="utf-8",
    )

    # High-LFC CA9 & CST1 vs low-LFC extreme-padj tie (LOWLFC_TIE), plus AURKA/MREG peripheral, GPI_FEAT, GPI_KW
    degs = pd.DataFrame(
        [
            {"gene_id": "768", "gene_symbol": "CA9", "baseMean": 1500.0, "log2FoldChange": 5.2, "log2FoldChange_shrunk": 5.1, "padj": 1e-18},
            {"gene_id": "1469", "gene_symbol": "CST1", "baseMean": 900.0, "log2FoldChange": 6.4, "log2FoldChange_shrunk": 6.3, "padj": 1e-16},
            {"gene_id": "1001", "gene_symbol": "LOWLFC_TIE", "baseMean": 500.0, "log2FoldChange": 1.05, "log2FoldChange_shrunk": 1.05, "padj": 1e-40},
            {"gene_id": "6790", "gene_symbol": "AURKA", "baseMean": 800.0, "log2FoldChange": 4.0, "log2FoldChange_shrunk": 4.0, "padj": 1e-15},
            {"gene_id": "55686", "gene_symbol": "MREG", "baseMean": 400.0, "log2FoldChange": 3.5, "log2FoldChange_shrunk": 3.5, "padj": 1e-14},
            {"gene_id": "2001", "gene_symbol": "GPI_FEAT", "baseMean": 600.0, "log2FoldChange": 3.0, "log2FoldChange_shrunk": 3.0, "padj": 1e-12},
            {"gene_id": "2002", "gene_symbol": "GPI_KW", "baseMean": 600.0, "log2FoldChange": 3.0, "log2FoldChange_shrunk": 3.0, "padj": 1e-12},
            {"gene_id": "10457", "gene_symbol": "GPNMB", "baseMean": 700.0, "log2FoldChange": 2.5, "log2FoldChange_shrunk": 2.5, "padj": 1e-10},
            {"gene_id": "567", "gene_symbol": "B2M", "baseMean": 700.0, "log2FoldChange": 2.5, "log2FoldChange_shrunk": 2.5, "padj": 1e-10},
            {"gene_id": "2003", "gene_symbol": "UNTAGGED_EQ", "baseMean": 700.0, "log2FoldChange": 2.5, "log2FoldChange_shrunk": 2.5, "padj": 1e-10},
            {"gene_id": "999901", "gene_symbol": "LINC00999", "baseMean": 120.0, "log2FoldChange": 3.1, "log2FoldChange_shrunk": 3.1, "padj": 1e-9},
            {"gene_id": "999902", "gene_symbol": "PSEUDO1", "baseMean": 80.0, "log2FoldChange": 2.2, "log2FoldChange_shrunk": 2.2, "padj": 1e-7},
        ]
    )
    degs.to_csv(run_dir / "tables" / "step1_3_significant_degs.csv", index=False)

    entries = [
        _make_uniprot_entry("Q16790", "CA9", "768", "Cell membrane", tm_count=1, ec_len=377, signal=True),
        _make_uniprot_entry("P01037", "CST1", "1469", "Secreted", tm_count=0, ec_len=0, signal=True),
        _make_uniprot_entry("P99901", "LOWLFC_TIE", "1001", "Cell membrane", tm_count=1, ec_len=150, signal=True),
        _make_uniprot_entry("O14965", "AURKA", "6790", "Cell membrane; Cytoplasm", tm_count=0, ec_len=0, signal=False),
        _make_uniprot_entry("Q8N565", "MREG", "55686", "Plasma membrane; Cytoplasmic vesicle membrane", tm_count=0, ec_len=0, signal=False),
        _make_uniprot_entry("P99902", "GPI_FEAT", "2001", "Cell membrane", tm_count=0, ec_len=0, gpi_feature=True),
        _make_uniprot_entry("P99903", "GPI_KW", "2002", "Cell membrane", tm_count=0, ec_len=0, gpi_kw=True),
        _make_uniprot_entry("Q14956", "GPNMB", "10457", "Cell membrane", tm_count=1, ec_len=450, signal=True),
        _make_uniprot_entry("P61769", "B2M", "567", "Secreted; Cell membrane", tm_count=0, ec_len=0, signal=True),
        _make_uniprot_entry("P99904", "UNTAGGED_EQ", "2003", "Cell membrane", tm_count=1, ec_len=200, signal=True),
    ]
    cache_path = tmp_path / "human_cache.json.gz"
    _write_synthetic_human_cache(cache_path, entries)

    t0 = time.monotonic()
    proc = subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "04_target_prioritization.py"),
            "--run-dir",
            str(run_dir),
            "--vaccine-context",
            "cancer_taa",
            "--uniprot-cache-path",
            str(cache_path),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    elapsed = time.monotonic() - t0
    assert elapsed < 30.0

    targets_df = pd.read_csv(run_dir / "tables" / "step1_4_prioritized_surface_targets.csv")
    excluded_df = pd.read_csv(run_dir / "tables" / "step1_4_excluded_peripheral_membrane.csv")
    unmapped_df = pd.read_csv(run_dir / "tables" / "step1_4_unmapped_degs.csv")

    # BIO-01 checks
    assert "AURKA" in set(excluded_df["gene_symbol"])
    assert "MREG" in set(excluded_df["gene_symbol"])
    assert "AURKA" not in set(targets_df["gene_symbol"])
    assert "MREG" not in set(targets_df["gene_symbol"])

    ca9_row = targets_df.loc[targets_df["gene_symbol"] == "CA9"].iloc[0]
    assert ca9_row["surface_tier"] == "Tier_1_Surface"
    assert int(ca9_row["max_ec_domain_len"]) == 377
    assert "GPI_FEAT" in set(targets_df["gene_symbol"])
    assert "GPI_KW" in set(targets_df["gene_symbol"])
    assert (run_dir / "tables" / "step1_4_target_proteins.fasta").exists()
    assert (run_dir / "tables" / "step1_4_tier1_surface_targets.fasta").exists()
    assert (run_dir / "tables" / "step1_4_tier2_secreted_targets.fasta").exists()

    # BIO-02 checks: CA9 and CST1 outrank LOWLFC_TIE
    rank_syms = list(targets_df["gene_symbol"])
    assert rank_syms.index("CA9") < rank_syms.index("LOWLFC_TIE")
    assert rank_syms.index("CST1") < rank_syms.index("LOWLFC_TIE")
    for col in ("padj_norm", "lfc_norm", "expr_norm", "tier_weight", "priority_score"):
        assert col in targets_df.columns

    # ENG-01 / ENG-03 / BIO-04 checks
    m14 = json.loads((run_dir / "metrics" / "step1_4_metrics.json").read_text(encoding="utf-8"))
    uc = m14["scientific_methods"]["uniprot_cache"]
    assert uc["cache_hit"] is True
    assert uc["cache_age_days"] is not None
    assert "api_retries" in m14["scientific_methods"]["uniprot_api_stats"]
    assert "failed_batches" in m14["scientific_methods"]["uniprot_api_stats"]
    assert "gene_name_fallback_hits" in m14["scientific_methods"]["uniprot_api_stats"]
    assert set(unmapped_df["biotype"]) == {"ncRNA", "pseudo"}

    # Senolytic mode: informational tags (0 bonus weight) + B2M caution + Tier 2 SASP CSV
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "04_target_prioritization.py"),
            "--run-dir",
            str(run_dir),
            "--vaccine-context",
            "senolytic",
            "--uniprot-cache-path",
            str(cache_path),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    sen_df = pd.read_csv(run_dir / "tables" / "step1_4_prioritized_surface_targets.csv")
    sasp_df = pd.read_csv(run_dir / "tables" / "step1_4_senolytic_sasp_tier2.csv")
    gpnmb_row = sen_df.loc[sen_df["gene_symbol"] == "GPNMB"].iloc[0]
    untagged_row = sen_df.loc[sen_df["gene_symbol"] == "UNTAGGED_EQ"].iloc[0]
    b2m_row = sen_df.loc[sen_df["gene_symbol"] == "B2M"].iloc[0]
    assert gpnmb_row["senolytic_marker_tag"] == "CURATED_SENOLYTIC_MARKER"
    assert float(gpnmb_row["priority_score"]) == pytest.approx(float(untagged_row["priority_score"]), abs=1e-6)
    assert b2m_row["context_caution_flag"] == "CAUTION_UBIQUITOUS_MHC_I_SUBUNIT"
    assert "CST1" in set(sasp_df["gene_symbol"])


# 4 & 7. LFC shrinkage + paired/singleton/confounding guard (BIO-03, BIO-06)
def test_step13_lfc_shrinkage_pairing_and_confounding(tmp_path: Path):
    run_dir = tmp_path / "de_run"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "cache").mkdir(parents=True)

    # Pre-seed MyGene cache to avoid network dependency
    genes = [f"G{i}" for i in range(1, 21)]
    rng = np.random.default_rng(123)
    samples = [f"S{i}" for i in range(1, 10)]  # 4 paired donors (8 samples) + 1 singleton donor (S9)
    donors = ["D1", "D1", "D2", "D2", "D3", "D3", "D4", "D4", "D5_SINGLE"]
    conds = ["normal", "tumor", "normal", "tumor", "normal", "tumor", "normal", "tumor", "tumor"]

    counts_data = {}
    for s, c in zip(samples, conds):
        base = rng.integers(50, 200, size=len(genes))
        if c == "tumor":
            base[:5] = base[:5] * 6  # true upregulated signal
        counts_data[s] = base
    counts_df = pd.DataFrame(counts_data, index=genes)
    counts_df.index.name = "gene_id"
    counts_df.to_csv(run_dir / "tables" / "step1_1_cleaned_counts.csv")

    meta_df = pd.DataFrame(
        {
            "sample_id": samples,
            "condition": conds,
            "patient_id": donors,
            "confounded_batch": ["B_norm" if c == "normal" else "B_tum" for c in conds],
        }
    )
    meta_df.to_csv(run_dir / "tables" / "step1_1_aligned_metadata.csv", index=False)

    # Run with paired_col + confounded covariate + drop_unpaired
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "03_differential_expression.py"),
            "--run-dir",
            str(run_dir),
            "--condition-col",
            "condition",
            "--case",
            "tumor",
            "--control",
            "normal",
            "--paired-col",
            "patient_id",
            "--covariate-cols",
            "confounded_batch",
            "--drop-unpaired",
            "--padj",
            "0.5",
            "--lfc",
            "0.5",
        ],
        capture_output=True,
        text=True,
        check=True,
    )

    all_df = pd.read_csv(run_dir / "tables" / "step1_3_deseq2_all_genes.csv")
    m13 = json.loads((run_dir / "metrics" / "step1_3_metrics.json").read_text(encoding="utf-8"))

    assert "log2FoldChange_raw" in all_df.columns
    assert "log2FoldChange_shrunk" in all_df.columns
    assert np.allclose(all_df["log2FoldChange"].dropna(), all_df["log2FoldChange_shrunk"].dropna())
    assert m13["lfc_shrinkage"]["applied"] is True
    assert m13["pairing_audit"]["paired_donors"] == 4
    assert m13["pairing_audit"]["singleton_donors"] == 1
    assert m13["pairing_audit"]["dropped_unpaired_samples"] == 1
    assert m13["design"]["formula"] == "~ patient_id + condition"
    assert any("confounded_batch" in fb for fb in m13["execution_telemetry"]["fallbacks_used"])

    # Verify graceful shrinkage fallback with --no-lfc-shrink
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "03_differential_expression.py"),
            "--run-dir",
            str(run_dir),
            "--condition-col",
            "condition",
            "--case",
            "tumor",
            "--control",
            "normal",
            "--no-lfc-shrink",
            "--padj",
            "0.5",
            "--lfc",
            "0.5",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    m13_noshrink = json.loads((run_dir / "metrics" / "step1_3_metrics.json").read_text(encoding="utf-8"))
    assert m13_noshrink["lfc_shrinkage"]["applied"] is False


# 6. Exact Chen et al. (2016) edgeR::filterByExpr (BIO-05)
def test_bio05_edger_filter_by_expr_and_override(tmp_path: Path):
    run_dir = tmp_path / "edger_run"
    counts_csv = tmp_path / "counts.csv"
    meta_csv = tmp_path / "meta.csv"

    # 2 groups of n=29 and n=30 -> n_min=29 > large_n=10 -> k = 10 + 19*0.7 = 23.3 -> ceil(k) = 24
    n_a, n_b = 29, 30
    samples = [f"A{i}" for i in range(n_a)] + [f"B{i}" for i in range(n_b)]
    groups = ["ctrl"] * n_a + ["case"] * n_b

    # All samples ~1M counts via background gene BG
    mat = {s: [1_000_000, 0, 0] for s in samples}
    # GENE_24 has 20 counts (>=10 CPM at 1M depth) in 24 samples -> PASS
    for s in samples[:24]:
        mat[s][1] = 20
    # GENE_23 has 20 counts in only 23 samples -> FAIL under edger, PASS under --min-samples 5
    for s in samples[:23]:
        mat[s][2] = 20

    df = pd.DataFrame(mat, index=["BG", "GENE_24", "GENE_23"])
    df.index.name = "gene_id"
    df.to_csv(counts_csv)
    pd.DataFrame({"sample_id": samples, "condition": groups}).to_csv(meta_csv, index=False)

    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "01_ingest_clean.py"),
            "--counts",
            str(counts_csv),
            "--metadata",
            str(meta_csv),
            "--group-col",
            "condition",
            "--run-dir",
            str(run_dir),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    m11 = json.loads((run_dir / "metrics" / "step1_1_metrics.json").read_text(encoding="utf-8"))
    cleaned = pd.read_csv(run_dir / "tables" / "step1_1_cleaned_counts.csv", index_col=0)
    assert m11["filtering_rule"]["n_min"] == 29
    assert m11["filtering_rule"]["k_exact"] == pytest.approx(23.3, abs=1e-4)
    assert m11["filtering_rule"]["k_ceil"] == 24
    assert "GENE_24" in cleaned.index
    assert "GENE_23" not in cleaned.index

    # Override with --min-samples 5 -> retains GENE_23
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "01_ingest_clean.py"),
            "--counts",
            str(counts_csv),
            "--metadata",
            str(meta_csv),
            "--min-samples",
            "5",
            "--run-dir",
            str(run_dir),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    m11_ov = json.loads((run_dir / "metrics" / "step1_1_metrics.json").read_text(encoding="utf-8"))
    cleaned_ov = pd.read_csv(run_dir / "tables" / "step1_1_cleaned_counts.csv", index_col=0)
    assert m11_ov["filtering_rule"]["filter_mode"] == "fixed"
    assert "GENE_23" in cleaned_ov.index


# 8. QC flagged-sample table, separated median_r/min_r, and 3 diagnostic classifications (ENG-04, UX-01)
def test_step12_outlier_diagnostics_and_separated_correlations(tmp_path: Path):
    run_dir = tmp_path / "qc_run"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)

    rng = np.random.default_rng(7)
    n_genes = 60
    genes = [f"G{i}" for i in range(n_genes)]

    # Base profiles: ctrl high on first 30 genes, case high on last 30 genes
    ctrl_base = np.array([1000.0] * 30 + [20.0] * 30)
    case_base = np.array([20.0] * 30 + [1000.0] * 30)

    samples = [f"C{i}" for i in range(1, 7)] + [f"T{i}" for i in range(1, 7)]
    groups = ["ctrl"] * 6 + ["case"] * 6
    mat = {}
    for i in range(1, 7):
        if i == 6:
            # C6 = POSSIBLE_LABEL_SWAP (labeled ctrl, actually case profile)
            mat[f"C{i}"] = np.round(case_base + rng.normal(0, 15, n_genes)).clip(min=1)
        else:
            mat[f"C{i}"] = np.round(ctrl_base + rng.normal(0, 15, n_genes)).clip(min=1)
    for i in range(1, 7):
        if i == 5:
            # T5 = LOW_DEPTH_OR_DROPOUT (<25% lib size and >25% gene dropout)
            v = np.round((case_base * 0.1) + rng.normal(0, 3, n_genes)).clip(min=0)
            v[:35] = 0
            mat[f"T{i}"] = v
        elif i == 6:
            # T6 = BIOLOGICAL_HETEROGENEITY_WARN (same depth/genes, stays on case side, altered noise)
            v = case_base.copy()
            v[30:45] = 30.0
            v[45:60] = 3500.0
            mat[f"T{i}"] = np.round(v).clip(min=1)
        else:
            mat[f"T{i}"] = np.round(case_base + rng.normal(0, 10, n_genes)).clip(min=1)

    c_df = pd.DataFrame(mat, index=genes)
    c_df.index.name = "gene_id"
    c_df.to_csv(run_dir / "tables" / "step1_1_cleaned_counts.csv")
    pd.DataFrame({"sample_id": samples, "condition": groups}).to_csv(
        run_dir / "tables" / "step1_1_aligned_metadata.csv", index=False
    )

    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "02_exploratory_qc.py"),
            "--run-dir",
            str(run_dir),
            "--group-col",
            "condition",
            "--top-genes",
            "50",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    m12 = json.loads((run_dir / "metrics" / "step1_2_metrics.json").read_text(encoding="utf-8"))
    sum12 = (run_dir / "metrics" / "step1_2_summary.md").read_text(encoding="utf-8")
    diag_by_sample = {r["sample_id"]: r for r in m12["flagged_samples_table"]}

    assert diag_by_sample["C6"]["diagnostic_classification"] == "POSSIBLE_LABEL_SWAP"
    assert diag_by_sample["T5"]["diagnostic_classification"] == "LOW_DEPTH_OR_DROPOUT"
    assert diag_by_sample["T6"]["diagnostic_classification"] == "BIOLOGICAL_HETEROGENEITY_WARN"
    assert "within_group_median_r" in diag_by_sample["C6"]
    assert "within_group_min_r" in diag_by_sample["C6"]
    assert "Flagged Outlier Sample Diagnostics" in sum12


# 9 & 11. execution_telemetry, SHA-256 config_hash, run_state staleness & stage1_handoff gate (ENG-02)
def test_telemetry_config_hash_run_state_and_handoff_gate(tmp_path: Path):
    in_file = tmp_path / "input.csv"
    in_file.write_text("a,b\n1,2\n", encoding="utf-8")
    h1 = stage1_utils.compute_config_hash({"padj": 0.05}, [in_file])
    h2 = stage1_utils.compute_config_hash({"padj": 0.01}, [in_file])
    assert h1 != h2

    in_file.write_text("a,b\n1,3\n", encoding="utf-8")
    h3 = stage1_utils.compute_config_hash({"padj": 0.05}, [in_file])
    assert h1 != h3

    run_dir = tmp_path / "state_run"
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "tables").mkdir(parents=True)

    run_state.update_step_state(run_dir, "step0_0", "COMPLETED", config_hash="h0")
    run_state.update_step_state(run_dir, "step1_1", "COMPLETED", config_hash="h1")
    run_state.update_step_state(run_dir, "step1_2", "COMPLETED", config_hash="h2")
    run_state.update_step_state(run_dir, "step1_3", "COMPLETED", config_hash="h3")
    run_state.update_step_state(run_dir, "step1_4", "COMPLETED", config_hash="h4")
    run_state.update_step_state(run_dir, "step1_5", "COMPLETED", config_hash="h5")
    run_state.update_step_state(run_dir, "stage1_report", "COMPLETED", config_hash="hr")

    # Mutating step1_1 config_hash must mark downstream steps STALE
    st_after = run_state.update_step_state(run_dir, "step1_1", "COMPLETED", config_hash="h1_new")
    for dep in ("step1_2", "step1_3", "step1_4", "step1_5", "stage1_report"):
        assert st_after["steps"][dep]["status"] == "STALE"

    handoff_blocked = run_state.write_stage1_handoff(run_dir)
    assert handoff_blocked["run_state_status"] == "BLOCKED_STALE_OR_FAILED"

    # Re-complete downstream steps -> CLEAN
    for sk, ch in [("step1_2", "h2"), ("step1_3", "h3"), ("step1_4", "h4"), ("step1_5", "h5"), ("stage1_report", "hr")]:
        run_state.update_step_state(run_dir, sk, "COMPLETED", config_hash=ch)
    handoff_clean = run_state.write_stage1_handoff(run_dir)
    assert handoff_clean["run_state_status"] == "CLEAN"
    snap = run_state.format_status_snapshot(run_dir)
    assert len(snap.splitlines()) <= 25


# 12. Windows spaces-in-path test + report_builder.py end-to-end
def test_windows_spaces_in_path_and_report_builder(tmp_path: Path):
    space_dir = tmp_path / "run with spaces 2026"
    (space_dir / "tables").mkdir(parents=True)
    (space_dir / "metrics").mkdir(parents=True)
    (space_dir / "figures").mkdir(parents=True)

    counts = pd.DataFrame(
        {
            "S1": [100, 200, 300, 400, 500, 600],
            "S2": [110, 210, 310, 410, 510, 610],
            "S3": [100, 800, 900, 1000, 1100, 1200],
            "S4": [105, 820, 910, 1020, 1120, 1220],
        },
        index=[f"G{i}" for i in range(1, 7)],
    )
    counts.index.name = "gene_id"
    counts_p = space_dir / "raw counts.csv"
    meta_p = space_dir / "sample meta.csv"
    counts.to_csv(counts_p)
    pd.DataFrame({"sample_id": ["S1", "S2", "S3", "S4"], "condition": ["ctrl", "ctrl", "case", "case"]}).to_csv(
        meta_p, index=False
    )

    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "01_ingest_clean.py"),
            "--counts",
            str(counts_p),
            "--metadata",
            str(meta_p),
            "--run-dir",
            str(space_dir),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "02_exploratory_qc.py"),
            "--run-dir",
            str(space_dir),
            "--group-col",
            "condition",
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    subprocess.run(
        [
            sys.executable,
            str(SCRIPTS_DIR / "report_builder.py"),
            "--run-dir",
            str(space_dir),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert (space_dir / "reports" / "pipeline_report.html").exists()
    assert (space_dir / "run_state.json").exists()
    assert (space_dir / "RUN_PROGRESS.md").exists()
    assert (space_dir / "stage1_handoff.json").exists()
