import csv
import gzip
import importlib.util
import json
import subprocess
import sys
import zipfile
from pathlib import Path
from unittest import mock

import pandas as pd
import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = REPO_ROOT / "scripts"
PYTHON_EXE = sys.executable

if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import run_state  # noqa: E402
import stage2_gate_renderer  # noqa: E402
import stage2_report_builder  # noqa: E402


def _load_mod(script_name: str, alias: str):
    spec = importlib.util.spec_from_file_location(alias, SCRIPTS_DIR / script_name)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[alias] = mod
    spec.loader.exec_module(mod)
    return mod


m06 = _load_mod("06_ectodomain_extraction.py", "m06_ecto")
m07 = _load_mod("07_vital_tissue_safety.py", "m07_safety")
m08 = _load_mod("08_antigen_screening.py", "m08_ant")
m08b = _load_mod("08b_target_evidence_curation.py", "m08b_ev")
m10 = _load_mod("10_epitope_screening.py", "m10_scr")
m11 = _load_mod("11_epitope_shortlisting.py", "m11_short")
m13 = _load_mod("13_construct_assembly.py", "m13_asm")
m14 = _load_mod("14_construct_evaluation.py", "m14_eval")
m15 = _load_mod("15_structure_validation.py", "m15_str")
m17 = _load_mod("17_codon_optimization.py", "m17_cod")
m18 = _load_mod("18_insilico_cloning.py", "m18_cln")
m19 = _load_mod("19_immune_simulation.py", "m19_imm")


def _write_minimal_pdb(path: Path, seq: str, plddt: float = 80.0) -> None:
    aa3 = {
        "A": "ALA", "C": "CYS", "D": "ASP", "E": "GLU", "F": "PHE",
        "G": "GLY", "H": "HIS", "I": "ILE", "K": "LYS", "L": "LEU",
        "M": "MET", "N": "ASN", "P": "PRO", "Q": "GLN", "R": "ARG",
        "S": "SER", "T": "THR", "V": "VAL", "W": "TRP", "Y": "TYR",
    }
    lines = []
    atom_id = 1
    for i, aa in enumerate(seq, start=1):
        resn = aa3.get(aa, "ALA")
        x0 = float(i) * 3.8
        for aname, dx, dy, dz in (
            ("N", -0.5, 0.0, 0.0),
            ("CA", 0.0, 0.0, 0.0),
            ("C", 0.5, 0.2, 0.0),
            ("O", 0.5, 1.2, 0.0),
        ):
            lines.append(
                f"ATOM  {atom_id:5d}  {aname:<3s} {resn:3s} A{i:4d}    "
                f"{x0+dx:8.3f}{dy:8.3f}{dz:8.3f}  1.00{plddt:6.2f}           {aname[0]}\n"
            )
            atom_id += 1
    lines.append("END\n")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(lines), encoding="utf-8")


# ---------------------------------------------------------------------------
# 1. Multi-Segment Ectodomain Split (06 + 08)
# ---------------------------------------------------------------------------
def test_1_multisegment_ectodomain_split_and_08_keying(tmp_path: Path, monkeypatch):
    run_dir = tmp_path / "run_seg"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "data").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "figures").mkdir(parents=True)

    # 3-loop SLC44A5 protein (300 aa, 3 extracellular loops >= 20 aa)
    full_seq = ("A" * 20) + ("M" * 20) + ("CDEFGHIKLMNPQRSTVWYACDEFGHIKLM" ) + ("L" * 20) + ("QRSTVWYACDEFGHIKLMNPQRSTVWY" ) + ("V" * 20) + ("W" * 35) + ("I" * 20)
    # Pad to 300 aa cleanly
    full_seq = (full_seq + "A" * 300)[:300]
    in_fa = run_dir / "tables" / "step1_4_target_proteins.fasta"
    in_fa.write_text(f">Q8N2U0|SLC44A5|tier=Tier_1_Surface\n{full_seq}\n", encoding="utf-8")

    uniprot_entry = {
        "primaryAccession": "Q8N2U0",
        "genes": [{"geneName": {"value": "SLC44A5"}}],
        "features": [
            {"type": "Transmembrane", "description": "Helical", "location": {"start": {"value": 1}, "end": {"value": 20}}},
            {"type": "Topological domain", "description": "Extracellular", "location": {"start": {"value": 21}, "end": {"value": 60}}},
            {"type": "Transmembrane", "description": "Helical", "location": {"start": {"value": 61}, "end": {"value": 80}}},
            {"type": "Topological domain", "description": "Extracellular", "location": {"start": {"value": 81}, "end": {"value": 120}}},
            {"type": "Transmembrane", "description": "Helical", "location": {"start": {"value": 121}, "end": {"value": 140}}},
            {"type": "Topological domain", "description": "Extracellular", "location": {"start": {"value": 141}, "end": {"value": 185}}},
        ],
    }
    monkeypatch.setattr(m06, "fetch_uniprot_entry", lambda acc: uniprot_entry)
    monkeypatch.setattr(sys, "argv", ["06_ectodomain_extraction.py", "--run-dir", str(run_dir)])
    m06.main()

    ecto_fa = run_dir / "tables" / "step2_1a_ectodomains.fasta"
    ecto_csv = run_dir / "tables" / "step2_1a_ectodomains.csv"
    df_1a = pd.read_csv(ecto_csv)
    assert len(df_1a) == 3
    assert list(df_1a["segment_id"]) == ["SLC44A5_EC1", "SLC44A5_EC2", "SLC44A5_EC3"]
    assert all(df_1a["parent_gene"] == "SLC44A5")
    fa_txt = ecto_fa.read_text(encoding="utf-8")
    assert fa_txt.count(">") == 3
    for seg in ("SLC44A5_EC1", "SLC44A5_EC2", "SLC44A5_EC3"):
        assert f">{seg}|" in fa_txt

    # Feed 3 segments into 08_antigen_screening.py (mocking local DBs)
    df_1b = df_1a.copy()
    df_1b["status"] = "PASS"
    df_1b.to_csv(run_dir / "tables" / "step2_1b_vital_tissue_safety.csv", index=False)
    (run_dir / "tables" / "step2_1b_safe_ectodomains.fasta").write_text(fa_txt, encoding="utf-8")

    # Dummy allergen/toxin FASTAs (>50KB so download_uniprot_fasta uses cache)
    alg_fa = run_dir / "data" / "uniprot_reviewed_allergens.fasta"
    tox_fa = run_dir / "data" / "uniprot_reviewed_toxins.fasta"
    alg_fa.write_text(">sp|P00001|DUMMY_ALG\n" + ("GGGGGGGGGGGGGGGGGGGG\n" * 3000), encoding="utf-8")
    tox_fa.write_text(">sp|P00002|DUMMY_TOX\n" + ("GGGGGGGGGGGGGGGGGGGG\n" * 3000), encoding="utf-8")

    monkeypatch.setattr(m08, "run_algpred2_batch", lambda entries, thr: {k: (0.05, "Non-Allergen") for k, _ in entries})
    monkeypatch.setattr(sys, "argv", ["08_antigen_screening.py", "--run-dir", str(run_dir), "--kt-threshold", "0.5"])
    m08.main()

    df_1c = pd.read_csv(run_dir / "tables" / "step2_1c_antigen_screening.csv")
    assert len(df_1c) == 3
    assert set(df_1c["segment_id"]) == {"SLC44A5_EC1", "SLC44A5_EC2", "SLC44A5_EC3"}
    assert all(df_1c["parent_gene"] == "SLC44A5")


# ---------------------------------------------------------------------------
# 2. Two-Tier Tissue Safety (07_vital_tissue_safety.py)
# ---------------------------------------------------------------------------
def test_2_two_tier_tissue_safety_mucosal_flags(tmp_path: Path, monkeypatch):
    run_dir = tmp_path / "run_t2"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "data").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "figures").mkdir(parents=True)

    pd.DataFrame([
        {"segment_id": "CA9_EC1", "parent_gene": "CA9", "uniprot_id": "Q16790", "gene": "CA9", "ensembl_gene_id": "ENSG00000107159", "ectodomain_coords": "38-414", "ectodomain_len": 50, "status": "PASS"},
        {"segment_id": "MUCX_EC1", "parent_gene": "MUCX", "uniprot_id": "P99999", "gene": "MUCX", "ensembl_gene_id": "ENSG00000999999", "ectodomain_coords": "20-100", "ectodomain_len": 50, "status": "PASS"},
    ]).to_csv(run_dir / "tables" / "step2_1a_ectodomains.csv", index=False)
    (run_dir / "tables" / "step2_1a_ectodomains.fasta").write_text(
        f">CA9_EC1|Q16790|parent_gene=CA9\n{'A'*50}\n>MUCX_EC1|P99999|parent_gene=MUCX\n{'C'*50}\n",
        encoding="utf-8",
    )

    tissue_tsv = (
        "Gene\tGene name\tTissue\tnTPM\n"
        "ENSG00000107159\tCA9\theart muscle\t2.1\n"
        "ENSG00000107159\tCA9\tlung\t1.0\n"
        "ENSG00000107159\tCA9\tstomach\t293.9\n"
        "ENSG00000999999\tMUCX\theart muscle\t1.5\n"
        "ENSG00000999999\tMUCX\tcolon\t35.0\n"
    )
    immune_tsv = "Gene\tGene name\tImmune cell\tnTPM\nENSG00000107159\tCA9\tT-reg\t1.0\n"

    t_zip = run_dir / "data" / "hpa_rna_tissue_consensus.tsv.zip"
    i_zip = run_dir / "data" / "hpa_rna_immune_cell.tsv.zip"
    with zipfile.ZipFile(t_zip, "w") as zf:
        zf.writestr("rna_tissue_consensus.tsv", tissue_tsv)
    with zipfile.ZipFile(i_zip, "w") as zf:
        zf.writestr("rna_immune_cell.tsv", immune_tsv)

    monkeypatch.setattr(m07, "download_and_cache", lambda url, dest, label, retries=3: dest)
    monkeypatch.setattr(sys, "argv", ["07_vital_tissue_safety.py", "--run-dir", str(run_dir)])
    m07.main()

    out = pd.read_csv(run_dir / "tables" / "step2_1b_vital_tissue_safety.csv").set_index("segment_id")
    assert out.loc["CA9_EC1", "safety_tier"] == "HIGH_MUCOSAL_RISK_CAUTION"
    assert out.loc["CA9_EC1", "tier2_max_organ"].lower() == "stomach"
    assert float(out.loc["CA9_EC1", "tier2_max_ntpm"]) == pytest.approx(293.9)
    assert out.loc["MUCX_EC1", "safety_tier"] == "CAUTION_MUCOSAL_OFFTARGET"


# ---------------------------------------------------------------------------
# 3. Class-Specific Ranking & Near-Self Check (10_epitope_screening.py)
# ---------------------------------------------------------------------------
def test_3_class_specific_ranking_and_near_self(tmp_path: Path):
    # Low-KT MHC-I peptide (all E/D/N/M -> KT < 1.0) should still PASS Gate 4 for MHC-I/II
    ep_mhc1_ok = m10.UniqueEpitopeRow(
        class_rank_2_2a=1, epitope_type="MHC-I", epitope="EDEDNMEED", length=9,
        parent_count=1, parent_ids=["G1_EC1"], parent_accessions=["Q00001"], parent_genes=["G1"],
        parent_positions="G1_EC1:1-9", bound_alleles_count=10, allele_panel_coverage_pct=50.0,
        bound_alleles="HLA-A*02:01", min_percentile_rank=0.1, mean_percentile_rank=0.2,
        mean_score=0.9, threshold_2_2a=1.0, binding_priority_score=0.9, predictor="netmhcpan_el",
    )
    ep_mhc1_exact = m10.UniqueEpitopeRow(
        class_rank_2_2a=2, epitope_type="MHC-I", epitope="ALVIGLTAV", length=9,
        parent_count=1, parent_ids=["G1_EC1"], parent_accessions=["Q00001"], parent_genes=["G1"],
        parent_positions="G1_EC1:10-18", bound_alleles_count=10, allele_panel_coverage_pct=50.0,
        bound_alleles="HLA-A*02:01", min_percentile_rank=0.1, mean_percentile_rank=0.2,
        mean_score=0.9, threshold_2_2a=1.0, binding_priority_score=0.9, predictor="netmhcpan_el",
    )
    ep_mhc1_near = m10.UniqueEpitopeRow(
        class_rank_2_2a=3, epitope_type="MHC-I", epitope="ALVIGLTAK", length=9,
        parent_count=1, parent_ids=["G1_EC1"], parent_accessions=["Q00001"], parent_genes=["G1"],
        parent_positions="G1_EC1:20-28", bound_alleles_count=10, allele_panel_coverage_pct=50.0,
        bound_alleles="HLA-A*02:01", min_percentile_rank=0.1, mean_percentile_rank=0.2,
        mean_score=0.9, threshold_2_2a=1.0, binding_priority_score=0.9, predictor="netmhcpan_el",
    )

    hum_cache = tmp_path / "human_9606.json.gz"
    with gzip.open(hum_cache, "wt", encoding="utf-8") as gz:
        json.dump({"entries": {"P12345": {"gene_symbol": "SELF_G", "sequence": "MMMMALVIGLTAVMMMM"}}}, gz)

    exact_map, near_map, _, _ = m10.scan_human_proteome_exact_and_near_self(
        [ep_mhc1_ok, ep_mhc1_exact, ep_mhc1_near], hum_cache, None
    )
    assert any(t.startswith("P12345") for t in exact_map.get("ALVIGLTAV", set()))
    assert any(t.startswith("P12345") for t in near_map.get("ALVIGLTAK", set()))

    screened, _, _, _ = m10.screen_epitopes(
        epitopes=[ep_mhc1_ok, ep_mhc1_exact, ep_mhc1_near],
        allergen_6mers={}, toxin_6mers={}, human_9mers={},
        kt_threshold=1.0, vaxijen_threshold=0.4, algpred_threshold=0.3,
        external_map=None, fill_missing_local=True,
        weights=(0.35, 0.30, 0.20, 0.15),
        human_exact_by_pep=exact_map, human_near_by_pep=near_map,
    )
    by_pep = {s.row.epitope: s for s in screened}
    assert by_pep["EDEDNMEED"].overall_status == "PASS"  # MHC-I NOT hard-filtered by KT < 1.0
    assert by_pep["ALVIGLTAV"].overall_status == "FAIL"  # 9/9 non-parent human match fails Gate 3
    assert by_pep["ALVIGLTAK"].overall_status == "PASS"
    assert by_pep["ALVIGLTAK"].mimicry_status == "NEAR_SELF_CAUTION"


# ---------------------------------------------------------------------------
# 4. Compact Budgets, Balancing & Coverage (11_epitope_shortlisting.py)
# ---------------------------------------------------------------------------
def test_4_shortlisting_budgets_stale_guard_and_bcell_balance(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(sys, "argv", ["11_epitope_shortlisting.py", "--run-dir", str(tmp_path)])
    p = m11.parse_args()
    assert (p.target_ctl, p.target_htl, p.target_bcell) == (6, 6, 4)
    assert p.min_bcell_per_membrane_target == 1

    # STALE stage1_handoff.json rejected unless --allow-stale-handoff
    run_dir = tmp_path / "run_11"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "stage1_handoff.json").write_text(
        json.dumps({"run_state_status": "BLOCKED_STALE_OR_FAILED", "vaccine_context": "senolytic"}),
        encoding="utf-8",
    )
    (run_dir / "tables" / "step2_2b_epitope_screening_passed.csv").write_text(
        "epitope_type,epitope,length,parent_ids,primary_uniprot_accession,gene_symbols,parent_positions,"
        "bound_alleles_count,allele_panel_coverage_pct,bound_alleles,min_percentile_rank,mean_percentile_rank,"
        "mean_binding_or_bepipred_score,antigenicity_score,allergenicity_status,toxicity_status,mimicry_status,"
        "final_priority_score,final_class_rank,predictor,ifng_score,ifng_verdict,proteasome_score,tap_score,"
        "processing_readiness,overlaps_nglyc_motif,near_self_status\n"
        "Linear-B-cell,ACDEFGHIKLMNPQR,15,G1_EC1,Q00001,G1,G1_EC1:1-15,1,100.0,B-cell-Linear,,,0.8,1.1,PASS,PASS,PASS,0.9,1,bepipred,,,,,0.0,False,CLEAR\n",
        encoding="utf-8",
    )

    monkeypatch.setattr(sys, "argv", ["11_epitope_shortlisting.py", "--run-dir", str(run_dir)])
    with pytest.raises(RuntimeError, match="BLOCKED_STALE_OR_FAILED"):
        m11.main()

    # With --allow-stale-handoff, succeeds and exports estimated_population_coverage
    monkeypatch.setattr(sys, "argv", ["11_epitope_shortlisting.py", "--run-dir", str(run_dir), "--allow-stale-handoff"])
    rc = m11.main()
    assert rc == 0
    m22c = json.loads((run_dir / "metrics" / "step2_2c_metrics.json").read_text(encoding="utf-8"))
    assert "estimated_population_coverage" in m22c


# ---------------------------------------------------------------------------
# 5. Compact Assembly, Optimizer, Cysteine Burden & Adjuvants (13 + 14)
# ---------------------------------------------------------------------------
def test_5_compact_assembly_and_cys_evaluation(tmp_path: Path):
    # Signal peptide stripping for hBD-3 (67 aa -> 45 aa) & hBD-2 (64 aa -> 41 aa)
    hbd3_entry = {
        "sequence": {"value": "MRIHYLLFALLFLFLVPVPGHGGIINTLQKYYCRVRGGRCAVLSCLPKEEQIGKCSTRGRKCCRRKK"},
        "features": [
            {"type": "Signal", "location": {"start": {"value": 1}, "end": {"value": 22}}},
            {"type": "Peptide", "location": {"start": {"value": 23}, "end": {"value": 67}}},
        ],
    }
    seq3, _ = m13._extract_mature_sequence_from_uniprot(hbd3_entry, keep_full_precursor=False)
    assert len(seq3) == 45 and seq3.startswith("GIINTLQ")

    hbd2_entry = {
        "sequence": {"value": "MRVLYLLFSFLFIFLMPLPGVFGGIGDPVTCLKSGAICHPVFCPRRYKQIGTCGLPGTKCCKKP"},
        "features": [
            {"type": "Signal", "location": {"start": {"value": 1}, "end": {"value": 23}}},
            {"type": "Peptide", "location": {"start": {"value": 24}, "end": {"value": 64}}},
        ],
    }
    seq2, _ = m13._extract_mature_sequence_from_uniprot(hbd2_entry, keep_full_precursor=False)
    assert len(seq2) == 41 and seq2.startswith("GIGDPVT")

    # Compact 3-adjuvant defaults
    assert len(m13.DEFAULT_COMPACT_ADJUVANTS) == 3
    joined_adj = " ".join(m13.DEFAULT_COMPACT_ADJUVANTS)
    assert "hBD-3" in joined_adj and "50S_L7_L12" in joined_adj and "RS09" in joined_adj

    # merged_consensus merges strictly within same (parent_gene, segment_id)
    ep1 = m13.EpitopeRecord(1, "MHC-I", "ALVIGLTAV", "G1", "Q1", segment_id="G1_EC1", native_start=10, native_end=18, priority_score=0.9)
    ep2 = m13.EpitopeRecord(2, "MHC-II", "KKALVIGLTAVQQRR", "G1", "Q1", segment_id="G1_EC1", native_start=8, native_end=22, priority_score=0.8)
    ep3 = m13.EpitopeRecord(3, "Linear-B-cell", "ALVIGLTAVPPPPPP", "G1", "Q1", segment_id="G1_EC2", native_start=10, native_end=24, priority_score=0.7)
    merged, prov = m13.build_merged_consensus_blocks({"CTL": [ep1], "HTL": [ep2], "BCELL": [ep3]})
    all_merged = merged["CTL"] + merged["HTL"] + merged["BCELL"]
    assert len(all_merged) == 2  # EC1 merged, EC2 kept separate
    assert any("MHC-I;MHC-II" in r["classes_covered"] for r in prov)

    # Cysteine burden: hBD-3 excludes 6 canonical Cys; >8 unpaired -> HIGH_AGGREGATION_RISK
    tot_hbd3, unp_hbd3, flag_hbd3 = m14.compute_cys_profile(seq3 + "AAY" + "A" * 30, "hBD-3", "P81534")
    assert tot_hbd3 == 6 and unp_hbd3 == 0 and flag_hbd3 == "OK"

    tot_hi, unp_hi, flag_hi = m14.compute_cys_profile("C" * 10 + "A" * 30, "RS09", "N/A")
    assert tot_hi == 10 and unp_hi == 10 and flag_hi == "HIGH_AGGREGATION_RISK"


# ---------------------------------------------------------------------------
# 6. 4-Tier Fold Validation, License Gate & NMA Guards (15, 16, 16b)
# ---------------------------------------------------------------------------
def test_6_fold_tiers_license_gate_and_nma_guards(tmp_path: Path):
    # Zero dead zone across all 4 tiers
    assert m15.classify_4tier_fold_status(75.0, 0.65, 0.20, 92.0, 0)[0] == "PASS"
    assert m15.classify_4tier_fold_status(65.0, 0.45, 0.45, 85.0, 1)[0] == "CONDITIONAL_REFINABLE"
    assert m15.classify_4tier_fold_status(55.0, 0.38, 0.52, 80.0, 0)[0] == "WARN_FLEXIBLE_CHIMERA"
    st_fail, rec_fail = m15.classify_4tier_fold_status(43.78, 0.23, 0.77, 70.0, 2)
    assert st_fail == "FAIL_LOW_CONFIDENCE_FOLD"
    assert "do not run galaxyrefine" in rec_fail.lower()

    # License gate: AF3 server blocks docking even at pLDDT=85, pTM=0.78
    run_dir = tmp_path / "run_gate"
    (run_dir / "metrics").mkdir(parents=True)
    (run_dir / "structures").mkdir(parents=True)
    _write_minimal_pdb(run_dir / "structures" / "step2_5_final_vaccine.pdb", "MA" + "A" * 20, plddt=85.0)
    (run_dir / "metrics" / "step2_5_metrics.json").write_text(
        json.dumps({
            "construct_id": "MESV_Construct_1",
            "adjuvant_name": "hBD-3",
            "fold_status": "PASS",
            "structure_source": "alphafold3_server",
            "docking_permitted": False,
            "ptm": 0.78,
            "disordered_fraction": 0.10,
            "ramachandran_stats": {"mean_plddt": 85.0},
        }),
        encoding="utf-8",
    )
    p16 = subprocess.run(
        [PYTHON_EXE, str(SCRIPTS_DIR / "16_molecular_docking.py"), "--run-dir", str(run_dir), "--prepare-docking"],
        capture_output=True, text=True,
    )
    assert p16.returncode != 0
    assert "docking_permitted=False" in p16.stderr

    # FAIL_LOW_CONFIDENCE_FOLD blocks 16 and both complex & monomer modes of 16b
    (run_dir / "metrics" / "step2_5_metrics.json").write_text(
        json.dumps({
            "construct_id": "MESV_Construct_1",
            "adjuvant_name": "hBD-3",
            "fold_status": "FAIL_LOW_CONFIDENCE_FOLD",
            "structure_source": "esmfold",
            "docking_permitted": True,
            "ptm": 0.23,
            "disordered_fraction": 0.77,
            "ramachandran_stats": {"mean_plddt": 43.78},
        }),
        encoding="utf-8",
    )
    p16_f = subprocess.run(
        [PYTHON_EXE, str(SCRIPTS_DIR / "16_molecular_docking.py"), "--run-dir", str(run_dir), "--prepare-docking"],
        capture_output=True, text=True,
    )
    assert p16_f.returncode != 0
    for mode in ("complex", "monomer"):
        p16b = subprocess.run(
            [PYTHON_EXE, str(SCRIPTS_DIR / "16b_nma_dynamics.py"), "--run-dir", str(run_dir), "--mode", mode],
            capture_output=True, text=True,
        )
        assert p16b.returncode != 0
        assert "FAIL_LOW_CONFIDENCE_FOLD" in p16b.stderr


# ---------------------------------------------------------------------------
# 7. Harmonized Codons & NcoI Residue-2 Guard (17 + 18)
# ---------------------------------------------------------------------------
def test_7_harmonized_codons_and_ncoi_guard(tmp_path: Path, monkeypatch):
    prot = "MA" + ("KLVFGDEWYHNPQRST" * 12)
    dna, subs = m17.optimize_sequence_harmonized(prot, m17.DEFAULT_AVOID_MOTIFS, seed=42)
    cai = m17.compute_cai(dna)
    rare = m17.compute_rare_codon_fraction(dna)
    motifs = m17.find_avoided_motifs(dna, m17.DEFAULT_AVOID_MOTIFS)
    assert 0.80 <= cai <= 0.92
    assert rare < 0.05
    assert len(motifs) == 0

    # 18_insilico_cloning.py: MA... passes cleanly; MK... emits NCOI_RESIDUE2_MUTATION_WARN
    for tag, seq_aa, expect_warn in (("ok", "MA" + "KLVFGDEWYH" * 6, False), ("warn", "MK" + "KLVFGDEWYH" * 6, True)):
        rd = tmp_path / f"run_18_{tag}"
        (rd / "sequences").mkdir(parents=True)
        (rd / "metrics").mkdir(parents=True)
        (rd / "tables").mkdir(parents=True)
        (rd / "figures").mkdir(parents=True)
        (rd / "cloning").mkdir(parents=True)

        cds, _ = m17.optimize_sequence_harmonized(seq_aa + "HHHHHH", m17.DEFAULT_AVOID_MOTIFS, seed=42)
        (rd / "sequences" / "step2_7_optimized_cds.fasta").write_text(
            f">MESV_Construct_1_optimized_EcoliK12|len={len(cds)}bp\n{cds}\n", encoding="utf-8"
        )
        (rd / "metrics" / "step2_7_metrics.json").write_text(
            json.dumps({
                "construct_id": "MESV_Construct_1",
                "adjuvant_name": "RS09",
                "parameters": {"includes_6xHis_tag": True},
                "codon_stats": {"includes_6xHis_tag": True},
            }),
            encoding="utf-8",
        )
        res = subprocess.run(
            [PYTHON_EXE, str(SCRIPTS_DIR / "18_insilico_cloning.py"), "--run-dir", str(rd)],
            capture_output=True, text=True,
        )
        assert res.returncode == 0, res.stderr
        m28 = json.loads((rd / "metrics" / "step2_8_metrics.json").read_text(encoding="utf-8"))
        warns = " ".join(m28.get("warnings") or [])
        if expect_warn:
            assert "NCOI_RESIDUE2_MUTATION_WARN" in warns
            assert m28["ncoi_residue2_check"]["ncoi_compatible_residue2"] is False
        else:
            assert "NCOI_RESIDUE2_MUTATION_WARN" not in warns
            assert m28["ncoi_residue2_check"]["ncoi_compatible_residue2"] is True
            assert m28["cloning_stats"]["orf_in_frame_verified"] is True


# ---------------------------------------------------------------------------
# 8. Resilience & Export-and-Ingest (08b + 19)
# ---------------------------------------------------------------------------
def test_8_europepmc_503_fallback_and_cimmsim_prepare(tmp_path: Path, monkeypatch):
    # 08b: Mock Europe PMC 503 -> NCBI PubMed fallback
    run_dir = tmp_path / "run_08b"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)
    pd.DataFrame([{
        "segment_id": "SLC44A5_EC1", "parent_gene": "SLC44A5", "uniprot_id": "Q8N2U0",
        "gene": "SLC44A5", "ectodomain_len": 40, "antigenicity_score": 1.1,
        "allergen_verdict": "Non-Allergen", "toxicity_verdict": "Non-Toxin", "status": "PASS",
    }]).to_csv(run_dir / "tables" / "step2_1c_antigen_screening.csv", index=False)
    (run_dir / "tables" / "step2_1c_screened_antigens.fasta").write_text(
        f">SLC44A5_EC1|Q8N2U0|parent_gene=SLC44A5\n{'A'*40}\n", encoding="utf-8"
    )

    monkeypatch.setattr(m08b, "fetch_uniprot_evidence", lambda acc, cache, timeout: ({
        "function": "Choline transporter",
        "subcellular_location": "Cell membrane",
        "verified_surface_location": True,
        "tissue_specificity": "Senescent",
        "disease": "",
        "therapeutic_annotations": "",
        "therapeutic_count": 0,
        "uniprot_pmids": ["12345678"],
    }, None))
    monkeypatch.setattr(m08b, "_http_get_json", mock.Mock(side_effect=RuntimeError("HTTP 503 Service Unavailable")))
    monkeypatch.setattr(
        m08b,
        "fetch_ncbi_pubmed_fallback",
        lambda gene, acc, ctx, max_p, timeout: {
            "hit_count": 1,
            "papers": [{"pmid": "23456789", "title": "Senescence paper", "journal": "Nature", "year": "2024"}],
            "query": f"{gene} {ctx}",
            "source": "ncbi_pubmed_fallback",
        },
    )

    rc = m08b.main(["--run-dir", str(run_dir), "--disease-context", "senolytic"])
    assert rc == 0
    m1d = json.loads((run_dir / "metrics" / "step2_1d_metrics.json").read_text(encoding="utf-8"))
    assert "ncbi_pubmed_fallback" in (m1d.get("execution_telemetry") or {}).get("fallbacks_used", [])
    assert (run_dir / "tables" / "step2_1d_target_selection_dossier.csv").exists()

    # 19: --prepare-simulation offline
    (run_dir / "sequences").mkdir(parents=True, exist_ok=True)
    (run_dir / "sequences" / "step2_4_eligible_constructs.fasta").write_text(
        f">MESV_Construct_1|adjuvant=RS09\nAPPHALSEAAAK{'A'*40}\n", encoding="utf-8"
    )
    (run_dir / "metrics" / "step2_5_metrics.json").write_text(
        json.dumps({"construct_id": "MESV_Construct_1", "adjuvant_name": "RS09"}), encoding="utf-8"
    )
    rc19 = m19.run_phase1_prepare(
        run_dir, "MESV_Construct_1", "RS09", "APPHALSEAAAK" + "A" * 40,
        {"HLA-A": ["A0101", "A0201"], "HLA-B": ["B0702", "B0801"], "HLA-DR": ["DRB1_0101"]},
        "1,84,168", 1050, 50, 12345, 1000, 100,
    )
    assert rc19 == 0
    bundle = json.loads((run_dir / "metrics" / "step2_9_submission_bundle.json").read_text(encoding="utf-8"))
    assert "central_tolerance_caveat" in bundle
    assert bundle["b5801_guard_active"] is True


# ---------------------------------------------------------------------------
# 9. Deterministic Gate Renderer & Stage 2 State Machine
# ---------------------------------------------------------------------------
def test_9_gate_renderer_and_run_state_staleness(tmp_path: Path):
    run_dir = tmp_path / "run_state_test"
    (run_dir / "tables").mkdir(parents=True)
    (run_dir / "metrics").mkdir(parents=True)

    run_state.update_step_state(run_dir, "step2_1d", "COMPLETED", config_hash="h1")
    run_state.update_step_state(run_dir, "step2_2a", "COMPLETED", config_hash="h2")
    run_state.update_step_state(run_dir, "step2_2c", "COMPLETED", config_hash="h3")
    run_state.update_step_state(run_dir, "stage2_report", "COMPLETED", config_hash="h4")

    # Re-running step2_1d with new config_hash marks downstream through stage2_report STALE
    st = run_state.update_step_state(run_dir, "step2_1d", "COMPLETED", config_hash="h1_changed")
    assert st["steps"]["step2_2a"]["status"] == "STALE"
    assert st["steps"]["step2_2c"]["status"] == "STALE"
    assert st["steps"]["stage2_report"]["status"] == "STALE"

    # Required steps step2_8 and step2_9 cannot be SKIPPED
    with pytest.raises(ValueError, match="cannot be silently skipped"):
        run_state.update_step_state(run_dir, "step2_8", "SKIPPED")
    with pytest.raises(ValueError, match="cannot be silently skipped"):
        run_state.update_step_state(run_dir, "step2_9", "SKIPPED")

    # Gate renderer step2_1d tables + mismatch assertion
    (run_dir / "metrics" / "step2_1d_metrics.json").write_text(
        json.dumps({"qc_status": "PASS", "counts": {"curated_priority_exported": 1}}), encoding="utf-8"
    )
    (run_dir / "tables" / "step2_1d_target_dossier.csv").write_text(
        "gene,evidence_tier,log2fc,priority_score,max_ectodomain_len,max_vital_ntpm,tier2_max_ntpm,curation_decision,verified_pmids,curation_reason\n"
        "SLC44A5,Tier_1_High_Confidence,2.5,0.9,45,2.1,3.0,EXPORT_PRIORITY,12345678,Strong surfaceome target\n"
        "CA9,Tier_2_Moderate_Emerging,1.8,0.6,50,2.1,293.9,EXCLUDE_MUCOSAL,23456789,High stomach expression\n",
        encoding="utf-8",
    )
    md = stage2_gate_renderer.render_gate(run_dir, "step2_1d")
    assert "Recommended Proteins for Stage 2" in md
    assert "Excluded / Cautioned Proteins" in md
    assert "12345678" in md and "23456789" in md

    # Inject mismatch -> loud exit code 2
    (run_dir / "metrics" / "step2_1d_metrics.json").write_text(
        json.dumps({"qc_status": "PASS", "counts": {"curated_priority_exported": 99}}), encoding="utf-8"
    )
    rc = stage2_gate_renderer.main(["--run-dir", str(run_dir), "--gate", "step2_1d"])
    assert rc == 2


# ---------------------------------------------------------------------------
# 10. Windows Spaces-in-Path & SKILL.md YAML Integrity
# ---------------------------------------------------------------------------
def test_10_spaces_in_path_and_skill_yaml(tmp_path: Path):
    space_dir = tmp_path / "Stage 2 Space Run"
    (space_dir / "tables").mkdir(parents=True)
    (space_dir / "metrics").mkdir(parents=True)
    (space_dir / "figures").mkdir(parents=True)

    (space_dir / "metrics" / "step2_1d_metrics.json").write_text(
        json.dumps({"step": "2.1d_target_evidence_curation", "qc_status": "PASS", "counts": {"curated_priority_exported": 1, "input_screened_antigens": 1}}),
        encoding="utf-8",
    )
    (space_dir / "tables" / "step2_1d_target_dossier.csv").write_text(
        "gene,curation_decision,verified_pmids,curation_reason\nSLC44A5,EXPORT_PRIORITY,12345678,Valid\n",
        encoding="utf-8",
    )
    p_gate = subprocess.run(
        [PYTHON_EXE, str(SCRIPTS_DIR / "stage2_gate_renderer.py"), "--run-dir", str(space_dir), "--gate", "step2_1d"],
        capture_output=True, text=True,
    )
    assert p_gate.returncode == 0, p_gate.stderr

    out_html = stage2_report_builder.build_stage2_dashboard(space_dir)
    assert out_html.exists() and out_html.stat().st_size > 1000

    # SKILL.md YAML frontmatter validation
    txt = (REPO_ROOT / "SKILL.md").read_text(encoding="utf-8")
    fm = txt.split("---", 2)[1]
    parsed = yaml.safe_load(fm)
    assert isinstance(parsed, dict) and parsed.get("name") == "mesv-bio-skill" and "description" in parsed
