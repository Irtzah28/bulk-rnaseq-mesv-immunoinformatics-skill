"""B-11 regression tests: gate renderer awaiting states + exit code 3,
2.1d counts single-source-of-truth, reasons/log2FC/priority populated,
08b --top-n caps INCLUDE export and metrics match FASTA/decision column."""

import csv
import json
from pathlib import Path

from conftest import load_script

renderer = load_script("stage2_gate_renderer.py")
curation = load_script("08b_target_evidence_curation.py")


def _write_json(path: Path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload), encoding="utf-8")


def _write_csv(path: Path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def test_awaiting_external_screening_gate_renders_exit3(tmp_path, capsys):
    run = tmp_path / "run"
    _write_json(run / "metrics" / "step2_1c_metrics.json", {
        "step": "2.1c_antigen_screening",
        "qc_status": "AWAITING_EXTERNAL_SCREENING",
        "screening_mode": "external_export_awaiting_ingest",
        "counts": {"input_safe_ectodomains": 49, "screened_antigens_passed": 0,
                   "failed_candidates": 0},
        "outputs": {"external_template_csv": "tables/step2_1c_external_template.csv",
                    "external_servers_fasta": "tables/step2_1c_for_external_servers.fasta"},
        "warnings": ["AWAITING_EXTERNAL_SCREENING: Exported FASTA + return sheet."],
    })
    _write_csv(run / "tables" / "step2_1c_external_template.csv",
               [{"segment_id": "GENE1_EC1", "uniprot_id": "P00001"}])
    (run / "tables" / "step2_1c_for_external_servers.fasta").write_text(
        ">GENE1_EC1|P00001\nACDEFGHIK\n", encoding="utf-8")
    # Deliberately NO step2_1c_antigen_screening.csv (the pre-fix crash).
    rc = renderer.main(["--run-dir", str(run), "--gate", "step2_1c"])
    out = capsys.readouterr().out
    assert rc == 3
    assert "AWAITING_EXTERNAL_SCREENING" in out
    assert "49" in out
    # Researcher action must be spelled out.
    assert "--ingest-screening" in out or "ingest" in out.lower()


def test_awaiting_user_gate_missing_table_exit3(tmp_path, capsys):
    run = tmp_path / "run"
    _write_json(run / "run_state.json", {
        "steps": {"step2_2a": {"status": "AWAITING_USER_GATE", "note": "IEDB pending"}}
    })
    rc = renderer.main(["--run-dir", str(run), "--gate", "step2_2a"])
    out = capsys.readouterr().out
    assert rc == 3
    assert "AWAITING" in out


def test_missing_gate_without_awaiting_state_is_real_error(tmp_path):
    run = tmp_path / "run"
    run.mkdir(parents=True)
    rc = renderer.main(["--run-dir", str(run), "--gate", "step2_1c"])
    assert rc not in (0, 3)


def _dossier_fixture(run: Path):
    rows = [
        {"rank": 1, "gene": "GENEA", "uniprot_id": "P00001", "dossier_decision": "INCLUDE",
         "stage1_surface_tier": "Tier_1_Surface", "stage1_log2fc": "2.50",
         "stage1_priority_score": "0.91", "ectodomain_len": 120, "safety_tier": "SAFE",
         "max_vital_ntpm": "3.0", "tier2_max_organ": "Stomach", "tier2_max_ntpm": "4.0",
         "step2_1c_status": "PASS", "antigenicity_score": "1.1",
         "evidence_tier": "Tier_1_High_Confidence", "literature_hit_count": 50,
         "top_pmids": "111", "selection_rationale": "Recommended INCLUDE: strong evidence."},
        {"rank": 2, "gene": "GENEB", "uniprot_id": "P00002", "dossier_decision": "INCLUDE",
         "stage1_surface_tier": "Tier_1_Surface", "stage1_log2fc": "1.80",
         "stage1_priority_score": "0.77", "ectodomain_len": 90, "safety_tier": "SAFE",
         "max_vital_ntpm": "2.0", "tier2_max_organ": "Skin", "tier2_max_ntpm": "5.0",
         "step2_1c_status": "PASS", "antigenicity_score": "1.0",
         "evidence_tier": "Tier_1_High_Confidence", "literature_hit_count": 30,
         "top_pmids": "222", "selection_rationale": "Recommended INCLUDE: verified."},
        {"rank": 3, "gene": "GENEC", "uniprot_id": "P00003", "dossier_decision": "CAUTION",
         "stage1_surface_tier": "Tier_1_Surface", "stage1_log2fc": "1.20",
         "stage1_priority_score": "0.55", "ectodomain_len": 80, "safety_tier": "CAUTION",
         "max_vital_ntpm": "40.0", "tier2_max_organ": "Skin", "tier2_max_ntpm": "90.0",
         "step2_1c_status": "PASS", "antigenicity_score": "0.9",
         "evidence_tier": "Tier_2_Moderate_Emerging", "literature_hit_count": 4,
         "top_pmids": "333", "selection_rationale": "Recommended with CAUTION (skin expression)."},
        {"rank": 4, "gene": "GENED", "uniprot_id": "P00004", "dossier_decision": "EXCLUDE",
         "stage1_surface_tier": "Tier_1_Surface", "stage1_log2fc": "1.05",
         "stage1_priority_score": "0.40", "ectodomain_len": 70, "safety_tier": "SAFE",
         "max_vital_ntpm": "1.0", "tier2_max_organ": "Skin", "tier2_max_ntpm": "2.0",
         "step2_1c_status": "PASS", "antigenicity_score": "0.8",
         "evidence_tier": "Tier_3_Limited_Evidence", "literature_hit_count": 0,
         "top_pmids": "", "selection_rationale": "Excluded by --top-n priority cap."},
        {"rank": 5, "gene": "GENEE", "uniprot_id": "P00005", "dossier_decision": "EXCLUDE",
         "stage1_surface_tier": "Tier_2_Secreted", "stage1_log2fc": "3.10",
         "stage1_priority_score": "0.33", "ectodomain_len": 60, "safety_tier": "SAFE",
         "max_vital_ntpm": "1.0", "tier2_max_organ": "Skin", "tier2_max_ntpm": "2.0",
         "step2_1c_status": "PASS", "antigenicity_score": "0.7",
         "evidence_tier": "Tier_3_Limited_Evidence", "literature_hit_count": 0,
         "top_pmids": "", "selection_rationale": "Excluded by --top-n priority cap."},
        # Pre-gate (2.1c FAIL) row appended to dossier: NOT part of curated input.
        {"rank": "", "gene": "GENEF", "uniprot_id": "P00006", "dossier_decision": "EXCLUDE",
         "stage1_surface_tier": "Tier_1_Surface", "stage1_log2fc": "2.20",
         "stage1_priority_score": "0.66", "ectodomain_len": 50, "safety_tier": "SAFE",
         "max_vital_ntpm": "1.0", "tier2_max_organ": "Skin", "tier2_max_ntpm": "2.0",
         "step2_1c_status": "FAIL", "antigenicity_score": "0.2",
         "evidence_tier": "Excluded_Step2_1c", "literature_hit_count": 9,
         "top_pmids": "666", "selection_rationale": "Excluded at Step 2.1c (allergen hit)."},
    ]
    _write_csv(run / "tables" / "step2_1d_target_selection_dossier.csv", rows)
    _write_json(run / "metrics" / "step2_1d_metrics.json", {
        "qc_status": "PASS", "include_caution": False,
        "parameters": {"top_n": 2, "include_caution": False},
        "counts": {"input_screened_antigens": 5,
                   # Legacy semantics: target count, while FASTA has 3 segments.
                   "curated_priority_exported": 2,
                   "excluded_or_cautioned_count": 4},
    })
    (run / "sequences").mkdir(parents=True, exist_ok=True)
    (run / "sequences" / "step2_1d_curated_priority_targets.fasta").write_text(
        ">GENEA_EC1|P00001\nACDE\n>GENEA_EC2|P00001\nACDE\n>GENEB_EC1|P00002\nACDE\n",
        encoding="utf-8")


def test_step2_1d_counts_reasons_and_fields(tmp_path, capsys):
    run = tmp_path / "run"
    _dossier_fixture(run)
    rc = renderer.main(["--run-dir", str(run), "--gate", "step2_1d"])
    out = capsys.readouterr().out
    assert rc == 0
    # recommended + cautioned + excluded == curated input (5), no double count.
    assert "Recommended:** `2`" in out
    assert "Cautioned:** `1`" in out
    assert "Excluded:** `2`" in out
    assert "Excluded / Cautioned:** `4`" not in out
    # Pre-gate exclusion reported separately, not folded into curated counts.
    assert "pre-gate" in out.lower() or "Pre-gate" in out
    # log2FC / priority populated from stage1_* columns.
    assert "2.50" in out and "0.91" in out
    # Exclusion/caution reasons populated from selection_rationale.
    assert "skin expression" in out
    assert "top-n priority cap" in out
    # Exported count derived from FASTA segments (3), legacy metrics flagged.
    assert "3" in out and "segment" in out.lower()


def test_08b_top_n_caps_include_and_metrics_match_fasta(tmp_path, monkeypatch):
    run = tmp_path / "run"
    (run / "tables").mkdir(parents=True)
    # 6 passing parents; GENEA has 2 segments. Rank order is by lit hits:
    # CAUT (caution safety tier -> CAUTION) ranks first, then INCLUDE-eligible genes.
    genes = [("CAUT", "P10001", 100, "False"), ("GENEA", "P10002", 90, "False"),
             ("GENEB", "P10003", 80, "False"), ("GENEC", "P10004", 70, "False"),
             ("GENED", "P10005", 60, "False"), ("GENEE", "P10006", 50, "False")]
    rows, fasta = [], []
    for gene, acc, _hits, glyc in genes:
        segs = [f"{gene}_EC1", f"{gene}_EC2"] if gene == "GENEA" else [f"{gene}_EC1"]
        for seg in segs:
            rows.append({"segment_id": seg, "parent_gene": gene, "uniprot_id": acc,
                         "gene": gene, "ensembl_gene_id": "ENSG1", "ectodomain_len": 100,
                         "antigenicity_score": 1.0, "glyc_shield_flag": glyc,
                         "status": "PASS", "reason": "passed"})
            fasta.append(f">{seg}|{acc}\nACDEFGHIKLMNPQRSTVWYACDE")
    # One 2.1c FAIL parent appended to dossier as pre-gate exclusion.
    rows.append({"segment_id": "FAILG_EC1", "parent_gene": "FAILG", "uniprot_id": "P10007",
                 "gene": "FAILG", "ensembl_gene_id": "ENSG2", "ectodomain_len": 80,
                 "antigenicity_score": 0.1, "glyc_shield_flag": "False",
                 "status": "FAIL", "reason": "allergen hit"})
    _write_csv(run / "tables" / "step2_1c_antigen_screening.csv", rows)
    (run / "tables" / "step2_1c_screened_antigens.fasta").write_text(
        "\n".join(fasta) + "\n", encoding="utf-8")
    _write_csv(run / "tables" / "step2_1b_vital_tissue_safety.csv", [
        {"uniprot_id": acc, "parent_gene": gene,
         "safety_tier": "CAUTION_MUCOSAL_OFFTARGET" if gene == "CAUT" else "SAFE",
         "max_vital_ntpm": "1.0", "highest_vital_organ": "Heart",
         "tier2_max_ntpm": "2.0", "tier2_max_organ": "Skin",
         "immune_expression_flag": "", "status": "PASS", "reason": "safe"}
        for gene, acc, _h, _g in genes])
    hits = {g: h for g, _a, h, _gl in genes}
    monkeypatch.setattr(curation, "fetch_uniprot_evidence", lambda acc, cache, timeout: ({
        "function": "", "subcellular_location": "Cell membrane",
        "verified_surface_location": True, "disease": "", "tissue_specificity": "",
        "therapeutic_annotations": "", "therapeutic_count": 0}, None))
    monkeypatch.setattr(curation, "fetch_europepmc_literature",
                        lambda gene, accession, disease_context, max_papers, cache_dir, timeout: (
                            {"hit_count": hits.get(gene, 3),
                             "papers": [{"pmid": "123", "title": "t", "journal": "j", "year": "2024"}],
                             "source": "europepmc"}, None, False))

    rc = curation.main(["--run-dir", str(run), "--top-n", "2"])
    assert rc == 0
    metrics = json.loads((run / "metrics" / "step2_1d_metrics.json").read_text())
    counts = metrics["counts"]
    fasta_text = (run / "sequences" / "step2_1d_curated_priority_targets.fasta").read_text()
    n_segments = sum(1 for line in fasta_text.splitlines() if line.startswith(">"))
    # top-n=2 caps INCLUDE export: GENEA (2 segments) + GENEB = 2 targets, 3 segments.
    # The rank-1 CAUTION target must not consume an INCLUDE slot.
    assert n_segments == 3
    assert counts["curated_priority_exported"] == n_segments
    assert counts["exported_fasta_segments"] == n_segments
    assert counts["input_screened_antigens"] == 6
    # Decision-column counts sum to curated input.
    dossier = list(csv.DictReader(
        (run / "tables" / "step2_1d_target_selection_dossier.csv").open()))
    curated = [r for r in dossier if r["step2_1c_status"] == "PASS"]
    from collections import Counter
    dec = Counter(r["dossier_decision"] for r in curated)
    assert dec == {"INCLUDE": 2, "CAUTION": 1, "EXCLUDE": 3}
    assert counts["include_count"] == 2
    assert counts["caution_count"] == 1
    assert counts["exclude_count"] == 3
    assert counts["excluded_or_cautioned_count"] == 4  # caution+exclude, curated only
    assert counts["pre_gate_excluded_count"] == 1
    assert counts["include_count"] + counts["excluded_or_cautioned_count"] == 6
