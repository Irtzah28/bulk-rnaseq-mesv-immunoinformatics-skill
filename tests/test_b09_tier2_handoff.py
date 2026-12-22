"""B-09: Tier 2 secreted targets are carried through Step 2.1a by default.

Stage 1 exported 220 GSE50760 targets (128 Tier-2 secreted); the old 2.1a
membrane-only default silently discarded all 128 (incl. top target WNT2).
Secreted TAAs/SASP are legitimate antigens: their mature sequence (signal
peptide removed) is extracted as tier2_secreted_mature, tier labels are
preserved, and downstream safety screening decides. --exclude-secreted is
the explicit, counted opt-out; --include-secreted stays accepted.
"""
import json
import sys
from pathlib import Path

import pandas as pd
import pytest

from conftest import load_script

m06 = load_script("06_ectodomain_extraction.py")

SIGNAL = "M" + "L" * 19
MATURE = "ACDEFGHIKLMNPQRSTVWY" * 4  # 80 aa
SEC_SEQ = SIGNAL + MATURE
MEM_SEQ = "M" + "A" * 49 + "V" * 20 + "C" * 10


def _entry(gene, features, secreted=False):
    comments = ([{"commentType": "SUBCELLULAR LOCATION",
                  "subcellularLocations": [{"location": {"value": "Secreted"}}]}]
                if secreted else [])
    return {"genes": [{"geneName": {"value": gene}}], "keywords": [],
            "features": features, "comments": comments, "sequence": {"value": ""}}


def _feat(ftype, start, end, desc=""):
    return {"type": ftype, "description": desc,
            "location": {"start": {"value": start}, "end": {"value": end}}}


ENTRIES = {
    # WNT2-like Tier 2 secreted with verified signal peptide 1-20
    "P09544": _entry("WNT2", [_feat("Signal", 1, 20)], secreted=True),
    # CDH3-like Tier 1 single-pass membrane, ectodomain 1-50
    "P22223": _entry("CDH3", [_feat("Transmembrane", 51, 70, "Helical"),
                              _feat("Topological domain", 1, 50, "Extracellular")]),
    # Secreted annotation but NO signal peptide -> unprocessable, counted
    "P00002": _entry("NOSIG", [], secreted=True),
    # Signal peptide but mature sequence too short -> unprocessable, counted
    "P00003": _entry("SHORTY", [_feat("Signal", 1, 20)], secreted=True),
}

FASTA = (
    f">P09544|WNT2|tier=Tier_2_Secreted|loc=Secreted_Extracellular|TM=0|EC_max=0|log2FC=6.52|priority=0.6587\n{SEC_SEQ}\n"
    f">P22223|CDH3|tier=Tier_1_Surface|loc=Transmembrane_Surface|TM=1|EC_max=50|log2FC=3.99|priority=0.6336\n{MEM_SEQ}\n"
)


def _run06(tmp_path, monkeypatch, fasta=FASTA, extra_args=()):
    run = tmp_path / "run6"
    (run / "tables").mkdir(parents=True)
    (run / "tables/step1_4_target_proteins.fasta").write_text(fasta)
    monkeypatch.setattr(m06, "fetch_uniprot_entry", lambda acc: ENTRIES.get(acc))
    monkeypatch.setattr(sys, "argv", ["06", "--run-dir", str(run), *extra_args])
    try:
        m06.main()
        code = 0
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 1
    metrics = json.loads((run / "metrics/step2_1a_metrics.json").read_text())
    return run, code, metrics


def test_default_includes_tier2_secreted_mature_segment(tmp_path, monkeypatch):
    run, code, metrics = _run06(tmp_path, monkeypatch)
    assert code == 0 and metrics["qc_status"] == "PASS"
    fasta = (run / "tables/step2_1a_ectodomains.fasta").read_text()
    headers = [l for l in fasta.splitlines() if l.startswith(">")]
    assert any("WNT2_EC1" in h and "tier=Tier_2_Secreted" in h
               and "segment_type=tier2_secreted_mature" in h and "ecto=21-100" in h
               for h in headers)
    assert any("CDH3_EC1" in h and "tier=Tier_1_Surface" in h
               and "segment_type=ectodomain" in h for h in headers)
    # Mature sequence: signal peptide removed, exactly the post-signal part.
    seqs = {}
    current = None
    for line in fasta.splitlines():
        if line.startswith(">"):
            current = line.split("|")[0][1:]
            seqs[current] = ""
        else:
            seqs[current] += line.strip()
    assert seqs["WNT2_EC1"] == MATURE
    tc = metrics["tier_counts"]
    assert tc["tier1_input_parents"] == 1 and tc["tier2_secreted_input_parents"] == 1
    assert tc["tier1_passed_parents"] == 1 and tc["tier2_secreted_passed_parents"] == 1
    assert tc["tier2_secreted_excluded_by_flag_parents"] == 0
    assert tc["tier2_secreted_unprocessable_parents"] == 0
    assert metrics["parameters"]["include_secreted"] is True
    assert metrics["parameters"]["secreted_included_by_default"] is True
    df = pd.read_csv(run / "tables/step2_1a_ectodomains.csv")
    wnt2 = df[df["parent_gene"] == "WNT2"].iloc[0]
    assert wnt2["status"] == "PASS"
    assert wnt2["surface_tier"] == "Tier_2_Secreted"
    assert wnt2["segment_type"] == "tier2_secreted_mature"


def test_include_secreted_flag_backward_compatible(tmp_path, monkeypatch):
    run, code, metrics = _run06(tmp_path, monkeypatch, extra_args=("--include-secreted",))
    assert code == 0
    assert metrics["tier_counts"]["tier2_secreted_passed_parents"] == 1
    assert "WNT2_EC1" in (run / "tables/step2_1a_ectodomains.fasta").read_text()


def test_exclude_secreted_opt_out_explicit_and_counted(tmp_path, monkeypatch):
    run, code, metrics = _run06(tmp_path, monkeypatch, extra_args=("--exclude-secreted",))
    assert code == 0  # Tier 1 still passes
    fasta = (run / "tables/step2_1a_ectodomains.fasta").read_text()
    assert "WNT2" not in fasta and "CDH3_EC1" in fasta
    tc = metrics["tier_counts"]
    assert tc["tier2_secreted_input_parents"] == 1
    assert tc["tier2_secreted_passed_parents"] == 0
    assert tc["tier2_secreted_excluded_by_flag_parents"] == 1
    assert metrics["parameters"]["exclude_secreted"] is True
    assert any("--exclude-secreted" in w for w in metrics["warnings"])
    df = pd.read_csv(run / "tables/step2_1a_ectodomains.csv")
    wnt2 = df[df["parent_gene"] == "WNT2"].iloc[0]
    assert wnt2["status"] == "FAIL" and "--exclude-secreted" in wnt2["reason"]


def test_include_and_exclude_secreted_conflict(tmp_path, monkeypatch):
    run = tmp_path / "run6"
    (run / "tables").mkdir(parents=True)
    (run / "tables/step1_4_target_proteins.fasta").write_text(FASTA)
    monkeypatch.setattr(sys, "argv", ["06", "--run-dir", str(run),
                                      "--include-secreted", "--exclude-secreted"])
    with pytest.raises(SystemExit) as exc:
        m06.main()
    assert exc.value.code == 2


def test_unprocessable_secreted_counted_and_logged_not_dropped(tmp_path, monkeypatch):
    fasta = FASTA + (
        f">P00002|NOSIG|tier=Tier_2_Secreted|loc=Secreted_Extracellular|TM=0|EC_max=0|log2FC=2.0|priority=0.4\n{'M' + 'S' * 79}\n"
        f">P00003|SHORTY|tier=Tier_2_Secreted|loc=Secreted_Extracellular|TM=0|EC_max=0|log2FC=2.0|priority=0.3\n{SIGNAL + 'ACDEFGHIKL'}\n"
    )
    # SHORTY full length is exactly 30 aa (QC pass); mature part is 10 aa.
    run, code, metrics = _run06(tmp_path, monkeypatch, fasta=fasta)
    assert code == 0
    tc = metrics["tier_counts"]
    assert tc["tier2_secreted_input_parents"] == 3
    assert tc["tier2_secreted_passed_parents"] == 1
    assert tc["tier2_secreted_unprocessable_parents"] == 2
    unproc = {u["parent_gene"]: u["reason"] for u in tc["tier2_secreted_unprocessable"]}
    assert "no verified UniProt signal peptide" in unproc["NOSIG"]
    assert "mature secreted sequence" in unproc["SHORTY"]
    assert any("could not be processed" in w for w in metrics["warnings"])
    df = pd.read_csv(run / "tables/step2_1a_ectodomains.csv")
    assert set(df[df["status"] == "FAIL"]["parent_gene"]) == {"NOSIG", "SHORTY"}


def test_only_secreted_excluded_fails_closed(tmp_path, monkeypatch):
    fasta = FASTA.split(">P22223")[0]
    run, code, metrics = _run06(tmp_path, monkeypatch, fasta=fasta,
                                extra_args=("--exclude-secreted",))
    assert code != 0
    assert metrics["qc_status"] == "FAILED"
    assert metrics["tier_counts"]["tier2_secreted_excluded_by_flag_parents"] == 1


def test_secreted_mature_extraction_unit():
    topo = m06.parse_uniprot_topology(ENTRIES["P09544"], SEC_SEQ, 20)
    assert topo["segment_type"] == "tier2_secreted_mature"
    assert topo["segments"] == [(21, len(SEC_SEQ), MATURE)]
    # No signal peptide -> no fabricated segment.
    topo2 = m06.parse_uniprot_topology(ENTRIES["P00002"], SEC_SEQ, 20)
    assert topo2["segments"] == [] and topo2["has_signal_peptide"] is False


def test_gse50760_handoff_tier2_count_carried():
    """Real Stage 1 handoff (read-only): 128 Tier-2 parents must enter 2.1a."""
    fasta = (Path(__file__).resolve().parents[2] / "results/GSE50760_run/tables"
             / "step1_4_target_proteins.fasta")
    if not fasta.exists():
        pytest.skip("GSE50760 run artifacts not present")
    headers = [l for l in fasta.read_text().splitlines() if l.startswith(">")]
    tier2 = [h for h in headers if "tier=Tier_2_Secreted" in h]
    tier1 = [h for h in headers if "tier=Tier_1_Surface" in h]
    assert len(headers) == 220 and len(tier1) == 92 and len(tier2) == 128
    assert any("|WNT2|" in h for h in tier2)
