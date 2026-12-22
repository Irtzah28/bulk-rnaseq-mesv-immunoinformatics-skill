"""B-05: docked-complex identity must be verified by exact sequence before
any interface metric / delta-G; NMA must not PASS without the vaccine."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

from conftest import load_script

dock = load_script("16_molecular_docking.py")
REPO = Path(__file__).resolve().parents[1]

AA3 = {v: k for k, v in dock.AA3TO1.items() if k not in {"MSE", "SEC"}}
RECEPTOR_A = "ACDEFGHIKLMNPQRSTVWYACDEFGHIKL"          # 30 aa
RECEPTOR_C = "WYVTSRQPNMLKIHGFEDCA"                    # 20 aa
VACCINE = "MKTAYIAKQRQISFVKSHFSRQDILDLWIYHTQGYFP"      # 38 aa


def write_pdb(path, chains, end=True):
    """chains: list of (chain_id, sequence, y_offset). CA-only PDB."""
    lines, serial = [], 1
    for chain_id, seq, y in chains:
        for i, aa in enumerate(seq, start=1):
            x = i * 3.8
            lines.append(
                f"ATOM  {serial:5d}  CA  {AA3[aa]:>3} {chain_id}{i:4d}    "
                f"{x:8.3f}{y:8.3f}{0.0:8.3f}  1.00 50.00           C"
            )
            serial += 1
        lines.append(f"TER   {serial:5d}      {AA3[seq[-1]]:>3} {chain_id}{len(seq):4d}")
        serial += 1
    if end:
        lines.append("END")
    path.write_text("\n".join(lines) + "\n")
    return path


def parse_model(path):
    return next(dock.PDBParser(QUIET=True).get_structure("T", str(path)).get_models())


def test_correct_complex_verified(tmp_path):
    p = write_pdb(tmp_path / "complex.pdb",
                  [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0), ("L", VACCINE, 4.0)])
    rec, lig, details = dock.verify_complex_identity(
        parse_model(p), VACCINE, expected_receptor_seqs=[RECEPTOR_A, RECEPTOR_C])
    assert lig == ["L"] and sorted(rec) == ["A", "C"]
    assert details["identity_verified"] is True


def test_receptor_only_complex_fails_no_length_guess(tmp_path):
    # Original bug: MD-2 (chain C) was picked as vaccine by length proximity.
    p = write_pdb(tmp_path / "receptor_only.pdb",
                  [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0)])
    with pytest.raises(dock.IdentityMismatchError, match="FAIL_IDENTITY_MISMATCH"):
        dock.verify_complex_identity(
            parse_model(p), VACCINE, expected_receptor_seqs=[RECEPTOR_A, RECEPTOR_C])


def test_explicit_mislabelled_ligand_chain_fails(tmp_path):
    p = write_pdb(tmp_path / "complex.pdb",
                  [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0), ("L", VACCINE, 4.0)])
    with pytest.raises(dock.IdentityMismatchError):
        dock.verify_complex_identity(
            parse_model(p), VACCINE,
            expected_receptor_seqs=[RECEPTOR_A, RECEPTOR_C],
            receptor_chains_arg="A,L", ligand_chains_arg="C")


def test_tagged_vaccine_and_wrong_receptor_fail(tmp_path):
    p = write_pdb(tmp_path / "tagged.pdb",
                  [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0),
                   ("L", VACCINE + "HHHHHH", 4.0)])
    with pytest.raises(dock.IdentityMismatchError):
        dock.verify_complex_identity(
            parse_model(p), VACCINE, expected_receptor_seqs=[RECEPTOR_A, RECEPTOR_C])
    wrong_rec = "A" * len(RECEPTOR_A)
    p2 = write_pdb(tmp_path / "wrong_rec.pdb",
                   [("A", wrong_rec, 0.0), ("C", RECEPTOR_C, 8.0), ("L", VACCINE, 4.0)])
    with pytest.raises(dock.IdentityMismatchError, match="receptor"):
        dock.verify_complex_identity(
            parse_model(p2), VACCINE, expected_receptor_seqs=[RECEPTOR_A, RECEPTOR_C])


def test_concatenated_pdb_rejected(tmp_path):
    rec = write_pdb(tmp_path / "rec.pdb", [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0)])
    lig = write_pdb(tmp_path / "lig.pdb", [("L", VACCINE, 4.0)])
    concat = tmp_path / "concat.pdb"
    concat.write_text(rec.read_text() + lig.read_text())
    with pytest.raises(dock.IdentityMismatchError, match="concatenated"):
        dock.validate_pdb_not_concatenated(concat)


def _make_run_dir(tmp_path):
    run = tmp_path / "run"
    for d in ("structures", "tables", "sequences", "metrics", "figures"):
        (run / d).mkdir(parents=True)
    write_pdb(run / "structures/step2_6_receptor_4G8A.pdb",
              [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0)])
    write_pdb(run / "structures/step2_6_ligand_vaccine.pdb", [("L", VACCINE, 4.0)])
    (run / "sequences/step2_3_mesv_constructs.fasta").write_text(
        f">MESV_Construct_1|adjuvant=TestAdj\n{VACCINE}\n")
    (run / "tables/step2_3_construct_components.csv").write_text(
        "construct_id,segment_index,sequence,start_pos,end_pos\n"
        f"MESV_Construct_1,1,{VACCINE},1,{len(VACCINE)}\n")
    (run / "metrics/step2_5_metrics.json").write_text(json.dumps({
        "construct_id": "MESV_Construct_1", "adjuvant_name": "TestAdj",
        "fold_status": "PASS", "docking_permitted": True,
    }))
    return run


def test_docking_cli_identity_failure_exit2_prior_complex_untouched(tmp_path):
    run = _make_run_dir(tmp_path)
    prior = run / "structures/step2_6_docked_complex.pdb"
    prior.write_text("PRIOR GOOD COMPLEX\n")
    concat = tmp_path / "concat.pdb"
    concat.write_text(
        (run / "structures/step2_6_receptor_4G8A.pdb").read_text()
        + (run / "structures/step2_6_ligand_vaccine.pdb").read_text())
    proc = subprocess.run(
        [sys.executable, str(REPO / "scripts/16_molecular_docking.py"),
         "--run-dir", str(run), "--docked-complex", str(concat)],
        capture_output=True, text=True)
    assert proc.returncode == 2, proc.stdout + proc.stderr
    assert prior.read_text() == "PRIOR GOOD COMPLEX\n"
    metrics = json.loads((run / "metrics/step2_6_metrics.json").read_text())
    assert metrics["status"] == "FAIL_IDENTITY_MISMATCH"
    assert "delta_g" not in json.dumps(metrics).lower() or \
        metrics.get("docking_stats") is None


def test_nma_receptor_only_with_doctored_metrics_fails(tmp_path):
    run = _make_run_dir(tmp_path)
    write_pdb(run / "structures/step2_6_docked_complex.pdb",
              [("A", RECEPTOR_A, 0.0), ("C", RECEPTOR_C, 8.0)])
    # Doctored Step 2.6 metrics claiming PASS with vaccine chain B.
    (run / "metrics/step2_6_metrics.json").write_text(json.dumps({
        "status": "PASS", "construct_id": "MESV_Construct_1",
        "docking_stats": {"receptor_chains": "A,C", "vaccine_chains": "B"},
    }))
    proc = subprocess.run(
        [sys.executable, str(REPO / "scripts/16b_nma_dynamics.py"),
         "--run-dir", str(run)],
        capture_output=True, text=True)
    assert proc.returncode == 2, proc.stdout + proc.stderr
    metrics = json.loads((run / "metrics/step2_6b_metrics.json").read_text())
    assert metrics["status"] == "FAIL_IDENTITY_MISMATCH"


def test_nma_disconnected_components_no_nan_crash(tmp_path):
    """Extra crash fix: zero modes from disconnected chains must not
    produce inf/NaN NMA metrics."""
    import numpy as np
    nma = load_script("16b_nma_dynamics.py")
    residues = []
    for chain, role, offset in (("A", "Receptor", 0.0), ("L", "Vaccine", 500.0)):
        for i in range(15):
            residues.append({
                "idx": len(residues), "chain_id": chain, "role": role,
                "resname": "ALA", "aa1": "A", "resnum": i + 1,
                "coord": np.array([2.3 * np.cos(i * 1.75),
                                   offset + 2.3 * np.sin(i * 1.75),
                                   i * 1.5]),
                "pdb_bfactor": 50.0,
            })
    coords = np.vstack([r["coord"] for r in residues])
    hessian, pairs, n_components = nma.build_anm_hessian(coords, 15.0)
    assert n_components == 2
    out = nma.compute_nma_metrics(residues, pairs, hessian, 20, n_components, tmp_path)
    assert np.all(np.isfinite(out["eigenvalues"]))
    assert np.all(np.isfinite(out["deformability"]))
