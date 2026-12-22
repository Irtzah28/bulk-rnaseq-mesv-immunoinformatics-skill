"""B-06 regression tests: Step 2.5 fold gate must fail closed.

Covers: severe Ramachandran geometry -> FAIL (no docking permission, patches
not VALID, non-zero exit); B-factor column is pLDDT only for known predictors
that encode it there; generic filenames are not auto-labelled AlphaFold3;
unknown source does not permit docking; failed sequence-mismatch ingest
preserves the previous final PDB; --min-favoured-pct actually gates PASS;
reasonable (helix/sheet) geometry does not FAIL.

Set B06_STRUCTURE_SCRIPT to run the CLI/unit tests against another copy of
15_structure_validation.py (used to record fail-before evidence on the
original commit 456923f version).
"""

from __future__ import annotations

import csv
import importlib.util
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[1]
SCRIPT = Path(os.environ.get("B06_STRUCTURE_SCRIPT", REPO / "scripts" / "15_structure_validation.py"))


def load_module():
    spec = importlib.util.spec_from_file_location("b06_structure_validation", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# Synthetic PDB builder: exact backbone phi/psi via internal coordinates.
# Standard bond lengths/angles (N-CA 1.458, CA-C 1.525, C-N 1.329 A;
# N-CA-C 111.2, CA-C-N 116.2, C-N-CA 121.7 deg; omega = 180).
# ---------------------------------------------------------------------------

def _place(a, b, c, bond, angle_deg, dihedral_deg):
    """Atom d with |d-c|=bond, angle(b,c,d)=angle, dihedral(a,b,c,d)=dihedral."""
    a, b, c = (np.asarray(v, dtype=float) for v in (a, b, c))
    bc = (c - b) / np.linalg.norm(c - b)
    n = np.cross(b - a, bc)
    n = n / np.linalg.norm(n)
    m = np.cross(n, bc)
    theta, phi = math.radians(angle_deg), math.radians(dihedral_deg)
    direction = -math.cos(theta) * bc + math.sin(theta) * (math.cos(phi) * m + math.sin(phi) * n)
    return c + bond * direction


def build_pdb(n_res=40, phi=-57.0, psi=-47.0, bfactor=80.0, resname="ALA"):
    """Poly-Ala chain with uniform phi/psi (helix defaults; phi=80/psi=-100 is
    ~100% Ramachandran-disallowed). B-factor column set to `bfactor`."""
    n0 = np.array([0.0, 0.0, 0.0])
    ca0 = np.array([1.458, 0.0, 0.0])
    ang = math.radians(180.0 - 111.2)
    c0 = ca0 + 1.525 * np.array([math.cos(ang), math.sin(ang), 0.0])
    coords = {1: {"N": n0, "CA": ca0, "C": c0}}
    for i in range(2, n_res + 1):
        p = coords[i - 1]
        ni = _place(p["N"], p["CA"], p["C"], 1.329, 116.2, psi)
        cai = _place(p["CA"], p["C"], ni, 1.458, 121.7, 180.0)
        ci = _place(p["C"], ni, cai, 1.525, 111.2, phi)
        coords[i] = {"N": ni, "CA": cai, "C": ci}

    lines, serial = [], 1
    for i in range(1, n_res + 1):
        atoms = dict(coords[i])
        ca, c, nn = coords[i]["CA"], coords[i]["C"], coords[i]["N"]
        atoms["O"] = c - 1.23 * (ca - c) / np.linalg.norm(ca - c)
        v1 = (nn - ca) / np.linalg.norm(nn - ca)
        v2 = (c - ca) / np.linalg.norm(c - ca)
        perp = np.cross(v1, v2)
        perp = perp / np.linalg.norm(perp)
        atoms["CB"] = ca + 1.53 * (-(v1 + v2) / np.linalg.norm(v1 + v2) * 0.6 + perp * 0.8)
        for name in ("N", "CA", "C", "O", "CB"):
            x, y, z = atoms[name]
            lines.append(
                f"ATOM  {serial:5d} {name:^4s} {resname} A{i:4d}    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfactor:6.2f}           {name[0]}"
            )
            serial += 1
    return "\n".join(lines) + "\nEND\n"


def make_run_dir(tmp_path: Path, n_res=40) -> Path:
    run_dir = tmp_path / "run"
    (run_dir / "sequences").mkdir(parents=True)
    (run_dir / "tables").mkdir(parents=True)
    seq = "A" * n_res
    (run_dir / "sequences" / "step2_4_eligible_constructs.fasta").write_text(
        f">TEST_CONSTRUCT|adjuvant=TestAdj\n{seq}\n", encoding="utf-8"
    )
    with (run_dir / "tables" / "step2_3_construct_components.csv").open("w", newline="") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["construct_id", "segment_index", "component_type",
                        "component_name", "sequence", "start_pos", "end_pos"],
        )
        writer.writeheader()
        writer.writerow({
            "construct_id": "TEST_CONSTRUCT", "segment_index": 1,
            "component_type": "Adjuvant", "component_name": "TestAdj",
            "sequence": seq, "start_pos": 1, "end_pos": n_res,
        })
    return run_dir


def run_cli(run_dir: Path, structure: Path, *extra_args: str) -> subprocess.CompletedProcess:
    env = dict(os.environ, MPLCONFIGDIR=str(run_dir / ".mplconfig"))
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--run-dir", str(run_dir),
         "--structure-file", str(structure), *extra_args],
        capture_output=True, text=True, env=env, timeout=300,
    )


def read_metrics(run_dir: Path) -> dict:
    return json.loads((run_dir / "metrics" / "step2_5_metrics.json").read_text(encoding="utf-8"))


# ---------------------------------------------------------------------------
# CLI behaviour
# ---------------------------------------------------------------------------

def test_bad_geometry_fails_closed_no_docking(tmp_path):
    """0% favoured / ~100% disallowed with B-factor 80 must FAIL even when the
    source is a known predictor (so pLDDT=80 cannot rescue garbage geometry)."""
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "bad.pdb"
    pdb.write_text(build_pdb(phi=80.0, psi=-100.0, bfactor=80.0), encoding="utf-8")

    proc = run_cli(run_dir, pdb, "--structure-source", "colabfold")

    assert proc.returncode != 0, proc.stdout + proc.stderr
    metrics = read_metrics(run_dir)
    stats = metrics["ramachandran_stats"]
    assert stats["most_favoured_pct"] < 50.0
    assert stats["disallowed_pct"] > 10.0
    assert metrics["status"] == "FAIL"
    assert metrics["fold_status"] == "FAIL_LOW_CONFIDENCE_FOLD"
    assert metrics["docking_permitted"] is False
    assert "permits downstream docking" not in metrics["fold_recommendation"].lower()
    assert metrics["discontinuous_bcell_summary"]["status"] != "VALID"
    assert metrics["disulfide_engineering_summary"]["status"] != "VALID"


def test_bad_geometry_still_fails_with_min_favoured_zero(tmp_path):
    """--min-favoured-pct must not be usable to waive the absolute geometry floor."""
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "bad.pdb"
    pdb.write_text(build_pdb(phi=80.0, psi=-100.0), encoding="utf-8")

    proc = run_cli(run_dir, pdb, "--structure-source", "colabfold", "--min-favoured-pct", "0")

    assert proc.returncode != 0, proc.stdout + proc.stderr
    assert read_metrics(run_dir)["fold_status"] == "FAIL_LOW_CONFIDENCE_FOLD"


def test_generic_filename_unknown_source_no_plddt_no_docking(tmp_path):
    """Generic filename: not AF3, source=unknown, B-factor 80 is NOT pLDDT,
    docking not permitted until the researcher declares --structure-source."""
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "model.pdb"
    pdb.write_text(build_pdb(bfactor=80.0), encoding="utf-8")  # good helix geometry

    proc = run_cli(run_dir, pdb)

    assert proc.returncode == 0, proc.stdout + proc.stderr
    metrics = read_metrics(run_dir)
    assert metrics["structure_source"] == "unknown"
    assert metrics["docking_permitted"] is False
    assert metrics["ramachandran_stats"]["mean_plddt"] is None
    assert metrics["ramachandran_stats"]["plddt_status"] != "available"
    assert metrics["disordered_fraction"] is None
    # Null pLDDT is neither 0 nor 100: fold cannot PASS on absent confidence.
    assert metrics["fold_status"] != "PASS"
    assert metrics["discontinuous_bcell_summary"]["status"] != "VALID"
    assert any("structure-source" in w for w in metrics["warnings"])


def test_experimental_bfactor_is_not_plddt(tmp_path):
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "model.pdb"
    pdb.write_text(build_pdb(bfactor=80.0), encoding="utf-8")

    proc = run_cli(run_dir, pdb, "--structure-source", "experimental")

    assert proc.returncode == 0, proc.stdout + proc.stderr
    metrics = read_metrics(run_dir)
    assert metrics["structure_source"] == "experimental"
    assert metrics["ramachandran_stats"]["mean_plddt"] is None
    assert metrics["fold_status"] != "PASS"  # capped: no pLDDT evidence
    assert metrics["docking_permitted"] is True  # explicitly declared, good geometry


def test_helix_colabfold_plddt_passes(tmp_path):
    """Reasonable geometry + known predictor: pLDDT read from B-factor, PASS."""
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "model.pdb"
    pdb.write_text(build_pdb(phi=-57.0, psi=-47.0, bfactor=80.0), encoding="utf-8")

    proc = run_cli(run_dir, pdb, "--structure-source", "colabfold")

    assert proc.returncode == 0, proc.stdout + proc.stderr
    metrics = read_metrics(run_dir)
    assert metrics["ramachandran_stats"]["most_favoured_pct"] >= 90.0
    assert metrics["ramachandran_stats"]["mean_plddt"] == pytest.approx(80.0)
    assert metrics["fold_status"] == "PASS"
    assert metrics["docking_permitted"] is True


def test_sheet_geometry_does_not_fail(tmp_path):
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "model.pdb"
    pdb.write_text(build_pdb(phi=-120.0, psi=130.0, bfactor=85.0), encoding="utf-8")

    proc = run_cli(run_dir, pdb, "--structure-source", "colabfold")

    assert proc.returncode == 0, proc.stdout + proc.stderr
    metrics = read_metrics(run_dir)
    assert metrics["fold_status"] != "FAIL_LOW_CONFIDENCE_FOLD"
    assert metrics["status"] != "FAIL"


def test_af3_explicit_still_blocks_docking(tmp_path):
    run_dir = make_run_dir(tmp_path)
    pdb = tmp_path / "model.pdb"
    pdb.write_text(build_pdb(bfactor=90.0), encoding="utf-8")

    proc = run_cli(run_dir, pdb, "--structure-source", "alphafold3_server")

    assert proc.returncode == 0, proc.stdout + proc.stderr
    metrics = read_metrics(run_dir)
    assert metrics["structure_source"] == "alphafold3_server"
    assert metrics["docking_permitted"] is False  # licence gate
    assert metrics["ramachandran_stats"]["mean_plddt"] == pytest.approx(90.0)


def test_failed_mismatch_ingest_preserves_prior_pdb(tmp_path):
    run_dir = make_run_dir(tmp_path)
    good = tmp_path / "good.pdb"
    good.write_text(build_pdb(), encoding="utf-8")
    proc = run_cli(run_dir, good, "--structure-source", "colabfold")
    assert proc.returncode == 0, proc.stdout + proc.stderr
    final_pdb = run_dir / "structures" / "step2_5_final_vaccine.pdb"
    prior_bytes = final_pdb.read_bytes()
    assert prior_bytes

    # Same length, wrong sequence (poly-Gly vs poly-Ala construct).
    mismatch = tmp_path / "mismatch.pdb"
    mismatch.write_text(build_pdb(resname="GLY"), encoding="utf-8")
    proc = run_cli(run_dir, mismatch, "--structure-source", "colabfold")

    assert proc.returncode != 0, proc.stdout + proc.stderr
    assert final_pdb.read_bytes() == prior_bytes


# ---------------------------------------------------------------------------
# Unit behaviour
# ---------------------------------------------------------------------------

def test_infer_structure_source_requires_unambiguous_evidence():
    mod = load_module()
    infer = mod.infer_structure_source
    assert infer(None, False, Path("model.pdb"), None) == "unknown"
    assert infer(None, False, Path("fold_myconstruct.pdb"), None) == "unknown"
    assert infer(None, False, Path("structure.cif"), None) == "unknown"
    # Unambiguous server artefacts still auto-detect.
    assert infer(None, False, Path("fold_job1_model_0.cif"), None) == "alphafold3_server"
    assert infer(None, False, Path("model.cif"), {"ptm": 0.8}) == "alphafold3_server"
    assert infer(
        None, False, Path("job_unrelaxed_rank_001_alphafold2_ptm_model_1.pdb"), None
    ) == "colabfold"
    # Explicit declaration always wins.
    assert infer("experimental", False, Path("fold_job1_model_0.cif"), None) == "experimental"


def test_classify_geometry_thresholds_and_min_favoured_wiring():
    mod = load_module()
    classify = mod.classify_4tier_fold_status

    def status(**kw):
        base = dict(mean_plddt=80.0, ptm=None, disordered_fraction=0.1,
                    ramachandran_favored=92.0, ca_clashes=0,
                    disallowed_pct=1.0, min_favoured_pct=85.0)
        base.update(kw)
        return classify(**base)[0]

    assert status() == "PASS"
    # --min-favoured-pct is wired in: raising it demotes PASS to conditional.
    assert status(ramachandran_favored=88.0, min_favoured_pct=85.0) == "PASS"
    assert status(ramachandran_favored=88.0, min_favoured_pct=95.0) == "CONDITIONAL_REFINABLE"
    # Absolute floors cannot be waived by lowering the threshold.
    assert status(ramachandran_favored=30.0, disallowed_pct=40.0,
                  min_favoured_pct=0.0) == "FAIL_LOW_CONFIDENCE_FOLD"
    assert status(ramachandran_favored=92.0, disallowed_pct=20.0) == "FAIL_LOW_CONFIDENCE_FOLD"
    assert status(ramachandran_favored=49.0, disallowed_pct=5.0) == "FAIL_LOW_CONFIDENCE_FOLD"
    # Genuinely borderline geometry keeps a conditional tier...
    assert status(ramachandran_favored=75.0, disallowed_pct=3.0) == "CONDITIONAL_REFINABLE"
    # ...but poor geometry is not conditional/dockable.
    assert status(ramachandran_favored=60.0, disallowed_pct=3.0) == "WARN_FLEXIBLE_CHIMERA"
    # Null pLDDT (unknown/experimental source) caps at conditional, never PASS,
    # and is not silently treated as 0 (which would FAIL good geometry).
    assert status(mean_plddt=None, disordered_fraction=None) == "CONDITIONAL_REFINABLE"
    assert status(mean_plddt=None, disordered_fraction=None,
                  ramachandran_favored=20.0, disallowed_pct=50.0) == "FAIL_LOW_CONFIDENCE_FOLD"
