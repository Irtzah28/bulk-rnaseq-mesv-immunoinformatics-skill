#!/usr/bin/env python3
"""
Step 2.6b: Normal Mode Analysis (ANM/iMODS-Style) & Molecular Dynamics Prep.

Zero-GPU, pure-Python Anisotropic Network Model (ANM) Normal Mode Analysis on
the docked TLR4/MD-2–Vaccine complex, plus optional external iMODS ingestion and
Google Colab T4 GPU OpenMM MD notebook export (`dynamics/step2_6b_openmm_colab.ipynb`).

Computes all 6 iMODS-standard stability metrics across the lowest N non-trivial
eigenmodes (skipping the 6 rigid-body zero modes):
  1. Per-residue Deformability index (0-1 normalized local strain)
  2. NMA B-factor & RMSF (Å) vs. crystallographic/PDB B-factor correlation
  3. Lowest non-trivial eigenvalue & top-N eigenvalue spectrum
  4. Individual & cumulative mode variance (%)
  5. Dynamic Cross-Correlation Matrix (DCCM) & inter-chain receptor-ligand coupling
  6. Elastic Network Model (ENM) CA-CA contact map

External options: iMODS outputs ingest via --imods-dir; the OpenMM Colab
notebook needs the researcher's Google account/GPU. The fold-confidence gate
blocks NMA on low-pLDDT/disordered folds fail-closed (see
stage2_schema.EXTERNAL_SERVER_GUIDANCE["step2_6b"] / SKILL.md); a blocked
NMA is a result to report, not to bypass silently.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

try:
    from Bio.PDB import MMCIFParser, PDBParser
except Exception as exc:  # pragma: no cover
    MMCIFParser = None  # type: ignore[assignment]
    PDBParser = None  # type: ignore[assignment]
    BIOPYTHON_ERR = exc
else:
    BIOPYTHON_ERR = None

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None  # type: ignore[assignment]

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import STAGE2_FILES, attach_stage2_telemetry, external_guidance_lines, write_stage2_failure_metrics
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


AA_THREE_TO_ONE: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U",
}


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    """Parse CLI arguments for Step 2.6b NMA & dynamics stability."""
    parser = argparse.ArgumentParser(
        description="Step 2.6b: Pure-Python ANM Normal Mode Analysis & OpenMM Colab MD Prep. "
        + " ".join(external_guidance_lines("step2_6b")),
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument(
        "--run-dir",
        required=True,
        help="Pipeline run directory (e.g., results/GSE50760_run).",
    )
    parser.add_argument(
        "--complex-pdb",
        default=None,
        help="Docked complex PDB/mmCIF path (defaults to <run-dir>/structures/step2_6_docked_complex.pdb).",
    )
    parser.add_argument(
        "--cutoff",
        type=float,
        default=15.0,
        help="ANM elastic network CA-CA distance cutoff in Angstroms (default: 15.0).",
    )
    parser.add_argument(
        "--n-modes",
        type=int,
        default=20,
        help="Number of non-trivial lowest-frequency modes to evaluate (default: 20).",
    )
    parser.add_argument(
        "--imods-dir",
        default=None,
        help="Optional directory containing external iMODS output files to ingest.",
    )
    parser.add_argument(
        "--mode",
        choices=["complex", "monomer"],
        default="complex",
        help="NMA analysis mode: 'complex' (docked receptor+vaccine) or 'monomer' (vaccine only) (default: complex).",
    )
    parser.add_argument(
        "--allow-conditional-fold",
        action="store_true",
        help="Allow NMA on CONDITIONAL_REFINABLE folds when borderline metrics are present.",
    )
    parser.add_argument(
        "--export-openmm-colab",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Export ready-to-run Google Colab T4 GPU OpenMM MD notebook (default: True).",
    )
    return parser.parse_args(argv)


def _safe_pearson(x: np.ndarray, y: np.ndarray) -> Optional[float]:
    """Compute Pearson correlation safely, returning None if variance is zero."""
    if len(x) < 3 or len(x) != len(y):
        return None
    x_std = float(np.std(x))
    y_std = float(np.std(y))
    if x_std < 1e-12 or y_std < 1e-12:
        return None
    corr = float(np.corrcoef(x, y)[0, 1])
    if math.isnan(corr):
        return None
    return round(corr, 4)


def detect_chain_breaks(residues: Sequence[Dict[str, Any]], max_ca_dist: float = 4.2) -> Tuple[int, List[str]]:
    """BIO-V2-31: Detect sequential residue-number gaps and CA-CA > 4.2 A chain breaks."""
    breaks: List[str] = []
    for i in range(1, len(residues)):
        prev = residues[i - 1]
        cur = residues[i]
        if prev["chain_id"] != cur["chain_id"]:
            continue
        seq_gap = int(cur["resnum"]) - int(prev["resnum"])
        ca_dist = float(np.linalg.norm(cur["coord"] - prev["coord"]))
        if seq_gap > 1 or ca_dist > max_ca_dist:
            reasons: List[str] = []
            if seq_gap > 1:
                reasons.append(f"resnum_gap={seq_gap}")
            if ca_dist > max_ca_dist:
                reasons.append(f"CA-CA={ca_dist:.2f}A>{max_ca_dist:.1f}A")
            breaks.append(
                f"Chain {cur['chain_id']} ({cur['role']}): {prev['resname']}{prev['resnum']}->{cur['resname']}{cur['resnum']} ({', '.join(reasons)})"
            )
    return len(breaks), breaks


def load_step26_context(run_dir: Path) -> Dict[str, Any]:
    """Read upstream Step 2.6 context metadata & clash/truncation warnings if present."""
    metrics_path = run_dir / "metrics" / "step2_6_metrics.json"
    ctx: Dict[str, Any] = {
        "construct_id": "",
        "adjuvant_name": "Adjuvant",
        "receptor": "TLR4/MD-2 (4G8A)",
        # No guessed chain defaults (B-05): chain roles must come from a
        # verified Step 2.6 run, never from convention.
        "receptor_chains": set(),
        "vaccine_chains": set(),
        "step26_heavy_clashes": 0,
        "step26_ca_clashes": 0,
        "step26_missing_vac_aa": 0,
        "step26_missing_vac_pct": 0.0,
        "step26_status": "",
        "step26_metrics_present": metrics_path.exists(),
        "step26_metrics_readable": False,
    }
    if not metrics_path.exists():
        return ctx
    try:
        data = json.loads(metrics_path.read_text(encoding="utf-8"))
        ctx["construct_id"] = data.get("construct_id", ctx["construct_id"])
        ctx["adjuvant_name"] = data.get("adjuvant_name", ctx["adjuvant_name"])
        ctx["receptor"] = data.get("receptor", ctx["receptor"])
        ctx["step26_status"] = str(data.get("status") or "")
        stats = data.get("docking_stats", {})
        rec_raw = str(stats.get("receptor_chains", "")).strip()
        vac_raw = str(stats.get("vaccine_chains", "")).strip()
        if rec_raw:
            ctx["receptor_chains"] = {c.strip() for c in rec_raw.split(",") if c.strip()}
        if vac_raw:
            ctx["vaccine_chains"] = {c.strip() for c in vac_raw.split(",") if c.strip()}
        ctx["step26_heavy_clashes"] = int(stats.get("interchain_heavy_atom_clashes", 0) or 0)
        ctx["step26_ca_clashes"] = int(stats.get("interchain_ca_clashes", 0) or 0)
        ctx["step26_missing_vac_aa"] = int(stats.get("missing_vaccine_aa", 0) or 0)
        ctx["step26_missing_vac_pct"] = float(stats.get("missing_vaccine_pct", 0.0) or 0.0)
        ctx["step26_metrics_readable"] = True
    except Exception:
        ctx["step26_status"] = "UNREADABLE"
    return ctx


def _docking_identity_helpers():
    """Load exact-identity helpers from Step 2.6 (single source of truth)."""
    spec = importlib.util.spec_from_file_location(
        "step2_6_molecular_docking", _SCRIPT_DIR / "16_molecular_docking.py"
    )
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def verify_nma_input_identity(
    run_dir: Path,
    complex_path: Path,
    ctx: Dict[str, Any],
    nma_mode: str,
) -> Dict[str, Any]:
    """Fail-closed identity guard before NMA (B-05).

    Complex mode requires a non-FAIL Step 2.6 result whose declared
    receptor/vaccine chain sets exactly cover the file, and the vaccine
    chain sequence must exactly equal the expected construct sequence --
    so doctored Step 2.6 metrics cannot launder a receptor-only complex.
    Monomer mode requires a single chain exactly matching the construct.
    """
    dock = _docking_identity_helpers()
    if not complex_path.exists():
        raise ValueError(f"FAIL_IDENTITY_MISMATCH: NMA input structure not found: {complex_path}")
    chain_seqs = dock.pdb_chain_sequences(complex_path)
    if not chain_seqs:
        raise ValueError(f"FAIL_IDENTITY_MISMATCH: no protein chains in {complex_path}")

    cid = str(ctx.get("construct_id") or "").strip() or None
    if cid in {"MESV_Construct", "UNKNOWN_CONSTRUCT"}:
        cid = None
    if cid is None:
        m25_path = run_dir / "metrics" / "step2_5_metrics.json"
        if m25_path.exists():
            try:
                cid = str(json.loads(m25_path.read_text(encoding="utf-8")).get("construct_id") or "").strip() or None
            except Exception:
                cid = None
    expected_seq, _sources = dock.resolve_expected_vaccine_sequence(
        cid, run_dir / "tables", run_dir / "sequences", run_dir / "structures"
    )
    if expected_seq is None:
        # Identify only by exact chain match against Step 2.3 constructs.
        exact = [
            (rec_cid, adj, seq)
            for rec_cid, adj, seq in dock.read_fasta_records(
                run_dir / "sequences" / "step2_3_mesv_constructs.fasta"
            )
            if seq in set(chain_seqs.values())
        ]
        if len(exact) != 1:
            raise ValueError(
                "FAIL_IDENTITY_MISMATCH: expected vaccine construct sequence is "
                "unavailable and no unique Step 2.3 construct exactly matches a "
                "chain in the NMA input; refusing to guess."
            )
        cid, _adj, expected_seq = exact[0]
        ctx["construct_id"] = cid
    elif cid:
        ctx["construct_id"] = cid

    if nma_mode == "monomer":
        if len(chain_seqs) != 1:
            raise ValueError(
                "FAIL_IDENTITY_MISMATCH: monomer NMA requires exactly one protein "
                f"chain; found {sorted(chain_seqs)}."
            )
        vac_chain = next(iter(chain_seqs))
        if chain_seqs[vac_chain] != expected_seq:
            raise ValueError(
                f"FAIL_IDENTITY_MISMATCH: monomer chain {vac_chain} "
                f"({len(chain_seqs[vac_chain])} aa) does not exactly match the "
                f"expected construct sequence ({len(expected_seq)} aa)."
            )
        ctx["receptor_chains"] = set()
        ctx["vaccine_chains"] = {vac_chain}
        return {
            "identity_verified": True,
            "vaccine_chain": vac_chain,
            "receptor_chains": [],
            "chain_lengths": {c: len(v) for c, v in chain_seqs.items()},
        }

    # Complex mode.
    if not ctx.get("step26_metrics_present"):
        raise ValueError(
            "FAIL_IDENTITY_MISMATCH: Step 2.6 metrics not found; complex NMA "
            "requires a verified docking result (chain roles are never guessed)."
        )
    status = str(ctx.get("step26_status") or "")
    if not ctx.get("step26_metrics_readable") or not status or status.startswith("FAIL"):
        raise ValueError(
            f"FAIL_IDENTITY_MISMATCH: Step 2.6 status is '{status or 'MISSING'}'; "
            "NMA on a failed/unverified docking result is blocked."
        )
    rec_chains = set(ctx.get("receptor_chains") or set())
    vac_chains = set(ctx.get("vaccine_chains") or set())
    if not rec_chains or len(vac_chains) != 1:
        raise ValueError(
            "FAIL_IDENTITY_MISMATCH: Step 2.6 metrics must declare >=1 receptor "
            f"chain and exactly 1 vaccine chain; got receptor={sorted(rec_chains)}, "
            f"vaccine={sorted(vac_chains)}."
        )
    if rec_chains & vac_chains:
        raise ValueError(
            f"FAIL_IDENTITY_MISMATCH: receptor/vaccine chain sets overlap: {sorted(rec_chains & vac_chains)}."
        )
    if rec_chains | vac_chains != set(chain_seqs):
        raise ValueError(
            "FAIL_IDENTITY_MISMATCH: declared Step 2.6 chains "
            f"{sorted(rec_chains | vac_chains)} do not exactly cover complex chains "
            f"{sorted(chain_seqs)} (missing vaccine chain or extra chain present)."
        )
    vac_chain = next(iter(vac_chains))
    if chain_seqs[vac_chain] != expected_seq:
        raise ValueError(
            f"FAIL_IDENTITY_MISMATCH: chain {vac_chain} labelled vaccine "
            f"({len(chain_seqs[vac_chain])} aa) does not exactly match the expected "
            f"construct sequence ({len(expected_seq)} aa); refusing NMA on a "
            "misidentified complex."
        )
    # Receptor sequences vs prepared receptor, when the reference exists.
    receptor_verified = False
    structures_dir = run_dir / "structures"
    prepared = sorted(structures_dir.glob("step2_6_receptor_*.pdb")) if structures_dir.exists() else []
    if prepared:
        from collections import Counter

        want = Counter(dock.pdb_chain_sequences(prepared[0]).values())
        got = Counter(chain_seqs[c] for c in rec_chains)
        if got != want:
            raise ValueError(
                "FAIL_IDENTITY_MISMATCH: receptor chain sequences do not match the "
                f"prepared receptor {prepared[0].name}."
            )
        receptor_verified = True
    return {
        "identity_verified": True,
        "vaccine_identity_verified": True,
        "receptor_identity_verified": receptor_verified,
        "vaccine_chain": vac_chain,
        "receptor_chains": sorted(rec_chains),
        "chain_lengths": {c: len(v) for c, v in chain_seqs.items()},
        "step26_status": status,
    }


def extract_ca_residues(
    complex_path: Path,
    receptor_chains: Set[str],
    vaccine_chains: Set[str],
) -> Tuple[List[Dict[str, Any]], List[Tuple[str, str, int, int]]]:
    """Parse structure file and extract all standard polymer CA atoms in chain order."""
    if BIOPYTHON_ERR is not None:
        raise RuntimeError(f"Biopython is required for PDB parsing: {BIOPYTHON_ERR}")
    if not complex_path.exists():
        raise FileNotFoundError(f"Docked complex structure not found: {complex_path}")

    suffix = complex_path.suffix.lower()
    parser = MMCIFParser(QUIET=True) if suffix in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    structure = parser.get_structure("complex", str(complex_path))
    model = next(structure.get_models())

    residues: List[Dict[str, Any]] = []
    chain_spans: List[Tuple[str, str, int, int]] = []

    for chain in model:
        cid = str(chain.id).strip() or "_"
        if cid in vaccine_chains:
            role = "Vaccine"
        elif cid in receptor_chains:
            role = "Receptor"
        else:
            # Fail closed (B-05): an unlabelled chain must never be guessed
            # into a role; that hid a missing vaccine chain.
            raise ValueError(
                f"FAIL_IDENTITY_MISMATCH: chain '{cid}' in {complex_path} is neither a "
                f"declared receptor chain {sorted(receptor_chains)} nor vaccine chain "
                f"{sorted(vaccine_chains)}."
            )

        start_idx = len(residues)
        for res in chain:
            if res.id[0] != " ":
                continue
            if "CA" not in res:
                continue
            ca = res["CA"]
            resname = str(res.get_resname()).strip()
            residues.append(
                {
                    "idx": len(residues),
                    "chain_id": cid,
                    "role": role,
                    "resname": resname,
                    "aa1": AA_THREE_TO_ONE.get(resname, "X"),
                    "resnum": int(res.id[1]),
                    "coord": np.asarray(ca.get_coord(), dtype=np.float64),
                    "pdb_bfactor": float(ca.get_bfactor()),
                }
            )
        end_idx = len(residues) - 1
        if end_idx >= start_idx:
            chain_spans.append((cid, role, start_idx, end_idx))

    if len(residues) < 10:
        raise RuntimeError(f"Insufficient CA residues ({len(residues)}) extracted from {complex_path}")
    return residues, chain_spans


def enrich_receptor_pdb_bfactors(
    run_dir: Path,
    residues: List[Dict[str, Any]],
) -> str:
    """Restore crystallographic receptor B-factors from Step 2.6 receptor PDB if zeroed by docking server."""
    rec_vals = np.array([r["pdb_bfactor"] for r in residues if r["role"] == "Receptor"], dtype=np.float64)
    if rec_vals.size == 0 or float(np.std(rec_vals)) >= 1e-6:
        return "input_complex_pdb"

    structures_dir = run_dir / "structures"
    candidates = sorted(structures_dir.glob("step2_6_receptor_*.pdb")) if structures_dir.exists() else []
    if not candidates:
        return "input_complex_pdb (uniform/zeroed)"

    ref_path = candidates[0]
    try:
        parser = PDBParser(QUIET=True)
        ref_struct = parser.get_structure("rec_ref", str(ref_path))
        ref_model = next(ref_struct.get_models())
        bf_map: Dict[Tuple[str, int], float] = {}
        for chain in ref_model:
            cid = str(chain.id).strip() or "_"
            for res in chain:
                if res.id[0] == " " and "CA" in res:
                    bf_map[(cid, int(res.id[1]))] = float(res["CA"].get_bfactor())
        updated = 0
        for r in residues:
            if r["role"] == "Receptor":
                key = (r["chain_id"], r["resnum"])
                if key in bf_map:
                    r["pdb_bfactor"] = bf_map[key]
                    updated += 1
        if updated > 0:
            return str(ref_path)
    except Exception:
        pass
    return "input_complex_pdb (uniform/zeroed)"


def build_anm_hessian(
    coords: np.ndarray,
    cutoff: float,
) -> Tuple[np.ndarray, np.ndarray, int]:
    """Build the 3N x 3N ANM Hessian matrix and return (Hessian, pairs, n_components)."""
    n_res = coords.shape[0]
    tree = cKDTree(coords)
    pairs = tree.query_pairs(r=cutoff, output_type="ndarray")
    if len(pairs) == 0:
        raise RuntimeError(f"No CA pairs found within cutoff {cutoff} A.")

    i_idx = pairs[:, 0]
    j_idx = pairs[:, 1]
    diff = coords[j_idx] - coords[i_idx]
    dist2 = np.sum(diff * diff, axis=1)
    valid = dist2 > 1e-12
    i_idx = i_idx[valid]
    j_idx = j_idx[valid]
    diff = diff[valid]
    dist2 = dist2[valid]
    valid_pairs = np.column_stack((i_idx, j_idx))

    # Connectivity audit
    adj = csr_matrix(
        (
            np.ones(2 * len(i_idx), dtype=np.float64),
            (np.concatenate([i_idx, j_idx]), np.concatenate([j_idx, i_idx])),
        ),
        shape=(n_res, n_res),
    )
    n_components, _ = connected_components(adj, directed=False)

    # Vectorized 3x3 super-element construction: H_ij = -(d * d^T) / ||d||^2
    blocks = -(diff[:, :, None] * diff[:, None, :]) / dist2[:, None, None]
    hessian = np.zeros((3 * n_res, 3 * n_res), dtype=np.float64)
    h4d = hessian.reshape(n_res, 3, n_res, 3).transpose(0, 2, 1, 3)

    h4d[i_idx, j_idx] = blocks
    h4d[j_idx, i_idx] = blocks
    np.add.at(h4d, (i_idx, i_idx), -blocks)
    np.add.at(h4d, (j_idx, j_idx), -blocks)

    # Enforce exact symmetry to suppress tiny floating-point drift
    hessian = 0.5 * (hessian + hessian.T)
    return hessian, valid_pairs, int(n_components)


def compute_nma_metrics(
    residues: List[Dict[str, Any]],
    pairs: np.ndarray,
    hessian: np.ndarray,
    n_modes: int,
    n_components: int,
    run_dir: Path,
) -> Dict[str, Any]:
    """Diagonalize lowest modes and compute all 6 iMODS-standard NMA metrics."""
    n_res = len(residues)
    # 6 rigid-body modes per disconnected component; clamp cleanly to matrix dimension
    k_req = min(3 * n_res, n_modes + max(6, 6 * n_components) + 4)
    all_evals, all_evecs = eigh(
        hessian,
        subset_by_index=[0, k_req - 1],
        check_finite=False,
    )

    pos_mask = all_evals > 1e-6
    pos_indices = np.where(pos_mask)[0]
    # Never reintroduce zero/near-zero modes (extra crash fix): disconnected
    # components each contribute rigid-body zero modes, and 1/eval then
    # produces inf/NaN metrics and crashes figure generation. Use fewer
    # modes instead.
    selected_idx = pos_indices[:n_modes]
    if len(selected_idx) == 0:
        raise RuntimeError("No positive non-trivial eigenmodes recovered from ANM Hessian.")

    evals = all_evals[selected_idx]
    # Shape: (K, N, 3)
    modes = all_evecs[:, selected_idx].T.reshape(len(evals), n_res, 3)
    k_modes = len(evals)

    inv_evals = 1.0 / evals

    # (a) Per-residue Deformability (local differential displacement across chain neighbors)
    deform_raw = np.zeros(n_res, dtype=np.float64)
    chain_ids = [r["chain_id"] for r in residues]
    for i in range(n_res):
        has_prev = i > 0 and chain_ids[i - 1] == chain_ids[i]
        has_next = i < n_res - 1 and chain_ids[i + 1] == chain_ids[i]
        if not has_prev and not has_next:
            continue
        strain_sq = np.zeros(k_modes, dtype=np.float64)
        if has_prev and has_next:
            d_prev = modes[:, i, :] - modes[:, i - 1, :]
            d_next = modes[:, i + 1, :] - modes[:, i, :]
            strain_sq = np.sum(d_prev * d_prev, axis=1) + np.sum(d_next * d_next, axis=1)
        elif has_prev:
            d_prev = modes[:, i, :] - modes[:, i - 1, :]
            strain_sq = 2.0 * np.sum(d_prev * d_prev, axis=1)
        else:
            d_next = modes[:, i + 1, :] - modes[:, i, :]
            strain_sq = 2.0 * np.sum(d_next * d_next, axis=1)
        deform_raw[i] = float(np.sum(strain_sq * inv_evals))

    max_deform = float(np.max(deform_raw))
    deformability = deform_raw / max_deform if max_deform > 1e-15 else deform_raw.copy()

    # (b) NMA B-Factor & RMSF calibrated to crystallographic receptor PDB B-factors
    # modes shape: (K, N, 3) -> squared amplitude per residue per mode: (K, N)
    disp_sq = np.sum(modes * modes, axis=2)
    msf_raw = np.sum(disp_sq * inv_evals[:, None], axis=0)  # (N,)

    roles = np.array([r["role"] for r in residues])
    pdb_bfactors = np.array([r["pdb_bfactor"] for r in residues], dtype=np.float64)
    rec_mask = roles == "Receptor"
    vac_mask = roles == "Vaccine"

    prefactor_b = (8.0 * math.pi ** 2) / 3.0
    mean_rec_msf = float(np.mean(msf_raw[rec_mask])) if np.any(rec_mask) else float(np.mean(msf_raw))
    mean_rec_pdb_b = float(np.mean(pdb_bfactors[rec_mask])) if np.any(rec_mask) else float(np.mean(pdb_bfactors))
    if mean_rec_msf > 1e-12 and mean_rec_pdb_b > 1e-6:
        scale_c = mean_rec_pdb_b / (prefactor_b * mean_rec_msf)
    else:
        scale_c = 1.0

    nma_rmsf = np.sqrt(np.maximum(scale_c * msf_raw, 0.0))
    nma_bfactor = prefactor_b * scale_c * msf_raw

    # BIO-V2-30: Check per-chain B-factor variance; exclude constant/zero-variance or pLDDT (Vaccine)
    # chains from crystallographic B-factor correlation pooling and report receptor_bfactor_pearson_r as primary.
    chain_ids_arr = np.array([r["chain_id"] for r in residues])
    cryst_mask = np.zeros(n_res, dtype=bool)
    excluded_bfactor_chains: List[Dict[str, Any]] = []
    for cid in dict.fromkeys(chain_ids):
        cmask = chain_ids_arr == cid
        c_roles = set(roles[cmask].tolist())
        c_b = pdb_bfactors[cmask]
        c_std = float(np.std(c_b)) if c_b.size else 0.0
        if "Vaccine" in c_roles:
            excluded_bfactor_chains.append(
                {"chain_id": cid, "reason": "plddt_or_predicted_model_chain", "bfactor_std": round(c_std, 4)}
            )
            continue
        if c_std < 1e-6:
            excluded_bfactor_chains.append(
                {"chain_id": cid, "reason": "zero_variance_constant_bfactor", "bfactor_std": round(c_std, 6)}
            )
            continue
        cryst_mask |= cmask

    bfactor_pearson_rec = (
        _safe_pearson(nma_bfactor[cryst_mask], pdb_bfactors[cryst_mask])
        if np.sum(cryst_mask) >= 3
        else None
    )
    # Do not report a misleading pooled negative overall r across mixed crystallographic + pLDDT chains
    bfactor_pearson_primary = bfactor_pearson_rec
    bfactor_pearson_vac = None

    # (c) & (d) Eigenvalues & Mode Variance
    var_pct = 100.0 * inv_evals / float(np.sum(inv_evals))
    cumvar_pct = np.cumsum(var_pct)

    # (e) Dynamic Cross-Correlation Matrix (DCCM)
    # modes weighted by sqrt(1/eval): (K, N, 3) -> flatten (K, 3) per residue via einsum
    weighted_modes = modes * np.sqrt(inv_evals)[:, None, None]  # (K, N, 3)
    cov_matrix = np.einsum("kia,kja->ij", weighted_modes, weighted_modes)
    diag = np.sqrt(np.maximum(np.diag(cov_matrix), 1e-15))
    dccm = cov_matrix / np.outer(diag, diag)
    dccm = np.clip(dccm, -1.0, 1.0)

    interchain_dccm = dccm[np.ix_(rec_mask, vac_mask)] if (np.any(rec_mask) and np.any(vac_mask)) else np.empty((0, 0))
    mean_inter_dccm = float(np.mean(interchain_dccm)) if interchain_dccm.size else 0.0
    mean_abs_inter_dccm = float(np.mean(np.abs(interchain_dccm))) if interchain_dccm.size else 0.0
    max_pos_inter_dccm = float(np.max(interchain_dccm)) if interchain_dccm.size else 0.0
    min_neg_inter_dccm = float(np.min(interchain_dccm)) if interchain_dccm.size else 0.0
    frac_pos_gt_025 = float(np.mean(interchain_dccm > 0.25)) if interchain_dccm.size else 0.0

    # Interface-pair DCCM from Step 2.6 if available
    res_lookup = {(r["chain_id"], r["resnum"]): r["idx"] for r in residues}
    iface_csv = run_dir / "tables" / "step2_6_interface_interactions.csv"
    iface_dccm_vals: List[float] = []
    if iface_csv.exists():
        try:
            with iface_csv.open("r", encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh):
                    rk = (str(row.get("receptor_chain", "")).strip(), int(row["receptor_resnum"]))
                    vk = (str(row.get("vaccine_chain", "")).strip(), int(row["vaccine_resnum"]))
                    if rk in res_lookup and vk in res_lookup:
                        iface_dccm_vals.append(float(dccm[res_lookup[rk], res_lookup[vk]]))
        except Exception:
            iface_dccm_vals = []

    mean_iface_dccm = round(float(np.mean(iface_dccm_vals)), 4) if iface_dccm_vals else None

    # (f) Elastic Network Contact Map stats
    role_i = roles[pairs[:, 0]]
    role_j = roles[pairs[:, 1]]
    interchain_spring_mask = role_i != role_j
    n_total_springs = int(len(pairs))
    n_interchain_springs = int(np.sum(interchain_spring_mask))
    n_intraprotein_springs = n_total_springs - n_interchain_springs
    max_possible_pairs = (n_res * (n_res - 1)) / 2.0
    spring_density_pct = round(100.0 * n_total_springs / max_possible_pairs, 3)

    return {
        "n_residues": n_res,
        "k_modes": k_modes,
        "n_components": n_components,
        "eigenvalues": evals,
        "variance_pct": var_pct,
        "cumulative_variance_pct": cumvar_pct,
        "deformability": deformability,
        "nma_bfactor": nma_bfactor,
        "nma_rmsf": nma_rmsf,
        "pdb_bfactors": pdb_bfactors,
        "scale_factor_c": float(scale_c),
        "dccm": dccm,
        "interchain_spring_mask": interchain_spring_mask,
        "summary": {
            "total_ca_residues": n_res,
            "receptor_ca_residues": int(np.sum(rec_mask)),
            "vaccine_ca_residues": int(np.sum(vac_mask)),
            "connected_components": n_components,
            "modes_computed": k_modes,
            "lowest_eigenvalue": round(float(evals[0]), 6),
            "mean_eigenvalue_top_n": round(float(np.mean(evals)), 6),
            "top5_cumulative_variance_pct": round(float(cumvar_pct[min(4, k_modes - 1)]), 2),
            "top10_cumulative_variance_pct": round(float(cumvar_pct[min(9, k_modes - 1)]), 2),
            "mean_deformability": round(float(np.mean(deformability)), 4),
            "max_deformability": round(float(np.max(deformability)), 4),
            "receptor_mean_deformability": round(float(np.mean(deformability[rec_mask])), 4) if np.any(rec_mask) else 0.0,
            "vaccine_mean_deformability": round(float(np.mean(deformability[vac_mask])), 4) if np.any(vac_mask) else 0.0,
            "mean_nma_rmsf_angstrom": round(float(np.mean(nma_rmsf)), 3),
            "max_nma_rmsf_angstrom": round(float(np.max(nma_rmsf)), 3),
            "receptor_mean_nma_rmsf_angstrom": round(float(np.mean(nma_rmsf[rec_mask])), 3) if np.any(rec_mask) else 0.0,
            "vaccine_mean_nma_rmsf_angstrom": round(float(np.mean(nma_rmsf[vac_mask])), 3) if np.any(vac_mask) else 0.0,
            "mean_nma_bfactor": round(float(np.mean(nma_bfactor)), 2),
            "bfactor_pearson_r": bfactor_pearson_primary,
            "receptor_bfactor_pearson_r": bfactor_pearson_rec,
            "vaccine_bfactor_pearson_r": bfactor_pearson_vac,
            "excluded_bfactor_chains": excluded_bfactor_chains,
            "mean_interchain_dccm": round(mean_inter_dccm, 4),
            "mean_abs_interchain_dccm": round(mean_abs_inter_dccm, 4),
            "max_positive_interchain_dccm": round(max_pos_inter_dccm, 4),
            "min_negative_interchain_dccm": round(min_neg_inter_dccm, 4),
            "frac_pos_corr_interchain_gt_0_25": round(frac_pos_gt_025, 4),
            "mean_interface_pair_dccm": mean_iface_dccm,
            "interface_pairs_mapped": len(iface_dccm_vals),
            "total_enm_springs": n_total_springs,
            "intraprotein_enm_springs": n_intraprotein_springs,
            "interchain_rec_lig_springs": n_interchain_springs,
            "spring_density_pct": spring_density_pct,
        },
    }


def _parse_numeric_tokens(path: Path) -> List[float]:
    """Extract numeric floats from a single/multi-column iMODS text file."""
    vals: List[float] = []
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.replace(",", " ").split()
        try:
            vals.append(float(parts[-1]))
        except ValueError:
            continue
    return vals


def ingest_imods_directory(imods_dir: Optional[str]) -> Optional[Dict[str, Any]]:
    """Optionally ingest external iMODS output artifacts if --imods-dir is supplied."""
    if not imods_dir:
        return None
    d = Path(imods_dir)
    if not d.exists() or not d.is_dir():
        return {"directory": str(d), "found": False, "files": []}

    found_files = sorted([p.name for p in d.iterdir() if p.is_file()])
    ingested: Dict[str, Any] = {
        "directory": str(d),
        "found": True,
        "files": found_files,
    }
    for p in d.iterdir():
        if not p.is_file() or p.suffix.lower() not in {".txt", ".dat", ".csv", ".tsv"}:
            continue
        lname = p.name.lower()
        nums = _parse_numeric_tokens(p)
        if not nums:
            continue
        if "eigen" in lname:
            ingested["imods_lowest_eigenvalue"] = round(nums[0], 6)
            ingested["imods_eigenvalue_count"] = len(nums)
        elif "deform" in lname:
            ingested["imods_mean_deformability"] = round(float(np.mean(nums)), 4)
            ingested["imods_max_deformability"] = round(float(np.max(nums)), 4)
        elif "bfact" in lname or "nma" in lname:
            ingested["imods_mean_bfactor"] = round(float(np.mean(nums)), 4)
        elif "var" in lname:
            ingested["imods_variance_count"] = len(nums)
    return ingested


def write_csv(path: Path, rows: List[Dict[str, Any]]) -> None:
    """Write a list of uniform dictionaries cleanly to CSV."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def generate_nma_6panel_figure(
    png_path: Path,
    svg_path: Path,
    residues: List[Dict[str, Any]],
    chain_spans: List[Tuple[str, str, int, int]],
    pairs: np.ndarray,
    nma: Dict[str, Any],
    construct_id: str,
    receptor_label: str,
    cutoff: float,
    nma_mode: str = "complex",
) -> None:
    """Render the 300 DPI 6-panel iMODS-style NMA stability figure (PNG + SVG)."""
    if plt is None:
        return

    png_path.parent.mkdir(parents=True, exist_ok=True)
    n_res = nma["n_residues"]
    x_res = np.arange(n_res)
    evals = nma["eigenvalues"]
    var_pct = nma["variance_pct"]
    cumvar_pct = nma["cumulative_variance_pct"]
    deform = nma["deformability"]
    nma_b = nma["nma_bfactor"]
    nma_rmsf = nma["nma_rmsf"]
    pdb_b = nma["pdb_bfactors"]
    dccm = nma["dccm"]
    inter_mask = nma["interchain_spring_mask"]
    summary = nma["summary"]

    role_colors = {"Receptor": "#EFF6FF", "Vaccine": "#FAF5FF"}
    chain_line_colors = {"A": "#2563EB", "C": "#0D9488", "B": "#9333EA"}

    fig, axes = plt.subplots(2, 3, figsize=(18.5, 11.2), constrained_layout=True)
    target_title = f"{receptor_label} + {construct_id}" if nma_mode == "complex" else f"{construct_id} (Monomer)"
    fig.suptitle(
        f"Step 2.6b Normal Mode Analysis [{nma_mode.upper()}] (ANM Elastic Network, cutoff={cutoff:.1f} A) - "
        f"{target_title} (N={n_res} CA)",
        fontsize=14,
        fontweight="bold",
        color="#0F172A",
    )

    def _shade_chains(ax: Any) -> None:
        for cid, role, s_idx, e_idx in chain_spans:
            bg = role_colors.get(role, "#F8FAFC")
            ax.axvspan(s_idx, e_idx + 1, color=bg, alpha=0.55, zorder=0)
            if s_idx > 0:
                ax.axvline(s_idx, color="#64748B", linestyle="--", linewidth=0.9, alpha=0.8, zorder=2)

    # Panel A: Per-Residue Deformability
    ax_a = axes[0, 0]
    _shade_chains(ax_a)
    for cid, role, s_idx, e_idx in chain_spans:
        col = chain_line_colors.get(cid, "#334155")
        ax_a.plot(
            x_res[s_idx : e_idx + 1],
            deform[s_idx : e_idx + 1],
            color=col,
            linewidth=1.1,
            label=f"Chain {cid} ({role})",
        )
    ax_a.set_title(
        f"A. Residue Deformability (Mean Rec={summary['receptor_mean_deformability']:.3f}, "
        f"Vac={summary['vaccine_mean_deformability']:.3f})",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    ax_a.set_xlabel("Residue Index (Complex CA)", fontsize=9.5)
    ax_a.set_ylabel("Normalized Deformability", fontsize=9.5)
    ax_a.set_xlim(0, n_res - 1)
    y_top_a = min(1.08, max(float(np.percentile(deform, 99.0)) * 3.0, 0.12))
    ax_a.set_ylim(0.0, y_top_a)
    ax_a.grid(axis="y", linestyle=":", alpha=0.45)
    ax_a.legend(loc="upper right", fontsize=8, frameon=True, framealpha=0.9)
    if y_top_a < 1.0:
        ax_a.text(
            0.02,
            0.91,
            f"Y-zoomed (max tip peak = {float(np.max(deform)):.2f})",
            transform=ax_a.transAxes,
            fontsize=7.8,
            color="#475569",
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", alpha=0.88),
        )

    # Panel B: NMA B-Factor & RMSF vs PDB B-Factor
    ax_b = axes[0, 1]
    _shade_chains(ax_b)
    ax_b.plot(x_res, nma_b, color="#2563EB", linewidth=1.15, label="NMA B-factor (scaled)")
    ax_b.plot(x_res, pdb_b, color="#F97316", linewidth=0.95, alpha=0.82, label="Receptor PDB B-factor")
    rec_r = summary["receptor_bfactor_pearson_r"]
    rec_r_txt = f"Rec r={rec_r:.3f}" if rec_r is not None else "Rec r=N/A"
    ax_b.set_title(
        f"B. NMA B-Factor vs PDB B-Factor ({rec_r_txt}; Mean RMSF={summary['mean_nma_rmsf_angstrom']:.2f} Å)",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    ax_b.set_xlabel("Residue Index (Complex CA)", fontsize=9.5)
    ax_b.set_ylabel("B-Factor (Å²)", fontsize=9.5)
    ax_b.set_xlim(0, n_res - 1)
    y_max_b = max(float(np.percentile(nma_b, 98.5)) * 1.25, float(np.max(pdb_b)) * 1.2, 20.0)
    ax_b.set_ylim(0.0, y_max_b)
    ax_b.grid(axis="y", linestyle=":", alpha=0.45)
    ax_b.legend(loc="upper right", fontsize=8, frameon=True, framealpha=0.9)
    clip_note = f" (peak {float(np.max(nma_b)):.0f} Å² clipped)" if float(np.max(nma_b)) > y_max_b else ""
    ax_b.text(
        0.02,
        0.91,
        f"Max RMSF: {float(np.max(nma_rmsf)):.2f} Å{clip_note}",
        transform=ax_b.transAxes,
        fontsize=7.8,
        color="#1E3A8A",
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CBD5E1", alpha=0.88),
    )

    # Panel C: Lowest Non-Trivial Eigenvalues
    ax_c = axes[0, 2]
    mode_nums = np.arange(1, len(evals) + 1)
    bar_colors = ["#DC2626" if idx == 0 else "#2563EB" for idx in range(len(evals))]
    ax_c.bar(mode_nums, evals, color=bar_colors, alpha=0.85, edgecolor="#1E293B", linewidth=0.5)
    ax_c.plot(mode_nums, evals, color="#0F172A", marker="o", markersize=3.5, linewidth=1.0)
    ax_c.set_title(
        f"C. Mode Eigenvalues (Mode 1 λ₁ = {evals[0]:.5f})",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    ax_c.set_xlabel("Non-Trivial Mode Index", fontsize=9.5)
    ax_c.set_ylabel("Eigenvalue (Relative Stiffness)", fontsize=9.5)
    ax_c.set_xticks(mode_nums[::2] if len(mode_nums) > 10 else mode_nums)
    ax_c.grid(axis="y", linestyle=":", alpha=0.45)
    ax_c.annotate(
        f"λ₁={evals[0]:.4f}",
        xy=(1, evals[0]),
        xytext=(max(2.5, len(evals) * 0.16), evals[0] + (float(np.max(evals)) - float(evals[0])) * 0.12),
        fontsize=8.2,
        fontweight="bold",
        color="#B91C1C",
        arrowprops=dict(arrowstyle="->", color="#B91C1C", lw=1.0),
    )

    # Panel D: Mode Variance & Cumulative Variance
    ax_d = axes[1, 0]
    ax_d.bar(mode_nums, var_pct, color="#7C3AED", alpha=0.78, label="Individual Variance (%)")
    ax_d.set_title(
        f"D. Mode Variance (Top-5: {summary['top5_cumulative_variance_pct']:.1f}% | "
        f"Top-10: {summary['top10_cumulative_variance_pct']:.1f}%)",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    ax_d.set_xlabel("Non-Trivial Mode Index", fontsize=9.5)
    ax_d.set_ylabel("Individual Variance (%)", fontsize=9.5, color="#5B21B6")
    ax_d.set_xticks(mode_nums[::2] if len(mode_nums) > 10 else mode_nums)
    ax_d.grid(axis="y", linestyle=":", alpha=0.45)

    ax_d2 = ax_d.twinx()
    ax_d2.plot(
        mode_nums,
        cumvar_pct,
        color="#0D9488",
        marker="s",
        markersize=3.3,
        linewidth=1.6,
        label="Cumulative (%)",
    )
    ax_d2.set_ylabel("Cumulative Variance (%)", fontsize=9.5, color="#0F766E")
    ax_d2.set_ylim(0.0, 106.0)
    lines_1, labels_1 = ax_d.get_legend_handles_labels()
    lines_2, labels_2 = ax_d2.get_legend_handles_labels()
    ax_d.legend(lines_1 + lines_2, labels_1 + labels_2, loc="center right", fontsize=8, frameon=True)

    # Panel E: DCCM Covariance Heatmap
    ax_e = axes[1, 1]
    im = ax_e.imshow(
        dccm,
        cmap="RdBu_r",
        vmin=-1.0,
        vmax=1.0,
        origin="lower",
        aspect="auto",
        interpolation="nearest",
    )
    cbar = fig.colorbar(im, ax=ax_e, fraction=0.046, pad=0.03)
    cbar.set_label("DCCM (-1 to +1)", fontsize=8.5)
    for cid, role, s_idx, e_idx in chain_spans:
        if s_idx > 0:
            ax_e.axvline(s_idx, color="#0F172A", linestyle="--", linewidth=0.9)
            ax_e.axhline(s_idx, color="#0F172A", linestyle="--", linewidth=0.9)
    mids = [(s + e) / 2.0 for _, _, s, e in chain_spans]
    lbls = [f"{cid} ({role[:3]})" for cid, role, _, _ in chain_spans]
    ax_e.set_xticks(mids)
    ax_e.set_xticklabels(lbls, fontsize=8.5)
    ax_e.set_yticks(mids)
    ax_e.set_yticklabels(lbls, fontsize=8.5)
    ax_e.set_title(
        f"E. DCCM Covariance Map (Inter-Chain Mean={summary['mean_interchain_dccm']:+.3f})",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    ax_e.set_xlabel("Residue Index by Chain", fontsize=9.5)
    ax_e.set_ylabel("Residue Index by Chain", fontsize=9.5)

    # Panel F: Elastic Network Contact Map
    ax_f = axes[1, 2]
    intra_p = pairs[~inter_mask]
    inter_p = pairs[inter_mask]
    if len(intra_p) > 0:
        ax_f.scatter(
            intra_p[:, 0],
            intra_p[:, 1],
            s=1.1,
            c="#64748B",
            alpha=0.35,
            edgecolors="none",
            rasterized=True,
            label=f"Intra-role ({len(intra_p)})",
        )
        ax_f.scatter(
            intra_p[:, 1],
            intra_p[:, 0],
            s=1.1,
            c="#64748B",
            alpha=0.35,
            edgecolors="none",
            rasterized=True,
        )
    if len(inter_p) > 0:
        ax_f.scatter(
            inter_p[:, 0],
            inter_p[:, 1],
            s=4.5,
            c="#DC2626",
            alpha=0.85,
            edgecolors="none",
            rasterized=True,
            label=f"Rec-Vac Springs ({len(inter_p)})",
        )
        ax_f.scatter(
            inter_p[:, 1],
            inter_p[:, 0],
            s=4.5,
            c="#DC2626",
            alpha=0.85,
            edgecolors="none",
            rasterized=True,
        )
    for cid, role, s_idx, e_idx in chain_spans:
        if s_idx > 0:
            ax_f.axvline(s_idx, color="#0F172A", linestyle="--", linewidth=0.9)
            ax_f.axhline(s_idx, color="#0F172A", linestyle="--", linewidth=0.9)
    ax_f.set_xlim(0, n_res - 1)
    ax_f.set_ylim(0, n_res - 1)
    ax_f.set_xticks(mids)
    ax_f.set_xticklabels(lbls, fontsize=8.5)
    ax_f.set_yticks(mids)
    ax_f.set_yticklabels(lbls, fontsize=8.5)
    ax_f.set_title(
        f"F. Elastic Network Map (Total={summary['total_enm_springs']:,}, Inter={summary['interchain_rec_lig_springs']:,})",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
    )
    ax_f.set_xlabel("Residue Index by Chain", fontsize=9.5)
    ax_f.set_ylabel("Residue Index by Chain", fontsize=9.5)
    ax_f.legend(loc="upper left", fontsize=8, frameon=True, framealpha=0.92, markerscale=2.5)

    fig.savefig(png_path, dpi=300)
    fig.savefig(svg_path)
    plt.close(fig)


def _md_cell(source: str) -> Dict[str, Any]:
    """Construct a clean nbformat v4 Markdown cell."""
    return {
        "cell_type": "markdown",
        "metadata": {},
        "source": [line + "\n" for line in source.strip().splitlines()],
    }


def _code_cell(source: str) -> Dict[str, Any]:
    """Construct a clean nbformat v4 Code cell."""
    return {
        "cell_type": "code",
        "execution_count": None,
        "metadata": {},
        "outputs": [],
        "source": [line + "\n" for line in source.strip().splitlines()],
    }


def write_openmm_colab_notebook(
    notebook_path: Path,
    construct_id: str,
    receptor_label: str,
    receptor_chains: Set[str],
    vaccine_chains: Set[str],
) -> None:
    """Export a ready-to-run Google Colab T4 GPU OpenMM MD simulation notebook."""
    notebook_path.parent.mkdir(parents=True, exist_ok=True)
    rec_list = sorted(receptor_chains)
    vac_list = sorted(vaccine_chains)

    cells = [
        _md_cell(
            f"""# Step 2.6b Optional Explicit-Solvent All-Atom MD — {receptor_label} + {construct_id}

This self-contained Google Colab (**T4 / L4 GPU**) notebook runs explicit-solvent all-atom Molecular Dynamics with **OpenMM + Amber14/TIP3P**, performing:
1. PDB cleaning & protonation at pH 7.4 via `PDBFixer`
2. Solvation in a `1.0 nm` TIP3P water box with `0.15 M NaCl`
3. Energy minimization, `100 ps` NVT equilibration (`300 K`), `100 ps` NPT equilibration (`1 bar`), and configurable **`10–50 ns` production MD**
4. `mdtraj` trajectory analysis: **Backbone RMSD**, **Per-Residue RMSF**, **Radius of Gyration (`Rg`)**, and **Baker–Hubbard Intermolecular H-Bond Occupancy**"""
        ),
        _code_cell(
            """#@title 1. Check Colab GPU & Install OpenMM / PDBFixer / MDTraj
!nvidia-smi
!pip install -q condacolab
import condacolab
condacolab.install_from_url("https://repo.anaconda.com/miniconda/Miniconda3-py310_24.1.2-0-Linux-x86_64.sh")"""
        ),
        _code_cell(
            """#@title 2. Install OpenMM, PDBFixer, and MDTraj via conda-forge
!conda install -y -c conda-forge openmm pdbfixer mdtraj pandas matplotlib -q
import openmm, pdbfixer, mdtraj
print("OpenMM:", openmm.__version__, "| Platforms:", [openmm.Platform.getPlatform(i).getName() for i in range(openmm.Platform.getNumPlatforms())])"""
        ),
        _code_cell(
            """#@title 3. Upload `step2_6_docked_complex.pdb`
from google.colab import files
uploaded = files.upload()
INPUT_PDB = list(uploaded.keys())[0]
print("Loaded docked complex:", INPUT_PDB)"""
        ),
        _code_cell(
            f"""#@title 4. Configure Simulation Parameters (10-50 ns Production MD)
SIMULATION_NS = 10.0  #@param {{type:"slider", min:10.0, max:50.0, step:5.0}}
TIMESTEP_FS = 2.0
TEMPERATURE_K = 300.0
IONIC_STRENGTH_M = 0.15
PADDING_NM = 1.0
RECEPTOR_CHAINS = {rec_list!r}
VACCINE_CHAINS = {vac_list!r}
print(f"Configured {{SIMULATION_NS}} ns production MD at {{TEMPERATURE_K}} K, {{IONIC_STRENGTH_M}} M NaCl")"""
        ),
        _code_cell(
            """#@title 5. PDBFixer Repair, Amber14/TIP3P Solvation & Minimization
from pdbfixer import PDBFixer
from openmm import app, unit, LangevinMiddleIntegrator, MonteCarloBarostat, Platform

fixer = PDBFixer(filename=INPUT_PDB)
fixer.findMissingResidues()
fixer.findNonstandardResidues()
fixer.replaceNonstandardResidues()
fixer.removeHeterogens(keepWater=False)
fixer.findMissingAtoms()
fixer.addMissingAtoms()
fixer.addMissingHydrogens(7.4)

forcefield = app.ForceField("amber14-all.xml", "amber14/tip3pfb.xml")
modeller = app.Modeller(fixer.topology, fixer.positions)
modeller.addSolvent(
    forcefield,
    model="tip3p",
    padding=PADDING_NM * unit.nanometers,
    ionicStrength=IONIC_STRENGTH_M * unit.molar,
)

system = forcefield.createSystem(
    modeller.topology,
    nonbondedMethod=app.PME,
    nonbondedCutoff=1.0 * unit.nanometers,
    constraints=app.HBonds,
    hydrogenMass=1.5 * unit.amu,
)
integrator = LangevinMiddleIntegrator(
    TEMPERATURE_K * unit.kelvin, 1.0 / unit.picosecond, TIMESTEP_FS * unit.femtoseconds
)
platform = Platform.getPlatformByName("CUDA")
simulation = app.Simulation(modeller.topology, system, integrator, platform)
simulation.context.setPositions(modeller.positions)

print("Minimizing energy...")
simulation.minimizeEnergy(maxIterations=2000)
with open("solvated_minimized.pdb", "w") as fh:
    app.PDBFile.writeFile(simulation.topology, simulation.context.getState(getPositions=True).getPositions(), fh)
print("Saved solvated_minimized.pdb with", simulation.topology.getNumAtoms(), "atoms.")"""
        ),
        _code_cell(
            """#@title 6. Equilibration (100 ps NVT + 100 ps NPT) & Production MD
simulation.context.setVelocitiesToTemperature(TEMPERATURE_K * unit.kelvin)
print("Running 100 ps NVT equilibration...")
simulation.step(50000)

system.addForce(MonteCarloBarostat(1.0 * unit.bar, TEMPERATURE_K * unit.kelvin))
simulation.context.reinitialize(preserveState=True)
print("Running 100 ps NPT equilibration...")
simulation.step(50000)

n_prod_steps = int((SIMULATION_NS * 1e6) / TIMESTEP_FS)
report_interval = max(5000, n_prod_steps // 1000)
simulation.reporters.append(app.DCDReporter("trajectory.dcd", report_interval))
simulation.reporters.append(
    app.StateDataReporter("md_log.csv", report_interval, step=True, time=True, potentialEnergy=True, temperature=True, speed=True)
)
print(f"Running {SIMULATION_NS} ns production MD ({n_prod_steps:,} steps)...")
simulation.step(n_prod_steps)
print("Production MD completed.")"""
        ),
        _code_cell(
            """#@title 7. MDTraj Post-Processing (RMSD, RMSF, Rg, H-Bond Occupancy)
import numpy as np
import pandas as pd
import mdtraj as md
import matplotlib.pyplot as plt

traj = md.load("trajectory.dcd", top="solvated_minimized.pdb")
prot = traj.atom_slice(traj.topology.select("protein"))
prot.superpose(prot, 0)

ca_idx = prot.topology.select("name CA")
bb_idx = prot.topology.select("backbone")
rmsd_nm = md.rmsd(prot, prot, 0, atom_indices=bb_idx)
rmsf_nm = md.rmsf(prot, prot, 0, atom_indices=ca_idx)
rg_nm = md.compute_rg(prot)

# Intermolecular Baker-Hubbard H-bond occupancy
hbonds = md.baker_hubbard(prot, freq=0.1, periodic=False)
chain_of_atom = {a.index: a.residue.chain.chain_id for a in prot.topology.atoms}
inter_hb_rows = []
for d, h, a in hbonds:
    cd, ca = chain_of_atom.get(d, ""), chain_of_atom.get(a, "")
    if (cd in RECEPTOR_CHAINS and ca in VACCINE_CHAINS) or (cd in VACCINE_CHAINS and ca in RECEPTOR_CHAINS):
        occ = float(np.mean(md.compute_distances(prot, [[d, a]])[:, 0] < 0.35))
        inter_hb_rows.append({
            "donor": str(prot.topology.atom(d)),
            "acceptor": str(prot.topology.atom(a)),
            "occupancy_fraction": round(occ, 4),
        })

time_ns = np.linspace(0.0, SIMULATION_NS, len(rmsd_nm))
pd.DataFrame({"time_ns": time_ns, "backbone_rmsd_angstrom": rmsd_nm * 10.0, "rg_angstrom": rg_nm * 10.0}).to_csv("md_trajectory_metrics.csv", index=False)
pd.DataFrame({"ca_index": np.arange(len(rmsf_nm)), "rmsf_angstrom": rmsf_nm * 10.0}).to_csv("md_residue_rmsf.csv", index=False)
pd.DataFrame(inter_hb_rows).to_csv("md_interchain_hbonds.csv", index=False)

fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
axes[0, 0].plot(time_ns, rmsd_nm * 10.0, color="#2563EB")
axes[0, 0].set_title("Backbone RMSD (Å)"); axes[0, 0].set_xlabel("Time (ns)"); axes[0, 0].set_ylabel("RMSD (Å)")
axes[0, 1].plot(np.arange(len(rmsf_nm)), rmsf_nm * 10.0, color="#9333EA")
axes[0, 1].set_title("Per-Residue CA RMSF (Å)"); axes[0, 1].set_xlabel("CA Index"); axes[0, 1].set_ylabel("RMSF (Å)")
axes[1, 0].plot(time_ns, rg_nm * 10.0, color="#0D9488")
axes[1, 0].set_title("Radius of Gyration Rg (Å)"); axes[1, 0].set_xlabel("Time (ns)"); axes[1, 0].set_ylabel("Rg (Å)")
axes[1, 1].bar(range(len(inter_hb_rows[:12])), [r["occupancy_fraction"] for r in inter_hb_rows[:12]], color="#DC2626")
axes[1, 1].set_title("Top Interchain H-Bond Occupancies"); axes[1, 1].set_ylabel("Occupancy")
fig.savefig("step2_6b_openmm_md_summary.png", dpi=300)
plt.show()
print(f"Saved MD CSVs & summary figure. Intermolecular H-bonds (>10% freq): {len(inter_hb_rows)}")"""
        ),
    ]

    nb = {
        "nbformat": 4,
        "nbformat_minor": 5,
        "metadata": {
            "kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
            "language_info": {"name": "python", "version": "3.10.0"},
            "colab": {"name": "step2_6b_openmm_colab.ipynb", "provenance": [], "gpuType": "T4"},
            "accelerator": "GPU",
        },
        "cells": cells,
    }
    notebook_path.write_text(json.dumps(nb, indent=2), encoding="utf-8")


def main(argv: Optional[Sequence[str]] = None) -> int:
    """Execute Step 2.6b ANM NMA dynamics analysis and artifact generation."""
    start_time = time.perf_counter()
    args = parse_args(argv)
    run_dir = Path(args.run_dir)
    nma_mode = args.mode
    ctx = load_step26_context(run_dir)

    # Programmatic Step 2.5 fold hard gate (applies to both complex and monomer modes)
    step25_metrics_path = run_dir / "metrics" / "step2_5_metrics.json"
    fold_warnings: List[str] = []
    if step25_metrics_path.exists():
        m25 = json.loads(step25_metrics_path.read_text(encoding="utf-8"))
        fold_status = m25.get("fold_status")
        r_stats = m25.get("ramachandran_stats") or {}
        mean_plddt = r_stats.get("mean_plddt")
        ptm_val = m25.get("ptm")
        dis_frac = m25.get("disordered_fraction")

        if fold_status == "FAIL_LOW_CONFIDENCE_FOLD":
            print(
                f"[Step 2.6b] HARD GATE BLOCK ({nma_mode} mode): fold_status='FAIL_LOW_CONFIDENCE_FOLD' in "
                f"{step25_metrics_path}. Both complex and monomer NMA are blocked.",
                file=sys.stderr,
                flush=True,
            )
            return 2

        borderline_fail = (
            (mean_plddt is not None and float(mean_plddt) < 60.0)
            or (ptm_val is not None and float(ptm_val) < 0.40)
            or (dis_frac is not None and float(dis_frac) > 0.50)
        )
        if borderline_fail and not (fold_status == "CONDITIONAL_REFINABLE" and args.allow_conditional_fold):
            print(
                f"[Step 2.6b] FOLD GATE BLOCK ({nma_mode} mode): Step 2.5 fold metrics below NMA threshold "
                f"(fold_status={fold_status}, mean_plddt={mean_plddt}, ptm={ptm_val}, disordered_fraction={dis_frac}).",
                file=sys.stderr,
                flush=True,
            )
            return 2

        if fold_status == "CONDITIONAL_REFINABLE":
            fold_warnings.append(
                f"CONDITIONAL_FOLD_WARNING: Running {nma_mode} NMA on fold_status=CONDITIONAL_REFINABLE."
            )

    if args.complex_pdb:
        complex_path = Path(args.complex_pdb)
    elif nma_mode == "monomer":
        refined = run_dir / "structures" / "step2_5b_refined_vaccine.pdb"
        final_vac = run_dir / "structures" / "step2_5_final_vaccine.pdb"
        complex_path = refined if refined.exists() else final_vac
    else:
        complex_path = run_dir / "structures" / "step2_6_docked_complex.pdb"

    try:
        identity_details = verify_nma_input_identity(run_dir, complex_path, ctx, nma_mode)
    except ValueError as exc:
        print(f"[Step 2.6b] {exc}", file=sys.stderr, flush=True)
        write_stage2_failure_metrics(
            run_dir,
            "step2_6b",
            str(exc),
            start_time=start_time,
            extra={
                "status": "FAIL_IDENTITY_MISMATCH",
                "qc_status": "FAIL",
                "nma_mode": nma_mode,
                "identity_verified": False,
                "input_complex_pdb": str(complex_path),
            },
        )
        return 2
    if not ctx.get("construct_id"):
        ctx["construct_id"] = "MESV_Construct"

    residues, chain_spans = extract_ca_residues(complex_path, ctx["receptor_chains"], ctx["vaccine_chains"])
    bfactor_source = enrich_receptor_pdb_bfactors(run_dir, residues)
    chain_breaks_count, chain_break_details = detect_chain_breaks(residues, max_ca_dist=4.2)
    coords = np.vstack([r["coord"] for r in residues])

    hessian, pairs, n_components = build_anm_hessian(coords, float(args.cutoff))
    try:
        nma = compute_nma_metrics(residues, pairs, hessian, int(args.n_modes), n_components, run_dir)
    except RuntimeError as exc:
        # Extra crash fix: a disconnected/degenerate complex (e.g. synthetic
        # linear ligand) has no positive ANM modes; report FAIL cleanly
        # instead of NaN metrics or a traceback.
        print(f"[Step 2.6b] FAIL_NMA_NO_POSITIVE_MODES: {exc}", file=sys.stderr, flush=True)
        write_stage2_failure_metrics(
            run_dir,
            "step2_6b",
            str(exc),
            start_time=start_time,
            extra={
                "status": "FAIL_NMA_NO_POSITIVE_MODES",
                "qc_status": "FAIL",
                "nma_mode": nma_mode,
                "identity_verified": True,
                "identity_verification": identity_details,
                "n_components": int(n_components),
                "input_complex_pdb": str(complex_path),
            },
        )
        return 2
    imods_ingested = ingest_imods_directory(args.imods_dir)

    summary = nma["summary"]
    summary["chain_breaks_count"] = chain_breaks_count
    warnings_list: List[str] = list(fold_warnings)
    if n_components > 1:
        warnings_list.append(
            f"ANM elastic network split into {n_components} connected components at cutoff {args.cutoff:.1f} A."
        )
    # BIO-V2-31: Chain-break & excessive RMSF warnings
    if chain_breaks_count > 0:
        preview = "; ".join(chain_break_details[:5])
        warnings_list.append(
            f"CHAIN_BREAK_DETECTED: Found {chain_breaks_count} sequential residue-number gap or CA-CA > 4.2 A chain break(s) "
            f"({preview}); repair missing loops/breaks before MD."
        )
    if float(summary["max_nma_rmsf_angstrom"]) > 10.0:
        warnings_list.append(
            f"EXCESSIVE_NMA_RMSF: max_nma_rmsf_angstrom={summary['max_nma_rmsf_angstrom']:.2f} A (> 10.0 A); "
            "indicates weakly constrained termini/loops or chain-break artifact."
        )
    # BIO-V2-32: Propagate unresolved steric-clash or ligand-truncation warnings from Step 2.6
    if nma_mode == "complex":
        if ctx.get("step26_heavy_clashes", 0) > 0 or ctx.get("step26_ca_clashes", 0) > 0:
            warnings_list.append(
                f"PROPAGATED_STEP2_6_STERIC_CLASHES: Upstream Step 2.6 reported "
                f"{ctx['step26_heavy_clashes']} heavy-atom and {ctx['step26_ca_clashes']} CA-CA steric clash(es); "
                "run OpenMM energy minimization before interpreting dynamics or binding stability."
            )
        if ctx.get("step26_missing_vac_aa", 0) > 0 or ctx.get("step26_missing_vac_pct", 0.0) > 0.0:
            warnings_list.append(
                f"PROPAGATED_STEP2_6_LIGAND_TRUNCATION: Upstream Step 2.6 reported "
                f"{ctx['step26_missing_vac_aa']} missing vaccine residue(s) ({ctx['step26_missing_vac_pct']}%); "
                "verify full-length docked complex and run OpenMM energy minimization."
            )
    if summary["mean_interchain_dccm"] < 0.0:
        warnings_list.append(
            f"Net mean receptor-vaccine DCCM is negative ({summary['mean_interchain_dccm']:+.4f}), "
            "indicating domain hinge / anti-correlated breathing motions across the complex interface."
        )
    if summary["vaccine_mean_deformability"] > 0.35:
        warnings_list.append(
            f"Elevated vaccine chain mean deformability ({summary['vaccine_mean_deformability']:.4f}); "
            "flexible loop/linker segments contribute substantially to low-frequency motion."
        )
    if imods_ingested and not imods_ingested.get("found", False):
        warnings_list.append(f"Requested --imods-dir does not exist: {args.imods_dir}")

    # Output paths
    tables_dir = run_dir / "tables"
    figs_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    dynamics_dir = run_dir / "dynamics"

    nma_summary_csv = tables_dir / "step2_6b_nma_summary.csv"
    fluct_csv = tables_dir / "step2_6b_residue_fluctuations.csv"
    fig_png = figs_dir / "step2_6b_nma_stability.png"
    fig_svg = figs_dir / "step2_6b_nma_stability.svg"
    colab_nb = dynamics_dir / "step2_6b_openmm_colab.ipynb"
    metrics_json_path = metrics_dir / "step2_6b_metrics.json"
    summary_md_path = metrics_dir / "step2_6b_summary.md"

    # Per-residue fluctuations CSV
    res_rows: List[Dict[str, Any]] = []
    for idx, r in enumerate(residues):
        res_rows.append(
            {
                "complex_ca_index": idx,
                "nma_mode": nma_mode,
                "chain_id": r["chain_id"],
                "role": r["role"],
                "residue_name": r["resname"],
                "aa1": r["aa1"],
                "residue_number": r["resnum"],
                "deformability": round(float(nma["deformability"][idx]), 6),
                "nma_rmsf_angstrom": round(float(nma["nma_rmsf"][idx]), 4),
                "nma_bfactor": round(float(nma["nma_bfactor"][idx]), 3),
                "pdb_bfactor": round(float(r["pdb_bfactor"]), 3),
            }
        )
    write_csv(fluct_csv, res_rows)

    mode_str = "imods_ingested_plus_local_anm" if (imods_ingested and imods_ingested.get("found")) else "local_anm_nma"
    write_csv(
        nma_summary_csv,
        [
            {
                "construct_id": ctx["construct_id"],
                "adjuvant_name": ctx["adjuvant_name"],
                "receptor": ctx["receptor"] if nma_mode == "complex" else "Monomer (No Receptor)",
                "nma_mode": nma_mode,
                "analysis_mode": mode_str,
                "cutoff_angstrom": float(args.cutoff),
                **summary,
            }
        ],
    )

    generate_nma_6panel_figure(
        fig_png,
        fig_svg,
        residues,
        chain_spans,
        pairs,
        nma,
        ctx["construct_id"],
        ctx["receptor"],
        float(args.cutoff),
        nma_mode=nma_mode,
    )

    if args.export_openmm_colab:
        write_openmm_colab_notebook(
            colab_nb,
            ctx["construct_id"],
            ctx["receptor"],
            ctx["receptor_chains"],
            ctx["vaccine_chains"],
        )

    fig_caption = (
        f"Step 2.6b Anisotropic Network Model (ANM, CA cutoff = {args.cutoff:.1f} Å, "
        f"{nma['k_modes']} non-trivial modes) stability characterization of the docked {ctx['receptor']} + "
        f"{ctx['construct_id']} complex (N = {nma['n_residues']} CA residues). "
        f"(A) Per-residue deformability index highlighting hinge and flexible linker peaks "
        f"(Receptor mean = {summary['receptor_mean_deformability']:.3f}, Vaccine mean = {summary['vaccine_mean_deformability']:.3f}). "
        f"(B) Calibrated NMA B-factor (mean RMSF = {summary['mean_nma_rmsf_angstrom']:.2f} Å) compared against input PDB B-factors "
        f"(receptor Pearson r = {summary['receptor_bfactor_pearson_r']}). "
        f"(C) Lowest non-trivial eigenvalue spectrum (Mode 1 λ₁ = {summary['lowest_eigenvalue']:.6f}). "
        f"(D) Individual and cumulative mode variance (Top-5 = {summary['top5_cumulative_variance_pct']:.1f}%, "
        f"Top-10 = {summary['top10_cumulative_variance_pct']:.1f}%). "
        f"(E) Dynamic Cross-Correlation Matrix (DCCM; mean inter-chain coupling = {summary['mean_interchain_dccm']:+.4f}). "
        f"(F) Elastic network contact map showing {summary['total_enm_springs']} CA-CA springs "
        f"({summary['interchain_rec_lig_springs']} intermolecular receptor-vaccine springs highlighted in red)."
    )

    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}
    captions[fig_png.name] = fig_caption
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    mode_table = [
        {
            "mode_index": int(i + 1),
            "eigenvalue": round(float(nma["eigenvalues"][i]), 6),
            "variance_pct": round(float(nma["variance_pct"][i]), 3),
            "cumulative_variance_pct": round(float(nma["cumulative_variance_pct"][i]), 3),
        }
        for i in range(nma["k_modes"])
    ]

    elapsed_sec = round(time.perf_counter() - start_time, 3)
    # BIO-V2-31: Downgrade qc_status to WARN if chain_breaks > 0 or max_rmsf > 10.0 A
    has_chain_or_rmsf_issue = (chain_breaks_count > 0) or (float(summary["max_nma_rmsf_angstrom"]) > 10.0)
    if nma_mode == "monomer":
        qc_status = "PASS" if (n_components == 1 and not has_chain_or_rmsf_issue) else "WARN"
    else:
        qc_status = (
            "PASS"
            if (n_components == 1 and summary["interchain_rec_lig_springs"] > 0 and not has_chain_or_rmsf_issue)
            else "WARN"
        )

    outputs_dict: Dict[str, Any] = {
        "tables": [str(nma_summary_csv), str(fluct_csv)],
        "figures": [str(fig_png)],
        "figure_captions": {fig_png.name: fig_caption},
        "nma_summary_csv": str(nma_summary_csv),
        "residue_fluctuations_csv": str(fluct_csv),
        "summary_figure": str(fig_png),
        "summary_figure_svg": str(fig_svg),
        "summary_markdown": str(summary_md_path),
    }
    if args.export_openmm_colab:
        outputs_dict["openmm_colab_notebook"] = str(colab_nb)

    metrics_payload: Dict[str, Any] = {
        "step": "2.6b_nma_dynamics",
        "step_name": f"{ctx['receptor']}-Vaccine Normal Mode Analysis & Dynamics Stability ({nma_mode} mode)",
        "status": qc_status,
        "qc_status": qc_status,
        "identity_verification": identity_details,
        "nma_mode": nma_mode,
        "construct_id": ctx["construct_id"],
        "adjuvant_name": ctx["adjuvant_name"],
        "receptor": ctx["receptor"] if nma_mode == "complex" else "Monomer (No Receptor)",
        "input_complex_pdb": str(complex_path),
        "parameters": {
            "nma_mode": nma_mode,
            "analysis_mode": mode_str,
            "anm_cutoff_angstrom": float(args.cutoff),
            "n_modes_requested": int(args.n_modes),
            "n_modes_computed": int(nma["k_modes"]),
            "bfactor_scale_factor": round(nma["scale_factor_c"], 4),
            "pdb_bfactor_source": bfactor_source,
            "export_openmm_colab": bool(args.export_openmm_colab),
            "runtime_seconds": elapsed_sec,
        },
        "nma_stats": summary,
        "chain_break_details": chain_break_details,
        "mode_spectrum": mode_table,
        "chain_spans": [
            {"chain_id": cid, "role": role, "start_idx": s, "end_idx": e, "ca_count": e - s + 1}
            for cid, role, s, e in chain_spans
        ],
        "outputs": outputs_dict,
        "warnings": warnings_list,
    }
    if imods_ingested is not None:
        metrics_payload["imods_ingested"] = imods_ingested

    # ENG-V2-23: Standardize runtime under top-level elapsed_seconds + execution_telemetry (keep runtime_seconds as alias)
    attach_stage2_telemetry(
        metrics_payload,
        start_time=start_time,
        step_id="step2_6b",
        run_dir=run_dir,
        summary=f"{nma_mode} NMA: qc={qc_status}, N={nma['n_residues']} CA, rec_r={summary['receptor_bfactor_pearson_r']}, breaks={chain_breaks_count}",
        input_files=[complex_path],
    )
    metrics_payload["parameters"]["runtime_seconds"] = metrics_payload["elapsed_seconds"]

    metrics_dir.mkdir(parents=True, exist_ok=True)
    metrics_json_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")

    # 3-section manuscript summary
    warn_md = (
        "\n".join(f"- **Warning:** {w}" for w in warnings_list)
        if warnings_list
        else "- No elastic-network connectivity or dynamics stability warnings triggered."
    )
    iface_dccm_txt = (
        f"{summary['mean_interface_pair_dccm']:+.4f} across {summary['interface_pairs_mapped']} mapped Step 2.6 contact pairs"
        if summary["mean_interface_pair_dccm"] is not None
        else "Not evaluated (no Step 2.6 interface CSV matched)"
    )
    nb_note = (
        f"- Optional Google Colab T4 GPU OpenMM MD Notebook: `dynamics/{colab_nb.name}` (10–50 ns explicit-solvent Amber14/TIP3P protocol)."
        if args.export_openmm_colab
        else "- OpenMM Colab notebook export disabled (`--no-export-openmm-colab`)."
    )

    md_text = f"""# Step 2.6b: {ctx['receptor']}-Vaccine Normal Mode Analysis & Dynamics Stability ({nma_mode} mode)

## 1. Scientific Rationale & Method

- **NMA Mode:** `{nma_mode}` (`--mode {nma_mode}`).
- **Model & Complex:** Pure-Python Anisotropic Network Model (ANM) Normal Mode Analysis executed on the `{nma['n_residues']}`-CA structure (`{complex_path.name}`) representing **{ctx['receptor'] if nma_mode == 'complex' else 'Monomer'}** + **{ctx['construct_id']}** (`{ctx['adjuvant_name']}`) at a `CA-CA` elastic-network cutoff of `{args.cutoff:.1f} A`.
- **Mode Extraction:** Exact symmetric `3N × 3N` (`{3 * nma['n_residues']} × {3 * nma['n_residues']}`) Hessian eigendecomposition via `scipy.linalg.eigh`, removing rigid-body zero modes (`λ <= 1e-6`) and evaluating the lowest **`{nma['k_modes']}`** non-trivial collective vibrational modes in `{elapsed_sec:.2f} s` without GPU hardware.
- **Metrics Computed:** Per-residue deformability, crystallographic-calibrated NMA B-factors and RMSF, eigenvalue stiffness spectrum, individual/cumulative mode variance, Dynamic Cross-Correlation Matrix (`DCCM`), and ENM spring contact topology.

## 2. Key Deterministic Findings

| Stability Metric | Deterministic Value | Interpretation / Scope |
| :--- | :---: | :--- |
| **Lowest Non-Trivial Eigenvalue (`λ₁`)** | `{summary['lowest_eigenvalue']}` | Collective complex stiffness across Mode 1 |
| **Top-5 / Top-10 Mode Variance** | `{summary['top5_cumulative_variance_pct']}%` / `{summary['top10_cumulative_variance_pct']}%` | Fraction of total vibrational variance captured by low-frequency modes |
| **Mean Deformability (Rec / Vac)** | `{summary['receptor_mean_deformability']}` / `{summary['vaccine_mean_deformability']}` | Relative local hinge mobility (`0–1` normalized) |
| **Mean NMA RMSF (Rec / Vac)** | `{summary['receptor_mean_nma_rmsf_angstrom']} Å` / `{summary['vaccine_mean_nma_rmsf_angstrom']} Å` | Complex mean RMSF = `{summary['mean_nma_rmsf_angstrom']} Å` (max `{summary['max_nma_rmsf_angstrom']} Å`) |
| **Receptor B-Factor Pearson `r`** | `{summary['receptor_bfactor_pearson_r']}` | Agreement between predicted NMA B-factor and 4G8A crystallographic B-factors |
| **Mean Inter-Chain DCCM** | `{summary['mean_interchain_dccm']:+.4f}` | Range `[ {summary['min_negative_interchain_dccm']:+.4f}, {summary['max_positive_interchain_dccm']:+.4f} ]`; |DCCM| mean `{summary['mean_abs_interchain_dccm']:.4f}` |
| **Interface-Pair Mean DCCM** | `{iface_dccm_txt}` | Dynamic coupling across docked contact pairs |
| **ENM Springs (Total / Inter-Chain)** | `{summary['total_enm_springs']}` / `{summary['interchain_rec_lig_springs']}` | Connected components = `{n_components}`; spring density = `{summary['spring_density_pct']}%` |

## 3. QC Assessment & Transparency Notes

- **Status:** `{qc_status}` (`qc_status`: `{qc_status}` | Analysis mode: `{mode_str}`).
- **PDB B-Factor Column Note:** On receptor chains (`4G8A`), the PDB B-factor column stores crystallographic thermal factors (used for scale calibration and `receptor_bfactor_pearson_r`); on the AlphaFold 3 vaccine chain, the B-factor column stores per-residue `pLDDT` confidence rather than experimental thermal B-factors.
{nb_note}
{warn_md}

### Output Files

- Summary CSV: `tables/step2_6b_nma_summary.csv`
- Residue fluctuations CSV: `tables/step2_6b_residue_fluctuations.csv`
- 6-Panel NMA stability figure (PNG & SVG): `figures/step2_6b_nma_stability.png`, `figures/step2_6b_nma_stability.svg`
- Google Colab T4 OpenMM MD notebook: `dynamics/step2_6b_openmm_colab.ipynb`
"""
    summary_md_path.write_text(md_text, encoding="utf-8")

    print(
        f"[Step 2.6b] Completed ({qc_status} | {elapsed_sec:.2f}s). "
        f"N={nma['n_residues']} CA, {nma['k_modes']} modes, λ1={summary['lowest_eigenvalue']}, "
        f"Inter-chain springs={summary['interchain_rec_lig_springs']}, "
        f"Rec B-factor r={summary['receptor_bfactor_pearson_r']}, "
        f"Mean NMA RMSF={summary['mean_nma_rmsf_angstrom']} Å.",
        flush=True,
    )
    return exit_code_for_status(qc_status)


if __name__ == "__main__":
    raise SystemExit(main())
