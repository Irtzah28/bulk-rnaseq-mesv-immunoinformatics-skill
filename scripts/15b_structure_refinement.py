#!/usr/bin/env python3
"""
Step 2.5b: Optional / Conditional 3D Structure Refinement & Before/After Validation.

Ingests a refined 3D structure (e.g., GalaxyRefine `.pdb`, `.zip`, or folder), converts it to
a clean docking-ready PDB (`structures/step2_5b_refined_vaccine.pdb`), computes backbone
dihedral Ramachandran stereochemistry (Laskowski et al., 1993) and CA-RMSD against the raw
Step 2.5 model (`structures/step2_5_final_vaccine.pdb`), and generates a Before-vs-After
refinement comparison table, 300 DPI figure, metrics JSON, and Markdown summary.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG, exit_code_for_status

try:
    from Bio.PDB import MMCIFParser, PDBIO, PDBParser, PPBuilder, Superimposer
except Exception as exc:  # pragma: no cover
    MMCIFParser = None  # type: ignore[assignment]
    PDBParser = None  # type: ignore[assignment]
    PDBIO = None  # type: ignore[assignment]
    PPBuilder = None  # type: ignore[assignment]
    Superimposer = None  # type: ignore[assignment]
    BIOPYTHON_PDB_ERR = exc
else:
    BIOPYTHON_PDB_ERR = None

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
except Exception:  # pragma: no cover
    plt = None
    ListedColormap = None


REGION_NAMES: Dict[int, str] = {
    3: "Most Favoured",
    2: "Additional Allowed",
    1: "Generously Allowed",
    0: "Disallowed",
}


def _fill_rect(grid: np.ndarray, phi1: int, phi2: int, psi1: int, psi2: int, val: int) -> None:
    x1 = max(0, min(360, phi1 + 180))
    x2 = max(0, min(360, phi2 + 180))
    y1 = max(0, min(360, psi1 + 180))
    y2 = max(0, min(360, psi2 + 180))
    if x2 > x1 and y2 > y1:
        sub = grid[y1:y2, x1:x2]
        grid[y1:y2, x1:x2] = np.maximum(sub, val)


def _build_ramachandran_grid() -> np.ndarray:
    """Identical 360x360 (1-degree) 4-region Ramachandran mask as Step 2.5."""
    grid = np.zeros((360, 360), dtype=np.int8)

    # Generously Allowed (~a, ~b, ~l, ~p)
    _fill_rect(grid, -180, -30, 50, 180, 1)
    _fill_rect(grid, -180, -40, -180, -145, 1)
    _fill_rect(grid, -180, -25, -90, 50, 1)
    _fill_rect(grid, 20, 115, -30, 105, 1)
    _fill_rect(grid, 35, 110, -180, -130, 1)
    _fill_rect(grid, 145, 180, 90, 180, 1)
    _fill_rect(grid, 145, 180, -180, -140, 1)

    # Additional Allowed (a, b, l, p)
    _fill_rect(grid, -180, -45, 75, 180, 2)
    _fill_rect(grid, -175, -55, -180, -160, 2)
    _fill_rect(grid, -165, -40, -70, 35, 2)
    _fill_rect(grid, -120, -40, -75, 45, 2)
    _fill_rect(grid, -135, -55, 35, 75, 2)
    _fill_rect(grid, 35, 95, -10, 85, 2)
    _fill_rect(grid, 55, 95, -180, -150, 2)

    # Most Favoured (A, B, L)
    _fill_rect(grid, -165, -55, 100, 175, 3)
    _fill_rect(grid, -155, -60, 90, 180, 3)
    _fill_rect(grid, -145, -70, -180, -170, 3)
    _fill_rect(grid, -125, -45, -58, 12, 3)
    _fill_rect(grid, -105, -50, -62, 20, 3)
    _fill_rect(grid, 45, 80, 10, 68, 3)

    return grid


RAMACHANDRAN_GRID = _build_ramachandran_grid()


def classify_phi_psi(phi_deg: float, psi_deg: float) -> Tuple[int, str]:
    x = int(math.floor(phi_deg + 180.0)) % 360
    y = int(math.floor(psi_deg + 180.0)) % 360
    code = int(RAMACHANDRAN_GRID[y, x])
    return code, REGION_NAMES[code]


def resolve_refined_input(input_path: Path, structures_dir: Path) -> Path:
    """Resolves a refined structure from a direct .pdb/.cif, directory, or .zip archive."""
    if not input_path.exists():
        raise FileNotFoundError(f"Refined structure input not found: {input_path}")

    if input_path.is_file() and input_path.suffix.lower() == ".zip":
        search_root = structures_dir / f"extracted_refined_{input_path.stem}"
        search_root.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(input_path) as archive:
            resolved_root = search_root.resolve()
            for member in archive.infolist():
                member_path = (resolved_root / member.filename).resolve()
                try:
                    member_path.relative_to(resolved_root)
                except ValueError as exc:
                    raise ValueError(f"Unsafe path in ZIP archive: {member.filename}") from exc
            archive.extractall(resolved_root)
    elif input_path.is_dir():
        search_root = input_path
    elif input_path.is_file():
        if input_path.suffix.lower() not in {".pdb", ".ent", ".cif", ".mmcif"}:
            raise ValueError(
                f"Unsupported refined structure format '{input_path.suffix}'. "
                "Provide a .pdb, .cif, .mmcif, directory, or .zip archive."
            )
        return input_path
    else:
        raise ValueError(f"Invalid refined structure path: {input_path}")

    candidates = sorted(
        (
            p
            for p in search_root.rglob("*")
            if p.is_file() and "__MACOSX" not in p.parts
        ),
        key=lambda p: str(p).casefold(),
    )
    preferred_groups = (
        [p for p in candidates if p.name.casefold().endswith(("model_1.pdb", "model1.pdb"))],
        [p for p in candidates if "refined" in p.name.casefold() and p.suffix.casefold() == ".pdb"],
        [p for p in candidates if p.suffix.casefold() == ".pdb"],
        [p for p in candidates if p.suffix.casefold() in {".cif", ".mmcif"}],
    )
    chosen = next((g[0] for g in preferred_groups if g), None)
    if chosen is None:
        raise FileNotFoundError(f"No .pdb or .cif structure found inside {search_root}.")
    return chosen


def parse_and_save_pdb(input_path: Path, out_pdb_path: Optional[Path] = None) -> Tuple[Any, str]:
    if MMCIFParser is None or PDBParser is None or PDBIO is None:
        raise ImportError(f"Biopython.PDB is required for Step 2.5b: {BIOPYTHON_PDB_ERR}")

    suffix = input_path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True)
        src_fmt = "mmCIF"
    elif suffix in {".pdb", ".ent"}:
        parser = PDBParser(QUIET=True)
        src_fmt = "PDB"
    else:
        raise ValueError(f"Unsupported structure format: {suffix}")

    structure = parser.get_structure("MESV_REF", str(input_path))
    models = list(structure.get_models())
    if not models:
        raise RuntimeError(f"No models found in {input_path}.")

    model = models[0]
    for idx, chain in enumerate(model.get_chains()):
        if len(str(chain.id)) != 1:
            chain.id = chr(ord("A") + (idx % 26))

    if out_pdb_path is not None:
        out_pdb_path.parent.mkdir(parents=True, exist_ok=True)
        io = PDBIO()
        io.set_structure(model)
        io.save(str(out_pdb_path))
    return model, src_fmt


def compute_ca_rmsd(raw_model: Any, refined_model: Any) -> Tuple[Optional[float], int]:
    """Computes backbone CA-RMSD (Angstroms) between raw and refined structures."""
    if Superimposer is None:
        return None, 0

    raw_ca: Dict[int, Any] = {}
    for res in raw_model.get_residues():
        if "CA" in res and res.id[0] == " ":
            raw_ca[int(res.id[1])] = res["CA"]

    ref_ca: Dict[int, Any] = {}
    for res in refined_model.get_residues():
        if "CA" in res and res.id[0] == " ":
            ref_ca[int(res.id[1])] = res["CA"]

    common_ids = sorted(set(raw_ca.keys()) & set(ref_ca.keys()))
    if len(common_ids) < 10:
        # Fallback to positional alignment if residue numbering shifted during refinement
        raw_list = [raw_ca[k] for k in sorted(raw_ca.keys())]
        ref_list = [ref_ca[k] for k in sorted(ref_ca.keys())]
        n = min(len(raw_list), len(ref_list))
        if n < 10:
            return None, 0
        fixed_atoms = raw_list[:n]
        moving_atoms = ref_list[:n]
    else:
        fixed_atoms = [raw_ca[k] for k in common_ids]
        moving_atoms = [ref_ca[k] for k in common_ids]

    sup = Superimposer()
    sup.set_atoms(fixed_atoms, moving_atoms)
    return round(float(sup.rms), 3), len(fixed_atoms)


def analyze_ramachandran(model: Any) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    ppb = PPBuilder()
    peptides = ppb.build_peptides(model)
    if not peptides:
        raise RuntimeError("Could not extract polypeptide chain from refined structure.")

    residue_rows: List[Dict[str, Any]] = []
    ca_coords: List[Tuple[int, np.ndarray]] = []

    for pp in peptides:
        for res, (phi_rad, psi_rad) in zip(pp, pp.get_phi_psi_list()):
            res_name = str(res.get_resname()).strip().upper()
            res_seq = int(res.id[1])
            chain_id = str(res.get_parent().id)

            if "CA" in res:
                ca_coords.append((res_seq, res["CA"].get_coord()))

            phi_deg = round(math.degrees(phi_rad), 2) if phi_rad is not None else None
            psi_deg = round(math.degrees(psi_rad), 2) if psi_rad is not None else None

            if phi_deg is None or psi_deg is None:
                res_class = "End-Residue"
                region_code = -1
                region_name = "End-Residue (Excluded)"
            elif res_name == "GLY":
                res_class = "Glycine"
                region_code, region_name = classify_phi_psi(phi_deg, psi_deg)
            elif res_name == "PRO":
                res_class = "Proline"
                region_code, region_name = classify_phi_psi(phi_deg, psi_deg)
            else:
                res_class = "Non-Gly/Non-Pro"
                region_code, region_name = classify_phi_psi(phi_deg, psi_deg)

            residue_rows.append(
                {
                    "chain_id": chain_id,
                    "residue_number": res_seq,
                    "residue_name": res_name,
                    "residue_class": res_class,
                    "phi_deg": phi_deg if phi_deg is not None else "",
                    "psi_deg": psi_deg if psi_deg is not None else "",
                    "ramachandran_region": region_name,
                    "region_code": region_code,
                }
            )

    eval_rows = [r for r in residue_rows if r["residue_class"] == "Non-Gly/Non-Pro"]
    n_eval = len(eval_rows)
    n_gly = sum(1 for r in residue_rows if r["residue_class"] == "Glycine")
    n_pro = sum(1 for r in residue_rows if r["residue_class"] == "Proline")
    n_end = sum(1 for r in residue_rows if r["residue_class"] == "End-Residue")

    n_fav = sum(1 for r in eval_rows if r["region_code"] == 3)
    n_add = sum(1 for r in eval_rows if r["region_code"] == 2)
    n_gen = sum(1 for r in eval_rows if r["region_code"] == 1)
    n_dis = sum(1 for r in eval_rows if r["region_code"] == 0)

    def _pct(num: int, den: int) -> float:
        return round(100.0 * num / den, 2) if den > 0 else 0.0

    clash_count = 0
    for i in range(len(ca_coords)):
        seq_i, coord_i = ca_coords[i]
        for j in range(i + 2, len(ca_coords)):
            seq_j, coord_j = ca_coords[j]
            if abs(seq_j - seq_i) < 2:
                continue
            if float(np.linalg.norm(coord_i - coord_j)) < 2.0:
                clash_count += 1

    fav_pct = _pct(n_fav, n_eval)
    add_pct = _pct(n_add, n_eval)
    gen_pct = _pct(n_gen, n_eval)
    dis_pct = _pct(n_dis, n_eval)

    stats = {
        "total_residues": len(residue_rows),
        "non_gly_non_pro_evaluated": n_eval,
        "glycine_residues": n_gly,
        "proline_residues": n_pro,
        "end_residues": n_end,
        "most_favoured_count": n_fav,
        "most_favoured_pct": fav_pct,
        "additional_allowed_count": n_add,
        "additional_allowed_pct": add_pct,
        "generously_allowed_count": n_gen,
        "generously_allowed_pct": gen_pct,
        "disallowed_count": n_dis,
        "disallowed_pct": dis_pct,
        "favoured_plus_allowed_pct": round(fav_pct + add_pct, 2),
        "ca_steric_clashes": clash_count,
    }
    return residue_rows, stats


def generate_refinement_figure(
    fig_path: Path,
    cid: str,
    residue_rows: Sequence[Dict[str, Any]],
    raw_stats: Dict[str, Any],
    ref_stats: Dict[str, Any],
    ca_rmsd: Optional[float],
) -> None:
    if plt is None or ListedColormap is None:
        return

    fig, axes = plt.subplots(1, 2, figsize=(14.4, 6.4), dpi=300)

    # --- Panel A: Refined Ramachandran Plot ---
    ax0 = axes[0]
    cmap = ListedColormap(["#ffffff", "#fef3c7", "#fde047", "#ef4444"])
    ax0.imshow(
        RAMACHANDRAN_GRID,
        origin="lower",
        extent=[-180, 180, -180, 180],
        cmap=cmap,
        vmin=0,
        vmax=3,
        alpha=0.82,
        interpolation="nearest",
        aspect="equal",
        zorder=0,
    )

    for lbl, lx, ly in [
        ("B", -115, 135),
        ("A", -80, -25),
        ("L", 62, 38),
        ("b", -168, 120),
        ("a", -150, -35),
        ("l", 85, 65),
    ]:
        ax0.text(
            lx,
            ly,
            lbl,
            fontsize=9.5,
            fontweight="bold",
            color="#7f1d1d" if lbl.isupper() else "#713f12",
            alpha=0.75,
            ha="center",
            va="center",
            zorder=1,
        )

    non_gp_ok = [r for r in residue_rows if r["residue_class"] == "Non-Gly/Non-Pro" and r["region_code"] > 0]
    non_gp_out = [r for r in residue_rows if r["residue_class"] == "Non-Gly/Non-Pro" and r["region_code"] == 0]
    gly_pts = [r for r in residue_rows if r["residue_class"] == "Glycine" and r["phi_deg"] != ""]
    pro_pts = [r for r in residue_rows if r["residue_class"] == "Proline" and r["phi_deg"] != ""]

    if non_gp_ok:
        ax0.scatter([r["phi_deg"] for r in non_gp_ok], [r["psi_deg"] for r in non_gp_ok], s=11, c="#0f172a", marker="s", linewidths=0.0, alpha=0.85, zorder=3)
    if pro_pts:
        ax0.scatter([r["phi_deg"] for r in pro_pts], [r["psi_deg"] for r in pro_pts], s=13, c="#334155", marker="D", linewidths=0.0, alpha=0.85, zorder=3)
    if gly_pts:
        ax0.scatter([r["phi_deg"] for r in gly_pts], [r["psi_deg"] for r in gly_pts], s=18, c="#1e293b", marker="^", linewidths=0.0, alpha=0.85, zorder=3)
    if non_gp_out:
        ax0.scatter([r["phi_deg"] for r in non_gp_out], [r["psi_deg"] for r in non_gp_out], s=26, c="#dc2626", edgecolors="#0f172a", linewidths=0.6, marker="s", zorder=4)
        placed: List[Tuple[float, float]] = []
        for r in sorted(non_gp_out[:8], key=lambda row: (float(row["psi_deg"]), float(row["phi_deg"]))):
            phi_d, psi_d = float(r["phi_deg"]), float(r["psi_deg"])
            pos: Optional[Tuple[float, float]] = None
            for ring in range(1, 13):
                for dx, dy in [
                    (0, 14 * ring), (0, -14 * ring), (38 * ring, 0), (-38 * ring, 0),
                    (38 * ring, 14 * ring), (-38 * ring, 14 * ring),
                    (38 * ring, -14 * ring), (-38 * ring, -14 * ring),
                ]:
                    cand = (phi_d + dx, psi_d + dy)
                    if -170 <= cand[0] <= 170 and -170 <= cand[1] <= 170:
                        if all(abs(cand[0] - px) >= 38 or abs(cand[1] - py) >= 14 for px, py in placed):
                            pos = cand
                            break
                if pos is not None:
                    break
            if pos is None:
                pos = (phi_d + 10, psi_d + 10)
            placed.append(pos)
            ax0.annotate(
                f"{r['residue_name'].title()} {r['residue_number']}",
                xy=(phi_d, psi_d),
                xytext=pos,
                textcoords="data",
                fontsize=6.8,
                color="#991b1b",
                fontweight="semibold",
                zorder=5,
                arrowprops=dict(arrowstyle="-", color="#991b1b", lw=0.65, alpha=0.75),
            )

    ax0.axhline(0, color="#475569", linewidth=0.7, alpha=0.6)
    ax0.axvline(0, color="#475569", linewidth=0.7, alpha=0.6)
    ax0.set_xlim(-180, 180)
    ax0.set_ylim(-180, 180)
    ax0.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_yticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_xlabel("Phi (degrees)")
    ax0.set_ylabel("Psi (degrees)")
    ax0.set_title(f"A. Refined Ramachandran Plot ({cid})")
    ax0.grid(True, linestyle=":", alpha=0.35, color="#64748b")

    stats_txt = (
        f"Most Favoured: {ref_stats['most_favoured_pct']:.1f}% ({ref_stats['most_favoured_count']})\n"
        f"Add. Allowed: {ref_stats['additional_allowed_pct']:.1f}% ({ref_stats['additional_allowed_count']})\n"
        f"Gen. Allowed: {ref_stats['generously_allowed_pct']:.1f}% ({ref_stats['generously_allowed_count']})\n"
        f"Disallowed: {ref_stats['disallowed_pct']:.1f}% ({ref_stats['disallowed_count']})\n"
        f"Eval={ref_stats['non_gly_non_pro_evaluated']} | Gly={ref_stats['glycine_residues']} | Pro={ref_stats['proline_residues']}"
    )
    ax0.text(
        0.98, 0.02, stats_txt, transform=ax0.transAxes, fontsize=7.3, va="bottom", ha="right",
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#94a3b8", alpha=0.93), zorder=6,
    )

    # --- Panel B: Before vs. After Refinement Comparison ---
    ax1 = axes[1]
    categories = ["Most Favoured\n(%)", "Favoured +\nAllowed (%)", "Disallowed\nOutliers (%)"]
    before_vals = [
        float(raw_stats.get("most_favoured_pct", 0.0)),
        float(raw_stats.get("favoured_plus_allowed_pct", 0.0)),
        float(raw_stats.get("disallowed_pct", 0.0)),
    ]
    after_vals = [
        float(ref_stats["most_favoured_pct"]),
        float(ref_stats["favoured_plus_allowed_pct"]),
        float(ref_stats["disallowed_pct"]),
    ]

    x = np.arange(len(categories))
    width = 0.34
    b1 = ax1.bar(x - width / 2, before_vals, width, label="Before Refinement (Step 2.5)", color="#64748b", alpha=0.88)
    b2 = ax1.bar(x + width / 2, after_vals, width, label="After Refinement (Step 2.5b)", color="#0f766e", alpha=0.94)

    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax1.text(bar.get_x() + bar.get_width() / 2, h + 1.5, f"{h:.2f}%", ha="center", va="bottom", fontsize=8.2, fontweight="semibold")

    ax1.axhline(90.0, color="#0f766e", linestyle="--", linewidth=1.0, alpha=0.75, label="Favoured Target (>= 90%)")
    ax1.set_xticks(x)
    ax1.set_xticklabels(categories, fontsize=9.0)
    ax1.set_ylim(0, 112)
    ax1.set_ylabel("Percentage of Evaluated Residues (%)")
    rmsd_str = f" | CA-RMSD = {ca_rmsd:.2f} Å" if ca_rmsd is not None else ""
    ax1.set_title(f"B. Stereochemical Refinement Comparison{rmsd_str}")
    ax1.legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="upper right")
    ax1.grid(axis="y", linestyle="--", alpha=0.35)

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.5b: Optional 3D Structure Refinement & Before/After Validation.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument(
        "--export-guide",
        action="store_true",
        help="Print GalaxyRefine submission instructions and input PDB path, then exit.",
    )
    parser.add_argument(
        "--refined-file",
        default=None,
        help="Path to refined 3D structure (.pdb, .cif, directory, or .zip archive from GalaxyRefine).",
    )
    parser.add_argument(
        "--refinement-source",
        default="GalaxyRefine",
        help="Name of the refinement server/engine used (default: GalaxyRefine).",
    )
    parser.add_argument(
        "--min-favoured-pct",
        type=float,
        default=90.0,
        help="Target Ramachandran Most Favoured % after refinement (default: 90.0).",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    run_dir = Path(args.run_dir)
    structures_dir = run_dir / "structures"
    tables_dir = run_dir / "tables"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"

    for d in (structures_dir, tables_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    raw_pdb_path = structures_dir / "step2_5_final_vaccine.pdb"
    raw_metrics_path = metrics_dir / "step2_5_metrics.json"
    if not raw_pdb_path.exists() or not raw_metrics_path.exists():
        raise FileNotFoundError(
            f"Step 2.5 outputs missing ({raw_pdb_path} or {raw_metrics_path}). Run Step 2.5 first."
        )

    if args.export_guide:
        print(f"[Step 2.5b] Input PDB for Refinement -> {raw_pdb_path}")
        print("[Step 2.5b] Free Zero-Key Refinement Servers:")
        print("  1. GalaxyRefine (Recommended): https://galaxy.seoklab.org/cgi-bin/submit.cgi?type=REFINE")
        print("     -> Upload step2_5_final_vaccine.pdb, download refined model (e.g. model_1.pdb or ZIP),")
        print("        then run: python scripts/15b_structure_refinement.py --run-dir <run_dir> --refined-file <path>")
        print("[Step 2.5b] AWAITING_EXTERNAL_REFINEMENT: guide exported; "
              "researcher action required (exit 3, not success).")
        return EXIT_AWAITING

    if not args.refined_file:
        raise ValueError("Provide --refined-file <path_to_refined_pdb_or_zip> or --export-guide.")

    raw_metrics = json.loads(raw_metrics_path.read_text(encoding="utf-8"))
    raw_stats = raw_metrics["ramachandran_stats"]
    cid = raw_metrics.get("construct_id", "MESV_Construct_1")
    adj_name = raw_metrics.get("adjuvant_name", "Unknown")

    refined_input = resolve_refined_input(Path(args.refined_file), structures_dir)
    refined_pdb_out = structures_dir / "step2_5b_refined_vaccine.pdb"

    print(f"[Step 2.5b] Parsing refined structure -> {refined_pdb_out} ...", flush=True)
    raw_model, _ = parse_and_save_pdb(raw_pdb_path, out_pdb_path=None)
    ref_model, ref_fmt = parse_and_save_pdb(refined_input, out_pdb_path=refined_pdb_out)

    residue_rows, ref_stats = analyze_ramachandran(ref_model)
    ca_rmsd, aligned_ca = compute_ca_rmsd(raw_model, ref_model)

    delta_fav = round(ref_stats["most_favoured_pct"] - float(raw_stats["most_favoured_pct"]), 2)
    delta_fav_add = round(ref_stats["favoured_plus_allowed_pct"] - float(raw_stats["favoured_plus_allowed_pct"]), 2)
    delta_dis = round(ref_stats["disallowed_pct"] - float(raw_stats["disallowed_pct"]), 2)
    delta_clashes = int(ref_stats["ca_steric_clashes"]) - int(raw_stats["ca_steric_clashes"])

    comparison_rows = [
        {
            "metric": "Most Favoured Regions (%)",
            "before_step2_5": raw_stats["most_favoured_pct"],
            "after_step2_5b": ref_stats["most_favoured_pct"],
            "delta": f"{delta_fav:+.2f}%",
        },
        {
            "metric": "Favoured + Allowed Regions (%)",
            "before_step2_5": raw_stats["favoured_plus_allowed_pct"],
            "after_step2_5b": ref_stats["favoured_plus_allowed_pct"],
            "delta": f"{delta_fav_add:+.2f}%",
        },
        {
            "metric": "Disallowed Outliers (%)",
            "before_step2_5": raw_stats["disallowed_pct"],
            "after_step2_5b": ref_stats["disallowed_pct"],
            "delta": f"{delta_dis:+.2f}%",
        },
        {
            "metric": "Disallowed Outlier Count",
            "before_step2_5": raw_stats["disallowed_count"],
            "after_step2_5b": ref_stats["disallowed_count"],
            "delta": f"{int(ref_stats['disallowed_count']) - int(raw_stats['disallowed_count']):+d}",
        },
        {
            "metric": "CA-CA Steric Clashes (< 2.0 A)",
            "before_step2_5": raw_stats["ca_steric_clashes"],
            "after_step2_5b": ref_stats["ca_steric_clashes"],
            "delta": f"{delta_clashes:+d}",
        },
    ]

    comp_csv = tables_dir / "step2_5b_refinement_comparison.csv"
    res_csv = tables_dir / "step2_5b_ramachandran_residues.csv"
    fig_path = figs_dir / "step2_5b_refinement_comparison.png"
    metrics_path = metrics_dir / "step2_5b_metrics.json"
    summary_md_path = metrics_dir / "step2_5b_summary.md"

    write_csv(comp_csv, comparison_rows)
    write_csv(res_csv, residue_rows)
    generate_refinement_figure(fig_path, cid, residue_rows, raw_stats, ref_stats, ca_rmsd)

    qc_pass = (
        ref_stats["most_favoured_pct"] >= args.min_favoured_pct
        and ref_stats["disallowed_pct"] <= 2.0
        and ref_stats["ca_steric_clashes"] == 0
    )
    # B-16: a WARN refinement is a completed optional step (exit 0); the
    # unrefined Step 2.5 structure remains usable. Never PASS when qc fails.
    run_status = "PASS" if qc_pass else "WARN"

    metrics_payload = {
        "step": "2.5b_structure_refinement",
        "step_name": "3D Structure Refinement & Before/After Validation",
        "status": run_status,
        "qc_status": run_status,
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "input_refined_file": str(refined_input),
        "parameters": {
            "refinement_source": args.refinement_source,
            "input_format": ref_fmt,
            "min_favoured_pct": args.min_favoured_pct,
        },
        "refinement_comparison": {
            "before_most_favoured_pct": raw_stats["most_favoured_pct"],
            "after_most_favoured_pct": ref_stats["most_favoured_pct"],
            "delta_most_favoured_pct": delta_fav,
            "before_disallowed_pct": raw_stats["disallowed_pct"],
            "after_disallowed_pct": ref_stats["disallowed_pct"],
            "delta_disallowed_pct": delta_dis,
            "before_clashes": raw_stats["ca_steric_clashes"],
            "after_clashes": ref_stats["ca_steric_clashes"],
            "ca_rmsd_angstrom": ca_rmsd,
            "ca_atoms_aligned": aligned_ca,
        },
        "ramachandran_stats": ref_stats,
        "outputs": {
            "tables": [str(comp_csv), str(res_csv)],
            "figures": [str(fig_path)],
            "refined_vaccine_pdb": str(refined_pdb_out),
            "refinement_comparison_csv": str(comp_csv),
            "ramachandran_residues_csv": str(res_csv),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
        },
    }
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")

    # Update captions.json
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}
    captions[fig_path.name] = (
        f"Step 2.5b 3D Structure Refinement & Stereochemical Comparison for {cid} ({adj_name}, "
        f"refinement source: {args.refinement_source}). Panel A shows the refined backbone dihedral "
        f"Ramachandran plot (Most Favoured = {ref_stats['most_favoured_pct']}%, "
        f"Favoured+Allowed = {ref_stats['favoured_plus_allowed_pct']}%, "
        f"Disallowed = {ref_stats['disallowed_pct']}%). Panel B compares pre- and post-refinement "
        f"metrics (Delta Most Favoured = {delta_fav:+.2f}%, Delta Disallowed = {delta_dis:+.2f}%, "
        f"CA-RMSD = {ca_rmsd} Å across {aligned_ca} aligned CA atoms)."
    )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    rmsd_text = f"`{ca_rmsd} Å` (`{aligned_ca}` aligned CA atoms)" if ca_rmsd is not None else "`N/A`"
    md_text = f"""# Step 2.5b: 3D Structure Refinement & Before/After Validation

- **Status:** `{run_status}` (`qc_status`: `{run_status}`).
- **Construct:** **{cid}** (`{adj_name}`, `{ref_stats['total_residues']} aa`).
- **Refinement Source:** `{args.refinement_source}` (`{refined_input.name}`).
- **Backbone Preservation (CA-RMSD vs. Step 2.5):** {rmsd_text}.

## Before vs. After Structure Refinement Summary

| Stereochemical Metric | Before Refinement (Step 2.5) | After Refinement (Step 2.5b) | Change (Delta) |
| :--- | :---: | :---: | :---: |
| **Most Favoured Regions [A, B, L]** | {raw_stats['most_favoured_pct']}% ({raw_stats['most_favoured_count']}) | **{ref_stats['most_favoured_pct']}% ({ref_stats['most_favoured_count']})** | **{delta_fav:+.2f}%** |
| **Favoured + Allowed Regions** | {raw_stats['favoured_plus_allowed_pct']}% | **{ref_stats['favoured_plus_allowed_pct']}%** | {delta_fav_add:+.2f}% |
| **Disallowed Regions [XX] (Outliers)** | {raw_stats['disallowed_pct']}% ({raw_stats['disallowed_count']}) | **{ref_stats['disallowed_pct']}% ({ref_stats['disallowed_count']})** | {delta_dis:+.2f}% |
| **CA–CA Steric Clashes (`< 2.0 Å`)** | {raw_stats['ca_steric_clashes']} | **{ref_stats['ca_steric_clashes']}** | {delta_clashes:+d} |

## Output Files (Preferred Handoff to Step 2.6 — TLR4 Molecular Docking)

- Refined docking-ready PDB structure: `structures/step2_5b_refined_vaccine.pdb`
- Before/After comparison CSV: `tables/step2_5b_refinement_comparison.csv`
- Refined per-residue Ramachandran CSV: `tables/step2_5b_ramachandran_residues.csv`
- 300 DPI refinement comparison figure: `figures/step2_5b_refinement_comparison.png`
"""
    summary_md_path.write_text(md_text, encoding="utf-8")

    print(
        f"[Step 2.5b] Completed ({run_status}). {cid}: Most Favoured {raw_stats['most_favoured_pct']}% -> "
        f"{ref_stats['most_favoured_pct']}% ({delta_fav:+.2f}%), Disallowed {raw_stats['disallowed_pct']}% -> "
        f"{ref_stats['disallowed_pct']}% | CA-RMSD = {ca_rmsd} Å -> {refined_pdb_out}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())