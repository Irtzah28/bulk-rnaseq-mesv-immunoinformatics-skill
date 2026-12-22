#!/usr/bin/env python3
"""
Step 2.5: Tertiary 3D Structure Prediction / Ingestion & Ramachandran Validation.

Supports two zero-API-key, globally accessible workflows:
  1. Option 1 — Official Free 3D Web Servers (AlphaFold 3 / ColabFold / Robetta — Default for >400 aa):
     - `--export-af3`: Exports official AlphaFold 3 Server JSON (`structures/step2_5_af3_input.json`)
       and FASTA (`structures/step2_5_for_3d_server.fasta`) for the eligible construct from Step 2.4.
     - `--structure-file <path>`: Ingests a downloaded `.cif` / `.mmcif` / `.pdb` structure
       (e.g., AlphaFold 3 `fold_..._model_0.cif`), converts it to a clean docking-ready PDB
       (`structures/step2_5_final_vaccine.pdb`), and performs full stereochemical validation.
  2. Option 2 — Legacy ESMFold API (`--use-esmfold`, <= 400 aa): the
     `https://api.esmatlas.com/foldSequence/v1/pdb/` endpoint returned HTTP 410
     (verified 2026-12-21); the flag fails fast and falls back to export.
     ESMFold2 (Biohub, MIT; keyless trial endpoint, no PAE, pLDDT in the
     B-factor column) PDBs ingest via --structure-file --structure-source
     esmfold2. ColabFold's public API is MSA-only -- save MSAs and use the
     notebook route for a PAE-bearing fold; Chai/Boltz hosted = account/key.

Backbone Stereochemistry Validation (Laskowski et al., 1993):
  - Computes exact backbone dihedral angles (phi, psi) via Biopython.PDB (`PPBuilder`).
  - Computes percentages over internal non-Glycine, non-Proline residues; Glycine, Proline,
    and terminal end-residues are reported separately.
  - Classifies every residue into 4 Ramachandran regions:
      * Most Favoured [A, B, L]
      * Additional Allowed [a, b, l, p]
      * Generously Allowed [~a, ~b, ~l, ~p]
      * Disallowed [XX]
  - Extracts per-residue pLDDT confidence scores from CA B-factors ONLY when the declared /
    unambiguously detected structure source is a predictor that encodes pLDDT in that column
    (ESMFold / ColabFold-AlphaFold2 / AlphaFold3 / Boltz / Chai). For experimental, refined,
    other, or unknown sources the B-factor column is a crystallographic displacement factor
    (or arbitrary), NOT a confidence score, so pLDDT is reported as null/not_applicable.
    Also checks non-adjacent CA-CA steric clashes (< 2.0 A).
  - Fold gate is fail-closed (B-06): severe Ramachandran geometry FAILs regardless of pLDDT,
    unknown source never auto-labels as AlphaFold3 and does not permit docking, and sequence
    identity is verified before the previous final PDB is replaced.
  - Generates a 300 DPI two-panel figure (Ramachandran Plot + pLDDT Profile),
    updates `figures/captions.json`, and writes deterministic CSVs, `step2_5_metrics.json`,
    and `step2_5_summary.md`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    from Bio.PDB import MMCIFParser, PDBIO, PDBParser, PPBuilder
    from Bio.PDB.SASA import ShrakeRupley
except Exception as exc:  # pragma: no cover
    MMCIFParser = None  # type: ignore[assignment]
    PDBParser = None  # type: ignore[assignment]
    PDBIO = None  # type: ignore[assignment]
    PPBuilder = None  # type: ignore[assignment]
    ShrakeRupley = None  # type: ignore[assignment]
    BIOPYTHON_PDB_ERR = exc
else:
    BIOPYTHON_PDB_ERR = None

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import FancyBboxPatch, Patch
except Exception:  # pragma: no cover
    plt = None
    ListedColormap = None
    FancyBboxPatch = None
    Patch = None

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import STAGE2_FILES, attach_stage2_telemetry, external_guidance_lines, write_stage2_failure_metrics
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG, exit_code_for_status

# ENG-V2-15: Ensure UTF-8 stdout on Windows consoles
if hasattr(sys.stdout, "reconfigure"):
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
if hasattr(sys.stderr, "reconfigure"):
    try:
        sys.stderr.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass

AA3_TO_AA1: Dict[str, str] = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}


class ESMFoldDeprecatedError(RuntimeError):
    """Raised immediately (attempt 1) when ESMFold API returns HTTP 404 or 410."""

    def __init__(self, code: int, message: str) -> None:
        super().__init__(message)
        self.code = code


ESMFOLD_API_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"
ESMFOLD_MAX_LEN = 400

# =============================================================================
# B-06 fail-closed fold gate: source provenance, pLDDT semantics, thresholds
# =============================================================================
# pLDDT is a per-residue confidence estimate (0-100) produced by specific
# predictors, which conventionally store it in the PDB B-factor / mmCIF
# B_iso column (AlphaFold2/ColabFold, AlphaFold3, ESMFold, Boltz, Chai).
# In an experimental structure that column is a crystallographic B-factor
# (atomic displacement, A^2; typical well-ordered values ~10-40, flexible
# loops 60-100+), and in refined/other models it may be anything. Reading it
# as pLDDT for those sources fabricates a confidence score (a floppy
# experimental loop with B=80 would read as "confident pLDDT 80"), so pLDDT
# is extracted ONLY for the predictor sources below; otherwise it is null
# with plddt_status="not_applicable_...". Null pLDDT is never silently
# treated as 0 or 100 downstream: it caps the fold at CONDITIONAL_REFINABLE
# (never PASS), disables the pLDDT-filtered patch/disulfide scans
# (NOT_EVALUATED_NO_PLDDT, never VALID), and leaves disordered_fraction null.
PLDDT_BFACTOR_SOURCES = frozenset(
    # esmfold2 (Biohub, MIT): pLDDT in the B-factor column, no PAE.
    {"esmfold", "esmfold2", "colabfold", "boltz1", "chai1", "alphafold3_server"}
)
# Sources whose licence/provenance is known-open enough to permit docking
# when explicitly declared or unambiguously detected. "other_open" and
# "experimental" permit docking only as an explicit researcher declaration
# (they assert provenance); "unknown" and "refined" (parent-model licence
# unknown) never permit docking, and "alphafold3_server" is blocked by the
# AlphaFold Server non-commercial terms.
OPEN_DOCKING_SOURCES = frozenset({"esmfold", "esmfold2", "colabfold", "boltz1", "chai1"})
EXPLICIT_DOCKING_SOURCES = frozenset({"other_open", "experimental"})
STRUCTURE_SOURCES = (
    "esmfold", "esmfold2", "colabfold", "boltz1", "chai1", "alphafold3_server",
    "experimental", "refined", "other_open", "unknown",
)

# Ramachandran geometry thresholds (non-Gly/non-Pro denominator).
# Reference norms: PROCHECK (Laskowski et al. 1993) rates >90% most-favoured
# as a good-quality model, ~80-90% as acceptable/low-resolution, and <80% as
# poor; a well-refined experimental structure typically has >90% favoured
# and <2% disallowed (often <0.5%). MolProbity favoured/outlier contours are
# stricter still (~98% favoured, <0.2% outliers for high-quality models).
# This script's rectangular region grid is BROADER than the true PROCHECK /
# MolProbity contours, so its favoured% is inflated and disallowed% is
# understated relative to those tools -- thresholds must therefore not be
# lax. A predicted chimera with flexible linkers may legitimately sit below
# experimental norms, hence a conditional tier, but geometry far outside any
# folded-protein distribution cannot be rescued by a high pLDDT (pLDDT is a
# local-confidence estimate, not a stereochemistry check; the B-06 probe had
# 0% favoured / ~50-100% disallowed at "pLDDT" 80 and was passed downstream).
GEOMETRY_FAIL_MAX_FAVOURED_PCT = 50.0   # favoured < 50%  -> FAIL (absolute floor)
GEOMETRY_FAIL_MAX_DISALLOWED_PCT = 10.0  # disallowed > 10% -> FAIL (absolute floor)
CONDITIONAL_MIN_FAVOURED_PCT = 70.0     # conditional tier needs at least this
CONDITIONAL_MAX_DISALLOWED_PCT = 5.0    # ... and at most this many outliers
PASS_MAX_DISALLOWED_PCT = 2.0           # PASS needs disallowed <= 2%
# --min-favoured-pct sets the PASS favoured threshold but is floored here so
# it cannot be lowered into waiving stereochemistry (default flag value 85).
PASS_MIN_FAVOURED_FLOOR_PCT = 80.0


# =============================================================================
# Ramachandran Region Grid (Laskowski et al., 1993; Morris 1992)
# Codes: 0 = Disallowed [XX], 1 = Generously Allowed [~a,~b,~l,~p],
#        2 = Additional Allowed [a,b,l,p], 3 = Most Favoured [A,B,L]
# Grid axes: phi in [-180, 180), psi in [-180, 180) at 1-degree resolution (360x360)
# =============================================================================

REGION_NAMES: Dict[int, str] = {
    3: "Most Favoured",
    2: "Additional Allowed",
    1: "Generously Allowed",
    0: "Disallowed",
}


def _fill_rect(grid: np.ndarray, phi1: int, phi2: int, psi1: int, psi2: int, val: int) -> None:
    """Fills [phi1, phi2] x [psi1, psi2] in degrees with max(existing, val)."""
    x1 = max(0, min(360, phi1 + 180))
    x2 = max(0, min(360, phi2 + 180))
    y1 = max(0, min(360, psi1 + 180))
    y2 = max(0, min(360, psi2 + 180))
    if x2 > x1 and y2 > y1:
        sub = grid[y1:y2, x1:x2]
        grid[y1:y2, x1:x2] = np.maximum(sub, val)


def _build_ramachandran_grid() -> np.ndarray:
    """
    Constructs a deterministic 360x360 (1-degree) Ramachandran region mask matching
    Laskowski et al. (1993) [A, B, L], [a, b, l, p], and [~a, ~b, ~l, ~p] boundaries.
    """
    grid = np.zeros((360, 360), dtype=np.int8)

    # --- 1. Generously Allowed (~a, ~b, ~l, ~p) ---
    # Beta & PPII generous (~b)
    _fill_rect(grid, -180, -30, 50, 180, 1)
    _fill_rect(grid, -180, -40, -180, -145, 1)
    # Right-handed alpha generous (~a)
    _fill_rect(grid, -180, -25, -90, 50, 1)
    # Left-handed alpha generous (~l)
    _fill_rect(grid, 20, 115, -30, 105, 1)
    # Epsilon / gamma generous (~p)
    _fill_rect(grid, 35, 110, -180, -130, 1)
    _fill_rect(grid, 145, 180, 90, 180, 1)
    _fill_rect(grid, 145, 180, -180, -140, 1)

    # --- 2. Additional Allowed (a, b, l, p) ---
    # Beta sheet & PPII allowed (b)
    _fill_rect(grid, -180, -45, 75, 180, 2)
    _fill_rect(grid, -175, -55, -180, -160, 2)
    # Right-handed alpha-helix allowed (a)
    _fill_rect(grid, -165, -40, -70, 35, 2)
    _fill_rect(grid, -120, -40, -75, 45, 2)
    # Bridge between alpha and beta
    _fill_rect(grid, -135, -55, 35, 75, 2)
    # Left-handed alpha-helix allowed (l)
    _fill_rect(grid, 35, 95, -10, 85, 2)
    # Small allowed region p
    _fill_rect(grid, 55, 95, -180, -150, 2)

    # --- 3. Most Favoured (A, B, L) ---
    # Beta sheet & PPII core (B)
    _fill_rect(grid, -165, -55, 100, 175, 3)
    _fill_rect(grid, -155, -60, 90, 180, 3)
    _fill_rect(grid, -145, -70, -180, -170, 3)
    # Right-handed alpha-helix core (A)
    _fill_rect(grid, -125, -45, -58, 12, 3)
    _fill_rect(grid, -105, -50, -62, 20, 3)
    # Left-handed alpha-helix core (L)
    _fill_rect(grid, 45, 80, 10, 68, 3)

    return grid


RAMACHANDRAN_GRID = _build_ramachandran_grid()


def classify_phi_psi(phi_deg: float, psi_deg: float) -> Tuple[int, str]:
    """Maps (phi, psi) in [-180, 180] to a Ramachandran region code and name."""
    x = int(math.floor(phi_deg + 180.0)) % 360
    y = int(math.floor(psi_deg + 180.0)) % 360
    code = int(RAMACHANDRAN_GRID[y, x])
    return code, REGION_NAMES[code]


def load_eligible_construct(fasta_path: Path, construct_id: Optional[str] = None) -> Tuple[str, str, str]:
    """
    Loads the target construct from Step 2.4 eligible FASTA.
    Returns (construct_id, adjuvant_name, sequence).
    """
    if not fasta_path.exists():
        raise FileNotFoundError(
            f"Step 2.4 eligible constructs FASTA not found: {fasta_path}. "
            "Run scripts/14_construct_evaluation.py first."
        )

    records: List[Tuple[str, str, str]] = []
    cur_header: Optional[str] = None
    cur_seq: List[str] = []

    def _flush() -> None:
        if cur_header is None:
            return
        seq = re.sub(r"\s+", "", "".join(cur_seq)).upper()
        if not seq:
            return
        parts = cur_header.split("|")
        cid = parts[0].strip()
        adj = "Unknown"
        for tok in parts[1:]:
            if tok.startswith("adjuvant="):
                adj = tok.split("=", 1)[1].strip()
        records.append((cid, adj, seq))

    for line in fasta_path.read_text(encoding="utf-8-sig").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            _flush()
            cur_header = s[1:]
            cur_seq = []
        else:
            cur_seq.append(s)
    _flush()

    if not records:
        raise RuntimeError(f"Zero construct sequences found in {fasta_path}.")

    if construct_id:
        for rec in records:
            if rec[0].lower() == construct_id.lower():
                return rec
        raise ValueError(
            f"Construct '{construct_id}' not found in {fasta_path}. "
            f"Available: {[r[0] for r in records]}"
        )

    return records[0]


def _read_csv_rows(path: Path) -> List[Dict[str, str]]:
    if not path.exists():
        return []
    with path.open("r", newline="", encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def _component_label(component_type: str, component_name: str, ordinal: int, adj_name: str) -> str:
    if component_type == "Adjuvant":
        return f"{adj_name} Adjuvant"
    if component_type == "PADRE":
        return "PADRE Helper"
    if component_type == "MHC-I":
        return f"CTL-{ordinal}"
    if component_type == "MHC-II":
        return f"HTL-{ordinal}"
    if component_type == "Linear-B-cell":
        return f"LBL-{ordinal}"
    return component_name or component_type


def load_construct_architecture_blocks(
    run_dir: Path,
    construct_id: str,
    adjuvant_name: str,
    sequence: str,
    component_table_path: Optional[Path] = None,
) -> List[Dict[str, Any]]:
    """Load exact ordered construct blocks, validating coordinates against the FASTA."""
    tables_dir = run_dir / "tables"
    component_path = component_table_path or (tables_dir / "step2_3_construct_components.csv")
    component_rows = [
        row for row in _read_csv_rows(component_path)
        if row.get("construct_id", "").strip().lower() == construct_id.lower()
    ]
    if component_rows:
        component_rows.sort(key=lambda row: int(row.get("segment_index", "0") or 0))
        type_counts: Dict[str, int] = {}
        blocks: List[Dict[str, Any]] = []
        cursor = 1
        for row in component_rows:
            component_type = row.get("component_type", "").strip()
            name = row.get("component_name", "").strip()
            block_sequence = re.sub(r"\s+", "", row.get("sequence", "")).upper()
            start = int(row.get("start_pos", "0"))
            end = int(row.get("end_pos", "0"))
            if not block_sequence or start != cursor or end - start + 1 != len(block_sequence):
                raise ValueError(
                    f"Invalid Step 2.3 component coordinates for {construct_id} at segment "
                    f"{row.get('segment_index', '?')}: expected start {cursor}, got {start}-{end}."
                )
            if sequence[start - 1:end] != block_sequence:
                raise ValueError(
                    f"Step 2.3 component sequence mismatch for {construct_id} at residues {start}-{end}."
                )
            type_counts[component_type] = type_counts.get(component_type, 0) + 1
            blocks.append(
                {
                    "component_type": component_type,
                    "label": _component_label(component_type, name, type_counts[component_type], adjuvant_name),
                    "component_name": name,
                    "sequence": block_sequence,
                    "start_aa": start,
                    "end_aa": end,
                }
            )
            cursor = end + 1
        if cursor != len(sequence) + 1:
            raise ValueError(
                f"Step 2.3 component table covers residues 1-{cursor - 1}, "
                f"but {construct_id} has {len(sequence)} residues."
            )
        return blocks

    architecture_rows = [
        row for row in _read_csv_rows(tables_dir / "step2_3_construct_architecture.csv")
        if row.get("construct_id", "").strip().lower() == construct_id.lower()
    ]
    if not architecture_rows:
        raise FileNotFoundError(
            f"No Step 2.3 component rows or architecture metadata found for {construct_id}."
        )
    architecture = architecture_rows[0]
    assembly_metrics_path = run_dir / "metrics" / "step2_3_metrics.json"
    assembly_metrics = {}
    if assembly_metrics_path.exists():
        assembly_metrics = json.loads(assembly_metrics_path.read_text(encoding="utf-8"))
    params = assembly_metrics.get("parameters", {})

    def linker_value(parameter_name: str, fallback: str) -> str:
        return str(params.get(parameter_name) or fallback).strip().upper()

    adj_linker = linker_value("adjuvant_linker", "EAAAK")
    ctl_linker = linker_value("ctl_linker", "AAY")
    htl_linker = linker_value("htl_linker", "GPGPG")
    bcell_linker = linker_value("bcell_linker", "KK")
    adj_length = int(architecture.get("adjuvant_length_aa", "0") or 0)
    if adj_length <= 0 or len(sequence) < adj_length:
        raise ValueError(f"Missing or invalid adjuvant length for {construct_id} fallback parsing.")
    padre_included = str(architecture.get("padre_included", "")).strip().upper() in {"YES", "TRUE", "1"}
    padre_sequence = str(params.get("padre_sequence") or "AKFVAAWTLKAAA").upper() if padre_included else ""
    ctl_count = int(architecture.get("ctl_count", "0") or 0)
    htl_count = int(architecture.get("htl_count", "0") or 0)
    bcell_count = int(architecture.get("bcell_count", "0") or 0)
    if min(ctl_count, htl_count, bcell_count) <= 0:
        raise ValueError(f"Missing epitope block counts for {construct_id} fallback parsing.")

    cursor = adj_length
    if sequence[cursor:cursor + len(adj_linker)] != adj_linker:
        raise ValueError(f"Expected adjuvant linker {adj_linker} after adjuvant in {construct_id}.")
    prefix_tokens: List[Tuple[str, str, str]] = [
        ("Adjuvant", f"{adjuvant_name} Adjuvant", sequence[:adj_length]),
        ("Linker", f"Adjuvant Linker ({adj_linker})", adj_linker),
    ]
    cursor += len(adj_linker)
    if padre_included:
        if sequence[cursor:cursor + len(padre_sequence)] != padre_sequence:
            raise ValueError(f"PADRE sequence from Step 2.3 metadata does not match {construct_id}.")
        prefix_tokens.append(("PADRE", "PADRE Helper", padre_sequence))
        cursor += len(padre_sequence)
        if sequence[cursor:cursor + len(adj_linker)] != adj_linker:
            raise ValueError(f"Expected PADRE linker {adj_linker} in {construct_id}.")
        prefix_tokens.append(("Linker", f"PADRE Linker ({adj_linker})", adj_linker))
        cursor += len(adj_linker)

    remainder = sequence[cursor:]

    def split_expected(value: str, linker: str, count: int) -> Optional[List[str]]:
        parts = value.split(linker)
        if len(parts) == count and all(parts):
            return parts
        return None

    parsed_groups: Optional[Tuple[List[str], List[str], List[str]]] = None
    for ctl_end in [
        match.start() for match in re.finditer(re.escape(ctl_linker), remainder)
    ]:
        ctl_parts = split_expected(remainder[:ctl_end], ctl_linker, ctl_count)
        if ctl_parts is None:
            continue
        after_ctl_separator = remainder[ctl_end + len(ctl_linker):]
        for bcell_start in [
            match.start() for match in re.finditer(re.escape(htl_linker), after_ctl_separator)
        ]:
            htl_parts = split_expected(after_ctl_separator[:bcell_start], htl_linker, htl_count)
            bcell_parts = split_expected(
                after_ctl_separator[bcell_start + len(htl_linker):],
                bcell_linker,
                bcell_count,
            )
            if htl_parts is not None and bcell_parts is not None:
                parsed_groups = (ctl_parts, htl_parts, bcell_parts)
                break
        if parsed_groups is not None:
            break
    if parsed_groups is None:
        raise ValueError(
            f"Could not unambiguously parse {construct_id} from configured linkers and Step 2.3 block counts."
        )

    tokens = list(prefix_tokens)
    group_specs = [
        ("MHC-I", "CTL", parsed_groups[0], ctl_linker),
        ("MHC-II", "HTL", parsed_groups[1], htl_linker),
        ("Linear-B-cell", "LBL", parsed_groups[2], bcell_linker),
    ]
    for group_index, (component_type, prefix, peptides, linker) in enumerate(group_specs):
        for index, peptide in enumerate(peptides, start=1):
            tokens.append((component_type, f"{prefix}-{index}", peptide))
            if index < len(peptides) or group_index < 2:
                tokens.append(("Linker", f"{prefix} Linker ({linker})", linker))

    blocks = []
    position = 1
    type_counts: Dict[str, int] = {}
    for component_type, label, block_sequence in tokens:
        if component_type in {"MHC-I", "MHC-II", "Linear-B-cell"}:
            type_counts[component_type] = type_counts.get(component_type, 0) + 1
            label = _component_label(component_type, label, type_counts[component_type], adjuvant_name)
        end = position + len(block_sequence) - 1
        blocks.append(
            {
                "component_type": component_type,
                "label": label,
                "component_name": label,
                "sequence": block_sequence,
                "start_aa": position,
                "end_aa": end,
            }
        )
        position = end + 1
    if position != len(sequence) + 1 or "".join(block["sequence"] for block in blocks) != sequence:
        raise ValueError(f"Fallback architecture parsing did not reconstruct {construct_id} exactly.")
    return blocks


def load_step2_4_construct_metrics(tables_dir: Path, construct_id: str) -> Dict[str, str]:
    for row in _read_csv_rows(tables_dir / "step2_4_construct_evaluation.csv"):
        if row.get("construct_id", "").strip().lower() == construct_id.lower():
            return row
    return {}


def generate_final_construct_map_figure(
    png_path: Path,
    svg_path: Path,
    construct_id: str,
    adjuvant_name: str,
    sequence: str,
    blocks: Sequence[Dict[str, Any]],
    evaluation: Dict[str, str],
    ramachandran_stats: Dict[str, Any],
) -> None:
    if plt is None or FancyBboxPatch is None:
        raise RuntimeError("Matplotlib is required to generate the Step 2.5 construct architecture map.")

    colors = {
        "Adjuvant": "#1d4ed8",
        "PADRE": "#d97706",
        "MHC-I": "#0f766e",
        "MHC-II": "#4f46e5",
        "Linear-B-cell": "#be123c",
        "Linker": "#1e293b",
        "Tag": "#475569",
    }
    sequence = sequence.upper()
    line_count = max(1, math.ceil(len(sequence) / 60))
    fig_height = 6.2 + max(0, line_count - 10) * 0.23
    fig = plt.figure(figsize=(14.0, fig_height), dpi=300, facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 14)
    ax.set_ylim(0, fig_height)
    ax.axis("off")

    # Compact journal-style title and data-driven metadata.
    ax.text(
        0.48, fig_height - 0.30,
        f"Final Multi-Epitope Vaccine Construct Architecture: {construct_id} ({adjuvant_name})",
        fontsize=13.5, fontweight="bold", color="#0f172a", va="center",
    )
    allergen_status = evaluation.get("allergenicity_status", "").strip().upper()
    toxin_status = evaluation.get("toxicity_status", "").strip().upper()
    safety = (
        "Non-Allergenic & Non-Toxic"
        if allergen_status == "PASS" and toxin_status == "PASS"
        else f"Allergenicity: {allergen_status or 'N/A'}; Toxicity: {toxin_status or 'N/A'}"
    )
    metadata = (
        f"{len(sequence)} aa  |  MW: {evaluation.get('molecular_weight_kda', 'N/A')} kDa  |  "
        f"pI: {evaluation.get('theoretical_pi', 'N/A')}  |  "
        f"Antigenicity: {evaluation.get('antigenicity_score', 'N/A')}  |  {safety}  |  "
        f"Ramachandran Favoured: {ramachandran_stats.get('most_favoured_pct', 'N/A')}%"
    )
    ax.text(0.49, fig_height - 0.58, metadata, fontsize=9.5, color="#64748b", va="center")

    # Panel A: proportional residue-scale schematic with exact block coordinates.
    ax.text(0.48, fig_height - 1.02, "A. Proportional Linear Domain Schematic", fontsize=10.0, fontweight="bold", color="#0f172a")
    map_x0, map_x1 = 0.68, 13.32
    map_y, map_h = fig_height - 2.02, 0.16
    scale = (map_x1 - map_x0) / len(sequence)
    for block in blocks:
        x = map_x0 + (int(block["start_aa"]) - 1) * scale
        width = max((int(block["end_aa"]) - int(block["start_aa"]) + 1) * scale, 0.012)
        component_type = block["component_type"]
        ax.add_patch(plt.Rectangle(
            (x, map_y), width, map_h, facecolor=colors.get(component_type, "#475569"),
            edgecolor="white" if component_type != "Linker" else colors["Linker"],
            linewidth=0.25 if component_type != "Linker" else 0.0,
        ))

    region_specs = [
        ("Adjuvant", "Adjuvant"),
        ("PADRE", "PADRE"),
        ("CTL", "MHC-I"),
        ("HTL", "MHC-II"),
        ("B-Cell", "Linear-B-cell"),
    ]
    regions: List[Dict[str, Any]] = []
    for label, component_type in region_specs:
        matching = [b for b in blocks if b["component_type"] == component_type]
        if not matching:
            continue
        start = min(int(b["start_aa"]) for b in matching)
        end = max(int(b["end_aa"]) for b in matching)
        if component_type == "Adjuvant":
            text = f"{adjuvant_name} ({start}-{end})"
        elif component_type == "PADRE":
            text = f"PADRE ({start}-{end})"
        else:
            text = f"{label} Block: {len(matching)} epitopes ({start}-{end})"
        regions.append(
            {
                "start": start,
                "end": end,
                "text": text,
                "center": map_x0 + ((start - 1 + end) / 2) * scale,
                "width": max(0.50, len(text) * 9.0 / 72.0 * 0.54 + 0.12),
            }
        )

    # Assign the labels to two compact tiers using estimated text extents.
    tier_intervals: List[List[Tuple[float, float]]] = [[], []]
    for region in sorted(regions, key=lambda item: item["center"]):
        half_width = region["width"] / 2
        interval = (region["center"] - half_width, region["center"] + half_width)
        tier = next(
            (
                i for i, intervals in enumerate(tier_intervals)
                if all(interval[1] + 0.10 <= left or interval[0] >= right + 0.10 for left, right in intervals)
            ),
            None,
        )
        if tier is None:
            tier = min(range(len(tier_intervals)), key=lambda i: len(tier_intervals[i]))
        tier_intervals[tier].append(interval)
        region["tier"] = tier
        region["x1"] = map_x0 + (region["start"] - 1) * scale
        region["x2"] = map_x0 + region["end"] * scale
    for region in regions:
        tier = int(region["tier"])
        bracket_y = fig_height - 1.49 - tier * 0.22
        label_y = bracket_y + 0.11
        ax.plot(
            [region["x1"], region["x1"], region["x2"], region["x2"]],
            [bracket_y - 0.07, bracket_y, bracket_y, bracket_y - 0.07],
            color="#64748b", linewidth=0.65,
        )
        ax.text(
            region["center"], label_y, region["text"],
            fontsize=9.0, fontweight="bold", color="#334155", ha="center", va="bottom",
        )

    for tick in sorted(set([1] + list(range(50, len(sequence) + 1, 50)) + [len(sequence)])):
        x = map_x0 + tick * scale
        ax.plot([x, x], [map_y - 0.01, map_y - 0.08], color="#64748b", linewidth=0.55)
        ax.text(x, map_y - 0.11, str(tick), fontsize=7.0, color="#475569", ha="center", va="top")
    ax.text(map_x0, map_y - 0.29, "N-term", fontsize=7.3, fontweight="bold", color="#475569", ha="left", va="top")
    ax.text(map_x1, map_y - 0.29, "C-term", fontsize=7.3, fontweight="bold", color="#475569", ha="right", va="top")

    linker_note = (
        "Linkers: EAAAK (adjuvant/PADRE)  •  AAY (intra-CTL / CTL-HTL)  •  "
        "GPGPG (intra-HTL / HTL-B-cell)  •  KK (intra-B-cell)"
    )
    ax.text(7.0, fig_height - 2.55, linker_note, fontsize=7.2, color="#475569", ha="center", va="center")

    # Panel B: full sequence, colored by exact component coordinates.
    residue_types = ["Tag"] * len(sequence)
    for block in blocks:
        start = int(block["start_aa"]) - 1
        end = int(block["end_aa"])
        residue_types[start:end] = [str(block["component_type"])] * (end - start)

    row_pitch = 0.225
    last_baseline = 0.80
    first_baseline = last_baseline + (line_count - 1) * row_pitch
    panel_bottom = 0.58
    panel_top = first_baseline + 0.48
    ax.add_patch(FancyBboxPatch(
        (0.34, panel_bottom), 13.32, panel_top - panel_bottom,
        boxstyle="round,pad=0.025,rounding_size=0.08",
        facecolor="white", edgecolor="#cbd5e1", linewidth=0.75, zorder=0,
    ))
    ax.text(
        0.52, panel_top - 0.17,
        "B. Color-Coded Amino Acid Sequence (Linkers Highlighted in Black)",
        fontsize=9.0, fontweight="bold", color="#1e293b", va="center",
    )

    font_size = 10.5
    char_width = font_size * 0.602 / 72.0
    for line_index, seq_start in enumerate(range(0, len(sequence), 60)):
        seq_end = min(seq_start + 60, len(sequence))
        line_length = seq_end - seq_start
        displayed_cells = line_length + max(0, (line_length - 1) // 10)
        line_width = displayed_cells * char_width
        line_x = (14.0 - line_width) / 2
        baseline = first_baseline - line_index * row_pitch

        def cell_x(local_index: int) -> float:
            return line_x + (local_index + local_index // 10) * char_width

        # Soft grey patches make linker segments legible without masking residue colors.
        local_index = 0
        while local_index < line_length:
            global_index = seq_start + local_index
            if residue_types[global_index] != "Linker":
                local_index += 1
                continue
            run_start = local_index
            while (
                local_index + 1 < line_length
                and residue_types[seq_start + local_index + 1] == "Linker"
            ):
                local_index += 1
            run_end = local_index
            patch_x = cell_x(run_start) - 0.012
            patch_width = cell_x(run_end) - cell_x(run_start) + char_width + 0.024
            ax.add_patch(FancyBboxPatch(
                (patch_x, baseline - 0.075), patch_width, 0.16,
                boxstyle="round,pad=0.005,rounding_size=0.025",
                facecolor="#e2e8f0", edgecolor="none", linewidth=0, zorder=1,
            ))
            local_index += 1

        first_residue = seq_start + 1
        last_residue = seq_end
        ax.text(
            line_x - 0.20, baseline, str(first_residue),
            fontsize=7.6, fontweight="bold", color="#64748b", ha="right", va="center",
        )
        for local_index in range(line_length):
            if local_index > 0 and local_index % 10 == 0:
                ax.text(
                    cell_x(local_index) - char_width, baseline, " ",
                    fontsize=font_size, family="DejaVu Sans Mono", fontweight="bold",
                    color="#0f172a", va="center",
                )
            component_type = residue_types[seq_start + local_index]
            ax.text(
                cell_x(local_index), baseline, sequence[seq_start + local_index],
                fontsize=font_size, family="DejaVu Sans Mono", fontweight="bold",
                color="#0f172a" if component_type == "Linker" else colors.get(component_type, "#334155"),
                va="center", zorder=2,
            )
        ax.text(
            line_x + line_width + 0.20, baseline, str(last_residue),
            fontsize=7.6, fontweight="bold", color="#64748b", ha="left", va="center",
        )

    # Compact, centered legend strip.
    legend_items = [
        ("Adjuvant", colors["Adjuvant"]),
        ("PADRE", colors["PADRE"]),
        ("CTL Epitopes", colors["MHC-I"]),
        ("HTL Epitopes", colors["MHC-II"]),
        ("B-Cell Epitopes", colors["Linear-B-cell"]),
        ("Linkers (EAAAK / AAY / GPGPG / KK)", colors["Linker"]),
    ]
    legend_font = 7.2
    swatch_w = 0.16
    gap_after_swatch = 0.075
    item_gap = 0.24
    item_widths = [
        swatch_w + gap_after_swatch + len(label) * legend_font / 72.0 * 0.53
        for label, _ in legend_items
    ]
    total_width = sum(item_widths) + item_gap * (len(item_widths) - 1)
    legend_x = (14.0 - total_width) / 2
    legend_y = 0.24
    for (label, color), item_width in zip(legend_items, item_widths):
        ax.add_patch(plt.Rectangle(
            (legend_x, legend_y - 0.045), swatch_w, 0.12,
            facecolor=color, edgecolor=color, linewidth=0.4,
        ))
        ax.text(
            legend_x + swatch_w + gap_after_swatch, legend_y + 0.015,
            label, fontsize=legend_font, color="#334155", va="center",
        )
        legend_x += item_width + item_gap

    png_path.parent.mkdir(parents=True, exist_ok=True)
    svg_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png_path, dpi=300, facecolor="white")
    with plt.rc_context():
        plt.rcParams["svg.fonttype"] = "none"
        fig.savefig(svg_path, format="svg", facecolor="white")
    plt.close(fig)


def export_af3_inputs(
    structures_dir: Path,
    cid: str,
    adj_name: str,
    seq: str,
) -> Tuple[Path, Path]:
    """
    Exports official AlphaFold 3 Server JSON (`step2_5_af3_input.json`) and clean FASTA
    (`step2_5_for_3d_server.fasta`) for zero-cost browser submission.
    """
    structures_dir.mkdir(parents=True, exist_ok=True)
    af3_json_path = structures_dir / "step2_5_af3_input.json"
    fasta_out_path = structures_dir / "step2_5_for_3d_server.fasta"

    af3_payload = [
        {
            "name": f"{cid}_{adj_name}",
            "modelSeeds": [],
            "sequences": [
                {
                    "proteinChain": {
                        "sequence": seq,
                        "count": 1,
                    }
                }
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        }
    ]
    af3_json_path.write_text(json.dumps(af3_payload, indent=2), encoding="utf-8")

    wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
    fasta_out_path.write_text(f">{cid}|adjuvant={adj_name}|len={len(seq)}aa\n{wrapped}\n", encoding="utf-8")
    return af3_json_path, fasta_out_path


def fetch_esmfold_pdb(seq: str, dest_pdb: Path, timeout: int = 180, retries: int = 3) -> Path:
    """Queries the legacy Meta ESMFold API (<= 400 aa; endpoint returned HTTP 410 on 2026-12-21, so this fails fast to export).
    ENG-V2-16: Fails fast on HTTP 404/410 on attempt 1 with zero wasted retries.
    """
    if len(seq) > ESMFOLD_MAX_LEN:
        raise ValueError(
            f"Construct length ({len(seq)} aa) exceeds Meta ESMFold API limit ({ESMFOLD_MAX_LEN} aa). "
            "Use open-license 3D servers (ColabFold / Boltz-1 / Chai-1) and pass --structure-file <path>."
        )

    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                ESMFOLD_API_URL,
                data=seq.encode("utf-8"),
                headers={"Content-Type": "text/plain", "User-Agent": "mesv-bio-skill/2.5"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                pdb_text = resp.read().decode("utf-8", errors="replace")
                if resp.status == 200 and "ATOM" in pdb_text:
                    dest_pdb.parent.mkdir(parents=True, exist_ok=True)
                    dest_pdb.write_text(pdb_text, encoding="utf-8")
                    return dest_pdb
                raise RuntimeError(f"Unexpected HTTP {resp.status} or invalid PDB from ESMFold API.")
        except urllib.error.HTTPError as exc:
            if exc.code in {404, 410}:
                raise ESMFoldDeprecatedError(
                    exc.code,
                    f"Meta ESMFold API returned HTTP {exc.code} (endpoint deprecated/unavailable) on attempt 1.",
                ) from exc
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
        except (urllib.error.URLError, TimeoutError, RuntimeError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"ESMFold API failed after {retries} attempts: {last_err}")


def parse_and_convert_structure(input_path: Path, out_pdb_path: Path) -> Tuple[Any, str]:
    """
    Parses a `.cif`, `.mmcif`, or `.pdb` structure via Biopython.PDB and writes a clean,
    docking-ready PDB to `out_pdb_path`.
    """
    if MMCIFParser is None or PDBParser is None or PDBIO is None:
        raise ImportError(f"Biopython.PDB is required for Step 2.5: {BIOPYTHON_PDB_ERR}")

    if not input_path.exists():
        raise FileNotFoundError(f"Input 3D structure file not found: {input_path}")

    suffix = input_path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        parser = MMCIFParser(QUIET=True)
        src_format = "mmCIF (AlphaFold 3 / PDBx)"
    elif suffix in {".pdb", ".ent"}:
        parser = PDBParser(QUIET=True)
        src_format = "PDB"
    else:
        raise ValueError(f"Unsupported 3D structure format '{suffix}'. Provide .cif, .mmcif, or .pdb.")

    structure = parser.get_structure("MESV", str(input_path))
    models = list(structure.get_models())
    if not models:
        raise RuntimeError(f"No structural models found in {input_path}.")

    # Normalize chain IDs to single-char A, B, ... for strict PDB format compatibility
    model = models[0]
    for idx, chain in enumerate(model.get_chains()):
        if len(str(chain.id)) != 1:
            chain.id = chr(ord("A") + (idx % 26))

    out_pdb_path.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(model)
    io.save(str(out_pdb_path))
    return model, src_format


def resolve_structure_input(
    input_path: Path,
    structures_dir: Path,
) -> Tuple[Path, Optional[Dict[str, Any]]]:
    """Resolve a structure file from a direct path, directory, or AlphaFold 3 ZIP."""
    if not input_path.exists():
        raise FileNotFoundError(f"Input 3D structure path not found: {input_path}")

    if input_path.is_file() and input_path.suffix.lower() == ".zip":
        search_root = structures_dir / "extracted_model"
        if search_root.exists():
            shutil.rmtree(search_root, ignore_errors=True)
        search_root.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(input_path) as archive:
            resolved_root = search_root.resolve()
            for member in archive.infolist():
                member_path = (resolved_root / member.filename).resolve()
                try:
                    member_path.relative_to(resolved_root)
                except ValueError as exc:
                    raise ValueError(
                        f"Unsafe path in structure ZIP archive: {member.filename}"
                    ) from exc
            archive.extractall(resolved_root)
    elif input_path.is_dir():
        search_root = input_path
    elif input_path.is_file():
        if input_path.suffix.lower() not in {".cif", ".mmcif", ".pdb", ".ent"}:
            raise ValueError(
                f"Unsupported structure input '{input_path}'. Provide a .zip archive, "
                "directory, .cif, .mmcif, or .pdb file."
            )
        search_root = input_path.parent
        structure_file = input_path
    else:
        raise ValueError(f"Structure input is neither a file nor a directory: {input_path}")

    if input_path.is_dir() or (input_path.is_file() and input_path.suffix.lower() == ".zip"):
        candidate_files = sorted(
            (
                path
                for path in search_root.rglob("*")
                if path.is_file() and "__MACOSX" not in path.parts
            ),
            key=lambda path: str(path).casefold(),
        )

        def _is_struct(p: Path) -> bool:
            return p.suffix.casefold() in {".cif", ".mmcif", ".pdb"}

        def _is_relaxed(p: Path) -> bool:
            n = p.name.casefold()
            return ("relaxed" in n) and ("unrelaxed" not in n)

        def _is_top_rank(p: Path) -> bool:
            n = p.name.casefold()
            return ("rank_001" in n) or ("model_0" in n)

        # ENG-V2-16: Prefer relaxed over unrelaxed, and rank_001 / model_0 over other ranks
        preferred_groups = (
            [p for p in candidate_files if _is_struct(p) and _is_relaxed(p) and _is_top_rank(p)],
            [p for p in candidate_files if _is_struct(p) and _is_top_rank(p) and "unrelaxed" not in p.name.casefold()],
            [p for p in candidate_files if _is_struct(p) and _is_top_rank(p)],
            [p for p in candidate_files if _is_struct(p) and _is_relaxed(p)],
            [p for p in candidate_files if _is_struct(p)],
        )
        structure_file = next(
            (group[0] for group in preferred_groups if group),
            None,
        )
        if structure_file is None:
            raise FileNotFoundError(
                f"No .cif, .mmcif, or .pdb structure file found under {search_root}."
            )

    confidence_files = sorted(
        (
            path
            for path in search_root.rglob("*summary_confidences_0.json")
            if path.is_file() and "__MACOSX" not in path.parts
        ),
        key=lambda path: str(path).casefold(),
    )
    af3_confidences: Optional[Dict[str, Any]] = None
    if confidence_files:
        confidence_payload = json.loads(confidence_files[0].read_text(encoding="utf-8"))
        if not isinstance(confidence_payload, dict):
            raise ValueError(
                f"AlphaFold 3 confidence summary must contain a JSON object: {confidence_files[0]}"
            )
        keys = ("ptm", "ranking_score", "fraction_disordered", "has_clash")
        af3_confidences = {
            key: confidence_payload[key]
            for key in keys
            if key in confidence_payload
        }

    return structure_file, af3_confidences


def load_optional_pae_matrix(search_root: Path) -> Optional[np.ndarray]:
    """Load optional 2D PAE matrix (Angstroms) from AF3 or ColabFold JSON alongside structure."""
    if not search_root.exists():
        return None
    patterns = (
        "*full_data_0.json",
        "*scores_rank_001*.json",
        "*predicted_aligned_error*.json",
        "*pae*.json",
    )
    for pat in patterns:
        matches = sorted(
            (p for p in search_root.rglob(pat) if p.is_file() and "__MACOSX" not in p.parts),
            key=lambda p: str(p).casefold(),
        )
        for cand in matches:
            try:
                data = json.loads(cand.read_text(encoding="utf-8"))
                if isinstance(data, list) and data and isinstance(data[0], dict):
                    data = data[0]
                if not isinstance(data, dict):
                    continue
                for key in ("pae", "predicted_aligned_error"):
                    val = data.get(key)
                    if isinstance(val, list) and val and isinstance(val[0], list):
                        arr = np.asarray(val, dtype=float)
                        if arr.ndim == 2 and arr.shape[0] == arr.shape[1]:
                            return arr
            except Exception:
                continue
    return None


def verify_structure_sequence_match(model: Any, expected_seq: str) -> str:
    """ENG-V2-16: Verify exact residue count and sequence match between 3D model and target construct."""
    aa_chars: List[str] = []
    for chain in model.get_chains():
        for res in chain.get_residues():
            if res.id[0] != " " or "CA" not in res:
                continue
            rname = str(res.get_resname()).strip().upper()
            aa_chars.append(AA3_TO_AA1.get(rname, "X"))
    model_seq = "".join(aa_chars)
    exp = re.sub(r"\s+", "", expected_seq).upper()
    if len(model_seq) != len(exp):
        raise ValueError(
            f"Ingested 3D structure residue count ({len(model_seq)} aa) does not match target construct "
            f"sequence length ({len(exp)} aa)."
        )
    if model_seq != exp:
        mismatches = [
            f"pos {i+1}: model={m} vs expected={e}"
            for i, (m, e) in enumerate(zip(model_seq, exp))
            if m != e
        ]
        preview = "; ".join(mismatches[:5])
        raise ValueError(
            f"Ingested 3D structure sequence does not match target construct ({len(mismatches)} mismatch(es): {preview})."
        )
    return model_seq


def analyze_structure_ramachandran_and_plddt(
    model: Any,
    structure_source: str = "unknown",
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """
    Computes exact (phi, psi) angles, 4-region Ramachandran classification, pLDDT confidence
    statistics, and non-adjacent CA-CA steric clash count.

    B-06: the CA B-factor column is read as pLDDT only when `structure_source`
    is a predictor that encodes pLDDT there (PLDDT_BFACTOR_SOURCES). For any
    other source (experimental / refined / other_open / unknown) per-residue
    pLDDT is None and the summary pLDDT statistics are null with an explicit
    plddt_status -- a crystallographic B-factor is not a confidence score.
    The raw B-factor is still reported per residue as `ca_bfactor`.
    """
    ppb = PPBuilder()
    peptides = ppb.build_peptides(model)
    if not peptides:
        raise RuntimeError("Biopython PPBuilder could not extract any polypeptide chain from the structure.")

    # Collect all residues across polypeptide segments
    residue_rows: List[Dict[str, Any]] = []
    ca_coords: List[Tuple[int, np.ndarray]] = []
    raw_bfactors: List[float] = []

    for pp in peptides:
        phi_psi_list = pp.get_phi_psi_list()
        for res, (phi_rad, psi_rad) in zip(pp, phi_psi_list):
            res_name = str(res.get_resname()).strip().upper()
            res_seq = int(res.id[1])
            chain_id = str(res.get_parent().id)

            ca_atom = res["CA"] if "CA" in res else None
            bfactor = float(ca_atom.get_bfactor()) if ca_atom is not None else 0.0
            raw_bfactors.append(bfactor)
            if ca_atom is not None:
                ca_coords.append((res_seq, ca_atom.get_coord()))

            phi_deg = round(math.degrees(phi_rad), 2) if phi_rad is not None else None
            psi_deg = round(math.degrees(psi_rad), 2) if psi_rad is not None else None

            is_end = (phi_deg is None) or (psi_deg is None)
            if is_end:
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
                    "ca_bfactor": round(bfactor, 2),
                    "plddt_raw": bfactor,
                }
            )

    # B-06: B-factor -> pLDDT only for known pLDDT-encoding predictors.
    if structure_source in PLDDT_BFACTOR_SOURCES:
        # Normalize pLDDT to 0-100 scale if model stored 0-1 (e.g., some ESMFold outputs)
        max_b = max(raw_bfactors) if raw_bfactors else 0.0
        min_b = min(raw_bfactors) if raw_bfactors else 0.0
        scale_100 = 100.0 if (0.0 < max_b <= 1.05) else 1.0
        if min_b < 0.0 or max_b * scale_100 > 100.0:
            # Out-of-range values cannot be pLDDT on either scale; fail closed
            # to null rather than clamping/fabricating a confidence score.
            plddt_status = "invalid_bfactor_range_for_declared_predictor"
            for r in residue_rows:
                r.pop("plddt_raw")
                r["plddt"] = None
        else:
            plddt_status = "available"
            for r in residue_rows:
                r["plddt"] = round(float(r.pop("plddt_raw")) * scale_100, 2)
    else:
        plddt_status = f"not_applicable_source_{structure_source}"
        for r in residue_rows:
            r.pop("plddt_raw")
            r["plddt"] = None

    # Use the standard internal Non-Gly, Non-Pro denominator.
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

    # Steric clash check: non-adjacent CA-CA < 2.0 A
    clash_count = 0
    for i in range(len(ca_coords)):
        seq_i, coord_i = ca_coords[i]
        for j in range(i + 2, len(ca_coords)):
            seq_j, coord_j = ca_coords[j]
            if abs(seq_j - seq_i) < 2:
                continue
            dist = float(np.linalg.norm(coord_i - coord_j))
            if dist < 2.0:
                clash_count += 1

    # Null (not 0) when pLDDT is not applicable: downstream gates must see
    # "no confidence evidence", not a fabricated low/high score.
    plddt_vals = [float(r["plddt"]) for r in residue_rows if r["plddt"] is not None]
    mean_plddt = round(float(np.mean(plddt_vals)), 2) if plddt_vals else None
    median_plddt = round(float(np.median(plddt_vals)), 2) if plddt_vals else None
    pct_plddt_ge_70 = (
        _pct(sum(1 for v in plddt_vals if v >= 70.0), len(plddt_vals)) if plddt_vals else None
    )

    # Secondary structure content from (phi, psi) backbone dihedral angles
    ss_counts = {"Helix": 0, "Sheet": 0, "Coil": 0}
    for r in residue_rows:
        phi_v = r["phi_deg"]
        psi_v = r["psi_deg"]
        if phi_v == "" or psi_v == "":
            ss_label = "Coil"
        else:
            phi_f, psi_f = float(phi_v), float(psi_v)
            if (-140.0 <= phi_f <= -30.0 and -70.0 <= psi_f <= 30.0) or (
                35.0 <= phi_f <= 95.0 and -10.0 <= psi_f <= 85.0
            ):
                ss_label = "Helix"
            elif -180.0 <= phi_f <= -50.0 and (psi_f >= 80.0 or psi_f <= -150.0):
                ss_label = "Sheet"
            else:
                ss_label = "Coil"
        r["secondary_structure"] = ss_label
        ss_counts[ss_label] += 1

    n_tot = len(residue_rows)
    helix_pct = _pct(ss_counts["Helix"], n_tot)
    sheet_pct = _pct(ss_counts["Sheet"], n_tot)
    coil_pct = round(max(0.0, 100.0 - helix_pct - sheet_pct), 2) if n_tot > 0 else 0.0

    fav_pct = _pct(n_fav, n_eval)
    add_pct = _pct(n_add, n_eval)
    gen_pct = _pct(n_gen, n_eval)
    dis_pct = _pct(n_dis, n_eval)
    fav_plus_add_pct = round(fav_pct + add_pct, 2)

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
        "favoured_plus_allowed_pct": fav_plus_add_pct,
        "helix_pct": helix_pct,
        "sheet_pct": sheet_pct,
        "coil_pct": coil_pct,
        "ca_steric_clashes": clash_count,
        "plddt_status": plddt_status,
        "mean_plddt": mean_plddt,
        "median_plddt": median_plddt,
        "pct_residues_plddt_ge_70": pct_plddt_ge_70,
    }
    return residue_rows, stats


def predict_discontinuous_bcell_patches(
    model: Any,
    min_sasa: float = 25.0,
    min_pi: float = 0.50,
    cluster_dist_a: float = 6.0,
    min_patch_size: int = 3,
    plddt_by_res: Optional[Dict[int, float]] = None,
    min_plddt: float = 70.0,
    pae_matrix: Optional[np.ndarray] = None,
    max_pae: float = 10.0,
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """
    ElliPro-style 3D conformational (discontinuous) B-cell surface patch prediction:
      1. Compute per-residue SASA via Bio.PDB.SASA.ShrakeRupley.
      2. Compute 3D covariance-ellipsoid Mahalanobis distance percentile rank (Protrusion Index PI in [0, 1]).
      3. BIO-V2-24: Restrict candidate residues strictly to pLDDT >= 70.0 (and pairwise PAE < 10.0 A if available).
      4. Cluster exposed protruding confident residues (SASA >= 25 A^2, PI >= 0.50, pLDDT >= 70) within CA-CA <= 6.0 A.
    """
    if ShrakeRupley is None:
        raise ImportError(f"Bio.PDB.SASA.ShrakeRupley is required: {BIOPYTHON_PDB_ERR}")

    sr = ShrakeRupley()
    sr.compute(model, level="R")

    residues_info: List[Dict[str, Any]] = []
    ca_coords: List[np.ndarray] = []
    raw_bfacs: List[float] = []
    for chain in model.get_chains():
        cid = str(chain.id).strip()
        for res in chain.get_residues():
            if res.id[0] != " " or "CA" not in res:
                continue
            coord = np.asarray(res["CA"].get_coord(), dtype=float)
            sasa = float(getattr(res, "sasa", 0.0) or 0.0)
            bfac = float(res["CA"].get_bfactor())
            raw_bfacs.append(bfac)
            residues_info.append(
                {
                    "chain": cid,
                    "resnum": int(res.id[1]),
                    "res_idx": len(residues_info),
                    "resname": str(res.get_resname()).strip().upper(),
                    "coord": coord,
                    "sasa": sasa,
                    "bfac_raw": bfac,
                }
            )
            ca_coords.append(coord)

    # B-06: never fall back to the raw B-factor column as pLDDT. When no
    # pLDDT map is supplied (unknown/experimental/refined source) no residue
    # passes the confidence filter, so no patch can be labelled VALID.
    for info in residues_info:
        if plddt_by_res is not None and info["resnum"] in plddt_by_res:
            info["plddt"] = float(plddt_by_res[info["resnum"]])
        else:
            info["plddt"] = None

    if len(ca_coords) < 4:
        return [], {
            "patch_count": 0,
            "total_patch_residues": 0,
            "top_patch_score": 0.0,
            "top_patch_size": 0,
            "plddt_filter_threshold": min_plddt,
            "plddt_filter_applied": plddt_by_res is not None,
            "pae_filter_applied": pae_matrix is not None,
        }

    pts = np.asarray(ca_coords, dtype=float)
    center = np.mean(pts, axis=0)
    centered = pts - center
    cov = np.cov(centered, rowvar=False) + np.eye(3) * 1e-6
    inv_cov = np.linalg.inv(cov)
    m_dists = np.sqrt(np.einsum("ij,jk,ik->i", centered, inv_cov, centered))

    order = np.argsort(m_dists)
    ranks = np.empty_like(order, dtype=float)
    n_pts = len(m_dists)
    for r_idx, orig_idx in enumerate(order):
        ranks[orig_idx] = (r_idx + 1) / float(n_pts)

    exposed: List[Dict[str, Any]] = []
    for idx, info in enumerate(residues_info):
        pi_val = float(ranks[idx])
        info["pi"] = pi_val
        if (
            info["sasa"] >= min_sasa
            and pi_val >= min_pi
            and info["plddt"] is not None
            and info["plddt"] >= min_plddt
        ):
            exposed.append(info)

    if not exposed:
        return [], {
            "patch_count": 0,
            "total_patch_residues": 0,
            "top_patch_score": 0.0,
            "top_patch_size": 0,
            "plddt_filter_threshold": min_plddt,
            "plddt_filter_applied": plddt_by_res is not None,
            "pae_filter_applied": pae_matrix is not None,
        }

    # Single-linkage clustering within CA-CA <= cluster_dist_a (and PAE < max_pae if available)
    n_exp = len(exposed)
    visited = [False] * n_exp
    exp_coords = np.asarray([e["coord"] for e in exposed], dtype=float)
    clusters: List[List[Dict[str, Any]]] = []
    pae_valid = pae_matrix is not None and pae_matrix.shape[0] >= len(residues_info)

    for i in range(n_exp):
        if visited[i]:
            continue
        queue = [i]
        visited[i] = True
        comp: List[Dict[str, Any]] = []
        while queue:
            cur = queue.pop()
            comp.append(exposed[cur])
            dists = np.linalg.norm(exp_coords - exp_coords[cur], axis=1)
            for j in np.where(dists <= cluster_dist_a)[0]:
                j_int = int(j)
                if not visited[j_int]:
                    if pae_valid:
                        ri = exposed[cur]["res_idx"]
                        rj = exposed[j_int]["res_idx"]
                        if max(float(pae_matrix[ri, rj]), float(pae_matrix[rj, ri])) >= max_pae:
                            continue
                    visited[j_int] = True
                    queue.append(j_int)
        if len(comp) >= min_patch_size:
            clusters.append(comp)

    patch_rows: List[Dict[str, Any]] = []
    clusters.sort(key=lambda cl: (-float(np.mean([x["pi"] for x in cl])), -len(cl)))
    for idx, cl in enumerate(clusters, start=1):
        cl_sorted = sorted(cl, key=lambda x: (x["chain"], x["resnum"]))
        pis = [x["pi"] for x in cl_sorted]
        sasas = [x["sasa"] for x in cl_sorted]
        res_labels = ";".join(f"{x['chain']}:{x['resname'].title()}{x['resnum']}" for x in cl_sorted)
        patch_rows.append(
            {
                "patch_id": f"Patch_{idx}",
                "residue_count": len(cl_sorted),
                "mean_protrusion_index": round(float(np.mean(pis)), 4),
                "max_protrusion_index": round(float(np.max(pis)), 4),
                "mean_sasa_a2": round(float(np.mean(sasas)), 2),
                "residues": res_labels,
            }
        )

    summary = {
        "patch_count": len(patch_rows),
        "total_patch_residues": sum(r["residue_count"] for r in patch_rows),
        "top_patch_score": patch_rows[0]["mean_protrusion_index"] if patch_rows else 0.0,
        "top_patch_size": patch_rows[0]["residue_count"] if patch_rows else 0,
        "plddt_filter_threshold": min_plddt,
        "plddt_filter_applied": plddt_by_res is not None,
        "pae_filter_applied": pae_valid,
    }
    return patch_rows, summary


def scan_disulfide_candidates(
    model: Any,
    min_seq_sep: int = 6,
    plddt_by_res: Optional[Dict[int, float]] = None,
    min_plddt: float = 70.0,
    pae_matrix: Optional[np.ndarray] = None,
    max_pae: float = 10.0,
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """
    Scan non-adjacent non-Cys residue pairs (|seq_j - seq_i| >= 6) for disulfide engineering
    geometry: CB-CB distance 3.0-5.5 A (and CA-CA <= 7.5 A), or CA-CA 4.0-6.5 A for Gly.
    BIO-V2-24: Strictly restricted to residues with pLDDT >= 70.0 (and PAE < 10.0 A if available).
    """
    res_list: List[Dict[str, Any]] = []
    raw_bfacs: List[float] = []
    idx_counter = 0
    for chain in model.get_chains():
        cid = str(chain.id).strip()
        for res in chain.get_residues():
            if res.id[0] != " " or "CA" not in res:
                continue
            cur_idx = idx_counter
            idx_counter += 1
            rname = str(res.get_resname()).strip().upper()
            bfac = float(res["CA"].get_bfactor())
            raw_bfacs.append(bfac)
            if rname == "CYS":
                continue
            ca_c = np.asarray(res["CA"].get_coord(), dtype=float)
            cb_c = np.asarray(res["CB"].get_coord(), dtype=float) if "CB" in res else None
            res_list.append(
                {
                    "chain": cid,
                    "resnum": int(res.id[1]),
                    "res_idx": cur_idx,
                    "resname": rname,
                    "ca": ca_c,
                    "cb": cb_c,
                    "bfac_raw": bfac,
                }
            )

    # B-06: no B-factor-as-pLDDT fallback (see predict_discontinuous_bcell_patches).
    confident_res: List[Dict[str, Any]] = []
    for r in res_list:
        if plddt_by_res is None or r["resnum"] not in plddt_by_res:
            continue
        pl = float(plddt_by_res[r["resnum"]])
        if pl >= min_plddt:
            r["plddt"] = pl
            confident_res.append(r)

    pae_valid = pae_matrix is not None and pae_matrix.shape[0] >= idx_counter
    candidates: List[Dict[str, Any]] = []
    for i in range(len(confident_res)):
        r1 = confident_res[i]
        for j in range(i + 1, len(confident_res)):
            r2 = confident_res[j]
            if r1["chain"] == r2["chain"] and abs(r2["resnum"] - r1["resnum"]) < min_seq_sep:
                continue
            if pae_valid:
                ri, rj = r1["res_idx"], r2["res_idx"]
                if max(float(pae_matrix[ri, rj]), float(pae_matrix[rj, ri])) >= max_pae:
                    continue
            ca_dist = float(np.linalg.norm(r1["ca"] - r2["ca"]))
            if r1["cb"] is not None and r2["cb"] is not None:
                cb_dist = float(np.linalg.norm(r1["cb"] - r2["cb"]))
                if 3.0 <= cb_dist <= 5.5 and ca_dist <= 7.5:
                    grade = "IDEAL" if 3.4 <= cb_dist <= 4.8 else "ACCEPTABLE"
                    candidates.append(
                        {
                            "pair_id": "",
                            "res1": f"{r1['chain']}:{r1['resname'].title()}{r1['resnum']}",
                            "res2": f"{r2['chain']}:{r2['resname'].title()}{r2['resnum']}",
                            "seq_separation": abs(r2["resnum"] - r1["resnum"]) if r1["chain"] == r2["chain"] else -1,
                            "ca_ca_dist_a": round(ca_dist, 2),
                            "cb_cb_dist_a": round(cb_dist, 2),
                            "geometry_grade": grade,
                        }
                    )
            elif r1["resname"] == "GLY" or r2["resname"] == "GLY":
                if 4.0 <= ca_dist <= 6.5:
                    candidates.append(
                        {
                            "pair_id": "",
                            "res1": f"{r1['chain']}:{r1['resname'].title()}{r1['resnum']}",
                            "res2": f"{r2['chain']}:{r2['resname'].title()}{r2['resnum']}",
                            "seq_separation": abs(r2["resnum"] - r1["resnum"]) if r1["chain"] == r2["chain"] else -1,
                            "ca_ca_dist_a": round(ca_dist, 2),
                            "cb_cb_dist_a": "",
                            "geometry_grade": "GLY_CA_ACCEPTABLE",
                        }
                    )

    candidates.sort(
        key=lambda c: (
            0 if c["geometry_grade"] == "IDEAL" else 1,
            float(c["cb_cb_dist_a"]) if c["cb_cb_dist_a"] != "" else float(c["ca_ca_dist_a"]),
        )
    )
    for idx, c in enumerate(candidates, start=1):
        c["pair_id"] = f"DS_{idx}"

    summary = {
        "candidate_pairs_count": len(candidates),
        "ideal_pairs_count": sum(1 for c in candidates if c["geometry_grade"] == "IDEAL"),
        "plddt_filter_threshold": min_plddt,
        "plddt_filter_applied": plddt_by_res is not None,
        "pae_filter_applied": pae_valid,
    }
    return candidates, summary


def generate_structure_validation_figure(
    fig_path: Path,
    cid: str,
    adj_name: str,
    residue_rows: Sequence[Dict[str, Any]],
    stats: Dict[str, Any],
) -> None:
    if plt is None or ListedColormap is None or Patch is None:
        return

    fig, axes = plt.subplots(1, 2, figsize=(14.4, 6.4), dpi=300)

    # --- Panel A: Ramachandran Plot ---
    ax0 = axes[0]
    # 0=White (Disallowed), 1=Light Beige (Generously Allowed), 2=Yellow (Allowed), 3=Red (Most Favoured)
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

    # Ramachandran region labels
    for lbl, lx, ly in [
        ("B", -115, 135),
        ("A", -80, -25),
        ("L", 62, 38),
        ("b", -168, 120),
        ("a", -150, -35),
        ("l", 85, 65),
    ]:
        ax0.text(lx, ly, lbl, fontsize=9.5, fontweight="bold", color="#7f1d1d" if lbl.isupper() else "#713f12", alpha=0.75, ha="center", va="center", zorder=1)

    # Plot points by class
    non_gp_ok = [r for r in residue_rows if r["residue_class"] == "Non-Gly/Non-Pro" and r["region_code"] > 0]
    non_gp_out = [r for r in residue_rows if r["residue_class"] == "Non-Gly/Non-Pro" and r["region_code"] == 0]
    gly_pts = [r for r in residue_rows if r["residue_class"] == "Glycine" and r["phi_deg"] != ""]
    pro_pts = [r for r in residue_rows if r["residue_class"] == "Proline" and r["phi_deg"] != ""]

    if non_gp_ok:
        ax0.scatter(
            [r["phi_deg"] for r in non_gp_ok],
            [r["psi_deg"] for r in non_gp_ok],
            s=11,
            c="#0f172a",
            marker="s",
            linewidths=0.0,
            alpha=0.85,
            label="Non-Gly/Pro",
            zorder=3,
        )
    if pro_pts:
        ax0.scatter(
            [r["phi_deg"] for r in pro_pts],
            [r["psi_deg"] for r in pro_pts],
            s=13,
            c="#334155",
            marker="D",
            linewidths=0.0,
            alpha=0.85,
            label="Proline",
            zorder=3,
        )
    if gly_pts:
        ax0.scatter(
            [r["phi_deg"] for r in gly_pts],
            [r["psi_deg"] for r in gly_pts],
            s=18,
            c="#1e293b",
            marker="^",
            linewidths=0.0,
            alpha=0.85,
            label="Glycine",
            zorder=3,
        )
    if non_gp_out:
        ax0.scatter(
            [r["phi_deg"] for r in non_gp_out],
            [r["psi_deg"] for r in non_gp_out],
            s=26,
            c="#dc2626",
            edgecolors="#0f172a",
            linewidths=0.6,
            marker="s",
            label=f"Outliers (n={len(non_gp_out)})",
            zorder=4,
        )
        # Place labels in data coordinates so nearby outlier callouts do not collide.
        placed_label_positions: List[Tuple[float, float]] = []
        sorted_outliers = sorted(
            non_gp_out[:8],
            key=lambda row: (float(row["psi_deg"]), float(row["phi_deg"])),
        )
        for r in sorted_outliers:
            phi_deg = float(r["phi_deg"])
            psi_deg = float(r["psi_deg"])
            label_position: Optional[Tuple[float, float]] = None
            for ring in range(1, 13):
                offsets = [
                    (0, 14 * ring),
                    (0, -14 * ring),
                    (38 * ring, 0),
                    (-38 * ring, 0),
                    (38 * ring, 14 * ring),
                    (-38 * ring, 14 * ring),
                    (38 * ring, -14 * ring),
                    (-38 * ring, -14 * ring),
                ]
                for dx, dy in offsets:
                    candidate = (phi_deg + dx, psi_deg + dy)
                    if not (-170 <= candidate[0] <= 170 and -170 <= candidate[1] <= 170):
                        continue
                    if all(
                        abs(candidate[0] - placed_x) >= 38
                        or abs(candidate[1] - placed_y) >= 14
                        for placed_x, placed_y in placed_label_positions
                    ):
                        label_position = candidate
                        break
                if label_position is not None:
                    break

            if label_position is None:
                grid_candidates = [
                    (x, y)
                    for x in range(-160, 161, 40)
                    for y in range(-160, 161, 20)
                ]
                grid_candidates.sort(
                    key=lambda pos: ((pos[0] - phi_deg) / 38) ** 2
                    + ((pos[1] - psi_deg) / 14) ** 2
                )
                label_position = next(
                    (
                        candidate
                        for candidate in grid_candidates
                        if all(
                            abs(candidate[0] - placed_x) >= 38
                            or abs(candidate[1] - placed_y) >= 14
                            for placed_x, placed_y in placed_label_positions
                        )
                    ),
                    None,
                )
            if label_position is None:
                raise RuntimeError("Could not place non-overlapping Ramachandran outlier labels.")
            placed_label_positions.append(label_position)
            ax0.annotate(
                f"{r['residue_name'].title()} {r['residue_number']}",
                xy=(phi_deg, psi_deg),
                xytext=label_position,
                textcoords="data",
                fontsize=6.8,
                color="#991b1b",
                fontweight="bold",
                zorder=5,
                arrowprops=dict(
                    arrowstyle="-",
                    color="#991b1b",
                    lw=0.65,
                    alpha=0.75,
                ),
            )

    ax0.axhline(0, color="#475569", linewidth=0.7, linestyle="-", alpha=0.6)
    ax0.axvline(0, color="#475569", linewidth=0.7, linestyle="-", alpha=0.6)
    ax0.set_xlim(-180, 180)
    ax0.set_ylim(-180, 180)
    ax0.set_xticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_yticks([-180, -120, -60, 0, 60, 120, 180])
    ax0.set_xlabel("Phi (degrees)")
    ax0.set_ylabel("Psi (degrees)")
    ax0.set_title(f"A. Ramachandran Plot ({cid})")
    ax0.grid(True, linestyle=":", alpha=0.35, color="#64748b")

    stats_txt = (
        f"Most Favoured: {stats['most_favoured_pct']:.1f}% ({stats['most_favoured_count']})\n"
        f"Add. Allowed: {stats['additional_allowed_pct']:.1f}% ({stats['additional_allowed_count']})\n"
        f"Gen. Allowed: {stats['generously_allowed_pct']:.1f}% ({stats['generously_allowed_count']})\n"
        f"Disallowed: {stats['disallowed_pct']:.1f}% ({stats['disallowed_count']})\n"
        f"Eval={stats['non_gly_non_pro_evaluated']} | Gly={stats['glycine_residues']} | Pro={stats['proline_residues']}"
    )
    ax0.text(
        0.98,
        0.02,
        stats_txt,
        transform=ax0.transAxes,
        fontsize=7.3,
        va="bottom",
        ha="right",
        bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#94a3b8", alpha=0.93),
        zorder=6,
    )

    # --- Panel B: Per-Residue pLDDT Confidence Profile ---
    ax1 = axes[1]
    res_nums = [int(r["residue_number"]) for r in residue_rows]

    ax1.axhspan(90, 100, color="#1d4ed8", alpha=0.10, label="Very High (>90)")
    ax1.axhspan(70, 90, color="#0ea5e9", alpha=0.10, label="Confident (70-90)")
    ax1.axhspan(50, 70, color="#facc15", alpha=0.12, label="Low (50-70)")
    ax1.axhspan(0, 50, color="#f97316", alpha=0.12, label="Very Low (<50)")

    if stats.get("mean_plddt") is None:
        # B-06: do not plot B-factors dressed as pLDDT for non-predictor sources.
        ax1.text(
            0.5, 0.5,
            "pLDDT not applicable\n"
            f"({stats.get('plddt_status', 'source does not encode pLDDT')})\n"
            "B-factor column is not a confidence score for this source.",
            transform=ax1.transAxes, ha="center", va="center", fontsize=10,
            color="#991b1b", fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.5", fc="white", ec="#991b1b", alpha=0.95),
        )
    else:
        plddts = [float(r["plddt"]) for r in residue_rows]
        ax1.plot(res_nums, plddts, color="#0f766e", linewidth=1.35, zorder=3)
        ax1.axhline(stats["mean_plddt"], color="#0f172a", linestyle="--", linewidth=1.1, label=f"Mean pLDDT ({stats['mean_plddt']:.1f})")

    ax1.set_xlim(min(res_nums), max(res_nums))
    ax1.set_ylim(0, 103)
    ax1.set_xlabel("Residue Position (N-terminus -> C-terminus)")
    ax1.set_ylabel("pLDDT Confidence Score (0-100)")
    ax1.set_title(f"B. 3D Model Confidence Profile ({cid} - {adj_name})")
    ax1.legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=7.8, loc="lower right", ncol=2)
    ax1.grid(True, linestyle="--", alpha=0.35)

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def classify_4tier_fold_status(
    mean_plddt: Optional[float],
    ptm: Optional[float],
    disordered_fraction: Optional[float],
    ramachandran_favored: float,
    ca_clashes: int,
    construct_len: Optional[int] = None,
    assembly_mode: Optional[str] = None,
    disallowed_pct: float = 0.0,
    min_favoured_pct: float = 85.0,
) -> Tuple[str, str]:
    """
    Exhaustive 4-tier fold_status classification (zero dead zone):
      1. FAIL_LOW_CONFIDENCE_FOLD
      2. PASS
      3. CONDITIONAL_REFINABLE
      4. WARN_FLEXIBLE_CHIMERA
    BIO-V2-25: Dynamic failure recommendation when construct is already <= 400 aa and merged_consensus.

    B-06 fail-closed geometry gate: Ramachandran stereochemistry is a hard
    gate, not a warning. Favoured < 50% or disallowed > 10% FAILs outright
    (see threshold rationale at GEOMETRY_FAIL_* constants: a real folded
    protein is typically >90% favoured / <2% disallowed by PROCHECK, and
    this script's broad rectangular grid already flatters those numbers).
    A high pLDDT cannot rescue impossible geometry, and --min-favoured-pct
    (wired into PASS below, floored at PASS_MIN_FAVOURED_FLOOR_PCT) cannot
    waive the absolute FAIL floor. The conditional tier is reserved for
    genuinely borderline geometry (favoured >= 70%, disallowed <= 5%);
    poorer geometry that is not outright FAIL is WARN_FLEXIBLE_CHIMERA,
    which downstream docking blocks by default.

    Null pLDDT (experimental/refined/unknown source, B-factor column is not
    a confidence score) is treated as absent evidence: it neither FAILs
    good geometry as if it were 0 nor PASSes as if it were 100 -- the fold
    is capped at CONDITIONAL_REFINABLE until a pLDDT-encoding predictor
    model (or equivalent confidence evidence) is supplied.
    """
    already_compact = (construct_len is not None and construct_len <= 400) and (
        str(assembly_mode or "").strip().lower() == "merged_consensus"
    )
    geometry_fail = (
        ramachandran_favored < GEOMETRY_FAIL_MAX_FAVOURED_PCT
        or disallowed_pct > GEOMETRY_FAIL_MAX_DISALLOWED_PCT
    )
    confidence_fail = (
        (mean_plddt is not None and mean_plddt < 50.0)
        or (ptm is not None and ptm < 0.35)
        or (disordered_fraction is not None and disordered_fraction > 0.55)
    )
    if geometry_fail or confidence_fail:
        reasons = []
        if geometry_fail:
            reasons.append(
                f"severe Ramachandran geometry violation (most-favoured "
                f"{ramachandran_favored:.2f}%, disallowed {disallowed_pct:.2f}%; "
                f"FAIL floor is favoured < {GEOMETRY_FAIL_MAX_FAVOURED_PCT:.0f}% or "
                f"disallowed > {GEOMETRY_FAIL_MAX_DISALLOWED_PCT:.0f}%, vs >90% / <2% "
                f"for a typical folded protein)"
            )
        if confidence_fail:
            reasons.append(
                f"low fold confidence (mean pLDDT={mean_plddt}, pTM={ptm}, "
                f"disordered_fraction={disordered_fraction})"
            )
        reason_text = "; ".join(reasons)
        if already_compact:
            rec = (
                f"FAIL: {reason_text}. Do NOT run GalaxyRefine on this model. Construct is "
                "already <= 400 aa and uses merged_consensus; recommend folded carrier/scaffold "
                "grafting (e.g., ferritin/VLP/carrier display) or adjuvant-domain-only docking "
                "rather than further sequence compaction. Docking and both NMA modes are hard-blocked."
            )
        else:
            rec = (
                f"FAIL: {reason_text}. Do NOT run GalaxyRefine on this model. Re-predict the "
                "structure with a validated predictor, shorten construct (<= 400 aa), use "
                "merged_consensus, or redesign linkers/adjuvant. Docking and both NMA modes "
                "are hard-blocked."
            )
        return ("FAIL_LOW_CONFIDENCE_FOLD", rec)

    # --min-favoured-pct gates PASS (floored so it cannot waive stereochemistry).
    pass_favoured_threshold = max(float(min_favoured_pct), PASS_MIN_FAVOURED_FLOOR_PCT)
    if (
        mean_plddt is not None
        and mean_plddt >= 70.0
        and (ptm is None or ptm >= 0.50)
        and (disordered_fraction is None or disordered_fraction <= 0.40)
        and ramachandran_favored >= pass_favoured_threshold
        and disallowed_pct <= PASS_MAX_DISALLOWED_PCT
        and ca_clashes == 0
    ):
        return (
            "PASS",
            "High-confidence fold meeting all Ramachandran, pLDDT, pTM, and clash criteria; "
            "cleared for downstream docking and NMA.",
        )

    borderline_geometry = (
        ramachandran_favored >= CONDITIONAL_MIN_FAVOURED_PCT
        and disallowed_pct <= CONDITIONAL_MAX_DISALLOWED_PCT
    )
    if borderline_geometry and (ptm is None or ptm >= 0.40) and (
        disordered_fraction is None or disordered_fraction <= 0.50
    ):
        if mean_plddt is None:
            return (
                "CONDITIONAL_REFINABLE",
                "CONDITIONAL_FOLD_WARNING: Geometry is acceptable but no pLDDT confidence "
                "evidence is available for this structure source (B-factor column is not "
                "pLDDT), so the fold is capped at conditional and cannot PASS. Permits "
                "local refinement and downstream docking/NMA only with explicit caveat; "
                "supply a pLDDT-encoding predictor model for a PASS-grade assessment.",
            )
        if mean_plddt >= 60.0:
            return (
                "CONDITIONAL_REFINABLE",
                "CONDITIONAL_FOLD_WARNING: Borderline fold metrics; permits local refinement "
                "(GalaxyRefine) and downstream docking/NMA with explicit confidence caveat.",
            )
    if already_compact:
        flex_rec = (
            "Flexible chimera / poor geometry (already <= 400 aa / merged_consensus); consider "
            "folded carrier/scaffold grafting or adjuvant-domain-only docking. Docking is "
            "blocked by default unless --force-dock-flexible is passed."
        )
    else:
        flex_rec = (
            "Flexible chimera / poor geometry; recommend compaction / merged_consensus or "
            "re-prediction. Docking is blocked by default unless --force-dock-flexible is passed."
        )
    return ("WARN_FLEXIBLE_CHIMERA", flex_rec)


def compute_domain_plddt_breakdown(
    residue_rows: Sequence[Dict[str, Any]],
    components: Sequence[Dict[str, Any]],
) -> Dict[str, Any]:
    """BIO-V2-25: Compute domain-split adjuvant_mean_plddt vs epitope_core_mean_plddt.

    B-06: residues with null pLDDT (non-predictor source) contribute nothing,
    so both domain means are null rather than B-factor averages.
    """
    plddt_by_pos = {
        int(r["residue_number"]): float(r["plddt"])
        for r in residue_rows
        if r.get("plddt") is not None
    }
    adj_vals: List[float] = []
    core_vals: List[float] = []
    adj_span = ""
    core_span = ""
    adj_bounds: List[Tuple[int, int]] = []
    core_bounds: List[Tuple[int, int]] = []

    for blk in components:
        ctype = str(blk.get("component_type") or "")
        s = int(blk.get("start_aa", 0))
        e = int(blk.get("end_aa", 0))
        if ctype == "Adjuvant":
            adj_bounds.append((s, e))
            for pos in range(s, e + 1):
                if pos in plddt_by_pos:
                    adj_vals.append(plddt_by_pos[pos])
        elif ctype in {"PADRE", "MHC-I", "MHC-II", "Linear-B-cell", "Linker"}:
            # Exclude adjuvant linker from epitope core if it precedes PADRE/epitopes; include epitope core
            if ctype != "Linker" or core_bounds:
                core_bounds.append((s, e))
                for pos in range(s, e + 1):
                    if pos in plddt_by_pos:
                        core_vals.append(plddt_by_pos[pos])

    if adj_bounds:
        adj_span = f"{min(x[0] for x in adj_bounds)}-{max(x[1] for x in adj_bounds)}"
    if core_bounds:
        core_span = f"{min(x[0] for x in core_bounds)}-{max(x[1] for x in core_bounds)}"

    return {
        "adjuvant_mean_plddt": round(float(np.mean(adj_vals)), 2) if adj_vals else None,
        "adjuvant_residue_span": adj_span,
        "adjuvant_residue_count": len(adj_vals),
        "epitope_core_mean_plddt": round(float(np.mean(core_vals)), 2) if core_vals else None,
        "epitope_core_residue_span": core_span,
        "epitope_core_residue_count": len(core_vals),
    }


def infer_structure_source(
    explicit_source: Optional[str],
    used_esmfold: bool,
    structure_input: Path,
    af3_confidences: Optional[Dict[str, Any]],
    archive_hint_names: Sequence[str] = (),
) -> str:
    """Resolve structure provenance, fail-closed (B-06).

    Explicit --structure-source always wins. Auto-detection requires
    unambiguous server artefacts: an AlphaFold3 `*_summary_confidences_0.json`
    payload, the AF3 Server download naming `fold_<job>_model_<n>.cif`,
    ColabFold `*_rank_001_alphafold2*` / `*_unrelaxed_rank_001*` naming, or
    an explicit predictor token (colabfold/boltz/chai/esmfold) in the file or
    archive name. A generic filename (``model.pdb``, ``fold_construct.pdb``,
    ``structure.cif``) is NOT evidence of any predictor -- the previous
    ``fold_`` prefix rule auto-labelled generic files alphafold3_server and
    hard-blocked docking on a licence the user may never have used, while
    the ``other_open`` default silently permitted docking for unknown
    provenance. The default is therefore ``unknown``: pLDDT is not read from
    B-factors and docking is not permitted until the researcher declares
    --structure-source.
    """
    if explicit_source:
        return explicit_source
    if used_esmfold:
        return "esmfold"
    names = [structure_input.name.lower()] + [str(n).lower() for n in archive_hint_names]
    haystack = " ".join(names)
    if af3_confidences is not None or "summary_confidences_0" in haystack:
        return "alphafold3_server"
    if any(re.search(r"^fold_.+_model_\d+\.(cif|mmcif)$", name) for name in names):
        return "alphafold3_server"
    if re.search(r"(?<![a-z0-9])alphafold3(?![a-z0-9])|(?<![a-z0-9])af3(?![a-z0-9])", haystack):
        return "alphafold3_server"
    if (
        "colabfold" in haystack
        or "rank_001_alphafold2" in haystack
        or "unrelaxed_rank_001" in haystack
        or "relaxed_rank_001" in haystack
    ):
        return "colabfold"
    if re.search(r"(?<![a-z0-9])boltz\d?(?![a-z0-9])", haystack):
        return "boltz1"
    if re.search(r"(?<![a-z0-9])chai[-_]?1(?![a-z0-9])", haystack):
        return "chai1"
    if "esmfold2" in haystack:
        return "esmfold2"
    if "esmfold" in haystack:
        return "esmfold"
    return "unknown"


def docking_permitted_for_source(source: str, explicitly_declared: bool) -> bool:
    """Licence/provenance component of docking permission (B-06).

    Known open predictors permit docking; alphafold3_server never does
    (non-commercial server terms); unknown/refined never do (provenance or
    parent-model licence unverified); other_open/experimental permit docking
    only when the researcher explicitly declared that provenance.
    """
    if source in OPEN_DOCKING_SOURCES:
        return True
    if explicitly_declared and source in EXPLICIT_DOCKING_SOURCES:
        return True
    return False


def generate_3d_preview_figure(
    pdb_path: Path,
    out_png: Path,
    cid: str,
    adj_name: str,
    residue_rows: Sequence[Dict[str, Any]],
    fold_status: str,
) -> str:
    """
    Auto-generate figures/step2_5_structure_3d_preview.png via headless PyMOL if available,
    falling back cleanly to a 3D Matplotlib C-alpha trace colored by pLDDT.
    """
    out_png.parent.mkdir(parents=True, exist_ok=True)
    # B-06: PyMOL `spectrum b` colours by the B-factor column; only use it
    # when that column really is pLDDT for this source, else fall through to
    # the neutral matplotlib trace below.
    plddt_available = any(r.get("plddt") is not None for r in residue_rows)
    pymol_exe = shutil.which("pymol") if plddt_available else None
    if pymol_exe:
        try:
            with tempfile.TemporaryDirectory(prefix="pymol_preview_") as tmpdir:
                pml_path = Path(tmpdir) / "render.pml"
                pml_script = (
                    f"load {pdb_path.as_posix()}, vaccine\n"
                    "bg_color white\n"
                    "hide everything\n"
                    "show cartoon, vaccine\n"
                    "spectrum b, orange_yellow_cyan_blue, vaccine, minimum=50, maximum=90\n"
                    "orient vaccine\n"
                    "zoom vaccine, 4\n"
                    "set ray_shadows, 0\n"
                    f"png {out_png.as_posix()}, width=1400, height=1050, dpi=200, ray=1\n"
                    "quit\n"
                )
                pml_path.write_text(pml_script, encoding="utf-8")
                proc = subprocess.run(
                    [pymol_exe, "-cq", str(pml_path)],
                    capture_output=True,
                    text=True,
                    timeout=90,
                )
                if proc.returncode == 0 and out_png.exists() and out_png.stat().st_size > 1000:
                    return "headless_pymol"
        except Exception:
            pass

    if plt is None:
        return "skipped_no_matplotlib"

    ca_coords: List[Tuple[float, float, float, float]] = []
    plddt_by_res = {
        int(r["residue_number"]): float(r["plddt"])
        for r in residue_rows
        if r.get("plddt") is not None
    }
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            try:
                resnum = int(line[22:26].strip())
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                # Neutral mid-scale colour when pLDDT is not applicable --
                # never colour by raw B-factor as if it were confidence.
                colour_val = plddt_by_res.get(resnum, 65.0)
                ca_coords.append((x, y, z, colour_val))
            except ValueError:
                continue

    if not ca_coords:
        return "skipped_no_ca"

    xs = np.array([c[0] for c in ca_coords], dtype=float)
    ys = np.array([c[1] for c in ca_coords], dtype=float)
    zs = np.array([c[2] for c in ca_coords], dtype=float)
    cs = np.array([c[3] for c in ca_coords], dtype=float)

    fig = plt.figure(figsize=(8.6, 6.8), dpi=200)
    ax = fig.add_subplot(111, projection="3d")
    ax.plot(xs, ys, zs, color="#94a3b8", linewidth=1.2, alpha=0.65, zorder=1)
    sc = ax.scatter(xs, ys, zs, c=cs, cmap="viridis", vmin=40.0, vmax=95.0, s=22, alpha=0.92, zorder=2)
    if plddt_available:
        cbar = fig.colorbar(sc, ax=ax, shrink=0.72, pad=0.08)
        cbar.set_label("pLDDT Confidence (0-100)", fontsize=9, fontweight="bold")
    else:
        ax.text2D(
            0.02, 0.02, "pLDDT not applicable for this structure source",
            transform=ax.transAxes, fontsize=9, color="#991b1b", fontweight="bold",
        )
    ax.set_xlabel("X (A)", fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Y (A)", fontsize=8.5, fontweight="bold")
    ax.set_zlabel("Z (A)", fontsize=8.5, fontweight="bold")
    ax.set_title(
        f"Step 2.5 3D C-alpha Trace Preview: {cid} ({adj_name}) [{fold_status}]",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )
    plt.tight_layout()
    plt.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return "matplotlib_ca_trace_fallback"


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def update_figure_captions_json(
    figs_dir: Path,
    fig_filename: str,
    metrics_payload: Dict[str, Any],
) -> None:
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    s = metrics_payload["ramachandran_stats"]
    p = metrics_payload["parameters"]
    captions[fig_filename] = (
        f"Step 2.5 Backbone Dihedral Ramachandran Validation "
        f"(4-region non-Gly/non-Pro classification; Laskowski et al., 1993) for "
        f"{metrics_payload['construct_id']} ({metrics_payload['adjuvant_name']}, {s['total_residues']} aa; "
        f"source: {p['structure_source']}). "
        f"Panel A shows the backbone dihedral (phi, psi) Ramachandran distribution across "
        f"{s['non_gly_non_pro_evaluated']} non-Gly/non-Pro internal residues: "
        f"Most Favoured = {s['most_favoured_pct']}% ({s['most_favoured_count']}), "
        f"Additional Allowed = {s['additional_allowed_pct']}% ({s['additional_allowed_count']}), "
        f"Generously Allowed = {s['generously_allowed_pct']}% ({s['generously_allowed_count']}), "
        f"Disallowed = {s['disallowed_pct']}% ({s['disallowed_count']}); "
        f"Glycine = {s['glycine_residues']}, Proline = {s['proline_residues']}, End-residues = {s['end_residues']}. "
        f"Panel B displays the per-residue pLDDT confidence profile (Mean pLDDT = "
        f"{s['mean_plddt'] if s.get('mean_plddt') is not None else 'not applicable for this source'}, "
        f"CA steric clashes = {s['ca_steric_clashes']})."
    )
    architecture = metrics_payload.get("construct_architecture", {})
    if architecture:
        captions["step2_5_final_construct_map.png"] = (
            f"Publication-ready, sequence-proportional architecture of the validated multi-epitope vaccine "
            f"{metrics_payload['construct_id']} ({metrics_payload['adjuvant_name']}; "
            f"{architecture.get('length_aa', s['total_residues'])} aa). The map shows a residue-proportional "
            f"domain schematic and the complete 60-aa-wrapped sequence, colored by its source component with "
            f"linker residues highlighted in black. Step 2.4 properties and the Step 2.5 Ramachandran "
            f"favoured-region percentage are reported in the header. The companion SVG preserves editable text."
        )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
) -> None:
    s = metrics_payload["ramachandran_stats"]
    p = metrics_payload["parameters"]
    af3 = metrics_payload.get("af3_confidences") or {}
    db_sum = metrics_payload.get("discontinuous_bcell_summary") or {}
    ds_sum = metrics_payload.get("disulfide_engineering_summary") or {}
    warnings_list = metrics_payload.get("warnings") or []

    af3_line = (
        f"- **AlphaFold 3 Confidence Metrics:** `pTM = {af3.get('ptm', 'N/A')}`, "
        f"`ranking_score = {af3.get('ranking_score', 'N/A')}`, "
        f"`fraction_disordered = {af3.get('fraction_disordered', 'N/A')}`, "
        f"`has_clash = {af3.get('has_clash', 'N/A')}`.\n"
        if af3
        else ""
    )
    warn_md = (
        "\n".join(f"- **Warning:** {w}" for w in warnings_list)
        if warnings_list
        else "- No stereochemical or confidence warnings triggered."
    )

    md_text = f"""# Step 2.5: Tertiary 3D Structure & Ramachandran Plot Validation

## 1. Scientific Rationale & Method

- **Target Construct:** **{metrics_payload['construct_id']}** (`{metrics_payload['adjuvant_name']}`, `{s['total_residues']} aa`).
- **3D Structure Source:** `{p['structure_source']}` (`{p['input_format']}`), converted to docking-ready PDB (`structures/step2_5_final_vaccine.pdb`).
- **Stereochemical & Surface Audit Protocol:** Backbone `(phi, psi)` dihedrals were computed via Biopython `PPBuilder` and evaluated against the 4-region non-Gly/non-Pro Ramachandran standard (Laskowski et al., 1993). Secondary structure content (`Helix`/`Sheet`/`Coil`) was derived from `(phi, psi)` quadrants, conformational B-cell patches were clustered from `ShrakeRupley` SASA (`>= 25.0 Å²`) and 3D ellipsoid protrusion index (`PI >= 0.50`, `<= 6.0 Å`), and non-Cys disulfide engineering pairs (`|Δseq| >= 6`, `CB–CB` `3.0–5.5 Å`) were catalogued.

## 2. Key Deterministic Findings

- **Model Confidence (pLDDT):** {f"Mean pLDDT = **`{s['mean_plddt']}`** | Median pLDDT = `{s['median_plddt']}` | Residues `>= 70`: `{s['pct_residues_plddt_ge_70']}%`." if s.get('mean_plddt') is not None else f"**not applicable** (`{s.get('plddt_status', 'unknown')}`) -- the B-factor column is not a confidence score for source `{p['structure_source']}`, so no pLDDT is reported and the fold is capped at conditional."}
{af3_line}- **Secondary Structure Content:** Alpha-Helix **`{s.get('helix_pct', 0.0)}%`** | Beta-Sheet **`{s.get('sheet_pct', 0.0)}%`** | Coil/Loop **`{s.get('coil_pct', 0.0)}%`**.
- **Discontinuous B-Cell Surface Patches (ElliPro-style):** **`{db_sum.get('patch_count', 0)}`** conformational patches covering `{db_sum.get('total_patch_residues', 0)}` exposed residues (Top patch mean PI = `{db_sum.get('top_patch_score', 0.0)}`, size = `{db_sum.get('top_patch_size', 0)}` residues).
- **Disulfide Engineering Candidates:** **`{ds_sum.get('candidate_pairs_count', 0)}`** non-adjacent residue pairs (`{ds_sum.get('ideal_pairs_count', 0)}` `IDEAL` geometry).
- **Steric Clashes (CA–CA `< 2.0 Å`):** `{s['ca_steric_clashes']}`.

| Ramachandran Region | Residue Count | Percentage (%) | Benchmark / Note |
| :--- | :---: | :---: | :--- |
| **Most Favoured Regions [A, B, L]** | **{s['most_favoured_count']}** | **{s['most_favoured_pct']}%** | Good-quality target `>= 90.0%` |
| Additional Allowed Regions [a, b, l, p] | {s['additional_allowed_count']} | {s['additional_allowed_pct']}% | Combined Favoured + Allowed = **{s['favoured_plus_allowed_pct']}%** |
| Generously Allowed Regions [~a, ~b, ~l, ~p] | {s['generously_allowed_count']} | {s['generously_allowed_pct']}% | — |
| Disallowed Regions [XX] (Outliers) | {s['disallowed_count']} | {s['disallowed_pct']}% | Lower is better (`< 5.0%`) |
| *Number of non-Glycine & non-Proline residues (Denominator)* | *{s['non_gly_non_pro_evaluated']}* | *100.0%* | *Standard non-Gly/non-Pro denominator* |
| *End-residues (excl. Gly and Pro)* | *{s['end_residues']}* | *—* | *Excluded from % denominator* |
| *Glycine residues (shown as triangles)* | *{s['glycine_residues']}* | *—* | *Excluded from % denominator* |
| *Proline residues* | *{s['proline_residues']}* | *—* | *Excluded from % denominator* |
| **Total number of residues** | **{s['total_residues']}** | **—** | — |

## 3. QC Assessment & Transparency Notes

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`).
{warn_md}

### Output Files (Handoff to Step 2.6 — TLR4 Molecular Docking)

- Docking-ready 3D PDB structure: `structures/step2_5_final_vaccine.pdb`
- Per-residue Ramachandran & pLDDT table: `tables/step2_5_ramachandran_residues.csv`
- Ramachandran & secondary structure summary: `tables/step2_5_structure_summary.csv`
- Discontinuous conformational B-cell patches: `tables/step2_5_discontinuous_bcell.csv`
- Disulfide engineering candidate pairs: `tables/step2_5_disulfide_candidates.csv`
- 300 DPI Ramachandran & pLDDT figure: `figures/step2_5_structure_validation.png`
- Final selected construct architecture map (PNG & SVG): `figures/step2_5_final_construct_map.png`, `figures/step2_5_final_construct_map.svg`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.5: Tertiary 3D Structure Prediction/Ingestion & Ramachandran Validation.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument(
        "--eligible-fasta",
        default=None,
        help="Optional override path to step2_4_eligible_constructs.fasta.",
    )
    parser.add_argument(
        "--construct-id",
        default=None,
        help="Optional construct ID to validate (default: top-ranked construct in eligible FASTA).",
    )
    parser.add_argument(
        "--export-af3",
        action="store_true",
        help="Option 1a: Export AlphaFold 3 JSON & FASTA for free web server submission, then exit.",
    )
    parser.add_argument(
        "--structure-file",
        default=None,
        help="Option 1b: Path to downloaded AlphaFold 3 (.cif/.mmcif) or ColabFold/Robetta (.pdb) 3D model.",
    )
    parser.add_argument(
        "--use-esmfold",
        action="store_true",
        help="Option 2: Legacy Meta ESMFold API (<= 400 aa; endpoint HTTP 410 since 2026-12-21 -- fails fast to export; use ESMFold2/ColabFold notebook).",
    )
    parser.add_argument(
        "--structure-source",
        choices=list(STRUCTURE_SOURCES),
        default=None,
        help=(
            "Structure source for license provenance and pLDDT semantics. Default: "
            "auto-detected only from unambiguous server artefacts (AF3 summary_confidences / "
            "fold_<job>_model_<n>.cif, ColabFold rank_001 naming, predictor token in filename; "
            "esmfold when --use-esmfold), otherwise 'unknown'. Unknown source reads no pLDDT "
            "from B-factors and does not permit docking -- declare the source explicitly. "
            "alphafold3_server sets docking_permitted=False (non-commercial terms)."
        ),
    )
    parser.add_argument(
        "--min-favoured-pct",
        type=float,
        default=85.0,
        help=(
            "Minimum Ramachandran Most Favoured %% for PASS status (default: 85.0; >=90%% ideal). "
            "Wired into fold classification with an 80%% floor; favoured <50%% or disallowed "
            ">10%% FAILs regardless of this value."
        ),
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=180,
        help="HTTP timeout in seconds for ESMFold API (default: 180).",
    )
    return parser.parse_args()


def _emit_external_folding_gate(
    run_dir: Path,
    structures_dir: Path,
    metrics_dir: Path,
    cid: str,
    adj_name: str,
    seq: str,
    start_time: float,
    fallbacks_used: Sequence[str] = (),
    warnings_list: Sequence[str] = (),
) -> int:
    af3_json, fasta_out = export_af3_inputs(structures_dir, cid, adj_name, seq)
    metrics_path = metrics_dir / "step2_5_metrics.json"
    gate_metrics: Dict[str, Any] = {
        "step": "2.5_structure_validation",
        "step_name": "Tertiary 3D Structure & Ramachandran Validation",
        "status": "AWAITING_EXTERNAL_STRUCTURE",
        "qc_status": "AWAITING_EXTERNAL_STRUCTURE",
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "length_aa": len(seq),
        "outputs": {
            "for_3d_server_fasta": str(fasta_out),
            "af3_input_json": str(af3_json),
        },
        "warnings": list(warnings_list),
    }
    attach_stage2_telemetry(
        gate_metrics,
        start_time=start_time,
        fallbacks_used=fallbacks_used,
        step_id="step2_5",
        run_dir=run_dir,
        status="AWAITING_USER_GATE",
        summary=f"Awaiting researcher 3D structure for {cid} ({len(seq)} aa)",
    )
    metrics_path.write_text(json.dumps(gate_metrics, indent=2), encoding="utf-8")

    print(f"[Step 2.5] Exported 3D Server FASTA -> {fasta_out}")
    print(f"[Step 2.5] Exported AlphaFold 3 JSON -> {af3_json}")
    print(f"[Step 2.5] Lead Construct FASTA ({cid}, {adj_name}, {len(seq)} aa):")
    print(fasta_out.read_text(encoding="utf-8").strip())
    print("[Step 2.5] External folding servers & options (authoritative; see SKILL.md):")
    for _line in external_guidance_lines("step2_5"):
        print(f"  * {_line}")
    print("  ColabFold notebook: https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb")
    print(f"[Step 2.5] Resume by passing the downloaded .zip / .pdb / .cif: python scripts/15_structure_validation.py --run-dir {run_dir} --structure-file <path>")
    print("[Step 2.5] AWAITING_EXTERNAL_STRUCTURE: export complete; "
          "researcher action required (exit 3, not success).")
    return EXIT_AWAITING


def main() -> int:
    start_time = time.perf_counter()
    args = parse_args()
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    structures_dir = run_dir / "structures"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"

    for d in (tables_dir, seqs_dir, structures_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    try:
        eligible_fasta = Path(args.eligible_fasta) if args.eligible_fasta else (seqs_dir / "step2_4_eligible_constructs.fasta")
        cid, adj_name, seq = load_eligible_construct(eligible_fasta, args.construct_id)

        # ENG-V2-16: Default mode (when neither --structure-file nor --use-esmfold is passed, or --export-af3)
        if args.export_af3 or (not args.structure_file and not args.use_esmfold):
            return _emit_external_folding_gate(
                run_dir=run_dir,
                structures_dir=structures_dir,
                metrics_dir=metrics_dir,
                cid=cid,
                adj_name=adj_name,
                seq=seq,
                start_time=start_time,
            )

        final_pdb_path = structures_dir / "step2_5_final_vaccine.pdb"
        orig_structure_arg: Optional[Path] = Path(args.structure_file) if args.structure_file else None
        archive_hint_names: List[str] = []

        # Legacy Mode 2: Zero-Key ESMFold API (strictly <= 400 aa)
        if args.use_esmfold and not args.structure_file:
            if len(seq) > ESMFOLD_MAX_LEN:
                return _emit_external_folding_gate(
                    run_dir=run_dir,
                    structures_dir=structures_dir,
                    metrics_dir=metrics_dir,
                    cid=cid,
                    adj_name=adj_name,
                    seq=seq,
                    start_time=start_time,
                    fallbacks_used=["esmfold_length_limit_fallback_to_external_export"],
                    warnings_list=[
                        f"Construct {cid} ({len(seq)} aa) exceeds ESMFold {ESMFOLD_MAX_LEN} aa limit; exported external 3D folding inputs."
                    ],
                )
            print(f"[Step 2.5] Predicting 3D structure via Meta ESMFold API ({cid}, {len(seq)} aa)...", flush=True)
            raw_esm_pdb = structures_dir / f"{cid}_esmfold_raw.pdb"
            try:
                fetch_esmfold_pdb(seq, raw_esm_pdb, timeout=args.timeout)
            except ESMFoldDeprecatedError as exc:
                print(f"[Step 2.5] {exc} Falling back to researcher-driven external 3D export.", flush=True)
                return _emit_external_folding_gate(
                    run_dir=run_dir,
                    structures_dir=structures_dir,
                    metrics_dir=metrics_dir,
                    cid=cid,
                    adj_name=adj_name,
                    seq=seq,
                    start_time=start_time,
                    fallbacks_used=[f"esmfold_http_{exc.code}_fallback_to_external_export"],
                    warnings_list=[str(exc)],
                )
            structure_input = raw_esm_pdb
            source_label = "Option 2: Meta ESMFold Public API (Zero-Key)"
        else:
            assert orig_structure_arg is not None
            structure_input = orig_structure_arg
            archive_hint_names.append(orig_structure_arg.name)
            source_label = f"Option 1: External 3D Server ({orig_structure_arg.name})"

        structure_input, af3_confidences = resolve_structure_input(structure_input, structures_dir)
        pae_search_root = (
            (structures_dir / "extracted_model")
            if (orig_structure_arg is not None and orig_structure_arg.suffix.lower() == ".zip")
            else structure_input.parent
        )
        # B-06: only files inside an extracted archive are provenance hints;
        # unrelated files sitting next to a directly-passed structure are not.
        if (
            orig_structure_arg is not None
            and orig_structure_arg.suffix.lower() == ".zip"
            and pae_search_root.exists()
        ):
            archive_hint_names.extend(p.name for p in pae_search_root.rglob("*") if p.is_file())
        pae_matrix = load_optional_pae_matrix(pae_search_root)

        # Resolve provenance BEFORE analysis: it decides whether the B-factor
        # column may be read as pLDDT at all.
        resolved_structure_source = infer_structure_source(
            explicit_source=args.structure_source,
            used_esmfold=bool(args.use_esmfold and not args.structure_file),
            structure_input=structure_input,
            af3_confidences=af3_confidences,
            archive_hint_names=archive_hint_names,
        )
        structure_source_explicit = args.structure_source is not None or bool(
            args.use_esmfold and not args.structure_file
        )

        # B-06: parse/convert to a temp file and verify exact sequence
        # identity BEFORE replacing any existing final PDB. A failed ingest
        # (mismatch, parse error) must leave prior outputs untouched; the
        # temp file is promoted with os.replace only after verification and
        # analysis succeed (below, just before the preview figure).
        print(f"[Step 2.5] Parsing 3D structure & converting to docking-ready PDB -> {final_pdb_path} ...", flush=True)
        tmp_fd, tmp_name = tempfile.mkstemp(
            prefix=".step2_5_ingest_", suffix=".pdb", dir=str(structures_dir)
        )
        os.close(tmp_fd)
        tmp_pdb_path = Path(tmp_name)
        try:
            model, src_fmt = parse_and_convert_structure(structure_input, tmp_pdb_path)
            verify_structure_sequence_match(model, seq)
        except Exception:
            tmp_pdb_path.unlink(missing_ok=True)
            raise

        print("[Step 2.5] Running backbone dihedral Ramachandran, SASA patch & disulfide scans...", flush=True)
        residue_rows, stats = analyze_structure_ramachandran_and_plddt(
            model, structure_source=resolved_structure_source
        )
        plddt_by_res: Optional[Dict[int, float]] = (
            {
                int(r["residue_number"]): float(r["plddt"])
                for r in residue_rows
                if r["plddt"] is not None
            }
            if stats["plddt_status"] == "available"
            else None
        )
        patch_rows, patch_summary = predict_discontinuous_bcell_patches(
            model,
            plddt_by_res=plddt_by_res,
            min_plddt=70.0,
            pae_matrix=pae_matrix,
            max_pae=10.0,
        )
        disulfide_rows, disulfide_summary = scan_disulfide_candidates(
            model,
            plddt_by_res=plddt_by_res,
            min_plddt=70.0,
            pae_matrix=pae_matrix,
            max_pae=10.0,
        )

        residues_csv = tables_dir / "step2_5_ramachandran_residues.csv"
        summary_csv = tables_dir / "step2_5_structure_summary.csv"
        discont_csv = tables_dir / "step2_5_discontinuous_bcell.csv"
        disulfide_csv = tables_dir / "step2_5_disulfide_candidates.csv"
        fig_path = figs_dir / "step2_5_structure_validation.png"
        preview_fig_path = figs_dir / "step2_5_structure_3d_preview.png"
        construct_map_png = figs_dir / "step2_5_final_construct_map.png"
        construct_map_svg = figs_dir / "step2_5_final_construct_map.svg"
        metrics_path = metrics_dir / "step2_5_metrics.json"
        summary_md_path = metrics_dir / "step2_5_summary.md"
        components = load_construct_architecture_blocks(run_dir, cid, adj_name, seq)
        construct_evaluation = load_step2_4_construct_metrics(tables_dir, cid)

        # BIO-V2-25: Domain-split pLDDT breakdown + dynamic assembly mode lookup
        domain_plddt = compute_domain_plddt_breakdown(residue_rows, components)
        stats["adjuvant_mean_plddt"] = domain_plddt["adjuvant_mean_plddt"]
        stats["epitope_core_mean_plddt"] = domain_plddt["epitope_core_mean_plddt"]
        step23_assembly_mode: Optional[str] = None
        step23_mpath = metrics_dir / "step2_3_metrics.json"
        if step23_mpath.exists():
            try:
                m23 = json.loads(step23_mpath.read_text(encoding="utf-8"))
                step23_assembly_mode = (m23.get("parameters") or {}).get("assembly_mode")
            except Exception:
                pass

        ptm_val: Optional[float] = None
        if af3_confidences and af3_confidences.get("ptm") is not None:
            ptm_val = float(af3_confidences["ptm"])
        disordered_fraction: Optional[float]
        if af3_confidences and af3_confidences.get("fraction_disordered") is not None:
            disordered_fraction = round(float(af3_confidences["fraction_disordered"]), 4)
        elif plddt_by_res is not None:
            disordered_fraction = round(
                sum(1 for r in residue_rows if float(r["plddt"]) < 50.0) / max(1, len(residue_rows)),
                4,
            )
        else:
            # No pLDDT evidence: disordered fraction is unknown (null), not 0.
            disordered_fraction = None

        fold_status, fold_recommendation = classify_4tier_fold_status(
            mean_plddt=stats["mean_plddt"],
            ptm=ptm_val,
            disordered_fraction=disordered_fraction,
            ramachandran_favored=float(stats["most_favoured_pct"]),
            ca_clashes=int(stats["ca_steric_clashes"]),
            construct_len=len(seq),
            assembly_mode=step23_assembly_mode,
            disallowed_pct=float(stats["disallowed_pct"]),
            min_favoured_pct=float(args.min_favoured_pct),
        )

        # BIO-V2-24 + B-06: patches/disulfides are VALID only on a non-FAIL
        # fold WITH pLDDT confidence filtering actually applied. A FAIL fold
        # invalidates them; absent pLDDT leaves them NOT_EVALUATED.
        if fold_status == "FAIL_LOW_CONFIDENCE_FOLD":
            patch_summary["status"] = "INVALIDATED_BY_LOW_CONFIDENCE_FOLD"
            patch_summary["invalidated_by_low_confidence_fold"] = True
            disulfide_summary["status"] = "INVALIDATED_BY_LOW_CONFIDENCE_FOLD"
            disulfide_summary["invalidated_by_low_confidence_fold"] = True
        elif plddt_by_res is None:
            patch_summary["status"] = "NOT_EVALUATED_NO_PLDDT"
            patch_summary["invalidated_by_low_confidence_fold"] = False
            disulfide_summary["status"] = "NOT_EVALUATED_NO_PLDDT"
            disulfide_summary["invalidated_by_low_confidence_fold"] = False
        else:
            patch_summary["status"] = "VALID"
            patch_summary["invalidated_by_low_confidence_fold"] = False
            disulfide_summary["status"] = "VALID"
            disulfide_summary["invalidated_by_low_confidence_fold"] = False

        # docking_permitted = licence/provenance permission AND fold not FAIL.
        # (WARN_FLEXIBLE_CHIMERA keeps licence permission here; Step 2.6 blocks
        # it via fold_status unless --force-dock-flexible is explicitly passed.)
        docking_permitted = docking_permitted_for_source(
            resolved_structure_source, structure_source_explicit
        ) and fold_status != "FAIL_LOW_CONFIDENCE_FOLD"

        # Sequence identity verified and analysis complete: now promote the
        # ingested PDB over any previous final PDB (atomic same-dir replace).
        os.replace(tmp_pdb_path, final_pdb_path)
        preview_renderer = generate_3d_preview_figure(
            pdb_path=final_pdb_path,
            out_png=preview_fig_path,
            cid=cid,
            adj_name=adj_name,
            residue_rows=residue_rows,
            fold_status=fold_status,
        )

        write_csv(residues_csv, residue_rows)
        write_csv(
            summary_csv,
            [
                {
                    "construct_id": cid,
                    "adjuvant_name": adj_name,
                    "structure_source": resolved_structure_source,
                    "structure_source_label": source_label,
                    "docking_permitted": docking_permitted,
                    "fold_status": fold_status,
                    "ptm": ptm_val if ptm_val is not None else "",
                    "disordered_fraction": disordered_fraction,
                    "input_format": src_fmt,
                    **stats,
                }
            ],
        )
        if patch_rows:
            write_csv(discont_csv, patch_rows)
        else:
            with discont_csv.open("w", newline="", encoding="utf-8") as fh:
                csv.writer(fh).writerow(["patch_id", "residue_count", "mean_protrusion_index", "max_protrusion_index", "mean_sasa_a2", "residues"])
        if disulfide_rows:
            write_csv(disulfide_csv, disulfide_rows)
        else:
            with disulfide_csv.open("w", newline="", encoding="utf-8") as fh:
                csv.writer(fh).writerow(["pair_id", "res1", "res2", "seq_separation", "ca_ca_dist_a", "cb_cb_dist_a", "geometry_grade"])

        generate_structure_validation_figure(fig_path, cid, adj_name, residue_rows, stats)
        generate_final_construct_map_figure(
            construct_map_png,
            construct_map_svg,
            cid,
            adj_name,
            seq,
            components,
            construct_evaluation,
            stats,
        )

        warnings_list: List[str] = []
        if stats["mean_plddt"] is None:
            warnings_list.append(
                f"PLDDT_NOT_APPLICABLE: structure_source='{resolved_structure_source}' does not "
                f"encode pLDDT in the B-factor column ({stats['plddt_status']}); mean pLDDT is "
                "null, the fold is capped at CONDITIONAL_REFINABLE, and pLDDT-filtered "
                "patch/disulfide scans are NOT_EVALUATED_NO_PLDDT."
            )
        elif stats["mean_plddt"] < 70.0:
            warnings_list.append(
                f"Low mean pLDDT ({stats['mean_plddt']} < 70.0; only {stats['pct_residues_plddt_ge_70']}% residues >= 70), "
                "typical of flexible multi-epitope linker regions."
            )
        if af3_confidences:
            ptm_val = af3_confidences.get("ptm")
            frac_dis = af3_confidences.get("fraction_disordered")
            if ptm_val is not None and float(ptm_val) < 0.50:
                warnings_list.append(f"Low AlphaFold 3 global pTM ({ptm_val} < 0.50); interpret global domain packing cautiously.")
            if frac_dis is not None and float(frac_dis) > 0.30:
                warnings_list.append(f"High AlphaFold 3 predicted disordered fraction ({frac_dis} > 0.30).")
        if stats["most_favoured_pct"] < args.min_favoured_pct:
            warnings_list.append(
                f"Ramachandran Most Favoured % ({stats['most_favoured_pct']}%) is below threshold ({args.min_favoured_pct}%)."
            )
        if stats["ca_steric_clashes"] > 0:
            warnings_list.append(f"Detected {stats['ca_steric_clashes']} non-adjacent CA-CA steric clash(es) (< 2.0 A).")

        if fold_status == "CONDITIONAL_REFINABLE":
            warnings_list.append(f"CONDITIONAL_FOLD_WARNING: {fold_recommendation}")
        elif fold_status in {"WARN_FLEXIBLE_CHIMERA", "FAIL_LOW_CONFIDENCE_FOLD"}:
            warnings_list.append(f"{fold_status}: {fold_recommendation}")
        if fold_status == "FAIL_LOW_CONFIDENCE_FOLD":
            warnings_list.append(
                "INVALIDATED_BY_LOW_CONFIDENCE_FOLD: Discontinuous B-cell patches and disulfide-pair geometry "
                "are invalidated due to low-confidence fold."
            )
        if resolved_structure_source == "unknown":
            warnings_list.append(
                "UNKNOWN_STRUCTURE_SOURCE: provenance could not be determined from unambiguous "
                "server artefacts, so docking_permitted=False and no pLDDT was read from "
                "B-factors. Re-run with an explicit --structure-source "
                f"({'|'.join(STRUCTURE_SOURCES)}) declaring where this model came from."
            )
        if not docking_permitted:
            if resolved_structure_source == "alphafold3_server":
                warnings_list.append(
                    "LICENSE_GATE: structure_source='alphafold3_server' sets docking_permitted=False (non-commercial server restriction)."
                )
            elif fold_status == "FAIL_LOW_CONFIDENCE_FOLD":
                warnings_list.append(
                    "FOLD_GATE: fold_status='FAIL_LOW_CONFIDENCE_FOLD' sets docking_permitted=False; "
                    "downstream docking/NMA are hard-blocked."
                )
            elif resolved_structure_source != "unknown":
                warnings_list.append(
                    f"PROVENANCE_GATE: structure_source='{resolved_structure_source}' "
                    f"(explicitly_declared={structure_source_explicit}) sets docking_permitted=False."
                )

        run_status = "PASS" if fold_status == "PASS" else ("WARN" if fold_status != "FAIL_LOW_CONFIDENCE_FOLD" else "FAIL")

        fig_outputs = [str(fig_path), str(construct_map_png)]
        if preview_fig_path.exists():
            fig_outputs.append(str(preview_fig_path))

        metrics_payload = {
            "step": "2.5_structure_validation",
            "step_name": "Tertiary 3D Structure & Ramachandran Validation",
            "status": run_status,
            "qc_status": run_status,
            "fold_status": fold_status,
            "fold_recommendation": fold_recommendation,
            "structure_source": resolved_structure_source,
            "structure_source_explicitly_declared": structure_source_explicit,
            "docking_permitted": docking_permitted,
            "ptm": ptm_val,
            "disordered_fraction": disordered_fraction,
            "construct_id": cid,
            "adjuvant_name": adj_name,
            "input_structure_file": str(structure_input),
            "domain_plddt_breakdown": domain_plddt,
            "parameters": {
                "structure_source": resolved_structure_source,
                "structure_source_label": source_label,
                "docking_permitted": docking_permitted,
                "preview_renderer": preview_renderer,
                "input_format": src_fmt,
                "ramachandran_standard": (
                    "Backbone Dihedral Ramachandran Validation "
                    "(4-region non-Gly/non-Pro classification; Laskowski et al., 1993)"
                ),
                "min_favoured_pct": args.min_favoured_pct,
                "structure_source_explicitly_declared": structure_source_explicit,
                "plddt_status": stats["plddt_status"],
                "geometry_gate_thresholds": {
                    "fail_favoured_below_pct": GEOMETRY_FAIL_MAX_FAVOURED_PCT,
                    "fail_disallowed_above_pct": GEOMETRY_FAIL_MAX_DISALLOWED_PCT,
                    "conditional_min_favoured_pct": CONDITIONAL_MIN_FAVOURED_PCT,
                    "conditional_max_disallowed_pct": CONDITIONAL_MAX_DISALLOWED_PCT,
                    "pass_max_disallowed_pct": PASS_MAX_DISALLOWED_PCT,
                    "pass_min_favoured_floor_pct": PASS_MIN_FAVOURED_FLOOR_PCT,
                },
            },
            "ramachandran_stats": stats,
            "discontinuous_bcell_summary": patch_summary,
            "disulfide_engineering_summary": disulfide_summary,
            "construct_architecture": {
                "length_aa": len(seq),
                "component_count": sum(1 for block in components if block["component_type"] != "Linker"),
                "linker_segment_count": sum(1 for block in components if block["component_type"] == "Linker"),
                "source": (
                    "tables/step2_3_construct_components.csv"
                    if (tables_dir / "step2_3_construct_components.csv").exists()
                    else "sequence and Step 2.3 architecture metadata"
                ),
            },
            "outputs": {
                "tables": [
                    str(summary_csv),
                    str(residues_csv),
                    str(discont_csv),
                    str(disulfide_csv),
                ],
                "figures": fig_outputs,
                "final_vaccine_pdb": str(final_pdb_path),
                "structure_summary_csv": str(summary_csv),
                "ramachandran_residues_csv": str(residues_csv),
                "discontinuous_bcell_csv": str(discont_csv),
                "disulfide_candidates_csv": str(disulfide_csv),
                "summary_figure": str(fig_path),
                "structure_3d_preview": str(preview_fig_path),
                "final_construct_map_png": str(construct_map_png),
                "final_construct_map_svg": str(construct_map_svg),
                "summary_markdown": str(summary_md_path),
            },
            "warnings": warnings_list,
        }
        if af3_confidences is not None:
            metrics_payload["af3_confidences"] = af3_confidences

        attach_stage2_telemetry(
            metrics_payload,
            start_time=start_time,
            step_id="step2_5",
            run_dir=run_dir,
            summary=f"{cid}: fold_status={fold_status}, source={resolved_structure_source}, mean_pLDDT={stats['mean_plddt']}",
            input_files=[structure_input],
        )
        metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")

        # ENG-V2-18: Record ingested structure_source and model filename into run_state.json decisions
        try:
            from run_state import record_decision

            record_decision(
                run_dir,
                "step2_5",
                f"Ingested 3D structure: structure_source={resolved_structure_source}, model={structure_input.name}",
                propagate_stale=False,
            )
        except Exception:
            pass

        update_figure_captions_json(figs_dir, fig_path.name, metrics_payload)
        write_step_summary_markdown(summary_md_path, metrics_payload)

        mean_plddt_text = (
            f"{stats['mean_plddt']}" if stats["mean_plddt"] is not None
            else f"not applicable ({stats['plddt_status']})"
        )
        print(
            f"[Step 2.5] Completed ({run_status}). {cid}: fold_status={fold_status}, "
            f"source={resolved_structure_source}, docking_permitted={docking_permitted}, "
            f"Most Favoured = {stats['most_favoured_pct']}%, "
            f"Favoured+Allowed = {stats['favoured_plus_allowed_pct']}%, Disallowed = {stats['disallowed_pct']}%, "
            f"Mean pLDDT = {mean_plddt_text} | PDB -> {final_pdb_path}",
            flush=True,
        )
        # B-06/B-16: a FAIL fold must not exit 0 -- shell orchestration would
        # otherwise proceed to docking/NMA on a rejected structure. Metrics
        # and outputs above are already written for inspection.
        # WARN/CONDITIONAL folds complete with exit 0.
        return exit_code_for_status(run_status)
    except Exception as exc:
        # Remove any unpromoted ingest temp file; prior final PDB untouched.
        try:
            for leftover in structures_dir.glob(".step2_5_ingest_*.pdb"):
                leftover.unlink(missing_ok=True)
        except Exception:
            pass
        # ENG-V2-17: Write structured failure metrics before exiting non-zero
        write_stage2_failure_metrics(
            run_dir,
            "step2_5",
            str(exc),
            start_time=start_time,
            error_url=ESMFOLD_API_URL if getattr(args, "use_esmfold", False) else None,
        )
        print(f"[Step 2.5] ERROR: {exc}", file=sys.stderr, flush=True)
        return 1


if __name__ == "__main__":
    sys.exit(main())