#!/usr/bin/env python3
"""
Step 2.6: TLR4-Vaccine Molecular Docking Preparation & Interface Bond Analysis.

Zero-API-key, globally accessible 2-phase protein-protein docking workflow:
  Phase 1 (`--prepare-docking`):
    - Fetches and cleans the human TLR4/MD-2 receptor crystal structure from RCSB PDB
      (default: PDB ID `4G8A`, biological ectodomain chains A & C) -> `structures/step2_6_receptor_tlr4.pdb`.
    - Resolves the winning vaccine PDB (`structures/step2_5b_refined_vaccine.pdb` if present,
      otherwise `structures/step2_5_final_vaccine.pdb`) -> `structures/step2_6_ligand_vaccine.pdb`.
    - Prints clear submission instructions for gold-standard free docking servers
      (HDOCK, ClusPro 2.0, HADDOCK 2.4, AlphaFold 3 Multimer) and exits cleanly so the
      agent pauses and waits for the researcher's docked complex.

  Phase 2 (`--docked-complex <path>`):
    - Ingests a docked complex (`.pdb`, `.cif`, `.mmcif`, directory, or `.zip` archive).
    - Auto-detects receptor vs. vaccine (ligand) chains (or uses `--receptor-chains` / `--ligand-chains`).
    - Computes exact intermolecular interactions via Biopython.PDB (`NeighborSearch`):
        * Salt Bridges (Asp/Glu <-> Lys/Arg/His charged side-chain atoms <= 4.0 A)
        * Hydrogen Bonds (polar N/O heavy atoms <= 3.5 A)
        * Hydrophobic Contacts (C-C atoms between hydrophobic residues <= 4.5 A)
        * Interface Residues (any heavy-atom contact <= 4.5 A)
        * Inter-chain CA-CA Steric Clashes (< 2.0 A)
    - Generates 300 DPI bond-summary and projected 3D complex/interface figures, updates
      `figures/captions.json`, and writes deterministic CSVs, `step2_6_metrics.json`,
      and `step2_6_summary.md`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

try:
    from matplotlib.collections import LineCollection
    from matplotlib.font_manager import FontProperties
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    from matplotlib.colors import to_rgba
except Exception:  # pragma: no cover
    LineCollection = None
    FontProperties = None
    Line2D = None
    Rectangle = None
    to_rgba = None

try:
    from Bio.PDB import MMCIFParser, NeighborSearch, PDBIO, PDBParser, Select
    from Bio.PDB.SASA import ShrakeRupley
except Exception as exc:  # pragma: no cover
    MMCIFParser = None  # type: ignore[assignment]
    PDBParser = None  # type: ignore[assignment]
    PDBIO = None  # type: ignore[assignment]
    Select = object  # type: ignore[assignment]
    NeighborSearch = None  # type: ignore[assignment]
    ShrakeRupley = None  # type: ignore[assignment]
    BIOPYTHON_PDB_ERR = exc
else:
    BIOPYTHON_PDB_ERR = None

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import STAGE2_FILES, attach_stage2_telemetry, external_guidance_lines, write_stage2_failure_metrics
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG


RCSB_PDB_URL = "https://files.rcsb.org/download/{pdb_id}.pdb"

ACIDIC_ATOMS: Dict[str, Set[str]] = {
    "ASP": {"OD1", "OD2"},
    "GLU": {"OE1", "OE2"},
}
BASIC_ATOMS: Dict[str, Set[str]] = {
    "LYS": {"NZ"},
    "ARG": {"NH1", "NH2", "NE"},
    "HIS": {"ND1", "NE2"},
}
HYDROPHOBIC_RESIDUES: Set[str] = {
    "ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "TYR",
}
HBOND_SIDECHAIN_DONORS: Dict[str, Set[str]] = {
    "ARG": {"NE", "NH1", "NH2"},
    "ASN": {"ND2"},
    "CYS": {"SG"},
    "GLN": {"NE2"},
    "HIS": {"ND1", "NE2"},
    "LYS": {"NZ"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TRP": {"NE1"},
    "TYR": {"OH"},
}
HBOND_SIDECHAIN_ACCEPTORS: Dict[str, Set[str]] = {
    "ASN": {"OD1"},
    "ASP": {"OD1", "OD2"},
    "CYS": {"SG"},
    "GLN": {"OE1"},
    "GLU": {"OE1", "OE2"},
    "HIS": {"ND1", "NE2"},
    "MET": {"SD"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "TYR": {"OH"},
}
PRODIGY_CHARGED: Set[str] = {"ARG", "LYS", "ASP", "GLU", "HIS"}
PRODIGY_POLAR: Set[str] = {"ASN", "GLN", "SER", "THR", "TYR", "CYS"}
PRODIGY_APOLAR: Set[str] = {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "GLY"}
# Tien et al. (2013) theoretical max SASA (A^2) for relative solvent accessibility (NIS)
MAX_ASA: Dict[str, float] = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
BOND_PRIORITY: Dict[str, int] = {
    "Salt Bridge": 4,
    "Hydrogen Bond": 3,
    "Hydrophobic Contact": 2,
    "Interface Contact": 1,
}


class CleanProteinSelect(Select):  # type: ignore[misc]
    """Keeps only standard amino acid residues from selected chains (removes waters & HETATMs)."""

    def __init__(self, allowed_chains: Optional[Set[str]] = None) -> None:
        super().__init__()
        self.allowed_chains = allowed_chains

    def accept_chain(self, chain: Any) -> int:
        if self.allowed_chains is None:
            return 1
        return 1 if str(chain.id).strip() in self.allowed_chains else 0

    def accept_residue(self, residue: Any) -> int:
        return 1 if residue.id[0] == " " else 0


def resolve_vaccine_pdb(structures_dir: Path, override_path: Optional[str] = None) -> Tuple[Path, str]:
    """Prefers Step 2.5b refined PDB if present; otherwise uses Step 2.5 final vaccine PDB."""
    if override_path:
        p = Path(override_path)
        if not p.exists():
            raise FileNotFoundError(f"Specified vaccine PDB not found: {p}")
        return p, "Custom override PDB"

    refined = structures_dir / "step2_5b_refined_vaccine.pdb"
    if refined.exists():
        return refined, "Step 2.5b Refined Vaccine PDB"

    raw = structures_dir / "step2_5_final_vaccine.pdb"
    if raw.exists():
        return raw, "Step 2.5 AlphaFold 3 Vaccine PDB"

    raise FileNotFoundError(
        f"No vaccine PDB found in {structures_dir}. Run Step 2.5 (15_structure_validation.py) first."
    )


def fetch_rcsb_pdb(pdb_id: str, dest_path: Path, timeout: int = 60, retries: int = 3) -> Path:
    """Downloads a crystal structure PDB directly from RCSB PDB."""
    url = RCSB_PDB_URL.format(pdb_id=pdb_id.upper())
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "mesv-bio-skill/2.6"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                text = resp.read().decode("utf-8", errors="replace")
                if resp.status == 200 and "ATOM" in text:
                    dest_path.parent.mkdir(parents=True, exist_ok=True)
                    dest_path.write_text(text, encoding="utf-8")
                    return dest_path
                raise RuntimeError(f"Unexpected HTTP {resp.status} or invalid PDB from RCSB.")
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, RuntimeError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed to download PDB {pdb_id} from RCSB after {retries} attempts: {last_err}")


def ensure_hdock_pdb_format(path: Path) -> None:
    """Ensure HDOCK receives a HEADER-marked PDB with Unix line endings."""
    content = path.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    if not content.startswith(b"HEADER"):
        content = b"HEADER    PROTEIN\n" + content
    if not content.endswith(b"\n"):
        content += b"\n"
    path.write_bytes(content)


def assign_non_colliding_ligand_chain(
    src_pdb: Path,
    dst_pdb: Path,
    avoid_chains: Set[str],
    preferred_chain: str = "L",
) -> str:
    """ENG-V2-19: Copy ligand PDB while assigning a non-colliding chain ID (e.g. 'L', avoiding A/C)."""
    pool = [preferred_chain, "B", "D", "E", "F", "G", "H", "I", "J", "K", "M", "N", "P", "Q", "R", "S", "T", "U", "V", "W", "X", "Y", "Z"]
    avoid_upper = {c.strip().upper() for c in avoid_chains if c.strip()}
    chosen = next((ch for ch in pool if ch not in avoid_upper), "L")
    lines = src_pdb.read_text(encoding="utf-8", errors="replace").splitlines()
    out_lines: List[str] = []
    for line in lines:
        if line.startswith(("ATOM  ", "HETATM", "TER")) and len(line) >= 22:
            line = line[:21] + chosen + line[22:]
        out_lines.append(line)
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    dst_pdb.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    ensure_hdock_pdb_format(dst_pdb)
    return chosen


def match_sequence_to_step23_fasta(
    query_seq: str,
    fasta_path: Path,
) -> Optional[Tuple[str, str, str]]:
    """ENG-V2-21: Tier-3 exact sequence match of ligand against sequences/step2_3_mesv_constructs.fasta."""
    if not query_seq or not fasta_path.exists():
        return None
    q = re.sub(r"\s+", "", query_seq).upper()
    cur_header: Optional[str] = None
    cur_seq: List[str] = []
    records: List[Tuple[str, str, str]] = []

    def _flush() -> None:
        if cur_header is None:
            return
        s = re.sub(r"\s+", "", "".join(cur_seq)).upper()
        if not s:
            return
        parts = cur_header.split("|")
        cid = parts[0].strip()
        adj = "Unknown"
        for tok in parts[1:]:
            if tok.startswith("adjuvant="):
                adj = tok.split("=", 1)[1].strip()
        records.append((cid, adj, s))

    for line in fasta_path.read_text(encoding="utf-8-sig").splitlines():
        st = line.strip()
        if not st:
            continue
        if st.startswith(">"):
            _flush()
            cur_header = st[1:]
            cur_seq = []
        else:
            cur_seq.append(st)
    _flush()

    for cid, adj, s in records:
        # Exact identity only (B-05): substring containment previously let a
        # truncated/embedded sequence claim a construct identity.
        if q == s:
            return cid, adj, s
    return None


def extract_pdb_sequence(pdb_path: Path, chain_filter: Optional[Set[str]] = None) -> str:
    if not pdb_path.exists() or PDBParser is None:
        return ""
    try:
        struct = PDBParser(QUIET=True).get_structure("SEQ", str(pdb_path))
        model = next(struct.get_models())
        seqs: List[str] = []
        for ch in model.get_chains():
            if chain_filter is not None and str(ch.id).strip() not in chain_filter:
                continue
            seqs.append(_chain_sequence(ch))
        return "".join(seqs)
    except Exception:
        return ""


def normalize_hdock_pdb_chains(pdb_path: Path) -> Tuple[Path, bool, List[str]]:
    """
    Auto-detects duplicate chain IDs in raw HDOCK output PDBs (e.g., receptor chain A
    followed by `HEADER lig_...` and ligand also labeled chain A) and losslessly
    relabels the ligand block to an unused chain ID (preferring 'B').
    Returns (path_to_parse, was_relabeled, hinted_ligand_chains).
    """
    lines = pdb_path.read_text(encoding="utf-8", errors="replace").splitlines()
    lig_start_idx: Optional[int] = None
    rec_chains: Set[str] = set()
    lig_chains: Set[str] = set()

    for idx, line in enumerate(lines):
        if idx > 0 and line.startswith("HEADER") and "lig" in line.lower():
            lig_start_idx = idx
            continue
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 22:
            cid = line[21].strip() or " "
            if lig_start_idx is None:
                rec_chains.add(cid)
            else:
                lig_chains.add(cid)

    # Also handle raw HDOCK PDBs without HEADER lig_ where a chain ID repeats after TER
    if lig_start_idx is None:
        seen_chains_before_ter: Set[str] = set()
        after_ter = False
        cur_block_chains: Set[str] = set()
        for idx, line in enumerate(lines):
            if line.startswith("TER"):
                seen_chains_before_ter.update(cur_block_chains)
                cur_block_chains.clear()
                after_ter = True
            elif line.startswith(("ATOM  ", "HETATM")) and len(line) >= 22:
                cid = line[21].strip() or " "
                cur_block_chains.add(cid)
                if after_ter and cid in seen_chains_before_ter:
                    for back in range(idx - 1, -1, -1):
                        if lines[back].startswith("TER"):
                            lig_start_idx = back + 1
                            break
                    break

    if lig_start_idx is None:
        return pdb_path, False, []

    if not lig_chains:
        for line in lines[lig_start_idx:]:
            if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 22:
                lig_chains.add(line[21].strip() or " ")

    overlap = rec_chains & lig_chains
    if not overlap:
        return pdb_path, False, sorted(lig_chains)

    used = set(rec_chains)
    candidate_pool = ["B"] + [chr(c) for c in range(ord("D"), ord("Z") + 1)] + ["A", "C"]
    remap: Dict[str, str] = {}
    for lc in sorted(lig_chains):
        if lc in used or lc == " ":
            new_c = next((ch for ch in candidate_pool if ch not in used), "Z")
            remap[lc] = new_c
            used.add(new_c)
        else:
            remap[lc] = lc
            used.add(lc)

    out_lines: List[str] = []
    for idx, line in enumerate(lines):
        if idx >= lig_start_idx and line.startswith(("ATOM  ", "HETATM", "TER")) and len(line) >= 22:
            old_c = line[21].strip() or " "
            new_c = remap.get(old_c, old_c)
            line = line[:21] + new_c + line[22:]
        out_lines.append(line)

    fixed_path = pdb_path.parent / f"{pdb_path.stem}_autofixed.pdb"
    fixed_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return fixed_path, True, sorted(remap.values())


def clean_receptor_pdb(
    raw_receptor_path: Path,
    clean_out_path: Path,
    chains: Optional[Set[str]] = None,
) -> Dict[str, Any]:
    """Strips water/HETATM records and writes a docking-ready receptor PDB."""
    if PDBParser is None or MMCIFParser is None or PDBIO is None:
        raise ImportError(f"Biopython.PDB is required for Step 2.6: {BIOPYTHON_PDB_ERR}")

    suffix = raw_receptor_path.suffix.lower()
    parser = MMCIFParser(QUIET=True) if suffix in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    structure = parser.get_structure("RECEPTOR", str(raw_receptor_path))
    model = next(structure.get_models())

    available_chains = [str(c.id).strip() for c in model.get_chains()]
    selected_chains = chains if (chains and chains.issubset(set(available_chains))) else None

    clean_out_path.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(model)
    io.save(str(clean_out_path), CleanProteinSelect(selected_chains))
    ensure_hdock_pdb_format(clean_out_path)

    # Count residues in cleaned receptor
    clean_struct = PDBParser(QUIET=True).get_structure("REC_CLEAN", str(clean_out_path))
    clean_model = next(clean_struct.get_models())
    chain_counts = {
        str(c.id).strip(): sum(1 for r in c.get_residues() if r.id[0] == " ")
        for c in clean_model.get_chains()
    }
    return {
        "chains": list(chain_counts.keys()),
        "chain_residue_counts": chain_counts,
        "total_residues": sum(chain_counts.values()),
    }


def resolve_docked_complex_input(input_path: Path, structures_dir: Path) -> Path:
    """Resolves a docked complex from a direct .pdb/.cif, directory, or .zip archive."""
    if not input_path.exists():
        raise FileNotFoundError(f"Docked complex path not found: {input_path}")

    if input_path.is_file() and input_path.suffix.lower() == ".zip":
        search_root = structures_dir / f"extracted_docking_{input_path.stem}"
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
                f"Unsupported docked complex format '{input_path.suffix}'. "
                "Provide a .pdb, .cif, .mmcif, directory, or .zip archive."
            )
        return input_path
    else:
        raise ValueError(f"Invalid docked complex path: {input_path}")

    candidates = sorted(
        (p for p in search_root.rglob("*") if p.is_file() and "__MACOSX" not in p.parts),
        key=lambda p: str(p).casefold(),
    )
    preferred_groups = (
        [p for p in candidates if p.name.casefold().endswith(("model_1.pdb", "model1.pdb", "model.000.00.pdb"))],
        [p for p in candidates if p.name.casefold().endswith(("model_0.cif", "model_0.mmcif"))],
        [p for p in candidates if "complex" in p.name.casefold() and p.suffix.casefold() == ".pdb"],
        [p for p in candidates if p.suffix.casefold() == ".pdb"],
        [p for p in candidates if p.suffix.casefold() in {".cif", ".mmcif"}],
    )
    chosen = next((g[0] for g in preferred_groups if g), None)
    if chosen is None:
        raise FileNotFoundError(f"No .pdb or .cif complex found inside {search_root}.")
    return chosen


def count_pdb_residues(pdb_path: Path) -> int:
    if not pdb_path.exists() or PDBParser is None:
        return 0
    struct = PDBParser(QUIET=True).get_structure("TMP", str(pdb_path))
    model = next(struct.get_models())
    return sum(1 for r in model.get_residues() if r.id[0] == " ")


AA3TO1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U",
}


def _chain_sequence(chain: Any) -> str:
    return "".join(
        AA3TO1.get(str(r.get_resname()).strip().upper(), "X")
        for r in chain.get_residues()
        if r.id[0] == " "
    )


class IdentityMismatchError(ValueError):
    """Raised when a docked complex cannot be verified against expected sequences (B-05)."""


def protein_chain_sequences(model: Any) -> Dict[str, str]:
    """Map chain ID -> one-letter sequence for protein chains in a model."""
    out: Dict[str, str] = {}
    for chain in model.get_chains():
        seq = _chain_sequence(chain)
        if seq:
            cid = str(chain.id).strip()
            if cid in out:
                raise IdentityMismatchError(
                    f"FAIL_IDENTITY_MISMATCH: duplicate protein chain ID '{cid}' in docked complex"
                )
            out[cid] = seq
    return out


def validate_pdb_not_concatenated(path: Path) -> None:
    """Reject concatenated PDB files (B-05).

    A file made by concatenating receptor + ligand PDBs contains more than
    one ``END`` record; Biopython stops at the first ``END``, silently
    dropping every later chain. That is exactly how MD-2 was once
    misassigned as the vaccine. Fail closed instead of parsing a prefix.
    """
    end_count = 0
    atom_after_end = False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        rec = line[:6].strip()
        if rec == "END":
            end_count += 1
        elif rec in {"ATOM", "HETATM"} and end_count > 0:
            atom_after_end = True
    if end_count > 1 or atom_after_end:
        raise IdentityMismatchError(
            f"FAIL_IDENTITY_MISMATCH: {path.name} looks like concatenated PDB files "
            f"({end_count} END record(s), atoms after END: {atom_after_end}). "
            "Parsers stop at the first END and would silently drop chains. "
            "Provide a single docked-complex PDB with one END record."
        )


def pdb_chain_sequences(path: Path) -> Dict[str, str]:
    """Parse a PDB/CIF file and return {chain_id: sequence} for protein chains."""
    if PDBParser is None or MMCIFParser is None:
        raise ImportError(f"Biopython.PDB is required for Step 2.6: {BIOPYTHON_PDB_ERR}")
    if path.suffix.lower() in {".pdb", ".ent"}:
        validate_pdb_not_concatenated(path)
    parser = MMCIFParser(QUIET=True) if path.suffix.lower() in {".cif", ".mmcif"} else PDBParser(QUIET=True)
    structure = parser.get_structure("IDENTITY", str(path))
    model = next(structure.get_models())
    return protein_chain_sequences(model)


def _parse_chain_arg(raw: Optional[str]) -> List[str]:
    return [c.strip() for c in (raw or "").split(",") if c.strip()]


def verify_complex_identity(
    model: Any,
    expected_vaccine_seq: str,
    expected_receptor_seqs: Optional[Sequence[str]] = None,
    receptor_chains_arg: Optional[str] = None,
    ligand_chains_arg: Optional[str] = None,
) -> Tuple[List[str], List[str], Dict[str, Any]]:
    """Verify docked-complex chain identity by exact sequence (B-05).

    The vaccine must be exactly one chain whose sequence equals the expected
    construct sequence (adjuvant/linkers/tags included, as exported in
    Step 2.3). Remaining chains must match the prepared receptor chain
    sequences as a multiset (server relabelling allowed; extra, missing, or
    substituted chains are not). Explicit --receptor-chains/--ligand-chains
    are labels to validate, never a bypass. No length-proximity or
    8-mer-overlap guessing: identity is exact or it fails.
    """
    chain_seqs = protein_chain_sequences(model)
    if len(chain_seqs) < 2:
        raise IdentityMismatchError(
            "FAIL_IDENTITY_MISMATCH: docked complex must contain at least 2 protein "
            f"chains (receptor + vaccine); found {sorted(chain_seqs)} with lengths "
            f"{ {c: len(s) for c, s in chain_seqs.items()} }."
        )
    if not expected_vaccine_seq:
        raise IdentityMismatchError(
            "FAIL_IDENTITY_MISMATCH: expected vaccine construct sequence is unavailable; "
            "cannot verify docked-complex identity."
        )
    expected_vaccine_seq = re.sub(r"\s+", "", expected_vaccine_seq).upper()
    all_ids = sorted(chain_seqs)
    rec_arg = _parse_chain_arg(receptor_chains_arg)
    lig_arg = _parse_chain_arg(ligand_chains_arg)

    if rec_arg or lig_arg:
        for label, ids in (("receptor", rec_arg), ("ligand", lig_arg)):
            unknown = [c for c in ids if c not in chain_seqs]
            if unknown:
                raise IdentityMismatchError(
                    f"FAIL_IDENTITY_MISMATCH: --{label}-chains names chain(s) {unknown} "
                    f"not present in complex (present: {all_ids})."
                )
            if len(set(ids)) != len(ids):
                raise IdentityMismatchError(
                    f"FAIL_IDENTITY_MISMATCH: --{label}-chains contains duplicates: {ids}."
                )
        if rec_arg and lig_arg:
            if set(rec_arg) & set(lig_arg):
                raise IdentityMismatchError(
                    "FAIL_IDENTITY_MISMATCH: --receptor-chains and --ligand-chains overlap: "
                    f"{sorted(set(rec_arg) & set(lig_arg))}."
                )
            if set(rec_arg) | set(lig_arg) != set(all_ids):
                raise IdentityMismatchError(
                    "FAIL_IDENTITY_MISMATCH: --receptor-chains + --ligand-chains must cover "
                    f"all protein chains {all_ids}; got receptor={rec_arg}, ligand={lig_arg}."
                )
            rec_chains, lig_chains = rec_arg, lig_arg
        elif lig_arg:
            lig_chains = lig_arg
            rec_chains = [c for c in all_ids if c not in lig_chains]
        else:
            rec_chains = rec_arg
            lig_chains = [c for c in all_ids if c not in rec_chains]
    else:
        exact = [c for c in all_ids if chain_seqs[c] == expected_vaccine_seq]
        if len(exact) != 1:
            raise IdentityMismatchError(
                "FAIL_IDENTITY_MISMATCH: expected exactly one chain exactly matching the "
                f"vaccine construct sequence ({len(expected_vaccine_seq)} aa); found "
                f"{len(exact)} exact match(es) among chains "
                f"{ {c: len(chain_seqs[c]) for c in all_ids} }. Refusing to guess chain "
                "identity by length or partial overlap."
            )
        lig_chains = exact
        rec_chains = [c for c in all_ids if c != exact[0]]

    if len(lig_chains) != 1:
        raise IdentityMismatchError(
            f"FAIL_IDENTITY_MISMATCH: vaccine must be exactly one chain; got {lig_chains}."
        )
    if not rec_chains:
        raise IdentityMismatchError(
            "FAIL_IDENTITY_MISMATCH: no receptor chains remain after assigning the vaccine chain."
        )
    lig_seq = chain_seqs[lig_chains[0]]
    if lig_seq != expected_vaccine_seq:
        raise IdentityMismatchError(
            f"FAIL_IDENTITY_MISMATCH: chain {lig_chains[0]} labelled as vaccine does not "
            f"match the expected construct sequence (chain length {len(lig_seq)} aa vs "
            f"expected {len(expected_vaccine_seq)} aa). Refusing to compute interface "
            "metrics or binding affinity for a misidentified chain."
        )
    receptor_verified = False
    if expected_receptor_seqs is not None:
        got = Counter(chain_seqs[c] for c in rec_chains)
        want = Counter(re.sub(r"\s+", "", s).upper() for s in expected_receptor_seqs)
        if got != want:
            raise IdentityMismatchError(
                "FAIL_IDENTITY_MISMATCH: receptor chain sequences do not match the prepared "
                f"receptor (complex receptor chain lengths "
                f"{sorted(len(chain_seqs[c]) for c in rec_chains)} vs prepared receptor "
                f"chain lengths {sorted(len(s) for s in want.elements())}). Extra, missing, "
                "or substituted receptor chains are not allowed."
            )
        receptor_verified = True
    details: Dict[str, Any] = {
        "identity_verified": True,
        "vaccine_identity_verified": True,
        "receptor_identity_verified": receptor_verified,
        "vaccine_chain": lig_chains[0],
        "receptor_chains_verified": list(rec_chains),
        "chain_lengths": {c: len(chain_seqs[c]) for c in all_ids},
        "expected_vaccine_length_aa": len(expected_vaccine_seq),
    }
    return list(rec_chains), list(lig_chains), details


def detect_receptor_and_ligand_chains(
    model: Any,
    expected_vaccine_len: int,
    receptor_chains_arg: Optional[str],
    ligand_chains_arg: Optional[str],
    hinted_ligand_chains: Optional[Sequence[str]] = None,
    expected_vaccine_seq: Optional[str] = None,
) -> Tuple[List[str], List[str]]:
    """Backward-compatible wrapper: exact-sequence identity or fail (B-05).

    Length-proximity, 8-mer-overlap, HDOCK-hint, and last-chain fallbacks were
    removed; they misassigned receptor chains as the vaccine.
    """
    if not expected_vaccine_seq:
        raise IdentityMismatchError(
            "FAIL_IDENTITY_MISMATCH: expected vaccine sequence required for chain "
            "assignment; length/hint-based guessing is disabled."
        )
    rec, lig, _ = verify_complex_identity(
        model,
        expected_vaccine_seq,
        expected_receptor_seqs=None,
        receptor_chains_arg=receptor_chains_arg,
        ligand_chains_arg=ligand_chains_arg,
    )
    return rec, lig


def read_fasta_records(fasta_path: Path) -> List[Tuple[str, str, str]]:
    """Return [(construct_id, adjuvant_name, sequence)] from a Step 2.3 FASTA."""
    if not fasta_path.exists():
        return []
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
        st = line.strip()
        if not st:
            continue
        if st.startswith(">"):
            _flush()
            cur_header = st[1:]
            cur_seq = []
        else:
            cur_seq.append(st)
    _flush()
    return records


def resolve_expected_vaccine_sequence(
    cid: Optional[str],
    tables_dir: Path,
    seqs_dir: Path,
    structures_dir: Path,
    vaccine_pdb_arg: Optional[str] = None,
) -> Tuple[Optional[str], Dict[str, str]]:
    """Cross-check expected construct sequence across independent sources (B-05).

    Sources: Step 2.3 components CSV (for ``cid``), Step 2.3 constructs FASTA
    (for ``cid``), and the prepared ligand PDB. Any disagreement fails closed.
    Returns (sequence_or_None, {source: sequence}); None only when ``cid`` is
    unknown and no ligand PDB exists, so the caller can try exact chain
    matching against the FASTA.
    """
    sources: Dict[str, str] = {}
    if cid:
        comp_csv = tables_dir / "step2_3_construct_components.csv"
        if comp_csv.exists():
            with comp_csv.open("r", newline="", encoding="utf-8-sig") as fh:
                rows = [
                    r for r in csv.DictReader(fh)
                    if str(r.get("construct_id") or "").strip() == cid
                ]
            if rows:
                rows.sort(key=lambda r: int(r["segment_index"]))
                sources["step2_3_components_csv"] = "".join(
                    str(r["sequence"]).strip().upper() for r in rows
                )
        for rec_cid, _adj, seq in read_fasta_records(seqs_dir / "step2_3_mesv_constructs.fasta"):
            if rec_cid == cid:
                sources["step2_3_constructs_fasta"] = seq
                break
    ligand_pdb: Optional[Path] = None
    prepared = structures_dir / "step2_6_ligand_vaccine.pdb"
    if prepared.exists():
        ligand_pdb = prepared
    elif vaccine_pdb_arg:
        ligand_pdb = Path(vaccine_pdb_arg)
    if ligand_pdb is not None and ligand_pdb.exists():
        lig_chains = pdb_chain_sequences(ligand_pdb)
        if len(lig_chains) != 1:
            raise IdentityMismatchError(
                f"FAIL_IDENTITY_MISMATCH: prepared ligand PDB {ligand_pdb} must contain "
                f"exactly one protein chain; found {sorted(lig_chains)}."
            )
        sources["prepared_ligand_pdb"] = next(iter(lig_chains.values()))
    uniq = set(sources.values())
    if len(uniq) > 1:
        desc = ", ".join(f"{k}={len(v)}aa" for k, v in sorted(sources.items()))
        raise IdentityMismatchError(
            "FAIL_IDENTITY_MISMATCH: expected vaccine sequence sources disagree "
            f"({desc}); refusing to dock against an ambiguous construct identity."
        )
    if not sources:
        if cid:
            raise IdentityMismatchError(
                f"FAIL_IDENTITY_MISMATCH: no expected sequence found for construct "
                f"'{cid}' in Step 2.3 components/FASTA or prepared ligand PDB; "
                "cannot verify docked-complex identity."
            )
        return None, sources
    return next(iter(uniq)), sources

def _atom_element(atom: Any) -> str:
    elem = str(getattr(atom, "element", "") or "").strip().upper()
    if elem:
        return elem
    name = str(atom.get_name()).strip().upper()
    return name[0] if name else ""


def _is_hbond_donor(resname: str, atom_name: str) -> bool:
    if atom_name == "N":
        return resname != "PRO"
    return atom_name in HBOND_SIDECHAIN_DONORS.get(resname, set())


def _is_hbond_acceptor(resname: str, atom_name: str) -> bool:
    if atom_name in {"O", "OXT"}:
        return True
    return atom_name in HBOND_SIDECHAIN_ACCEPTORS.get(resname, set())


def classify_atom_pair(res_a: Any, atom_a: Any, res_b: Any, atom_b: Any, dist: float) -> str:
    """
    Classifies a heavy-atom intermolecular contact into Salt Bridge, chemically valid
    Hydrogen Bond (donor-acceptor within 2.2-3.5 A), Hydrophobic Contact, or Interface Contact.
    """
    rname_a = str(res_a.get_resname()).strip().upper()
    rname_b = str(res_b.get_resname()).strip().upper()
    aname_a = str(atom_a.get_name()).strip().upper()
    aname_b = str(atom_b.get_name()).strip().upper()
    el_a = _atom_element(atom_a)
    el_b = _atom_element(atom_b)

    # 1. Salt Bridge (<= 4.0 A)
    if dist <= 4.0:
        a_acid_b_base = (aname_a in ACIDIC_ATOMS.get(rname_a, set())) and (aname_b in BASIC_ATOMS.get(rname_b, set()))
        b_acid_a_base = (aname_b in ACIDIC_ATOMS.get(rname_b, set())) and (aname_a in BASIC_ATOMS.get(rname_a, set()))
        if a_acid_b_base or b_acid_a_base:
            return "Salt Bridge"

    # 2. Chemically valid Hydrogen Bond (2.2 <= dist <= 3.5 A, strict Donor <-> Acceptor)
    if 2.2 <= dist <= 3.5 and el_a in {"N", "O", "S"} and el_b in {"N", "O", "S"}:
        a_don_b_acc = _is_hbond_donor(rname_a, aname_a) and _is_hbond_acceptor(rname_b, aname_b)
        b_don_a_acc = _is_hbond_donor(rname_b, aname_b) and _is_hbond_acceptor(rname_a, aname_a)
        if a_don_b_acc or b_don_a_acc:
            return "Hydrogen Bond"

    # 3. Hydrophobic Contact (C-C atoms between hydrophobic residues <= 4.5 A)
    if dist <= 4.5 and el_a == "C" and el_b == "C" and rname_a in HYDROPHOBIC_RESIDUES and rname_b in HYDROPHOBIC_RESIDUES:
        return "Hydrophobic Contact"

    return "Interface Contact"


def _compress_int_ranges(nums: Sequence[int]) -> str:
    if not nums:
        return "NONE"
    s_nums = sorted(set(nums))
    ranges: List[str] = []
    start = prev = s_nums[0]
    for x in s_nums[1:]:
        if x == prev + 1:
            prev = x
        else:
            ranges.append(f"{start}-{prev}" if start != prev else f"{start}")
            start = prev = x
    ranges.append(f"{start}-{prev}" if start != prev else f"{start}")
    return ", ".join(ranges)


def _compute_sasa_from_pdb_subset(
    complex_pdb_path: Path,
    allowed_chains: Optional[Set[str]],
) -> Tuple[float, Dict[Tuple[str, int], float]]:
    """Computes total and per-residue SASA via Bio.PDB.SASA.ShrakeRupley on a chain subset."""
    if ShrakeRupley is None or PDBParser is None or PDBIO is None:
        return 0.0, {}
    struct = PDBParser(QUIET=True).get_structure("SUB", str(complex_pdb_path))
    model = next(struct.get_models())
    if allowed_chains is not None:
        with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tf:
            tmp_path = Path(tf.name)
        try:
            io = PDBIO()
            io.set_structure(model)
            io.save(str(tmp_path), CleanProteinSelect(allowed_chains))
            sub_struct = PDBParser(QUIET=True).get_structure("SUB2", str(tmp_path))
            sub_model = next(sub_struct.get_models())
        finally:
            tmp_path.unlink(missing_ok=True)
    else:
        sub_model = model

    sr = ShrakeRupley()
    sr.compute(sub_model, level="R")
    tot_sasa = 0.0
    per_res: Dict[Tuple[str, int], float] = {}
    for ch in sub_model.get_chains():
        cid = str(ch.id).strip()
        for res in ch.get_residues():
            if res.id[0] != " ":
                continue
            s_val = float(getattr(res, "sasa", 0.0) or 0.0)
            tot_sasa += s_val
            per_res[(cid, int(res.id[1]))] = s_val
    return tot_sasa, per_res


def _prodigy_res_class(rname: str) -> str:
    if rname in PRODIGY_CHARGED:
        return "C"
    if rname in PRODIGY_POLAR:
        return "P"
    return "A"


def compute_bsa_and_prodigy(
    complex_pdb_path: Path,
    model: Any,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
) -> Dict[str, Any]:
    """
    Computes Buried Surface Area (BSA) via ShrakeRupley and PRODIGY-style binding
    affinity (delta_g_kcal_mol and kd_molar at 298.15 K; Vangone & Bonvin 2015).
    """
    rec_set = set(receptor_chains)
    lig_set = set(ligand_chains)
    sasa_rec, res_sasa_rec = _compute_sasa_from_pdb_subset(complex_pdb_path, rec_set)
    sasa_lig, res_sasa_lig = _compute_sasa_from_pdb_subset(complex_pdb_path, lig_set)
    sasa_cplx, _ = _compute_sasa_from_pdb_subset(complex_pdb_path, rec_set | lig_set)
    bsa = round(max(0.0, (sasa_rec + sasa_lig - sasa_cplx) / 2.0), 1)

    rec_atoms: List[Any] = []
    lig_atoms: List[Any] = []
    all_res_meta: Dict[Tuple[str, int], str] = {}
    for ch in model.get_chains():
        cid = str(ch.id).strip()
        if cid not in rec_set and cid not in lig_set:
            continue
        for res in ch.get_residues():
            if res.id[0] != " ":
                continue
            rname = str(res.get_resname()).strip().upper()
            all_res_meta[(cid, int(res.id[1]))] = rname
            for atom in res.get_atoms():
                if _atom_element(atom) == "H":
                    continue
                (rec_atoms if cid in rec_set else lig_atoms).append(atom)

    ns_lig = NeighborSearch(lig_atoms)
    ic_pairs: Set[Tuple[str, int, str, str, int, str]] = set()
    iface_res_set: Set[Tuple[str, int]] = set()
    for r_atom in rec_atoms:
        r_res = r_atom.get_parent()
        r_cid = str(r_res.get_parent().id).strip()
        r_num = int(r_res.id[1])
        r_name = str(r_res.get_resname()).strip().upper()
        for l_atom in ns_lig.search(r_atom.get_coord(), 5.5, level="A"):
            l_res = l_atom.get_parent()
            l_cid = str(l_res.get_parent().id).strip()
            l_num = int(l_res.id[1])
            l_name = str(l_res.get_resname()).strip().upper()
            ic_pairs.add((r_cid, r_num, _prodigy_res_class(r_name), l_cid, l_num, _prodigy_res_class(l_name)))
            iface_res_set.add((r_cid, r_num))
            iface_res_set.add((l_cid, l_num))

    ic_cc = sum(1 for _, _, rc, _, _, lc in ic_pairs if rc == "C" and lc == "C")
    ic_ca = sum(1 for _, _, rc, _, _, lc in ic_pairs if (rc == "C" and lc == "A") or (rc == "A" and lc == "C"))
    ic_pp = sum(1 for _, _, rc, _, _, lc in ic_pairs if rc == "P" and lc == "P")
    ic_pa = sum(1 for _, _, rc, _, _, lc in ic_pairs if (rc == "P" and lc == "A") or (rc == "A" and lc == "P"))

    nis_total = 0
    nis_apolar = 0
    nis_charged = 0
    merged_sasa = {**res_sasa_rec, **res_sasa_lig}
    for key, rname in all_res_meta.items():
        if key in iface_res_set:
            continue
        max_asa = MAX_ASA.get(rname, 180.0)
        rel_asa = merged_sasa.get(key, 0.0) / max_asa
        if rel_asa >= 0.05:
            nis_total += 1
            rc = _prodigy_res_class(rname)
            if rc == "A":
                nis_apolar += 1
            elif rc == "C":
                nis_charged += 1

    nis_apolar_pct = (100.0 * nis_apolar / nis_total) if nis_total > 0 else 0.0
    nis_charged_pct = (100.0 * nis_charged / nis_total) if nis_total > 0 else 0.0

    # Vangone & Bonvin (2015) PRODIGY empirical linear model (kcal/mol)
    dg = (
        -0.09459 * ic_cc
        - 0.10007 * ic_ca
        + 0.19577 * ic_pp
        - 0.22671 * ic_pa
        + 0.18681 * nis_apolar_pct
        + 0.13810 * nis_charged_pct
        - 15.9433
    )
    dg_round = round(dg, 2)
    kd_val = math.exp(dg / (0.001987204 * 298.15))

    return {
        "bsa_angstrom2": bsa,
        "delta_g_kcal_mol": dg_round,
        "kd_molar": float(f"{kd_val:.3e}"),
        "prodigy_ic_5_5a": len(ic_pairs),
        "prodigy_nis_apolar_pct": round(nis_apolar_pct, 2),
        "prodigy_nis_charged_pct": round(nis_charged_pct, 2),
    }


def compute_domain_and_chain_breakdown(
    tables_dir: Path,
    cid: str,
    interactions: Sequence[Dict[str, Any]],
) -> Tuple[Dict[str, Dict[str, int]], Dict[str, Dict[str, int]]]:
    """Maps ligand interface residues to Step 2.3 domains and receptor contacts to chains."""
    comp_csv = tables_dir / "step2_3_construct_components.csv"
    segments: List[Tuple[int, int, str]] = []
    if comp_csv.exists():
        with comp_csv.open("r", newline="", encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                if str(r.get("construct_id") or "").strip().lower() != cid.lower():
                    continue
                segments.append((int(r["start_pos"]), int(r["end_pos"]), str(r["component_type"]).strip()))

    domain_res: Dict[str, Set[int]] = {}
    domain_pairs: Dict[str, int] = {}
    for row in interactions:
        l_num = int(row["vaccine_resnum"])
        dom = "Unmapped"
        for s_pos, e_pos, ctype in segments:
            if s_pos <= l_num <= e_pos:
                dom = ctype
                break
        domain_res.setdefault(dom, set()).add(l_num)
        domain_pairs[dom] = domain_pairs.get(dom, 0) + 1

    domain_summary = {
        dom: {
            "interface_residues": len(domain_res[dom]),
            "interface_pairs": domain_pairs[dom],
        }
        for dom in sorted(domain_res.keys())
    }

    rec_res_by_chain: Dict[str, Set[int]] = {}
    rec_pairs_by_chain: Dict[str, int] = {}
    for row in interactions:
        rc = str(row["receptor_chain"])
        rec_res_by_chain.setdefault(rc, set()).add(int(row["receptor_resnum"]))
        rec_pairs_by_chain[rc] = rec_pairs_by_chain.get(rc, 0) + 1

    chain_summary = {
        rc: {
            "interface_residues": len(rec_res_by_chain[rc]),
            "interface_pairs": rec_pairs_by_chain[rc],
        }
        for rc in sorted(rec_res_by_chain.keys())
    }
    return domain_summary, chain_summary


def analyze_docking_interface(
    model: Any,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
    cutoff_angstrom: float = 4.5,
) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """Computes exact receptor-vaccine residue-pair bonds, interface counts, and clashes."""
    if NeighborSearch is None:
        raise ImportError(f"Biopython NeighborSearch is required: {BIOPYTHON_PDB_ERR}")

    rec_set = set(receptor_chains)
    lig_set = set(ligand_chains)

    rec_atoms: List[Any] = []
    lig_atoms: List[Any] = []
    rec_ca: List[np.ndarray] = []
    lig_ca: List[np.ndarray] = []

    for chain in model.get_chains():
        cid = str(chain.id).strip()
        if cid not in rec_set and cid not in lig_set:
            continue
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            for atom in res.get_atoms():
                if _atom_element(atom) == "H":
                    continue
                if cid in rec_set:
                    rec_atoms.append(atom)
                    if atom.get_name() == "CA":
                        rec_ca.append(atom.get_coord())
                else:
                    lig_atoms.append(atom)
                    if atom.get_name() == "CA":
                        lig_ca.append(atom.get_coord())

    if not rec_atoms or not lig_atoms:
        raise RuntimeError(
            f"Empty heavy-atom set for receptor ({len(rec_atoms)}) or ligand ({len(lig_atoms)})."
        )

    ns_lig = NeighborSearch(lig_atoms)
    pair_best: Dict[Tuple[str, int, str, int], Dict[str, Any]] = {}

    for r_atom in rec_atoms:
        r_res = r_atom.get_parent()
        r_chain = str(r_res.get_parent().id).strip()
        r_num = int(r_res.id[1])
        r_name = str(r_res.get_resname()).strip().upper()

        neighbors = ns_lig.search(r_atom.get_coord(), cutoff_angstrom, level="A")
        for l_atom in neighbors:
            l_res = l_atom.get_parent()
            l_chain = str(l_res.get_parent().id).strip()
            l_num = int(l_res.id[1])
            l_name = str(l_res.get_resname()).strip().upper()

            dist = float(r_atom - l_atom)
            itype = classify_atom_pair(r_res, r_atom, l_res, l_atom, dist)
            key = (r_chain, r_num, l_chain, l_num)

            cand = {
                "receptor_chain": r_chain,
                "receptor_residue": f"{r_name.title()}{r_num}",
                "receptor_resnum": r_num,
                "receptor_atom": str(r_atom.get_name()).strip(),
                "vaccine_chain": l_chain,
                "vaccine_residue": f"{l_name.title()}{l_num}",
                "vaccine_resnum": l_num,
                "vaccine_atom": str(l_atom.get_name()).strip(),
                "distance_angstrom": round(dist, 2),
                "interaction_type": itype,
            }

            if key not in pair_best:
                pair_best[key] = cand
            else:
                prev = pair_best[key]
                prev_p = BOND_PRIORITY[prev["interaction_type"]]
                cand_p = BOND_PRIORITY[itype]
                if cand_p > prev_p or (cand_p == prev_p and cand["distance_angstrom"] < prev["distance_angstrom"]):
                    pair_best[key] = cand

    interactions = sorted(
        pair_best.values(),
        key=lambda r: (-BOND_PRIORITY[r["interaction_type"]], r["distance_angstrom"], r["vaccine_resnum"]),
    )

    # Inter-chain CA-CA steric clashes (< 2.0 A) & all-atom heavy-atom clashes (< 2.2 A)
    clash_count = 0
    if rec_ca and lig_ca:
        rec_arr = np.array(rec_ca)
        lig_arr = np.array(lig_ca)
        for pt in rec_arr:
            dists = np.linalg.norm(lig_arr - pt, axis=1)
            clash_count += int(np.sum(dists < 2.0))

    heavy_clash_count = 0
    for r_atom in rec_atoms:
        for l_atom in ns_lig.search(r_atom.get_coord(), 2.2, level="A"):
            if float(r_atom - l_atom) < 2.2:
                heavy_clash_count += 1

    counts = Counter(r["interaction_type"] for r in interactions)
    rec_iface = {(r["receptor_chain"], r["receptor_resnum"]) for r in interactions}
    lig_iface = {(r["vaccine_chain"], r["vaccine_resnum"]) for r in interactions}

    stats = {
        "receptor_chains": ",".join(receptor_chains),
        "vaccine_chains": ",".join(ligand_chains),
        "interface_residue_pairs": len(interactions),
        "receptor_interface_residues": len(rec_iface),
        "vaccine_interface_residues": len(lig_iface),
        "salt_bridges": counts.get("Salt Bridge", 0),
        "hydrogen_bonds": counts.get("Hydrogen Bond", 0),
        "hydrophobic_contacts": counts.get("Hydrophobic Contact", 0),
        "other_interface_contacts": counts.get("Interface Contact", 0),
        "min_interface_distance_angstrom": round(min((r["distance_angstrom"] for r in interactions), default=0.0), 2),
        "interchain_ca_clashes": clash_count,
        "interchain_heavy_atom_clashes": heavy_clash_count,
    }
    return interactions, stats


def generate_docking_figure(
    fig_path: Path,
    svg_path: Path,
    cid: str,
    receptor_label: str,
    interactions: Sequence[Dict[str, Any]],
    stats: Dict[str, Any],
    docking_score: Optional[str],
    confidence_score: Optional[str],
    server_name: str,
) -> None:
    if plt is None or Line2D is None:
        return

    fig, axes = plt.subplots(
        1, 2, figsize=(15.4, 7.2), dpi=300,
        gridspec_kw={"width_ratios": [0.88, 1.12]},
    )
    ax0 = axes[0]
    labels = [
        "Salt Bridges\n(<= 4.0 Å)",
        "Hydrogen Bonds\n(2.2-3.5 A)",
        "Hydrophobic\nContacts",
        "Receptor Interface\nResidues",
        "Vaccine Interface\nResidues",
    ]
    values = [
        int(stats["salt_bridges"]),
        int(stats["hydrogen_bonds"]),
        int(stats["hydrophobic_contacts"]),
        int(stats["receptor_interface_residues"]),
        int(stats["vaccine_interface_residues"]),
    ]
    colors = ["#dc2626", "#0f766e", "#d97706", "#2563eb", "#9333ea"]

    y_pos = np.arange(len(labels))
    bars = ax0.barh(y_pos, values, color=colors, height=0.58, alpha=0.92)
    ax0.invert_yaxis()
    max_v = max(values) if values else 1
    ax0.set_xlim(0, max(max_v * 1.25, 5))

    for bar, val in zip(bars, values):
        ax0.text(val + max(max_v * 0.025, 0.2), bar.get_y() + bar.get_height() / 2, str(val), va="center", ha="left", fontsize=9.5, fontweight="bold")

    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(labels, fontsize=9.0)
    ax0.set_xlabel("Count")
    ax0.grid(axis="x", linestyle="--", alpha=0.35)

    score_parts: List[str] = []
    if docking_score:
        score_match = re.search(r"(?:docking\s+)?score:\s*([^;]+)", docking_score, re.IGNORECASE)
        conf_match = re.search(r"confidence(?:\s+score)?:\s*([^;]+)", docking_score, re.IGNORECASE)
        if score_match:
            score_parts.append(f"{server_name} Score: {score_match.group(1).strip()}")
        else:
            score_parts.append(f"{server_name} Score: {docking_score.strip()}")
        if conf_match and not confidence_score:
            score_parts.append(f"Confidence: {conf_match.group(1).strip()}")
    if confidence_score:
        score_parts.append(f"Confidence: {confidence_score}")
    if stats.get("bsa_angstrom2") is not None:
        score_parts.append(f"BSA: {stats['bsa_angstrom2']:.0f} Å²")
    score_summary = " | ".join(score_parts) if score_parts else "Server score not provided"

    ax0.text(
        0.5, 1.14, "A. Intermolecular Bonds & Interface Summary",
        transform=ax0.transAxes, ha="center", va="bottom", fontsize=12,
        fontweight="bold", color="#0f172a",
    )
    ax0.text(
        0.5, 1.095, score_summary, transform=ax0.transAxes,
        ha="center", va="bottom", fontsize=8.8, color="#64748b",
    )

    ax1 = axes[1]
    key_bonds = sorted(
        (row for row in interactions if row["interaction_type"] in {"Salt Bridge", "Hydrogen Bond"}),
        key=lambda row: (
            0 if row["interaction_type"] == "Salt Bridge" else 1,
            float(row["distance_angstrom"]),
            int(row["receptor_resnum"]),
            int(row["vaccine_resnum"]),
        ),
    )[:12]
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)
    ax1.axis("off")
    ax1.text(0.5, 1.14, "B. Receptor-Vaccine Bond Ladder", transform=ax1.transAxes,
             ha="center", va="bottom", fontsize=12, fontweight="bold", color="#0f172a")
    ax1.text(0.16, 1.075, f"{receptor_label} Receptor", ha="center", va="bottom",
             fontsize=9, fontweight="bold", color="#1e3a8a")
    ax1.text(0.84, 1.075, f"{cid} Vaccine", ha="center", va="bottom",
             fontsize=9, fontweight="bold", color="#6b21a8")
    for index, row in enumerate(key_bonds):
        y = 0.94 - (0.78 * index / max(1, len(key_bonds) - 1)) if len(key_bonds) > 1 else 0.55
        salt = row["interaction_type"] == "Salt Bridge"
        color, style, width = ("#dc2626", "-", 1.8) if salt else ("#0f766e", "--", 1.5)
        ax1.plot([0.28, 0.72], [y, y], color=color, lw=width, ls=style,
                 solid_capstyle="round", zorder=1)
        ax1.text(
            0.16, y, f"{row['receptor_chain']}:{row['receptor_residue']}",
            ha="center", va="center", fontsize=8.2, color="#1e3a8a", zorder=3,
            bbox=dict(boxstyle="round,pad=0.34", fc="#eff6ff", ec="#2563eb", lw=0.8),
        )
        ax1.text(
            0.84, y, f"{row['vaccine_chain']}:{row['vaccine_residue']}",
            ha="center", va="center", fontsize=8.2, color="#6b21a8", zorder=3,
            bbox=dict(boxstyle="round,pad=0.34", fc="#faf5ff", ec="#9333ea", lw=0.8),
        )
        atom_pair_str = f"{row['receptor_atom']}-{row['vaccine_atom']}"
        ax1.text(
            0.50, y, f"{float(row['distance_angstrom']):.2f} Å ({atom_pair_str})",
            ha="center", va="center", fontsize=7.4, color="#334155", zorder=4,
            bbox=dict(boxstyle="round,pad=0.18", fc="white", ec="#cbd5e1", lw=0.55),
        )
    ax1.legend(
        handles=[
            Line2D([0], [0], color="#dc2626", lw=1.8, label="Salt Bridge"),
            Line2D([0], [0], color="#0f766e", lw=1.5, ls="--", label="Hydrogen Bond"),
        ],
        loc="lower center", bbox_to_anchor=(0.5, -0.02), ncol=2,
        frameon=False, fontsize=8,
    )
    fig.subplots_adjust(left=0.08, right=0.98, top=0.82, bottom=0.08, wspace=0.23)
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, dpi=300, bbox_inches="tight", facecolor="white")
    with plt.rc_context():
        plt.rcParams["svg.fonttype"] = "none"
        plt.savefig(svg_path, format="svg", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def write_pymol_cartoon_script(
    pml_path: Path,
    complex_pdb_path: Path,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
    interactions: Sequence[Dict[str, Any]],
) -> None:
    """Writes a publication-ready PyMOL script for 3D cartoon + interface bond rendering."""
    key_bonds = [r for r in interactions if r["interaction_type"] in {"Salt Bridge", "Hydrogen Bond"}][:16]
    rec_sel_parts = [
        f"(chain {r['receptor_chain']} and resi {r['receptor_resnum']})" for r in key_bonds
    ]
    lig_sel_parts = [
        f"(chain {r['vaccine_chain']} and resi {r['vaccine_resnum']})" for r in key_bonds
    ]

    lines = [
        f"load {complex_pdb_path.resolve().as_posix()}, docked_complex",
        "bg_color white",
        "set ray_opaque_background, on",
        "set cartoon_fancy_helices, 1",
        "set cartoon_smooth_loops, 1",
        "set antialias, 2",
        "hide everything",
        "show cartoon, docked_complex",
    ]
    for rc in receptor_chains:
        if rc.upper() == "A":
            lines.append("color 0x2563EB, chain A")
        elif rc.upper() == "C":
            lines.append("color 0x0D9488, chain C")
        else:
            lines.append(f"color 0x2563EB, chain {rc}")
    for lc in ligand_chains:
        lines.append(f"color 0x9333EA, chain {lc}")

    if rec_sel_parts:
        lines.append(f"select rec_iface, {' or '.join(sorted(set(rec_sel_parts)))}")
        lines.append("show sticks, rec_iface")
        lines.append("util.cnc rec_iface")
    if lig_sel_parts:
        lines.append(f"select lig_iface, {' or '.join(sorted(set(lig_sel_parts)))}")
        lines.append("show sticks, lig_iface")
        lines.append("util.cnc lig_iface")

    lines.append("set cartoon_transparency, 0.72, docked_complex")
    lines.append("set stick_radius, 0.22")
    lines.append("set dash_gap, 0.25")
    lines.append("set dash_width, 4.5")
    lines.append("set dash_radius, 0.10")
    lines.append("hide labels, all")

    for idx, r in enumerate(key_bonds, start=1):
        rc, rr, ra = r["receptor_chain"], r["receptor_resnum"], r["receptor_atom"]
        lc, lr, la = r["vaccine_chain"], r["vaccine_resnum"], r["vaccine_atom"]
        obj_name = f"salt_{idx}" if r["interaction_type"] == "Salt Bridge" else f"hbond_{idx}"
        col = "0xDC2626" if r["interaction_type"] == "Salt Bridge" else "0xF59E0B"
        lines.append(
            f"distance {obj_name}, (chain {rc} and resi {rr} and name {ra}), "
            f"(chain {lc} and resi {lr} and name {la})"
        )
        lines.append(f"color {col}, {obj_name}")
    lines.append("hide labels, all")

    lines.append("orient docked_complex")
    if rec_sel_parts or lig_sel_parts:
        lines.append("zoom (rec_iface or lig_iface), 8.5")
    pml_path.parent.mkdir(parents=True, exist_ok=True)
    pml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _project_pymol_point(
    xyz: np.ndarray,
    view: Sequence[float],
    fov_deg: float,
    width: int,
    height: int,
) -> Tuple[float, float]:
    """Projects a 3D PyMOL world coordinate into 2D orthoscopic image pixel (u, v)."""
    rot = np.array(
        [
            [view[0], view[1], view[2]],
            [view[3], view[4], view[5]],
            [view[6], view[7], view[8]],
        ],
        dtype=float,
    )
    cam = np.array([view[9], view[10], view[11]], dtype=float)
    ori = np.array([view[12], view[13], view[14]], dtype=float)
    half_h = abs(cam[2]) * math.tan(math.radians(fov_deg / 2.0))
    half_w = half_h * (float(width) / float(height))
    p_cam = rot.T @ (xyz - ori) + cam
    u = (p_cam[0] / half_w + 1.0) * 0.5 * float(width)
    v = (1.0 - p_cam[1] / half_h) * 0.5 * float(height)
    return float(u), float(v)


def _find_headless_browser() -> Optional[str]:
    for cand in (
        shutil.which("chrome"),
        shutil.which("google-chrome"),
        shutil.which("msedge"),
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
    ):
        if cand and Path(cand).exists():
            return str(cand)
    return None


def _try_render_3d_cartoon_tier1_pymol(
    pml_path: Path,
    complex_pdb_path: Path,
    fig_path: Path,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
    interactions: Sequence[Dict[str, Any]],
    stats: Dict[str, Any],
    cid: str,
    receptor_label: str,
    server_name: str,
    docking_score: Optional[str],
    render_mode: str = "fast",
) -> Optional[str]:
    """
    Tier 1: In-process Python PyMOL 3D cartoon + zoomed interface rendering.
    ENG-V2-22: `render_mode='fast'` uses OpenGL/low-DPI (<15s); `publication` uses 300-DPI ray-tracing.
    Falls back to external `pymol` CLI if Python `pymol` is unavailable.
    """
    is_pub = str(render_mode).strip().lower() == "publication"
    ray_flag = 1 if is_pub else 0
    panel_w, panel_h, panel_dpi = (1200, 980, 300) if is_pub else (900, 735, 150)
    try:
        import matplotlib.pyplot as plt
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        from PIL import Image
        import pymol
        pymol.finish_launching(["pymol", "-c", "-q"])
        from pymol import cmd
    except Exception:
        cmd = None

    if cmd is not None:
        try:
            with tempfile.TemporaryDirectory(prefix="pymol_3d_") as tmpd:
                tmp_dir = Path(tmpd)
                panel_a_png = tmp_dir / "panel_a_global.png"
                panel_b_png = tmp_dir / "panel_b_interface.png"

                cmd.reinitialize()
                cmd.load(str(complex_pdb_path.resolve()), "docked_complex")
                cmd.set("max_threads", 8)
                cmd.bg_color("white")
                cmd.set("ray_opaque_background", "on")
                cmd.set("ray_trace_mode", 1)
                cmd.set("antialias", 2)
                cmd.set("orthoscopic", 1)
                cmd.set("cartoon_fancy_helices", 1)
                cmd.set("cartoon_smooth_loops", 1)
                cmd.set("ray_shadow", 0)
                cmd.set("ambient", 0.45)
                cmd.set("surface_quality", -1)

                cmd.hide("everything", "all")
                cmd.show("cartoon", "docked_complex")

                for rc in receptor_chains:
                    if rc.upper() == "A":
                        cmd.color("0x2563EB", f"docked_complex and chain {rc}")
                    elif rc.upper() == "C":
                        cmd.color("0x0D9488", f"docked_complex and chain {rc}")
                    else:
                        cmd.color("0x2563EB", f"docked_complex and chain {rc}")
                for lc in ligand_chains:
                    cmd.color("0x9333EA", f"docked_complex and chain {lc}")

                # Panel A: Global complex with subtle translucent receptor surface
                rec_expr = " or ".join(f"chain {rc}" for rc in receptor_chains)
                if rec_expr:
                    cmd.create("rec_surf", f"docked_complex and ({rec_expr})")
                    cmd.show("surface", "rec_surf")
                    cmd.set("transparency", 0.82, "rec_surf")
                    for rc in receptor_chains:
                        col = "0x0D9488" if rc.upper() == "C" else "0x2563EB"
                        cmd.color(col, f"rec_surf and chain {rc}")

                cmd.orient("docked_complex")
                cmd.zoom("docked_complex", 4)
                cmd.png(str(panel_a_png), width=panel_w, height=panel_h, dpi=panel_dpi, ray=ray_flag)

                # Panel B: Zoomed interface with sticks, golden-yellow H-bonds, crimson salt bridges, NO raw 3D text labels
                if rec_expr:
                    cmd.delete("rec_surf")
                cmd.set("cartoon_transparency", 0.72, "docked_complex")
                cmd.set("stick_radius", 0.22)

                key_bonds = [
                    r for r in interactions if r["interaction_type"] in {"Salt Bridge", "Hydrogen Bond"}
                ][:16]
                iface_sel_rows = key_bonds if key_bonds else list(interactions[:10])
                rec_parts = sorted({f"(chain {r['receptor_chain']} and resi {r['receptor_resnum']})" for r in iface_sel_rows})
                lig_parts = sorted({f"(chain {r['vaccine_chain']} and resi {r['vaccine_resnum']})" for r in iface_sel_rows})

                if rec_parts:
                    cmd.select("rec_iface", "docked_complex and (" + " or ".join(rec_parts) + ")")
                    cmd.show("sticks", "rec_iface")
                    cmd.util.cnc("rec_iface")
                if lig_parts:
                    cmd.select("lig_iface", "docked_complex and (" + " or ".join(lig_parts) + ")")
                    cmd.show("sticks", "lig_iface")
                    cmd.util.cnc("lig_iface")

                cmd.set("dash_gap", 0.25)
                cmd.set("dash_width", 4.5)
                cmd.set("dash_radius", 0.10)

                for idx, r in enumerate(key_bonds, start=1):
                    rc, rr, ra = r["receptor_chain"], r["receptor_resnum"], r["receptor_atom"]
                    lc, lr, la = r["vaccine_chain"], r["vaccine_resnum"], r["vaccine_atom"]
                    is_salt = r["interaction_type"] == "Salt Bridge"
                    obj_name = f"salt_{idx}" if is_salt else f"hbond_{idx}"
                    col = "0xDC2626" if is_salt else "0xF59E0B"
                    cmd.distance(
                        obj_name,
                        f"docked_complex and chain {rc} and resi {rr} and name {ra}",
                        f"docked_complex and chain {lc} and resi {lr} and name {la}",
                    )
                    cmd.color(col, obj_name)

                # Turn off all raw PyMOL 3D text labels so nothing collides with sticks or dashed bonds
                cmd.hide("labels", "all")

                if rec_parts and lig_parts:
                    cmd.orient("rec_iface or lig_iface")
                    cmd.zoom("rec_iface or lig_iface", 8.5)
                elif rec_parts or lig_parts:
                    sel_name = "rec_iface" if rec_parts else "lig_iface"
                    cmd.orient(sel_name)
                    cmd.zoom(sel_name, 8.5)

                pb_w, pb_h = panel_w, panel_h
                pb_view = cmd.get_view()
                pb_fov = float(cmd.get("field_of_view"))

                # Extract exact 3D coordinates and project to Panel B 2D pixel anchors
                callout_specs: List[Dict[str, Any]] = []
                obstacle_anchors: List[Tuple[float, float]] = []
                seen_res_callouts: Set[Tuple[str, int]] = set()

                def _get_atom_xyz(ch: str, resi: int, atom: str) -> Optional[np.ndarray]:
                    arr = cmd.get_coords(f"docked_complex and chain {ch} and resi {resi} and name {atom}", 1)
                    if arr is not None and len(arr) > 0:
                        return np.asarray(arr[0], dtype=float)
                    arr_ca = cmd.get_coords(f"docked_complex and chain {ch} and resi {resi} and name CA", 1)
                    if arr_ca is not None and len(arr_ca) > 0:
                        return np.asarray(arr_ca[0], dtype=float)
                    return None

                for r in key_bonds:
                    rc, rr, ra = str(r["receptor_chain"]), int(r["receptor_resnum"]), str(r["receptor_atom"])
                    lc, lr, la = str(r["vaccine_chain"]), int(r["vaccine_resnum"]), str(r["vaccine_atom"])
                    xyz_r = _get_atom_xyz(rc, rr, ra)
                    xyz_l = _get_atom_xyz(lc, lr, la)
                    if xyz_r is not None:
                        ur, vr = _project_pymol_point(xyz_r, pb_view, pb_fov, pb_w, pb_h)
                        obstacle_anchors.append((ur, vr))
                        if (rc, rr) not in seen_res_callouts and len(seen_res_callouts) < 12:
                            seen_res_callouts.add((rc, rr))
                            ec = "#0D9488" if rc.upper() == "C" else "#2563EB"
                            callout_specs.append(
                                {
                                    "text": f"{rc}:{r['receptor_residue']}",
                                    "u": ur,
                                    "v": vr,
                                    "fc": "#FFFFFF",
                                    "ec": ec,
                                    "tc": "#0f172a",
                                    "kind": "residue",
                                }
                            )
                    if xyz_l is not None:
                        ul, vl = _project_pymol_point(xyz_l, pb_view, pb_fov, pb_w, pb_h)
                        obstacle_anchors.append((ul, vl))
                        if (lc, lr) not in seen_res_callouts and len(seen_res_callouts) < 12:
                            seen_res_callouts.add((lc, lr))
                            callout_specs.append(
                                {
                                    "text": f"{lc}:{r['vaccine_residue']}",
                                    "u": ul,
                                    "v": vl,
                                    "fc": "#FFFFFF",
                                    "ec": "#9333EA",
                                    "tc": "#0f172a",
                                    "kind": "residue",
                                }
                            )
                    if xyz_r is not None and xyz_l is not None:
                        xyz_m = 0.5 * (xyz_r + xyz_l)
                        um, vm = _project_pymol_point(xyz_m, pb_view, pb_fov, pb_w, pb_h)
                        obstacle_anchors.append((um, vm))
                        is_salt = r["interaction_type"] == "Salt Bridge"
                        callout_specs.append(
                            {
                                "text": f"{float(r['distance_angstrom']):.2f} Å",
                                "u": um,
                                "v": vm,
                                "fc": "#FEE2E2" if is_salt else "#FEF3C7",
                                "ec": "#DC2626" if is_salt else "#D97706",
                                "tc": "#7f1d1d" if is_salt else "#78350f",
                                "kind": "distance",
                            }
                        )

                cmd.png(str(panel_b_png), width=pb_w, height=pb_h, dpi=panel_dpi, ray=ray_flag)

                if panel_a_png.exists() and panel_b_png.exists():
                    im_a = np.asarray(Image.open(panel_a_png).convert("RGB"))
                    im_b = np.asarray(Image.open(panel_b_png).convert("RGB"))
                    fig, axes = plt.subplots(1, 2, figsize=(13.8, 6.4), dpi=panel_dpi, facecolor="white")
                    axes[0].imshow(im_a)
                    axes[0].set_title(
                        f"A. Global 3D Docked Complex ({receptor_label} + {cid})",
                        fontsize=11.5, fontweight="bold", pad=10, color="#0f172a",
                    )
                    axes[0].axis("off")

                    ax_b = axes[1]
                    ax_b.imshow(im_b)
                    ax_b.set_xlim(-0.5, pb_w - 0.5)
                    ax_b.set_ylim(pb_h - 0.5, -0.5)
                    ax_b.set_title(
                        "B. Zoomed 3D Binding Interface & Valid Bonds",
                        fontsize=11.5, fontweight="bold", pad=10, color="#0f172a",
                    )
                    ax_b.axis("off")

                    # Place compact Valid Interactions Key box in the emptiest corner
                    fig.canvas.draw()
                    renderer = fig.canvas.get_renderer()
                    inv_data = ax_b.transData.inverted()

                    placed_boxes: List[Tuple[float, float, float, float]] = []
                    if key_bonds:
                        key_lines = ["Valid Interface Bonds:"]
                        for r in key_bonds[:8]:
                            short_t = "Salt" if r["interaction_type"] == "Salt Bridge" else "H-Bond"
                            key_lines.append(
                                f"{r['receptor_chain']}:{r['receptor_residue']}({r['receptor_atom']}) ↔ "
                                f"{r['vaccine_chain']}:{r['vaccine_residue']}({r['vaccine_atom']}) | "
                                f"{short_t} {float(r['distance_angstrom']):.2f} Å"
                            )
                        key_txt = "\n".join(key_lines)
                        corner_specs = [
                            (22.0, 22.0, "left", "top", (22.0, 22.0, 480.0, 240.0)),
                            (pb_w - 22.0, 22.0, "right", "top", (pb_w - 480.0, 22.0, pb_w - 22.0, 240.0)),
                            (22.0, pb_h - 22.0, "left", "bottom", (22.0, pb_h - 240.0, 480.0, pb_h - 22.0)),
                            (pb_w - 22.0, pb_h - 22.0, "right", "bottom", (pb_w - 480.0, pb_h - 240.0, pb_w - 22.0, pb_h - 22.0)),
                        ]

                        def _corner_clearance(rect: Tuple[float, float, float, float]) -> float:
                            rx0, ry0, rx1, ry1 = rect
                            if not obstacle_anchors:
                                return 9999.0
                            min_d = 1e9
                            for au, av in obstacle_anchors:
                                dx = max(rx0 - au, 0.0, au - rx1)
                                dy = max(ry0 - av, 0.0, av - ry1)
                                min_d = min(min_d, math.hypot(dx, dy))
                            return min_d

                        best_corner = max(corner_specs, key=lambda cs: _corner_clearance(cs[4]))
                        kx, ky, kha, kva, _ = best_corner
                        key_artist = ax_b.text(
                            kx,
                            ky,
                            key_txt,
                            ha=kha,
                            va=kva,
                            fontsize=6.8,
                            family="DejaVu Sans",
                            color="#0f172a",
                            bbox=dict(boxstyle="round,pad=0.45", fc="white", ec="#cbd5e1", lw=0.9, alpha=0.92),
                            zorder=12,
                        )
                        fig.canvas.draw()
                        kb_win = (
                            key_artist.get_bbox_patch().get_window_extent(renderer)
                            if key_artist.get_bbox_patch() is not None
                            else key_artist.get_window_extent(renderer)
                        )
                        kb_pts = inv_data.transform(np.array([[kb_win.x0, kb_win.y0], [kb_win.x1, kb_win.y1]]))
                        placed_boxes.append(
                            (
                                float(min(kb_pts[:, 0])),
                                float(min(kb_pts[:, 1])),
                                float(max(kb_pts[:, 0])),
                                float(max(kb_pts[:, 1])),
                            )
                        )

                    # Deterministic 2D bounding-box repulsion / radial-offset solver for callout pills
                    radii = [76.0, 108.0, 145.0, 185.0, 230.0, 280.0]
                    angles_deg = [k * 22.5 for k in range(16)]
                    margin_px = 16.0
                    pad_px = 14.0
                    anchor_clear_px = 46.0

                    for spec in callout_specs:
                        au, av = spec["u"], spec["v"]
                        # Measure exact box half-width and half-height in data (pixel) coordinates
                        probe = ax_b.text(
                            pb_w * 0.5,
                            pb_h * 0.5,
                            spec["text"],
                            ha="center",
                            va="center",
                            fontsize=7.6 if spec["kind"] == "residue" else 7.2,
                            fontweight="bold",
                            bbox=dict(boxstyle="round,pad=0.28", fc=spec["fc"], ec=spec["ec"], lw=1.15),
                        )
                        fig.canvas.draw()
                        p_win = (
                            probe.get_bbox_patch().get_window_extent(renderer)
                            if probe.get_bbox_patch() is not None
                            else probe.get_window_extent(renderer)
                        )
                        p_pts = inv_data.transform(np.array([[p_win.x0, p_win.y0], [p_win.x1, p_win.y1]]))
                        bw = abs(float(p_pts[1, 0] - p_pts[0, 0]))
                        bh = abs(float(p_pts[1, 1] - p_pts[0, 1]))
                        probe.remove()

                        half_w, half_h = 0.5 * bw, 0.5 * bh
                        best_xy: Optional[Tuple[float, float]] = None
                        best_penalty = 1e18

                        for rad in radii:
                            for adeg in angles_deg:
                                arad = math.radians(adeg)
                                cx = au + rad * math.cos(arad)
                                cy = av + rad * math.sin(arad)
                                x0, y0, x1, y1 = cx - half_w, cy - half_h, cx + half_w, cy + half_h

                                if x0 < margin_px or x1 > pb_w - margin_px or y0 < margin_px or y1 > pb_h - margin_px:
                                    continue

                                overlap = False
                                for bx0, by0, bx1, by1 in placed_boxes:
                                    if not (x1 + pad_px < bx0 or x0 - pad_px > bx1 or y1 + pad_px < by0 or y0 - pad_px > by1):
                                        overlap = True
                                        break
                                if overlap:
                                    continue

                                min_anch_d = 1e9
                                for ou, ov in obstacle_anchors:
                                    dx = max(x0 - ou, 0.0, ou - x1)
                                    dy = max(y0 - ov, 0.0, ov - y1)
                                    min_anch_d = min(min_anch_d, math.hypot(dx, dy))

                                anchor_pen = 0.0 if min_anch_d >= anchor_clear_px else (anchor_clear_px - min_anch_d) * 500.0
                                score = rad + anchor_pen
                                if score < best_penalty:
                                    best_penalty = score
                                    best_xy = (cx, cy)
                            if best_xy is not None and best_penalty < 1000.0:
                                break

                        if best_xy is None:
                            cx = min(max(au + 85.0, half_w + margin_px), pb_w - half_w - margin_px)
                            cy = min(max(av - 85.0, half_h + margin_px), pb_h - half_h - margin_px)
                            best_xy = (cx, cy)

                        cx, cy = best_xy
                        placed_boxes.append((cx - half_w, cy - half_h, cx + half_w, cy + half_h))
                        ax_b.annotate(
                            spec["text"],
                            xy=(au, av),
                            xytext=(cx, cy),
                            ha="center",
                            va="center",
                            fontsize=7.6 if spec["kind"] == "residue" else 7.2,
                            fontweight="bold",
                            color=spec["tc"],
                            bbox=dict(
                                boxstyle="round,pad=0.28",
                                fc=spec["fc"],
                                ec=spec["ec"],
                                lw=1.15,
                                alpha=0.96,
                            ),
                            arrowprops=dict(
                                arrowstyle="-",
                                color=spec["ec"],
                                lw=1.15,
                                shrinkA=0,
                                shrinkB=4,
                                alpha=0.90,
                            ),
                            zorder=15 if spec["kind"] == "distance" else 14,
                        )

                    legend_handles = [
                        Patch(facecolor="#2563EB", edgecolor="none", label="Chain A: TLR4"),
                        Patch(facecolor="#0D9488", edgecolor="none", label="Chain C: MD-2"),
                        Patch(facecolor="#9333EA", edgecolor="none", label=f"Chain {', '.join(ligand_chains)}: {cid}"),
                        Line2D([0], [0], color="#F59E0B", lw=2.5, ls="--", label="H-Bonds (2.2-3.5 A)"),
                        Line2D([0], [0], color="#DC2626", lw=2.5, ls="--", label="Salt Bridges (<= 4.0 Å)"),
                    ]
                    fig.legend(
                        handles=legend_handles,
                        loc="lower center",
                        bbox_to_anchor=(0.5, 0.065),
                        ncol=5,
                        frameon=True,
                        facecolor="white",
                        edgecolor="#cbd5e1",
                        fontsize=8.6,
                    )
                    score_txt = f"{server_name} Score: {docking_score}" if docking_score else f"Server: {server_name}"
                    footer = (
                        f"{score_txt}  |  BSA: {stats.get('bsa_angstrom2', 'N/A')} Å²  |  "
                        f"PRODIGY ΔG: {stats.get('delta_g_kcal_mol', 'N/A')} kcal/mol  |  "
                        f"Valid H-Bonds: {stats.get('hydrogen_bonds', 0)}  |  "
                        f"Salt Bridges: {stats.get('salt_bridges', 0)}  |  "
                        f"Interface Pairs: {stats.get('interface_residue_pairs', 0)}"
                    )
                    fig.text(0.5, 0.022, footer, ha="center", va="center", fontsize=8.8, fontweight="bold", color="#334155")
                    plt.tight_layout(rect=[0.0, 0.11, 1.0, 0.98])
                    fig_path.parent.mkdir(parents=True, exist_ok=True)
                    fig.savefig(fig_path, dpi=300, bbox_inches="tight", facecolor="white")
                    plt.close(fig)
                    if fig_path.exists() and fig_path.stat().st_size > 20_000:
                        return "pymol_python_raytraced"
        except Exception as exc:
            print(f"[Step 2.6] Warning: In-process PyMOL rendering failed ({exc}); checking fallbacks.", flush=True)

    pymol_exe = shutil.which("pymol")
    if pymol_exe:
        render_pml = pml_path.with_name(f"{pml_path.stem}_render.pml")
        base_txt = pml_path.read_text(encoding="utf-8")
        render_pml.write_text(
            base_txt + f"\nray 1800, 900\npng {fig_path.resolve().as_posix()}, dpi=300\nquit\n",
            encoding="utf-8",
        )
        try:
            proc = subprocess.run([pymol_exe, "-cq", str(render_pml)], capture_output=True, text=True, timeout=90)
            render_pml.unlink(missing_ok=True)
            if proc.returncode == 0 and fig_path.exists() and fig_path.stat().st_size > 20_000:
                return "pymol_cli"
        except Exception:
            render_pml.unlink(missing_ok=True)
    return None


def _try_render_3d_cartoon_tier2_browser(
    complex_pdb_path: Path,
    fig_path: Path,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
    interactions: Sequence[Dict[str, Any]],
) -> Optional[str]:
    browser_exe = _find_headless_browser()
    if not browser_exe and not shutil.which("playwright"):
        return None

    pdb_text = complex_pdb_path.read_text(encoding="utf-8", errors="replace")
    key_bonds = [r for r in interactions if r["interaction_type"] in {"Salt Bridge", "Hydrogen Bond"}][:12]

    # Build 3Dmol.js HTML with two side-by-side cartoon panels (Global + Zoomed Interface)
    rec_iface_res = sorted({(r["receptor_chain"], int(r["receptor_resnum"])) for r in key_bonds})
    lig_iface_res = sorted({(r["vaccine_chain"], int(r["vaccine_resnum"])) for r in key_bonds})

    # Pre-resolve xyz coordinates for dashed cylinders and labels
    struct = PDBParser(QUIET=True).get_structure("V3D", str(complex_pdb_path))
    model = next(struct.get_models())
    atom_xyz: Dict[Tuple[str, int, str], List[float]] = {}
    for ch in model.get_chains():
        cid = str(ch.id).strip()
        for res in ch.get_residues():
            if res.id[0] != " ":
                continue
            rnum = int(res.id[1])
            for atom in res.get_atoms():
                atom_xyz[(cid, rnum, str(atom.get_name()).strip())] = [float(x) for x in atom.get_coord()]

    bond_specs = []
    for r in key_bonds:
        p1 = atom_xyz.get((r["receptor_chain"], int(r["receptor_resnum"]), r["receptor_atom"]))
        p2 = atom_xyz.get((r["vaccine_chain"], int(r["vaccine_resnum"]), r["vaccine_atom"]))
        if p1 and p2:
            bond_specs.append({
                "start": {"x": p1[0], "y": p1[1], "z": p1[2]},
                "end": {"x": p2[0], "y": p2[1], "z": p2[2]},
                "color": "#dc2626" if r["interaction_type"] == "Salt Bridge" else "#eab308",
                "label": f"{r['distance_angstrom']} A",
            })

    label_specs = []
    for r in key_bonds[:6]:
        p1 = atom_xyz.get((r["receptor_chain"], int(r["receptor_resnum"]), "CA"))
        p2 = atom_xyz.get((r["vaccine_chain"], int(r["vaccine_resnum"]), "CA"))
        if p1:
            label_specs.append({"text": f"{r['receptor_chain']}:{r['receptor_residue']}", "pos": {"x": p1[0], "y": p1[1], "z": p1[2]}, "bg": "#1e3a8a"})
        if p2:
            label_specs.append({"text": f"{r['vaccine_chain']}:{r['vaccine_residue']}", "pos": {"x": p2[0], "y": p2[1], "z": p2[2]}, "bg": "#6b21a8"})

    html_content = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8" />
<script src="https://cdn.jsdelivr.net/npm/3dmol@2.4.2/build/3Dmol-min.js"></script>
<style>
  body {{ margin: 0; padding: 16px; background: #ffffff; font-family: Arial, sans-serif; }}
  .wrap {{ display: flex; gap: 16px; width: 1740px; }}
  .panel {{ width: 860px; border: 1px solid #cbd5e1; border-radius: 8px; padding: 8px; background: #fff; }}
  .title {{ font-size: 18px; font-weight: 700; color: #0f172a; text-align: center; margin-bottom: 6px; }}
  .viewer {{ width: 844px; height: 780px; position: relative; }}
  .legend {{ text-align: center; font-size: 13px; color: #334155; margin-top: 6px; }}
</style>
</head>
<body>
<div class="wrap">
  <div class="panel">
    <div class="title">A. Global 3D Docked Complex (Cartoon Ribbons)</div>
    <div id="v1" class="viewer"></div>
    <div class="legend">TLR4 (Chain A: #2563EB) | MD-2 (Chain C: #0D9488) | Vaccine (Chain B: #9333EA)</div>
  </div>
  <div class="panel">
    <div class="title">B. Zoomed 3D Binding Interface &amp; Valid Intermolecular Bonds</div>
    <div id="v2" class="viewer"></div>
    <div class="legend">Interface Sticks | Yellow Dashed: Valid H-Bonds (2.2–3.5 Å) | Crimson Dashed: Salt Bridges</div>
  </div>
</div>
<script>
const pdbData = {json.dumps(pdb_text)};
const recIface = {json.dumps([{"chain": c, "resi": r} for c, r in rec_iface_res])};
const ligIface = {json.dumps([{"chain": c, "resi": r} for c, r in lig_iface_res])};
const bondSpecs = {json.dumps(bond_specs)};
const labelSpecs = {json.dumps(label_specs)};

function styleViewer(v) {{
  v.addModel(pdbData, "pdb");
  v.setStyle({{chain: "A"}}, {{cartoon: {{color: "#2563EB"}}}});
  v.setStyle({{chain: "C"}}, {{cartoon: {{color: "#0D9488"}}}});
  v.setStyle({{chain: "B"}}, {{cartoon: {{color: "#9333EA"}}}});
}}

if (typeof $3Dmol !== "undefined") {{
  const v1 = $3Dmol.createViewer("v1", {{backgroundColor: "white"}});
  styleViewer(v1);
  v1.zoomTo();
  v1.render();

  const v2 = $3Dmol.createViewer("v2", {{backgroundColor: "white"}});
  styleViewer(v2);
  recIface.forEach(x => v2.addStyle({{chain: x.chain, resi: x.resi}}, {{stick: {{colorscheme: "blueCarbon", radius: 0.22}}}}));
  ligIface.forEach(x => v2.addStyle({{chain: x.chain, resi: x.resi}}, {{stick: {{colorscheme: "purpleCarbon", radius: 0.22}}}}));
  bondSpecs.forEach(b => {{
    v2.addCylinder({{start: b.start, end: b.end, radius: 0.12, dashed: true, fromCap: 1, toCap: 1, color: b.color}});
  }});
  labelSpecs.forEach(l => {{
    v2.addLabel(l.text, {{position: l.pos, backgroundColor: l.bg, fontColor: "white", fontSize: 12, backgroundOpacity: 0.85}});
  }});
  const ifaceSels = recIface.concat(ligIface);
  if (ifaceSels.length > 0) {{
    v2.zoomTo({{or: ifaceSels}});
  }} else {{
    v2.zoomTo();
  }}
  v2.render();
  window.__RENDER_DONE = true;
}}
</script>
</body>
</html>
"""
    if not browser_exe:
        return None
    with tempfile.TemporaryDirectory(prefix="dock3d_") as tmpd:
        html_path = Path(tmpd) / "view3d.html"
        html_path.write_text(html_content, encoding="utf-8")
        try:
            cmd = [
                browser_exe,
                "--headless=new",
                "--disable-gpu-sandbox",
                "--use-gl=angle",
                "--use-angle=swiftshader",
                "--enable-webgl",
                "--ignore-gpu-blocklist",
                "--virtual-time-budget=6000",
                "--window-size=1800,900",
                f"--screenshot={fig_path.resolve()}",
                html_path.resolve().as_uri(),
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
            if proc.returncode == 0 and fig_path.exists() and fig_path.stat().st_size > 25_000 and plt is not None:
                arr = plt.imread(str(fig_path))
                # Ensure the 3Dmol canvas actually rendered non-white pixels inside the viewer area
                center_crop = arr[120:760, 80:800, :3]
                if float(np.std(center_crop)) > 0.03:
                    return f"headless_3dmol_{Path(browser_exe).stem}"
        except Exception:
            pass
    return None


def generate_complex_3d_bond_figure(
    fig_path: Path,
    cid: str,
    receptor_label: str,
    model: Any,
    receptor_chains: Sequence[str],
    ligand_chains: Sequence[str],
    interactions: Sequence[Dict[str, Any]],
) -> None:
    """Render a smooth-ribbon 3D projected complex & zoomed interface figure (Tier 3 fallback)."""
    if plt is None or LineCollection is None or FontProperties is None or to_rgba is None:
        raise ImportError("Matplotlib collections and font utilities are required for the 3D docking figure.")

    chain_residues: Dict[str, List[Any]] = {}
    residue_lookup: Dict[Tuple[str, int], Any] = {}
    all_coords: List[np.ndarray] = []
    receptor_coords: List[np.ndarray] = []
    ligand_coords: List[np.ndarray] = []
    receptor_keys = {
        (str(row["receptor_chain"]), int(row["receptor_resnum"])) for row in interactions
    }
    ligand_keys = {
        (str(row["vaccine_chain"]), int(row["vaccine_resnum"])) for row in interactions
    }

    for chain in model.get_chains():
        chain_id = str(chain.id).strip()
        if chain_id not in set(receptor_chains) | set(ligand_chains):
            continue
        residues = [
            residue for residue in chain.get_residues()
            if residue.id[0] == " " and "CA" in residue
        ]
        chain_residues[chain_id] = residues
        for residue in residues:
            residue_number = int(residue.id[1])
            residue_lookup[(chain_id, residue_number)] = residue
            coord = np.asarray(residue["CA"].get_coord(), dtype=float)
            all_coords.append(coord)
            (receptor_coords if chain_id in receptor_chains else ligand_coords).append(coord)

    if not receptor_coords or not ligand_coords:
        raise RuntimeError("Cannot render docked complex without receptor and vaccine CA coordinates.")

    def residue_ca(chain_id: str, residue_number: int) -> np.ndarray:
        residue = residue_lookup.get((chain_id, residue_number))
        if residue is None or "CA" not in residue:
            raise RuntimeError(f"Missing CA atom for interface residue {chain_id}:{residue_number}.")
        return np.asarray(residue["CA"].get_coord(), dtype=float)

    interface_coords = np.asarray(
        [residue_ca(chain_id, number) for chain_id, number in sorted(receptor_keys | ligand_keys)]
    )
    if not len(interface_coords):
        raise RuntimeError("No interface residues available for the 3D view.")
    receptor_centroid = np.mean(np.asarray(receptor_coords), axis=0)
    ligand_centroid = np.mean(np.asarray(ligand_coords), axis=0)
    separation = ligand_centroid - receptor_centroid
    if np.linalg.norm(separation) <= 1e-8:
        raise RuntimeError("Receptor and vaccine centroids coincide; cannot orient the 3D view.")
    e_x = separation / np.linalg.norm(separation)

    centered_interface = interface_coords - np.mean(interface_coords, axis=0)
    centered_interface -= np.outer(centered_interface @ e_x, e_x)
    _, _, vh = np.linalg.svd(centered_interface, full_matrices=False)
    e_y = vh[0] - np.dot(vh[0], e_x) * e_x
    if np.linalg.norm(e_y) <= 1e-8:
        fallback = np.eye(3)[int(np.argmin(np.abs(e_x)))]
        e_y = fallback - np.dot(fallback, e_x) * e_x
    e_y /= np.linalg.norm(e_y)
    if e_y[int(np.argmax(np.abs(e_y)))] < 0:
        e_y *= -1
    e_z = np.cross(e_x, e_y)
    e_z /= np.linalg.norm(e_z)
    e_y = np.cross(e_z, e_x)
    origin = np.mean(interface_coords, axis=0)
    basis = np.column_stack((e_x, e_y, e_z))

    def project(coord: np.ndarray) -> np.ndarray:
        return (np.asarray(coord, dtype=float) - origin) @ basis

    projected_ca = {
        key: project(np.asarray(residue["CA"].get_coord(), dtype=float))
        for key, residue in residue_lookup.items()
    }
    atom_lookup: Dict[Tuple[str, int, str], np.ndarray] = {}
    for (chain_id, residue_number), residue in residue_lookup.items():
        for atom in residue.get_atoms():
            atom_lookup[(chain_id, residue_number, str(atom.get_name()).strip())] = project(
                np.asarray(atom.get_coord(), dtype=float)
            )

    def interaction_atom(row: Dict[str, Any], side: str) -> np.ndarray:
        chain_id = str(row[f"{side}_chain"])
        residue_number = int(row[f"{side}_resnum"])
        atom_name = str(row[f"{side}_atom"]).strip()
        key = (chain_id, residue_number, atom_name)
        if key not in atom_lookup:
            raise RuntimeError(f"Missing interaction atom {chain_id}:{residue_number}:{atom_name}.")
        return atom_lookup[key]

    def draw_backbones(
        axis: Any,
        chain_ids: Sequence[str],
        colors: Dict[str, str],
        selected: Optional[Dict[str, Set[int]]] = None,
        linewidth: float = 2.6,
    ) -> None:
        for chain_id in chain_ids:
            residues = chain_residues.get(chain_id, [])
            allowed = selected.get(chain_id, set()) if selected is not None else set(range(len(residues)))
            segments: List[np.ndarray] = []
            depths: List[float] = []
            # Smooth Catmull-Rom ribbon interpolation across contiguous backbone CA traces
            pts_run: List[np.ndarray] = []

            def _flush_run() -> None:
                if len(pts_run) < 2:
                    pts_run.clear()
                    return
                arr = np.asarray(pts_run, dtype=float)
                interp_pts: List[np.ndarray] = []
                for k_i in range(len(arr) - 1):
                    p0 = arr[max(0, k_i - 1)]
                    p1 = arr[k_i]
                    p2 = arr[k_i + 1]
                    p3 = arr[min(len(arr) - 1, k_i + 2)]
                    for t in (0.0, 0.33, 0.67):
                        t2 = t * t
                        t3 = t2 * t
                        pt = 0.5 * (
                            (2.0 * p1)
                            + (-p0 + p2) * t
                            + (2.0 * p0 - 5.0 * p1 + 4.0 * p2 - p3) * t2
                            + (-p0 + 3.0 * p1 - 3.0 * p2 + p3) * t3
                        )
                        interp_pts.append(pt)
                interp_pts.append(arr[-1])
                for k_i in range(len(interp_pts) - 1):
                    segments.append(np.vstack((interp_pts[k_i][:2], interp_pts[k_i + 1][:2])))
                    depths.append(float((interp_pts[k_i][2] + interp_pts[k_i + 1][2]) / 2.0))
                pts_run.clear()

            for idx in range(len(residues)):
                if idx not in allowed:
                    _flush_run()
                    continue
                p_proj = projected_ca[(chain_id, int(residues[idx].id[1]))]
                if pts_run:
                    prev_ca = np.asarray(residues[idx - 1]["CA"].get_coord(), dtype=float)
                    cur_ca = np.asarray(residues[idx]["CA"].get_coord(), dtype=float)
                    if np.linalg.norm(cur_ca - prev_ca) > 5.5:
                        _flush_run()
                pts_run.append(p_proj)
            _flush_run()

            if not segments:
                continue
            depth_values = np.asarray(depths)
            depth_span = max(float(np.ptp(depth_values)), 1.0)
            order = np.argsort(depth_values)
            base_col = colors[chain_id]
            outline_cols = [to_rgba("#ffffff", 0.55) for _ in order]
            outline_widths = [
                linewidth * (1.25 + 0.30 * (depths[idx] - float(np.min(depth_values))) / depth_span)
                for idx in order
            ]
            colors_depth = [
                to_rgba(base_col, 0.52 + 0.44 * (depths[idx] - float(np.min(depth_values))) / depth_span)
                for idx in order
            ]
            widths = [
                linewidth * (0.90 + 0.30 * (depths[idx] - float(np.min(depth_values))) / depth_span)
                for idx in order
            ]
            ordered_segs = [segments[idx] for idx in order]
            axis.add_collection(LineCollection(
                ordered_segs, colors=outline_cols, linewidths=outline_widths,
                capstyle="round", joinstyle="round", zorder=1.8,
            ))
            axis.add_collection(LineCollection(
                ordered_segs, colors=colors_depth, linewidths=widths,
                capstyle="round", joinstyle="round", zorder=2,
            ))

    key_bonds = sorted(
        (row for row in interactions if row["interaction_type"] in {"Salt Bridge", "Hydrogen Bond"}),
        key=lambda row: (
            0 if row["interaction_type"] == "Salt Bridge" else 1,
            float(row["distance_angstrom"]),
        ),
    )
    fig, (ax_global, ax_zoom) = plt.subplots(1, 2, figsize=(17, 8.5), dpi=300)
    rec_colors = {chain_id: ("#0d9488" if chain_id.upper() == "C" else "#2563eb") for chain_id in receptor_chains}
    lig_colors = {chain_id: "#9333ea" for chain_id in ligand_chains}
    draw_backbones(ax_global, receptor_chains, rec_colors)
    draw_backbones(ax_global, ligand_chains, lig_colors)

    rec_iface = np.asarray([projected_ca[key] for key in sorted(receptor_keys)])
    lig_iface = np.asarray([projected_ca[key] for key in sorted(ligand_keys)])
    for points, color in ((rec_iface, "#1d4ed8"), (lig_iface, "#9333ea")):
        if len(points):
            ax_global.scatter(points[:, 0], points[:, 1], s=52, c=color, alpha=0.20, linewidths=0, zorder=3)
            ax_global.scatter(points[:, 0], points[:, 1], s=13, c=color, edgecolors="white",
                              linewidths=0.35, zorder=4)

    def add_bond_collection(axis: Any, linewidth_salt: float, linewidth_hbond: float) -> None:
        segments: List[np.ndarray] = []
        colors: List[str] = []
        styles: List[str] = []
        widths: List[float] = []
        for row in key_bonds:
            p1, p2 = interaction_atom(row, "receptor"), interaction_atom(row, "vaccine")
            segments.append(np.vstack((p1[:2], p2[:2])))
            salt = row["interaction_type"] == "Salt Bridge"
            colors.append("#dc2626" if salt else "#0d9488")
            styles.append("solid" if salt else "dashed")
            widths.append(linewidth_salt if salt else linewidth_hbond)
        if segments:
            axis.add_collection(LineCollection(
                segments, colors=colors, linestyles=styles, linewidths=widths, alpha=0.9, zorder=6,
            ))

    add_bond_collection(ax_global, 1.45, 1.05)
    all_projected = np.asarray([project(coord) for coord in all_coords])
    global_pad = 0.06 * max(float(np.ptp(all_projected[:, 0])), float(np.ptp(all_projected[:, 1])), 1.0)
    global_xlim = (float(np.min(all_projected[:, 0]) - global_pad),
                   float(np.max(all_projected[:, 0]) + global_pad))
    global_ylim = (float(np.min(all_projected[:, 1]) - global_pad),
                   float(np.max(all_projected[:, 1]) + global_pad))
    ax_global.set_xlim(*global_xlim)
    ax_global.set_ylim(*global_ylim)
    ax_global.set_aspect("equal", adjustable="box")
    ax_global.axis("off")
    ax_global.set_title("A. Global 3D Docked Complex", fontsize=13, fontweight="bold", pad=12)

    iface_xy = np.vstack((rec_iface[:, :2], lig_iface[:, :2]))
    zoom_pad = max(float(np.ptp(iface_xy[:, 0])), float(np.ptp(iface_xy[:, 1])), 10.0) * 0.17 + 5.0
    zoom_xlim = (float(np.min(iface_xy[:, 0]) - zoom_pad), float(np.max(iface_xy[:, 0]) + zoom_pad))
    zoom_ylim = (float(np.min(iface_xy[:, 1]) - zoom_pad), float(np.max(iface_xy[:, 1]) + zoom_pad))
    if Rectangle is not None:
        ax_global.add_patch(Rectangle(
            (zoom_xlim[0], zoom_ylim[0]), zoom_xlim[1] - zoom_xlim[0], zoom_ylim[1] - zoom_ylim[0],
            fill=False, edgecolor="#0f172a", linewidth=1.0, linestyle=(0, (4, 3)), zorder=7,
        ))

    residue_index = {
        (chain_id, int(residue.id[1])): index
        for chain_id, residues in chain_residues.items()
        for index, residue in enumerate(residues)
    }
    selected_indices: Dict[str, Set[int]] = {}
    for chain_ids, keys in ((receptor_chains, receptor_keys), (ligand_chains, ligand_keys)):
        for chain_id in chain_ids:
            selected_indices[chain_id] = set()
            for key_chain, residue_number in keys:
                if key_chain != chain_id:
                    continue
                idx = residue_index.get((chain_id, residue_number))
                if idx is not None:
                    selected_indices[chain_id].update(
                        range(max(0, idx - 4), min(len(chain_residues[chain_id]), idx + 5))
                    )

    draw_backbones(ax_zoom, receptor_chains, {key: "#1d4ed8" for key in receptor_chains},
                   selected_indices, linewidth=2.6)
    draw_backbones(ax_zoom, ligand_chains, lig_colors, selected_indices, linewidth=2.6)
    for keys, color in ((receptor_keys, "#1d4ed8"), (ligand_keys, "#7c3aed")):
        points = np.asarray([projected_ca[key] for key in sorted(keys)])
        if len(points):
            ax_zoom.scatter(points[:, 0], points[:, 1], s=68, c=color, alpha=0.2, linewidths=0, zorder=3)
            ax_zoom.scatter(points[:, 0], points[:, 1], s=21, c=color, edgecolors="white",
                            linewidths=0.6, zorder=5)
    add_bond_collection(ax_zoom, 2.2, 1.7)
    atom_points = np.asarray([
        interaction_atom(row, side)
        for row in key_bonds
        for side in ("receptor", "vaccine")
    ])
    if len(atom_points):
        ax_zoom.scatter(atom_points[:, 0], atom_points[:, 1], s=9, c="#0f172a", alpha=0.55, zorder=7)
    zoom_ca = np.asarray([
        projected_ca[(chain_id, int(chain_residues[chain_id][idx].id[1]))]
        for chain_id, indices in selected_indices.items()
        for idx in sorted(indices)
    ])
    zoom_xlim = (min(zoom_xlim[0], float(np.min(zoom_ca[:, 0]) - 5)),
                 max(zoom_xlim[1], float(np.max(zoom_ca[:, 0]) + 5)))
    zoom_ylim = (min(zoom_ylim[0], float(np.min(zoom_ca[:, 1]) - 5)),
                 max(zoom_ylim[1], float(np.max(zoom_ca[:, 1]) + 5)))
    ax_zoom.set_xlim(*zoom_xlim)
    ax_zoom.set_ylim(*zoom_ylim)
    ax_zoom.set_aspect("equal", adjustable="box")
    ax_zoom.axis("off")
    ax_zoom.set_title("B. Zoomed 3D Binding Interface & Intermolecular Bonds",
                      fontsize=13, fontweight="bold", pad=12)

    # Distance pills are positioned at bond midpoints with deterministic offset fallback.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    distance_boxes: List[Any] = []
    offsets = [
        (0, 14), (0, -14), (14, 0), (-14, 0), (0, 24), (0, -24),
        (24, 10), (-24, -10), (24, -10), (-24, 10), (34, 0), (-34, 0),
    ]
    for row in key_bonds[:6]:
        p1, p2 = interaction_atom(row, "receptor"), interaction_atom(row, "vaccine")
        midpoint = (p1[:2] + p2[:2]) / 2
        for offset in offsets:
            artist = ax_zoom.annotate(
                f"{float(row['distance_angstrom']):.2f} Å",
                xy=midpoint, xytext=offset, textcoords="offset points",
                ha="center", va="center", fontsize=7.0, color="#0f172a",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#cbd5e1", lw=0.5, alpha=0.96),
                zorder=9,
            )
            fig.canvas.draw()
            candidate_patch = artist.get_bbox_patch()
            candidate_box = (
                candidate_patch.get_window_extent(renderer)
                if candidate_patch is not None
                else artist.get_window_extent(renderer)
            ).expanded(1.15, 1.25)
            if all(not candidate_box.overlaps(box) for box in distance_boxes):
                distance_boxes.append(candidate_box)
                break
            artist.remove()

    # Pick all distinct salt-bridge residues first, then the shortest H-bond partners.
    label_keys: List[Tuple[str, int, str]] = []
    seen: Set[Tuple[str, int]] = set()
    for row in key_bonds:
        for side in ("receptor", "vaccine"):
            key = (str(row[f"{side}_chain"]), int(row[f"{side}_resnum"]))
            if key not in seen:
                seen.add(key)
                label_keys.append((key[0], key[1], str(row[f"{side}_residue"])))
            if len(label_keys) >= 12:
                break
        if len(label_keys) >= 12:
            break

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    axes_box = ax_zoom.get_window_extent(renderer)
    font_prop = FontProperties(size=7.4, weight="bold")
    occupied: List[Tuple[float, float, float, float]] = [
        (box.x0 - axes_box.x0, box.y0 - axes_box.y0,
         box.x1 - axes_box.x0, box.y1 - axes_box.y0)
        for box in distance_boxes
    ]
    slots = [0.08 + i * 0.084 for i in range(11)]
    label_slots = [(x, y) for y in (0.08, 0.92) for x in slots]
    label_slots += [(x, y) for x in (0.055, 0.945) for y in (0.15 + i * 0.087 for i in range(9))]
    label_slots += [(x, y) for x in (0.18, 0.32, 0.50, 0.68, 0.82) for y in (0.24, 0.76)]

    label_artists: List[Any] = []
    for chain_id, residue_number, residue_name in label_keys:
        target = projected_ca[(chain_id, residue_number)]
        target_fraction = (
            (target[0] - zoom_xlim[0]) / (zoom_xlim[1] - zoom_xlim[0]),
            (target[1] - zoom_ylim[0]) / (zoom_ylim[1] - zoom_ylim[0]),
        )
        label = f"{chain_id}:{residue_name}"
        text_width, text_height, _ = renderer.get_text_width_height_descent(label, font_prop, ismath=False)
        box_width, box_height = text_width + 13, text_height + 9
        candidates = sorted(
            label_slots,
            key=lambda xy: (
                min(xy[0], 1 - xy[0], xy[1], 1 - xy[1]),
                (xy[0] - target_fraction[0]) ** 2 + (xy[1] - target_fraction[1]) ** 2,
            ),
        )
        placed = False
        for fx, fy in candidates:
            cx, cy = fx * axes_box.width, fy * axes_box.height
            box = (cx - box_width / 2, cy - box_height / 2, cx + box_width / 2, cy + box_height / 2)
            if box[0] < 2 or box[1] < 2 or box[2] > axes_box.width - 2 or box[3] > axes_box.height - 2:
                continue
            if any(
                box[0] < other[2] + 3 and box[2] + 3 > other[0]
                and box[1] < other[3] + 3 and box[3] + 3 > other[1]
                for other in occupied
            ):
                continue
            occupied.append(box)
            face, edge, ink = (
                ("#eff6ff", "#2563eb", "#1e3a8a")
                if chain_id in receptor_chains
                else ("#f5f3ff", "#7c3aed", "#4c1d95")
            )
            label_artist = ax_zoom.annotate(
                label, xy=target[:2], xycoords="data", xytext=(fx, fy), textcoords="axes fraction",
                ha="center", va="center", fontsize=7.4, fontweight="bold", color=ink,
                bbox=dict(boxstyle="round,pad=0.3", fc=face, ec=edge, lw=0.8, alpha=0.98),
                arrowprops=dict(arrowstyle="-", color=edge, lw=0.75, alpha=0.8),
                zorder=10,
            )
            label_artists.append(label_artist)
            placed = True
            break
        if not placed:
            raise RuntimeError(f"Could not place a non-overlapping label for interface residue {label}.")

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    actual_label_boxes = []
    for artist in label_artists:
        patch = artist.get_bbox_patch()
        box = patch.get_window_extent(renderer).expanded(1.02, 1.05) if patch is not None else artist.get_window_extent(renderer)
        if any(box.overlaps(previous) for previous in actual_label_boxes + distance_boxes):
            raise RuntimeError("Rendered interface residue or bond-distance labels overlap.")
        actual_label_boxes.append(box)

    ax_global.legend(
        handles=[
            Line2D([0], [0], color="#2563eb", lw=2.8, label="TLR4 Receptor (Chain A)"),
            Line2D([0], [0], color="#0d9488", lw=2.8, label="MD-2 Co-Receptor (Chain C)"),
            Line2D([0], [0], color="#9333ea", lw=2.8, label="Vaccine Construct (Chain B)"),
            Line2D([0], [0], color="#dc2626", lw=2.2, label="Salt Bridges"),
            Line2D([0], [0], color="#0d9488", lw=1.7, ls="--", label="Valid Hydrogen Bonds"),
        ],
        loc="lower center", bbox_to_anchor=(0.5, -0.05), ncol=3,
        frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.3,
    )
    fig.subplots_adjust(left=0.025, right=0.985, top=0.91, bottom=0.08, wspace=0.12)
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, dpi=300, bbox_inches="tight", facecolor="white")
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
        description="Step 2.6: TLR4-Vaccine Molecular Docking Preparation & Interface Bond Analysis.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument(
        "--prepare-docking",
        action="store_true",
        help="Phase 1: Fetch/clean receptor PDB, export vaccine ligand PDB, and print server instructions.",
    )
    parser.add_argument(
        "--receptor-pdb-id",
        default="4G8A",
        help="RCSB PDB ID for receptor (default: 4G8A — Human TLR4/MD-2 complex).",
    )
    parser.add_argument(
        "--receptor-name",
        default=None,
        help="Optional human-readable receptor name (e.g. 'TLR5', 'TLR2/TLR1'). Auto-resolved for standard PDBs if omitted.",
    )
    parser.add_argument(
        "--receptor-file",
        default=None,
        help="Optional local receptor PDB/CIF file instead of downloading from RCSB.",
    )
    parser.add_argument(
        "--clean-receptor-chains",
        default=None,
        help="Comma-separated chains to retain when cleaning receptor (defaults to 'A,C' for 4G8A; all chains for other PDBs).",
    )
    parser.add_argument(
        "--vaccine-pdb",
        default=None,
        help="Optional override path to vaccine PDB (default: auto-selects Step 2.5b refined or Step 2.5 PDB).",
    )
    parser.add_argument(
        "--docked-complex",
        default=None,
        help="Phase 2: Path to docked receptor-vaccine complex (.pdb, .cif, directory, or .zip archive).",
    )
    parser.add_argument(
        "--receptor-chains",
        default=None,
        help="Optional comma-separated receptor chain IDs in the docked complex (validated against prepared receptor sequences; auto-detected by exact sequence identity if omitted).",
    )
    parser.add_argument(
        "--ligand-chains",
        default=None,
        help="Optional comma-separated vaccine/ligand chain IDs in the docked complex (validated against the expected construct sequence; auto-detected by exact sequence identity if omitted).",
    )
    parser.add_argument(
        "--construct-id",
        default=None,
        help="Optional construct ID (Tier-1 override; otherwise resolved from Step 2.5 metrics or exact sequence alignment against Step 2.3 FASTA).",
    )
    parser.add_argument(
        "--server-name",
        default="HDOCK / ClusPro 2.0",
        help="Docking server name for reporting (e.g. ClusPro 2.0, HDOCK, HADDOCK 2.4, Boltz-1/2, Chai-1).",
    )
    parser.add_argument(
        "--docking-score",
        default=None,
        help="Optional docking energy/score reported by the server (e.g. '-303.57').",
    )
    parser.add_argument(
        "--confidence-score",
        default=None,
        help="Optional docking confidence score reported by the server (e.g. '0.9557').",
    )
    parser.add_argument(
        "--ligand-rmsd",
        default=None,
        help="Optional ligand RMSD reported by the docking server (e.g. '72.95').",
    )
    parser.add_argument(
        "--contact-cutoff",
        type=float,
        default=4.5,
        help="Heavy-atom interface distance cutoff in Angstroms (default: 4.5).",
    )
    parser.add_argument(
        "--force-dock-flexible",
        action="store_true",
        help="Override WARN_FLEXIBLE_CHIMERA block from Step 2.5 and record override in telemetry.",
    )
    parser.add_argument(
        "--exploratory-override",
        action="store_true",
        help="Opt-in override allowing exploratory docking despite Step 2.5 hard-blocks or missing step2_5_metrics.json (stamps EXPLORATORY_NOT_FOR_PUBLICATION).",
    )
    parser.add_argument(
        "--render-mode",
        choices=["fast", "publication"],
        default="fast",
        help="3D complex rendering mode: 'fast' (<15s OpenGL/low-DPI, default) or 'publication' (300-DPI PyMOL ray-tracing).",
    )
    return parser.parse_args()


STANDARD_RECEPTORS = {
    "4G8A": "TLR4/MD-2",
    "2Z7X": "TLR2/TLR1",
    "1ZIW": "TLR3",
    "3V47": "TLR5",
}


def resolve_receptor_label(pdb_id: str, receptor_name: str | None = None) -> str:
    """Resolve a human-readable receptor label from --receptor-name or STANDARD_RECEPTORS."""
    pid = (pdb_id or "").strip().upper()
    if receptor_name and receptor_name.strip():
        return f"{receptor_name.strip()} ({pid})" if pid else receptor_name.strip()
    if pid in STANDARD_RECEPTORS:
        return f"{STANDARD_RECEPTORS[pid]} ({pid})"
    return f"Receptor ({pid})" if pid else "Receptor"


def main() -> int:
    start_time = time.perf_counter()
    args = parse_args()
    run_dir = Path(args.run_dir)
    structures_dir = run_dir / "structures"
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"

    for d in (structures_dir, tables_dir, seqs_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    # ENG-V2-21, UX-V2-10, UX-V2-11, UX-V2-12: Strict construct identity + non-short-circuit gate evaluation
    cid: Optional[str] = args.construct_id.strip() if args.construct_id else None
    adj_name: str = "Unknown"
    construct_id_source: str = "cli" if cid else ""
    step25_gate_warnings: List[str] = []
    step25_fold_status: Optional[str] = None
    step25_structure_source: Optional[str] = None
    step25_docking_permitted: Optional[bool] = None
    step25_metrics_path = metrics_dir / "step2_5_metrics.json"
    hard_block_reasons: List[str] = []
    m25: Dict[str, Any] = {}

    if step25_metrics_path.exists():
        m25 = json.loads(step25_metrics_path.read_text(encoding="utf-8"))
        if not cid and m25.get("construct_id"):
            cid = str(m25["construct_id"]).strip()
            construct_id_source = "step2_5_metrics"
        if m25.get("adjuvant_name"):
            adj_name = str(m25["adjuvant_name"]).strip()
        step25_fold_status = m25.get("fold_status")
        step25_structure_source = m25.get("structure_source") or (m25.get("parameters") or {}).get("structure_source")
        step25_docking_permitted = m25.get("docking_permitted")

        # UX-V2-10: Evaluate BOTH docking_permitted and fold_status together (never short-circuit)
        if step25_docking_permitted is False:
            hard_block_reasons.append(
                f"LICENSE_GATE_BLOCK: docking_permitted=False in {step25_metrics_path} "
                f"(structure_source='{step25_structure_source}'). Structures from AlphaFold 3 Server "
                f"cannot be used for downstream docking; re-fold with an open-license predictor "
                f"(colabfold, boltz1, chai1)."
            )
        if step25_fold_status == "FAIL_LOW_CONFIDENCE_FOLD":
            hard_block_reasons.append(
                f"FOLD_GATE_BLOCK: fold_status='FAIL_LOW_CONFIDENCE_FOLD' in {step25_metrics_path}. "
                f"Downstream docking is hard-blocked due to low-confidence fold."
            )
        elif step25_fold_status == "WARN_FLEXIBLE_CHIMERA":
            if not args.force_dock_flexible:
                hard_block_reasons.append(
                    f"FOLD_GATE_BLOCK: fold_status='WARN_FLEXIBLE_CHIMERA' in {step25_metrics_path}. "
                    f"Docking is blocked by default; pass --force-dock-flexible or --exploratory-override."
                )
            else:
                step25_gate_warnings.append(
                    "FORCE_DOCK_FLEXIBLE_OVERRIDE: Docking proceeded despite fold_status=WARN_FLEXIBLE_CHIMERA."
                )
        elif step25_fold_status == "CONDITIONAL_REFINABLE":
            step25_gate_warnings.append(
                "CONDITIONAL_FOLD_WARNING: Step 2.5 fold_status=CONDITIONAL_REFINABLE; interpret docking pose with caution."
            )
    else:
        hard_block_reasons.append(
            f"MISSING_STEP2_5_METRICS: {step25_metrics_path} not found. Run Step 2.5 first or pass --exploratory-override."
        )

    if hard_block_reasons:
        if not args.exploratory_override:
            print("[Step 2.6] HARD GATE BLOCK (all active reasons):", file=sys.stderr, flush=True)
            for reason in hard_block_reasons:
                print(f"  - {reason}", file=sys.stderr, flush=True)
            return 2
        step25_gate_warnings.append(
            "EXPLORATORY_NOT_FOR_PUBLICATION: --exploratory-override bypassed Step 2.5 gate block(s): "
            + " | ".join(hard_block_reasons)
        )
        try:
            from run_state import record_decision

            record_decision(
                run_dir,
                "step2_6",
                "EXPLORATORY_NOT_FOR_PUBLICATION: --exploratory-override enabled for Step 2.6 docking.",
                propagate_stale=False,
            )
        except Exception:
            pass

    step23_fasta = seqs_dir / "step2_3_mesv_constructs.fasta"

    # Helper for Tier-3 lookup and adjuvant resolution from step2_3_construct_architecture.csv
    def _resolve_adjuvant_for_cid(target_cid: str) -> str:
        arch_p = tables_dir / "step2_3_construct_architecture.csv"
        if arch_p.exists():
            with arch_p.open("r", newline="", encoding="utf-8-sig") as fh:
                for row in csv.DictReader(fh):
                    if str(row.get("construct_id") or "").strip().lower() == target_cid.lower():
                        return str(row.get("adjuvant_name") or "Unknown").strip()
        return "Unknown"

    if cid and adj_name == "Unknown":
        adj_name = _resolve_adjuvant_for_cid(cid)

    # --- Phase 1: Prepare Receptor & Vaccine Ligand PDBs ---
    if args.prepare_docking:
        vac_src, vac_label = resolve_vaccine_pdb(structures_dir, args.vaccine_pdb)
        if not cid:
            vac_seq_tmp = extract_pdb_sequence(vac_src)
            matched = match_sequence_to_step23_fasta(vac_seq_tmp, step23_fasta)
            if matched:
                cid, adj_name, _ = matched
                construct_id_source = "step2_3_fasta_alignment"
            else:
                cid = "UNKNOWN_CONSTRUCT"
                adj_name = "Unknown"
                construct_id_source = "unresolved"

        pdb_id_upper = args.receptor_pdb_id.strip().upper()
        # ENG-V2-20: Consistent uppercase PDB ID casing with case-insensitive fallback for existing files
        rec_out = structures_dir / f"step2_6_receptor_{pdb_id_upper}.pdb"
        if args.receptor_file:
            raw_rec = Path(args.receptor_file)
        else:
            raw_rec = structures_dir / f"{pdb_id_upper}_raw.pdb"
            raw_rec_lower = structures_dir / f"{pdb_id_upper.lower()}_raw.pdb"
            if not raw_rec.exists() and raw_rec_lower.exists():
                raw_rec = raw_rec_lower
            elif not raw_rec.exists():
                print(f"[Step 2.6] Downloading receptor PDB {pdb_id_upper} from RCSB PDB...", flush=True)
                fetch_rcsb_pdb(pdb_id_upper, raw_rec)

        if args.clean_receptor_chains is not None:
            chain_filter = {c.strip() for c in args.clean_receptor_chains.split(",") if c.strip()} or None
        elif pdb_id_upper == "4G8A" and not args.receptor_file:
            chain_filter = {"A", "C"}
        else:
            chain_filter = None
        rec_info = clean_receptor_pdb(raw_rec, rec_out, chains=chain_filter)

        # ENG-V2-19: Assign non-colliding chain ID (e.g. 'L', avoiding receptor chains A/C)
        vac_out = structures_dir / "step2_6_ligand_vaccine.pdb"
        avoid_set = set(rec_info.get("chains") or []) | {"A", "C"}
        assigned_lig_chain = assign_non_colliding_ligand_chain(vac_src, vac_out, avoid_chains=avoid_set, preferred_chain="L")
        vac_len = count_pdb_residues(vac_out)
        receptor_label = resolve_receptor_label(pdb_id_upper, args.receptor_name)

        print(f"[Step 2.6] Docking Inputs Ready:")
        print(f"  - Receptor PDB ({receptor_label}, chains {rec_info['chains']}, {rec_info['total_residues']} aa): {rec_out}")
        print(f"  - Ligand PDB   ({cid} / {vac_label}, chain {assigned_lig_chain}, {vac_len} aa): {vac_out}")
        print("\n[Step 2.6] External docking servers & options (authoritative; see SKILL.md):")
        for _line in external_guidance_lines("step2_6"):
            print(f"  * {_line}")
        print("  ClusPro 2.0: https://cluspro.bu.edu/ | HDOCK: http://hdock.phys.hust.edu.cn/ | HADDOCK 2.4: https://wenmr.science.uu.nl/haddock2.4/")
        print("\n[Step 2.6] Upload the Receptor PDB as Receptor and Ligand PDB as Ligand.")
        print("  Once docking finishes, download the top complex (.pdb / .cif / .zip) and provide its path.")
        # B-16: prepare-docking is an awaiting external gate (exit 3).
        gate_meta = {
            "step": "2.6_molecular_docking",
            "status": "AWAITING_EXTERNAL_DOCKING",
            "qc_status": "AWAITING_EXTERNAL_DOCKING",
            "construct_id": cid,
            "adjuvant_name": adj_name,
            "receptor_label": receptor_label,
            "warnings": [],
            "outputs": {
                "receptor_pdb": str(rec_out),
                "ligand_vaccine_pdb": str(vac_out),
                "tables": [],
                "figures": [],
            },
        }
        attach_stage2_telemetry(
            gate_meta, start_time=start_time, step_id="step2_6",
            run_dir=run_dir, status="AWAITING_USER_GATE",
            summary=f"Docking inputs ready for {cid}; awaiting external docking")
        (metrics_dir / "step2_6_metrics.json").write_text(
            json.dumps(gate_meta, indent=2), encoding="utf-8")
        print("[Step 2.6] AWAITING_EXTERNAL_DOCKING: prepare complete; "
              "researcher action required (exit 3, not success).")
        return EXIT_AWAITING

    # --- Phase 2: Ingest Docked Complex & Analyze Bonds/Interface ---
    if not args.docked_complex:
        raise ValueError("Provide --prepare-docking (Phase 1) or --docked-complex <path> (Phase 2).")

    if PDBParser is None or MMCIFParser is None or PDBIO is None:
        raise ImportError(f"Biopython.PDB is required for Step 2.6: {BIOPYTHON_PDB_ERR}")

    analysis_t0 = time.perf_counter()
    complex_src = resolve_docked_complex_input(Path(args.docked_complex), structures_dir)
    complex_out = structures_dir / "step2_6_docked_complex.pdb"

    # --- Identity verification BEFORE writing any outputs (B-05) ---
    # A misidentified complex must not overwrite a previous good complex,
    # and no interface metrics / delta-G may be computed for it.
    identity_details: Dict[str, Any] = {}
    identity_warnings: List[str] = []
    try:
        parse_target = complex_src
        hdock_autofixed = False
        hinted_lig_chains: List[str] = []
        if complex_src.suffix.lower() in {".pdb", ".ent"}:
            validate_pdb_not_concatenated(complex_src)
            parse_target, hdock_autofixed, hinted_lig_chains = normalize_hdock_pdb_chains(complex_src)
            if hdock_autofixed:
                print(f"[Step 2.6] HDOCK duplicate chain IDs detected -> auto-relabeled ligand chain {hinted_lig_chains} -> {parse_target.name}", flush=True)

        parser = MMCIFParser(QUIET=True) if parse_target.suffix.lower() in {".cif", ".mmcif"} else PDBParser(QUIET=True)
        structure = parser.get_structure("DOCKED", str(parse_target))
        model = next(structure.get_models())

        # Normalize multi-char chain IDs (mmCIF) to single chars, checking
        # the rename cannot collide two distinct chains into one.
        used_ids = {str(c.id).strip() for c in model.get_chains() if len(str(c.id).strip()) == 1}
        for chain in model.get_chains():
            if len(str(chain.id).strip()) != 1:
                for cand in "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789":
                    if cand not in used_ids:
                        chain.id = cand
                        used_ids.add(cand)
                        break
                else:
                    raise IdentityMismatchError(
                        "FAIL_IDENTITY_MISMATCH: too many chains to normalize to single-char IDs."
                    )

        chain_seqs = protein_chain_sequences(model)

        expected_vac_seq, vac_seq_sources = resolve_expected_vaccine_sequence(
            cid, tables_dir, seqs_dir, structures_dir, args.vaccine_pdb
        )
        if expected_vac_seq is None:
            # No construct ID and no ligand PDB: identify only by an exact
            # chain-sequence match against Step 2.3 constructs.
            exact_records = [
                (rec_cid, adj, seq)
                for rec_cid, adj, seq in read_fasta_records(step23_fasta)
                if seq in set(chain_seqs.values())
            ]
            if len(exact_records) != 1:
                raise IdentityMismatchError(
                    "FAIL_IDENTITY_MISMATCH: construct identity unresolved and no "
                    "prepared ligand PDB; expected exactly one Step 2.3 construct "
                    f"exactly matching a complex chain, found {len(exact_records)}."
                )
            cid, adj_name, expected_vac_seq = exact_records[0]
            construct_id_source = "step2_3_fasta_exact_chain_match"
            vac_seq_sources = {"step2_3_constructs_fasta": expected_vac_seq}
        elif not cid:
            matched = match_sequence_to_step23_fasta(expected_vac_seq, step23_fasta)
            if matched:
                cid, adj_name, _matched_seq = matched
                construct_id_source = "step2_3_fasta_exact_match"
            else:
                cid = "UNKNOWN_CONSTRUCT"
                adj_name = "Unknown"
                construct_id_source = "unresolved"
        expected_vac_len = len(expected_vac_seq)

        # Prepared receptor sequences (Phase 1 output) are the receptor
        # identity reference. Missing reference fails closed unless the
        # researcher explicitly opted into exploratory mode.
        pdb_id_upper = args.receptor_pdb_id.strip().upper()
        prepared_receptor = structures_dir / f"step2_6_receptor_{pdb_id_upper}.pdb"
        expected_receptor_seqs: Optional[List[str]] = None
        if prepared_receptor.exists():
            expected_receptor_seqs = list(pdb_chain_sequences(prepared_receptor).values())
            if not expected_receptor_seqs:
                raise IdentityMismatchError(
                    f"FAIL_IDENTITY_MISMATCH: prepared receptor {prepared_receptor} "
                    "contains no protein chains."
                )
        elif args.exploratory_override:
            identity_warnings.append(
                "EXPLORATORY_NOT_FOR_PUBLICATION: prepared receptor PDB not found; "
                "receptor chain identity could not be sequence-verified."
            )
        else:
            raise IdentityMismatchError(
                f"FAIL_IDENTITY_MISMATCH: prepared receptor PDB {prepared_receptor} not "
                "found; run Phase 1 (--prepare-docking) first so receptor identity can "
                "be verified, or pass --exploratory-override."
            )

        rec_chains, lig_chains, identity_details = verify_complex_identity(
            model,
            expected_vac_seq,
            expected_receptor_seqs=expected_receptor_seqs,
            receptor_chains_arg=args.receptor_chains,
            ligand_chains_arg=args.ligand_chains,
        )
        identity_details["expected_vaccine_sequence_sources"] = sorted(vac_seq_sources)
        identity_details["prepared_receptor_pdb"] = (
            str(prepared_receptor) if prepared_receptor.exists() else ""
        )
        if hinted_lig_chains and set(hinted_lig_chains) != set(lig_chains):
            identity_warnings.append(
                f"HDOCK ligand-chain hint {hinted_lig_chains} disagreed with exact "
                f"sequence identity {lig_chains}; sequence identity was used."
            )
    except IdentityMismatchError as exc:
        print(f"[Step 2.6] {exc}", file=sys.stderr, flush=True)
        write_stage2_failure_metrics(
            run_dir,
            "step2_6",
            str(exc),
            start_time=start_time,
            extra={
                "status": "FAIL_IDENTITY_MISMATCH",
                "qc_status": "FAIL",
                "construct_id": cid or "UNKNOWN_CONSTRUCT",
                "identity_verified": False,
                "input_docked_complex": str(complex_src),
            },
        )
        return 2

    # Identity verified: only now promote the complex to the canonical path
    # (via a temp file so a failed write cannot corrupt a previous complex).
    tmp_complex = complex_out.with_suffix(".tmp.pdb")
    io = PDBIO()
    io.set_structure(model)
    io.save(str(tmp_complex))
    ensure_hdock_pdb_format(tmp_complex)
    tmp_complex.replace(complex_out)
    model = next(PDBParser(QUIET=True).get_structure("DOCKED_CLEAN", str(complex_out)).get_models())

    print(f"[Step 2.6] Analyzing interface: Receptor chains {rec_chains} <-> Vaccine chains {lig_chains} (construct={cid}) ...", flush=True)

    interactions, stats = analyze_docking_interface(
        model,
        rec_chains,
        lig_chains,
        cutoff_angstrom=args.contact_cutoff,
    )

    # BIO-V2-27: Length-Integrity Gate strictly against actual input ligand PDB / resolved construct length
    docked_resnums: Set[int] = set()
    for ch in model.get_chains():
        if str(ch.id).strip() in set(lig_chains):
            for r in ch.get_residues():
                if r.id[0] == " ":
                    docked_resnums.add(int(r.id[1]))
    docked_vac_aa = len(docked_resnums)
    if expected_vac_len > 0:
        missing_nums = sorted(set(range(1, expected_vac_len + 1)) - docked_resnums)
        missing_vac_aa = max(len(missing_nums), max(0, expected_vac_len - docked_vac_aa))
        missing_pct = round(100.0 * missing_vac_aa / float(expected_vac_len), 2)
    else:
        missing_nums = []
        missing_vac_aa = 0
        missing_pct = 0.0
    missing_ranges = _compress_int_ranges(missing_nums)

    stats["expected_vaccine_aa"] = expected_vac_len
    stats["docked_vaccine_aa"] = docked_vac_aa
    stats["missing_vaccine_aa"] = missing_vac_aa
    stats["missing_vaccine_pct"] = missing_pct
    stats["missing_residue_ranges"] = missing_ranges

    # BSA & PRODIGY binding affinity
    biophys = compute_bsa_and_prodigy(complex_out, model, rec_chains, lig_chains)
    stats.update(biophys)

    # Domain-wise and chain-wise contact breakdowns (disabled when cid == UNKNOWN_CONSTRUCT)
    if cid != "UNKNOWN_CONSTRUCT":
        domain_contacts, chain_contacts = compute_domain_and_chain_breakdown(tables_dir, cid, interactions)
    else:
        _, chain_contacts = compute_domain_and_chain_breakdown(tables_dir, cid, interactions)
        domain_contacts = {}

    # BIO-V2-29: Adjuvant engagement and TLR4 (Chain A) / MD-2 (Chain C) contact accounting
    adjuvant_contacts = int((domain_contacts.get("Adjuvant") or {}).get("interface_pairs", 0))
    adjuvant_engaged = adjuvant_contacts > 0
    tlr4_chain_a_contacts = int((chain_contacts.get("A") or {}).get("interface_pairs", 0))
    md2_chain_c_contacts = int((chain_contacts.get("C") or {}).get("interface_pairs", 0))
    stats["adjuvant_engaged"] = adjuvant_engaged
    stats["adjuvant_contacts"] = adjuvant_contacts
    stats["tlr4_chain_a_contacts"] = tlr4_chain_a_contacts
    stats["md2_chain_c_contacts"] = md2_chain_c_contacts

    # BIO-V2-28: Steric clash reliability stamping
    heavy_clashes = int(stats["interchain_heavy_atom_clashes"])
    affinity_reliability = "UNREFINED_CLASH_ESTIMATE" if heavy_clashes > 0 else "STANDARD_ESTIMATE"
    stats["affinity_reliability"] = affinity_reliability
    # PRODIGY delta-G is a statistical estimate on an unrefined pose, never a
    # measured affinity; stamp it exploratory even on PASS (B-05).
    stats["delta_g_exploratory"] = True
    stats["identity_verified"] = True
    stats["vaccine_identity_verified"] = True
    stats["receptor_identity_verified"] = bool(identity_details.get("receptor_identity_verified"))

    analysis_seconds = round(time.perf_counter() - analysis_t0, 3)

    receptor_label = resolve_receptor_label(args.receptor_pdb_id, args.receptor_name)
    iface_csv = tables_dir / "step2_6_interface_interactions.csv"
    summary_csv = tables_dir / "step2_6_docking_summary.csv"
    fig_path = figs_dir / "step2_6_docking_analysis.png"
    fig_svg_path = figs_dir / "step2_6_docking_analysis.svg"
    complex_3d_fig_path = figs_dir / "step2_6_docked_complex_3d.png"
    pymol_pml_path = structures_dir / "step2_6_pymol_cartoon.pml"
    metrics_path = metrics_dir / "step2_6_metrics.json"
    summary_md_path = metrics_dir / "step2_6_summary.md"

    write_csv(iface_csv, interactions)
    write_csv(
        summary_csv,
        [
            {
                "construct_id": cid,
                "adjuvant_name": adj_name,
                "receptor": receptor_label,
                "docking_server": args.server_name,
                "docking_score": args.docking_score or "Not provided",
                "confidence_score": args.confidence_score or "Not provided",
                "ligand_rmsd": args.ligand_rmsd or "Not provided",
                **stats,
            }
        ],
    )

    render_t0 = time.perf_counter()
    generate_docking_figure(
        fig_path,
        fig_svg_path,
        cid,
        receptor_label,
        interactions,
        stats,
        args.docking_score,
        args.confidence_score,
        args.server_name,
    )
    write_pymol_cartoon_script(pymol_pml_path, complex_out, rec_chains, lig_chains, interactions)

    renderer_used = _try_render_3d_cartoon_tier1_pymol(
        pymol_pml_path,
        complex_out,
        complex_3d_fig_path,
        rec_chains,
        lig_chains,
        interactions,
        stats,
        cid,
        receptor_label,
        args.server_name,
        args.docking_score,
        render_mode=args.render_mode,
    )
    if renderer_used is None:
        renderer_used = _try_render_3d_cartoon_tier2_browser(
            complex_out, complex_3d_fig_path, rec_chains, lig_chains, interactions
        )
    if renderer_used is None:
        generate_complex_3d_bond_figure(
            complex_3d_fig_path,
            cid,
            receptor_label,
            model,
            rec_chains,
            lig_chains,
            interactions,
        )
        renderer_used = "matplotlib_smooth_ribbon_fallback"
    render_seconds = round(time.perf_counter() - render_t0, 3)

    warnings_list: List[str] = list(identity_warnings)
    if cid == "UNKNOWN_CONSTRUCT":
        warnings_list.append(
            "UNRESOLVED_CONSTRUCT_ID: Construct identity could not be resolved from --construct-id, "
            "step2_5_metrics.json, or exact sequence alignment against step2_3_mesv_constructs.fasta; domain mapping disabled."
        )
    if missing_pct > 10.0:
        warnings_list.append(
            f"FAIL_TRUNCATED_COMPLEX: Docked vaccine chain is severely truncated ({docked_vac_aa}/{expected_vac_len} aa; "
            f"{missing_vac_aa} missing = {missing_pct}%, > 10.0% cutoff; ranges: {missing_ranges})."
        )
    elif missing_pct >= 1.0:
        warnings_list.append(
            f"WARN_PARTIAL_TRUNCATION: Docked vaccine chain is partially truncated ({docked_vac_aa}/{expected_vac_len} aa; "
            f"{missing_vac_aa} missing = {missing_pct}%; ranges: {missing_ranges})."
        )
    elif missing_vac_aa > 0:
        warnings_list.append(
            f"Docked vaccine chain has minor missing residues: {docked_vac_aa}/{expected_vac_len} aa present "
            f"({missing_vac_aa} missing = {missing_pct}%; ranges: {missing_ranges})."
        )
    if heavy_clashes > 0:
        warnings_list.append(
            f"UNREFINED_CLASH_ESTIMATE: Detected {heavy_clashes} interchain heavy-atom steric clash(es) (< 2.2 A, "
            f"min distance = {stats['min_interface_distance_angstrom']} A). Energy minimization (OpenMM) or "
            f"HADDOCK 2.4 water refinement is required before citing PRODIGY ΔG ({stats['delta_g_kcal_mol']} kcal/mol) "
            f"or Kd ({stats['kd_molar']:.3e} M)."
        )
    if stats["interchain_ca_clashes"] > 0:
        warnings_list.append(f"Detected {stats['interchain_ca_clashes']} interchain CA-CA clash(es) (< 2.0 A).")

    # BIO-V2-29: Blind pose / non-canonical interface check
    rmsd_val: Optional[float] = None
    if args.ligand_rmsd is not None:
        try:
            rmsd_val = float(re.sub(r"[^0-9.\-]", "", str(args.ligand_rmsd)))
        except ValueError:
            rmsd_val = None
    if (rmsd_val is not None and rmsd_val > 15.0) or (cid != "UNKNOWN_CONSTRUCT" and adjuvant_contacts == 0):
        warnings_list.append(
            f"BLIND_POSE_NON_CANONICAL_INTERFACE: ligand_rmsd={rmsd_val if rmsd_val is not None else 'N/A'} A, "
            f"adjuvant_contacts={adjuvant_contacts}, tlr4_chain_a_contacts={tlr4_chain_a_contacts}, "
            f"md2_chain_c_contacts={md2_chain_c_contacts}."
        )

    qc_pass = stats["interface_residue_pairs"] >= 5 and (stats["hydrogen_bonds"] + stats["salt_bridges"]) >= 2
    if not qc_pass:
        warnings_list.append(
            f"Interface bond count below threshold (pairs={stats['interface_residue_pairs']}, "
            f"H-bonds+salt={stats['hydrogen_bonds'] + stats['salt_bridges']})."
        )

    if missing_pct > 10.0:
        run_status = "FAIL_TRUNCATED_COMPLEX"
        qc_status = "FAIL"
    elif heavy_clashes > 0:
        run_status = "PASS" if qc_pass else "WARN"
        qc_status = "WARN_UNREFINED_CLASHES"
    else:
        run_status = "PASS" if qc_pass else "WARN"
        qc_status = "WARN" if (not qc_pass or missing_vac_aa > 0) else "PASS"

    params_dict: Dict[str, Any] = {
        "docking_server": args.server_name,
        "docking_score": args.docking_score or "Not provided",
        "contact_cutoff_angstrom": args.contact_cutoff,
        "hbond_cutoff_angstrom": 3.5,
        "hbond_min_angstrom": 2.2,
        "salt_bridge_cutoff_angstrom": 4.0,
        "hdock_chains_autofixed": hdock_autofixed,
        "renderer_used": renderer_used,
        "render_mode": args.render_mode,
        "force_dock_flexible": bool(args.force_dock_flexible),
        "exploratory_override": bool(args.exploratory_override),
        "construct_id_source": construct_id_source,
        "step2_5_fold_status": step25_fold_status,
        "step2_5_structure_source": step25_structure_source,
        "step2_5_docking_permitted": step25_docking_permitted,
    }
    if step25_gate_warnings:
        warnings_list = step25_gate_warnings + warnings_list
    if args.confidence_score is not None:
        params_dict["confidence_score"] = args.confidence_score
    if args.ligand_rmsd is not None:
        params_dict["ligand_rmsd"] = args.ligand_rmsd

    metrics_payload = {
        "step": "2.6_molecular_docking",
        "step_name": f"{receptor_label}–Vaccine Molecular Docking & Interface Analysis",
        "status": run_status,
        "qc_status": qc_status,
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "receptor": receptor_label,
        "renderer_used": renderer_used,
        "exploratory_override": bool(args.exploratory_override),
        "exploratory_caveat": "EXPLORATORY_NOT_FOR_PUBLICATION" if args.exploratory_override else "",
        "affinity_reliability": affinity_reliability,
        "delta_g_exploratory": True,
        "identity_verification": identity_details,
        "adjuvant_engaged": adjuvant_engaged,
        "adjuvant_contacts": adjuvant_contacts,
        "tlr4_chain_a_contacts": tlr4_chain_a_contacts,
        "md2_chain_c_contacts": md2_chain_c_contacts,
        "analysis_seconds": analysis_seconds,
        "render_seconds": render_seconds,
        "input_docked_complex": str(complex_src),
        "parameters": params_dict,
        "docking_stats": stats,
        "vaccine_domain_contacts": domain_contacts,
        "receptor_chain_contacts": chain_contacts,
        "outputs": {
            "tables": [str(summary_csv), str(iface_csv)],
            "figures": [str(fig_path), str(complex_3d_fig_path)],
            "docked_complex_pdb": str(complex_out),
            "pymol_script": str(pymol_pml_path),
            "docking_summary_csv": str(summary_csv),
            "interface_interactions_csv": str(iface_csv),
            "summary_figure": str(fig_path),
            "summary_figure_svg": str(fig_svg_path),
            "complex_3d_figure": str(complex_3d_fig_path),
            "summary_markdown": str(summary_md_path),
        },
        "warnings": warnings_list,
    }
    attach_stage2_telemetry(
        metrics_payload,
        start_time=start_time,
        fallbacks_used=(["exploratory_override"] if args.exploratory_override else []),
        step_id="step2_6",
        run_dir=run_dir,
        summary=f"{receptor_label}+{cid}: qc={qc_status}, pairs={stats['interface_residue_pairs']}, clashes={heavy_clashes}",
        input_files=[complex_src],
    )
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
        f"Step 2.6 Molecular Docking & Intermolecular Bond Analysis between {receptor_label} and "
        f"{cid} ({adj_name}; server: {args.server_name}, score={args.docking_score or 'N/A'}"
        + (f", confidence={args.confidence_score}" if args.confidence_score else "")
        + f"). Panel A summarizes {stats['interface_residue_pairs']} interface residue pairs: "
        f"{stats['salt_bridges']} salt bridges (<= 4.0 Å), {stats['hydrogen_bonds']} chemically valid hydrogen bonds "
        f"(donor–acceptor 2.2–3.5 Å), and {stats['hydrophobic_contacts']} hydrophobic contacts (<= 4.5 Å), "
        f"with BSA = {stats['bsa_angstrom2']} Å² and PRODIGY ΔG = {stats['delta_g_kcal_mol']} kcal/mol. "
        f"Panel B maps the top intermolecular bonds with exact donor–acceptor atom pairs and distances."
    )
    captions[complex_3d_fig_path.name] = (
        f"Three-dimensional docked-complex visualization ({renderer_used}) for {receptor_label} and {cid} "
        f"({adj_name}; chains {stats['receptor_chains']} and {stats['vaccine_chains']}). "
        f"TLR4 (Chain A, steel blue #2563EB) and MD-2 (Chain C, teal #0D9488) engage {cid} (Chain B, purple #9333EA) "
        f"across {stats['receptor_interface_residues']} receptor and {stats['vaccine_interface_residues']} vaccine interface residues "
        f"with {stats['salt_bridges']} salt bridges and {stats['hydrogen_bonds']} chemically valid hydrogen bonds."
    )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    top_rows = [r for r in interactions if r["interaction_type"] in {"Salt Bridge", "Hydrogen Bond"}][:12]
    bond_table_lines = [
        "| Interaction Type | Receptor Residue | Vaccine Residue | Atom Pair | Distance (Å) |",
        "| :--- | :---: | :---: | :---: | :---: |",
    ]
    for r in top_rows:
        bond_table_lines.append(
            f"| **{r['interaction_type']}** | `{r['receptor_chain']}:{r['receptor_residue']}` | "
            f"`{r['vaccine_chain']}:{r['vaccine_residue']}` | `{r['receptor_atom']}–{r['vaccine_atom']}` | "
            f"{r['distance_angstrom']} |"
        )
    if not top_rows:
        bond_table_lines.append("| *None detected* | — | — | — | — |")

    dom_lines = [
        "| Vaccine Domain | Interface Residues | Interaction Pairs |",
        "| :--- | :---: | :---: |",
    ]
    for dom, dv in domain_contacts.items():
        dom_lines.append(f"| `{dom}` | {dv['interface_residues']} | {dv['interface_pairs']} |")

    chain_lines = [
        "| Receptor Chain | Interface Residues | Interaction Pairs |",
        "| :--- | :---: | :---: |",
    ]
    for rc, cv in chain_contacts.items():
        role = "TLR4" if rc == "A" else ("MD-2" if rc == "C" else "Receptor")
        chain_lines.append(f"| `Chain {rc}` ({role}) | {cv['interface_residues']} | {cv['interface_pairs']} |")

    warn_md = (
        "\n".join(f"- **Warning:** {w}" for w in warnings_list)
        if warnings_list
        else "- No truncation or steric clash warnings triggered."
    )

    md_text = f"""# Step 2.6: {receptor_label}–Vaccine Molecular Docking & Interface Bond Analysis

## 1. Scientific Rationale & Method

- **Complex Evaluated:** **{receptor_label}** (chains `{stats['receptor_chains']}`) docked with **{cid}** (`{adj_name}`, chain `{stats['vaccine_chains']}`) via `{args.server_name}`.
- **Server Metrics:** Docking Score = `{args.docking_score or 'Not provided'}` | Confidence = `{args.confidence_score or 'Not provided'}` | Ligand RMSD = `{args.ligand_rmsd or 'Not provided'}`.
- **Deterministic Contact & Affinity Rules:** Intermolecular contacts were audited within `4.5 Å` using chemically valid donor–acceptor hydrogen bonding (`2.2–3.5 Å`, rejecting acceptor–acceptor pairs), salt bridges (`<= 4.0 Å`), hydrophobic contacts (`<= 4.5 Å`), all-atom heavy-atom clashes (`< 2.2 Å`), Buried Surface Area (`ShrakeRupley`), and PRODIGY-style binding affinity (`ΔG` and `Kd` at `298.15 K`).

## 2. Key Deterministic Findings

- **Interface Summary:** **`{stats['interface_residue_pairs']}`** residue pairs (`{stats['receptor_interface_residues']}` receptor / `{stats['vaccine_interface_residues']}` vaccine residues) | Min distance = `{stats['min_interface_distance_angstrom']} Å`.
- **Biophysical Binding Metrics:** **BSA = `{stats['bsa_angstrom2']} Å²`** | **PRODIGY ΔG = `{stats['delta_g_kcal_mol']} kcal/mol`** | **Predicted `Kd` = `{stats['kd_molar']:.3e} M`** (at `298.15 K`).
- **3D Cartoon Renderer Used:** `{renderer_used}` (PyMOL script exported to `structures/step2_6_pymol_cartoon.pml`).

### Intermolecular Bonding Breakdown

| Interaction Category | Count | Distance / Chemistry Criterion |
| :--- | :---: | :--- |
| **Salt Bridges** | **{stats['salt_bridges']}** | Oppositely charged side-chains `<= 4.0 Å` |
| **Hydrogen Bonds (Valid)** | **{stats['hydrogen_bonds']}** | Donor–acceptor N/O/S heavy atoms `2.2–3.5 Å` |
| **Hydrophobic Contacts** | **{stats['hydrophobic_contacts']}** | Non-polar C–C hydrophobic residues `<= 4.5 Å` |
| **Other Interface Contacts** | {stats['other_interface_contacts']} | Heavy-atom contacts `<= 4.5 Å` |

### Key Intermolecular Bonds (Top Salt Bridges & Valid Hydrogen Bonds)

{chr(10).join(bond_table_lines)}

### Domain-Wise & Receptor Chain-Wise Contact Breakdown

{chr(10).join(dom_lines)}

{chr(10).join(chain_lines)}

## 3. QC Assessment & Transparency Notes

- **Status:** `{run_status}` (`qc_status`: `{qc_status}`).
- **Length-Integrity Check:** Docked `{docked_vac_aa}` / `{expected_vac_len}` aa (`{missing_vac_aa}` missing aa; missing ranges: `{missing_ranges}`).
- **Steric Clashes:** CA–CA (`< 2.0 Å`) = `{stats['interchain_ca_clashes']}` | Heavy-atom (`< 2.2 Å`) = `{stats['interchain_heavy_atom_clashes']}`.
{warn_md}

### Output Files

- Docked complex PDB: `structures/step2_6_docked_complex.pdb`
- PyMOL cartoon script: `structures/step2_6_pymol_cartoon.pml`
- Full residue-pair bond table: `tables/step2_6_interface_interactions.csv`
- Docking summary CSV: `tables/step2_6_docking_summary.csv`
- Bond summary & ladder figure (PNG & SVG): `figures/step2_6_docking_analysis.png`, `figures/step2_6_docking_analysis.svg`
- 3D docked-complex visualization: `figures/step2_6_docked_complex_3d.png`
"""
    summary_md_path.write_text(md_text, encoding="utf-8")

    print(
        f"[Step 2.6] Completed ({qc_status} | {renderer_used}). {receptor_label} + {cid}: "
        f"{stats['salt_bridges']} Salt Bridges, {stats['hydrogen_bonds']} Valid H-Bonds, "
        f"{stats['hydrophobic_contacts']} Hydrophobic Contacts, BSA={stats['bsa_angstrom2']} Å², "
        f"ΔG={stats['delta_g_kcal_mol']} kcal/mol.",
        flush=True,
    )
    # FAIL outcomes must exit non-zero (B-05/B-16): a truncated complex
    # previously reported FAIL_TRUNCATED_COMPLEX with exit code 0.
    # B-16: docking FAIL keeps the existing validation-style exit 2;
    # PASS/WARN complete with exit 0.
    return 2 if str(run_status).startswith("FAIL") else 0


if __name__ == "__main__":
    sys.exit(main())