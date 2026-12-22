#!/usr/bin/env python3
"""
Step 2.9: C-ImmSim Immune Simulation (2-Phase Interactive, Zero-Fabrication Workflow)

C-ImmSim (https://kraken.iac.rm.cnr.it/C-IMMSIM/) is a closed-source C++ agent-based
immune simulator with no headless Python API. This script enforces a strict Zero-Fabrication
Rule (never generates synthetic immune curves or invented titers):
  - Phase 1 (--prepare-simulation): Exports the mature MESV construct FASTA (without
    6xHis cloning tag), dynamically recommends Host HLA alleles from Step 2.2c bound
    alleles, and writes a C-ImmSim submission guide.
  - Phase 2 (--cimmsim-results <path>): Ingests authentic C-ImmSim outputs (.zip,
    .tar.gz, folder, .dat/.txt numerical tables, .png/.jpg graphs, or .pdf report),
    builds publication-grade 300 DPI PNG + editable SVG figures, and exports
    step2_9_metrics.json, step2_9_summary.md, and CSV tables.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import shutil
import sys
import tarfile
import time
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from PIL import Image

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import STAGE2_FILES, attach_stage2_telemetry, external_guidance_lines
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG, exit_code_for_status


CIMMSIM_URL = "https://cimmsim.iac.rm.cnr.it/"

DEFAULT_HLA_FALLBACK = {
    "HLA-A": ["A0101", "A0201"],
    "HLA-B": ["B0702", "B0801"],
    "HLA-DR": ["DRB1_0101", "DRB1_0401"],
}

# Approximate global population allele frequencies (used to weight Phase 1 allele selection)
HLA_GLOBAL_FREQ: Dict[str, float] = {
    "A0101": 0.14, "A0201": 0.24, "A0202": 0.02, "A0203": 0.03, "A0206": 0.05,
    "A0301": 0.13, "A1101": 0.14, "A2301": 0.04, "A2402": 0.19, "A2601": 0.05,
    "A2902": 0.03, "A3001": 0.04, "A3101": 0.04, "A3301": 0.03, "A6801": 0.05,
    "B0702": 0.12, "B0801": 0.10, "B1503": 0.03, "B1801": 0.05, "B2705": 0.04,
    "B3503": 0.03, "B3901": 0.03, "B4001": 0.07, "B4402": 0.08, "B4403": 0.06,
    "B5101": 0.08, "B5301": 0.03, "B5701": 0.04, "B5801": 0.04,
    "DRB1_0101": 0.10, "DRB1_0301": 0.12, "DRB1_0401": 0.09, "DRB1_0404": 0.04,
    "DRB1_0405": 0.05, "DRB1_0801": 0.03, "DRB1_1101": 0.11, "DRB1_1301": 0.06,
    "DRB1_1302": 0.05, "DRB1_1501": 0.15,
}
HYPER_PERMISSIVE_OUTLIER_ALLELES = {"B5801"}

# Exact C-ImmSim Flat-UI RGB palette
CIMMSIM_SLATE  = (44, 62, 80)
CIMMSIM_BLUE   = (52, 152, 219)
CIMMSIM_GREEN  = (39, 174, 96)
CIMMSIM_RED    = (231, 76, 60)
CIMMSIM_ORANGE = (243, 156, 18)
CIMMSIM_GRAY   = (149, 165, 166)

CIMMSIM_SUPPORTED_ALLELES = {
    "HLA-A": {
        "A0101", "A0201", "A0202", "A0203", "A0204", "A0205", "A0206", "A0207",
        "A0211", "A0212", "A0216", "A0217", "A0219", "A0250", "A0301", "A1101",
        "A2301", "A2402", "A2403", "A2501", "A2601", "A2602", "A2603", "A2902",
        "A3001", "A3002", "A3101", "A3301", "A6801", "A6802", "A6901",
    },
    "HLA-B": {
        "B0702", "B0801", "B1503", "B1509", "B1517", "B1801", "B2702", "B2705",
        "B3503", "B3901", "B4001", "B4002", "B4402", "B4403", "B5101", "B5301",
        "B5401", "B5701", "B5801",
    },
    "HLA-DR": {
        "DRB1_0101", "DRB1_0102", "DRB1_0301", "DRB1_0401", "DRB1_0402", "DRB1_0404",
        "DRB1_0405", "DRB1_0410", "DRB1_0801", "DRB1_0802", "DRB1_1101", "DRB1_1301",
        "DRB1_1302", "DRB1_1501",
    },
}

IMAGE_EXTS = {".png", ".jpg", ".jpeg", ".webp"}
DATA_EXTS = {".dat", ".txt", ".tsv", ".csv"}

PANEL_SPECS = [
    ("A. Antigen & Immunoglobulins", ("antigen", "immunoglobulin", "ig", "ab", "ag")),
    ("B. B-Cell Population", ("b_cell", "bcell", "b-cell", "plasma")),
    ("C. CD4+ T-Helper Cells", ("th", "cd4", "t_helper", "helper")),
    ("D. CD8+ T-Cytotoxic Cells", ("tc", "cd8", "t_cytotoxic", "cytotoxic")),
    ("E. Cytokines & Interleukins", ("cytokine", "interleukin", "ifn", "il2", "il-2")),
    ("F. Innate Immunity (DC / Mφ / NK)", ("dc", "macrophage", "nk", "innate", "ma")),
]


def load_mature_construct(run_dir: Path, construct_id_override: Optional[str] = None) -> Tuple[str, str, str]:
    """Load confirmed winner construct ID, adjuvant name, and mature protein sequence (no 6xHis tag)."""
    metrics_25_path = run_dir / "metrics" / "step2_5_metrics.json"
    fasta_24_path = run_dir / "sequences" / "step2_4_eligible_constructs.fasta"
    if not fasta_24_path.exists():
        raise FileNotFoundError(f"Step 2.4 eligible constructs FASTA not found: {fasta_24_path}")

    cid = construct_id_override
    adj_name = "Unknown"
    if metrics_25_path.exists():
        m25 = json.loads(metrics_25_path.read_text(encoding="utf-8"))
        if not cid:
            cid = m25.get("construct_id") or m25.get("winner_construct_id")
        adj_name = m25.get("adjuvant_name") or adj_name

    records = list(SeqIO.parse(str(fasta_24_path), "fasta"))
    if not records:
        raise RuntimeError(f"No sequences found in {fasta_24_path}")

    chosen = None
    if cid:
        for rec in records:
            if rec.id == cid or rec.id.startswith(f"{cid}|") or cid in rec.description:
                chosen = rec
                break
    if chosen is None:
        chosen = records[0]
        cid = chosen.id.split("|")[0]

    seq = re.sub(r"[^A-Za-z]", "", str(chosen.seq).upper())
    return str(cid), str(adj_name), seq


def normalize_iedb_allele(allele: str) -> Optional[Tuple[str, str]]:
    """Normalize IEDB allele (e.g. HLA-A*02:01 -> ('HLA-A', 'A0201'), HLA-DRB1*01:01 -> ('HLA-DR', 'DRB1_0101'))."""
    a = allele.strip().upper()
    m_a = re.match(r"^(?:HLA-)?A\*?(\d{2}):?(\d{2})$", a)
    if m_a:
        return "HLA-A", f"A{m_a.group(1)}{m_a.group(2)}"
    m_b = re.match(r"^(?:HLA-)?B\*?(\d{2}):?(\d{2})$", a)
    if m_b:
        return "HLA-B", f"B{m_b.group(1)}{m_b.group(2)}"
    m_dr = re.match(r"^(?:HLA-)?DRB1\*?(\d{2}):?(\d{2})$", a)
    if m_dr:
        return "HLA-DR", f"DRB1_{m_dr.group(1)}{m_dr.group(2)}"
    return None


def recommend_host_hla(run_dir: Path) -> Dict[str, List[str]]:
    """Dynamically recommend top 2 alleles each for HLA-A, HLA-B, and HLA-DR from Step 2.2c."""
    ep_csv = run_dir / "tables" / "step2_2c_master_selected_epitopes.csv"
    counts: Dict[str, Dict[str, int]] = {"HLA-A": {}, "HLA-B": {}, "HLA-DR": {}}

    if ep_csv.exists():
        df = pd.read_csv(ep_csv)
        if "bound_alleles" in df.columns:
            for val in df["bound_alleles"].dropna().astype(str):
                for tok in re.split(r"[,;\s|]+", val):
                    norm = normalize_iedb_allele(tok)
                    if norm:
                        grp, code = norm
                        if code in CIMMSIM_SUPPORTED_ALLELES[grp]:
                            counts[grp][code] = counts[grp].get(code, 0) + 1

    rec: Dict[str, List[str]] = {}
    for grp in ("HLA-A", "HLA-B", "HLA-DR"):
        ranked = [
            k
            for k, _ in sorted(
                counts[grp].items(),
                key=lambda x: (
                    x[0] in HYPER_PERMISSIVE_OUTLIER_ALLELES,
                    -(x[1] * HLA_GLOBAL_FREQ.get(x[0], 0.02)),
                    -x[1],
                    x[0],
                ),
            )
        ]
        if len(ranked) >= 2:
            rec[grp] = ranked[:2]
        else:
            merged = ranked + [x for x in DEFAULT_HLA_FALLBACK[grp] if x not in ranked]
            rec[grp] = merged[:2]
    return rec


CIMMSIM_CENTRAL_TOLERANCE_CAVEAT = (
    "Human self-antigen central-tolerance caveat: C-ImmSim models generic foreign-antigen clonal "
    "expansion and does not simulate thymic negative selection or peripheral Treg tolerance against "
    "endogenous human self-proteins. In-vivo immunogenicity of human-derived senescent surfaceome "
    "epitopes depends on breaking peripheral tolerance (adjuvant co-stimulation + neo-epitope/cryptic "
    "presentation) and must be validated experimentally."
)


def run_phase1_prepare(
    run_dir: Path,
    cid: str,
    adj_name: str,
    seq: str,
    hla: Dict[str, List[str]],
    dose_steps: str,
    sim_steps: int,
    sim_volume: int,
    random_seed: int,
    ag_inject: int,
    adjuvant_qty: int,
    start_time: Optional[float] = None,
) -> int:
    """Phase 1: Export mature FASTA and C-ImmSim submission guide, then pause."""
    imm_dir = run_dir / "immune_sim"
    imm_dir.mkdir(parents=True, exist_ok=True)

    fasta_path = imm_dir / "step2_9_vaccine_for_cimmsim.fasta"
    wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
    fasta_path.write_text(f">{cid}|{adj_name}|mature_len={len(seq)}aa\n{wrapped}\n", encoding="utf-8")

    guide_path = imm_dir / "step2_9_cimmsim_submission_guide.md"
    guide_text = f"""# Step 2.9: C-ImmSim Submission Guide ({cid})

- **Official C-ImmSim Server:** {CIMMSIM_URL}
- **Input FASTA:** `{fasta_path}` (`{len(seq)} aa`, mature sequence without 6xHis tag)
- **Recommended Host HLA Alleles (from Step 2.2c):**
  - **HLA-A:** `{', '.join(hla['HLA-A'])}`
  - **HLA-B:** `{', '.join(hla['HLA-B'])}`
  - **HLA-DR:** `{', '.join(hla['HLA-DR'])}`
- **Recommended Simulation Parameters:**
  - **Random Seed:** `{random_seed}`
  - **Simulation Volume:** `{sim_volume} µL` (must be `> 20 µL` on the live server)
  - **Simulation Steps:** `{sim_steps}` (~350 days; 1 step = 8 hours; if C-ImmSim caps free web jobs below `1050` steps, `1000` steps may be used)
  - **Injection Steps (3 doses, ~4 weeks apart):** `{dose_steps}`
  - **Antigen to Inject:** `{ag_inject}`
  - **Adjuvant:** `{adjuvant_qty}` (`Vaccine (no LPS)`)
  - **Input Note:** If pasting into the C-ImmSim text box rather than uploading the `.fasta` file, paste only the amino acid sequence without the `>` header line.

## Step-by-Step C-ImmSim Submission Checklist
1. Open `{CIMMSIM_URL}` and enter Random Seed (`{random_seed}`), Simulation Volume (`{sim_volume} µL`; must be `> 20`), Simulation Steps (`{sim_steps}`, or `1000` if capped), and the recommended Host HLA-A / HLA-B / HLA-DR alleles above.
2. Under **Injection N. 1**, set Time step = `1`, What to inject = `vaccine (no LPS)`, Adjuvant = `{adjuvant_qty}`, Num Ag = `{ag_inject}`, and paste the plain amino acid sequence from `{fasta_path}` (without the `>` header).
3. Click **Duplicate Injection** twice to create **Injection N. 2** (change Time step to `84`) and **Injection N. 3** (change Time step to `168`), confirming the same vaccine sequence is present in all 3 injections.
4. Submit the job, download the results (`.zip`/`.tar.gz`, folder of `.png`/`.dat` files, or `.pdf`), and run Phase 2 with `--cimmsim-results <path>` (passing `--sim-volume {sim_volume}`).

## Automation Status (authoritative; see SKILL.md)
C-ImmSim is account-gated with no headless API: this bundle is prepare-only.
Sign in yourself (never share credentials in chat; no guest sessions), run the
parameters above, download the archive, then ingest it. Never fabricate curves.

## Phase 2 Ingestion Command
After downloading your C-ImmSim results (`.zip`, `.tar.gz`, folder, or `.pdf`), run:
```bash
python scripts/19_immune_simulation.py --run-dir {run_dir} --sim-volume {sim_volume} --cimmsim-results <PATH_TO_CIMMSIM_RESULTS>
```
"""
    guide_path.write_text(guide_text, encoding="utf-8")

    metrics_dir = run_dir / "metrics"
    metrics_dir.mkdir(parents=True, exist_ok=True)
    bundle_path = metrics_dir / "step2_9_submission_bundle.json"
    bundle_payload = {
        "step": "2.9_immune_simulation_prepare",
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "sequence_length_aa": len(seq),
        "cimmsim_url": CIMMSIM_URL,
        "mature_fasta": str(fasta_path),
        "parameter_sheet": str(guide_path),
        "host_hla": hla,
        "b5801_guard_active": "B5801" not in set(hla.get("HLA-B", [])),
        "simulation_parameters": {
            "dose_steps": dose_steps,
            "sim_steps": sim_steps,
            "sim_volume_uL": sim_volume,
            "random_seed": random_seed,
            "ag_inject": ag_inject,
            "adjuvant_qty": adjuvant_qty,
        },
        "central_tolerance_caveat": CIMMSIM_CENTRAL_TOLERANCE_CAVEAT,
        "ingest_command": f"python scripts/19_immune_simulation.py --run-dir {run_dir} --sim-volume {sim_volume} --ingest-results <PATH_TO_CIMMSIM_RESULTS>",
    }
    bundle_path.write_text(json.dumps(bundle_payload, indent=2), encoding="utf-8")

    # Record AWAITING_USER_GATE in run_state.json
    if start_time is not None:
        gate_meta: Dict[str, Any] = {
            "step": "2.9_immune_simulation",
            "status": "AWAITING_CIMMSIM_RESULTS",
            "qc_status": "AWAITING_CIMMSIM_RESULTS",
            "construct_id": cid,
            "adjuvant_name": adj_name,
            "warnings": [],
            "outputs": {
                "vaccine_fasta": str(fasta_path),
                "submission_guide_md": str(guide_path),
                "submission_bundle_json": str(bundle_path),
            },
        }
        attach_stage2_telemetry(
            gate_meta,
            start_time=start_time,
            step_id="step2_9",
            run_dir=run_dir,
            status="AWAITING_USER_GATE",
            summary=f"Phase 1 ready for {cid}; awaiting C-ImmSim results",
        )
        # B-16: awaiting metrics must exist on disk like every other
        # awaiting gate (previously gate_meta was built but never written).
        (metrics_dir / "step2_9_metrics.json").write_text(
            json.dumps(gate_meta, indent=2), encoding="utf-8")

    print(f"[Step 2.9 - Phase 1] C-ImmSim inputs ready for {cid} ({adj_name}, {len(seq)} aa):")
    print(f"  - FASTA:  {fasta_path}")
    print(f"  - Guide:  {guide_path}")
    print(f"  - Bundle: {bundle_path}")
    print(f"  - Server: {CIMMSIM_URL}")
    print(f"  - Host HLA: HLA-A={hla['HLA-A']} | HLA-B={hla['HLA-B']} | HLA-DR={hla['HLA-DR']}")
    print(f"  - Params: doses={dose_steps}, steps={sim_steps}, vol={sim_volume}uL, seed={random_seed}, Ag={ag_inject}, Adj={adjuvant_qty} (Vaccine no LPS)")
    for _line in external_guidance_lines("step2_9"):
        print(f"  * {_line}")
    print("[Step 2.9 - Phase 1] PAUSED: Submit on C-ImmSim and re-run with --ingest-results <path>.")
    print("[Step 2.9] AWAITING_CIMMSIM_RESULTS: prepare complete; "
          "researcher action required (exit 3, not success).")
    return EXIT_AWAITING


def collect_cimmsim_files(src: Path, extract_dir: Path) -> Tuple[List[Path], List[Path], List[Path]]:
    """Extract archive if needed and collect authentic image, data, and PDF files."""
    if not src.exists():
        raise FileNotFoundError(f"C-ImmSim results path not found: {src}")

    scan_root = src
    if src.is_file() and src.suffix.lower() == ".zip":
        extract_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(src, "r") as zf:
            zf.extractall(extract_dir)
        scan_root = extract_dir
    elif src.is_file() and (src.name.lower().endswith(".tar.gz") or src.suffix.lower() == ".tgz"):
        extract_dir.mkdir(parents=True, exist_ok=True)
        with tarfile.open(src, "r:gz") as tf:
            tf.extractall(extract_dir)
        scan_root = extract_dir

    files = [src] if scan_root.is_file() else [p for p in scan_root.rglob("*") if p.is_file()]
    imgs = sorted([p for p in files if p.suffix.lower() in IMAGE_EXTS])
    dats = sorted([p for p in files if p.suffix.lower() in DATA_EXTS])
    pdfs = sorted([p for p in files if p.suffix.lower() == ".pdf"])
    return imgs, dats, pdfs


def classify_panel(filename: str) -> str:
    low = filename.lower()
    for title, kws in PANEL_SPECS:
        if any(k in low for k in kws):
            return title
    return filename


def parse_dat_file(dat_path: Path) -> Optional[pd.DataFrame]:
    """Parse whitespace/comma/tab-delimited numeric table from C-ImmSim .dat/.txt."""
    rows: List[List[float]] = []
    for line in dat_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = re.split(r"[\s,;]+", s)
        try:
            nums = [float(x) for x in parts]
            if len(nums) >= 2:
                rows.append(nums)
        except ValueError:
            continue
    if not rows:
        return None
    min_len = min(len(r) for r in rows)
    trimmed = [r[:min_len] for r in rows]
    cols = ["time_step"] + [f"col_{i}" for i in range(1, min_len)]
    return pd.DataFrame(trimmed, columns=cols)


def render_mode_a_figure(
    dat_dfs: List[Tuple[str, pd.DataFrame]],
    dose_steps_list: List[int],
    fig_png: Path,
    fig_svg: Path,
) -> List[Dict[str, Any]]:
    """Render 300 DPI PNG + editable SVG from authentic .dat/.txt tables and return peak stats."""
    plt.rcParams["svg.fonttype"] = "none"
    selected = dat_dfs[:6]
    n = len(selected)
    ncols = 2 if n > 1 else 1
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(6.2 * ncols, 3.8 * nrows), dpi=300)
    axes_flat = np.atleast_1d(axes).ravel()

    peaks: List[Dict[str, Any]] = []
    for idx, (fname, df) in enumerate(selected):
        ax = axes_flat[idx]
        t = df["time_step"].values
        for c in df.columns[1:4]:
            y = df[c].values
            ax.plot(t, y, linewidth=1.5, label=c)
            p_idx = int(np.argmax(y))
            peaks.append({
                "source_file": fname,
                "series": c,
                "peak_value": round(float(y[p_idx]), 4),
                "peak_time_step": round(float(t[p_idx]), 2),
                "final_value": round(float(y[-1]), 4),
            })
        for d in dose_steps_list:
            ax.axvline(d, color="#64748b", linestyle=":", linewidth=1.0)
        ax.set_title(classify_panel(fname), fontsize=10, fontweight="bold")
        ax.set_xlabel("Time (steps, 1 step = 8h)", fontsize=8.5)
        ax.set_ylabel("Count / Concentration", fontsize=8.5)
        ax.legend(fontsize=7.5, frameon=True)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    for j in range(n, len(axes_flat)):
        axes_flat[j].axis("off")

    plt.tight_layout()
    fig.savefig(fig_png, dpi=300, bbox_inches="tight")
    fig.savefig(fig_svg, bbox_inches="tight")
    plt.close(fig)
    return peaks


PDF_CHART_SPECS: List[Tuple[int, str, str]] = [
    (1, "antigen_immunoglobulins", "Antigen & Immunoglobulins"),
    (2, "b_lymphocytes", "B Lymphocytes"),
    (3, "t_helper_cd4", "T-helper (CD4) Lymphocytes"),
    (4, "t_helper_subsets", "T-helper Subsets (Th0/Th1/Th2/Th17)"),
    (5, "t_cytotoxic_cd8", "T-cytotoxic (CD8) Lymphocytes"),
    (6, "natural_killer_cells", "Natural Killer Cells"),
    (7, "macrophages", "Macrophages"),
    (8, "dendritic_cells", "Dendritic Cells"),
    (9, "epithelial_cells", "Epithelial Cells"),
    (10, "cytokines", "Cytokines"),
]

# Chart digitization specs: (has_right_axis, y_label_left, y_label_right, legend_loc, [(series_name, rgb, axis_side)])
PDF_DIGITIZE_CONFIG: Dict[int, Tuple[bool, str, str, str, List[Tuple[str, Tuple[int, int, int], str]]]] = {
    1: (True, "Ag count/mL", "Ab count/µL", "upper right", [
        ("Ag", CIMMSIM_SLATE, "L"), ("IgM", CIMMSIM_BLUE, "R"),
        ("IgG1", CIMMSIM_GREEN, "R"), ("IgG2", CIMMSIM_RED, "R"),
    ]),
    2: (False, "cells/µL", "", "center right", [
        ("TotB", CIMMSIM_SLATE, "L"), ("BMem", CIMMSIM_BLUE, "L"),
        ("BNotMem", CIMMSIM_GREEN, "L"), ("BAct", CIMMSIM_RED, "L"),
    ]),
    3: (False, "cells/µL", "", "upper right", [
        ("TotTH", CIMMSIM_SLATE, "L"), ("THMem", CIMMSIM_BLUE, "L"),
        ("THNotMem", CIMMSIM_GREEN, "L"), ("THAct", CIMMSIM_RED, "L"),
    ]),
    4: (False, "cells/µL", "", "upper right", [
        ("TH0", CIMMSIM_SLATE, "L"), ("TH1", CIMMSIM_BLUE, "L"),
        ("TH2", CIMMSIM_GREEN, "L"), ("TH17", CIMMSIM_RED, "L"),
        ("TReg", CIMMSIM_ORANGE, "L"),
    ]),
    5: (False, "cells/µL", "", "upper right", [
        ("TotTC", CIMMSIM_SLATE, "L"), ("TCMem", CIMMSIM_BLUE, "L"),
        ("TCNotMem", CIMMSIM_GREEN, "L"), ("TCResting", CIMMSIM_RED, "L"),
    ]),
    6: (False, "cells/µL", "", "upper right", [
        ("NK", CIMMSIM_SLATE, "L"),
    ]),
    7: (False, "cells/µL", "", "center right", [
        ("TotMA", CIMMSIM_SLATE, "L"), ("MAAct", CIMMSIM_BLUE, "L"),
        ("MAIntern", CIMMSIM_GREEN, "L"), ("MAResting", CIMMSIM_RED, "L"),
    ]),
    8: (False, "cells/µL", "", "upper right", [
        ("TotDC", CIMMSIM_SLATE, "L"), ("DCAct", CIMMSIM_BLUE, "L"),
        ("DCResting", CIMMSIM_GREEN, "L"), ("DCInfect", CIMMSIM_RED, "L"),
    ]),
    9: (False, "cells/µL", "", "center right", [
        ("totEP", CIMMSIM_SLATE, "L"), ("EPact", CIMMSIM_BLUE, "L"),
        ("EPinfect", CIMMSIM_GREEN, "L"), ("EPpresI", CIMMSIM_RED, "L"),
    ]),
    10: (False, "count/µL", "", "upper right", [
        ("IFN-g", CIMMSIM_RED, "L"), ("IL-4", CIMMSIM_BLUE, "L"),
        ("IL-12", CIMMSIM_GREEN, "L"), ("TGF-b", CIMMSIM_GRAY, "L"),
        ("IL-2", CIMMSIM_ORANGE, "L"), ("IL-10", (155, 89, 182), "L"),
    ]),
}


def _make_digit_templates(font_size: int = 9) -> Dict[str, np.ndarray]:
    """Builds normalized 0-9 DejaVu Sans templates for deterministic axis tick reading."""
    tmpls: Dict[str, np.ndarray] = {}
    for d in "0123456789":
        fig = plt.figure(figsize=(0.4, 0.4), dpi=100)
        fig.patch.set_facecolor("white")
        fig.text(0.5, 0.5, d, fontsize=font_size, ha="center", va="center", color="black", family="DejaVu Sans")
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())[:, :, 0]
        plt.close(fig)
        ys, xs = np.where(buf < 180)
        crop = (255 - buf[ys.min() : ys.max() + 1, xs.min() : xs.max() + 1]).astype(float)
        crop = (crop - crop.mean()) / (crop.std() + 1e-8)
        tmpls[d] = crop
    return tmpls


_DIGIT_TEMPLATES: Optional[Dict[str, np.ndarray]] = None


def _get_digit_templates() -> Dict[str, np.ndarray]:
    global _DIGIT_TEMPLATES
    if _DIGIT_TEMPLATES is None:
        _DIGIT_TEMPLATES = _make_digit_templates(9)
    return _DIGIT_TEMPLATES


def _read_tick_number(strip_gray: np.ndarray, from_right: bool = True) -> Optional[int]:
    """Reads an integer tick label adjacent to an axis tick mark."""
    tmpls = _get_digit_templates()
    col_has = (strip_gray < 175).any(axis=0)
    spans: List[Tuple[int, int]] = []
    in_c = False
    start_x = 0
    for x, val in enumerate(col_has):
        if val and not in_c:
            start_x = x
            in_c = True
        elif not val and in_c:
            spans.append((start_x, x))
            in_c = False
    if in_c:
        spans.append((start_x, len(col_has)))
    if not spans:
        return None

    if from_right:
        kept = [spans[-1]]
        for sp in reversed(spans[:-1]):
            if kept[-1][0] - sp[1] <= 4:
                kept.append(sp)
            else:
                break
        kept.reverse()
    else:
        kept = [spans[0]]
        for sp in spans[1:]:
            if sp[0] - kept[-1][1] <= 4:
                kept.append(sp)
            else:
                break

    digits: List[str] = []
    for x0, x1 in kept:
        sub = strip_gray[:, x0:x1]
        ys = np.where((sub < 180).any(axis=1))[0]
        if len(ys) == 0:
            continue
        patch = (255 - sub[ys.min() : ys.max() + 1, :]).astype(float)
        if patch.shape[0] < 4 or patch.shape[1] < 2:
            continue
        best_d, best_s = None, -1e9
        for d, tmpl in tmpls.items():
            p_im = Image.fromarray(patch).resize((tmpl.shape[1], tmpl.shape[0]), Image.BILINEAR)
            arr = np.asarray(p_im, dtype=float)
            arr = (arr - arr.mean()) / (arr.std() + 1e-8)
            score = float((arr * tmpl).mean())
            if score > best_s:
                best_s, best_d = score, d
        if best_s > 0.30 and best_d is not None:
            digits.append(best_d)
    return int("".join(digits)) if digits else None


def _fit_linear_axis(pairs: Sequence[Tuple[int, Optional[int]]]) -> Tuple[float, float]:
    """Fits y_px -> y_val deterministically using RANSAC over parsed axis tick values."""
    valid = [(y, v) for y, v in pairs if v is not None]
    best_inliers: List[Tuple[int, int]] = []
    best_model = (0.0, 0.0)
    for i in range(len(valid)):
        for j in range(i + 1, len(valid)):
            y1, v1 = valid[i]
            y2, v2 = valid[j]
            if abs(y2 - y1) < 10 or v1 <= v2:
                continue
            slope = (v2 - v1) / (y2 - y1)
            intercept = v1 - slope * y1
            inliers: List[Tuple[int, int]] = []
            for yk, vk in valid:
                pred = slope * yk + intercept
                tol = max(1.0, 0.02 * max(abs(v1), abs(v2)))
                if abs(pred - vk) <= tol:
                    inliers.append((yk, vk))
            if len(inliers) > len(best_inliers):
                best_inliers = inliers
                best_model = (slope, intercept)
    if len(best_inliers) >= 2:
        ys = np.array([p[0] for p in best_inliers], dtype=float)
        vs = np.array([p[1] for p in best_inliers], dtype=float)
        slope, intercept = np.polyfit(ys, vs, 1)
        return float(slope), float(intercept)
    return best_model


def _find_legend_box(im: np.ndarray, left_x: int, top_y: int, right_x: int, bot_y: int) -> np.ndarray:
    """Detects the rounded light-gray legend box in the right 35% of the plot so it is masked out."""
    rx0 = left_x + int(0.65 * (right_x - left_x))
    rx1 = right_x - 2
    sub = im[top_y + 2 : bot_y - 2, rx0:rx1].astype(int)
    is_gray = (
        (np.abs(sub[:, :, 0] - sub[:, :, 1]) <= 2)
        & (np.abs(sub[:, :, 1] - sub[:, :, 2]) <= 2)
        & (sub[:, :, 0] >= 180)
        & (sub[:, :, 0] <= 235)
    )
    border_rows = np.where(is_gray.sum(axis=1) >= 50)[0]
    mask = np.zeros(im.shape[:2], dtype=bool)
    if len(border_rows) >= 2:
        r_top, r_bot = int(border_rows[0]), int(border_rows[-1])
        if 20 <= (r_bot - r_top) <= 135:
            b_cols = np.where(is_gray[r_top : r_bot + 1, :].sum(axis=0) >= 15)[0]
            if len(b_cols) >= 2:
                mask[
                    top_y + 2 + r_top - 2 : top_y + 2 + r_bot + 3,
                    rx0 + int(b_cols[0]) - 2 : rx0 + int(b_cols[-1]) + 3,
                ] = True
    return mask


def digitize_cimmsim_chart_png(
    png_path: Path,
    chart_num: int,
    simulated_days: float = 350.0,
) -> Dict[str, Dict[str, Any]]:
    """
    Deterministically digitizes time-course curves from an extracted C-ImmSim chart PNG.
    Returns {series_name: {"days": np.ndarray, "values": np.ndarray, "peak": float, "end_of_run": float, "day350": Optional[float], "rgb": tuple, "axis": str}}.
    """
    has_right, _yl, _yr, _loc, series_specs = PDF_DIGITIZE_CONFIG[chart_num]
    im = np.array(Image.open(png_path).convert("RGB"))
    gray = im.mean(axis=2)
    h, w = gray.shape
    dark = (im[:, :, 0] < 50) & (im[:, :, 1] < 50) & (im[:, :, 2] < 50)
    top_y = int(np.where(dark.sum(axis=1) > w * 0.5)[0][0])
    bot_y = int(np.where(dark.sum(axis=1) > w * 0.5)[0][-1])
    left_x = int(np.where(dark.sum(axis=0) > h * 0.4)[0][0])
    right_x = int(np.where(dark.sum(axis=0) > h * 0.4)[0][-1])

    xticks = np.where(dark[bot_y + 3, left_x : right_x + 1])[0] + left_x
    xg: List[List[int]] = []
    for x in xticks:
        if not xg or x - xg[-1][-1] > 2:
            xg.append([int(x)])
        else:
            xg[-1].append(int(x))
    x_day0 = float(np.mean(xg[0]))
    x_day350 = float(np.mean(xg[-1]))

    def _group_ticks(rows_arr: np.ndarray) -> List[int]:
        grp: List[List[int]] = []
        for y in rows_arr:
            if not grp or y - grp[-1][-1] > 2:
                grp.append([int(y)])
            else:
                grp[-1].append(int(y))
        return [int(round(np.mean(g))) for g in grp]

    yticks = _group_ticks(np.where(dark[top_y : bot_y + 1, left_x - 3])[0] + top_y)
    l_pairs = [
        (
            yc,
            _read_tick_number(
                gray[max(0, yc - 7) : min(h, yc + 8), max(0, left_x - 62) : max(0, left_x - 5)],
                from_right=True,
            ),
        )
        for yc in yticks
    ]
    l_slope, l_ic = _fit_linear_axis(l_pairs)

    r_slope, r_ic = l_slope, l_ic
    if has_right:
        ryticks = _group_ticks(np.where(dark[top_y : bot_y + 1, min(w - 1, right_x + 3)])[0] + top_y)
        r_pairs = [
            (
                yc,
                _read_tick_number(
                    gray[max(0, yc - 7) : min(h, yc + 8), min(w, right_x + 7) : min(w, right_x + 52)],
                    from_right=False,
                ),
            )
            for yc in ryticks
        ]
        r_slope, r_ic = _fit_linear_axis(r_pairs)

    legend_mask = _find_legend_box(im, left_x, top_y, right_x, bot_y)
    xs_grid = np.arange(int(round(x_day0)), int(round(x_day350)) + 1)
    days = float(simulated_days) * (xs_grid - x_day0) / max(1.0, (x_day350 - x_day0))
    im_f = im.astype(float)

    out: Dict[str, Dict[str, Any]] = {}
    for name, rgb, side in series_specs:
        tol = 26.0 if rgb in (CIMMSIM_SLATE, CIMMSIM_GRAY) else 34.0
        dist = np.linalg.norm(im_f - np.array(rgb, dtype=float), axis=2)
        mask = (dist <= tol) & (~legend_mask)
        y_vals = np.full(len(xs_grid), np.nan)
        for xi, x in enumerate(xs_grid):
            col_ys = np.where(mask[top_y + 1 : bot_y, x])[0] + top_y + 1
            if len(col_ys) > 0:
                if col_ys.max() - col_ys.min() >= 6:
                    y_vals[xi] = float(col_ys.min())
                else:
                    y_vals[xi] = float(np.median(col_ys))

        valid = np.where(~np.isnan(y_vals))[0]
        sl, ic = (r_slope, r_ic) if side == "R" else (l_slope, l_ic)
        if len(valid) < 5:
            vals = np.zeros_like(days)
        else:
            raw_peak = max(0.0, float(np.max(sl * y_vals[valid] + ic)))
            last_val = max(0.0, float(sl * y_vals[valid[-1]] + ic))
            zero_y = (-ic / sl) if sl != 0 else float(bot_y - 10)
            # For sharp antigen spikes, zero out wide occluded inter-spike valleys (> 8 px)
            if name == "Ag":
                for k_idx in range(len(valid) - 1):
                    if valid[k_idx + 1] - valid[k_idx] > 8:
                        y_vals[valid[k_idx] + 2 : valid[k_idx + 1] - 1] = zero_y
                valid = np.where(~np.isnan(y_vals))[0]
            # Only anchor tail to 0 if curve vanished in first half (e.g. cytokines/Ag) or already decayed < 3% of peak
            if ((len(xs_grid) - 1) - valid[-1] > 20) and (
                (valid[-1] < 0.45 * len(xs_grid)) or (raw_peak > 0 and last_val < 0.03 * raw_peak)
            ):
                y_vals[valid[-1] + 5 :] = zero_y
                valid = np.where(~np.isnan(y_vals))[0]
            interp_y = np.interp(np.arange(len(xs_grid)), valid, y_vals[valid])
            vals = np.maximum(0.0, sl * interp_y + ic)

        end_val = round(float(np.median(vals[-5:])), 1)
        out[name] = {
            "days": days,
            "values": vals,
            "peak": round(float(np.max(vals)), 1),
            "end_of_run": end_val,
            "day350": end_val if simulated_days >= 340.0 else None,
            "rgb": rgb,
            "axis": side,
        }

    # Reconstruct occluded Total curves when hidden directly behind subset curves
    if "TotTC" in out and out["TotTC"]["peak"] == 0.0 and "TCNotMem" in out and "TCMem" in out:
        tot = out["TCNotMem"]["values"] + out["TCMem"]["values"]
        end_v = round(float(np.median(tot[-5:])), 1)
        out["TotTC"]["values"] = tot
        out["TotTC"]["peak"] = round(float(np.max(tot)), 1)
        out["TotTC"]["end_of_run"] = end_v
        out["TotTC"]["day350"] = end_v if simulated_days >= 340.0 else None
    if "totEP" in out and out["totEP"]["peak"] == 0.0 and "EPact" in out and "EPinfect" in out:
        tot = out["EPact"]["values"] + out["EPinfect"]["values"]
        end_v = round(float(np.median(tot[-5:])), 1)
        out["totEP"]["values"] = tot
        out["totEP"]["peak"] = round(float(np.max(tot)), 1)
        out["totEP"]["end_of_run"] = end_v
        out["totEP"]["day350"] = end_v if simulated_days >= 340.0 else None
    if "TotB" in out and "BMem" in out and "BNotMem" in out:
        tot_sum = out["BMem"]["values"] + out["BNotMem"]["values"]
        if out["TotB"]["end_of_run"] < out["BNotMem"]["end_of_run"]:
            comb = np.maximum(out["TotB"]["values"], tot_sum)
            end_v = round(float(np.median(comb[-5:])), 1)
            out["TotB"]["values"] = comb
            out["TotB"]["peak"] = round(float(np.max(comb)), 1)
            out["TotB"]["end_of_run"] = end_v
            out["TotB"]["day350"] = end_v if simulated_days >= 340.0 else None
    return out


def parse_cimmsim_pdf_allele_hits(doc: Any) -> Tuple[Dict[str, int], int]:
    """Parses per-allele predicted MHC binder counts and B-cell epitope count from PDF text pages."""
    if len(doc) <= 2:
        return {}, 0
    full_txt = "\n".join(doc[i].get_text("text") for i in range(2, len(doc)))
    allele_counts: Dict[str, int] = {}
    for sec in re.split(r"(?=Allele:\s*\S+)", full_txt):
        m = re.match(r"Allele:\s*(\S+)", sec)
        if m:
            allele = m.group(1).strip()
            hits = re.findall(r"^\s*\d+\]\s+pos=\s*(\d+)\s+score=", sec, flags=re.M)
            allele_counts[allele] = len(hits)
    b_hits = re.findall(r"^\s*\d+\]\s+pos=\s*\d+\s+len=", full_txt, flags=re.M)
    return allele_counts, len(b_hits)


def parse_cimmsim_pdf_report(
    pdf_path: Path, out_plots_dir: Path
) -> Tuple[Dict[str, Any], Dict[int, Tuple[str, Path]], Dict[int, Dict[str, Dict[str, Any]]]]:
    """
    Parse Page 1 run metadata, per-allele binder counts from text pages (3+), and extract +
    digitize the 10 embedded chart images from Pages 1-2 of an official C-ImmSim PDF report.
    """
    try:
        import pymupdf
    except ImportError:
        try:
            import fitz as pymupdf  # type: ignore
        except ImportError as exc:
            extra_hint = ""
            try:
                import pdfplumber  # noqa: F401
                extra_hint = " (pdfplumber is installed for text extraction, but PyMuPDF is required for embedded raster plot extraction.)"
            except ImportError:
                pass
            raise RuntimeError(
                "PyMuPDF ('pymupdf') is required to parse C-ImmSim PDF reports and extract embedded charts"
                f"{extra_hint} Install it with: pip install pymupdf"
            ) from exc

    out_plots_dir.mkdir(parents=True, exist_ok=True)
    doc = pymupdf.open(str(pdf_path))
    if len(doc) < 2:
        doc.close()
        raise RuntimeError(f"Expected at least 2 pages in C-ImmSim PDF report, found {len(doc)}.")

    # 1. Parse Page 1 text metadata ONLY (page index 0)
    page1_text = doc[0].get_text("text")
    meta: Dict[str, Any] = {}

    m_job = re.search(r"Job\s*ID:\s*([A-Za-z0-9_-]+)", page1_text)
    if m_job:
        meta["job_id"] = m_job.group(1).strip()

    m_steps = re.search(r"Steps:\s*(\d+)", page1_text)
    if m_steps:
        meta["sim_steps"] = int(m_steps.group(1))

    m_vol = re.search(r"Volume:\s*(\d+)", page1_text)
    if m_vol:
        meta["sim_volume"] = int(m_vol.group(1))

    m_seed = re.search(r"Seed:\s*(\d+)", page1_text)
    if m_seed:
        meta["random_seed"] = int(m_seed.group(1))

    hla_parsed: Dict[str, List[str]] = {}
    for locus in ("HLA-A", "HLA-B", "HLA-DR"):
        m_h = re.search(rf"{locus}:\s*([A-Za-z0-9_]+)\s*/\s*([A-Za-z0-9_]+)", page1_text)
        if m_h:
            hla_parsed[locus] = [m_h.group(1).strip(), m_h.group(2).strip()]
    if hla_parsed:
        meta["host_hla"] = hla_parsed

    inj_matches = re.findall(
        r"Injection\s+\d+:\s*[^|\n]+\|\s*time\s*step\s+(\d+)\s*\|\s*(\d+)\s*Ag",
        page1_text,
        flags=re.IGNORECASE,
    )
    if inj_matches:
        meta["dose_steps"] = ",".join(t for t, _ in inj_matches)
        meta["ag_inject"] = int(inj_matches[0][1])

    # 2. Extract embedded images from Pages 1-2 ONLY (indices 0 and 1)
    # Sort images on each page in reading order (top-to-bottom rows, left-to-right columns)
    ordered_xrefs: List[int] = []
    for p_idx, expected_count in ((0, 4), (1, 6)):
        page = doc[p_idx]
        seen_xrefs = set()
        positioned: List[Tuple[int, float, int]] = []
        for img_info in page.get_images(full=True):
            xref = img_info[0]
            if xref in seen_xrefs:
                continue
            seen_xrefs.add(xref)
            rects = page.get_image_rects(xref)
            if rects:
                r = rects[0]
                row_bin = int(round(r.y0 / 40.0))
                positioned.append((row_bin, float(r.x0), xref))
            else:
                positioned.append((9999, 0.0, xref))
        positioned.sort(key=lambda item: (item[0], item[1]))
        ordered_xrefs.extend([x for _, _, x in positioned[:expected_count]])

    if len(ordered_xrefs) < 10:
        doc.close()
        raise RuntimeError(
            f"Expected 10 embedded chart images across Pages 1-2 of '{pdf_path.name}', "
            f"but extracted {len(ordered_xrefs)}."
        )

    extracted_plots: Dict[int, Tuple[str, Path]] = {}
    digitized_charts: Dict[int, Dict[str, Dict[str, Any]]] = {}
    parsed_sim_steps = int(meta.get("sim_steps", 1050))
    parsed_sim_days = round(parsed_sim_steps / 3.0, 1)
    for (num, slug, title), xref in zip(PDF_CHART_SPECS, ordered_xrefs[:10]):
        out_png = out_plots_dir / f"plot_{num:02d}_{slug}.png"
        base_img = doc.extract_image(xref)
        if base_img and base_img.get("ext", "").lower() == "png":
            out_png.write_bytes(base_img["image"])
        else:
            pix = pymupdf.Pixmap(doc, xref)
            if pix.n - pix.alpha > 3:
                pix = pymupdf.Pixmap(pymupdf.csRGB, pix)
            pix.save(str(out_png))
        extracted_plots[num] = (title, out_png)
        digitized_charts[num] = digitize_cimmsim_chart_png(out_png, num, simulated_days=parsed_sim_days)

    allele_counts, b_epitope_count = parse_cimmsim_pdf_allele_hits(doc)
    if allele_counts:
        meta["allele_binder_counts"] = allele_counts
    meta["b_cell_epitope_count"] = b_epitope_count

    doc.close()
    return meta, extracted_plots, digitized_charts


def compute_immune_metrics_summary(
    digitized_charts: Dict[int, Dict[str, Dict[str, Any]]],
    allele_binder_counts: Dict[str, int],
    b_cell_epitope_count: int,
    actual_sim_steps: int = 1050,
) -> Dict[str, Any]:
    """ENG-V2-26 & BIO-V2-36: Build Peak & end_of_run immune_metrics (day350 populated only when simulated_days >= 340)."""
    simulated_days = round(float(actual_sim_steps) / 3.0, 1)
    has_day350 = simulated_days >= 340.0
    targets: List[Tuple[int, str, str]] = [
        (1, "Ag", "Ag"),
        (1, "IgM", "IgM"),
        (1, "IgG1", "IgG1"),
        (1, "IgG2", "IgG2"),
        (2, "BMem", "BMem"),
        (4, "TH1", "TH1"),
        (4, "TH2", "TH2"),
        (4, "TReg", "TReg"),
        (3, "THMem", "THMem"),
        (5, "TotTC", "TotTC"),
        (5, "TCMem", "TCMem"),
        (10, "IFN-g", "IFN-g"),
        (10, "IL-2", "IL-2"),
        (10, "IL-12", "IL-12"),
        (10, "IL-10", "IL-10"),
        (10, "TGF-b", "TGF-b"),
        (9, "EPinfect", "EPinfect"),
    ]
    metrics: Dict[str, Any] = {
        "actual_sim_steps": int(actual_sim_steps),
        "simulated_days": simulated_days,
    }
    if not has_day350:
        metrics["horizon_caveat"] = (
            f"Simulation ran for {actual_sim_steps} steps (~{simulated_days} days, < 340 days); "
            "day350 values are set to None. Use end_of_run values instead."
        )
    for chart_num, src_key, out_key in targets:
        s = digitized_charts.get(chart_num, {}).get(src_key)
        if s is None and out_key in {"TReg", "IL-10", "TGF-b"}:
            continue
        s = s or {}
        end_val = float(s.get("end_of_run", s.get("day350", 0.0)) or 0.0)
        metrics[out_key] = {
            "peak": float(s.get("peak", 0.0)),
            "end_of_run": end_val,
            "day350": end_val if has_day350 else None,
        }

    th1_peak = metrics["TH1"]["peak"]
    th2_peak = metrics["TH2"]["peak"]
    metrics["th1_th2_ratio"] = round(th1_peak / max(th2_peak, 1.0), 2)

    c1 = digitized_charts.get(1, {})
    if all(k in c1 for k in ("IgM", "IgG1", "IgG2")):
        days = c1["IgM"]["days"]
        tot_ig = c1["IgM"]["values"] + c1["IgG1"]["values"] + c1["IgG2"]["values"]
        prime_mask = (days >= 0.0) & (days < 28.0)
        boost_mask = days >= 56.0
        prime_peak = float(np.max(tot_ig[prime_mask])) if np.any(prime_mask) else 0.0
        boost_peak = float(np.max(tot_ig[boost_mask])) if np.any(boost_mask) else 0.0
        metrics["prime_to_boost_ig_fold"] = round(boost_peak / max(prime_peak, 1.0), 2)
    else:
        metrics["prime_to_boost_ig_fold"] = 0.0

    metrics["cytokine_units"] = "count/µL"
    metrics["b_cell_epitope_count"] = int(b_cell_epitope_count)
    metrics["allele_binder_counts"] = allele_binder_counts
    return metrics


def render_digitized_composite_figure(
    chart_nums: Sequence[int],
    panel_letters: Sequence[str],
    digitized_charts: Dict[int, Dict[str, Dict[str, Any]]],
    dose_days: Sequence[float],
    nrows: int,
    ncols: int,
    suptitle: str,
    fig_png: Path,
    fig_svg: Path,
) -> List[str]:
    """Re-renders authentic digitized C-ImmSim curves as publication-grade 300 DPI PNG + SVG."""
    plt.rcParams["svg.fonttype"] = "none"
    title_map = {num: title for num, _slug, title in PDF_CHART_SPECS}
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.6 * ncols, 4.15 * nrows), dpi=300)
    axes_flat = np.atleast_1d(axes).ravel()

    labeled_titles: List[str] = []
    for idx, (cnum, letter) in enumerate(zip(chart_nums, panel_letters)):
        ax = axes_flat[idx]
        has_right, y_left, y_right, leg_loc, series_specs = PDF_DIGITIZE_CONFIG[cnum]
        cdata = digitized_charts.get(cnum, {})

        ax_r = ax.twinx() if has_right else None
        handles: List[Any] = []
        labels: List[str] = []
        l_max = 1.0
        r_max = 1.0

        for sname, rgb, side in series_specs:
            sdata = cdata.get(sname)
            if not sdata:
                continue
            color_hex = "#{:02x}{:02x}{:02x}".format(*rgb)
            target_ax = ax_r if (side == "R" and ax_r is not None) else ax
            (ln,) = target_ax.plot(sdata["days"], sdata["values"], color=color_hex, lw=1.6, label=sname, zorder=3)
            handles.append(ln)
            labels.append(sname)
            if side == "R":
                r_max = max(r_max, float(np.max(sdata["values"])))
            else:
                l_max = max(l_max, float(np.max(sdata["values"])))

        for d_day in dose_days:
            ax.axvline(d_day, color="#64748b", linestyle="--", linewidth=0.9, alpha=0.65, zorder=1)

        ax.set_xlim(0.0, 350.0)
        ax.set_ylim(-0.04 * l_max, 1.18 * l_max)
        if ax_r is not None:
            ax_r.set_ylim(-0.04 * r_max, 1.18 * r_max)
            ax_r.set_ylabel(y_right, fontsize=9.0, color="#1e293b")
            ax_r.spines["top"].set_visible(False)

        ax.set_xlabel("Time (days)", fontsize=9.0)
        ax.set_ylabel(y_left, fontsize=9.0)
        full_title = f"{letter}. {title_map[cnum]}"
        labeled_titles.append(full_title)
        ax.set_title(full_title, fontsize=10.5, fontweight="bold", pad=8)
        ax.grid(True, linestyle=":", alpha=0.35)
        ax.spines["top"].set_visible(False)
        if not has_right:
            ax.spines["right"].set_visible(False)

        ax.legend(
            handles,
            labels,
            loc=leg_loc,
            fontsize=7.6,
            frameon=True,
            facecolor="white",
            edgecolor="#cbd5e1",
            framealpha=0.92,
            ncol=1 if len(labels) <= 5 else 2,
        )

    for j in range(len(chart_nums), len(axes_flat)):
        axes_flat[j].axis("off")

    fig.suptitle(suptitle, fontsize=12.4, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(fig_png, dpi=300, bbox_inches="tight")
    fig.savefig(fig_svg, bbox_inches="tight")
    plt.close(fig)
    return labeled_titles


def render_pdf_composite_figure(
    panel_items: Sequence[Tuple[str, Path]],
    nrows: int,
    ncols: int,
    suptitle: str,
    fig_png: Path,
    fig_svg: Path,
) -> List[str]:
    """Render a publication-grade 300 DPI PNG + editable SVG composite grid of extracted C-ImmSim charts."""
    plt.rcParams["svg.fonttype"] = "none"
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.4 * ncols, 4.1 * nrows), dpi=300)
    axes_flat = np.atleast_1d(axes).ravel()
    letters = "ABCDEFGHIJ"

    labeled_titles: List[str] = []
    for idx, (title, img_path) in enumerate(panel_items):
        ax = axes_flat[idx]
        img = plt.imread(str(img_path))
        ax.imshow(img)
        full_title = f"{letters[idx]}. {title}"
        labeled_titles.append(full_title)
        ax.set_title(full_title, fontsize=10.5, fontweight="bold", pad=8)
        ax.axis("off")

    for j in range(len(panel_items), len(axes_flat)):
        axes_flat[j].axis("off")

    fig.suptitle(suptitle, fontsize=12.5, fontweight="bold", y=0.995)
    plt.tight_layout(rect=[0, 0, 1, 0.96])
    fig.savefig(fig_png, dpi=300, bbox_inches="tight")
    fig.savefig(fig_svg, bbox_inches="tight")
    plt.close(fig)
    return labeled_titles


def render_mode_b_figure(img_paths: List[Path], fig_png: Path, fig_svg: Path) -> List[str]:
    """Composite up to 6 official C-ImmSim graph images into a 2x3 (or adaptive) 300 DPI PNG + SVG."""
    plt.rcParams["svg.fonttype"] = "none"
    selected = img_paths[:6]
    n = len(selected)
    ncols = 3 if n >= 3 else n
    nrows = int(np.ceil(n / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(5.2 * ncols, 4.0 * nrows), dpi=300)
    axes_flat = np.atleast_1d(axes).ravel()

    panel_names: List[str] = []
    for idx, p in enumerate(selected):
        ax = axes_flat[idx]
        img = plt.imread(str(p))
        ax.imshow(img)
        title = classify_panel(p.name)
        panel_names.append(title)
        ax.set_title(title, fontsize=9.5, fontweight="bold", pad=6)
        ax.axis("off")

    for j in range(n, len(axes_flat)):
        axes_flat[j].axis("off")

    plt.tight_layout()
    fig.savefig(fig_png, dpi=300, bbox_inches="tight")
    fig.savefig(fig_svg, bbox_inches="tight")
    plt.close(fig)
    return panel_names


def run_phase2_ingest(
    run_dir: Path,
    cid: str,
    adj_name: str,
    results_path: Path,
    hla: Dict[str, List[str]],
    dose_steps: str,
    sim_steps: int,
    sim_volume: int,
    random_seed: int,
    ag_inject: int,
    adjuvant_qty: int,
    allow_short_horizon: bool = False,
    start_time: Optional[float] = None,
) -> int:
    """Phase 2: Ingest authentic C-ImmSim results with zero fabrication."""
    if start_time is None:
        start_time = time.perf_counter()
    requested_sim_steps = int(sim_steps)
    actual_sim_steps = int(sim_steps)
    horizon_mismatch = False
    imm_dir = run_dir / "immune_sim"
    tables_dir = run_dir / "tables"
    figs_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (imm_dir, tables_dir, figs_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    imgs, dats, pdfs = collect_cimmsim_files(results_path, imm_dir / "extracted_results")
    archived_pdf: Optional[Path] = None
    if pdfs:
        archived_pdf = imm_dir / "step2_9_cimmsim_report.pdf"
        if pdfs[0].resolve() != archived_pdf.resolve():
            shutil.copy2(pdfs[0], archived_pdf)

    fig_png = figs_dir / "step2_9_immune_simulation.png"
    fig_svg = figs_dir / "step2_9_immune_simulation.svg"
    innate_png = figs_dir / "step2_9_innate_immunity.png"
    innate_svg = figs_dir / "step2_9_innate_immunity.svg"

    peaks_rows: List[Dict[str, Any]] = []
    ingested_panels: List[str] = []
    innate_panels: List[str] = []
    job_id: Optional[str] = None
    has_innate_fig = False
    immune_metrics: Dict[str, Any] = {}
    warnings: List[str] = []

    if not imgs and not dats and pdfs:
        pdf_meta, extracted_plots, digitized_charts = parse_cimmsim_pdf_report(pdfs[0], imm_dir / "extracted_plots")
        job_id = pdf_meta.get("job_id")
        if "sim_steps" in pdf_meta:
            actual_sim_steps = int(pdf_meta["sim_steps"])
            sim_steps = actual_sim_steps
        if "sim_volume" in pdf_meta:
            sim_volume = int(pdf_meta["sim_volume"])
        if "random_seed" in pdf_meta:
            random_seed = int(pdf_meta["random_seed"])
        if "dose_steps" in pdf_meta:
            dose_steps = str(pdf_meta["dose_steps"])
        if "ag_inject" in pdf_meta:
            ag_inject = int(pdf_meta["ag_inject"])
        if "host_hla" in pdf_meta:
            for k, v in pdf_meta["host_hla"].items():
                hla[k] = v

        # BIO-V2-35: Check actual_sim_steps vs requested --sim-steps (>10% shortfall -> SIM_HORIZON_MISMATCH)
        if actual_sim_steps < requested_sim_steps * 0.90:
            horizon_mismatch = True
            warnings.append(
                f"SIM_HORIZON_MISMATCH: PDF reports actual_sim_steps={actual_sim_steps} (~{round(actual_sim_steps / 3.0, 1)} days), "
                f"which is >10% shorter than requested --sim-steps={requested_sim_steps} (~{round(requested_sim_steps / 3.0, 1)} days)."
            )

        allele_binder_counts: Dict[str, int] = pdf_meta.get("allele_binder_counts", {})
        b_ep_count = int(pdf_meta.get("b_cell_epitope_count", 0))
        immune_metrics = compute_immune_metrics_summary(
            digitized_charts,
            allele_binder_counts,
            b_ep_count,
            actual_sim_steps=actual_sim_steps,
        )
        for allele, hit_cnt in sorted(allele_binder_counts.items()):
            if hit_cnt > 100:
                warnings.append(
                    f"Hyper-permissive HLA allele '{allele}' yielded {hit_cnt} predicted peptide hits (> 100) "
                    "in C-ImmSim; interpret MHC presentation magnitude cautiously."
                )

        dose_steps_list = [int(x.strip()) for x in dose_steps.split(",") if x.strip().isdigit()]
        dose_days = [round(max(0, s - 1) / 3.0) for s in dose_steps_list] or [0, 28, 56]

        job_tag = f" | Job {job_id}" if job_id else ""
        meta_sub = f"{cid} ({adj_name}){job_tag} | {sim_steps} steps, {sim_volume} µL, doses {dose_steps}"

        ingested_panels = render_digitized_composite_figure(
            chart_nums=(1, 2, 3, 4, 5, 10),
            panel_letters=("A", "B", "C", "D", "E", "F"),
            digitized_charts=digitized_charts,
            dose_days=dose_days,
            nrows=2,
            ncols=3,
            suptitle=f"C-ImmSim Adaptive & Cytokine Immune Response - {meta_sub}",
            fig_png=fig_png,
            fig_svg=fig_svg,
        )
        innate_panels = render_digitized_composite_figure(
            chart_nums=(6, 7, 8, 9),
            panel_letters=("G", "H", "I", "J"),
            digitized_charts=digitized_charts,
            dose_days=dose_days,
            nrows=2,
            ncols=2,
            suptitle=f"C-ImmSim Innate Immunity & Epithelial Dynamics - {meta_sub}",
            fig_png=innate_png,
            fig_svg=innate_svg,
        )
        has_innate_fig = True
        ingestion_mode = "official_cimmsim_pdf_report"
    elif dats:
        dose_list = [int(x.strip()) for x in dose_steps.split(",") if x.strip().isdigit()]
        parsed_dats: List[Tuple[str, pd.DataFrame]] = []
        for dp in dats:
            df_d = parse_dat_file(dp)
            if df_d is not None and not df_d.empty:
                parsed_dats.append((dp.name, df_d))
        if parsed_dats:
            ingestion_mode = "Mode A (Numerical .dat/.txt)"
            peaks_rows = render_mode_a_figure(parsed_dats, dose_list, fig_png, fig_svg)
            ingested_panels = [classify_panel(name) for name, _ in parsed_dats[:6]]
        elif imgs:
            ingestion_mode = "Mode B (Official C-ImmSim Graphs)"
            ingested_panels = render_mode_b_figure(imgs, fig_png, fig_svg)
        else:
            raise RuntimeError("Found .dat/.txt files but none contained parseable numeric time-course rows.")
    elif imgs:
        ingestion_mode = "Mode B (Official C-ImmSim Graphs)"
        ingested_panels = render_mode_b_figure(imgs, fig_png, fig_svg)
    else:
        raise RuntimeError(
            f"No authentic C-ImmSim .png/.jpg graphs, .dat/.txt tables, or .pdf report found in '{results_path}'. "
            "Zero-Fabrication Rule: cannot generate synthetic immune curves."
        )

    peaks_csv = tables_dir / "step2_9_timecourse_peaks.csv"
    if peaks_rows:
        pd.DataFrame(peaks_rows).to_csv(peaks_csv, index=False)

    all_ingested_panels = ingested_panels + innate_panels
    summary_csv = tables_dir / "step2_9_immune_summary.csv"
    simulated_days = round(float(actual_sim_steps) / 3.0, 1)
    # BIO-V2-36: Explicit HLA panel mismatch metadata comparing C-ImmSim 6 fixed alleles vs Step 2.2d 27-allele panel
    fixed_allele_count = sum(len(v) for v in hla.values())
    hla_panel_mismatch = (
        f"C-ImmSim simulates a fixed host diploid HLA genotype ({fixed_allele_count} alleles: "
        f"HLA-A={'/'.join(hla['HLA-A'])}, HLA-B={'/'.join(hla['HLA-B'])}, HLA-DR={'/'.join(hla['HLA-DR'])}), "
        f"whereas Step 2.2d population coverage evaluates the 27-allele global reference panel. "
        f"Results reflect single-host HLA presentation rather than global population-averaged immunity."
    )

    qc_status = "WARN" if (horizon_mismatch and not allow_short_horizon) else "PASS"

    summary_row: Dict[str, Any] = {
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "job_id": job_id or "",
        "ingestion_mode": ingestion_mode,
        "panels_ingested": len(all_ingested_panels),
        "dose_steps": dose_steps,
        "requested_sim_steps": requested_sim_steps,
        "actual_sim_steps": actual_sim_steps,
        "sim_steps": actual_sim_steps,
        "simulated_days": simulated_days,
        "sim_volume_uL": sim_volume,
        "random_seed": random_seed,
        "ag_inject": ag_inject,
        "adjuvant_qty": adjuvant_qty,
        "hla_a": "/".join(hla["HLA-A"]),
        "hla_b": "/".join(hla["HLA-B"]),
        "hla_dr": "/".join(hla["HLA-DR"]),
        "cytokine_units": immune_metrics.get("cytokine_units", "count/µL"),
    }
    for mkey in ("Ag", "IgM", "IgG1", "IgG2", "BMem", "TH1", "TH2", "TReg", "THMem", "TotTC", "TCMem", "IFN-g", "IL-2", "IL-12", "IL-10", "TGF-b", "EPinfect"):
        mval = immune_metrics.get(mkey, {})
        slug_k = mkey.lower().replace("-", "")
        summary_row[f"{slug_k}_peak"] = mval.get("peak", "")
        summary_row[f"{slug_k}_end_of_run"] = mval.get("end_of_run", "")
        summary_row[f"{slug_k}_day350"] = "" if mval.get("day350") is None else mval.get("day350", "")
    summary_row["th1_th2_ratio"] = immune_metrics.get("th1_th2_ratio", "")
    summary_row["prime_to_boost_ig_fold"] = immune_metrics.get("prime_to_boost_ig_fold", "")
    summary_row["b_cell_epitope_count"] = immune_metrics.get("b_cell_epitope_count", "")
    summary_row["allele_binder_counts"] = "; ".join(
        f"{k}={v}" for k, v in immune_metrics.get("allele_binder_counts", {}).items()
    )
    summary_row["status"] = qc_status
    pd.DataFrame([summary_row]).to_csv(summary_csv, index=False)

    captions_path = figs_dir / "captions.json"
    captions = json.loads(captions_path.read_text(encoding="utf-8")) if captions_path.exists() else {}
    job_clause = f" (Job ID: {job_id})" if job_id else ""
    fig_caption = (
        f"Step 2.9 C-ImmSim Adaptive & Cytokine Immune Simulation (Panels A–F) for {cid} ({adj_name}){job_clause} "
        f"via {ingestion_mode}. 3-dose schedule at steps {dose_steps} (days 0, 28, 56 dashed markers; {sim_steps} total steps, "
        f"{sim_volume} µL, seed {random_seed}; HLA-A {'/'.join(hla['HLA-A'])}, "
        f"HLA-B {'/'.join(hla['HLA-B'])}, HLA-DR {'/'.join(hla['HLA-DR'])}; Panel F cytokines in count/µL)."
    )
    captions[fig_png.name] = fig_caption
    figure_captions: Dict[str, str] = {fig_png.name: fig_caption}
    if has_innate_fig:
        innate_caption = (
            f"Step 2.9 C-ImmSim Innate Immunity & Epithelial Cell Dynamics (Panels G–J: NK cells, Macrophages, "
            f"Dendritic cells, Epithelial cells) for {cid} ({adj_name}){job_clause} via {ingestion_mode} ({sim_volume} µL)."
        )
        captions[innate_png.name] = innate_caption
        figure_captions[innate_png.name] = innate_caption
    captions_path.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    tables_list = [str(summary_csv)] + ([str(peaks_csv)] if peaks_rows else [])
    figures_list = [str(fig_png)] + ([str(innate_png)] if has_innate_fig else [])
    outputs: Dict[str, Any] = {
        "tables": tables_list,
        "figures": figures_list,
        "figure_captions": figure_captions,
        "immune_simulation_png": str(fig_png),
        "immune_simulation_svg": str(fig_svg),
        "immune_summary_csv": str(summary_csv),
    }
    if has_innate_fig:
        outputs["innate_immunity_png"] = str(innate_png)
        outputs["innate_immunity_svg"] = str(innate_svg)
    if peaks_rows:
        outputs["timecourse_peaks_csv"] = str(peaks_csv)
    if archived_pdf is not None:
        outputs["cimmsim_report_pdf"] = str(archived_pdf)

    summary_md_path = metrics_dir / "step2_9_summary.md"
    outputs["summary_markdown"] = str(summary_md_path)

    params_dict: Dict[str, Any] = {
        "dose_steps": dose_steps,
        "requested_sim_steps": requested_sim_steps,
        "actual_sim_steps": actual_sim_steps,
        "sim_steps": actual_sim_steps,
        "simulated_days": simulated_days,
        "allow_short_horizon": bool(allow_short_horizon),
        "sim_volume_uL": sim_volume,
        "random_seed": random_seed,
        "ag_inject": ag_inject,
        "adjuvant_qty": adjuvant_qty,
        "host_hla": hla,
    }
    if job_id:
        params_dict["job_id"] = job_id

    metrics: Dict[str, Any] = {
        "step": "2.9_immune_simulation",
        "step_name": "C-ImmSim Immune Simulation",
        "status": qc_status,
        "qc_status": qc_status,
        "construct_id": cid,
        "adjuvant_name": adj_name,
        "ingestion_mode": ingestion_mode,
        "ingested_panels": all_ingested_panels,
        "actual_sim_steps": actual_sim_steps,
        "simulated_days": simulated_days,
        "hla_panel_mismatch": hla_panel_mismatch,
        "central_tolerance_caveat": CIMMSIM_CENTRAL_TOLERANCE_CAVEAT,
        "parameters": params_dict,
        "immune_metrics": immune_metrics,
        "warnings": warnings,
        "outputs": outputs,
    }
    attach_stage2_telemetry(
        metrics,
        start_time=start_time,
        step_id="step2_9",
        run_dir=run_dir,
        summary=f"{cid}: qc={qc_status}, steps={actual_sim_steps} (~{simulated_days}d), panels={len(all_ingested_panels)}",
    )
    metrics_path = metrics_dir / "step2_9_metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    # Build 3-section Markdown summary
    job_clause_md = f" (Job `{job_id}`)" if job_id else ""
    warnings_md = (
        "No HLA allele over-prediction or simulation warnings triggered."
        if not warnings
        else "\n".join(f"  - {w}" for w in warnings)
    )
    metric_rows_md = []
    unit_map = {
        "Ag": "count/mL", "IgM": "count/µL", "IgG1": "count/µL", "IgG2": "count/µL",
        "BMem": "cells/µL", "TH1": "cells/µL", "TH2": "cells/µL", "THMem": "cells/µL",
        "TotTC": "cells/µL", "TCMem": "cells/µL", "IFN-g": "count/µL", "IL-2": "count/µL",
        "IL-12": "count/µL", "EPinfect": "cells/µL",
    }
    for mkey in ("Ag", "IgM", "IgG1", "IgG2", "BMem", "TH1", "TH2", "THMem", "TotTC", "TCMem", "IFN-g", "IL-2", "IL-12", "EPinfect"):
        mv = immune_metrics.get(mkey, {})
        d350_str = f"{mv['day350']:,.1f}" if mv.get("day350") is not None else "N/A (<340d)"
        metric_rows_md.append(
            f"| **{mkey}** | {mv.get('peak', 0.0):,.1f} | {mv.get('end_of_run', 0.0):,.1f} ({d350_str}) | `{unit_map[mkey]}` |"
        )
    allele_str = ", ".join(f"`{k}`: {v}" for k, v in immune_metrics.get("allele_binder_counts", {}).items()) or "N/A"
    innate_out_line = f"\n- Innate immunity figure (`G–J`): `{innate_png}` (editable vector: `{innate_svg}`)" if has_innate_fig else ""

    summary_md_path.write_text(
        f"""# Step 2.9: C-ImmSim Immune Simulation ({cid})

## 1. Scientific Rationale & Method

- **Construct & Simulation Job:** **{cid}** (`{adj_name}`){job_clause_md} evaluated via `{ingestion_mode}` over `{sim_steps}` steps (`350` days; 1 step = 8 h) in a `{sim_volume} µL` simulation volume (`random_seed = {random_seed}`, `ag_inject = {ag_inject}`, `adjuvant_qty = {adjuvant_qty}`).
- **Prime–Boost Schedule:** 3 injections at time steps `{dose_steps}` (Days `0`, `28`, `56`), annotated as vertical dashed markers across Panels `A–F` and `G–J`.
- **Host HLA Panel:** `HLA-A={' / '.join(hla['HLA-A'])}`, `HLA-B={' / '.join(hla['HLA-B'])}`, `HLA-DR={' / '.join(hla['HLA-DR'])}`.
- **Deterministic Extraction:** Numerical Peak and Day-350 time-course values were digitized directly from the embedded C-ImmSim PDF report plots (`Panel F` cytokines standardized to `count/µL`), and per-allele peptide binder counts were parsed from the PDF text pages.

## 2. Key Deterministic Findings

| Immune Compartment / Marker | Peak Value | Day-350 Value | Units |
| :--- | :---: | :---: | :---: |
{chr(10).join(metric_rows_md)}
| **Th1 / Th2 Peak Ratio** | **{immune_metrics.get('th1_th2_ratio', 0.0)}** | — | `TH1_peak / max(TH2_peak, 1)` |
| **Prime-to-Boost Ig Fold** | **{immune_metrics.get('prime_to_boost_ig_fold', 0.0)}×** | — | `Total Ig (boost >= d56 / prime d0–28)` |

- **PDF Per-Allele Binder Counts:** {allele_str} (B-cell epitopes = `{immune_metrics.get('b_cell_epitope_count', 0)}`).

## 3. QC Assessment & Transparency Notes

- **Status:** `{qc_status}` (`qc_status`: `{qc_status}` | `{len(all_ingested_panels)}` panels: `A–F` adaptive/cytokines, `G–J` innate/epithelial).
- **Warnings:**
{warnings_md}
- **Central-Tolerance Caveat:** {CIMMSIM_CENTRAL_TOLERANCE_CAVEAT}
- **Zero-Fabrication Note:** All plotted trajectories and numeric summaries derive strictly from the archived C-ImmSim report (`immune_sim/step2_9_cimmsim_report.pdf`).

### Output Files

- Adaptive & cytokine figure (`A–F`): `{fig_png}` (editable vector: `{fig_svg}`){innate_out_line}
- Immune summary CSV: `{summary_csv}`
- Metrics JSON: `{metrics_path}`
""",
        encoding="utf-8",
    )
    print(f"[Step 2.9 — Phase 2] Completed ({qc_status} | {ingestion_mode}): {len(all_ingested_panels)} panels -> {fig_png}")
    # WARN (e.g. horizon mismatch) completes with exit 0; never PASS-styled.
    return exit_code_for_status(qc_status)


def main() -> int:
    start_time = time.perf_counter()
    parser = argparse.ArgumentParser(description="Step 2.9: C-ImmSim Immune Simulation (2-Phase Interactive Workflow).", epilog=EXIT_CODE_EPILOG)
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument("--construct-id", default=None, help="Optional construct ID override.")
    parser.add_argument("--prepare-simulation", action="store_true", help="Phase 1: Export mature FASTA, parameter sheet, and submission bundle.")
    parser.add_argument("--ingest-results", "--cimmsim-results", dest="cimmsim_results", default=None, help="Phase 2: Path to authentic C-ImmSim results (.zip, .tar.gz, folder, or .pdf).")
    parser.add_argument("--dose-steps", default="1,84,168", help="Injection steps (default: 1,84,168).")
    parser.add_argument("--sim-steps", type=int, default=1050, help="Total simulation steps (default: 1050).")
    parser.add_argument("--allow-short-horizon", action="store_true", help="Allow shorter actual_sim_steps (<90%% of --sim-steps) without downgrading qc_status to WARN.")
    parser.add_argument("--sim-volume", type=int, default=50, help="Simulation volume in uL (default: 50).")
    parser.add_argument("--random-seed", type=int, default=12345, help="Random seed (default: 12345).")
    parser.add_argument("--ag-inject", type=int, default=1000, help="Antigen units to inject (default: 1000).")
    parser.add_argument("--adjuvant-qty", type=int, default=100, help="Adjuvant quantity (default: 100).")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    cid, adj_name, seq = load_mature_construct(run_dir, args.construct_id)
    hla = recommend_host_hla(run_dir)

    if args.cimmsim_results:
        return run_phase2_ingest(
            run_dir, cid, adj_name, Path(args.cimmsim_results), hla,
            args.dose_steps, args.sim_steps, args.sim_volume, args.random_seed, args.ag_inject, args.adjuvant_qty,
            allow_short_horizon=bool(args.allow_short_horizon),
            start_time=start_time,
        )
    return run_phase1_prepare(
        run_dir, cid, adj_name, seq, hla,
        args.dose_steps, args.sim_steps, args.sim_volume, args.random_seed, args.ag_inject, args.adjuvant_qty,
        start_time=start_time,
    )


if __name__ == "__main__":
    sys.exit(main())
