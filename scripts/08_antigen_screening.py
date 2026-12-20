#!/usr/bin/env python3
"""
Stage 2 / Step 2.1c: Parent Ectodomain Antigenicity & Allergenicity Screening
100% Pure-Python, Zero-R, Deterministic Immunoinformatics Engine.

Supports Two Peer-Reviewed Modes (2-Option Hybrid Architecture):
  Option 1 — Automated Local Pipeline (Default):
    - Antigenicity: Kolaskar & Tongaonkar (1990) Antigenic Propensity Scale
      (FEBS Letters 276(1-2):172-174; official IEDB method; default cutoff >= 1.0).
    - Allergenicity (1st Priority): AlgPred 2.0 (Model 1 Random Forest; Sharma et al.,
      Briefings in Bioinformatics 2021, 22(4):bbaa294; default cutoff < 0.3).
    - Allergenicity (Fallback if algpred2 is unavailable):
      FAO/WHO & Codex Alimentarius (2001/2003) sequence-identity protocol against
      live-fetched official UniProtKB Reviewed Allergens (keyword:KW-0020 AND reviewed:true).

  Option 2 — Researcher-Assisted External Web Servers:
    - Run with --export-template to create step2_1c_external_template.csv and display
      official server URLs (VaxiJen v2.0, AllerTOP v2.0, ToxinPred).
    - Run with --external-scores <csv> to deterministically ingest user-supplied
      VaxiJen/AllerTOP/ToxinPred scores with zero fabrication.
"""

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from Bio import SeqIO
from Bio.Align import PairwiseAligner

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from stage2_schema import attach_stage2_telemetry

# Official Kolaskar & Tongaonkar (1990) FEBS Letters 276:172-174 (IEDB Scale)
KT_PROPENSITY: dict[str, float] = {
    "A": 1.064, "C": 1.412, "D": 0.866, "E": 0.851, "F": 1.091,
    "G": 0.874, "H": 1.105, "I": 1.152, "K": 0.930, "L": 1.250,
    "M": 0.826, "N": 0.776, "P": 1.064, "Q": 1.015, "R": 0.873,
    "S": 1.012, "T": 0.909, "V": 1.383, "W": 0.893, "Y": 1.161,
}

UNIPROT_ALLERGEN_STREAM_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?compressed=false&format=fasta&query=(keyword:KW-0020)%20AND%20(reviewed:true)"
)
UNIPROT_TOXIN_STREAM_URL = (
    "https://rest.uniprot.org/uniprotkb/stream"
    "?compressed=false&format=fasta&query=(keyword:KW-0800)%20AND%20(reviewed:true)"
)

EXTERNAL_SERVERS = {
    "VaxiJen v2.0 (Antigenicity, Doytchinova & Flower 2007)": "https://www.ddg-pharmfac.net/vaxijen/VaxiJen/VaxiJen.html",
    "AllerTOP v2.0 (Allergenicity, Dimitrov et al. 2014)": "https://www.ddg-pharmfac.net/AllerTOP/",
    "ToxinPred (Optional Peptide Toxicity, Gupta et al. 2013)": "https://webs.iiitd.edu.in/raghava/toxinpred/",
}


def compute_kolaskar_tongaonkar(seq: str) -> tuple[float, float]:
    """
    Compute Kolaskar & Tongaonkar (1990) mean antigenic propensity and peak 7-mer propensity.
    Returns (mean_propensity, max_7mer_propensity).
    """
    vals = [KT_PROPENSITY[aa] for aa in seq.upper() if aa in KT_PROPENSITY]
    if not vals:
        return 0.0, 0.0
    mean_p = float(np.mean(vals))
    if len(vals) >= 7:
        arr = np.array(vals, dtype=float)
        win7 = np.convolve(arr, np.ones(7) / 7.0, mode="valid")
        peak_7 = float(np.max(win7))
    else:
        peak_7 = mean_p
    return round(mean_p, 4), round(peak_7, 4)


def find_algpred2_exe() -> str | None:
    """Locate algpred2 CLI inside the active Python environment first, then system PATH."""
    py_dir = Path(sys.executable).parent
    for name in ("algpred2.exe", "algpred2"):
        candidate = py_dir / name
        if candidate.exists():
            return str(candidate)
    return shutil.which("algpred2")


def run_algpred2_batch(
    fasta_entries: list[tuple[str, str]], threshold: float
) -> dict[str, tuple[float, str]] | None:
    """
    Run official AlgPred 2.0 (Model 1: Random Forest, pure-Python) as 1st priority.
    Returns {uid: (score, 'Allergen' | 'Non-Allergen')} or None if unavailable.
    """
    exe = find_algpred2_exe()
    if not exe:
        return None

    with tempfile.TemporaryDirectory(prefix="algpred2_") as tmpdir:
        tmp = Path(tmpdir)
        in_fa = tmp / "input.fasta"
        out_csv = tmp / "output.csv"
        with open(in_fa, "w", encoding="utf-8") as f:
            for uid, seq in fasta_entries:
                f.write(f">{uid}\n{seq}\n")

        cmd = [exe, "-i", str(in_fa), "-o", str(out_csv), "-m", "1", "-t", str(threshold)]
        try:
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=300)
            if proc.returncode != 0 or not out_csv.exists():
                print(f"[Step 2.1c] AlgPred 2.0 CLI returned code {proc.returncode}; falling back to FAO/WHO.")
                return None

            res_df = pd.read_csv(out_csv)
            cols_lower = {c.lower().strip(): c for c in res_df.columns}
            id_col = cols_lower.get("subject") or cols_lower.get("id") or res_df.columns[0]
            score_col = cols_lower.get("ml score") or cols_lower.get("hybrid score") or cols_lower.get("score")
            pred_col = cols_lower.get("prediction")

            if not score_col or not pred_col:
                return None

            results: dict[str, tuple[float, str]] = {}
            for _, row in res_df.iterrows():
                sid = str(row[id_col]).strip().lstrip(">").split()[0]
                sc = float(row[score_col])
                pred_raw = str(row[pred_col]).strip().lower()
                verdict = "Allergen" if ("allergen" in pred_raw and "non" not in pred_raw) else "Non-Allergen"
                results[sid] = (round(sc, 4), verdict)
            return results if results else None
        except Exception as exc:
            print(f"[Step 2.1c] AlgPred 2.0 execution error ({exc}); falling back to FAO/WHO.")
            return None


def download_uniprot_fasta(
    url: str, dest_path: Path, label: str, min_bytes: int = 50_000, retries: int = 3
) -> Path:
    """Live-fetch and cache an official UniProtKB Reviewed FASTA dataset."""
    if dest_path.exists() and dest_path.stat().st_size > min_bytes:
        print(f"[Step 2.1c] Using cached {label}: {dest_path}")
        return dest_path

    print(f"[Step 2.1c] Downloading official {label}...")
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=90, stream=True)
            resp.raise_for_status()
            dest_path.parent.mkdir(parents=True, exist_ok=True)
            with open(dest_path, "wb") as f:
                for chunk in resp.iter_content(chunk_size=65536):
                    if chunk:
                        f.write(chunk)
            if dest_path.stat().st_size > min_bytes:
                print(f"[Step 2.1c] Saved {label} ({dest_path.stat().st_size / 1e6:.2f} MB) -> {dest_path}")
                return dest_path
        except requests.RequestException as exc:
            print(f"  [Attempt {attempt + 1}/{retries}] Download failed: {exc}")
            time.sleep(1.5 * (attempt + 1))

    sys.exit(f"ERROR: Could not download official {label}. Check internet connection.")


def download_uniprot_allergens(dest_path: Path, retries: int = 3) -> Path:
    """Live-fetch and cache official UniProtKB Reviewed Allergens (KW-0020) FASTA."""
    return download_uniprot_fasta(
        UNIPROT_ALLERGEN_STREAM_URL, dest_path, "UniProtKB Reviewed Allergens (KW-0020)", retries=retries
    )


def run_fao_who_allergen_screen(
    fasta_entries: list[tuple[str, str]], allergen_fasta: Path
) -> dict[str, dict[str, Any]]:
    """
    Official FAO/WHO & Codex Alimentarius (2001/2003) allergenicity check:
      1. Exact 8-aa contiguous match against any UniProtKB Reviewed Allergen (KW-0020).
      2. >= 35% sequence identity over an 80-aa sliding window (pre-filtered via 5-mer index).
    """
    allergens: list[tuple[str, str]] = []
    k8_index: dict[str, str] = {}
    k5_index: dict[str, set[int]] = {}

    for rec in SeqIO.parse(str(allergen_fasta), "fasta"):
        aid = rec.id.split("|")[1] if "|" in rec.id else rec.id
        aseq = str(rec.seq).upper()
        idx = len(allergens)
        allergens.append((aid, aseq))
        for i in range(0, len(aseq) - 7):
            k8 = aseq[i : i + 8]
            if k8 not in k8_index:
                k8_index[k8] = aid
        for i in range(0, len(aseq) - 4):
            k5 = aseq[i : i + 5]
            k5_index.setdefault(k5, set()).add(idx)

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 1.0
    aligner.mismatch_score = 0.0
    aligner.open_gap_score = -2.0
    aligner.extend_gap_score = -0.5

    results: dict[str, dict[str, Any]] = {}
    for uid, seq in fasta_entries:
        qseq = seq.upper()
        exact_hit = ""
        for i in range(0, len(qseq) - 7):
            k8 = qseq[i : i + 8]
            if k8 in k8_index:
                exact_hit = k8_index[k8]
                break

        max_win80_id = 0.0
        best_win80_hit = ""
        if not exact_hit and len(qseq) >= 20:
            hit_counts: dict[int, int] = {}
            for i in range(0, len(qseq) - 4):
                k5 = qseq[i : i + 5]
                for a_idx in k5_index.get(k5, ()):
                    hit_counts[a_idx] = hit_counts.get(a_idx, 0) + 1

            top_cands = sorted(
                [(c, idx) for idx, c in hit_counts.items() if c >= 2],
                reverse=True,
            )[:15]

            windows = (
                [qseq[i : i + 80] for i in range(0, len(qseq) - 79, 20)]
                if len(qseq) >= 80
                else [qseq]
            )
            if len(qseq) >= 80 and (len(qseq) - 80) % 20 != 0:
                windows.append(qseq[-80:])

            for _, a_idx in top_cands:
                aid, aseq = allergens[a_idx]
                for win in windows:
                    denom = max(80, len(win))
                    score = aligner.score(win, aseq)
                    pct = (score / denom) * 100.0
                    if pct > max_win80_id:
                        max_win80_id = pct
                        best_win80_hit = aid

        is_allergen = bool(exact_hit) or (max_win80_id >= 35.0)
        results[uid] = {
            "allergen_score": round(max_win80_id, 2) if not exact_hit else 100.0,
            "allergen_verdict": "Allergen" if is_allergen else "Non-Allergen",
            "allergen_match_detail": (
                f"Exact 8-mer match: {exact_hit}" if exact_hit
                else (f"80-aa window {max_win80_id:.1f}% id: {best_win80_hit}" if best_win80_hit else "No match")
            ),
        }

    return results


def export_external_template(
    passed_df: pd.DataFrame,
    template_path: Path,
    fasta_path: Path,
    fasta_entries: list[tuple[str, str]] | None = None,
    ready_fasta_path: Path | None = None,
) -> Path:
    """Export a clean CSV return sheet + ready-to-paste FASTA for external screening servers."""
    seg_col = (
        passed_df["segment_id"].fillna("").astype(str).str.strip()
        if "segment_id" in passed_df.columns
        else passed_df["uniprot_id"].astype(str).str.strip()
    )
    pg_col = (
        passed_df["parent_gene"].fillna("").astype(str).str.strip()
        if "parent_gene" in passed_df.columns
        else passed_df["gene"].fillna("").astype(str).str.strip()
    )
    tmpl = pd.DataFrame({
        "candidate_id": seg_col,
        "segment_id": seg_col,
        "parent_gene": pg_col,
        "uniprot_id": passed_df["uniprot_id"].astype(str).str.strip(),
        "gene": passed_df["gene"].fillna("").astype(str).str.strip(),
        "ectodomain_len": passed_df["ectodomain_len"].astype(int),
        "antigenicity_score": "",
        "antigen_verdict": "",
        "allergen_verdict": "",
        "toxin_verdict": "",
        "tools_used": "",
    })
    tmpl.to_csv(template_path, index=False)

    out_fa = ready_fasta_path or fasta_path
    if ready_fasta_path is not None and fasta_entries:
        with open(ready_fasta_path, "w", encoding="utf-8") as f:
            for cid, seq in fasta_entries:
                f.write(f">{cid}\n")
                for i in range(0, len(seq), 80):
                    f.write(seq[i : i + 80] + "\n")

    print("\n[Step 2.1c — External Gold-Standard Server Return Sheet Ready]")
    print(f"  1. Upload this FASTA:   {out_fa}")
    print("  2. Official Cited Servers:")
    for name, url in EXTERNAL_SERVERS.items():
        print(f"     - {name}: {url}")
    print(f"  3. Fill results into:   {template_path}")
    print("     - candidate_id:       pre-filled segment_id key")
    print("     - antigenicity_score: numeric (e.g., 0.5421; threshold >= 0.4)")
    print("     - antigen_verdict:    'Antigen' or 'Non-Antigen'")
    print("     - allergen_verdict:   'Non-Allergen' or 'Allergen'")
    print("     - toxin_verdict:      'Non-Toxin' or 'Toxin'")
    print("     - tools_used:         e.g. 'ANTIGENpro;AlgPred2;ToxinPred2'")
    print(
        f"  4. Re-run Step 2.1c:\n"
        f"     python scripts/08_antigen_screening.py --run-dir {template_path.parent.parent} "
        f"--ingest-screening {template_path}\n"
    )
    return out_fa


def plot_screening_overview(
    df: pd.DataFrame,
    score_col: str,
    score_label: str,
    cutoff: float,
    out_path: Path,
) -> bool:
    """300 DPI 2-panel summary: (A) Ranked Antigenicity Bar Plot, (B) Screening Verdict Breakdown."""
    if df.empty:
        return False

    plot_df = df.dropna(subset=[score_col]).copy()
    if plot_df.empty:
        return False

    plot_df = plot_df.sort_values(score_col, ascending=True).tail(30)
    labels = [
        f"{(r['segment_id'] if 'segment_id' in plot_df.columns and pd.notna(r.get('segment_id')) and str(r.get('segment_id')).strip() else (r['gene'] or r['uniprot_id']))} ({r['allergen_verdict']} | {r['toxicity_verdict']})"
        for _, r in plot_df.iterrows()
    ]
    scores = plot_df[score_col].astype(float).values
    bar_colors = ["#10b981" if st == "PASS" else "#ef4444" for st in plot_df["status"]]

    fig_h = max(4.8, 0.34 * len(labels) + 1.4)
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.6, fig_h), dpi=300, gridspec_kw={"width_ratios": [1.55, 1.0]}
    )

    y_pos = np.arange(len(labels))
    ax1.barh(y_pos, scores, color=bar_colors, edgecolor="#0f172a", height=0.68)
    ax1.axvline(cutoff, color="#2563eb", linestyle="--", linewidth=1.4, label=f"Threshold ({cutoff})")

    xmax = max(float(np.max(scores)) * 1.18, cutoff * 1.25)
    for yp, sc in zip(y_pos, scores):
        ax1.text(sc + xmax * 0.015, yp, f"{sc:.3f}", va="center", ha="left", fontsize=7.8, fontweight="bold")

    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(labels, fontsize=8.3)
    ax1.set_xlim(0, xmax)
    ax1.set_xlabel(score_label, fontsize=9.8, fontweight="bold")
    ax1.set_title("A. Parent Ectodomain Antigenicity Ranking", fontsize=11, fontweight="bold", pad=10)
    ax1.legend(fontsize=8.2, loc="lower right", frameon=True)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    cats = ["PASS\n(Safe\nAntigen)", "FAIL\n(Low\nAntigenicity)", "FAIL\n(Allergen)", "FAIL\n(Toxin)", "FAIL\n(Unverified)"]
    n_pass = int((df["status"] == "PASS").sum())
    n_fail_alg = int(((df["status"] == "FAIL") & (df["allergen_verdict"].astype(str).str.lower() == "allergen")).sum())
    n_fail_tox = int(((df["status"] == "FAIL") & (df["toxicity_verdict"].astype(str).str.lower() == "toxin")).sum())
    n_fail_unv = int(((df["status"] == "FAIL") & (df["antigen_verdict"] == "UNVERIFIED")).sum())
    n_fail_ant = int(((df["status"] == "FAIL") & (df["antigen_verdict"] == "Non-Antigen")).sum())
    counts = [n_pass, n_fail_ant, n_fail_alg, n_fail_tox, n_fail_unv]
    cat_colors = ["#10b981", "#f59e0b", "#ef4444", "#b91c1c", "#94a3b8"]

    bars = ax2.bar(cats, counts, color=cat_colors, edgecolor="#0f172a", width=0.56)
    for bar, cnt in zip(bars, counts):
        ax2.text(
            bar.get_x() + bar.get_width() / 2.0,
            bar.get_height() + max(0.2, max(counts) * 0.03),
            str(cnt), ha="center", va="bottom", fontsize=10, fontweight="bold",
        )
    ax2.set_ylabel("Candidate Ectodomain Count", fontsize=9.8, fontweight="bold")
    ax2.set_title("B. Step 2.1c Screening Verdict Breakdown", fontsize=11, fontweight="bold", pad=10)
    ax2.set_ylim(0, max(counts) * 1.25 + 1)
    ax2.tick_params(axis="x", labelsize=8.2)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return True


def main():
    start_time = time.perf_counter()
    parser = argparse.ArgumentParser(
        description="Step 2.1c: Parent Ectodomain Antigenicity & Allergenicity Screening (External Export-and-Ingest Engine)."
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--safety-csv", default=None, help="Input CSV from Step 2.1b (auto-detected if omitted)")
    parser.add_argument("--safe-fasta", default=None, help="Input FASTA from Step 2.1b (auto-detected if omitted)")
    parser.add_argument("--export-template", action="store_true", help="Export external web-server CSV return sheet + FASTA and exit")
    parser.add_argument(
        "--external-scores",
        "--external-scores-csv",
        "--ingest-screening",
        dest="external_scores",
        default=None,
        help="Path to filled external screening CSV (candidate_id, antigenicity_score, antigen_verdict, allergen_verdict, toxin_verdict, tools_used)",
    )
    parser.add_argument(
        "--local-prescreen-only",
        action="store_true",
        help="Run preliminary non-publication local KT/8-mer heuristic pre-screen (demoted from default).",
    )
    parser.add_argument(
        "--fill-missing-local",
        action="store_true",
        help="When using --external-scores-csv, fill missing rows or blank cells using local deterministic engines.",
    )
    parser.add_argument(
        "--external-warning",
        action="append",
        default=[],
        help="Optional transparent warning (e.g. HTTP/timeout error from an external server) recorded in metrics.json.",
    )
    parser.add_argument("--kt-threshold", type=float, default=1.0, help="Option 1: Kolaskar-Tongaonkar (1990) antigenicity cutoff (default: 1.0)")
    parser.add_argument("--algpred-threshold", type=float, default=0.3, help="Option 1: AlgPred 2.0 RF allergenicity cutoff (default: 0.3)")
    parser.add_argument("--vaxijen-threshold", type=float, default=0.4, help="Option 2: VaxiJen v2.0 antigenicity cutoff (default: 0.4)")
    args = parser.parse_args()

    run_dir = Path(args.run_dir)
    data_dir = run_dir / "data"
    tables_dir = run_dir / "tables"
    figures_dir = run_dir / "figures"
    metrics_dir = run_dir / "metrics"
    for d in (data_dir, tables_dir, figures_dir, metrics_dir):
        d.mkdir(parents=True, exist_ok=True)

    safety_csv = Path(args.safety_csv) if args.safety_csv else (tables_dir / "step2_1b_vital_tissue_safety.csv")
    safe_fasta = Path(args.safe_fasta) if args.safe_fasta else (tables_dir / "step2_1b_safe_ectodomains.fasta")
    if not safety_csv.exists() or not safe_fasta.exists():
        sys.exit(
            f"ERROR: Step 2.1b outputs not found ('{safety_csv}' / '{safe_fasta}'). "
            f"Run Step 2.1b (07_vital_tissue_safety.py) first."
        )

    in_df = pd.read_csv(safety_csv)
    passed_df = in_df[in_df["status"] == "PASS"].copy()
    if passed_df.empty:
        sys.exit("ERROR: 0 safe ectodomains passed Step 2.1b.")

    if args.export_template or (not args.external_scores and not args.local_prescreen_only):
        # Default ARCH-V2-01 mode: Export ready-to-paste FASTA + simple CSV return sheet
        tmpl_path = tables_dir / "step2_1c_external_template.csv"
        ready_fa_path = tables_dir / "step2_1c_for_external_servers.fasta"
        pre_entries: list[tuple[str, str]] = []
        pre_fasta_map: dict[str, str] = {}
        for rec in SeqIO.parse(str(safe_fasta), "fasta"):
            parts = [p.strip() for p in rec.description.split("|")]
            if parts and parts[0]:
                pre_fasta_map[parts[0]] = str(rec.seq)
            if len(parts) >= 2 and parts[1]:
                pre_fasta_map.setdefault(parts[1], str(rec.seq))
        for _, r in passed_df.iterrows():
            sid = str(r.get("segment_id") or r.get("uniprot_id") or "").strip()
            uid = str(r.get("uniprot_id") or "").strip()
            seq = pre_fasta_map.get(sid) or pre_fasta_map.get(uid) or ""
            if sid and seq:
                pre_entries.append((sid, seq))
        export_external_template(passed_df, tmpl_path, safe_fasta, fasta_entries=pre_entries, ready_fasta_path=ready_fa_path)
        await_metrics = {
            "step": "2.1c_antigen_screening",
            "qc_status": "AWAITING_EXTERNAL_SCREENING",
            "screening_mode": "external_export_awaiting_ingest",
            "counts": {
                "input_safe_ectodomains": len(passed_df),
                "screened_antigens_passed": 0,
                "failed_candidates": 0,
            },
            "outputs": {
                "external_template_csv": str(tmpl_path),
                "external_servers_fasta": str(ready_fa_path),
                "tables": [str(tmpl_path)],
                "figures": [],
            },
            "warnings": [
                "AWAITING_EXTERNAL_SCREENING: Exported FASTA + return sheet for external gold-standard servers. "
                "Re-run with --ingest-screening <csv> (or use --local-prescreen-only for preliminary screening)."
            ],
        }
        attach_stage2_telemetry(
            await_metrics,
            start_time,
            fallbacks_used=[],
            step_id="step2_1c",
            run_dir=run_dir,
            summary=f"Awaiting external screening ({len(passed_df)} candidates)",
            status="AWAITING_USER_GATE",
        )
        (metrics_dir / "step2_1c_metrics.json").write_text(json.dumps(await_metrics, indent=2), encoding="utf-8")
        return

    # Resolve FASTA keyed by segment_id first (<GENE>_EC1, <GENE>_EC2, ...) with uniprot_id fallback
    fasta_map: dict[str, tuple[str, str]] = {}
    for rec in SeqIO.parse(str(safe_fasta), "fasta"):
        parts = [p.strip() for p in rec.description.split("|")]
        first_tok = parts[0] if parts else rec.id.strip()
        if first_tok:
            fasta_map[first_tok] = (rec.description, str(rec.seq))
        if len(parts) >= 2 and parts[1]:
            fasta_map.setdefault(parts[1], (rec.description, str(rec.seq)))

    def _row_keys(r: pd.Series) -> tuple[str, str, str, str, str | None]:
        uid = str(r.get("uniprot_id", "")).strip()
        pg = (
            str(r.get("parent_gene", "")).strip()
            if ("parent_gene" in passed_df.columns and pd.notna(r.get("parent_gene")))
            else ""
        )
        gene = str(r.get("gene", "")).strip() if pd.notna(r.get("gene")) else pg
        if not pg:
            pg = gene or uid
        if not gene:
            gene = pg
        seg_id = (
            str(r.get("segment_id", "")).strip()
            if ("segment_id" in passed_df.columns and pd.notna(r.get("segment_id")))
            else ""
        )
        if not seg_id:
            seg_id = uid
        fkey = seg_id if seg_id in fasta_map else (uid if uid in fasta_map else None)
        return seg_id, pg, gene, uid, fkey

    fasta_entries: list[tuple[str, str]] = []
    for _, r in passed_df.iterrows():
        seg_id, _, _, _, fkey = _row_keys(r)
        if fkey is not None:
            fasta_entries.append((seg_id, fasta_map[fkey][1]))

    warnings_list: list[str] = [str(w).strip() for w in (args.external_warning or []) if str(w).strip()]
    rows: list[dict[str, Any]] = []
    passed_fasta_entries: list[tuple[str, str]] = []
    has_glyc_shield = "glyc_shield_flag" in passed_df.columns
    ext_csv_path_str: str | None = None
    ext_verification_summary: dict[str, Any] | None = None
    tools_used_set: set[str] = set()
    fallbacks_used: list[str] = []

    def _run_local_safety_dbs():
        algpred_res_local = run_algpred2_batch(fasta_entries, args.algpred_threshold)
        if algpred_res_local is not None:
            allergen_eng_local = "AlgPred 2.0 Model 1 RF (Sharma et al., Brief Bioinform 2021)"
            fao_res_local = None
        else:
            allergen_eng_local = "FAO/WHO & Codex Alimentarius (2001/2003) vs UniProtKB Reviewed Allergens (KW-0020)"
            allergen_fasta_local = download_uniprot_allergens(data_dir / "uniprot_reviewed_allergens.fasta")
            fao_res_local = run_fao_who_allergen_screen(fasta_entries, allergen_fasta_local)

        toxin_eng_local = "UniProtKB Reviewed Toxins (keyword:KW-0800 AND reviewed:true)"
        toxin_fasta_local = download_uniprot_fasta(
            UNIPROT_TOXIN_STREAM_URL,
            data_dir / "uniprot_reviewed_toxins.fasta",
            "UniProtKB Reviewed Toxins (KW-0800)",
        )
        tox_res_local = run_fao_who_allergen_screen(fasta_entries, toxin_fasta_local)
        return algpred_res_local, fao_res_local, tox_res_local, allergen_eng_local, toxin_eng_local

    def _pick_ext(ext_row: dict[str, Any], keys: tuple[str, ...]) -> str:
        lower_map = {str(k).strip().lower(): v for k, v in ext_row.items()}
        for k in keys:
            v = lower_map.get(k.lower())
            if v is not None and pd.notna(v):
                s = str(v).strip()
                if s and s.lower() not in {"nan", "none", "null", "na", "-"}:
                    return s
        return ""

    if args.external_scores:
        # ── OPTION 2: Researcher-Supplied External Web-Server Scores ──
        ext_path = Path(args.external_scores)
        if not ext_path.exists():
            sys.exit(f"ERROR: External scores CSV not found: {ext_path}")
        ext_csv_path_str = str(ext_path)
        ext_df = pd.read_csv(ext_path)
        ext_lookup_seg: dict[str, dict[str, Any]] = {}
        for key_col in ("candidate_id", "segment_id"):
            if key_col in ext_df.columns:
                ext_df["_seg_k"] = ext_df[key_col].fillna("").astype(str).str.strip().str.upper()
                for k_val, grp in ext_df[ext_df["_seg_k"] != ""].drop_duplicates(subset=["_seg_k"]).set_index("_seg_k").to_dict(orient="index").items():
                    ext_lookup_seg.setdefault(k_val, grp)
        if "uniprot_id" in ext_df.columns:
            ext_df["uniprot_id"] = ext_df["uniprot_id"].astype(str).str.strip().str.upper()
            ext_lookup = ext_df.drop_duplicates(subset=["uniprot_id"]).set_index("uniprot_id").to_dict(orient="index")
        else:
            ext_lookup = {}

        mode_name = "external_web_servers"
        used_ant_methods: set[str] = set()
        used_alg_methods: set[str] = set()
        used_tox_methods: set[str] = set()
        ext_ant_count = 0
        ext_alg_count = 0
        ext_tox_count = 0

        algpred_res = fao_res = tox_raw_res = None
        local_alg_eng = "FAO/WHO & Codex Alimentarius (2001/2003) vs UniProtKB Reviewed Allergens (KW-0020)"
        local_tox_eng = "UniProtKB Reviewed Toxins (keyword:KW-0800 AND reviewed:true)"
        if args.fill_missing_local:
            algpred_res, fao_res, tox_raw_res, local_alg_eng, local_tox_eng = _run_local_safety_dbs()

        active_score_col = "antigenicity_score"
        active_cutoff = args.vaxijen_threshold
        plot_score_label = "External / Hybrid Antigenicity Score"

        for _, r in passed_df.iterrows():
            seg_id, parent_gene, gene, uid, fkey = _row_keys(r)
            seq = fasta_map[fkey][1] if fkey is not None else ""
            kt_mean, kt_peak = compute_kolaskar_tongaonkar(seq)

            ext = ext_lookup_seg.get(seg_id.upper()) or ext_lookup.get(uid.upper())
            v_score = np.nan
            ant_verdict = "UNVERIFIED"
            all_score = np.nan
            all_verdict = "UNVERIFIED"
            all_detail = "External web server"
            tox_score_val = ""
            tox_verdict = "NOT_EVALUATED"
            tox_detail = ""
            ant_from_ext = False

            if ext:
                raw_tools = _pick_ext(ext, ("tools_used",))
                if raw_tools:
                    for t_tok in [t.strip() for t in raw_tools.replace(",", ";").split(";") if t.strip()]:
                        tools_used_set.add(t_tok)
                raw_v = _pick_ext(ext, ("antigenicity_score", "vaxijen_score", "vaxigen_score"))
                raw_av = _pick_ext(ext, ("antigenicity_verdict", "antigen_verdict", "vaxijen_verdict", "vaxigen_verdict"))
                raw_am = _pick_ext(ext, ("antigenicity_method",))
                if raw_v:
                    try:
                        v_score = round(float(raw_v), 4)
                        ant_from_ext = True
                        ext_ant_count += 1
                        used_ant_methods.add(raw_am or "External Antigenicity Server")
                        if raw_av:
                            av_l = raw_av.lower()
                            ant_verdict = "Non-Antigen" if "non" in av_l else ("Antigen" if "antigen" in av_l else ("Antigen" if v_score >= args.vaxijen_threshold else "Non-Antigen"))
                        else:
                            ant_verdict = "Antigen" if v_score >= args.vaxijen_threshold else "Non-Antigen"
                    except ValueError:
                        warnings_list.append(f"{gene or uid}: Invalid external antigenicity_score '{raw_v}'.")

                raw_a = _pick_ext(ext, ("allergen_verdict", "allergenicity_verdict", "allertop_verdict", "allergenicity_status"))
                raw_as = _pick_ext(ext, ("allergen_score", "algpred_score", "allergenicity_score"))
                raw_alm = _pick_ext(ext, ("allergenicity_method",))
                if raw_as:
                    try:
                        all_score = round(float(raw_as), 4)
                    except ValueError:
                        all_score = np.nan
                if raw_a:
                    a_str = raw_a.lower()
                    all_verdict = "Non-Allergen" if "non" in a_str else ("Allergen" if ("allergen" in a_str or "fail" in a_str) else "UNVERIFIED")
                    if all_verdict != "UNVERIFIED":
                        ext_alg_count += 1
                        used_alg_methods.add(raw_alm or "External Allergenicity Server")
                        all_detail = f"{raw_alm or 'External server'}" + (f" (score={all_score})" if not pd.isna(all_score) else "")
                elif not pd.isna(all_score):
                    all_verdict = "Allergen" if float(all_score) >= args.algpred_threshold else "Non-Allergen"
                    ext_alg_count += 1
                    used_alg_methods.add(raw_alm or "AlgPred 2.0 (External)")
                    all_detail = f"{raw_alm or 'AlgPred 2.0'} (score={all_score}, cutoff<{args.algpred_threshold})"

                raw_t = _pick_ext(ext, ("toxicity_verdict", "toxin_verdict", "toxicity_status"))
                raw_ts = _pick_ext(ext, ("toxicity_score", "toxinpred_score"))
                raw_tm = _pick_ext(ext, ("toxicity_method",))
                if raw_ts:
                    tox_score_val = raw_ts
                if raw_t:
                    t_str = raw_t.lower()
                    tox_verdict = "Non-Toxin" if "non" in t_str else ("Toxin" if ("tox" in t_str or "fail" in t_str) else "UNVERIFIED")
                    if tox_verdict != "UNVERIFIED":
                        ext_tox_count += 1
                        used_tox_methods.add(raw_tm or "External Toxicity Server")
                        tox_detail = f"{raw_tm or 'External server'}" + (f" (score={raw_ts})" if raw_ts else "")

            # Deterministic local fallback for missing rows or timed-out metrics when --fill-missing-local is set
            if args.fill_missing_local:
                if ant_verdict == "UNVERIFIED":
                    v_score = kt_mean
                    ant_verdict = "Antigen" if kt_mean >= args.kt_threshold else "Non-Antigen"
                    used_ant_methods.add("Kolaskar & Tongaonkar (1990) [Local Fallback]")
                if all_verdict == "UNVERIFIED":
                    if algpred_res is not None and (seg_id in algpred_res or uid in algpred_res):
                        all_score, all_verdict = algpred_res.get(seg_id) or algpred_res[uid]
                        all_detail = f"AlgPred 2.0 RF local fallback score={all_score} (cutoff<{args.algpred_threshold})"
                    elif fao_res is not None and (seg_id in fao_res or uid in fao_res):
                        fao_hit = fao_res.get(seg_id) or fao_res[uid]
                        all_score = fao_hit["allergen_score"]
                        all_verdict = fao_hit["allergen_verdict"]
                        all_detail = f"{fao_hit['allergen_match_detail']} [Local Fallback]"
                    used_alg_methods.add(local_alg_eng)
                if tox_verdict in {"NOT_EVALUATED", "UNVERIFIED"}:
                    if tox_raw_res is not None and (seg_id in tox_raw_res or uid in tox_raw_res):
                        tox_hit = tox_raw_res.get(seg_id) or tox_raw_res[uid]
                        tox_verdict = "Toxin" if tox_hit["allergen_verdict"] == "Allergen" else "Non-Toxin"
                        tox_detail = f"{tox_hit['allergen_match_detail']} [Local Fallback]"
                    used_tox_methods.add(local_tox_eng)
            elif not ext:
                warnings_list.append(f"{gene or uid}: Missing from external scores CSV ({ext_path.name}).")

            reasons = []
            ant_cutoff_used = args.vaxijen_threshold if ant_from_ext else args.kt_threshold
            if ant_verdict != "Antigen":
                reasons.append(f"Antigenicity={ant_verdict} (score={v_score}, cutoff>={ant_cutoff_used})")
            if all_verdict != "Non-Allergen":
                reasons.append(f"Allergenicity={all_verdict}")
            if tox_verdict == "Toxin":
                reasons.append("Toxicity=Toxin")

            status = "PASS" if not reasons else "FAIL"
            row_dict = {
                "segment_id": seg_id,
                "parent_gene": parent_gene,
                "uniprot_id": uid,
                "gene": gene,
                "ensembl_gene_id": str(r.get("ensembl_gene_id", "")),
                "ectodomain_len": int(r.get("ectodomain_len", len(seq))),
                "safety_tier": str(r.get("safety_tier", "")) if pd.notna(r.get("safety_tier")) else "",
                "max_vital_ntpm": float(r["max_vital_ntpm"]) if pd.notna(r.get("max_vital_ntpm")) else np.nan,
                "tier2_max_ntpm": float(r["tier2_max_ntpm"]) if pd.notna(r.get("tier2_max_ntpm")) else np.nan,
                "priority_score": float(r["priority_score"]) if pd.notna(r.get("priority_score")) else np.nan,
                "screening_mode": mode_name,
                "antigenicity_score": v_score,
                "antigen_verdict": ant_verdict,
                "kt1990_reference_score": kt_mean,
                "kt1990_peak_7mer": kt_peak,
                "allergen_score": all_score,
                "allergen_verdict": all_verdict,
                "allergen_detail": all_detail,
                "toxicity_score": tox_score_val,
                "toxicity_verdict": tox_verdict,
                "toxicity_detail": tox_detail,
                "status": status,
                "reason": "Passed external/hybrid antigenicity, allergenicity & toxicity screening" if status == "PASS" else "; ".join(reasons),
            }
            if has_glyc_shield:
                row_dict["glyc_shield_flag"] = r.get("glyc_shield_flag")
            rows.append(row_dict)

            if status == "PASS" and fkey is not None:
                orig_hdr, orig_seq = fasta_map[fkey]
                hdr_base = orig_hdr if orig_hdr.startswith(seg_id) else f"{seg_id}|{orig_hdr}"
                if "parent_gene=" not in hdr_base:
                    hdr_base = f"{hdr_base}|parent_gene={parent_gene}"
                new_hdr = f"{hdr_base}|ext_ant={v_score}|allergen={all_verdict}|toxin={tox_verdict}"
                passed_fasta_entries.append((new_hdr, orig_seq))

        antigen_engine = " + ".join(sorted(used_ant_methods)) if used_ant_methods else "External Antigenicity Server"
        allergen_engine = " + ".join(sorted(used_alg_methods)) if used_alg_methods else "External Allergenicity Server"
        toxicity_engine = " + ".join(sorted(used_tox_methods)) if used_tox_methods else "External Toxicity Server"
        ext_verification_summary = {
            "external_scores_csv": ext_csv_path_str,
            "rows_in_external_csv": len(ext_lookup_seg) or len(ext_lookup),
            "external_antigenicity_applied": ext_ant_count,
            "external_allergenicity_applied": ext_alg_count,
            "external_toxicity_applied": ext_tox_count,
            "fill_missing_local": bool(args.fill_missing_local),
            "tools_used": sorted(tools_used_set),
        }

    else:
        # ── Explicit --local-prescreen-only (demoted preliminary heuristic) ──
        mode_name = "local_prescreen_only"
        warnings_list.append(
            "Preliminary non-publication local pre-screen (--local-prescreen-only): "
            "confirm final candidates with external gold-standard servers via --ingest-screening."
        )
        fallbacks_used.append("local_prescreen_only")
        antigen_engine = "Kolaskar & Tongaonkar (1990) FEBS Lett 276:172-174 (IEDB Scale)"
        active_score_col = "antigenicity_score"
        active_cutoff = args.kt_threshold
        plot_score_label = "Kolaskar-Tongaonkar (1990) Mean Antigenic Propensity"

        algpred_res, fao_res, tox_raw_res, allergen_engine, toxicity_engine = _run_local_safety_dbs()

        for _, r in passed_df.iterrows():
            seg_id, parent_gene, gene, uid, fkey = _row_keys(r)
            seq = fasta_map[fkey][1] if fkey is not None else ""
            kt_mean, kt_peak = compute_kolaskar_tongaonkar(seq)
            ant_verdict = "Antigen" if kt_mean >= args.kt_threshold else "Non-Antigen"

            if algpred_res is not None and (seg_id in algpred_res or uid in algpred_res):
                all_score, all_verdict = algpred_res.get(seg_id) or algpred_res[uid]
                all_detail = f"AlgPred 2.0 RF score={all_score} (cutoff<{args.algpred_threshold})"
            elif fao_res is not None and (seg_id in fao_res or uid in fao_res):
                fao_hit = fao_res.get(seg_id) or fao_res[uid]
                all_score = fao_hit["allergen_score"]
                all_verdict = fao_hit["allergen_verdict"]
                all_detail = fao_hit["allergen_match_detail"]
            else:
                all_score = np.nan
                all_verdict = "UNVERIFIED"
                all_detail = "Allergenicity unverified"
                warnings_list.append(f"{seg_id} ({gene or uid}): Allergenicity unverified.")

            if seg_id in tox_raw_res or uid in tox_raw_res:
                tox_hit = tox_raw_res.get(seg_id) or tox_raw_res[uid]
                tox_verdict = "Toxin" if tox_hit["allergen_verdict"] == "Allergen" else "Non-Toxin"
                tox_detail = tox_hit["allergen_match_detail"]
            else:
                tox_verdict = "UNVERIFIED"
                tox_detail = "Toxicity unverified"
                warnings_list.append(f"{seg_id} ({gene or uid}): Toxicity unverified.")

            reasons = []
            if ant_verdict != "Antigen":
                reasons.append(f"Kolaskar-Tongaonkar propensity {kt_mean} < {args.kt_threshold}")
            if all_verdict != "Non-Allergen":
                reasons.append(f"Allergenicity={all_verdict} ({all_detail})")
            if tox_verdict != "Non-Toxin":
                reasons.append(f"Toxicity={tox_verdict} ({tox_detail})")

            status = "PASS" if not reasons else "FAIL"
            row_dict = {
                "segment_id": seg_id,
                "parent_gene": parent_gene,
                "uniprot_id": uid,
                "gene": gene,
                "ensembl_gene_id": str(r.get("ensembl_gene_id", "")),
                "ectodomain_len": int(r.get("ectodomain_len", len(seq))),
                "safety_tier": str(r.get("safety_tier", "")) if pd.notna(r.get("safety_tier")) else "",
                "max_vital_ntpm": float(r["max_vital_ntpm"]) if pd.notna(r.get("max_vital_ntpm")) else np.nan,
                "tier2_max_ntpm": float(r["tier2_max_ntpm"]) if pd.notna(r.get("tier2_max_ntpm")) else np.nan,
                "priority_score": float(r["priority_score"]) if pd.notna(r.get("priority_score")) else np.nan,
                "screening_mode": mode_name,
                "antigenicity_score": kt_mean,
                "antigen_verdict": ant_verdict,
                "kt1990_peak_7mer": kt_peak,
                "allergen_score": all_score,
                "allergen_verdict": all_verdict,
                "allergen_detail": all_detail,
                "toxicity_verdict": tox_verdict,
                "toxicity_detail": tox_detail,
                "status": status,
                "reason": (
                    f"Passed local screening (KT={kt_mean}, {all_verdict}, {tox_verdict})"
                    if status == "PASS"
                    else "; ".join(reasons)
                ),
            }
            if has_glyc_shield:
                row_dict["glyc_shield_flag"] = r.get("glyc_shield_flag")
            rows.append(row_dict)

            if status == "PASS" and fkey is not None:
                orig_hdr, orig_seq = fasta_map[fkey]
                hdr_base = orig_hdr if orig_hdr.startswith(seg_id) else f"{seg_id}|{orig_hdr}"
                if "parent_gene=" not in hdr_base:
                    hdr_base = f"{hdr_base}|parent_gene={parent_gene}"
                new_hdr = f"{hdr_base}|kt1990={kt_mean}|allergen={all_verdict}|toxin={tox_verdict}"
                passed_fasta_entries.append((new_hdr, orig_seq))

    # Export CSV & Screened Antigens FASTA (sort by status, Stage 1 priority_score, ectodomain_len; never by KT mean)
    out_df = pd.DataFrame(rows)
    if not out_df.empty:
        out_df["_neg_prio"] = -pd.to_numeric(out_df["priority_score"], errors="coerce").fillna(-1e9)
        out_df = out_df.sort_values(
            ["status", "_neg_prio", "ectodomain_len"], ascending=[False, True, False]
        ).drop(columns=["_neg_prio"])
    csv_path = tables_dir / "step2_1c_antigen_screening.csv"
    out_df.to_csv(csv_path, index=False)

    fasta_out = tables_dir / "step2_1c_screened_antigens.fasta"
    with open(fasta_out, "w", encoding="utf-8") as f:
        for hdr, seq in passed_fasta_entries:
            f.write(f">{hdr}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")

    # Generate 300 DPI Figure & Update captions.json
    fig_list: list[str] = []
    captions_path = figures_dir / "captions.json"
    captions = {}
    if captions_path.exists():
        try:
            captions = json.loads(captions_path.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    fig_path = figures_dir / "step2_1c_antigen_screening_overview.png"
    if plot_screening_overview(out_df, active_score_col, plot_score_label, active_cutoff, fig_path):
        fig_list.append(str(fig_path))
        captions[fig_path.name] = (
            f"Step 2.1c Parent Ectodomain Antigenicity, Allergenicity & Toxicity Screening ({mode_name}). "
            f"(A) Ranked antigenicity scores using {antigen_engine} (cutoff={active_cutoff}); "
            f"(B) Screening verdict breakdown using {allergen_engine} and {toxicity_engine}."
        )
    captions_path.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    # Export Deterministic step2_1c_metrics.json
    n_passed = len(passed_fasta_entries)
    qc_status = "PASS" if n_passed >= 1 else "WARN"
    if n_passed == 0:
        warnings_list.append("0 ectodomains passed Step 2.1c antigenicity & allergenicity screening.")

    params_dict: dict[str, Any] = {
        "kt_threshold": args.kt_threshold,
        "algpred_threshold": args.algpred_threshold,
        "vaxijen_threshold": args.vaxijen_threshold,
    }
    if args.external_scores:
        params_dict["external_scores_csv"] = str(args.external_scores)

    tables_list = [str(csv_path)]
    if ext_csv_path_str:
        tables_list.append(ext_csv_path_str)

    metrics = {
        "step": "2.1c_antigen_screening",
        "qc_status": qc_status,
        "authenticity_note": "Deterministically computed by 08_antigen_screening.py. Do not manually edit.",
        "screening_mode": mode_name,
        "engines_and_citations": {
            "antigenicity": antigen_engine,
            "allergenicity": allergen_engine,
            "toxicity": toxicity_engine,
        },
        "parameters": params_dict,
        "counts": {
            "input_safe_ectodomains": len(out_df),
            "screened_antigens_passed": n_passed,
            "failed_candidates": len(out_df) - n_passed,
        },
        "allergen_breakdown": out_df["allergen_verdict"].value_counts().to_dict() if not out_df.empty else {},
        "antigen_breakdown": out_df["antigen_verdict"].value_counts().to_dict() if not out_df.empty else {},
        "toxicity_breakdown": out_df["toxicity_verdict"].value_counts().to_dict() if not out_df.empty else {},
        "outputs": {
            "antigen_screening_csv": str(csv_path),
            "screened_antigens_fasta": str(fasta_out),
            "tables": tables_list,
            "figures": fig_list,
        },
        "warnings": warnings_list,
    }
    if ext_verification_summary is not None:
        metrics["external_server_verification"] = ext_verification_summary
        metrics["tools_used"] = sorted(tools_used_set)
    else:
        metrics["tools_used"] = ["Kolaskar-Tongaonkar (local pre-screen)", allergen_engine, toxicity_engine]

    metrics_path = metrics_dir / "step2_1c_metrics.json"
    attach_stage2_telemetry(
        metrics,
        start_time,
        fallbacks_used=fallbacks_used,
        step_id="step2_1c",
        run_dir=run_dir,
        summary=f"{n_passed}/{len(out_df)} antigens passed ({mode_name})",
    )
    metrics_path.write_text(json.dumps(metrics, indent=2), encoding="utf-8")

    print(f"[Step 2.1c] COMPLETE ({qc_status} | {mode_name}): {n_passed}/{len(out_df)} ectodomains passed antigenicity & allergenicity screening.")
    print(f"  - Table:   {csv_path}")
    print(f"  - FASTA:   {fasta_out}")
    print(f"  - Metrics: {metrics_path}")
    print(f"[NEXT] Refresh Stage 2 Dashboard: python scripts/stage2_report_builder.py --run-dir {run_dir}")


if __name__ == "__main__":
    main()