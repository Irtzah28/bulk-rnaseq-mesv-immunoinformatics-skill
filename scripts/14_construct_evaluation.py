#!/usr/bin/env python3
"""
Step 2.4: MESV Construct Safety, Antigenicity & Physicochemical Evaluation (2-Option Hybrid).

Evaluates assembled candidate MESV constructs from Step 2.3 (`step2_3_mesv_constructs.fasta`)
in a strict two-gate hierarchy:
  - Gate 1 (Hard Biological Gate — Safety & Immunogenicity):
      * Allergenicity: Codex Alimentarius / EFSA screening (exact 8-mer match OR >=35% identity
        across an 80-aa window) against live-cached UniProtKB Reviewed Allergens (`KW-0020`).
      * Toxicity: Exact 8-mer screening against live-cached UniProtKB Reviewed Toxins (`KW-0800`).
      * Antigenicity: Kolaskar & Tongaonkar (1990) antigenic propensity (`>= 1.0` default).
  - Gate 2 (Developability & Stability — ExPASy ProtParam Standard):
      * Molecular Weight (kDa), Theoretical pI, Charged Residues, Extinction Coefficient,
        Instability Index (`< 40.0` = Stable), Aliphatic Index (Ikai, 1980),
        GRAVY (`< 0.0` = Hydrophilic/Soluble), and N-end rule Estimated Half-Life.

Supports two execution modes:
  - Option 1 (Automated Local — Default): Runs deterministic local engines for Gate 1 + Gate 2.
  - Option 2 (Researcher-Assisted External Web Servers):
      * `--export-template` exports `tables/step2_4_external_template.csv` and prints the
        authoritative external-server guidance (stage2_schema.EXTERNAL_SERVER_GUIDANCE):
        VaxiJen v2.0 tumour >=0.4 manual-browser only (Cloudflare), ANTIGENpro
        (SCRATCH/email) probability >=0.5 alternative, AllerCatPro 2.0 batch,
        ToxinPred2 hybrid <=0.6, Protein-Sol PopAvrSol 0.45.
      * `--external-scores <csv>` ingests researcher-supplied scores deterministically (optionally
        filling blank cells locally with `--fill-missing-local`).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

try:
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
except Exception as exc:  # pragma: no cover
    ProteinAnalysis = None  # type: ignore[assignment]
    BIOPYTHON_IMPORT_ERR = exc
else:
    BIOPYTHON_IMPORT_ERR = None

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import (
    STAGE2_FILES,
    attach_stage2_telemetry,
    derive_gate_status,
    external_guidance_lines,
    resolve_antigenicity_threshold,
    resolve_toxin_threshold,
    sequence_sha256,
    validate_exact_id_set,
    write_stage2_failure_metrics,
)
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG, exit_code_for_status


UNIPROT_STREAM_URL = "https://rest.uniprot.org/uniprotkb/stream"
ALLERGEN_QUERY = "(keyword:KW-0020) AND (reviewed:true)"
TOXIN_QUERY = "(keyword:KW-0800) AND (reviewed:true)"

# Kolaskar & Tongaonkar (1990) FEBS Lett. 276:172-174 antigenic propensity scale
KT_SCALE: Dict[str, float] = {
    "A": 1.064, "C": 1.412, "D": 0.866, "E": 0.851, "F": 1.091,
    "G": 0.874, "H": 1.105, "I": 1.152, "K": 0.930, "L": 1.250,
    "M": 0.826, "N": 0.776, "P": 1.064, "Q": 1.015, "R": 0.873,
    "S": 1.012, "T": 0.909, "V": 1.383, "W": 0.893, "Y": 1.161,
}

# ExPASy ProtParam N-end rule estimated half-life lookup: (Mammalian, Yeast, E. coli)
HALF_LIFE_TABLE: Dict[str, Tuple[str, str, str]] = {
    "A": ("4.4 hours", ">20 hours", ">10 hours"),
    "R": ("1 hour", "2 min", "2 min"),
    "N": ("1.4 hours", "3 min", ">10 hours"),
    "D": ("1.1 hours", "3 min", ">10 hours"),
    "C": ("1.2 hours", ">20 hours", ">10 hours"),
    "Q": ("0.8 hours", "10 min", ">10 hours"),
    "E": ("1 hour", "30 min", ">10 hours"),
    "G": ("30 hours", ">20 hours", ">10 hours"),
    "H": ("3.5 hours", "10 min", ">10 hours"),
    "I": ("20 hours", "30 min", ">10 hours"),
    "L": ("5.5 hours", "3 min", "2 min"),
    "K": ("1.3 hours", "3 min", "2 min"),
    "M": ("30 hours", ">20 hours", ">10 hours"),
    "F": ("1.1 hours", "3 min", "2 min"),
    "P": (">20 hours", ">20 hours", "?"),
    "S": ("1.9 hours", ">20 hours", ">10 hours"),
    "T": ("7.2 hours", ">20 hours", ">10 hours"),
    "W": ("2.8 hours", "3 min", "2 min"),
    "Y": ("2.8 hours", "10 min", "2 min"),
    "V": ("100 hours", ">20 hours", ">10 hours"),
}


@dataclass
class ConstructInput:
    construct_id: str
    adjuvant_name: str
    adjuvant_uniprot_id: str
    sequence: str


def _safe_float(val: Any) -> Optional[float]:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in {"na", "nan", "none", "null", "-"}:
        return None
    try:
        v = float(s)
        return None if math.isnan(v) or math.isinf(v) else v
    except ValueError:
        return None


def load_constructs(fasta_path: Path, arch_csv: Optional[Path]) -> List[ConstructInput]:
    if not fasta_path.exists():
        raise FileNotFoundError(
            f"Step 2.3 constructs FASTA not found: {fasta_path}. Run scripts/13_construct_assembly.py first."
        )

    arch_meta: Dict[str, Tuple[str, str]] = {}
    if arch_csv and arch_csv.exists():
        with arch_csv.open("r", newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                cid = str(row.get("construct_id") or "").strip()
                if cid:
                    arch_meta[cid] = (
                        str(row.get("adjuvant_name") or "Unknown").strip(),
                        str(row.get("adjuvant_uniprot_id") or "N/A").strip(),
                    )

    constructs: List[ConstructInput] = []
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
        adj_name, adj_acc = arch_meta.get(cid, ("Unknown", "N/A"))
        if adj_name == "Unknown":
            for tok in parts[1:]:
                if tok.startswith("adjuvant="):
                    adj_name = tok.split("=", 1)[1].strip()
                elif tok.startswith("uniprot="):
                    adj_acc = tok.split("=", 1)[1].strip()
        constructs.append(ConstructInput(cid, adj_name, adj_acc, seq))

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

    if not constructs:
        raise RuntimeError(f"Zero construct sequences parsed from {fasta_path}.")
    seen_ids = [c.construct_id for c in constructs]
    dup_ids = sorted({cid for cid in seen_ids if seen_ids.count(cid) > 1})
    if dup_ids:
        raise ValueError(
            f"Duplicate construct ID(s) in {fasta_path}: {dup_ids}. "
            "Construct identity must be unique for screening ingest."
        )
    return constructs


def _download_uniprot_fasta_gz(query: str, dest_path: Path, timeout: int = 180, retries: int = 3) -> Path:
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    params = urllib.parse.urlencode({"query": query, "format": "fasta", "compressed": "true"})
    url = f"{UNIPROT_STREAM_URL}?{params}"
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "mesv-bio-skill/2.4"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw_bytes = resp.read()
                if resp.status == 200 and len(raw_bytes) > 64:
                    # Verify valid gzip stream before saving
                    with gzip.GzipFile(fileobj=__import__("io").BytesIO(raw_bytes)) as gz:
                        preview = gz.read(200).decode("utf-8", errors="replace")
                    if ">" not in preview:
                        raise RuntimeError(f"Downloaded UniProt stream does not appear to be FASTA: {preview[:120]}")
                    dest_path.write_bytes(raw_bytes)
                    return dest_path
                raise RuntimeError(f"Unexpected HTTP {resp.status} or empty stream from UniProtKB.")
        except Exception as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(f"Failed to download UniProtKB database ({query}) after {retries} attempts: {last_err}")


def _resolve_db_cache(data_dir: Path, candidates: Sequence[str], query: str, refresh: bool, timeout: int) -> Path:
    if not refresh:
        for name in candidates:
            p = data_dir / name
            if p.exists() and p.stat().st_size > 100:
                return p
    target = data_dir / candidates[0]
    print(f"[Step 2.4] Downloading UniProtKB reference database -> {target.name} ...", flush=True)
    return _download_uniprot_fasta_gz(query, target, timeout=timeout)


def _read_fasta_gz_records(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    cur_acc = ""
    cur_seq: List[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_acc and cur_seq:
                    records.append((cur_acc, "".join(cur_seq).upper()))
                parts = s[1:].split("|")
                cur_acc = parts[1].strip() if len(parts) >= 2 else s[1:].split()[0].strip()
                cur_seq = []
            else:
                cur_seq.append(s)
        if cur_acc and cur_seq:
            records.append((cur_acc, "".join(cur_seq).upper()))
    return records


def _build_kmer_index(records: Sequence[Tuple[str, str]], k: int) -> Dict[str, str]:
    index: Dict[str, str] = {}
    for acc, seq in records:
        if len(seq) < k:
            continue
        for i in range(len(seq) - k + 1):
            kmer = seq[i : i + k]
            if kmer not in index:
                index[kmer] = acc
    return index


def _scan_kmer_match(seq: str, kmer_index: Dict[str, str], k: int) -> Tuple[Optional[str], Optional[str]]:
    if len(seq) < k:
        return None, None
    for i in range(len(seq) - k + 1):
        kmer = seq[i : i + k]
        hit = kmer_index.get(kmer)
        if hit:
            return hit, kmer
    return None, None


def _scan_codex_80aa_window(
    seq: str,
    allergen_records: Sequence[Tuple[str, str]],
    identity_cutoff: float = 0.35,
    window: int = 80,
) -> Tuple[Optional[str], float]:
    """
    Fast Codex Alimentarius / FAO-WHO 80-aa sliding window check (>=35% ungapped identity)
    accelerated by a 4-mer seed prefilter so it runs in milliseconds per construct.
    """
    if len(seq) < window:
        return None, 0.0

    # Pre-index 4-mers of the construct for rapid candidate filtering
    q_4mers: Dict[str, List[int]] = {}
    for i in range(len(seq) - 3):
        q_4mers.setdefault(seq[i : i + 4], []).append(i)

    best_acc: Optional[str] = None
    best_id = 0.0

    for acc, ref_seq in allergen_records:
        r_len = len(ref_seq)
        if r_len < window:
            continue

        # Find candidate diagonal offsets (q_pos - r_pos) with at least two 4-mer hits
        diag_hits: Dict[int, int] = {}
        for j in range(0, r_len - 3, 2):
            positions = q_4mers.get(ref_seq[j : j + 4])
            if positions:
                for qi in positions:
                    d = qi - j
                    diag_hits[d] = diag_hits.get(d, 0) + 1

        for diag, hit_count in diag_hits.items():
            if hit_count < 2:
                continue
            q_start = max(0, diag)
            r_start = max(0, -diag)
            overlap_len = min(len(seq) - q_start, r_len - r_start)
            if overlap_len < window:
                continue
            matches = [1 if seq[q_start + t] == ref_seq[r_start + t] else 0 for t in range(overlap_len)]
            cur_sum = sum(matches[:window])
            max_sum = cur_sum
            for t in range(window, overlap_len):
                cur_sum += matches[t] - matches[t - window]
                if cur_sum > max_sum:
                    max_sum = cur_sum
            ident = max_sum / float(window)
            if ident > best_id:
                best_id = ident
                best_acc = acc
                if best_id >= identity_cutoff:
                    return best_acc, round(best_id * 100.0, 2)

    return (best_acc if best_id >= identity_cutoff else None), round(best_id * 100.0, 2)


def compute_kt_antigenicity(seq: str) -> float:
    vals = [KT_SCALE.get(aa, 1.0) for aa in seq]
    return round(sum(vals) / max(1, len(vals)), 4)


def compute_cys_profile(seq: str, adjuvant_name: str, adjuvant_uniprot_id: str) -> Tuple[int, int, str]:
    """
    Compute total_cys_count and estimated_unpaired_cys (excluding hBD-3's 3 canonical
    disulfide pairs = 6 Cys), flagging >4 as WARN and >8 as HIGH_AGGREGATION_RISK.
    """
    total_cys = seq.upper().count("C")
    is_hbd3 = ("hbd-3" in adjuvant_name.lower()) or ("hbd3" in adjuvant_name.lower()) or (adjuvant_uniprot_id.strip().upper() == "P81534")
    paired_cys = 6 if (is_hbd3 and total_cys >= 6) else 0
    unpaired_cys = max(0, total_cys - paired_cys)
    if unpaired_cys > 8:
        flag = "HIGH_AGGREGATION_RISK"
    elif unpaired_cys > 4:
        flag = "WARN"
    else:
        flag = "OK"
    return total_cys, unpaired_cys, flag


def load_bcell_block_sequences(components_csv: Path) -> Dict[str, str]:
    """Extract concatenated Linear-B-cell epitope sequences per construct_id."""
    if not components_csv.exists():
        return {}
    by_cid: Dict[str, List[str]] = {}
    with components_csv.open("r", newline="", encoding="utf-8-sig") as fh:
        for row in csv.DictReader(fh):
            cid = str(row.get("construct_id") or "").strip()
            ctype = str(row.get("component_type") or "").strip().lower()
            seq = str(row.get("sequence") or "").strip().upper()
            if cid and seq and ("b-cell" in ctype or "bcell" in ctype or ctype == "linear-b-cell"):
                by_cid.setdefault(cid, []).append(seq)
    return {cid: "".join(seqs) for cid, seqs in by_cid.items() if seqs}


def load_junction_hits_by_construct(
    metrics_23_path: Path,
    junction_csv_path: Path,
) -> Dict[str, Dict[str, int]]:
    """Load unresolved junction allergen/toxin/human-self-match hit counts per construct_id."""
    out: Dict[str, Dict[str, int]] = {}
    if metrics_23_path.exists():
        try:
            m23 = json.loads(metrics_23_path.read_text(encoding="utf-8"))
            j_sum = m23.get("junction_audit_summary") or {}
            for cid, js in j_sum.items():
                alg = int(js.get("junction_allergen_hits", 0))
                tox = int(js.get("junction_toxin_hits", 0))
                hum = int(js.get("junction_human_mimicry_hits", 0))
                out[cid] = {
                    "allergen_hits": alg,
                    "toxin_hits": tox,
                    "human_mimicry_hits": hum,
                    "total_hits": alg + tox + hum,
                }
            if out:
                return out
        except Exception:
            pass
    if junction_csv_path.exists():
        with junction_csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                cid = str(row.get("construct_id") or "").strip()
                if not cid:
                    continue
                d = out.setdefault(cid, {"allergen_hits": 0, "toxin_hits": 0, "human_mimicry_hits": 0, "total_hits": 0})
                if str(row.get("allergen_hit") or "NONE").strip().upper() != "NONE":
                    d["allergen_hits"] += 1
                if str(row.get("toxin_hit") or "NONE").strip().upper() != "NONE":
                    d["toxin_hits"] += 1
                if str(row.get("human_mimicry_hit") or "NONE").strip().upper() != "NONE":
                    d["human_mimicry_hits"] += 1
                d["total_hits"] = d["allergen_hits"] + d["toxin_hits"] + d["human_mimicry_hits"]
    return out


def compute_protparam(seq: str) -> Dict[str, Any]:
    if ProteinAnalysis is None:
        raise ImportError(
            f"Biopython is required for ProtParam physicochemical profiling: {BIOPYTHON_IMPORT_ERR}"
        )
    pa = ProteinAnalysis(seq)
    length = len(seq)
    mw_da = float(pa.molecular_weight())
    mw_kda = round(mw_da / 1000.0, 2)
    pi = round(float(pa.isoelectric_point()), 2)
    instability = round(float(pa.instability_index()), 2)
    gravy = round(float(pa.gravy()), 4)
    ext_red, ext_ox = pa.molar_extinction_coefficient()

    counts = pa.count_amino_acids()
    # Ikai (1980) Aliphatic Index: X(Ala) + 2.9*X(Val) + 3.9*(X(Ile) + X(Leu))
    x_ala = 100.0 * counts.get("A", 0) / length
    x_val = 100.0 * counts.get("V", 0) / length
    x_ile = 100.0 * counts.get("I", 0) / length
    x_leu = 100.0 * counts.get("L", 0) / length
    aliphatic = round(x_ala + 2.9 * x_val + 3.9 * (x_ile + x_leu), 2)

    neg_charged = counts.get("D", 0) + counts.get("E", 0)
    pos_charged = counts.get("R", 0) + counts.get("K", 0)
    # BIO-V2-21: Compute N-end rule half-life on M + seq if seq does not start with M
    eff_nterm = "M" if not seq.startswith("M") else seq[0]
    hl_mam, hl_yeast, hl_ecoli = HALF_LIFE_TABLE.get(eff_nterm, ("Unknown", "Unknown", "Unknown"))

    return {
        "length_aa": length,
        "molecular_weight_kda": mw_kda,
        "theoretical_pi": pi,
        "neg_charged_residues": neg_charged,
        "pos_charged_residues": pos_charged,
        "extinction_coeff_reduced": int(ext_red),
        "extinction_coeff_oxidized": int(ext_ox),
        "instability_index": instability,
        "aliphatic_index": aliphatic,
        "gravy": gravy,
        "half_life_mammalian": hl_mam,
        "half_life_yeast": hl_yeast,
        "half_life_ecoli": hl_ecoli,
        "half_life_assumed_initiator_m": not seq.startswith("M"),
    }


def predict_recombinant_solubility(seq: str, pp: Dict[str, Any], total_cys: Optional[int] = None) -> Tuple[float, str]:
    """
    Local heuristic recombinant solubility proxy (`local_solubility_proxy`) in [0.0, 1.0]
    from net charge density, charged residue fraction, GRAVY hydropathy, turn-forming residue
    fraction (N/G/P/S), aromaticity (F/W/Y), with BIO-V2-23 penalties for high-Cys (total_cys >= 8)
    and strongly cationic (pI > 8.5) constructs. Threshold: >= 0.45 -> SOLUBLE, < 0.45 -> LOW_SOLUBILITY.
    """
    n = max(1, len(seq))
    neg = int(pp.get("neg_charged_residues", 0))
    pos = int(pp.get("pos_charged_residues", 0))
    gravy = float(pp.get("gravy", 0.0))
    pi_val = float(pp.get("theoretical_pi", 7.0))
    cys_cnt = int(total_cys) if total_cys is not None else seq.upper().count("C")

    abs_net_charge = abs(pos - neg) / float(n)
    charged_frac = (pos + neg) / float(n)
    turn_frac = sum(seq.count(a) for a in "NGPS") / float(n)
    arom_frac = sum(seq.count(a) for a in "FWY") / float(n)

    raw_score = (
        0.50
        + 1.20 * abs_net_charge
        + 0.60 * charged_frac
        - 0.45 * gravy
        - 0.55 * max(0.0, arom_frac - 0.10)
        - 0.35 * max(0.0, turn_frac - 0.28)
    )
    # BIO-V2-23: Penalize high-Cys (disulfide scrambling/aggregation) and strongly cationic pI > 8.5
    if cys_cnt >= 8:
        raw_score -= 0.12
    if pi_val > 8.5:
        raw_score -= 0.08

    score = round(max(0.0, min(1.0, raw_score)), 4)
    sol_class = "SOLUBLE" if score >= 0.45 else "LOW_SOLUBILITY"
    return score, sol_class


def export_external_server_fasta(fasta_out: Path, constructs: Sequence[ConstructInput]) -> None:
    fasta_out.parent.mkdir(parents=True, exist_ok=True)
    with fasta_out.open("w", encoding="utf-8") as fh:
        for c in constructs:
            header = f">{c.construct_id}|adjuvant={c.adjuvant_name}|uniprot={c.adjuvant_uniprot_id}|len={len(c.sequence)}aa"
            wrapped = "\n".join(c.sequence[i : i + 80] for i in range(0, len(c.sequence), 80))
            fh.write(f"{header}\n{wrapped}\n")


def export_external_template(template_path: Path, constructs: Sequence[ConstructInput]) -> None:
    fieldnames = [
        "candidate_id",
        "sequence_len",
        "sequence_sha256",
        "antigenicity_score",
        "antigen_verdict",
        "antigenicity_method",
        "allergen_score",
        "allergen_verdict",
        "allergenicity_method",
        "toxin_score",
        "toxin_verdict",
        "toxicity_method",
        "protein_sol_score",
        "tools_used",
    ]
    template_path.parent.mkdir(parents=True, exist_ok=True)
    with template_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for c in constructs:
            writer.writerow(
                {
                    "candidate_id": c.construct_id,
                    "sequence_len": len(c.sequence),
                    "sequence_sha256": sequence_sha256(c.sequence),
                    "antigenicity_score": "",
                    "antigen_verdict": "",
                    "antigenicity_method": "",
                    "allergen_score": "",
                    "allergen_verdict": "",
                    "allergenicity_method": "",
                    "toxin_score": "",
                    "toxin_verdict": "",
                    "toxicity_method": "",
                    "protein_sol_score": "",
                    # Not prefilled: provenance must record tools actually run.
                    "tools_used": "",
                }
            )


def load_external_scores(csv_path: Path) -> Dict[str, Dict[str, str]]:
    if not csv_path.exists():
        raise FileNotFoundError(f"External scores CSV not found: {csv_path}")
    out: Dict[str, Dict[str, str]] = {}
    errors: List[str] = []
    with csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        for lineno, row in enumerate(csv.DictReader(fh), start=2):
            cid = str(row.get("candidate_id") or row.get("construct_id") or row.get("id") or "").strip()
            if not cid:
                errors.append(f"line {lineno}: blank candidate_id")
                continue
            if cid in out:
                errors.append(f"duplicate external row for construct '{cid}'")
                continue
            out[cid] = {k.strip(): str(v or "").strip() for k, v in row.items() if k}
    if errors:
        raise ValueError(
            "External screening ingest validation failed (fail-closed):\n  - "
            + "\n  - ".join(errors)
        )
    return out


def _ext_gate14(ext: Dict[str, str], gate: str, *, vaxijen_threshold: float, algpred_threshold: float):
    specs = {
        "allergenicity": (("allergen_score", "allergenicity_score", "algpred_score"),
                          ("allergen_verdict", "allergenicity_status", "allergenicity_verdict"),
                          algpred_threshold, "lt"),
        "toxicity": (("toxin_score", "toxicity_score", "toxinpred_score"),
                     ("toxin_verdict", "toxicity_status", "toxicity_verdict"),
                     resolve_toxin_threshold(
                         f"{ext.get('toxicity_method', '')} {ext.get('tools_used', '')}"),
                     "lt"),
        "antigenicity": (("antigenicity_score", "vaxijen_score"),
                         ("antigen_verdict", "antigenicity_status", "antigenicity_verdict"),
                         # ANTIGENpro probability >=0.5 vs VaxiJen tumour
                         # >=0.4: named method decides, never mix scales.
                         resolve_antigenicity_threshold(
                             ext.get("antigenicity_method", ""),
                             ext.get("tools_used", ""),
                             vaxijen_threshold=vaxijen_threshold),
                         "ge"),
    }
    score_keys, verdict_keys, thr, direction = specs[gate]
    def _pick(keys):
        lower = {k.strip().lower(): v for k, v in ext.items()}
        for k in keys:
            v = str(lower.get(k.lower(), "")).strip()
            if v and v.lower() not in {"nan", "none", "null", "na", "-"}:
                return v
        return ""
    status, score, err = derive_gate_status(
        gate, score_raw=_pick(score_keys), verdict_raw=_pick(verdict_keys),
        threshold=thr, score_passes_when=direction,
    )
    if err:
        raise ValueError(err)
    return status, score


def validate_external_constructs(
    constructs: Sequence[ConstructInput],
    external_map: Dict[str, Dict[str, str]],
    *,
    fill_missing_local: bool,
    vaxijen_threshold: float,
    algpred_threshold: float,
) -> None:
    """Fail-closed external ingest validation (B-02), before DB downloads.

    Exact construct-ID set, sequence length/SHA-256 identity when the
    template columns are present, per-gate verdict/score consistency, and
    required evidence (allergen/toxin/antigenicity + Protein-Sol) unless
    --fill-missing-local explicitly fills locally.
    """
    errors: List[str] = []
    errors += validate_exact_id_set(
        [c.construct_id for c in constructs], list(external_map),
        label="external construct screening CSV",
        allow_missing=fill_missing_local,
    )
    hash_present = any("sequence_sha256" in row for row in external_map.values())
    for c in constructs:
        ext = external_map.get(c.construct_id)
        if ext is None:
            continue
        if hash_present:
            got = str(ext.get("sequence_sha256", "")).strip().lower()
            if got != sequence_sha256(c.sequence):
                errors.append(
                    f"{c.construct_id}: sequence_sha256 mismatch (scores do "
                    "not belong to the exported construct sequence)"
                )
        got_len = str(ext.get("sequence_len", "")).strip()
        if got_len:
            try:
                if int(float(got_len)) != len(c.sequence):
                    errors.append(
                        f"{c.construct_id}: sequence_len {got_len} != {len(c.sequence)}"
                    )
            except ValueError:
                errors.append(f"{c.construct_id}: non-numeric sequence_len '{got_len}'")
        for gate in ("allergenicity", "toxicity", "antigenicity"):
            try:
                status, _score = _ext_gate14(
                    ext, gate,
                    vaxijen_threshold=vaxijen_threshold,
                    algpred_threshold=algpred_threshold,
                )
            except ValueError as exc:
                errors.append(f"{c.construct_id}: {exc}")
                continue
            if status is None and not fill_missing_local:
                errors.append(
                    f"{c.construct_id}: missing {gate} evidence (blank score "
                    "and verdict); supply external results or use --fill-missing-local"
                )
        sol_raw = str(ext.get("protein_sol_score", "")).strip()
        if not sol_raw or sol_raw.lower() in {"nan", "none", "null", "na", "-"}:
            if not fill_missing_local:
                errors.append(
                    f"{c.construct_id}: missing protein_sol_score in strict "
                    "external mode (local proxy requires --fill-missing-local)"
                )
        else:
            sol = _safe_float(sol_raw)
            if sol is None or not (0.0 <= sol <= 1.0):
                errors.append(
                    f"{c.construct_id}: protein_sol_score '{sol_raw}' is not a "
                    "finite scaled solubility in [0, 1]"
                )
    if errors:
        raise ValueError(
            "External screening ingest validation failed (fail-closed, no "
            "outputs written):\n  - " + "\n  - ".join(errors)
        )


def compute_composite_score(row: Dict[str, Any], max_instability: float) -> float:
    """
    Transparent developability & immunogenicity ranking score in [0, 1] for comparing
    constructs (higher is better):
      - 25% Stability margin (Instability Index < 40)
      - 20% Hydrophilicity (negative GRAVY)
      - 20% Recombinant Solubility (Protein-Sol or local_solubility_proxy)
      - 15% Unpaired Cysteine safety (0-4 optimal, >4 WARN, >8 HIGH_AGGREGATION_RISK)
      - 10% Junction cleanliness (0 unresolved junction hits)
      - 10% B-cell Antigenicity score
    Applies BIO-V2-22 -0.10 penalty when total_cys >= 8 or estimated_unpaired_cys >= 4.
    """
    inst = float(row["instability_index"])
    gravy = float(row["gravy"])
    sol = float(row.get("solubility_score", row.get("local_solubility_proxy", 0.5)))
    antig = float(row["antigenicity_score"])
    total_cys = int(row.get("total_cys_count", 0))
    unpaired_cys = int(row.get("estimated_unpaired_cys", 0))
    j_hits = int(row.get("junction_total_hits", 0))

    # Stability: 1.0 at <=20, 0.5 at 40, 0.0 at >=60
    s_stab = max(0.0, min(1.0, (60.0 - inst) / 40.0))
    # Hydrophilicity: 1.0 at <= -0.5, 0.5 at 0.0, 0.0 at >= +0.5
    s_grav = max(0.0, min(1.0, (0.5 - gravy) / 1.0))
    # Solubility
    s_sol = max(0.0, min(1.0, sol))
    # Unpaired Cys: 1.0 at <=4, 0.5 at 5-8, 0.0 at >8
    s_cys = 1.0 if unpaired_cys <= 4 else (0.5 if unpaired_cys <= 8 else 0.0)
    # Junction hits: 1.0 if 0 hits, else 0.0
    s_junc = 1.0 if j_hits == 0 else max(0.0, 1.0 - 0.25 * j_hits)

    # Antigenicity: Kolaskar-Tongaonkar (~0.9-1.3) vs VaxiJen (~0.3-1.2)
    # vs ANTIGENpro probability (0-1); the latter two normalize on /1.0.
    if any(k in str(row.get("antigenicity_method", "")).lower()
           for k in ("vaxijen", "vaxigen", "antigenpro")):
        s_anti = max(0.0, min(1.0, antig / 1.0))
    else:
        s_anti = max(0.0, min(1.0, (antig - 0.85) / 0.35))

    score = 0.25 * s_stab + 0.20 * s_grav + 0.20 * s_sol + 0.15 * s_cys + 0.10 * s_junc + 0.10 * s_anti
    if inst >= max_instability:
        score *= 0.85
    if unpaired_cys > 8:
        score *= 0.80
    # BIO-V2-22: Explicit -0.10 developability penalty for high-Cys / unpaired-Cys risk
    if total_cys >= 8 or unpaired_cys >= 4:
        score = max(0.0, score - 0.10)
    return round(score, 4)


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def write_eligible_fasta(path: Path, rows: Sequence[Dict[str, Any]], seq_map: Dict[str, str]) -> int:
    # Fail closed (B-02): only overall PASS constructs are eligible for
    # downstream structure/docking. CONDITIONAL constructs must never be
    # silently promoted into the eligible FASTA when nothing passes.
    eligible = [r for r in rows if r["overall_status"] == "PASS"]

    with path.open("w", encoding="utf-8") as fh:
        for r in eligible:
            cid = r["construct_id"]
            seq = seq_map[cid]
            header = (
                f">{cid}|rank={r['construct_rank']}|status={r['overall_status']}"
                f"|adjuvant={r['adjuvant_name']}|len={r['length_aa']}aa"
                f"|MW={r['molecular_weight_kda']}kDa|pI={r['theoretical_pi']}"
                f"|II={r['instability_index']}|AI={r['aliphatic_index']}|GRAVY={r['gravy']}"
                f"|antigenicity={r['antigenicity_score']}"
            )
            wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
            fh.write(f"{header}\n{wrapped}\n")
    return len(eligible)


def generate_evaluation_figure(
    fig_path: Path,
    rows: Sequence[Dict[str, Any]],
    max_instability: float,
    max_gravy: float,
    antig_threshold: float,
) -> None:
    if plt is None or not rows:
        return

    labels = [f"{r['construct_id']}\n({r['adjuvant_name']})" for r in rows]
    x = list(range(len(labels)))
    status_colors = {
        "PASS": "#0f766e",
        "CONDITIONAL": "#d97706",
        "FAIL": "#dc2626",
    }
    bar_colors = [status_colors.get(r["overall_status"], "#475569") for r in rows]

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 8.2), dpi=160)

    # Panel A: Instability Index (< 40 stable)
    ii_vals = [float(r["instability_index"]) for r in rows]
    axes[0, 0].bar(x, ii_vals, color=bar_colors, width=0.52, edgecolor="#ffffff")
    axes[0, 0].axhline(max_instability, color="#dc2626", linestyle="--", linewidth=1.3, label=f"Stability Cutoff (< {max_instability})")
    for i, v in enumerate(ii_vals):
        axes[0, 0].text(i, v + max(1.2, max(ii_vals) * 0.03), f"{v:.2f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[0, 0].set_ylim(0, max(max(ii_vals) * 1.22, max_instability * 1.25))
    axes[0, 0].set_xticks(x)
    axes[0, 0].set_xticklabels(labels, fontsize=8.5)
    axes[0, 0].set_ylabel("Instability Index")
    axes[0, 0].set_title("A. Protein Stability (Instability Index; Lower is Better)")
    axes[0, 0].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="upper right")
    axes[0, 0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: GRAVY (< 0 hydrophilic / soluble)
    gravy_vals = [float(r["gravy"]) for r in rows]
    axes[0, 1].bar(x, gravy_vals, color=bar_colors, width=0.52, edgecolor="#ffffff")
    axes[0, 1].axhline(max_gravy, color="#0f766e", linestyle="--", linewidth=1.3, label=f"Hydrophilic Cutoff (< {max_gravy})")
    g_min = min(min(gravy_vals), -0.15)
    g_max = max(max(gravy_vals), 0.15)
    g_span = max(0.25, g_max - g_min)
    axes[0, 1].set_ylim(g_min - 0.22 * g_span, g_max + 0.22 * g_span)
    for i, v in enumerate(gravy_vals):
        va = "bottom" if v >= 0 else "top"
        offset = 0.04 * g_span if v >= 0 else -0.04 * g_span
        sol_sc = rows[i].get("solubility_score", "")
        lbl = f"{v:+.3f}\n(Sol={sol_sc:.2f})" if sol_sc != "" else f"{v:+.3f}"
        axes[0, 1].text(i, v + offset, lbl, ha="center", va=va, fontsize=7.8, fontweight="bold")
    axes[0, 1].set_xticks(x)
    axes[0, 1].set_xticklabels(labels, fontsize=8.5)
    axes[0, 1].set_ylabel("GRAVY Score")
    axes[0, 1].set_title("B. Hydrophilicity & Predicted Solubility (GRAVY / Sol)")
    axes[0, 1].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="upper right")
    axes[0, 1].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel C: Aliphatic Index (Thermostability)
    ai_vals = [float(r["aliphatic_index"]) for r in rows]
    axes[1, 0].bar(x, ai_vals, color="#1d4ed8", width=0.52, alpha=0.88, edgecolor="#ffffff")
    axes[1, 0].axhline(65.0, color="#64748b", linestyle=":", linewidth=1.2, label="Thermostability Ref (65.0)")
    for i, v in enumerate(ai_vals):
        axes[1, 0].text(i, v + max(1.5, max(ai_vals) * 0.025), f"{v:.1f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[1, 0].set_ylim(0, max(max(ai_vals) * 1.22, 85.0))
    axes[1, 0].set_xticks(x)
    axes[1, 0].set_xticklabels(labels, fontsize=8.5)
    axes[1, 0].set_ylabel("Aliphatic Index")
    axes[1, 0].set_title("C. Thermostability (Aliphatic Index; Higher is Better)")
    axes[1, 0].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="upper right")
    axes[1, 0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel D: Whole-Construct Antigenicity Score
    an_vals = [float(r["antigenicity_score"]) for r in rows]
    axes[1, 1].bar(x, an_vals, color=bar_colors, width=0.52, edgecolor="#ffffff")
    axes[1, 1].axhline(antig_threshold, color="#0f766e", linestyle="--", linewidth=1.3, label=f"Antigenicity Cutoff (>= {antig_threshold})")
    for i, v in enumerate(an_vals):
        axes[1, 1].text(i, v + max(0.02, max(an_vals) * 0.025), f"{v:.4f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    axes[1, 1].set_ylim(0, max(max(an_vals) * 1.25, antig_threshold * 1.30))
    axes[1, 1].set_xticks(x)
    axes[1, 1].set_xticklabels(labels, fontsize=8.5)
    axes[1, 1].set_ylabel("Antigenicity Score")
    axes[1, 1].set_title("D. B-Cell Block Antigenicity (Gate 1)")
    axes[1, 1].legend(frameon=True, facecolor="white", edgecolor="#e2e8f0", fontsize=8.0, loc="upper right")
    axes[1, 1].grid(axis="y", linestyle="--", alpha=0.35)

    fig.suptitle("Step 2.4: MESV Candidate Construct Safety, Antigenicity & Physicochemical Comparison", fontsize=12.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)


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

    c = metrics_payload["counts"]
    p = metrics_payload["parameters"]
    top = metrics_payload.get("top_ranked_construct") or {}
    captions[fig_filename] = (
        f"Step 2.4 MESV Construct Safety, Antigenicity & Physicochemical Evaluation ({p['evaluation_mode']}). "
        f"Evaluated {c['total_constructs_evaluated']} candidate construct(s): {c['gate1_passed_count']} passed Gate 1 "
        f"(Non-Allergen, Non-Toxin, Antigenic) and {c['fully_passed_count']} passed both Gate 1 and Gate 2 "
        f"(Instability Index < {p['max_instability']}, GRAVY < {p['max_gravy']}). "
        f"Top-ranked candidate: {top.get('construct_id', 'N/A')} ({top.get('adjuvant_name', 'N/A')}, "
        f"Status={top.get('overall_status', 'N/A')}, II={top.get('instability_index', 'N/A')}, "
        f"GRAVY={top.get('gravy', 'N/A')}, AI={top.get('aliphatic_index', 'N/A')}). "
        f"Bar colors denote overall status (teal=PASS, amber=CONDITIONAL, red=FAIL)."
    )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
    rows: Sequence[Dict[str, Any]],
) -> None:
    c = metrics_payload["counts"]
    p = metrics_payload["parameters"]
    top = metrics_payload.get("top_ranked_construct") or {}

    table_lines = [
        "| Rank | Construct ID | Adjuvant | Len (aa) | MW (kDa) | pI | Instability Index | Aliphatic Index | GRAVY | Solubility | Antigenicity | Allergen / Toxin | Gate 1 | Gate 2 | Overall Status |",
        "| :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |",
    ]
    for r in rows:
        table_lines.append(
            f"| **{r['construct_rank']}** | **{r['construct_id']}** | {r['adjuvant_name']} | {r['length_aa']} | "
            f"{r['molecular_weight_kda']} | {r['theoretical_pi']} | {r['instability_index']} | "
            f"{r['aliphatic_index']} | {r['gravy']} | {r['solubility_score']} ({r['solubility_class']}) | {r['antigenicity_score']} | "
            f"{r['allergenicity_status']} / {r['toxicity_status']} | `{r['gate1_safety_antigenicity']}` | "
            f"`{r['gate2_physicochemical']}` | **`{r['overall_status']}`** |"
        )
    eval_table_md = "\n".join(table_lines)

    md_text = f"""# Step 2.4: MESV Construct Safety, Antigenicity & Physicochemical Evaluation

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`).
- **Evaluation Mode:** `{p['evaluation_mode']}`.
- **Gate Hierarchy:** **Gate 1 (Hard Safety & Antigenicity):** Allergenicity (`{p['allergen_method']}`) + Toxicity (`{p['toxicity_method']}`) + Antigenicity (`{p['antigenicity_method']}`, cutoff `>= {p['antigenicity_threshold']}`) $\\rightarrow$ **Gate 2 (Physicochemical Developability):** `ProtParam` Instability Index (`< {p['max_instability']}`) & GRAVY (`< {p['max_gravy']}`) + Recombinant Solubility (`>= 0.45` = `SOLUBLE`).
- **Construct Funnel:** **{c['total_constructs_evaluated']}** evaluated $\\rightarrow$ **{c['gate1_passed_count']}** passed Gate 1 (Safety + Antigenicity) $\\rightarrow$ **{c['fully_passed_count']}** passed Gate 1 & Gate 2 (`PASS`), **{c['conditional_count']}** `CONDITIONAL`, **{c['failed_count']}** `FAIL`.
- **Top-Ranked Candidate:** **{top.get('construct_id', 'N/A')}** (`{top.get('adjuvant_name', 'N/A')}`) — Status: **`{top.get('overall_status', 'N/A')}`**, MW: `{top.get('molecular_weight_kda', 'N/A')} kDa`, pI: `{top.get('theoretical_pi', 'N/A')}`, Instability Index: `{top.get('instability_index', 'N/A')}`, Aliphatic Index: `{top.get('aliphatic_index', 'N/A')}`, GRAVY: `{top.get('gravy', 'N/A')}`, Solubility: `{top.get('solubility_score', 'N/A')}` (`{top.get('solubility_class', 'N/A')}`), Antigenicity: `{top.get('antigenicity_score', 'N/A')}`.

## Side-by-Side Candidate Construct Evaluation

{eval_table_md}

## Output Files (Handoff to Step 2.5 — 3D Structure & Ramachandran Validation)

- Complete construct evaluation CSV: `tables/step2_4_construct_evaluation.csv`
- Step 2.5 eligible constructs FASTA: `sequences/step2_4_eligible_constructs.fasta` (`{c['exported_for_step2_5']}` construct(s))
- Comparative 4-panel figure: `figures/step2_4_construct_evaluation.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.4: MESV Construct Safety, Antigenicity & Physicochemical Evaluation.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--run-dir", required=True, help="Active run directory (e.g. results/GSE52778_run).")
    parser.add_argument(
        "--constructs-fasta",
        default=None,
        help="Optional override path to step2_3_mesv_constructs.fasta.",
    )
    parser.add_argument(
        "--arch-csv",
        default=None,
        help="Optional override path to step2_3_construct_architecture.csv.",
    )
    parser.add_argument(
        "--export-template",
        action="store_true",
        help="Export external server FASTA & CSV template and print official server URLs (now also the default when no --external-scores/--local-prescreen-only is passed).",
    )
    parser.add_argument(
        "--external-scores",
        "--external-scores-csv",
        "--ingest-screening",
        dest="external_scores",
        default=None,
        help="Path to researcher-filled external screening CSV (VaxiJen tumour >=0.4 manual-only or ANTIGENpro >=0.5, AllerCatPro, ToxinPred2 hybrid <=0.6, Protein-Sol PopAvrSol 0.45).",
    )
    parser.add_argument(
        "--local-prescreen-only",
        action="store_true",
        help="Run preliminary non-publication local allergen/toxin/Kolaskar-Tongaonkar pre-screen instead of waiting for external server scores.",
    )
    parser.add_argument(
        "--external-warning",
        action="append",
        default=[],
        help="Optional transparent warning (e.g. HTTP/timeout error from an external server) recorded in step2_4_metrics.json.",
    )
    parser.add_argument(
        "--fill-missing-local",
        action="store_true",
        help="When using --external-scores, fill any blank cells with deterministic local calculations.",
    )
    parser.add_argument(
        "--kt-threshold",
        type=float,
        default=1.0,
        help="Kolaskar & Tongaonkar (1990) local antigenicity threshold (default: 1.0).",
    )
    parser.add_argument(
        "--vaxijen-threshold",
        type=float,
        default=0.4,
        help="VaxiJen v2.0 tumour external antigenicity threshold (default: 0.4; ANTIGENpro rows named in antigenicity_method use probability >= 0.5 instead).",
    )
    parser.add_argument(
        "--algpred-threshold",
        type=float,
        default=0.3,
        help="AlgPred 2.0 external allergenicity score cutoff when ingesting external scores (default: 0.3).",
    )
    parser.add_argument(
        "--allergen-kmer",
        type=int,
        default=8,
        help="Exact contiguous k-mer match length for Codex Alimentarius / EFSA allergenicity (default: 8).",
    )
    parser.add_argument(
        "--toxin-kmer",
        type=int,
        default=8,
        help="Exact contiguous k-mer match length for UniProt reviewed toxin screening (default: 8).",
    )
    parser.add_argument(
        "--max-instability",
        type=float,
        default=40.0,
        help="ProtParam Instability Index cutoff for stable protein classification (default: 40.0).",
    )
    parser.add_argument(
        "--max-gravy",
        type=float,
        default=0.0,
        help="ProtParam GRAVY cutoff for hydrophilic/soluble classification (default: 0.0).",
    )
    parser.add_argument(
        "--refresh-databases",
        action="store_true",
        help="Force re-download of UniProtKB Reviewed Allergen and Toxin reference caches.",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=180,
        help="HTTP timeout in seconds for UniProtKB reference database downloads (default: 180).",
    )
    return parser.parse_args()


def main() -> int:
    start_time = time.perf_counter()
    args = parse_args()
    run_dir = Path(args.run_dir)
    data_dir = run_dir / "data"
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"

    for d in (data_dir, tables_dir, seqs_dir, metrics_dir, figs_dir):
        d.mkdir(parents=True, exist_ok=True)

    fasta_path = Path(args.constructs_fasta) if args.constructs_fasta else (seqs_dir / "step2_3_mesv_constructs.fasta")
    arch_csv = Path(args.arch_csv) if args.arch_csv else (tables_dir / "step2_3_construct_architecture.csv")

    constructs = load_constructs(fasta_path, arch_csv)
    seq_map = {c.construct_id: c.sequence for c in constructs}
    bcell_seq_map = load_bcell_block_sequences(tables_dir / "step2_3_construct_components.csv")
    junction_hits_map = load_junction_hits_by_construct(
        metrics_dir / "step2_3_metrics.json",
        tables_dir / "step2_3_junction_audit.csv",
    )

    use_external = bool(args.external_scores)
    local_prescreen_only = bool(args.local_prescreen_only)
    export_only_gate = bool(args.export_template) or (not use_external and not local_prescreen_only)

    if export_only_gate:
        # ARCH-V2-01 & BIO-V2-23: Always run deterministic local ProtParam, Unpaired Cys, and junction mimicry,
        # then export FASTA + template for external web servers and pause at AWAITING_EXTERNAL_SCREENING.
        ext_fasta = seqs_dir / "step2_4_for_external_servers.fasta"
        tpl_path = tables_dir / "step2_4_external_template.csv"
        metrics_path = metrics_dir / "step2_4_metrics.json"
        export_external_server_fasta(ext_fasta, constructs)
        export_external_template(tpl_path, constructs)

        prelim_rows: List[Dict[str, Any]] = []
        gate_warnings: List[str] = [str(w).strip() for w in (args.external_warning or []) if str(w).strip()]
        for c in constructs:
            pp = compute_protparam(c.sequence)
            total_cys, unpaired_cys, cys_flag = compute_cys_profile(c.sequence, c.adjuvant_name, c.adjuvant_uniprot_id)
            proxy_score, proxy_class = predict_recombinant_solubility(c.sequence, pp, total_cys=total_cys)
            j_info = junction_hits_map.get(c.construct_id, {"allergen_hits": 0, "toxin_hits": 0, "human_mimicry_hits": 0, "total_hits": 0})
            if unpaired_cys >= 3:
                gate_warnings.append(
                    f"{c.construct_id} ({c.adjuvant_name}): {unpaired_cys} estimated unpaired Cys (total Cys={total_cys}, flag={cys_flag})."
                )
            if total_cys >= 8 and float(pp["theoretical_pi"]) > 8.5:
                gate_warnings.append(
                    f"{c.construct_id} ({c.adjuvant_name}): High-Cys cationic construct (total_cys={total_cys}, pI={pp['theoretical_pi']}); "
                    f"E. coli soluble expression caution — consider oxidizing strain (SHuffle/Origami), mRNA/mammalian delivery, "
                    f"or non-anchor Cys->Ser/Ala mutagenesis."
                )
            prelim_rows.append(
                {
                    "construct_id": c.construct_id,
                    "adjuvant_name": c.adjuvant_name,
                    "length_aa": pp["length_aa"],
                    "molecular_weight_kda": pp["molecular_weight_kda"],
                    "theoretical_pi": pp["theoretical_pi"],
                    "instability_index": pp["instability_index"],
                    "aliphatic_index": pp["aliphatic_index"],
                    "gravy": pp["gravy"],
                    "half_life_mammalian": pp["half_life_mammalian"],
                    "total_cys_count": total_cys,
                    "estimated_unpaired_cys": unpaired_cys,
                    "cys_aggregation_flag": cys_flag,
                    "local_solubility_proxy": proxy_score,
                    "local_solubility_proxy_class": proxy_class,
                    "junction_self_match_hits": j_info["human_mimicry_hits"],
                    "junction_total_hits": j_info["total_hits"],
                }
            )

        gate_metrics: Dict[str, Any] = {
            "step": "2.4_construct_evaluation",
            "step_name": "MESV Construct Safety, Antigenicity & Physicochemical Evaluation",
            "status": "AWAITING_EXTERNAL_SCREENING",
            "qc_status": "AWAITING_EXTERNAL_SCREENING",
            "input_constructs_fasta": str(fasta_path),
            "parameters": {
                "evaluation_mode": "External Server Export-and-Ingest (Awaiting External Screening)",
                "max_instability": args.max_instability,
                "max_gravy": args.max_gravy,
                "vaxijen_threshold": args.vaxijen_threshold,
            },
            "counts": {
                "total_constructs_evaluated": len(prelim_rows),
            },
            "local_physicochemical_summary": prelim_rows,
            "outputs": {
                "external_servers_fasta": str(ext_fasta),
                "external_template_csv": str(tpl_path),
            },
            "warnings": gate_warnings,
        }
        attach_stage2_telemetry(
            gate_metrics,
            start_time=start_time,
            step_id="step2_4",
            run_dir=run_dir,
            status="AWAITING_USER_GATE",
            summary="Awaiting external antigenicity (VaxiJen manual / ANTIGENpro) / AllerCatPro / ToxinPred2 / Protein-Sol screening",
            input_files=[fasta_path],
        )
        metrics_path.write_text(json.dumps(gate_metrics, indent=2), encoding="utf-8")

        print(f"[Step 2.4] Exported FASTA for external servers -> {ext_fasta}")
        print(f"[Step 2.4] Exported external screening template -> {tpl_path}")
        print("[Step 2.4] External servers & options (authoritative; see SKILL.md):")
        for _line in external_guidance_lines("step2_4"):
            print(f"  * {_line}")
        print(f"[Step 2.4] Resume after filling CSV: python scripts/14_construct_evaluation.py --run-dir {run_dir} --ingest-screening {tpl_path}")
        print("[Step 2.4] AWAITING_EXTERNAL_SCREENING: export complete; "
              "researcher action required (exit 3, not success).")
        return EXIT_AWAITING

    external_map: Dict[str, Dict[str, str]] = {}
    if use_external:
        external_map = load_external_scores(Path(args.external_scores))
        validate_external_constructs(
            constructs,
            external_map,
            fill_missing_local=args.fill_missing_local,
            vaxijen_threshold=args.vaxijen_threshold,
            algpred_threshold=args.algpred_threshold,
        )

    need_local_dbs = local_prescreen_only or args.fill_missing_local
    allergen_records: List[Tuple[str, str]] = []
    allergen_kmer_idx: Dict[str, str] = {}
    toxin_kmer_idx: Dict[str, str] = {}

    if need_local_dbs:
        allergen_db = _resolve_db_cache(
            data_dir,
            ["uniprot_reviewed_allergens.fasta.gz", "uniprot_allergens_kw0020.fasta.gz"],
            ALLERGEN_QUERY,
            args.refresh_databases,
            args.timeout,
        )
        toxin_db = _resolve_db_cache(
            data_dir,
            ["uniprot_reviewed_toxins.fasta.gz", "uniprot_toxins_kw0800.fasta.gz"],
            TOXIN_QUERY,
            args.refresh_databases,
            args.timeout,
        )
        allergen_records = _read_fasta_gz_records(allergen_db)
        toxin_records = _read_fasta_gz_records(toxin_db)
        allergen_kmer_idx = _build_kmer_index(allergen_records, args.allergen_kmer)
        toxin_kmer_idx = _build_kmer_index(toxin_records, args.toxin_kmer)
        print(
            f"[Step 2.4] Loaded reference DBs: {len(allergen_records):,} reviewed allergens, "
            f"{len(toxin_records):,} reviewed toxins.",
            flush=True,
        )

    evaluated_rows: List[Dict[str, Any]] = []
    active_antig_threshold = args.vaxijen_threshold if use_external else args.kt_threshold

    for c in constructs:
        pp = compute_protparam(c.sequence)
        ext = external_map.get(c.construct_id, {})

        tools_used = ext.get("tools_used", "") if use_external else ""

        # --- Gate 1a: Allergenicity ---
        alg_status, _alg_score = (
            _ext_gate14(ext, "allergenicity", vaxijen_threshold=args.vaxijen_threshold,
                        algpred_threshold=args.algpred_threshold)
            if use_external else (None, None)
        )
        alg_score_str = str(_alg_score) if _alg_score is not None else ""
        alg_method = (ext.get("allergenicity_method") or tools_used) if use_external else ""
        alg_hit_acc = ""
        alg_window_id = 0.0

        if alg_status is None:
            if use_external and not args.fill_missing_local:
                raise ValueError(
                    f"Missing external allergen_verdict / allergenicity_status for {c.construct_id}. "
                    "Fill the CSV or pass --fill-missing-local."
                )
            kmer_acc, kmer_seq = _scan_kmer_match(c.sequence, allergen_kmer_idx, args.allergen_kmer)
            win_acc, win_id = _scan_codex_80aa_window(c.sequence, allergen_records, identity_cutoff=0.35, window=80)
            alg_window_id = win_id
            if kmer_acc or win_acc:
                alg_status = "FAIL"
                alg_hit_acc = f"{kmer_acc} ({kmer_seq})" if kmer_acc else f"{win_acc} (80aa={win_id}%)"
            else:
                alg_status = "PASS"
            alg_method = f"Codex/EFSA ({args.allergen_kmer}-mer + 80aa>=35% vs UniProt KW-0020)"
            alg_score_str = f"max_80aa_id={win_id}%"
        elif not alg_method:
            alg_method = "External Server (method not recorded)"

        # --- Gate 1b: Toxicity ---
        tox_status, _tox_score = (
            _ext_gate14(ext, "toxicity", vaxijen_threshold=args.vaxijen_threshold,
                        algpred_threshold=args.algpred_threshold)
            if use_external else (None, None)
        )
        tox_score_str = str(_tox_score) if _tox_score is not None else ""
        tox_method = (ext.get("toxicity_method") or tools_used) if use_external else ""
        tox_hit_acc = ""

        if tox_status is None:
            if use_external and not args.fill_missing_local:
                raise ValueError(
                    f"Missing external toxin_verdict / toxicity_status for {c.construct_id}. "
                    "Fill the CSV or pass --fill-missing-local."
                )
            t_acc, t_kmer = _scan_kmer_match(c.sequence, toxin_kmer_idx, args.toxin_kmer)
            if t_acc:
                tox_status = "FAIL"
                tox_hit_acc = f"{t_acc} ({t_kmer})"
            else:
                tox_status = "PASS"
            tox_method = f"Exact {args.toxin_kmer}-mer vs UniProt KW-0800"
            tox_score_str = "0_hits" if tox_status == "PASS" else f"hit:{t_acc}"
        elif not tox_method:
            tox_method = "External Server (ToxinPred2)"

        # --- Gate 1c: Antigenicity ---
        antig_status, antig_score = (
            _ext_gate14(ext, "antigenicity", vaxijen_threshold=args.vaxijen_threshold,
                        algpred_threshold=args.algpred_threshold)
            if use_external else (None, None)
        )
        antig_method = (ext.get("antigenicity_method") or tools_used) if use_external else ""

        if antig_status is None:
            if use_external and not args.fill_missing_local:
                raise ValueError(
                    f"Missing external antigenicity evidence for {c.construct_id}. "
                    "Fill the CSV or pass --fill-missing-local."
                )
            bcell_seq = bcell_seq_map.get(c.construct_id, "")
            kt_target_seq = bcell_seq if bcell_seq else c.sequence
            antig_score = compute_kt_antigenicity(kt_target_seq)
            antig_status = "PASS" if antig_score >= args.kt_threshold else "FAIL"
            antig_method = "Kolaskar-Tongaonkar (1990) [B-cell block]" if bcell_seq else "Kolaskar-Tongaonkar (1990) [Full construct fallback]"
            antig_threshold_row = args.kt_threshold
        else:
            if antig_score is None:
                # Verdict-only external evidence: keep the verdict; score
                # stays explicitly absent rather than fabricated.
                antig_score = float("nan")
            if not antig_method:
                antig_method = "External Server (method not recorded)"
            antig_threshold_row = resolve_antigenicity_threshold(
                ext.get("antigenicity_method", ""), tools_used,
                vaxijen_threshold=args.vaxijen_threshold)

        # --- Gate 2: Physicochemical (deterministic local ProtParam only;
        # undocumented external overrides of MW/pI/instability/GRAVY were
        # removed -- they could silently flip Gate 2 without provenance).
        mw_kda = pp["molecular_weight_kda"]
        pi_val = pp["theoretical_pi"]
        inst_val = pp["instability_index"]
        aliph_val = pp["aliphatic_index"]
        gravy_val = pp["gravy"]

        stability_status = "STABLE" if inst_val < args.max_instability else "UNSTABLE"
        solubility_status = "HYDROPHILIC" if gravy_val < args.max_gravy else "HYDROPHOBIC"
        total_cys, unpaired_cys, cys_flag = compute_cys_profile(c.sequence, c.adjuvant_name, c.adjuvant_uniprot_id)
        local_sol_proxy, local_sol_proxy_class = predict_recombinant_solubility(c.sequence, pp, total_cys=total_cys)
        ext_protein_sol = _safe_float(ext.get("protein_sol_score")) if use_external else None
        if ext_protein_sol is not None:
            sol_score = round(ext_protein_sol, 4)
            sol_class = "SOLUBLE" if sol_score >= 0.45 else "LOW_SOLUBILITY"
            sol_method = "Protein-Sol (external)"
        else:
            sol_score = local_sol_proxy
            sol_class = local_sol_proxy_class
            sol_method = "local_solubility_proxy (heuristic)"

        j_info = junction_hits_map.get(c.construct_id, {"allergen_hits": 0, "toxin_hits": 0, "human_mimicry_hits": 0, "total_hits": 0})
        j_self_hits = j_info["human_mimicry_hits"]
        j_total_hits = j_info["total_hits"]

        gate1_pass = (alg_status == "PASS") and (tox_status == "PASS") and (antig_status == "PASS")
        gate2_pass = (inst_val < args.max_instability) and (gravy_val < args.max_gravy)

        if gate1_pass and gate2_pass and j_total_hits == 0:
            overall_status = "PASS"
        elif gate1_pass:
            overall_status = "CONDITIONAL"
        else:
            overall_status = "FAIL"

        notes: List[str] = []
        if alg_status != "PASS":
            notes.append(f"Allergen hit: {alg_hit_acc or 'external'}")
        if tox_status != "PASS":
            notes.append(f"Toxin hit: {tox_hit_acc or 'external'}")
        if antig_status != "PASS":
            notes.append(f"Low antigenicity ({antig_score})")
        if inst_val >= args.max_instability:
            notes.append(f"Instability Index >= {args.max_instability} ({inst_val})")
        if gravy_val >= args.max_gravy:
            notes.append(f"Hydrophobic GRAVY >= {args.max_gravy} ({gravy_val})")
        if cys_flag != "OK":
            notes.append(f"Unpaired Cys={unpaired_cys} ({cys_flag})")
        if sol_class == "LOW_SOLUBILITY":
            notes.append(f"Low solubility ({sol_method} score={sol_score})")
        if j_total_hits > 0:
            notes.append(f"Unresolved junction hits={j_total_hits} (self-match={j_self_hits})")

        row: Dict[str, Any] = {
            "construct_rank": 0,
            "construct_id": c.construct_id,
            "adjuvant_name": c.adjuvant_name,
            "adjuvant_uniprot_id": c.adjuvant_uniprot_id,
            "length_aa": pp["length_aa"],
            "molecular_weight_kda": mw_kda,
            "theoretical_pi": pi_val,
            "neg_charged_residues": pp["neg_charged_residues"],
            "pos_charged_residues": pp["pos_charged_residues"],
            "total_cys_count": total_cys,
            "estimated_unpaired_cys": unpaired_cys,
            "cys_aggregation_flag": cys_flag,
            "junction_self_match_hits": j_self_hits,
            "junction_total_hits": j_total_hits,
            "extinction_coeff_reduced": pp["extinction_coeff_reduced"],
            "extinction_coeff_oxidized": pp["extinction_coeff_oxidized"],
            "instability_index": inst_val,
            "stability_class": stability_status,
            "aliphatic_index": aliph_val,
            "gravy": gravy_val,
            "hydrophilicity_class": solubility_status,
            "solubility_score": sol_score,
            "solubility_class": sol_class,
            "solubility_method": sol_method,
            "local_solubility_proxy": local_sol_proxy,
            "local_solubility_proxy_class": local_sol_proxy_class,
            "half_life_mammalian": pp["half_life_mammalian"],
            "half_life_yeast": pp["half_life_yeast"],
            "half_life_ecoli": pp["half_life_ecoli"],
            "allergenicity_status": alg_status,
            "allergenicity_detail": alg_hit_acc or alg_score_str,
            "allergenicity_method": alg_method,
            "toxicity_status": tox_status,
            "toxicity_detail": tox_hit_acc or tox_score_str,
            "toxicity_method": tox_method,
            "antigenicity_score": antig_score,
            "antigenicity_status": antig_status,
            "antigenicity_method": antig_method,
            "antigenicity_threshold": antig_threshold_row,
            "gate1_safety_antigenicity": "PASS" if gate1_pass else "FAIL",
            "gate2_physicochemical": "PASS" if gate2_pass else "WARN",
            "overall_status": overall_status,
            "developability_score": 0.0,
            "evaluation_notes": "; ".join(notes) if notes else "Passed all Gate 1 & Gate 2 checks",
        }
        row["developability_score"] = compute_composite_score(row, args.max_instability)
        evaluated_rows.append(row)

    status_priority = {"PASS": 0, "CONDITIONAL": 1, "FAIL": 2}
    evaluated_rows.sort(
        key=lambda r: (
            status_priority.get(r["overall_status"], 9),
            0 if int(r["junction_total_hits"]) == 0 else 1,
            0 if float(r["instability_index"]) < args.max_instability else 1,
            0 if float(r["gravy"]) < args.max_gravy else 1,
            0 if int(r["estimated_unpaired_cys"]) <= 4 else (1 if int(r["estimated_unpaired_cys"]) <= 8 else 2),
            -float(r["developability_score"]),
            float(r["instability_index"]),
            r["construct_id"],
        )
    )
    for rank_idx, r in enumerate(evaluated_rows, start=1):
        r["construct_rank"] = rank_idx
    # Figure/metrics cutoff follows the top-ranked construct's actual
    # method (VaxiJen 0.4 / ANTIGENpro 0.5 / KT 1.0), not a blanket
    # VaxiJen label -- per-row thresholds are in the evaluation CSV.
    if evaluated_rows:
        active_antig_threshold = float(
            evaluated_rows[0].get("antigenicity_threshold",
                                  active_antig_threshold))

    eval_csv = tables_dir / "step2_4_construct_evaluation.csv"
    eligible_fasta = seqs_dir / "step2_4_eligible_constructs.fasta"
    fig_path = figs_dir / "step2_4_construct_evaluation.png"
    metrics_path = metrics_dir / "step2_4_metrics.json"
    summary_md_path = metrics_dir / "step2_4_summary.md"

    write_csv(eval_csv, evaluated_rows)
    exported_count = write_eligible_fasta(eligible_fasta, evaluated_rows, seq_map)
    generate_evaluation_figure(
        fig_path=fig_path,
        rows=evaluated_rows,
        max_instability=args.max_instability,
        max_gravy=args.max_gravy,
        antig_threshold=active_antig_threshold,
    )

    gate1_passed = sum(1 for r in evaluated_rows if r["gate1_safety_antigenicity"] == "PASS")
    fully_passed = sum(1 for r in evaluated_rows if r["overall_status"] == "PASS")
    conditional_cnt = sum(1 for r in evaluated_rows if r["overall_status"] == "CONDITIONAL")
    failed_cnt = sum(1 for r in evaluated_rows if r["overall_status"] == "FAIL")

    # B-16: PASS only with >=1 fully-passed construct; CONDITIONAL (exit 0)
    # when Gate 1 passed but every construct is conditional; FAIL (exit 1)
    # when zero constructs pass Gate 1 safety/antigenicity.
    if fully_passed >= 1:
        run_status = "PASS"
    elif gate1_passed >= 1 or conditional_cnt >= 1:
        run_status = "CONDITIONAL"
    else:
        run_status = "FAIL"
    mode_label = (
        "External Server Screening (Ingested)"
        if use_external
        else "Preliminary Local Pre-Screen (--local-prescreen-only)"
    )
    top_row = evaluated_rows[0]

    warnings_list: List[str] = [str(w).strip() for w in (args.external_warning or []) if str(w).strip()]
    if local_prescreen_only and not use_external:
        warnings_list.append(
            "Preliminary non-publication local pre-screen: local allergen/toxin/Kolaskar-Tongaonkar heuristics "
            "were used instead of external web servers (VaxiJen v2.0, AllerTOP v2.0, ToxinPred2, Protein-Sol)."
        )
    if gate1_passed == 0:
        warnings_list.append("FAIL: 0 constructs passed Gate 1 (Safety + Antigenicity); no construct may proceed to structure validation.")
    for r in evaluated_rows:
        cid = r["construct_id"]
        if r["overall_status"] in {"CONDITIONAL", "FAIL"}:
            warnings_list.append(
                f"{cid} ({r['adjuvant_name']}): status={r['overall_status']} ({r['evaluation_notes']})."
            )
        elif float(r["gravy"]) >= args.max_gravy:
            warnings_list.append(
                f"{cid} ({r['adjuvant_name']}): Hydrophobic GRAVY={r['gravy']} (>= {args.max_gravy})."
            )
        elif float(r["instability_index"]) >= args.max_instability:
            warnings_list.append(
                f"{cid} ({r['adjuvant_name']}): Instability Index={r['instability_index']} (>= {args.max_instability})."
            )
        # BIO-V2-22: Explicit unpaired Cys >= 3 warning & high-Cys cationic E. coli caution
        u_cys = int(r.get("estimated_unpaired_cys", 0))
        t_cys = int(r.get("total_cys_count", 0))
        r_pi = float(r.get("theoretical_pi", 7.0))
        if u_cys >= 3:
            warnings_list.append(
                f"{cid} ({r['adjuvant_name']}): Unpaired Cysteine risk — estimated_unpaired_cys={u_cys} "
                f"(total_cys={t_cys}, flag={r['cys_aggregation_flag']})."
            )
        is_hbd3_row = (
            "hbd-3" in str(r["adjuvant_name"]).lower()
            or "hbd3" in str(r["adjuvant_name"]).lower()
            or str(r.get("adjuvant_uniprot_id", "")).upper() == "P81534"
        )
        if (t_cys >= 8 and r_pi > 8.5) or is_hbd3_row:
            warnings_list.append(
                f"{cid} ({r['adjuvant_name']}): E. coli expression caution for high-Cys cationic construct "
                f"(total_cys={t_cys}, pI={r_pi}); consider oxidizing strain (SHuffle/Origami), inclusion-body refolding, "
                f"mRNA/mammalian delivery, or non-anchor Cys->Ser/Ala mutation guidance for unpaired epitope Cysteines."
            )

    step23_metrics_path = metrics_dir / "step2_3_metrics.json"
    if step23_metrics_path.exists():
        try:
            m23 = json.loads(step23_metrics_path.read_text(encoding="utf-8"))
            j_sum = m23.get("junction_audit_summary") or {}
            for cid, js in j_sum.items():
                alg_h = int(js.get("junction_allergen_hits", 0))
                tox_h = int(js.get("junction_toxin_hits", 0))
                hum_h = int(js.get("junction_human_mimicry_hits", 0))
                if alg_h > 0 or tox_h > 0 or hum_h > 0:
                    warnings_list.append(
                        f"{cid} (Step 2.3 junction audit): allergen_hits={alg_h}, toxin_hits={tox_h}, human_mimicry_hits={hum_h}."
                    )
        except Exception:
            pass

    solubility_summary = {
        r["construct_id"]: {
            "solubility_score": r["solubility_score"],
            "solubility_class": r["solubility_class"],
            "solubility_method": r["solubility_method"],
            "local_solubility_proxy": r["local_solubility_proxy"],
            "local_solubility_proxy_class": r["local_solubility_proxy_class"],
        }
        for r in evaluated_rows
    }

    tables_list = [str(eval_csv)]
    if use_external and args.external_scores:
        tables_list.append(str(args.external_scores))

    metrics_payload = {
        "step": "2.4_construct_evaluation",
        "step_name": "MESV Construct Safety, Antigenicity & Physicochemical Evaluation",
        "status": run_status,
        "qc_status": run_status,
        "input_constructs_fasta": str(fasta_path),
        "parameters": {
            "evaluation_mode": mode_label,
            "allergen_method": top_row["allergenicity_method"],
            "toxicity_method": top_row["toxicity_method"],
            "antigenicity_method": top_row["antigenicity_method"],
            "antigenicity_threshold": active_antig_threshold,
            "allergen_kmer": args.allergen_kmer,
            "toxin_kmer": args.toxin_kmer,
            "max_instability": args.max_instability,
            "max_gravy": args.max_gravy,
        },
        "counts": {
            "total_constructs_evaluated": len(evaluated_rows),
            "gate1_passed_count": gate1_passed,
            "fully_passed_count": fully_passed,
            "conditional_count": conditional_cnt,
            "failed_count": failed_cnt,
            "exported_for_step2_5": exported_count,
        },
        "top_ranked_construct": {
            "construct_id": top_row["construct_id"],
            "adjuvant_name": top_row["adjuvant_name"],
            "overall_status": top_row["overall_status"],
            "molecular_weight_kda": top_row["molecular_weight_kda"],
            "theoretical_pi": top_row["theoretical_pi"],
            "instability_index": top_row["instability_index"],
            "aliphatic_index": top_row["aliphatic_index"],
            "gravy": top_row["gravy"],
            "solubility_score": top_row["solubility_score"],
            "solubility_class": top_row["solubility_class"],
            "local_solubility_proxy": top_row["local_solubility_proxy"],
            "local_solubility_proxy_class": top_row["local_solubility_proxy_class"],
            "total_cys_count": top_row["total_cys_count"],
            "estimated_unpaired_cys": top_row["estimated_unpaired_cys"],
            "cys_aggregation_flag": top_row["cys_aggregation_flag"],
            "junction_self_match_hits": top_row["junction_self_match_hits"],
            "junction_total_hits": top_row["junction_total_hits"],
            "antigenicity_score": top_row["antigenicity_score"],
            "developability_score": top_row["developability_score"],
        },
        "solubility_summary": solubility_summary,
        "outputs": {
            "tables": tables_list,
            "figures": [str(fig_path)],
            "construct_evaluation_csv": str(eval_csv),
            "eligible_constructs_fasta": str(eligible_fasta),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
        },
        "warnings": warnings_list,
    }

    attach_stage2_telemetry(
        metrics_payload,
        start_time=start_time,
        fallbacks_used=(["local_prescreen_only"] if (local_prescreen_only and not use_external) else []),
        step_id="step2_4",
        run_dir=run_dir,
        summary=f"Evaluated {len(evaluated_rows)} construct(s): PASS={fully_passed}, CONDITIONAL={conditional_cnt}, FAIL={failed_cnt}",
        input_files=[fasta_path],
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    update_figure_captions_json(figs_dir, fig_path.name, metrics_payload)
    write_step_summary_markdown(summary_md_path, metrics_payload, evaluated_rows)

    print(
        f"[Step 2.4] Completed. Evaluated {len(evaluated_rows)} construct(s): "
        f"PASS={fully_passed}, CONDITIONAL={conditional_cnt}, FAIL={failed_cnt} | "
        f"Top Candidate: {top_row['construct_id']} ({top_row['adjuvant_name']}, II={top_row['instability_index']}, "
        f"GRAVY={top_row['gravy']}) -> {eval_csv}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())