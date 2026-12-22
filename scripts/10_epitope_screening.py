#!/usr/bin/env python3
"""
Step 2.2b: Sequential 4-Gate Epitope Screening, Off-Target Human Mimicry Audit,
and Antigenicity-First Ranking.

Sequential 4-Gate Attrition Waterfall (applied to all unique epitopes from Step 2.2a):
1. Gate 1 — Allergenicity (Hard Safety Filter):
   - Option 1 (Local): Deterministic FAO/WHO exact 6-mer allergen motif screening
     against live-cached UniProtKB Reviewed Allergens (`keyword:KW-0020 AND reviewed:true`).
   - Option 2 (External CSV): AllerCatPro 2.0 (programmatic batch) / AlgPred 2.0
     (<0.3) results; AllerTOP is Cloudflare-blocked (manual browser only).
2. Gate 2 — Toxicity (Hard Safety Filter):
   - Option 1 (Local): Exact 6-mer peptide match against live-cached
     UniProtKB Reviewed Toxins (`keyword:KW-0800 AND reviewed:true`).
   - Option 2 (External CSV): ToxinPred v1 peptide SVM (<0.0 Non-Toxin) for short
     peptides; ToxinPred2 hybrid (<=0.6) is a protein model, out-of-domain on
     8-20-mers -- name the method so ingest applies the right threshold (B-17).
3. Gate 3 — Human Off-Target Proteome Mimicry (Hard Safety Filter, Parent-Excluded):
   - Live-fetches and caches UniProtKB Reviewed Human Swiss-Prot Proteome
     (`taxonomy_id:9606 AND reviewed:true`).
   - Excludes each epitope's own parent accession(s) (`parent_ids`) and checks
     for exact 9-mer contiguous matches across all non-target human proteins.
   - Always runs deterministically (even when external server scores are ingested).
4. Gate 4 — Antigenicity Measurement & Heuristic Composite Ranking (Gates 1-3 Passed Only):
   - Option 1 (Local): Kolaskar & Tongaonkar (1990) antigenic propensity (`>= 1.0`).
   - Option 2 (External CSV): VaxiJen v2.0 tumour scores (`>= 0.4`, manual browser
     only -- Cloudflare-blocked to automation) or ANTIGENpro probabilities
     (`>= 0.5`, SCRATCH/email; different model, never mix scales). IEDB Class-I
     immunogenicity API was unreachable from the test VM (2026-12-21).
   - Ranks safe candidates using configurable weights (default: 0.50 Antigenicity +
     0.25 Class Support [HLA Promiscuity / BepiPred] + 0.15 Binding Quality +
     0.10 Parent Breadth), while preserving all raw individual scores in CSV.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import re
import shutil
import socket
import sys
import time
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

SCRIPTS_DIR = Path(__file__).resolve().parent
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))
from stage2_schema import (
    attach_stage2_telemetry,
    derive_gate_status,
    external_guidance_lines,
    resolve_antigenicity_threshold,
    resolve_toxin_threshold,
    validate_ifnepitope_evidence,
    validate_exact_id_set,
    write_stage2_failure_metrics,
)
from exit_codes import EXIT_AWAITING, EXIT_CODE_EPILOG, exit_code_for_status

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None


UNIPROT_STREAM_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query={query}"
)
UNIPROT_ALLERGEN_QUERY = "keyword:KW-0020 AND reviewed:true"
UNIPROT_TOXIN_QUERY = "keyword:KW-0800 AND reviewed:true"
UNIPROT_HUMAN_PROTEOME_QUERY = "taxonomy_id:9606 AND reviewed:true"

# Kolaskar & Tongaonkar (1990) FEBS Letters 276(1-2):172-174 amino acid antigenic propensity scale
KT_PROPENSITY: Dict[str, float] = {
    "A": 1.064,
    "C": 1.412,
    "D": 0.866,
    "E": 0.851,
    "F": 1.091,
    "G": 0.874,
    "H": 1.105,
    "I": 1.152,
    "K": 0.930,
    "L": 1.250,
    "M": 0.826,
    "N": 0.776,
    "P": 1.064,
    "Q": 1.015,
    "R": 0.873,
    "S": 1.012,
    "T": 0.909,
    "V": 1.383,
    "W": 0.893,
    "Y": 1.161,
}

# Splits semicolon-delimited parent headers safely even when ectodomain coordinates contain semicolons
PARENT_ID_SPLIT_RE = re.compile(r";(?=[A-Z0-9_.-]+\|[A-Z0-9])", re.IGNORECASE)
UNIPROT_ACC_TOKEN_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
    re.IGNORECASE,
)
REPO_ROOT = Path(__file__).resolve().parent.parent
DEFAULT_HUMAN_JSON_CACHE = REPO_ROOT / "data" / "cache" / "uniprot_human_reviewed_9606.json.gz"

# Calis et al. (2013) PLoS Comput Biol 9(10):e1003266 (PMID:24204222) Class-I Immunogenicity
# Anchors (P1, P2, C-term) are masked to 0.0; P4-P8 carry TCR-facing weights (highest on P4-P6).
CALIS_AA_WEIGHTS: Dict[str, float] = {
    "W": 0.719, "F": 0.369, "I": 0.310, "E": 0.254, "T": 0.191,
    "D": 0.130, "V": 0.118, "L": 0.092, "Y": 0.072, "N": 0.021,
    "A": 0.005, "C": -0.015, "G": -0.028, "M": -0.055, "P": -0.088,
    "Q": -0.112, "H": -0.135, "R": -0.179, "K": -0.240, "S": -0.275,
}
CALIS_9MER_POS_WEIGHTS: Tuple[float, ...] = (0.0, 0.0, 0.10, 1.00, 1.00, 1.00, 0.55, 0.55, 0.0)


@dataclass
class UniqueEpitopeRow:
    class_rank_2_2a: int
    epitope_type: str  # MHC-I | MHC-II | Linear-B-cell
    epitope: str
    length: int
    parent_count: int
    parent_ids: List[str]
    parent_accessions: List[str]
    parent_genes: List[str]
    parent_positions: str
    bound_alleles_count: int
    allele_panel_coverage_pct: float
    bound_alleles: str
    min_percentile_rank: Optional[float]
    mean_percentile_rank: Optional[float]
    mean_score: float
    threshold_2_2a: Optional[float]
    binding_priority_score: float
    predictor: str


@dataclass
class ScreenedEpitope:
    row: UniqueEpitopeRow
    # Gate 1: Allergenicity
    allergenicity_method: str
    allergenicity_score: Optional[float]
    allergenicity_match: str
    allergenicity_status: str  # PASS | FAIL
    # Gate 2: Toxicity
    toxicity_method: str
    toxicity_score: Optional[float]
    toxicity_match: str
    toxicity_status: str  # PASS | FAIL
    # Gate 3: Human Off-Target Mimicry (Parent-Excluded)
    mimicry_method: str
    off_target_human_matches: List[str]
    mimicry_status: str  # PASS | NEAR_SELF_CAUTION | FAIL
    # Gate 4: Class-Specific Antigenicity / Immunogenicity
    antigenicity_method: str
    antigenicity_score: Optional[float]
    antigenicity_status: str  # PASS | FAIL | NOT_GATED (T-cell, no external evidence)
    # Waterfall outcome
    failed_gate: str  # NONE | GATE1_ALLERGEN | GATE2_TOXIN | GATE3_HUMAN_MIMICRY | GATE4_ANTIGENICITY
    overall_status: str  # PASS | FAIL
    # Ranking (populated for overall_status == PASS)
    final_priority_score: float = 0.0
    final_class_rank: int = 0
    # Deterministic local sequence-scoring annotations
    calis_immunogenicity: Optional[float] = None
    kt_propensity_info: Optional[float] = None
    cross_class_overlap: bool = False
    near_self_matches: Optional[List[str]] = None
    ifng_score: Optional[float] = None
    ifng_verdict: str = ""
    th1_bias_note: str = ""
    # External IFNepitope (HTL/MHC-II only): POSITIVE | NEGATIVE | NOT_EVALUATED
    ifnepitope_verdict: str = ""
    ifnepitope_score: Optional[float] = None
    ifnepitope_method: str = ""
    proteasome_score: Optional[float] = None
    tap_score: Optional[float] = None
    processing_readiness: str = ""
    overlaps_nglyc_motif: bool = False
    conservancy_note: str = ""

    def __post_init__(self) -> None:
        if self.near_self_matches is None:
            self.near_self_matches = []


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


def _safe_int(val: Any, default: int = 0) -> int:
    try:
        return int(float(str(val).strip()))
    except (ValueError, TypeError):
        return default


def _split_parent_ids(raw_parent_ids: str) -> List[str]:
    if not raw_parent_ids:
        return []
    parts = [p.strip() for p in PARENT_ID_SPLIT_RE.split(raw_parent_ids) if p.strip()]
    if len(parts) == 1 and ";" in parts[0] and "|" not in parts[0]:
        parts = [p.strip() for p in parts[0].split(";") if p.strip()]
    return parts


def _parse_parent_token(token: str) -> Tuple[str, str]:
    parts = [p.strip() for p in token.split("|") if p.strip()]
    acc = ""
    gene = ""
    for p in parts:
        if p.lower().startswith("parent_gene="):
            gene = p.split("=", 1)[1].strip()
        elif not acc and UNIPROT_ACC_TOKEN_RE.match(p):
            acc = p.upper()
    if not acc and parts:
        acc = parts[0].upper()
    if not gene:
        if len(parts) >= 2 and not UNIPROT_ACC_TOKEN_RE.match(parts[1]) and "=" not in parts[1]:
            gene = parts[1]
        elif parts and "_EC" in parts[0].upper():
            gene = re.sub(r"_EC\d+$", "", parts[0], flags=re.IGNORECASE)
        elif len(parts) >= 2:
            gene = parts[1]
        else:
            gene = acc
    return acc, gene


def load_unique_epitopes_csv(csv_path: Path, parent_filter: Optional[str] = None) -> List[UniqueEpitopeRow]:
    if not csv_path.exists():
        raise FileNotFoundError(
            f"Step 2.2a unique epitopes file not found: {csv_path}. Run scripts/09_epitope_prediction.py first."
        )

    rows: List[UniqueEpitopeRow] = []
    filter_upper = parent_filter.strip().upper() if parent_filter else None

    with csv_path.open("r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        for raw in reader:
            epitope = str(raw.get("epitope") or "").strip().upper()
            if not epitope:
                continue
            epitope_type = str(raw.get("epitope_type") or "").strip()
            parent_ids_raw = str(raw.get("parent_ids") or "").strip()
            parent_ids = _split_parent_ids(parent_ids_raw)

            accs: List[str] = []
            genes: List[str] = []
            for pid in parent_ids:
                acc, gene = _parse_parent_token(pid)
                if acc not in accs:
                    accs.append(acc)
                if gene not in genes:
                    genes.append(gene)

            if filter_upper:
                matched = any(
                    filter_upper in pid.upper() or filter_upper == acc or filter_upper == gene.upper()
                    for pid, acc, gene in zip(parent_ids, accs, genes)
                )
                if not matched:
                    continue

            rows.append(
                UniqueEpitopeRow(
                    class_rank_2_2a=_safe_int(raw.get("class_rank"), 0),
                    epitope_type=epitope_type,
                    epitope=epitope,
                    length=_safe_int(raw.get("length"), len(epitope)),
                    parent_count=_safe_int(raw.get("parent_count"), max(1, len(parent_ids))),
                    parent_ids=parent_ids,
                    parent_accessions=accs,
                    parent_genes=genes,
                    parent_positions=str(raw.get("parent_positions") or "").strip(),
                    bound_alleles_count=_safe_int(raw.get("bound_alleles_count"), 1),
                    allele_panel_coverage_pct=_safe_float(raw.get("allele_panel_coverage_pct")) or 0.0,
                    bound_alleles=str(raw.get("bound_alleles") or "").strip(),
                    min_percentile_rank=_safe_float(raw.get("min_percentile_rank")),
                    mean_percentile_rank=_safe_float(raw.get("mean_percentile_rank")),
                    mean_score=_safe_float(raw.get("mean_score")) or 0.0,
                    threshold_2_2a=_safe_float(raw.get("threshold")),
                    binding_priority_score=_safe_float(raw.get("binding_priority_score")) or 0.0,
                    predictor=str(raw.get("predictor") or "").strip(),
                )
            )
    return rows


def _verify_gzip_fasta(path: Path) -> bool:
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith(">"):
                    return True
        return False
    except Exception:
        return False


def download_uniprot_fasta_gz(
    query: str,
    dest_gz: Path,
    label: str,
    timeout: int = 240,
    max_retries: int = 6,
    force_refresh: bool = False,
) -> Path:
    if dest_gz.exists() and dest_gz.stat().st_size > 100 and not force_refresh:
        if _verify_gzip_fasta(dest_gz):
            print(f"[Step 2.2b] Using cached {label}: {dest_gz}", flush=True)
            return dest_gz
        dest_gz.unlink(missing_ok=True)

    dest_gz.parent.mkdir(parents=True, exist_ok=True)
    url = UNIPROT_STREAM_URL.format(query=quote(query))
    headers = {
        "User-Agent": "MESV-Bio-Pipeline/2.2b (Immunoinformatics-Epitope-Screening)",
        "Accept": "text/plain",
    }

    last_err: Optional[Exception] = None
    for attempt in range(1, max_retries + 1):
        tmp_file = dest_gz.with_suffix(".tmp.gz")
        try:
            tmp_file.unlink(missing_ok=True)
            print(
                f"[Step 2.2b] Fetching official UniProtKB {label} (attempt {attempt}/{max_retries})...",
                flush=True,
            )
            req = Request(url=url, headers=headers, method="GET")
            with urlopen(req, timeout=timeout) as resp, tmp_file.open("wb") as out_fh:
                shutil.copyfileobj(resp, out_fh)
            if tmp_file.stat().st_size < 50 or not _verify_gzip_fasta(tmp_file):
                raise RuntimeError(f"Downloaded {label} file failed gzip/FASTA integrity check.")
            tmp_file.replace(dest_gz)
            print(f"[Step 2.2b] Cached {label} -> {dest_gz}", flush=True)
            return dest_gz
        except (HTTPError, URLError, TimeoutError, socket.timeout, OSError, RuntimeError) as exc:
            tmp_file.unlink(missing_ok=True)
            last_err = exc
            if attempt < max_retries:
                wait_s = min(45.0, 5.0 * attempt)
                print(f"[Step 2.2b] Retry {label} in {wait_s:.0f}s ({exc})...", flush=True)
                time.sleep(wait_s)
                continue
            raise RuntimeError(f"Failed to fetch UniProtKB {label}: {exc}") from exc

    raise RuntimeError(f"Failed to fetch UniProtKB {label}: {last_err}")


def _iter_fasta_gz(fasta_gz: Path) -> Iterable[Tuple[str, str]]:
    cur_header: Optional[str] = None
    cur_seq: List[str] = []
    with gzip.open(fasta_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_header is not None and cur_seq:
                    yield cur_header, "".join(cur_seq).upper()
                cur_header = line[1:]
                cur_seq = []
            else:
                cur_seq.append(line)
        if cur_header is not None and cur_seq:
            yield cur_header, "".join(cur_seq).upper()


def _parse_uniprot_fasta_header(header: str) -> Tuple[str, str]:
    """Extract (accession, gene_or_entry) from >sp|P12345|NAME_HUMAN ... OS=... GN=XYZ."""
    first_tok = header.split()[0]
    parts = first_tok.split("|")
    acc = parts[1].upper() if len(parts) >= 2 else first_tok.upper()
    entry_name = parts[2] if len(parts) >= 3 else acc
    gn_match = re.search(r"\bGN=([^\s]+)", header)
    gene = gn_match.group(1) if gn_match else entry_name
    return acc, f"{acc}|{gene}"


def build_kmer_index_from_fasta_gz(
    fasta_gz: Path,
    k: int,
    label: str,
) -> Tuple[Dict[str, Set[str]], int]:
    """Builds an exact k-mer -> set of 'ACC|GENE' lookup index from a gzipped UniProt FASTA."""
    print(f"[Step 2.2b] Indexing {k}-mers for {label}...", flush=True)
    index: Dict[str, Set[str]] = defaultdict(set)
    prot_count = 0
    for header, seq in _iter_fasta_gz(fasta_gz):
        prot_count += 1
        _, tag = _parse_uniprot_fasta_header(header)
        seq_len = len(seq)
        if seq_len < k:
            continue
        for i in range(0, seq_len - k + 1):
            kmer = seq[i : i + k]
            index[kmer].add(tag)
    print(
        f"[Step 2.2b] Indexed {prot_count:,} proteins ({len(index):,} unique {k}-mers) for {label}.",
        flush=True,
    )
    if prot_count == 0 or not index:
        # B-16/C4-class: an empty reference database must never let every
        # epitope PASS the gate by scanning nothing.
        raise ValueError(
            f"{label} reference database scanned 0 proteins / 0 {k}-mers "
            f"({fasta_gz}); gate NOT_EVALUATED, refusing to PASS epitopes "
            "against an empty database. Refresh databases and retry.")
    return index, prot_count


def _extract_kmers(seq: str, k: int) -> List[str]:
    if len(seq) <= k:
        return [seq]
    return [seq[i : i + k] for i in range(0, len(seq) - k + 1)]


def compute_kolaskar_tongaonkar_score(peptide: str) -> float:
    """
    Computes mean Kolaskar & Tongaonkar (1990) antigenic propensity across the peptide.
    Used for Linear B-cell surface propensity and informational reporting (not used as a T-cell gate).
    """
    clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", peptide.upper())
    if not clean:
        return 0.0
    vals = [KT_PROPENSITY[aa] for aa in clean]
    mean_val = sum(vals) / float(len(vals))
    return round(mean_val, 4)


def compute_calis_mhc1_immunogenicity(peptide: str) -> float:
    """
    Calis et al. (2013, PMID:24204222) Class-I TCR-facing peptide immunogenicity.
    Masks MHC anchors (P1, P2, C-term) and weights P4-P8 (highest on P4-P6), scaled to [0.0, 1.0].
    """
    clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", peptide.upper())
    n = len(clean)
    if n < 5:
        return 0.5
    raw_sum = 0.0
    w_sum = 0.0
    for idx, aa in enumerate(clean):
        if idx in (0, 1, n - 1):
            w = 0.0
        elif n == 9:
            w = CALIS_9MER_POS_WEIGHTS[idx]
        else:
            if idx == 2:
                w = 0.10
            elif 3 <= idx <= min(n - 2, 5):
                w = 1.00
            else:
                w = 0.55
        if w > 0.0:
            raw_sum += w * CALIS_AA_WEIGHTS.get(aa, 0.0)
            w_sum += w
    mean_raw = (raw_sum / w_sum) if w_sum > 0.0 else 0.0
    norm_val = max(0.0, min(1.0, (mean_raw + 0.30) / 0.75))
    return round(norm_val, 4)


def scan_human_proteome_exact_and_near_self(
    epitopes: Sequence[UniqueEpitopeRow],
    json_cache_path: Optional[Path],
    fasta_gz_fallback: Optional[Path],
    vital_genes_allowlist: Optional[Set[str]] = None,
) -> Tuple[Dict[str, Set[str]], Dict[str, Set[str]], int, int, str]:
    """
    Fast 9-mer exact + >=8/9 Hamming / P3-P8 6-mer core near-self scan across Human Swiss-Prot (9606).
    Reuses the run-dir human JSON cache when present; falls back to FASTA.gz.
    Fail-closed (B-16/static C4): corrupt/missing/empty proteome sources
    raise instead of silently scanning zero proteins and PASSing every
    epitope. Returns (exact_by_pep, near_by_pep, proteins_scanned,
    residues_scanned, source_label).
    Detects:
      - Exact 9/9 non-parent matches across all reviewed human proteins (Gate 3 FAIL)
      - Near-self (>= 8/9 Hamming identity OR exact P3-P8 6-mer TCR-facing core match on
        non-parent vital-organ expressed human proteins -> NEAR_SELF_CAUTION)
    """
    query_9mers: Set[str] = set()
    query_core6_seeds: Dict[str, Set[str]] = defaultdict(set)
    query_pref5_seeds: Dict[str, Set[str]] = defaultdict(set)
    query_suf5_seeds: Dict[str, Set[str]] = defaultdict(set)
    pep_to_9mers: Dict[str, List[str]] = {}

    for row in epitopes:
        pep = row.epitope.upper()
        nines = _extract_kmers(pep, 9) if len(pep) >= 9 else []
        pep_to_9mers[pep] = nines
        for q9 in nines:
            if len(q9) != 9:
                continue
            query_9mers.add(q9)
            query_core6_seeds[q9[2:8]].add(q9)
            query_pref5_seeds[q9[0:5]].add(q9)
            query_suf5_seeds[q9[4:9]].add(q9)

    exact_by_9mer: Dict[str, Set[str]] = defaultdict(set)
    near_by_9mer: Dict[str, Set[str]] = defaultdict(set)
    prot_count = 0
    residues_scanned = 0
    source_problems: List[str] = []

    use_json = bool(json_cache_path and json_cache_path.exists())
    source_label = (
        f"Local JSON Cache ({json_cache_path.name})"
        if use_json and json_cache_path is not None
        else "UniProtKB Human Swiss-Prot 9606 FASTA.gz"
    )

    def _iter_human_records() -> Iterable[Tuple[str, str, str]]:
        if json_cache_path and json_cache_path.exists():
            try:
                with gzip.open(json_cache_path, "rt", encoding="utf-8") as gz:
                    payload = json.load(gz)
                entries = payload.get("entries") or {}
                if not isinstance(entries, dict) or len(entries) == 0:
                    raise ValueError("human proteome JSON cache has 0 entries")
                yielded = 0
                for acc, info in entries.items():
                    seq = str(info.get("sequence") or "").strip().upper()
                    gene = str(info.get("gene_symbol") or acc).strip()
                    if seq:
                        yielded += 1
                        yield str(acc).upper(), f"{str(acc).upper()}|{gene}", seq
                if yielded == 0:
                    raise ValueError(
                        "human proteome JSON cache entries carry no sequences")
                return
            except Exception as exc:
                # Loud, recorded, and only survivable via a real FASTA
                # fallback -- never a silent zero-protein scan (C4).
                source_problems.append(
                    f"human proteome JSON cache unusable ({json_cache_path}: {exc})")
                print(f"[Step 2.2b] WARNING: {source_problems[-1]}", flush=True)
        if fasta_gz_fallback and fasta_gz_fallback.exists():
            try:
                for header, seq in _iter_fasta_gz(fasta_gz_fallback):
                    acc, tag = _parse_uniprot_fasta_header(header)
                    yield acc, tag, seq
            except Exception as exc:
                source_problems.append(
                    f"human proteome FASTA.gz unusable ({fasta_gz_fallback}: {exc})")
                print(f"[Step 2.2b] WARNING: {source_problems[-1]}", flush=True)
        elif fasta_gz_fallback:
            source_problems.append(
                f"human proteome FASTA.gz fallback missing ({fasta_gz_fallback})")

    if not query_9mers:
        raise ValueError(
            "Gate 3 human mimicry NOT_EVALUATED: no epitope is >= 9 aa, so "
            "no 9-mer mimicry scan is possible; refusing to PASS epitopes "
            "that were never mimicry-screened.")

    core6_keys = set(query_core6_seeds.keys())
    pref5_keys = set(query_pref5_seeds.keys())
    suf5_keys = set(query_suf5_seeds.keys())

    for _, tag, seq in _iter_human_records():
        prot_count += 1
        residues_scanned += len(seq)
        slen = len(seq)
        if slen < 9:
            continue
        gene_tok = tag.split("|")[1].upper() if "|" in tag else tag.upper()
        check_near = (vital_genes_allowlist is None) or (gene_tok in vital_genes_allowlist)
        for i in range(0, slen - 8):
            w9 = seq[i : i + 9]
            if w9 in query_9mers:
                exact_by_9mer[w9].add(tag)

            if not check_near:
                continue
            k_core6 = w9[2:8]
            k_pref5 = w9[0:5]
            k_suf5 = w9[4:9]
            if k_core6 in core6_keys or k_pref5 in pref5_keys or k_suf5 in suf5_keys:
                cands: Set[str] = set()
                if k_core6 in query_core6_seeds:
                    cands.update(query_core6_seeds[k_core6])
                if k_pref5 in query_pref5_seeds:
                    cands.update(query_pref5_seeds[k_pref5])
                if k_suf5 in query_suf5_seeds:
                    cands.update(query_suf5_seeds[k_suf5])

                for q9 in cands:
                    if w9 == q9:
                        continue
                    core6_match = (w9[2:8] == q9[2:8])
                    mismatches = 0
                    if not core6_match:
                        for p_idx in range(9):
                            if w9[p_idx] != q9[p_idx]:
                                mismatches += 1
                                if mismatches > 1:
                                    break
                    if core6_match or mismatches <= 1:
                        near_by_9mer[q9].add(tag)

    exact_by_pep: Dict[str, Set[str]] = {}
    near_by_pep: Dict[str, Set[str]] = {}
    for row in epitopes:
        pep = row.epitope.upper()
        e_hits: Set[str] = set()
        n_hits: Set[str] = set()
        parent_accs = set(row.parent_accessions)
        for q9 in pep_to_9mers.get(pep, []):
            for tag in exact_by_9mer.get(q9, set()):
                if tag.split("|")[0].upper() not in parent_accs:
                    e_hits.add(tag)
            for tag in near_by_9mer.get(q9, set()):
                if tag.split("|")[0].upper() not in parent_accs:
                    n_hits.add(tag)
        exact_by_pep[pep] = e_hits
        near_by_pep[pep] = n_hits - e_hits

    if prot_count == 0 or residues_scanned == 0:
        raise ValueError(
            "Gate 3 human mimicry NOT_EVALUATED: scanned 0 proteins / "
            f"{residues_scanned} residues from the human proteome source "
            f"({'; '.join(source_problems) or 'no usable source'}). "
            "Refusing to PASS epitopes against an empty proteome; refresh "
            "databases (--refresh-databases) and retry.")
    return exact_by_pep, near_by_pep, prot_count, residues_scanned, source_label


# Published residue composition weights for IFN-gamma/Th1 propensity (Dhanda et al. 2013 IFNepitope trends)
IFNG_AA_WEIGHTS: Dict[str, float] = {
    "R": 0.35, "K": 0.28, "Y": 0.26, "W": 0.24, "F": 0.20,
    "H": 0.18, "L": 0.16, "I": 0.14, "V": 0.10, "Q": 0.08,
    "M": 0.06, "A": 0.04, "T": 0.00, "S": -0.02, "N": -0.05,
    "G": -0.12, "P": -0.18, "C": -0.20, "D": -0.28, "E": -0.30,
}
IFNG_ENRICHED_DIPEPS: Set[str] = {
    "KR", "RK", "RR", "KK", "YL", "LY", "FL", "LF", "YR", "RY",
    "KL", "LK", "RL", "LR", "YV", "VY", "FY", "YF", "WL", "LW",
}
IFNG_DEPLETED_DIPEPS: Set[str] = {
    "DD", "EE", "DE", "ED", "PP", "GG", "PG", "GP", "DP", "PD", "EP", "PE",
}

PROTEASOME_P1_WEIGHTS: Dict[str, float] = {
    "L": 0.95, "Y": 0.92, "F": 0.90, "W": 0.88, "V": 0.84,
    "I": 0.82, "M": 0.80, "R": 0.78, "K": 0.76, "A": 0.72,
    "T": 0.58, "Q": 0.55, "S": 0.52, "H": 0.50, "N": 0.45,
    "C": 0.44, "G": 0.30, "D": 0.22, "E": 0.20, "P": 0.10,
}
TAP_C_WEIGHTS: Dict[str, float] = {
    "F": 0.95, "Y": 0.92, "W": 0.90, "L": 0.88, "R": 0.86,
    "K": 0.82, "I": 0.80, "V": 0.78, "M": 0.76, "A": 0.65,
    "Q": 0.55, "H": 0.52, "T": 0.50, "S": 0.48, "C": 0.45,
    "N": 0.42, "G": 0.32, "P": 0.25, "D": 0.20, "E": 0.18,
}
TAP_N_WEIGHTS: Dict[str, float] = {
    "A": 0.72, "R": 0.80, "N": 0.55, "D": 0.30, "C": 0.50,
    "Q": 0.60, "E": 0.28, "G": 0.48, "H": 0.62, "I": 0.68,
    "L": 0.72, "K": 0.75, "M": 0.68, "F": 0.84, "P": 0.12,
    "S": 0.58, "T": 0.60, "W": 0.82, "Y": 0.84, "V": 0.70,
}


def score_ifng_th1_propensity(peptide: str) -> Tuple[float, str, str]:
    """Deterministic Th1/IFN-gamma propensity score based on residue and dipeptide composition."""
    clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", peptide.upper())
    if not clean:
        return 0.0, "Non-Inducer", "Low Th1/IFN-g propensity"
    mean_aa = sum(IFNG_AA_WEIGHTS.get(aa, 0.0) for aa in clean) / float(len(clean))
    if len(clean) >= 2:
        dipep_sum = 0.0
        for i in range(len(clean) - 1):
            dp = clean[i : i + 2]
            if dp in IFNG_ENRICHED_DIPEPS:
                dipep_sum += 0.08
            elif dp in IFNG_DEPLETED_DIPEPS:
                dipep_sum -= 0.08
        mean_dipep = dipep_sum / float(len(clean) - 1)
    else:
        mean_dipep = 0.0
    score = round(mean_aa + mean_dipep, 4)
    verdict = "Inducer" if score >= 0.0 else "Non-Inducer"
    if score >= 0.05:
        note = "Favorable Th1/IFN-g composition"
    elif score >= 0.0:
        note = "Borderline Th1/IFN-g composition"
    else:
        note = "Low Th1/IFN-g propensity"
    return score, verdict, note


def score_mhc1_processing(peptide: str) -> Tuple[float, float, str]:
    """Deterministic proteasomal cleavage (P1/P2) and TAP transport affinity (Peters et al. 2003) scores."""
    clean = re.sub(r"[^ACDEFGHIKLMNPQRSTVWY]", "", peptide.upper())
    if len(clean) < 3:
        return 0.0, 0.0, "Low"
    p1_c = PROTEASOME_P1_WEIGHTS.get(clean[-1], 0.50)
    p2_c = 0.20 if clean[-2] == "P" else 0.70
    proteasome_score = round((0.80 * p1_c) + (0.20 * p2_c), 4)

    p_c = TAP_C_WEIGHTS.get(clean[-1], 0.50)
    pos1 = TAP_N_WEIGHTS.get(clean[0], 0.50)
    pos2 = 0.08 if clean[1] == "P" else TAP_N_WEIGHTS.get(clean[1], 0.50)
    pos3 = 0.90 if clean[2] in {"F", "Y", "W"} else TAP_N_WEIGHTS.get(clean[2], 0.50)
    tap_score = round((0.45 * p_c) + (0.20 * pos1) + (0.20 * pos2) + (0.15 * pos3), 4)

    if proteasome_score >= 0.70 and tap_score >= 0.60:
        readiness = "High"
    elif proteasome_score >= 0.45 and tap_score >= 0.45:
        readiness = "Moderate"
    else:
        readiness = "Low"
    return proteasome_score, tap_score, readiness


def compute_conservancy_and_glyc(
    peptide: str,
    parent_count: int,
    off_target_human_matches: Sequence[str],
) -> Tuple[bool, str]:
    """Check N-glycosylation sequon overlap (N[^P][ST]) and emit deterministic conservancy/audit note."""
    overlaps_nglyc = bool(re.search(r"N[^P][ST]", peptide.upper()))
    if off_target_human_matches:
        base_note = f"Exact human off-target 9-mer match ({len(off_target_human_matches)} hits)"
    elif parent_count > 1:
        base_note = f"Conserved across {parent_count} target antigens"
    else:
        base_note = "Target-specific (0 off-target human 9-mer matches)"

    extras: List[str] = []
    if overlaps_nglyc:
        extras.append("N-glyc motif present")
    if re.search(r"(.)\1{3,}", peptide.upper()):
        extras.append("homopolymer run")
    if extras:
        return overlaps_nglyc, f"{base_note}; {'; '.join(extras)}"
    return overlaps_nglyc, base_note


def parse_external_scores_csv(
    ext_csv: Path,
) -> Dict[Tuple[str, str], Dict[str, Any]]:
    """Parse external scores keyed by (epitope_type, epitope).

    Keying by peptide alone applied one row to every class/parent sharing
    the sequence; duplicates silently last-won. Both are now errors (B-02).
    Rows without epitope_type keep the ("", peptide) key and are resolved
    against the expected set during validation.
    """
    if not ext_csv.exists():
        raise FileNotFoundError(f"External scores CSV not found: {ext_csv}")
    records: Dict[Tuple[str, str], Dict[str, Any]] = {}
    errors: List[str] = []
    with ext_csv.open("r", newline="", encoding="utf-8-sig") as fh:
        reader = csv.DictReader(fh)
        for lineno, row in enumerate(reader, start=2):
            pep = str(row.get("epitope") or row.get("peptide") or "").strip().upper()
            etype = str(row.get("epitope_type") or "").strip()
            if not pep:
                errors.append(f"line {lineno}: blank epitope")
                continue
            key = (etype, pep)
            if key in records:
                errors.append(f"duplicate external row for {etype or '?'}:{pep}")
                continue
            records[key] = dict(row)
    if errors:
        raise ValueError(
            "External screening ingest validation failed (fail-closed):\n  - "
            + "\n  - ".join(errors)
        )
    return records


# gate -> (score columns, verdict columns, method columns, threshold attr, direction)
_EXTERNAL_GATE_SPECS = {
    "allergenicity": (
        ("allergenicity_score", "allertop_score", "algpred_score"),
        ("allergenicity_status", "allertop_status", "allergen_verdict", "allergenicity_verdict"),
        ("allergenicity_method",), "algpred_threshold", "lt",
    ),
    "toxicity": (
        ("toxicity_score", "toxinpred_score", "toxin_score"),
        ("toxicity_status", "toxinpred_status", "toxin_verdict", "toxicity_verdict"),
        ("toxicity_method",), None, "lt",
    ),
    "antigenicity": (
        ("antigenicity_score", "vaxijen_score"),
        ("antigenicity_status", "vaxijen_status", "antigen_verdict", "antigenicity_verdict"),
        ("antigenicity_method",), "vaxijen_threshold", "ge",
    ),
}


def _ext_field(ext: Dict[str, Any], keys: Sequence[str]) -> str:
    lower = {str(k).strip().lower(): v for k, v in ext.items()}
    for k in keys:
        v = lower.get(k.lower())
        if v is not None and str(v).strip() and str(v).strip().lower() not in {"nan", "none", "null", "na", "-"}:
            return str(v).strip()
    return ""


def _external_gate(
    ext: Dict[str, Any], gate: str, *, algpred_threshold: float, vaxijen_threshold: float
) -> Tuple[Optional[str], Optional[float], str]:
    """Validated (status, score, method) for one external gate; raises on
    unrecognized verdicts and verdict/score contradictions (B-02)."""
    score_keys, verdict_keys, method_keys, thr_attr, direction = _EXTERNAL_GATE_SPECS[gate]
    if thr_attr == "algpred_threshold":
        threshold = algpred_threshold
    elif thr_attr == "vaxijen_threshold":
        # ANTIGENpro probability >=0.5 vs VaxiJen tumour >=0.4: the
        # named method decides; never mix the two score scales.
        threshold = resolve_antigenicity_threshold(
            _ext_field(ext, method_keys), _ext_field(ext, ("tools_used",)),
            vaxijen_threshold=vaxijen_threshold)
    else:
        threshold = resolve_toxin_threshold(
            f"{_ext_field(ext, method_keys)} {_ext_field(ext, ('tools_used',))}")
    status, score, err = derive_gate_status(
        gate,
        score_raw=_ext_field(ext, score_keys),
        verdict_raw=_ext_field(ext, verdict_keys),
        threshold=threshold,
        score_passes_when=direction,
    )
    if err:
        raise ValueError(err)
    return status, score, _ext_field(ext, method_keys)


def validate_external_map(
    epitopes: Sequence[UniqueEpitopeRow],
    external_map: Dict[Tuple[str, str], Dict[str, Any]],
    *,
    fill_missing_local: bool,
    algpred_threshold: float,
    vaxijen_threshold: float,
    top_for_external: int = 0,
) -> Dict[Tuple[str, str], Dict[str, Any]]:
    """Fail-closed ingest validation before any database download (B-02).

    Exact (epitope_type, epitope) ID-set equality against the exported set
    (all epitopes, or the declared --top-for-external subset), identity
    checks on length/parent_ids when present, and per-gate evidence checks:
    allergen/toxin evidence is required for every epitope and antigenicity
    evidence for Linear-B-cell epitopes, unless --fill-missing-local
    explicitly fills them locally. T-cell antigenicity is optional (KT/
    VaxiJen do not gate T cells) but validated when supplied. Returns the
    map re-keyed by exact (type, peptide).
    """
    if top_for_external and top_for_external > 0:
        expected_rows = [e for e in epitopes if e.class_rank_2_2a <= top_for_external]
    else:
        expected_rows = list(epitopes)
    expected = {(e.epitope_type, e.epitope.upper()): e for e in expected_rows}
    errors: List[str] = []
    resolved: Dict[Tuple[str, str], Dict[str, Any]] = {}
    received_keys: List[str] = []
    for (etype, pep), row in external_map.items():
        if etype:
            key = (etype, pep)
        else:
            matches = [k for k in expected if k[1] == pep]
            if len(matches) == 1:
                key = matches[0]
            elif len(matches) > 1:
                errors.append(
                    f"external row for {pep} has no epitope_type but matches "
                    f"multiple classes {[m[0] for m in matches]} (ambiguous identity)"
                )
                continue
            else:
                key = ("", pep)
        received_keys.append(f"{key[0]}|{key[1]}")
        if key in resolved:
            errors.append(f"duplicate external row for {key[0]}:{key[1]}")
            continue
        resolved[key] = row
    errors += validate_exact_id_set(
        [f"{t}|{p}" for t, p in expected],
        received_keys,
        label="external epitope screening CSV",
        allow_missing=fill_missing_local,
    )
    for key, e in expected.items():
        ext = resolved.get(key)
        if ext is None:
            continue
        got_len = _ext_field(ext, ("length",))
        if got_len:
            try:
                if int(float(got_len)) != e.length:
                    errors.append(f"{key[0]}:{key[1]}: length {got_len} != {e.length}")
            except ValueError:
                errors.append(f"{key[0]}:{key[1]}: non-numeric length '{got_len}'")
        got_parents = _ext_field(ext, ("parent_ids",))
        if got_parents:
            want = {p.strip().upper() for p in e.parent_ids}
            got = {p.strip().upper() for p in re.split(r"[;,]", got_parents) if p.strip()}
            if got != want:
                errors.append(
                    f"{key[0]}:{key[1]}: parent_ids {sorted(got)} != exported {sorted(want)}"
                )
        for gate in ("allergenicity", "toxicity", "antigenicity"):
            try:
                status, _score, _method = _external_gate(
                    ext, gate,
                    algpred_threshold=algpred_threshold,
                    vaxijen_threshold=vaxijen_threshold,
                )
            except ValueError as exc:
                errors.append(f"{key[0]}:{key[1]}: {exc}")
                continue
            required = gate in {"allergenicity", "toxicity"} or e.epitope_type == "Linear-B-cell"
            if status is None and required and not fill_missing_local:
                errors.append(
                    f"{key[0]}:{key[1]}: missing {gate} evidence (blank score "
                    "and verdict); supply external results or use --fill-missing-local"
                )
        _ifn_verdict, _ifn_score, _ifn_method, _ifn_err = (
            validate_ifnepitope_evidence(ext, e.epitope_type, e.epitope))
        if _ifn_err:
            errors.append(f"{key[0]}:{key[1]}: {_ifn_err}")
    if errors:
        raise ValueError(
            "External screening ingest validation failed (fail-closed, no "
            "outputs written):\n  - " + "\n  - ".join(errors)
        )
    return resolved


def _extract_spans_from_positions(raw_positions: str) -> List[Tuple[str, int, int]]:
    spans: List[Tuple[str, int, int]] = []
    if not raw_positions:
        return spans
    for m in re.finditer(r"([A-Z0-9]{6,10})[^:;]*:(\d+)-(\d+)", raw_positions, flags=re.IGNORECASE):
        s_pos, e_pos = int(m.group(2)), int(m.group(3))
        spans.append((m.group(1).upper(), min(s_pos, e_pos), max(s_pos, e_pos)))
    return spans


def _mark_cross_class_overlaps(items: Sequence[ScreenedEpitope]) -> None:
    """Marks epitopes passing Gates 1-4 that share >= 6-aa substring or coordinate overlap with another immune class."""
    passed = [s for s in items if s.overall_status == "PASS"]
    if len(passed) < 2:
        return
    kmers_cache: Dict[int, Set[str]] = {}
    spans_cache: Dict[int, List[Tuple[str, int, int]]] = {}
    for idx, s in enumerate(passed):
        pep = s.row.epitope.upper()
        kmers_cache[idx] = set(_extract_kmers(pep, 6)) if len(pep) >= 6 else {pep}
        spans_cache[idx] = _extract_spans_from_positions(s.row.parent_positions)

    for i, si in enumerate(passed):
        pi = si.row.epitope.upper()
        ki = kmers_cache[i]
        sp_i = spans_cache[i]
        for j, sj in enumerate(passed):
            if i == j or si.row.epitope_type == sj.row.epitope_type:
                continue
            pj = sj.row.epitope.upper()
            if pi in pj or pj in pi or bool(ki & kmers_cache[j]):
                si.cross_class_overlap = True
                break
            if sp_i and spans_cache[j]:
                for acc1, a1, b1 in sp_i:
                    for acc2, a2, b2 in spans_cache[j]:
                        if acc1 == acc2 and not (b1 < a2 or a1 > b2):
                            si.cross_class_overlap = True
                            break
                    if si.cross_class_overlap:
                        break
            if si.cross_class_overlap:
                break


def screen_epitopes(
    epitopes: Sequence[UniqueEpitopeRow],
    allergen_6mers: Dict[str, Set[str]],
    toxin_6mers: Dict[str, Set[str]],
    human_9mers: Dict[str, Set[str]],
    kt_threshold: float,
    vaxijen_threshold: float,
    algpred_threshold: float,
    external_map: Optional[Dict[str, Dict[str, Any]]],
    fill_missing_local: bool,
    weights: Tuple[float, float, float, float],
    human_exact_by_pep: Optional[Dict[str, Set[str]]] = None,
    human_near_by_pep: Optional[Dict[str, Set[str]]] = None,
    near_self_penalty: float = 0.15,
) -> Tuple[List[ScreenedEpitope], Set[str], Set[str], Set[str]]:
    screened_list: List[ScreenedEpitope] = []
    used_g1_methods: Set[str] = set()
    used_g2_methods: Set[str] = set()
    used_g4_methods: Set[str] = set()

    for row in epitopes:
        pep = row.epitope
        ext = (external_map.get((row.epitope_type, pep)) or external_map.get(("", pep)) or {}) if external_map is not None else {}

        # ------------------------------------------------------------------
        # GATE 1: ALLERGENICITY (Fast Local 6-mer Pre-Screen or External)
        # ------------------------------------------------------------------
        allergen_method = "FAO/WHO UniProtKB KW-0020 (6-mer exact pre-screen)"
        allergen_score: Optional[float] = None
        allergen_match = ""
        allergen_status: Optional[str] = None

        if external_map is not None:
            allergen_status, allergen_score, _am = _external_gate(
                ext, "allergenicity",
                algpred_threshold=algpred_threshold,
                vaxijen_threshold=vaxijen_threshold,
            )
            if allergen_status is not None:
                allergen_method = _am or "External Server (AllerTOP/AlgPred)"
                allergen_match = str(ext.get("allergenicity_match") or "").strip()

        if allergen_status is None:
            if external_map is not None and not fill_missing_local:
                raise ValueError(
                    f"Missing allergenicity_status/score for epitope '{pep}' in external CSV. "
                    f"Provide values or pass --fill-missing-local."
                )
            hits_a: Set[str] = set()
            for km in _extract_kmers(pep, 7):
                if len(km) >= 7 and km in allergen_6mers:
                    hits_a.update(allergen_6mers[km])
            allergen_score = float(len(hits_a))
            if hits_a:
                # B-03: allergenicity is MOST relevant to B-cell/antibody
                # epitopes (IgE-mediated allergy). Downgrading B-cell hits
                # to CAUTION was immunologically backwards and let them
                # overall PASS into shortlisting/construct assembly.
                allergen_status = "FAIL"
                sorted_a = sorted(hits_a)
                allergen_match = ";".join(sorted_a[:5]) + (f"+{len(sorted_a)-5}" if len(sorted_a) > 5 else "")
            else:
                allergen_status = "PASS"

        used_g1_methods.add(allergen_method)

        # ------------------------------------------------------------------
        # GATE 2: TOXICITY (Fast Local 6-mer Pre-Screen or External)
        # ------------------------------------------------------------------
        toxin_method = "UniProtKB Reviewed Toxins KW-0800 (6-mer exact pre-screen)"
        toxin_score: Optional[float] = None
        toxin_match = ""
        toxin_status: Optional[str] = None

        if external_map is not None:
            toxin_status, toxin_score, _tm = _external_gate(
                ext, "toxicity",
                algpred_threshold=algpred_threshold,
                vaxijen_threshold=vaxijen_threshold,
            )
            if toxin_status is not None:
                toxin_method = _tm or "External Server (ToxinPred)"
                toxin_match = str(ext.get("toxicity_match") or "").strip()

        if toxin_status is None:
            if external_map is not None and not fill_missing_local:
                raise ValueError(
                    f"Missing toxicity_status/score for epitope '{pep}' in external CSV. "
                    f"Provide values or pass --fill-missing-local."
                )
            hits_t: Set[str] = set()
            for km in _extract_kmers(pep, 7):
                if len(km) >= 7 and km in toxin_6mers:
                    hits_t.update(toxin_6mers[km])
            toxin_score = float(len(hits_t))
            if hits_t:
                # B-03: same fail-closed rule for toxin matches on B-cell
                # epitopes -- no CAUTION downgrade, no overall PASS.
                toxin_status = "FAIL"
                sorted_t = sorted(hits_t)
                toxin_match = ";".join(sorted_t[:5]) + (f"+{len(sorted_t)-5}" if len(sorted_t) > 5 else "")
            else:
                toxin_status = "PASS"

        used_g2_methods.add(toxin_method)

        # ------------------------------------------------------------------
        # GATE 3: HUMAN OFF-TARGET PROTEOME MIMICRY (Exact 9/9 FAIL + Near-Self 5-mer CAUTION)
        # ------------------------------------------------------------------
        parent_acc_set = set(row.parent_accessions)
        if human_exact_by_pep is not None:
            off_target_hits = set(human_exact_by_pep.get(pep.upper(), set()))
        else:
            off_target_hits = set()
            for km in _extract_kmers(pep, 9):
                if km in human_9mers:
                    for match_tag in human_9mers[km]:
                        match_acc = match_tag.split("|")[0].upper()
                        if match_acc not in parent_acc_set:
                            off_target_hits.add(match_tag)

        near_hits = set(human_near_by_pep.get(pep.upper(), set())) if human_near_by_pep is not None else set()
        sorted_off_targets = sorted(off_target_hits)
        sorted_near_hits = sorted(near_hits)

        if sorted_off_targets:
            mimicry_status = "FAIL"
        elif sorted_near_hits:
            mimicry_status = "NEAR_SELF_CAUTION"
        else:
            mimicry_status = "PASS"
        mimicry_method = "UniProtKB Human Swiss-Prot 9606 (9-mer exact + >=8/9 or P3-P8 6-mer core scan, parent-excluded)"

        # ------------------------------------------------------------------
        # GATE 4: CLASS-SPECIFIC IMMUNOGENICITY / B-CELL ANTIGENICITY (BIO-S2-05)
        # Kolaskar-Tongaonkar is NEVER a gate or ranking weight for MHC-I or MHC-II.
        # ------------------------------------------------------------------
        kt_info = compute_kolaskar_tongaonkar_score(pep)
        calis_score: Optional[float] = compute_calis_mhc1_immunogenicity(pep) if row.epitope_type == "MHC-I" else None
        antigen_method = ""
        antigen_score: Optional[float] = None
        antigen_status: Optional[str] = None

        if external_map is not None:
            ext_ag_status, ext_ag_sc, ext_ag_method = _external_gate(
                ext, "antigenicity",
                algpred_threshold=algpred_threshold,
                vaxijen_threshold=vaxijen_threshold,
            )
        else:
            ext_ag_status, ext_ag_sc, ext_ag_method = None, None, ""

        if row.epitope_type in {"MHC-I", "MHC-II"}:
            # T-cell epitopes: NOT gated by Kolaskar-Tongaonkar/VaxiJen.
            # Supplied external evidence is validated (contradictions and
            # garbage verdicts raise, B-02); absent evidence is labelled
            # NOT_GATED rather than a fabricated PASS.
            if ext_ag_status is not None:
                antigen_status = ext_ag_status
                antigen_score = ext_ag_sc if ext_ag_sc is not None else (calis_score if calis_score is not None else round(row.mean_score, 4))
                antigen_method = ext_ag_method or "External VaxiJen/IEDB T-cell (KT not gated)"
            else:
                antigen_status = "NOT_GATED"
                if row.epitope_type == "MHC-I":
                    antigen_score = calis_score
                    antigen_method = "Calis 2013 P4-P8 Class-I Immunogenicity (PMID:24204222; KT informational only)"
                else:
                    cutoff_ii = row.threshold_2_2a or 10.0
                    min_r_ii = row.min_percentile_rank if row.min_percentile_rank is not None else cutoff_ii
                    antigen_score = round(max(0.0, 1.0 - (min_r_ii / max(1e-6, cutoff_ii))), 4)
                    antigen_method = "NetMHCIIpan Rank+Breadth (KT informational only)"
        else:
            # Linear B-cell: retain BepiPred-3.0 / Kolaskar-Tongaonkar / VaxiJen Gate 4
            antigen_method = f"Kolaskar-Tongaonkar 1990 LBL Surface Propensity (cutoff>={kt_threshold})"
            if external_map is not None and ext_ag_status is not None:
                antigen_status = ext_ag_status
                antigen_method = ext_ag_method or f"External Server (VaxiJen v2.0 LBL, cutoff>={vaxijen_threshold})"
                antigen_score = ext_ag_sc
            if antigen_status is None:
                if external_map is not None and not fill_missing_local:
                    raise ValueError(
                        f"Missing antigenicity_score/status for LBL epitope '{pep}' in external CSV. "
                        f"Provide values or pass --fill-missing-local."
                    )
                antigen_score = kt_info
                antigen_status = "PASS" if kt_info >= kt_threshold else "FAIL"

        used_g4_methods.add(antigen_method)

        # ------------------------------------------------------------------
        # SEQUENTIAL WATERFALL GATE ATTRIBUTION (Gate 1 -> Gate 2 -> Gate 3 -> Gate 4)
        # ------------------------------------------------------------------
        if allergen_status == "FAIL":
            failed_gate = "GATE1_ALLERGEN"
        elif toxin_status == "FAIL":
            failed_gate = "GATE2_TOXIN"
        elif mimicry_status == "FAIL":
            failed_gate = "GATE3_HUMAN_MIMICRY"
        elif antigen_status == "FAIL":
            failed_gate = "GATE4_ANTIGENICITY"
        else:
            failed_gate = "NONE"

        overall_status = "PASS" if failed_gate == "NONE" else "FAIL"

        ifng_score: Optional[float] = None
        ifng_verdict = ""
        th1_bias_note = ""
        proteasome_score: Optional[float] = None
        tap_score: Optional[float] = None
        processing_readiness = ""
        ifnepitope_verdict = "NOT_EVALUATED" if row.epitope_type == "MHC-II" else ""
        ifnepitope_score: Optional[float] = None
        ifnepitope_method = ""
        if external_map is not None:
            _v, _s, _m, _err = validate_ifnepitope_evidence(
                ext, row.epitope_type, pep)
            if _err:
                raise ValueError(f"{row.epitope_type}:{pep}: {_err}")
            ifnepitope_verdict, ifnepitope_score, ifnepitope_method = _v, _s, _m
            if row.epitope_type != "MHC-II":
                ifnepitope_verdict = ""
        if row.epitope_type == "MHC-II":
            ifng_score, ifng_verdict, th1_bias_note = score_ifng_th1_propensity(pep)
        elif row.epitope_type == "MHC-I":
            proteasome_score, tap_score, processing_readiness = score_mhc1_processing(pep)
        overlaps_nglyc, conservancy_note = compute_conservancy_and_glyc(
            pep, row.parent_count, sorted_off_targets
        )
        if sorted_near_hits and not sorted_off_targets:
            conservancy_note = f"NEAR_SELF_CAUTION ({len(sorted_near_hits)} >=8/9 or P4-P8 hits); {conservancy_note}"

        screened_list.append(
            ScreenedEpitope(
                row=row,
                allergenicity_method=allergen_method,
                allergenicity_score=allergen_score,
                allergenicity_match=allergen_match,
                allergenicity_status=allergen_status,
                toxicity_method=toxin_method,
                toxicity_score=toxin_score,
                toxicity_match=toxin_match,
                toxicity_status=toxin_status,
                mimicry_method=mimicry_method,
                off_target_human_matches=sorted_off_targets,
                mimicry_status=mimicry_status,
                antigenicity_method=antigen_method,
                antigenicity_score=antigen_score,
                antigenicity_status=antigen_status,
                failed_gate=failed_gate,
                overall_status=overall_status,
                calis_immunogenicity=calis_score,
                kt_propensity_info=kt_info,
                near_self_matches=sorted_near_hits,
                ifng_score=ifng_score,
                ifng_verdict=ifng_verdict,
                th1_bias_note=th1_bias_note,
                ifnepitope_verdict=ifnepitope_verdict,
                ifnepitope_score=ifnepitope_score,
                ifnepitope_method=ifnepitope_method,
                proteasome_score=proteasome_score,
                tap_score=tap_score,
                processing_readiness=processing_readiness,
                overlaps_nglyc_motif=overlaps_nglyc,
                conservancy_note=conservancy_note,
            )
        )

    # ----------------------------------------------------------------------
    # CLASS-SPECIFIC RANKING OF PASSED CANDIDATES ONLY (Gates 1-4 Passed)
    # ----------------------------------------------------------------------
    _mark_cross_class_overlaps(screened_list)
    passed_items = [s for s in screened_list if s.overall_status == "PASS"]

    if passed_items:
        bcell_passed = [s for s in passed_items if s.row.epitope_type == "Linear-B-cell"]
        bc_scores = [s.row.mean_score for s in bcell_passed]
        bc_min = min(bc_scores) if bc_scores else 0.0
        bc_max = max(bc_scores) if bc_scores else 1.0
        bc_span = max(1e-6, bc_max - bc_min)

        kt_vals = [s.kt_propensity_info for s in bcell_passed if s.kt_propensity_info is not None]
        kt_min = min(kt_vals) if kt_vals else 0.85
        kt_max = max(kt_vals) if kt_vals else 1.25
        kt_span = max(1e-6, kt_max - kt_min)

        for s in passed_items:
            overlap_bonus = 1.0 if s.cross_class_overlap else 0.0

            if s.row.epitope_type == "MHC-I":
                # CTL: 0.50 Binding percentile/EL + 0.25 Calis P4-P8 + 0.15 Allele breadth + 0.10 Cross-class overlap
                cutoff = s.row.threshold_2_2a or 1.0
                if s.row.min_percentile_rank is not None:
                    norm_bind = max(0.0, min(1.0, 1.0 - (s.row.min_percentile_rank / max(1e-6, cutoff))))
                else:
                    norm_bind = max(0.0, min(1.0, s.row.mean_score))
                norm_calis = s.calis_immunogenicity if s.calis_immunogenicity is not None else compute_calis_mhc1_immunogenicity(s.row.epitope)
                norm_breadth = max(0.0, min(1.0, s.row.allele_panel_coverage_pct / 100.0))
                score = (0.50 * norm_bind) + (0.25 * norm_calis) + (0.15 * norm_breadth) + (0.10 * overlap_bonus)

            elif s.row.epitope_type == "MHC-II":
                # HTL: 0.55 Binding percentile rank + 0.25 HLA-DRB1/DP/DQ breadth + 0.20 Cross-class overlap
                cutoff = s.row.threshold_2_2a or 10.0
                if s.row.min_percentile_rank is not None:
                    norm_bind = max(0.0, min(1.0, 1.0 - (s.row.min_percentile_rank / max(1e-6, cutoff))))
                else:
                    norm_bind = max(0.0, min(1.0, s.row.mean_score))
                norm_breadth = max(0.0, min(1.0, s.row.allele_panel_coverage_pct / 100.0))
                score = (0.55 * norm_bind) + (0.25 * norm_breadth) + (0.20 * overlap_bonus)

            else:
                # LBL: 0.60 BepiPred/KT surface propensity + 0.40 Accessibility/Length quality
                norm_bepi = 1.0 if bc_max == bc_min else max(0.0, min(1.0, (s.row.mean_score - bc_min) / bc_span))
                kt_v = s.kt_propensity_info if s.kt_propensity_info is not None else 1.0
                norm_kt = 1.0 if kt_max == kt_min else max(0.0, min(1.0, (kt_v - kt_min) / kt_span))
                surface_prop = (0.50 * norm_bepi) + (0.50 * norm_kt)

                elen = max(1, s.row.length)
                if 12 <= elen <= 20:
                    len_qual = 1.0
                elif elen < 12:
                    len_qual = max(0.3, elen / 12.0)
                else:
                    len_qual = max(0.4, 1.0 - ((elen - 20) / 30.0))
                glyc_mult = 0.75 if s.overlaps_nglyc_motif else 1.0
                access_qual = max(0.0, min(1.0, len_qual * glyc_mult))
                score = (0.60 * surface_prop) + (0.40 * access_qual)

            if s.mimicry_status == "NEAR_SELF_CAUTION":
                score = max(0.0, score - max(0.0, near_self_penalty))

            s.final_priority_score = round(score, 6)

    type_order = {"MHC-I": 0, "MHC-II": 1, "Linear-B-cell": 2}
    screened_list.sort(
        key=lambda s: (
            0 if s.overall_status == "PASS" else 1,
            type_order.get(s.row.epitope_type, 9),
            -s.final_priority_score,
            -(s.antigenicity_score if s.antigenicity_score is not None else -999.0),
            -s.row.bound_alleles_count,
            s.row.epitope,
        )
    )

    class_rank_counter: Dict[str, int] = defaultdict(int)
    for s in screened_list:
        if s.overall_status == "PASS":
            class_rank_counter[s.row.epitope_type] += 1
            s.final_class_rank = class_rank_counter[s.row.epitope_type]

    return screened_list, used_g1_methods, used_g2_methods, used_g4_methods


def compute_waterfall_summary(
    screened: Sequence[ScreenedEpitope],
) -> List[Dict[str, Any]]:
    """
    Builds per-protein x per-class sequential 4-gate attrition waterfall rows.
    If an epitope maps to multiple parent proteins, it is counted under each parent protein.
    """
    classes = ["MHC-I", "MHC-II", "Linear-B-cell"]
    protein_meta: Dict[str, Tuple[str, str]] = {}
    counts: Dict[Tuple[str, str], Dict[str, int]] = defaultdict(lambda: defaultdict(int))

    for s in screened:
        etype = s.row.epitope_type
        for pid, acc, gene in zip(s.row.parent_ids, s.row.parent_accessions, s.row.parent_genes):
            protein_meta[pid] = (acc, gene)
            c = counts[(pid, etype)]
            c["input_unique"] += 1
            if s.failed_gate == "GATE1_ALLERGEN":
                c["gate1_allergen_fail"] += 1
            elif s.failed_gate == "GATE2_TOXIN":
                c["gate2_toxin_fail"] += 1
            elif s.failed_gate == "GATE3_HUMAN_MIMICRY":
                c["gate3_mimicry_fail"] += 1
            elif s.failed_gate == "GATE4_ANTIGENICITY":
                c["gate4_antigenicity_fail"] += 1
            else:
                c["final_passed"] += 1

    waterfall_rows: List[Dict[str, Any]] = []
    for pid in sorted(protein_meta.keys()):
        acc, gene = protein_meta[pid]
        for etype in classes:
            c = counts[(pid, etype)]
            inp = c["input_unique"]
            g1_fail = c["gate1_allergen_fail"]
            after_g1 = inp - g1_fail
            g2_fail = c["gate2_toxin_fail"]
            after_g2 = after_g1 - g2_fail
            g3_fail = c["gate3_mimicry_fail"]
            after_g3 = after_g2 - g3_fail
            g4_fail = c["gate4_antigenicity_fail"]
            passed = c["final_passed"]
            pass_rate = round((passed / inp) * 100.0, 2) if inp > 0 else 0.0

            waterfall_rows.append(
                {
                    "parent_id": pid,
                    "uniprot_accession": acc,
                    "gene_symbol": gene,
                    "epitope_type": etype,
                    "input_unique_epitopes": inp,
                    "gate1_allergen_fail": g1_fail,
                    "after_gate1_non_allergen": after_g1,
                    "gate2_toxin_fail": g2_fail,
                    "after_gate2_non_toxin": after_g2,
                    "gate3_human_mimicry_fail": g3_fail,
                    "after_gate3_no_human_mimicry": after_g3,
                    "gate4_low_antigenicity_fail": g4_fail,
                    "final_safe_antigenic_passed": passed,
                    "pass_rate_pct": pass_rate,
                }
            )
    return waterfall_rows


def write_screening_csv(
    path: Path,
    items: Sequence[ScreenedEpitope],
    passed_only: bool = False,
) -> None:
    fieldnames = [
        "final_class_rank",
        "overall_status",
        "failed_gate",
        "epitope_type",
        "epitope",
        "length",
        "parent_count",
        "parent_ids",
        "gene_symbols",
        "parent_positions",
        "bound_alleles_count",
        "allele_panel_coverage_pct",
        "bound_alleles",
        "min_percentile_rank",
        "mean_percentile_rank",
        "mean_binding_or_bepipred_score",
        "allergenicity_status",
        "allergenicity_score",
        "allergenicity_match",
        "allergenicity_method",
        "toxicity_status",
        "toxicity_score",
        "toxicity_match",
        "toxicity_method",
        "mimicry_status",
        "off_target_human_matches_count",
        "off_target_human_matches",
        "near_self_matches_count",
        "near_self_matches",
        "mimicry_method",
        "antigenicity_status",
        "antigenicity_score",
        "antigenicity_method",
        "calis_immunogenicity",
        "kt_propensity_info",
        "cross_class_overlap",
        "final_priority_score",
        "step2_2a_class_rank",
        "predictor",
        "ifng_score",
        "ifng_verdict",
        "th1_bias_note",
        "ifnepitope_verdict",
        "ifnepitope_score",
        "ifnepitope_method",
        "proteasome_score",
        "tap_score",
        "processing_readiness",
        "overlaps_nglyc_motif",
        "conservancy_note",
    ]
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for s in items:
            if passed_only and s.overall_status != "PASS":
                continue
            r = s.row
            writer.writerow(
                {
                    "final_class_rank": s.final_class_rank if s.overall_status == "PASS" else "",
                    "overall_status": s.overall_status,
                    "failed_gate": s.failed_gate,
                    "epitope_type": r.epitope_type,
                    "epitope": r.epitope,
                    "length": r.length,
                    "parent_count": r.parent_count,
                    "parent_ids": ";".join(r.parent_ids),
                    "gene_symbols": ";".join(r.parent_genes),
                    "parent_positions": r.parent_positions,
                    "bound_alleles_count": r.bound_alleles_count,
                    "allele_panel_coverage_pct": r.allele_panel_coverage_pct,
                    "bound_alleles": r.bound_alleles,
                    "min_percentile_rank": r.min_percentile_rank if r.min_percentile_rank is not None else "",
                    "mean_percentile_rank": r.mean_percentile_rank if r.mean_percentile_rank is not None else "",
                    "mean_binding_or_bepipred_score": r.mean_score,
                    "allergenicity_status": s.allergenicity_status,
                    "allergenicity_score": s.allergenicity_score if s.allergenicity_score is not None else "",
                    "allergenicity_match": s.allergenicity_match,
                    "allergenicity_method": s.allergenicity_method,
                    "toxicity_status": s.toxicity_status,
                    "toxicity_score": s.toxicity_score if s.toxicity_score is not None else "",
                    "toxicity_match": s.toxicity_match,
                    "toxicity_method": s.toxicity_method,
                    "mimicry_status": s.mimicry_status,
                    "off_target_human_matches_count": len(s.off_target_human_matches),
                    "off_target_human_matches": ";".join(s.off_target_human_matches[:10]),
                    "near_self_matches_count": len(s.near_self_matches or []),
                    "near_self_matches": ";".join((s.near_self_matches or [])[:10]),
                    "mimicry_method": s.mimicry_method,
                    "antigenicity_status": s.antigenicity_status,
                    "antigenicity_score": s.antigenicity_score if s.antigenicity_score is not None else "",
                    "antigenicity_method": s.antigenicity_method,
                    "calis_immunogenicity": s.calis_immunogenicity if s.calis_immunogenicity is not None else "",
                    "kt_propensity_info": s.kt_propensity_info if s.kt_propensity_info is not None else "",
                    "cross_class_overlap": s.cross_class_overlap,
                    "final_priority_score": s.final_priority_score if s.overall_status == "PASS" else "",
                    "step2_2a_class_rank": r.class_rank_2_2a,
                    "predictor": r.predictor,
                    "ifng_score": s.ifng_score if s.ifng_score is not None else "",
                    "ifng_verdict": s.ifng_verdict,
                    "th1_bias_note": s.th1_bias_note,
                    "ifnepitope_verdict": s.ifnepitope_verdict,
                    "ifnepitope_score": s.ifnepitope_score if s.ifnepitope_score is not None else "",
                    "ifnepitope_method": s.ifnepitope_method,
                    "proteasome_score": s.proteasome_score if s.proteasome_score is not None else "",
                    "tap_score": s.tap_score if s.tap_score is not None else "",
                    "processing_readiness": s.processing_readiness,
                    "overlaps_nglyc_motif": s.overlaps_nglyc_motif,
                    "conservancy_note": s.conservancy_note,
                }
            )


def write_waterfall_csv(path: Path, waterfall_rows: Sequence[Dict[str, Any]]) -> None:
    if not waterfall_rows:
        return
    fieldnames = list(waterfall_rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in waterfall_rows:
            writer.writerow(row)


def write_passed_fasta(path: Path, items: Sequence[ScreenedEpitope]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for s in items:
            if s.overall_status != "PASS":
                continue
            r = s.row
            genes_tag = ",".join(r.parent_genes[:3])
            if len(r.parent_genes) > 3:
                genes_tag += f"+{len(r.parent_genes) - 3}"
            ag_str = f"{s.antigenicity_score:.4f}" if s.antigenicity_score is not None else "NA"
            header = (
                f">{r.epitope_type}_rank{s.final_class_rank}|{r.epitope}"
                f"|genes={genes_tag}|alleles={r.bound_alleles_count}"
                f"|antigenicity={ag_str}|priority={s.final_priority_score:.4f}"
            )
            fh.write(f"{header}\n{r.epitope}\n")


def export_external_template(
    tables_dir: Path,
    seqs_dir: Path,
    epitopes: Sequence[UniqueEpitopeRow],
    top_n: int,
) -> Tuple[Path, Path]:
    if top_n and top_n > 0:
        selected = [e for e in epitopes if e.class_rank_2_2a <= top_n]
    else:
        selected = list(epitopes)

    template_csv = tables_dir / "step2_2b_external_template.csv"
    export_fasta = seqs_dir / "step2_2b_for_external_servers.fasta"

    fieldnames = [
        "epitope_type",
        "epitope",
        "length",
        "parent_ids",
        "gene_symbols",
        "allergenicity_score",
        "allergenicity_status",
        "allergenicity_method",
        "toxicity_score",
        "toxicity_status",
        "toxicity_method",
        "antigenicity_score",
        "antigenicity_status",
        "antigenicity_method",
        "ifnepitope_score",
        "ifnepitope_verdict",
        "ifnepitope_method",
        "tools_used",
    ]
    with template_csv.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for e in selected:
            writer.writerow(
                {
                    "epitope_type": e.epitope_type,
                    "epitope": e.epitope,
                    "length": e.length,
                    "parent_ids": ";".join(e.parent_ids),
                    "gene_symbols": ";".join(e.parent_genes),
                    "allergenicity_score": "",
                    "allergenicity_status": "",
                    "allergenicity_method": "",
                    "toxicity_score": "",
                    "toxicity_status": "",
                    "toxicity_method": "",
                    "antigenicity_score": "",
                    "antigenicity_status": "",
                    "antigenicity_method": "",
                    "ifnepitope_score": "",
                    "ifnepitope_verdict": "",
                    "ifnepitope_method": "",
                    "tools_used": "",
                }
            )

    with export_fasta.open("w", encoding="utf-8") as fh:
        for e in selected:
            fh.write(f">{e.epitope_type}_rank{e.class_rank_2_2a}|{e.epitope}\n{e.epitope}\n")

    return template_csv, export_fasta


def generate_screening_figure(
    fig_path: Path,
    screened: Sequence[ScreenedEpitope],
) -> None:
    if plt is None:
        return

    classes = ["MHC-I", "MHC-II", "Linear-B-cell"]
    labels = ["MHC-I\n(CD8+)", "MHC-II\n(CD4+)", "Linear B-Cell\n(Humoral)"]

    inp_counts = [sum(1 for s in screened if s.row.epitope_type == c) for c in classes]
    g1_pass = [sum(1 for s in screened if s.row.epitope_type == c and s.failed_gate != "GATE1_ALLERGEN") for c in classes]
    g2_pass = [
        sum(
            1
            for s in screened
            if s.row.epitope_type == c and s.failed_gate not in {"GATE1_ALLERGEN", "GATE2_TOXIN"}
        )
        for c in classes
    ]
    g3_pass = [
        sum(
            1
            for s in screened
            if s.row.epitope_type == c
            and s.failed_gate not in {"GATE1_ALLERGEN", "GATE2_TOXIN", "GATE3_HUMAN_MIMICRY"}
        )
        for c in classes
    ]
    g4_pass = [sum(1 for s in screened if s.row.epitope_type == c and s.overall_status == "PASS") for c in classes]

    fig, axes = plt.subplots(1, 2, figsize=(13.0, 5.2), dpi=160)

    x = [0, 1, 2]
    w = 0.16
    axes[0].bar([i - 2 * w for i in x], inp_counts, width=w, label="Input Unique (2.2a)", color="#94a3b8")
    axes[0].bar([i - w for i in x], g1_pass, width=w, label="Gate 1: Non-Allergen", color="#60a5fa")
    axes[0].bar([i for i in x], g2_pass, width=w, label="Gate 2: Non-Toxin", color="#34d399")
    axes[0].bar([i + w for i in x], g3_pass, width=w, label="Gate 3: No Human Mimicry", color="#fbbf24")
    axes[0].bar([i + 2 * w for i in x], g4_pass, width=w, label="Gate 4: Antigenic PASS", color="#0f766e")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels)
    axes[0].set_ylabel("Unique Epitope Count")
    axes[0].set_title("A. Sequential 4-Gate Screening Attrition Waterfall")
    axes[0].legend(frameon=False, fontsize=8.0)
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Panel B: Top 4 MHC-I + Top 4 MHC-II + Top 2 Linear B-cell passed epitopes by Final Priority Score
    top_i = [s for s in screened if s.overall_status == "PASS" and s.row.epitope_type == "MHC-I"][:4]
    top_ii = [s for s in screened if s.overall_status == "PASS" and s.row.epitope_type == "MHC-II"][:4]
    top_b = [s for s in screened if s.overall_status == "PASS" and s.row.epitope_type == "Linear-B-cell"][:2]
    top_all = [*top_i, *top_ii, *top_b]

    if top_all:
        top_rev = list(reversed(top_all))
        y_labels = [f"{s.row.epitope} ({s.row.epitope_type})" for s in top_rev]
        scores = [s.final_priority_score for s in top_rev]
        color_map = {"MHC-I": "#0f766e", "MHC-II": "#b45309", "Linear-B-cell": "#1d4ed8"}
        bar_colors = [color_map.get(s.row.epitope_type, "#334155") for s in top_rev]
        axes[1].barh(y_labels, scores, color=bar_colors)
        axes[1].set_xlabel("Class-Specific Composite Priority Score")
        axes[1].set_title("B. Top Safe Candidates Across Classes")
        axes[1].grid(axis="x", linestyle="--", alpha=0.35)
    else:
        axes[1].text(0.5, 0.5, "No candidates passed all 4 screening gates", ha="center", va="center")
        axes[1].set_axis_off()

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
    screened: Sequence[ScreenedEpitope],
) -> None:
    c = metrics_payload["counts"]
    p = metrics_payload["parameters"]
    w = metrics_payload["ranking_weights"]

    def _top_passed(kind: str, n: int = 3) -> str:
        subset = [s for s in screened if s.overall_status == "PASS" and s.row.epitope_type == kind][:n]
        if not subset:
            return "  - No candidates passed all 4 gates."
        lines: List[str] = []
        for s in subset:
            r = s.row
            genes = ",".join(r.parent_genes)
            ag_s = f"{s.antigenicity_score:.4f}" if s.antigenicity_score is not None else "NA"
            if kind == "Linear-B-cell":
                detail = f"antigenicity {ag_s}, BepiPred {r.mean_score:.4f}, priority {s.final_priority_score:.4f}"
            else:
                detail = (
                    f"antigenicity {ag_s}, {r.bound_alleles_count} alleles, "
                    f"min rank {r.min_percentile_rank}, priority {s.final_priority_score:.4f}"
                )
            lines.append(f"  - Rank {s.final_class_rank}: `{r.epitope}` ({genes}; {detail}).")
        return "\n".join(lines)

    sc = metrics_payload.get("sequence_scoring_summary", {})
    md_text = f"""# Step 2.2b: Sequential 4-Gate Epitope Screening & Class-Specific Ranking

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`); evaluated **{c['input_unique_epitopes']:,}** unique epitopes from Step 2.2a.
- **Screening Mode:** `{p['screening_mode']}`.
- **Pre-Screen Scope Note:** {metrics_payload.get('allergen_toxin_disclaimer', '')}
- **Sequential 4-Gate Attrition Waterfall:**
  1. **Gate 1 - Allergenicity (`{p['gate1_engine']}`):** Failed **{c['gate1_allergen_failed']:,}** -> Remaining Non-Allergen: **{c['after_gate1_non_allergen']:,}**.
  2. **Gate 2 - Toxicity (`{p['gate2_engine']}`):** Failed **{c['gate2_toxin_failed']:,}** -> Remaining Non-Toxin: **{c['after_gate2_non_toxin']:,}**.
  3. **Gate 3 - Human Off-Target Proteome Mimicry (`{p['gate3_engine']}`):** Exact 9-mer Failed **{c['gate3_human_mimicry_failed']:,}** | Near-Self Caution (`>=8/9` or P4-P8 core) **{c.get('gate3_near_self_caution_count', 0):,}** -> Remaining Off-Target-Safe: **{c['after_gate3_no_human_mimicry']:,}**.
  4. **Gate 4 - Class-Specific Immunogenicity / B-Cell Antigenicity (`{p['gate4_engine']}`):** Failed **{c['gate4_low_antigenicity_failed']:,}** (Kolaskar-Tongaonkar applied strictly to Linear B-cell only, never T-cell) -> **Final Safe Passed: {c['final_passed_total']:,}** (**MHC-I: {c['final_passed_mhc_i']:,}**, **MHC-II: {c['final_passed_mhc_ii']:,}**, **Linear B-Cell: {c['final_passed_bcell']:,}**).
- **External IFNepitope IFN-gamma Filter (Passed HTL/MHC-II only):** POSITIVE **{sc.get('passed_mhc_ii_ifnepitope_positive', 0):,}**, NEGATIVE **{sc.get('passed_mhc_ii_ifnepitope_negative', 0):,}**, NOT_EVALUATED **{sc.get('passed_mhc_ii_ifnepitope_not_evaluated', 0):,}**. Only a POSITIVE supports an external IFN-gamma-inducer claim; NEGATIVE contradicts a local `ifng_verdict=Inducer`, and NOT_EVALUATED means the researcher still needs to run IFNepitope (hybrid/main) on the HTL epitopes -- never assumed inducer. The local IFN-g annotation below is a preliminary composition heuristic only.
- **Local Sequence Quality Annotations (Passed Candidates, preliminary):** MHC-II local IFN-g Inducers **{sc.get('passed_mhc_ii_ifng_inducers', 0):,}** ({sc.get('passed_mhc_ii_ifng_inducer_pct', 0.0)}%); MHC-I High Processing Readiness **{sc.get('passed_mhc_i_high_processing', 0):,}** ({sc.get('passed_mhc_i_high_processing_pct', 0.0)}%); N-glycosylation (`N[^P][ST]`) motif overlap **{sc.get('passed_nglyc_overlap_count', 0):,}** ({sc.get('passed_nglyc_overlap_pct', 0.0)}%).
- **Class-Specific Ranking Policy:** CTL (`0.50` Binding + `0.25` Calis P4-P8 + `0.15` Allele Breadth + `0.10` Cross-Class Overlap); HTL (`0.55` Binding + `0.25` Allele Breadth + `0.20` Cross-Class Overlap); LBL (`0.60` BepiPred/KT + `0.40` Accessibility/Length). `parent_breadth` is informational only (weight `0.0` - no paralog cross-reactivity reward). Near-self penalty: `-{p.get('near_self_penalty', 0.15)}`.

## Top Safe & Antigenic Candidates

### MHC-I / CTL
{_top_passed('MHC-I')}

### MHC-II / HTL
{_top_passed('MHC-II')}

### Linear B-Cell
{_top_passed('Linear-B-cell')}

## Output Files (Handoff to Step 2.2c)

- Per-protein × per-class attrition waterfall: `tables/step2_2b_screening_waterfall.csv`
- Passed safe & antigenic epitopes (ranked): `tables/step2_2b_epitope_screening_passed.csv`
- Full screening audit table (all {c['input_unique_epitopes']:,} epitopes): `tables/step2_2b_epitope_screening_raw.csv`
- Passed epitopes FASTA: `sequences/step2_2b_screened_epitopes.fasta`
- Summary figure: `figures/step2_2b_epitope_screening.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.2b: Sequential 4-gate epitope screening (Allergenicity -> Toxicity -> Human Off-Target Mimicry -> Antigenicity) & ranking.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument(
        "--run-dir",
        required=True,
        help="Active run directory (e.g. results/GSE52778_run).",
    )
    parser.add_argument(
        "--unique-csv",
        default=None,
        help="Optional path to step2_2a_unique_epitopes.csv (default: <run-dir>/tables/step2_2a_unique_epitopes.csv).",
    )
    parser.add_argument(
        "--parent-id",
        default=None,
        help="Optional UniProt accession or gene symbol to screen epitopes from a single parent protein.",
    )
    parser.add_argument(
        "--export-template",
        action="store_true",
        help="Option 2a: Export step2_2b_external_template.csv and FASTA for external web servers (VaxiJen, AllerTOP, ToxinPred) and exit.",
    )
    parser.add_argument(
        "--top-for-external",
        type=int,
        default=0,
        help="Optional top-N per class cap when exporting external server template (default: 0 = all). On ingest, declares the expected subset so exact ID-set validation matches the export.",
    )
    parser.add_argument(
        "--external-scores",
        "--external-scores-csv",
        "--ingest-screening",
        dest="external_scores",
        default=None,
        help="Path to researcher-filled external scores CSV (Allergenicity, Toxicity, Antigenicity); Gate 3 Human Mimicry runs automatically.",
    )
    parser.add_argument(
        "--local-prescreen-only",
        action="store_true",
        help="Run preliminary non-publication local >=7-mer allergen/toxin pre-screen (demoted from default).",
    )
    parser.add_argument(
        "--fill-missing-local",
        action="store_true",
        help="When using --external-scores, automatically fill any blank gate columns using local deterministic engines.",
    )
    parser.add_argument(
        "--kt-threshold",
        type=float,
        default=1.0,
        help="Minimum Kolaskar & Tongaonkar (1990) antigenic propensity cutoff for local Gate 4 (default: 1.0).",
    )
    parser.add_argument(
        "--vaxijen-threshold",
        type=float,
        default=0.4,
        help="Minimum VaxiJen v2.0 tumour antigenicity cutoff when ingesting external scores (default: 0.4; ANTIGENpro rows named in antigenicity_method use probability >= 0.5 instead).",
    )
    parser.add_argument(
        "--algpred-threshold",
        type=float,
        default=0.3,
        help="AlgPred 2.0 ML score cutoff if external AlgPred scores are provided in CSV (default: 0.3).",
    )
    parser.add_argument(
        "--w-antigenicity",
        type=float,
        default=0.50,
        help="Ranking weight for normalized antigenicity score (default: 0.50).",
    )
    parser.add_argument(
        "--w-class-support",
        type=float,
        default=0.25,
        help="Ranking weight for normalized HLA allele promiscuity or BepiPred-3.0 score (default: 0.25).",
    )
    parser.add_argument(
        "--w-binding-quality",
        type=float,
        default=0.15,
        help="Ranking weight for percentile rank / binding quality (default: 0.15).",
    )
    parser.add_argument(
        "--w-parent-breadth",
        type=float,
        default=0.0,
        help="Informational parent breadth weight (default: 0.0; paralog breadth is not rewarded in class-specific ranking).",
    )
    parser.add_argument(
        "--near-self-penalty",
        type=float,
        default=0.15,
        help="Priority score penalty for NEAR_SELF_CAUTION (>=8/9 or P4-P8 core match to non-parent human protein; default: 0.15).",
    )
    parser.add_argument(
        "--human-cache-json",
        default=None,
        help="Optional local gzipped Human Swiss-Prot JSON cache for fast 9-mer + near-self scanning (default: <run-dir>/cache/uniprot_human_reviewed_9606.json.gz if present, else the legacy repo data/cache copy if present, else download FASTA.gz into <run-dir>/data/).",
    )
    parser.add_argument(
        "--refresh-databases",
        action="store_true",
        help="Force re-download of UniProtKB Allergen, Toxin, and Human Reviewed Proteome caches.",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=240,
        help="HTTP timeout in seconds for UniProtKB database downloads (default: 240).",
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

    unique_csv = Path(args.unique_csv) if args.unique_csv else (tables_dir / "step2_2a_unique_epitopes.csv")
    epitopes = load_unique_epitopes_csv(unique_csv, parent_filter=args.parent_id)
    if not epitopes:
        raise RuntimeError(f"No epitopes loaded from {unique_csv} (filter={args.parent_id}).")

    print(
        f"[Step 2.2b] Loaded {len(epitopes):,} unique epitopes from {unique_csv}"
        + (f" (filtered by parent={args.parent_id})" if args.parent_id else ""),
        flush=True,
    )

    # Default ARCH-V2-01 mode: Export ready-to-paste FASTA + CSV return sheet
    if args.export_template or (not args.external_scores and not args.local_prescreen_only):
        tpl_csv, exp_fa = export_external_template(
            tables_dir=tables_dir,
            seqs_dir=seqs_dir,
            epitopes=epitopes,
            top_n=args.top_for_external,
        )
        print(f"[Step 2.2b] Exported external server template CSV -> {tpl_csv}", flush=True)
        print(f"[Step 2.2b] Exported FASTA for external servers -> {exp_fa}", flush=True)
        print("[Step 2.2b] External servers & options (authoritative; "
              "see SKILL.md):", flush=True)
        for _line in external_guidance_lines("step2_2b"):
            print(f"  * {_line}", flush=True)
        print(
            "  Fill the CSV and re-run with: --ingest-screening <filled_csv> [--fill-missing-local]\n"
            "  (or pass --local-prescreen-only for a preliminary non-publication local pre-screen)",
            flush=True,
        )
        await_metrics = {
            "step": "2.2b_epitope_screening",
            "step_name": "Sequential 4-Gate Epitope Screening (Awaiting External Servers)",
            "status": "AWAITING_EXTERNAL_SCREENING",
            "qc_status": "AWAITING_EXTERNAL_SCREENING",
            "counts": {
                "input_unique_epitopes": len(epitopes),
                "final_passed_total": 0,
            },
            "outputs": {
                "external_template_csv": str(tpl_csv),
                "external_servers_fasta": str(exp_fa),
                "tables": [str(tpl_csv)],
                "figures": [],
            },
            "warnings": [
                "AWAITING_EXTERNAL_SCREENING: Exported epitope FASTA + return sheet for external servers. "
                "Re-run with --ingest-screening <csv> (or --local-prescreen-only for preliminary screening)."
            ],
        }
        attach_stage2_telemetry(
            await_metrics,
            start_time,
            fallbacks_used=[],
            step_id="step2_2b",
            run_dir=run_dir,
            summary=f"Awaiting external screening ({len(epitopes)} epitopes)",
            status="AWAITING_USER_GATE",
        )
        (metrics_dir / "step2_2b_metrics.json").write_text(json.dumps(await_metrics, indent=2), encoding="utf-8")
        print("[Step 2.2b] AWAITING_EXTERNAL_SCREENING: export complete; "
              "researcher action required (exit 3, not success).")
        return EXIT_AWAITING

    external_map = parse_external_scores_csv(Path(args.external_scores)) if args.external_scores else None
    if external_map is not None:
        # Fail-closed validation before any database download (B-02).
        external_map = validate_external_map(
            epitopes,
            external_map,
            fill_missing_local=args.fill_missing_local,
            algpred_threshold=args.algpred_threshold,
            vaxijen_threshold=args.vaxijen_threshold,
            top_for_external=args.top_for_external,
        )

    # Cache official UniProtKB reference databases in <run_dir>/data/
    allergen_gz = download_uniprot_fasta_gz(
        UNIPROT_ALLERGEN_QUERY,
        data_dir / "uniprot_reviewed_allergens_kw0020.fasta.gz",
        label="Reviewed Allergens (KW-0020)",
        timeout=args.timeout,
        force_refresh=args.refresh_databases,
    )
    toxin_gz = download_uniprot_fasta_gz(
        UNIPROT_TOXIN_QUERY,
        data_dir / "uniprot_reviewed_toxins_kw0800.fasta.gz",
        label="Reviewed Toxins (KW-0800)",
        timeout=args.timeout,
        force_refresh=args.refresh_databases,
    )
    if args.human_cache_json:
        human_cache_json: Optional[Path] = Path(args.human_cache_json)
    elif (run_dir / "cache" / "uniprot_human_reviewed_9606.json.gz").exists():
        human_cache_json = run_dir / "cache" / "uniprot_human_reviewed_9606.json.gz"
    elif DEFAULT_HUMAN_JSON_CACHE.exists():
        human_cache_json = DEFAULT_HUMAN_JSON_CACHE
    else:
        human_cache_json = None
    human_gz_path: Optional[Path] = None
    if human_cache_json and human_cache_json.exists() and not args.refresh_databases:
        print(f"[Step 2.2b] Reusing local Human Swiss-Prot JSON cache: {human_cache_json}", flush=True)
    else:
        human_gz_path = download_uniprot_fasta_gz(
            UNIPROT_HUMAN_PROTEOME_QUERY,
            data_dir / "uniprot_human_reviewed_9606.fasta.gz",
            label="Human Reviewed Swiss-Prot Proteome (9606)",
            timeout=args.timeout,
            force_refresh=args.refresh_databases,
        )

    try:
        allergen_6mers, n_allergen_prots = build_kmer_index_from_fasta_gz(
            allergen_gz, k=7, label="UniProtKB Allergens (KW-0020)"
        )
        toxin_6mers, n_toxin_prots = build_kmer_index_from_fasta_gz(
            toxin_gz, k=7, label="UniProtKB Toxins (KW-0800)"
        )
    except (ValueError, RuntimeError) as exc:
        write_stage2_failure_metrics(
            run_dir, "step2_2b", str(exc), start_time=start_time,
            extra={"reference_database_status": "NOT_EVALUATED"})
        print(f"[Step 2.2b] ERROR: {exc}", file=sys.stderr, flush=True)
        return 1
    try:
        (human_exact_by_pep, human_near_by_pep, n_human_prots,
         n_human_residues, human_source_label) = scan_human_proteome_exact_and_near_self(
            epitopes=epitopes,
            json_cache_path=None if args.refresh_databases else human_cache_json,
            fasta_gz_fallback=human_gz_path,
        )
    except (ValueError, RuntimeError) as exc:
        # Fail-closed mimicry (C4): failure metrics + FAILED state + exit 1.
        write_stage2_failure_metrics(
            run_dir, "step2_2b", str(exc), start_time=start_time,
            extra={"gate3_mimicry_status": "NOT_EVALUATED",
                   "gate3_proteins_scanned": 0, "gate3_residues_scanned": 0})
        print(f"[Step 2.2b] ERROR: {exc}", file=sys.stderr, flush=True)
        return 1
    human_9mers: Dict[str, Set[str]] = {}

    raw_weights = (
        max(0.0, args.w_antigenicity),
        max(0.0, args.w_class_support),
        max(0.0, args.w_binding_quality),
        max(0.0, args.w_parent_breadth),
    )
    w_total = sum(raw_weights)
    norm_weights = tuple(round(x / w_total, 4) for x in raw_weights) if w_total > 0 else (0.50, 0.25, 0.25, 0.0)

    screened, used_g1, used_g2, used_g4 = screen_epitopes(
        epitopes=epitopes,
        allergen_6mers=allergen_6mers,
        toxin_6mers=toxin_6mers,
        human_9mers=human_9mers,
        kt_threshold=args.kt_threshold,
        vaxijen_threshold=args.vaxijen_threshold,
        algpred_threshold=args.algpred_threshold,
        external_map=external_map,
        fill_missing_local=args.fill_missing_local,
        weights=norm_weights,  # type: ignore[arg-type]
        human_exact_by_pep=human_exact_by_pep,
        human_near_by_pep=human_near_by_pep,
        near_self_penalty=args.near_self_penalty,
    )

    waterfall_rows = compute_waterfall_summary(screened)

    waterfall_csv = tables_dir / "step2_2b_screening_waterfall.csv"
    raw_csv = tables_dir / "step2_2b_epitope_screening_raw.csv"
    passed_csv = tables_dir / "step2_2b_epitope_screening_passed.csv"
    passed_fasta = seqs_dir / "step2_2b_screened_epitopes.fasta"
    fig_path = figs_dir / "step2_2b_epitope_screening.png"
    metrics_path = metrics_dir / "step2_2b_metrics.json"
    summary_md_path = metrics_dir / "step2_2b_summary.md"

    write_waterfall_csv(waterfall_csv, waterfall_rows)
    write_screening_csv(raw_csv, screened, passed_only=False)
    write_screening_csv(passed_csv, screened, passed_only=True)
    write_passed_fasta(passed_fasta, screened)
    generate_screening_figure(fig_path, screened)

    total_in = len(screened)
    g1_fail = sum(1 for s in screened if s.failed_gate == "GATE1_ALLERGEN")
    after_g1 = total_in - g1_fail
    g2_fail = sum(1 for s in screened if s.failed_gate == "GATE2_TOXIN")
    after_g2 = after_g1 - g2_fail
    g3_fail = sum(1 for s in screened if s.failed_gate == "GATE3_HUMAN_MIMICRY")
    # BIO-V2-15: Count near-self caution strictly among Gate 3 survivors (never exceeding after_gate2)
    g3_near_caution = sum(
        1
        for s in screened
        if s.failed_gate in {"NONE", "GATE4_ANTIGENICITY"} and s.mimicry_status == "NEAR_SELF_CAUTION"
    )
    after_g3 = after_g2 - g3_fail
    g4_fail = sum(1 for s in screened if s.failed_gate == "GATE4_ANTIGENICITY")
    passed_all = [s for s in screened if s.overall_status == "PASS"]

    passed_by_class = {
        "MHC-I": sum(1 for s in passed_all if s.row.epitope_type == "MHC-I"),
        "MHC-II": sum(1 for s in passed_all if s.row.epitope_type == "MHC-II"),
        "Linear-B-cell": sum(1 for s in passed_all if s.row.epitope_type == "Linear-B-cell"),
    }

    # B-16: zero epitopes passing all 4 gates = progression FAIL (exit 1).
    run_status = "PASS" if len(passed_all) > 0 else "FAIL"
    warnings_list: List[str] = []
    fallbacks_used: List[str] = []
    if external_map is None and args.local_prescreen_only:
        warnings_list.append(
            "Preliminary non-publication local pre-screen (--local-prescreen-only, >=7-mer exact match; B-cell hits marked CAUTION). "
            "Confirm final leads via --ingest-screening with external gold-standard servers."
        )
        fallbacks_used.append("local_prescreen_only")
    if len(passed_all) == 0:
        warnings_list.append("0 unique epitopes passed all 4 Step 2.2b screening gates.")

    passed_mhc_i = [s for s in passed_all if s.row.epitope_type == "MHC-I"]
    passed_mhc_ii = [s for s in passed_all if s.row.epitope_type == "MHC-II"]
    n_ifng_ind = sum(1 for s in passed_mhc_ii if s.ifng_verdict == "Inducer")
    n_ifnep_pos = sum(1 for s in passed_mhc_ii if s.ifnepitope_verdict == "POSITIVE")
    n_ifnep_neg = sum(1 for s in passed_mhc_ii if s.ifnepitope_verdict == "NEGATIVE")
    n_ifnep_ne = sum(1 for s in passed_mhc_ii if s.ifnepitope_verdict == "NOT_EVALUATED")
    n_high_proc = sum(1 for s in passed_mhc_i if s.processing_readiness == "High")
    n_mod_proc = sum(1 for s in passed_mhc_i if s.processing_readiness == "Moderate")
    n_passed_nglyc = sum(1 for s in passed_all if s.overlaps_nglyc_motif)
    n_all_nglyc = sum(1 for s in screened if s.overlaps_nglyc_motif)

    sequence_scoring_summary = {
        "passed_mhc_ii_ifng_inducers": n_ifng_ind,
        "passed_mhc_ii_ifng_inducer_pct": round((n_ifng_ind / len(passed_mhc_ii)) * 100.0, 2) if passed_mhc_ii else 0.0,
        "passed_mhc_ii_ifnepitope_positive": n_ifnep_pos,
        "passed_mhc_ii_ifnepitope_negative": n_ifnep_neg,
        "passed_mhc_ii_ifnepitope_not_evaluated": n_ifnep_ne,
        "passed_mhc_i_high_processing": n_high_proc,
        "passed_mhc_i_high_processing_pct": round((n_high_proc / len(passed_mhc_i)) * 100.0, 2) if passed_mhc_i else 0.0,
        "passed_mhc_i_moderate_processing": n_mod_proc,
        "passed_nglyc_overlap_count": n_passed_nglyc,
        "passed_nglyc_overlap_pct": round((n_passed_nglyc / len(passed_all)) * 100.0, 2) if passed_all else 0.0,
        "all_nglyc_overlap_count": n_all_nglyc,
        "all_nglyc_overlap_pct": round((n_all_nglyc / total_in) * 100.0, 2) if total_in else 0.0,
    }

    if n_ifnep_ne:
        warnings_list.append(f"{n_ifnep_ne} passed HTL/MHC-II epitope(s) have no IFNepitope result (NOT_EVALUATED): run IFNepitope (hybrid method, main model) on the HTL epitopes before claiming IFN-gamma induction; the local ifng_verdict is preliminary only.")
    if n_ifnep_neg:
        warnings_list.append(f"{n_ifnep_neg} passed HTL/MHC-II epitope(s) are IFNepitope NEGATIVE (predicted non-inducer of IFN-gamma); this contradicts any local ifng_verdict=Inducer claim for those epitopes.")
    mode_label = (
        "Option 2b: Researcher External Scores + Deterministic Local Human Off-Target Check"
        if external_map is not None
        else "Option 1: Automated Deterministic 4-Gate Local Pipeline"
    )

    g1_desc = (
        " + ".join(sorted(used_g1))
        if external_map is not None
        else f"FAO/WHO UniProtKB Reviewed Allergens KW-0020 ({n_allergen_prots:,} allergens, 6-mer pre-screen)"
    )
    g2_desc = (
        " + ".join(sorted(used_g2))
        if external_map is not None
        else f"UniProtKB Reviewed Toxins KW-0800 ({n_toxin_prots:,} toxins, 6-mer pre-screen)"
    )
    g4_desc = (
        " + ".join(sorted(used_g4))
        if external_map is not None
        else f"Class-Specific (CTL: Calis P4-P8; HTL: Rank+Breadth; LBL: KT>={args.kt_threshold})"
    )

    fig_caption = (
        f"Step 2.2b Sequential 4-Gate Epitope Screening & Antigenicity-First Ranking ({mode_label}). "
        f"Screened {total_in:,} unique epitopes from Step 2.2a through Gate 1 Allergenicity ({g1_desc}; failed {g1_fail:,}), "
        f"Gate 2 Toxicity ({g2_desc}; failed {g2_fail:,}), Gate 3 Parent-Excluded Human Proteome Mimicry "
        f"(UniProtKB 9606 9-mer scan; failed {g3_fail:,}), and Gate 4 Antigenicity ({g4_desc}; failed {g4_fail:,}), "
        f"retaining {len(passed_all):,} safe & antigenic candidates "
        f"({passed_by_class['MHC-I']:,} MHC-I, {passed_by_class['MHC-II']:,} MHC-II, "
        f"{passed_by_class['Linear-B-cell']:,} Linear B-Cell). "
        f"Panel A shows the sequential 4-gate attrition waterfall across immune classes; "
        f"Panel B plots the top ranked safe & antigenic candidates by Final Composite Priority Score."
    )

    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}
    captions[fig_path.name] = fig_caption
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")

    metrics_payload = {
        "step": "2.2b_epitope_screening",
        "step_name": "Sequential 4-Gate Epitope Screening & Antigenicity-First Ranking",
        "status": run_status,
        "qc_status": run_status,
        "input_unique_csv": str(unique_csv),
        "parameters": {
            "screening_mode": mode_label,
            "parent_filter": args.parent_id or "ALL",
            "gate1_engine": g1_desc,
            "gate2_engine": g2_desc,
            "gate3_engine": f"{human_source_label} ({n_human_prots:,} proteins, {n_human_residues:,} residues scanned, 9-mer exact + 5-mer near-self, parent-excluded)",
            "gate4_engine": g4_desc,
            "kt_threshold": args.kt_threshold,
            "vaxijen_threshold": args.vaxijen_threshold,
            "algpred_threshold": args.algpred_threshold,
            "near_self_penalty": args.near_self_penalty,
        },
        "allergen_toxin_disclaimer": (
            "Local 6-mer UniProtKB KW-0020 / KW-0800 motif screening is a fast deterministic pre-filter, "
            "NOT a full FAO/WHO 80-aa / 35% sliding-window alignment. Confirm final leads via AllerCatPro 2.0 / AlgPred 2.0 / ToxinPred."
        ),
        "ranking_weights": {
            "mhc_i_ctl": {"binding_rank_el": 0.50, "calis_2013_p4_p8": 0.25, "allele_breadth": 0.15, "cross_class_overlap": 0.10},
            "mhc_ii_htl": {"binding_rank": 0.55, "allele_breadth": 0.25, "cross_class_overlap": 0.20},
            "linear_b_cell": {"surface_propensity_bepipred_kt": 0.60, "accessibility_length_quality": 0.40},
            "w_antigenicity": norm_weights[0],
            "w_class_support": norm_weights[1],
            "w_binding_quality": norm_weights[2],
            "w_parent_breadth": 0.0,
            "note": "Class-specific ranking with zero Kolaskar-Tongaonkar gating/weight on T-cells; parent_breadth is informational only (0 weight, no paralog reward); NEAR_SELF_CAUTION penalized.",
        },
        "counts": {
            "input_unique_epitopes": total_in,
            "gate1_allergen_failed": g1_fail,
            "after_gate1_non_allergen": after_g1,
            "gate2_toxin_failed": g2_fail,
            "after_gate2_non_toxin": after_g2,
            "gate3_human_mimicry_failed": g3_fail,
            "gate3_proteins_scanned": n_human_prots,
            "gate3_residues_scanned": n_human_residues,
            "gate3_near_self_caution_count": g3_near_caution,
            "after_gate3_no_human_mimicry": after_g3,
            "gate4_low_antigenicity_failed": g4_fail,
            "final_passed_mhc_i": passed_by_class["MHC-I"],
            "final_passed_mhc_ii": passed_by_class["MHC-II"],
            "final_passed_bcell": passed_by_class["Linear-B-cell"],
            "final_passed_total": len(passed_all),
        },
        "sequence_scoring_summary": sequence_scoring_summary,
        "outputs": {
            "tables": [
                str(waterfall_csv),
                str(passed_csv),
                str(raw_csv),
            ],
            "figures": [str(fig_path)],
            "screening_waterfall_csv": str(waterfall_csv),
            "passed_epitopes_csv": str(passed_csv),
            "raw_screening_csv": str(raw_csv),
            "screened_epitopes_fasta": str(passed_fasta),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
            "figure_captions": {fig_path.name: fig_caption},
        },
        "warnings": warnings_list,
    }

    attach_stage2_telemetry(
        metrics_payload,
        start_time,
        fallbacks_used=fallbacks_used,
        step_id="step2_2b",
        run_dir=run_dir,
        summary=f"{len(passed_all)}/{total_in} epitopes passed",
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    write_step_summary_markdown(summary_md_path, metrics_payload, screened)
    print(
        f"[Step 2.2b] Completed. Passed all 4 gates: {len(passed_all):,}/{total_in:,} "
        f"(MHC-I={passed_by_class['MHC-I']:,}, MHC-II={passed_by_class['MHC-II']:,}, B-cell={passed_by_class['Linear-B-cell']:,}) | "
        f"Outputs saved to {tables_dir}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())