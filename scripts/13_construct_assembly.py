#!/usr/bin/env python3
"""
Step 2.3: Dynamic Multi-Epitope Subunit Vaccine (MESV) Construct Assembly & Domain Architecture.

Zero-hardcoding modular design:
- Reads shortlisted vaccine epitopes from `<run_dir>/tables/step2_2c_master_selected_epitopes.csv`
  (or `--master-csv <path>`).
- Accepts 1 or more adjuvants dynamically via `--adjuvant` (repeatable) or `--adjuvants-file`
  (JSON/CSV), supporting:
    * Official UniProtKB accessions (live-fetched from `rest.uniprot.org/uniprotkb/{acc}.json`,
      automatically extracting the mature functional chain by stripping Signal/Propeptide
      unless `--full-adjuvant-seq` is set), OR
    * Researcher-supplied raw amino acid sequences (`SEQ:<sequence>`).
- Assembles N-to-C vaccine constructs with configurable linkers (`EAAAK`, `AAY`, `GPGPG`, `KK`),
  block ordering (`CTL,HTL,BCELL`), optional universal helper epitope (`PADRE`, ON by default),
  and optional C-terminal 6xHis tag (OFF by default; reserved for in-silico cloning).
- Validates sequence integrity (standard 20 amino acids, 100% epitope retention, exact coordinate
  accounting) and writes FASTA, architecture & component coordinate CSVs, a 300 DPI domain
  schematic figure, updated `figures/captions.json`, `metrics/step2_3_metrics.json`, and
  `metrics/step2_3_summary.md`.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import random
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.patches as patches
    import matplotlib.pyplot as plt
except Exception:  # pragma: no cover
    plt = None
    patches = None

_SCRIPT_DIR = Path(__file__).resolve().parent
if str(_SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(_SCRIPT_DIR))

from stage2_schema import STAGE2_FILES, attach_stage2_telemetry, write_stage2_failure_metrics
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


UNIPROT_ENTRY_URL = "https://rest.uniprot.org/uniprotkb/{accession}.json"
VALID_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")
UNIPROT_ACC_RE = re.compile(
    r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
    re.IGNORECASE,
)

DEFAULT_PADRE_SEQ = "AKFVAAWTLKAAA"
DEFAULT_HIS_TAG_SEQ = "HHHHHH"
DEFAULT_COMPACT_ADJUVANTS: List[str] = [
    "hBD-3|P81534|Human beta-defensin-3 mature peptide (45 aa, signal peptide stripped); host-derived TLR4/CCR6 dendritic-cell activator for Th1/CTL responses",
    "50S_L7_L12|P9WHE3|Mycobacterium tuberculosis 50S ribosomal protein L7/L12 (~130 aa); TLR4-agonist microbial adjuvant for cellular immunity",
    "RS09|SEQ:APPHALS|Synthetic TLR4-agonist peptide (7 aa); ultra-compact adjuvant maximizing epitope density",
]


@dataclass
class AdjuvantSpec:
    label: str
    source_type: str  # "uniprot" | "raw_sequence"
    uniprot_id: str
    sequence: str
    region_note: str
    organism: str
    rationale: str


@dataclass
class EpitopeRecord:
    selection_order: int
    epitope_type: str  # MHC-I | MHC-II | Linear-B-cell
    epitope: str
    gene_symbol: str
    uniprot_accession: str
    segment_id: str = ""
    native_start: Optional[int] = None
    native_end: Optional[int] = None
    priority_score: float = 0.0
    merged_from_epitopes: str = ""
    classes_covered: str = ""
    native_coords: str = ""


@dataclass
class ConstructSegment:
    construct_id: str
    segment_index: int
    component_type: str  # Adjuvant | Linker | PADRE | MHC-I | MHC-II | Linear-B-cell | Tag
    component_name: str
    sequence: str
    start_pos: int  # 1-based inclusive
    end_pos: int  # 1-based inclusive
    length_aa: int


def _clean_aa(seq: str, field_name: str) -> str:
    cleaned = re.sub(r"\s+", "", str(seq or "")).upper()
    if not cleaned:
        raise ValueError(f"{field_name} cannot be empty.")
    if not VALID_AA_RE.match(cleaned):
        invalid = sorted(set(re.findall(r"[^ACDEFGHIKLMNPQRSTVWY]", cleaned)))
        raise ValueError(f"{field_name} contains non-standard amino acid characters: {invalid}")
    return cleaned


def _fetch_json(url: str, timeout: int = 60, retries: int = 3) -> Dict[str, Any]:
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={"Accept": "application/json", "User-Agent": "mesv-bio-skill/2.3"},
                method="GET",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                if resp.status == 200:
                    return json.loads(resp.read().decode("utf-8", errors="replace"))
                raise RuntimeError(f"HTTP {resp.status} from {url}")
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, json.JSONDecodeError, RuntimeError) as exc:
            last_err = exc
            if attempt < retries:
                time.sleep(1.5 * attempt)
    raise RuntimeError(f"Failed to fetch UniProtKB entry from {url} after {retries} attempts: {last_err}")


def run_uniprot_preflight(accession: str, timeout: int = 30) -> None:
    """Lightweight canary check against official UniProtKB REST API before full adjuvant retrieval."""
    probe_url = f"https://rest.uniprot.org/uniprotkb/{urllib.parse.quote(accession, safe='')}.json?fields=accession"
    data = _fetch_json(probe_url, timeout=timeout, retries=2)
    if str(data.get("primaryAccession") or "").upper() != accession.upper():
        raise RuntimeError(f"UniProtKB preflight failed for accession '{accession}'.")


def _extract_mature_sequence_from_uniprot(
    entry: Dict[str, Any],
    keep_full_precursor: bool,
) -> Tuple[str, str]:
    """
    Extracts the mature functional peptide/chain from a UniProtKB JSON entry by stripping
    Signal and Propeptide regions (or selecting the primary Peptide/Chain feature) unless
    `keep_full_precursor=True`.
    """
    full_seq = _clean_aa(entry.get("sequence", {}).get("value", ""), "UniProt sequence")
    full_len = len(full_seq)
    if keep_full_precursor:
        return full_seq, f"1-{full_len} (full precursor)"

    features = entry.get("features") or []
    mature_candidates: List[Tuple[int, int, str]] = []
    strip_end = 0

    for feat in features:
        ftype = str(feat.get("type") or "").strip()
        loc = feat.get("location") or {}
        s_val = (loc.get("start") or {}).get("value")
        e_val = (loc.get("end") or {}).get("value")
        if not isinstance(s_val, int) or not isinstance(e_val, int):
            continue
        if ftype in {"Signal", "Propeptide"} and s_val <= strip_end + 5:
            strip_end = max(strip_end, e_val)
        elif ftype in {"Chain", "Peptide"}:
            mature_candidates.append((s_val, e_val, ftype))

    if mature_candidates:
        # Prefer the longest annotated Chain/Peptide feature after any Signal/Propeptide
        valid_mature = [c for c in mature_candidates if strip_end == 0 or c[0] > strip_end]
        if valid_mature:
            valid_mature.sort(key=lambda x: (-(x[1] - x[0] + 1), x[0]))
            s_pos, e_pos, ftype = valid_mature[0]
            if 1 <= s_pos <= e_pos <= full_len:
                trimmed = full_seq[s_pos - 1 : e_pos]
                note = f"{s_pos}-{e_pos} (mature {ftype.lower()}, signal/propeptide stripped)" if (s_pos > 1 or e_pos < full_len) else f"1-{full_len} (full mature chain)"
                return trimmed, note

    if 0 < strip_end < full_len - 10:
        trimmed = full_seq[strip_end:]
        return trimmed, f"{strip_end + 1}-{full_len} (signal/propeptide stripped)"

    return full_seq, f"1-{full_len} (full chain)"


def _extract_uniprot_metadata(entry: Dict[str, Any], fallback_label: str) -> Tuple[str, str]:
    protein_desc = entry.get("proteinDescription") or {}
    rec_name = (
        ((protein_desc.get("recommendedName") or {}).get("fullName") or {}).get("value")
        or ""
    ).strip()
    genes = entry.get("genes") or []
    gene_name = ""
    if genes and isinstance(genes[0], dict):
        gene_name = str(((genes[0].get("geneName") or {}).get("value")) or "").strip()
    organism = str((entry.get("organism") or {}).get("scientificName") or "Unknown").strip()
    display = fallback_label or gene_name or rec_name or str(entry.get("primaryAccession") or "Adjuvant")
    return display, organism


def resolve_adjuvant_spec(
    raw_spec: str,
    cache_dir: Path,
    keep_full_precursor: bool,
    timeout: int,
) -> AdjuvantSpec:
    """
    Parses a single adjuvant specification string:
      - `Label|UniProtID|Biological rationale`
      - `Label|SEQ:<raw_aa>|Biological rationale`
      - `UniProtID` (auto-labeled from UniProt)
      - `SEQ:<raw_aa>`
    """
    parts = [p.strip() for p in raw_spec.split("|")]
    label = ""
    token = ""
    rationale = ""

    if len(parts) == 1:
        token = parts[0]
    elif len(parts) == 2:
        label, token = parts[0], parts[1]
    else:
        label = parts[0]
        token = parts[1]
        rationale = " | ".join(parts[2:]).strip()

    if token.upper().startswith("SEQ:"):
        seq = _clean_aa(token[4:], f"Adjuvant sequence ({label or 'custom'})")
        return AdjuvantSpec(
            label=label or "Custom_Adjuvant",
            source_type="raw_sequence",
            uniprot_id="N/A (researcher sequence)",
            sequence=seq,
            region_note=f"1-{len(seq)} (researcher-provided)",
            organism="User-specified",
            rationale=rationale or "Researcher-provided custom adjuvant sequence.",
        )

    if UNIPROT_ACC_RE.match(token):
        acc = token.upper()
        cache_file = cache_dir / f"uniprot_{acc}.json"
        if cache_file.exists():
            entry = json.loads(cache_file.read_text(encoding="utf-8"))
        else:
            url = UNIPROT_ENTRY_URL.format(accession=urllib.parse.quote(acc, safe=""))
            entry = _fetch_json(url, timeout=timeout)
            cache_file.write_text(json.dumps(entry, indent=2), encoding="utf-8")

        seq, region_note = _extract_mature_sequence_from_uniprot(entry, keep_full_precursor)
        display_name, organism = _extract_uniprot_metadata(entry, label)
        return AdjuvantSpec(
            label=display_name,
            source_type="uniprot",
            uniprot_id=acc,
            sequence=seq,
            region_note=region_note,
            organism=organism,
            rationale=rationale or f"Live-fetched mature adjuvant sequence from UniProtKB ({acc}; {organism}).",
        )

    # Fallback: if token is a pure amino acid sequence >= 15 aa
    cleaned = re.sub(r"\s+", "", token).upper()
    if len(cleaned) >= 15 and VALID_AA_RE.match(cleaned):
        return AdjuvantSpec(
            label=label or "Custom_Adjuvant",
            source_type="raw_sequence",
            uniprot_id="N/A (researcher sequence)",
            sequence=cleaned,
            region_note=f"1-{len(cleaned)} (researcher-provided)",
            organism="User-specified",
            rationale=rationale or "Researcher-provided custom adjuvant sequence.",
        )

    raise ValueError(
        f"Invalid adjuvant specification '{raw_spec}'. Provide a valid UniProt accession "
        "(e.g. 'hBD-3|P81534|TLR4/CCR6 DC activator') or raw sequence ('Custom|SEQ:GIINTLQK...|Rationale')."
    )


def load_adjuvants_from_file(file_path: Path) -> List[str]:
    if not file_path.exists():
        raise FileNotFoundError(f"Adjuvants specification file not found: {file_path}")
    specs: List[str] = []
    if file_path.suffix.lower() == ".json":
        payload = json.loads(file_path.read_text(encoding="utf-8-sig"))
        if not isinstance(payload, list):
            raise ValueError("JSON adjuvants file must contain a list of objects or strings.")
        for item in payload:
            if isinstance(item, str):
                specs.append(item)
            elif isinstance(item, dict):
                lbl = str(item.get("label") or item.get("name") or "").strip()
                uid = str(item.get("uniprot_id") or item.get("accession") or "").strip()
                seq = str(item.get("sequence") or "").strip()
                rat = str(item.get("rationale") or item.get("reason") or "").strip()
                token = f"SEQ:{seq}" if seq and not uid else uid
                specs.append(f"{lbl}|{token}|{rat}")
    elif file_path.suffix.lower() == ".csv":
        with file_path.open("r", newline="", encoding="utf-8-sig") as fh:
            for row in csv.DictReader(fh):
                lbl = str(row.get("label") or row.get("name") or "").strip()
                uid = str(row.get("uniprot_id") or row.get("accession") or "").strip()
                seq = str(row.get("sequence") or "").strip()
                rat = str(row.get("rationale") or row.get("reason") or "").strip()
                token = f"SEQ:{seq}" if seq and not uid else uid
                if token:
                    specs.append(f"{lbl}|{token}|{rat}")
    else:
        for line in file_path.read_text(encoding="utf-8-sig").splitlines():
            s = line.strip()
            if s and not s.startswith("#"):
                specs.append(s)
    return specs


def _parse_segment_and_coords(row: Dict[str, Any], gene: str) -> Tuple[str, Optional[int], Optional[int], str]:
    pos_raw = str(row.get("ectodomain_positions") or "").strip()
    pids_raw = str(row.get("all_parent_ids") or "").strip()
    seg_id = ""
    n_start: Optional[int] = None
    n_end: Optional[int] = None
    coords_str = ""
    if pos_raw:
        first_pos = pos_raw.split(";")[0].strip()
        m = re.match(r"^([^:]+):(\d+)-(\d+)$", first_pos)
        if m:
            seg_tok = m.group(1).split("|")[0].strip()
            seg_id = seg_tok
            n_start = int(m.group(2))
            n_end = int(m.group(3))
            coords_str = f"{seg_id}:{n_start}-{n_end}"
    if not seg_id and pids_raw:
        seg_id = pids_raw.split(";")[0].split("|")[0].strip()
    if not seg_id:
        seg_id = gene
    return seg_id, n_start, n_end, coords_str


def load_selected_epitopes(master_csv: Path) -> Dict[str, List[EpitopeRecord]]:
    if not master_csv.exists():
        raise FileNotFoundError(
            f"Step 2.2c master selected epitopes CSV not found: {master_csv}. "
            "Run scripts/11_epitope_shortlisting.py first."
        )

    grouped: Dict[str, List[EpitopeRecord]] = {
        "CTL": [],
        "HTL": [],
        "BCELL": [],
    }
    with master_csv.open("r", newline="", encoding="utf-8-sig") as fh:
        for idx, row in enumerate(csv.DictReader(fh), start=1):
            raw_type = str(row.get("epitope_type") or "").strip()
            seq = _clean_aa(row.get("epitope") or "", f"Epitope row {idx}")
            gene = str(row.get("primary_gene_symbol") or row.get("gene_symbols") or "Unknown").strip()
            acc = str(row.get("primary_uniprot_accession") or "Unknown").strip()
            order = int(float(row.get("selection_order") or idx))
            try:
                prio = float(row.get("final_priority_score") or 0.0)
            except ValueError:
                prio = 0.0
            if prio <= 0.0:
                prio = 1.0 / max(1, order)
            seg_id, n_start, n_end, coords_str = _parse_segment_and_coords(row, gene)

            low = raw_type.lower()
            if low in {"mhc-i", "ctl", "mhc_i"}:
                grouped["CTL"].append(
                    EpitopeRecord(
                        order, "MHC-I", seq, gene, acc,
                        segment_id=seg_id, native_start=n_start, native_end=n_end,
                        priority_score=prio, merged_from_epitopes=seq,
                        classes_covered="MHC-I", native_coords=coords_str,
                    )
                )
            elif low in {"mhc-ii", "htl", "mhc_ii"}:
                grouped["HTL"].append(
                    EpitopeRecord(
                        order, "MHC-II", seq, gene, acc,
                        segment_id=seg_id, native_start=n_start, native_end=n_end,
                        priority_score=prio, merged_from_epitopes=seq,
                        classes_covered="MHC-II", native_coords=coords_str,
                    )
                )
            elif "b-cell" in low or "bcell" in low or "linear" in low:
                grouped["BCELL"].append(
                    EpitopeRecord(
                        order, "Linear-B-cell", seq, gene, acc,
                        segment_id=seg_id, native_start=n_start, native_end=n_end,
                        priority_score=prio, merged_from_epitopes=seq,
                        classes_covered="Linear-B-cell", native_coords=coords_str,
                    )
                )

    for key in grouped:
        grouped[key].sort(key=lambda e: e.selection_order)
    return grouped


def _seq_overlap_len(a: str, b: str, min_overlap: int = 5) -> int:
    if a in b or b in a:
        return min(len(a), len(b))
    max_k = min(len(a), len(b))
    for k in range(max_k, min_overlap - 1, -1):
        if a.endswith(b[:k]):
            return k
    return 0


def _epitopes_overlap(e1: EpitopeRecord, e2: EpitopeRecord) -> bool:
    if e1.gene_symbol.upper() != e2.gene_symbol.upper():
        return False
    if e1.segment_id.upper() != e2.segment_id.upper():
        return False
    if (
        e1.native_start is not None and e1.native_end is not None
        and e2.native_start is not None and e2.native_end is not None
    ):
        if not (e2.native_end < e1.native_start or e2.native_start > e1.native_end):
            return True
    return (_seq_overlap_len(e1.epitope, e2.epitope, 5) > 0) or (_seq_overlap_len(e2.epitope, e1.epitope, 5) > 0)


def has_cross_class_overlaps(epitopes_by_block: Dict[str, List[EpitopeRecord]]) -> bool:
    all_eps = [ep for blk in ("CTL", "HTL", "BCELL") for ep in epitopes_by_block.get(blk, [])]
    for i in range(len(all_eps)):
        for j in range(i + 1, len(all_eps)):
            if all_eps[i].epitope_type != all_eps[j].epitope_type and _epitopes_overlap(all_eps[i], all_eps[j]):
                return True
    return False


def _merge_two_sequences(a: str, b: str) -> Optional[str]:
    if b in a:
        return a
    if a in b:
        return b
    k_ab = _seq_overlap_len(a, b, 5)
    k_ba = _seq_overlap_len(b, a, 5)
    if k_ab >= k_ba and k_ab >= 5:
        merged = a + b[k_ab:]
    elif k_ba >= 5:
        merged = b + a[k_ba:]
    else:
        return None
    if len(merged) > 25:
        return None
    return merged


def build_merged_consensus_blocks(
    epitopes_by_block: Dict[str, List[EpitopeRecord]],
    ctl_linker: str = "AAY",
    htl_linker: str = "GPGPG",
    return_audit: bool = False,
) -> Any:
    """
    Merge overlapping epitopes strictly within the same (parent_gene, segment_id) into
    single 15-25 aa non-redundant substrings with full provenance.
    Also records BIO-V2-20 `merged_epitope_audit` whenever an overlapping CTL epitope
    is merged into an HTL block.
    """
    all_eps = [ep for blk in ("CTL", "HTL", "BCELL") for ep in epitopes_by_block.get(blk, [])]
    by_seg: Dict[Tuple[str, str], List[EpitopeRecord]] = {}
    for ep in all_eps:
        by_seg.setdefault((ep.gene_symbol.upper(), ep.segment_id.upper()), []).append(ep)

    merged_blocks: Dict[str, List[EpitopeRecord]] = {"CTL": [], "HTL": [], "BCELL": []}
    provenance_rows: List[Dict[str, Any]] = []
    merged_epitope_audit: List[Dict[str, Any]] = []

    for (_, _), group in by_seg.items():
        group.sort(key=lambda e: (e.native_start if e.native_start is not None else 999999, -len(e.epitope), e.selection_order))
        clusters: List[List[EpitopeRecord]] = []
        cur_seqs: List[str] = []

        for ep in group:
            placed = False
            for c_idx, cl in enumerate(clusters):
                if any(_epitopes_overlap(ep, m) for m in cl):
                    cand = _merge_two_sequences(cur_seqs[c_idx], ep.epitope)
                    if cand is not None and len(cand) <= 25:
                        cl.append(ep)
                        cur_seqs[c_idx] = cand
                        placed = True
                        break
            if not placed:
                clusters.append([ep])
                cur_seqs.append(ep.epitope)

        for cl, consensus_seq in zip(clusters, cur_seqs):
            # If a merged multi-epitope consensus is < 15 aa and an extension exists, keep as-is;
            # singletons retain their native length.
            classes = sorted({m.epitope_type for m in cl})
            orig_seqs = []
            for m in cl:
                if m.epitope not in orig_seqs:
                    orig_seqs.append(m.epitope)
            starts = [m.native_start for m in cl if m.native_start is not None]
            ends = [m.native_end for m in cl if m.native_end is not None]
            seg_label = cl[0].segment_id or cl[0].gene_symbol
            coords = f"{seg_label}:{min(starts)}-{max(ends)}" if (starts and ends) else (cl[0].native_coords or f"{seg_label}:seq_overlap")

            if "Linear-B-cell" in classes:
                target_blk = "BCELL"
                rep_type = "Linear-B-cell"
            elif "MHC-II" in classes:
                target_blk = "HTL"
                rep_type = "MHC-II"
            else:
                target_blk = "CTL"
                rep_type = "MHC-I"

            # BIO-V2-20: Audit overlapping CTL epitopes merged into an HTL block
            if target_blk == "HTL" and "MHC-I" in classes and "MHC-II" in classes:
                ctl_members = [m.epitope for m in cl if m.epitope_type == "MHC-I"]
                htl_members = [m.epitope for m in cl if m.epitope_type == "MHC-II"]
                primary_htl = htl_members[0] if htl_members else consensus_seq
                for ctl_seq in dict.fromkeys(ctl_members):
                    offset = consensus_seq.find(ctl_seq)
                    merged_epitope_audit.append(
                        {
                            "ctl_seq": ctl_seq,
                            "htl_seq": primary_htl,
                            "consensus_seq": consensus_seq,
                            "parent_gene": cl[0].gene_symbol,
                            "offset": offset,
                            "flanking_linkers": f"{htl_linker} (HTL block; replaces CTL {ctl_linker} linker)",
                            "proteasomal_cleavage_tradeoff": (
                                f"Merged CTL epitope '{ctl_seq}' into HTL consensus block flanked by {htl_linker} "
                                f"instead of proteasomal-cleavage-optimized {ctl_linker}; reduces construct length "
                                f"and eliminates duplicate sequence repeats, with the trade-off of relying on "
                                f"endogenous internal/cross-presentation proteasomal trimming rather than {ctl_linker} C-terminal cleavage."
                            ),
                        }
                    )

            rec = EpitopeRecord(
                selection_order=min(m.selection_order for m in cl),
                epitope_type=rep_type,
                epitope=consensus_seq,
                gene_symbol=cl[0].gene_symbol,
                uniprot_accession=cl[0].uniprot_accession,
                segment_id=cl[0].segment_id,
                native_start=min(starts) if starts else None,
                native_end=max(ends) if ends else None,
                priority_score=max(m.priority_score for m in cl),
                merged_from_epitopes=";".join(orig_seqs),
                classes_covered=";".join(classes),
                native_coords=coords,
            )
            merged_blocks[target_blk].append(rec)
            provenance_rows.append(
                {
                    "consensus_epitope": consensus_seq,
                    "length_aa": len(consensus_seq),
                    "assigned_block": target_blk,
                    "parent_gene": rec.gene_symbol,
                    "segment_id": rec.segment_id,
                    "uniprot_accession": rec.uniprot_accession,
                    "merged_from_epitopes": rec.merged_from_epitopes,
                    "classes_covered": rec.classes_covered,
                    "native_coords": rec.native_coords,
                }
            )

    for key in merged_blocks:
        merged_blocks[key].sort(key=lambda e: (-e.priority_score, e.selection_order))
    if return_audit:
        return merged_blocks, provenance_rows, merged_epitope_audit
    return merged_blocks, provenance_rows


def _estimate_epitope_payload_len(
    epitopes_by_block: Dict[str, List[EpitopeRecord]],
    block_order: Sequence[str],
    block_linkers: Dict[str, str],
) -> int:
    active_blocks = [b for b in block_order if epitopes_by_block.get(b)]
    total = 0
    for b_idx, blk in enumerate(active_blocks):
        eps = epitopes_by_block[blk]
        lnk_len = len(block_linkers[blk])
        is_last_block = b_idx == len(active_blocks) - 1
        for e_idx, ep in enumerate(eps):
            total += len(ep.epitope)
            is_last_in_block = e_idx == len(eps) - 1
            if not is_last_in_block or not is_last_block:
                total += lnk_len
    return total


def enforce_compact_constraints(
    epitopes_by_block: Dict[str, List[EpitopeRecord]],
    block_order: Sequence[str],
    block_linkers: Dict[str, str],
    max_construct_aa: int,
    max_overhead_aa: int,
    prevent_cross_block_dups: bool = True,
) -> Dict[str, List[EpitopeRecord]]:
    """
    Enforce `--max-construct-aa` and (for separate_blocks) prevent adjacent exact cross-block
    duplicates at block boundaries.
    """
    trimmed: Dict[str, List[EpitopeRecord]] = {k: list(v) for k, v in epitopes_by_block.items()}

    if prevent_cross_block_dups:
        active = [b for b in block_order if trimmed.get(b)]
        for i in range(len(active) - 1):
            b1, b2 = active[i], active[i + 1]
            if trimmed[b1] and trimmed[b2] and trimmed[b1][-1].epitope == trimmed[b2][0].epitope:
                # Try rotating b2 if possible; otherwise drop the duplicate from b2
                if len(trimmed[b2]) > 1:
                    trimmed[b2].append(trimmed[b2].pop(0))
                    if trimmed[b1][-1].epitope == trimmed[b2][0].epitope:
                        trimmed[b2].pop(0)
                elif len(trimmed[b1]) > 1:
                    trimmed[b1].pop()

    while (
        max_overhead_aa + _estimate_epitope_payload_len(trimmed, block_order, block_linkers) > max_construct_aa
    ):
        # Pick lowest-priority epitope from any block with >1 epitope (or largest block)
        candidates: List[Tuple[float, int, str, int]] = []
        multi_blocks = [b for b in block_order if len(trimmed.get(b, [])) > 1]
        search_blocks = multi_blocks if multi_blocks else [b for b in block_order if trimmed.get(b)]
        if not search_blocks:
            break
        for b in search_blocks:
            for idx, ep in enumerate(trimmed[b]):
                candidates.append((ep.priority_score, -ep.selection_order, b, idx))
        if not candidates:
            break
        candidates.sort(key=lambda x: (x[0], x[1]))
        _, _, drop_blk, drop_idx = candidates[0]
        trimmed[drop_blk].pop(drop_idx)

    return trimmed


def parse_block_order(raw_order: str) -> List[str]:
    aliases = {
        "CTL": "CTL",
        "MHC-I": "CTL",
        "MHCI": "CTL",
        "HTL": "HTL",
        "MHC-II": "HTL",
        "MHCII": "HTL",
        "BCELL": "BCELL",
        "B-CELL": "BCELL",
        "LBL": "BCELL",
        "LINEAR-B-CELL": "BCELL",
    }
    tokens = [t.strip().upper() for t in re.split(r"[,;\->\s]+", raw_order) if t.strip()]
    order: List[str] = []
    for t in tokens:
        mapped = aliases.get(t)
        if not mapped:
            raise ValueError(f"Unknown epitope block '{t}' in --block-order. Use CTL, HTL, BCELL.")
        if mapped not in order:
            order.append(mapped)
    if not order:
        raise ValueError("--block-order cannot be empty.")
    return order


def assemble_single_construct(
    construct_id: str,
    adjuvant: AdjuvantSpec,
    epitopes_by_block: Dict[str, List[EpitopeRecord]],
    block_order: Sequence[str],
    adjuvant_linker: str,
    block_linkers: Dict[str, str],
    padre_seq: Optional[str],
    his_tag_seq: Optional[str],
    junction_linker_overrides: Optional[Dict[Tuple[str, int], str]] = None,
) -> Tuple[str, List[ConstructSegment]]:
    """
    Assembles a complete N-to-C MESV construct and records exact 1-based residue coordinates
    for every component.
    """
    segments: List[ConstructSegment] = []
    cursor = 1
    overrides = junction_linker_overrides or {}

    def _append(comp_type: str, comp_name: str, seq: str) -> None:
        nonlocal cursor
        s_len = len(seq)
        segments.append(
            ConstructSegment(
                construct_id=construct_id,
                segment_index=len(segments) + 1,
                component_type=comp_type,
                component_name=comp_name,
                sequence=seq,
                start_pos=cursor,
                end_pos=cursor + s_len - 1,
                length_aa=s_len,
            )
        )
        cursor += s_len

    # BIO-V2-21: Prepend translational initiator Methionine (M) if N-terminus does not start with M
    initiator_m_prepended = not adjuvant.sequence.startswith("M")
    if initiator_m_prepended:
        _append("Initiator", "Translational Initiator Methionine (M)", "M")

    # 1. N-terminal Adjuvant + rigid linker
    _append("Adjuvant", f"{adjuvant.label} ({adjuvant.uniprot_id})", adjuvant.sequence)
    _append("Linker", f"Adjuvant Linker ({adjuvant_linker})", adjuvant_linker)

    # 2. Optional PADRE universal T-helper epitope + rigid linker
    if padre_seq:
        _append("PADRE", "Universal PADRE Helper Epitope", padre_seq)
        _append("Linker", f"PADRE Linker ({adjuvant_linker})", adjuvant_linker)

    # 3. Epitope blocks in requested order
    active_blocks = [b for b in block_order if epitopes_by_block.get(b)]
    for b_idx, block_key in enumerate(active_blocks):
        ep_list = epitopes_by_block[block_key]
        default_linker = block_linkers[block_key]
        is_last_block = b_idx == len(active_blocks) - 1

        for e_idx, ep in enumerate(ep_list):
            prov = f" | {ep.classes_covered} | {ep.native_coords}" if ep.merged_from_epitopes and ";" in ep.merged_from_epitopes else ""
            _append(ep.epitope_type, f"{ep.epitope} [{ep.gene_symbol}]{prov}", ep.epitope)
            is_last_in_block = e_idx == len(ep_list) - 1
            if not is_last_in_block or not is_last_block:
                linker = overrides.get((block_key, e_idx), default_linker)
                _append("Linker", f"{block_key} Linker ({linker})", linker)

    # 4. Optional C-terminal His-tag (OFF by default)
    if his_tag_seq:
        _append("Tag", f"C-Terminal His-Tag ({his_tag_seq})", his_tag_seq)

    full_seq = "".join(seg.sequence for seg in segments)

    # Strict authenticity & integrity verification
    _clean_aa(full_seq, f"{construct_id} assembled sequence")
    if len(full_seq) != cursor - 1:
        raise RuntimeError(f"Coordinate length mismatch in {construct_id}.")
    for b_key in active_blocks:
        for ep in epitopes_by_block[b_key]:
            if ep.epitope not in full_seq:
                raise RuntimeError(f"Epitope '{ep.epitope}' missing from assembled {construct_id}.")

    return full_seq, segments


def _find_cached_db(data_dir: Path, candidates: Sequence[str]) -> Optional[Path]:
    for name in candidates:
        p = data_dir / name
        if p.exists() and p.stat().st_size > 100:
            return p
    return None


def _iter_fasta_records(path: Path) -> Iterable[Tuple[str, str]]:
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
                    yield cur_acc, "".join(cur_seq).upper()
                parts = s[1:].split("|")
                cur_acc = parts[1].strip().upper() if len(parts) >= 2 else s[1:].split()[0].strip().upper()
                cur_seq = []
            else:
                cur_seq.append(s)
        if cur_acc and cur_seq:
            yield cur_acc, "".join(cur_seq).upper()


def _scan_peptides_against_fasta(
    peptides: Set[str],
    fasta_path: Optional[Path],
) -> Dict[str, Set[str]]:
    """
    Streaming exact-match lookup of a small set of query peptides (8-mers and 9-mers)
    against a FASTA/FASTA.GZ file. Returns {peptide: {matching_accessions...}}.
    """
    hits: Dict[str, Set[str]] = {}
    if not fasta_path or not peptides:
        return hits

    by_len: Dict[int, Set[str]] = {}
    for pep in peptides:
        by_len.setdefault(len(pep), set()).add(pep)

    lengths = sorted(by_len.keys())
    for acc, seq in _iter_fasta_records(fasta_path):
        seq_len = len(seq)
        for k in lengths:
            if seq_len < k:
                continue
            targets = by_len[k]
            for i in range(0, seq_len - k + 1):
                sub = seq[i : i + k]
                if sub in targets:
                    hits.setdefault(sub, set()).add(acc)
    return hits


def run_junction_neo_peptide_audit(
    arch_rows: Sequence[Dict[str, Any]],
    all_segments: Sequence[ConstructSegment],
    epitopes_by_block: Dict[str, List[EpitopeRecord]],
    adjuvants: Sequence[AdjuvantSpec],
    data_dir: Path,
) -> Tuple[List[Dict[str, Any]], Dict[str, Dict[str, int]]]:
    """
    Extract all 8-mer and 9-mer windows spanning every linker boundary across assembled
    constructs and scan against local cached UniProtKB Allergen (KW-0020), Toxin (KW-0800),
    and Human Reviewed Proteome (9606) databases (excluding construct's own parent accessions).
    """
    seq_by_cid = {r["construct_id"]: r["construct_sequence"] for r in arch_rows}
    adj_acc_by_cid = {
        f"MESV_Construct_{idx}": adj.uniprot_id.upper()
        for idx, adj in enumerate(adjuvants, start=1)
        if adj.source_type == "uniprot"
    }
    parent_epitope_accs: Set[str] = set()
    for ep_list in epitopes_by_block.values():
        for ep in ep_list:
            if ep.uniprot_accession and ep.uniprot_accession != "Unknown":
                parent_epitope_accs.add(ep.uniprot_accession.upper())

    windows: List[Dict[str, Any]] = []
    all_peptides: Set[str] = set()

    for seg in all_segments:
        if seg.component_type != "Linker":
            continue
        cid = seg.construct_id
        full_seq = seq_by_cid.get(cid, "")
        n_seq = len(full_seq)
        # 0-based inclusive linker bounds
        l_start0 = seg.start_pos - 1
        l_end0 = seg.end_pos - 1

        seen_win: Set[Tuple[int, int]] = set()
        for k in (8, 9):
            w_lo = max(0, l_start0 - (k - 1))
            w_hi = min(n_seq - k, l_end0)
            for ws in range(w_lo, w_hi + 1):
                we = ws + k - 1
                # Must strictly span linker boundary: overlap linker AND at least 1 flanking residue
                overlaps_linker = not (we < l_start0 or ws > l_end0)
                has_flanking = (ws < l_start0) or (we > l_end0)
                if not (overlaps_linker and has_flanking):
                    continue
                if (ws, we) in seen_win:
                    continue
                seen_win.add((ws, we))
                pep = full_seq[ws : we + 1]
                all_peptides.add(pep)
                windows.append(
                    {
                        "construct_id": cid,
                        "linker_name": seg.component_name,
                        "linker_seq": seg.sequence,
                        "window_len": k,
                        "start_pos": ws + 1,
                        "end_pos": we + 1,
                        "junction_peptide": pep,
                    }
                )

    allergen_db = _find_cached_db(
        data_dir,
        ["uniprot_reviewed_allergens_kw0020.fasta.gz", "uniprot_reviewed_allergens.fasta.gz", "uniprot_reviewed_allergens.fasta"],
    )
    toxin_db = _find_cached_db(
        data_dir,
        ["uniprot_reviewed_toxins_kw0800.fasta.gz", "uniprot_reviewed_toxins.fasta.gz", "uniprot_reviewed_toxins.fasta"],
    )
    human_db = _find_cached_db(data_dir, ["uniprot_human_reviewed_9606.fasta.gz"])

    allergen_hits = _scan_peptides_against_fasta(all_peptides, allergen_db)
    toxin_hits = _scan_peptides_against_fasta(all_peptides, toxin_db)
    human_hits = _scan_peptides_against_fasta(all_peptides, human_db)

    audit_rows: List[Dict[str, Any]] = []
    summary_by_cid: Dict[str, Dict[str, int]] = {
        r["construct_id"]: {
            "total_junction_windows": 0,
            "junction_allergen_hits": 0,
            "junction_toxin_hits": 0,
            "junction_human_mimicry_hits": 0,
        }
        for r in arch_rows
    }

    for w in windows:
        cid = w["construct_id"]
        pep = w["junction_peptide"]
        a_accs = sorted(allergen_hits.get(pep, set()))
        t_accs = sorted(toxin_hits.get(pep, set()))
        excl_accs = set(parent_epitope_accs)
        if cid in adj_acc_by_cid:
            excl_accs.add(adj_acc_by_cid[cid])
        h_accs = sorted(acc for acc in human_hits.get(pep, set()) if acc not in excl_accs)

        st = "FAIL" if (a_accs or t_accs) else ("WARN" if h_accs else "PASS")
        s_dict = summary_by_cid[cid]
        s_dict["total_junction_windows"] += 1
        if a_accs:
            s_dict["junction_allergen_hits"] += 1
        if t_accs:
            s_dict["junction_toxin_hits"] += 1
        if h_accs:
            s_dict["junction_human_mimicry_hits"] += 1

        audit_rows.append(
            {
                **w,
                "allergen_hit": ";".join(a_accs[:5]) if a_accs else "NONE",
                "toxin_hit": ";".join(t_accs[:5]) if t_accs else "NONE",
                "human_mimicry_hit": ";".join(h_accs[:5]) if h_accs else "NONE",
                "audit_status": st,
            }
        )

    return audit_rows, summary_by_cid


def _junction_windows_for_pair(left_seq: str, linker: str, right_seq: str) -> Set[str]:
    joined = left_seq[-8:] + linker + right_seq[:8]
    l_start = len(left_seq[-8:])
    l_end = l_start + len(linker) - 1
    wins: Set[str] = set()
    for k in (8, 9):
        w_lo = max(0, l_start - (k - 1))
        w_hi = min(len(joined) - k, l_end)
        for ws in range(w_lo, w_hi + 1):
            we = ws + k - 1
            if not (we < l_start or ws > l_end) and ((ws < l_start) or (we > l_end)):
                wins.add(joined[ws : we + 1])
    return wins


def _junction_motif_penalty(left_seq: str, linker: str, right_seq: str) -> int:
    joined = left_seq[-4:] + linker + right_seq[:4]
    pen = 0
    if re.search(r"N[^P][ST]", joined):
        pen += 1
    if "CC" in joined:
        pen += 1
    return pen


def optimize_block_order_and_linkers(
    epitopes_by_block: Dict[str, List[EpitopeRecord]],
    block_order: Sequence[str],
    block_linkers: Dict[str, str],
    adjuvants: Sequence[AdjuvantSpec],
    data_dir: Path,
    seed: int = 42,
) -> Tuple[Dict[str, List[EpitopeRecord]], Dict[Tuple[str, int], str], Dict[str, Any]]:
    """
    Deterministic-seed within-block order & linker swap optimizer to minimize junction
    self-match/allergen/toxin/motif hits toward 0 (preserving parent/adjuvant self-exclusion).
    """
    rng = random.Random(seed)
    candidate_linkers = ["AAY", "GPGPG", "KK", "EAAAK"]

    parent_accs: Set[str] = set()
    for ep_list in epitopes_by_block.values():
        for ep in ep_list:
            if ep.uniprot_accession and ep.uniprot_accession != "Unknown":
                parent_accs.add(ep.uniprot_accession.upper())
    for adj in adjuvants:
        if adj.source_type == "uniprot" and adj.uniprot_id:
            parent_accs.add(adj.uniprot_id.upper())

    all_seqs: Set[str] = {ep.epitope for ep_list in epitopes_by_block.values() for ep in ep_list}
    all_peptides: Set[str] = set()
    for s1 in all_seqs:
        for s2 in all_seqs:
            if s1 == s2:
                continue
            for lnk in candidate_linkers:
                all_peptides.update(_junction_windows_for_pair(s1, lnk, s2))

    allergen_db = _find_cached_db(
        data_dir,
        ["uniprot_reviewed_allergens_kw0020.fasta.gz", "uniprot_reviewed_allergens.fasta.gz", "uniprot_reviewed_allergens.fasta"],
    )
    toxin_db = _find_cached_db(
        data_dir,
        ["uniprot_reviewed_toxins_kw0800.fasta.gz", "uniprot_reviewed_toxins.fasta.gz", "uniprot_reviewed_toxins.fasta"],
    )
    human_db = _find_cached_db(data_dir, ["uniprot_human_reviewed_9606.fasta.gz"])

    alg_hits = _scan_peptides_against_fasta(all_peptides, allergen_db)
    tox_hits = _scan_peptides_against_fasta(all_peptides, toxin_db)
    hum_hits = _scan_peptides_against_fasta(all_peptides, human_db)

    pair_cost_cache: Dict[Tuple[str, str, str], int] = {}

    def _pair_cost_details(s1: str, lnk: str, s2: str) -> Dict[str, Any]:
        wins = _junction_windows_for_pair(s1, lnk, s2)
        alg_p = 0
        tox_p = 0
        hum_p = 0
        reasons: List[str] = []
        for w in sorted(wins):
            if alg_hits.get(w):
                alg_p += 10
                reasons.append(f"allergen_hit:{w}({','.join(sorted(alg_hits[w])[:3])})")
            if tox_hits.get(w):
                tox_p += 10
                reasons.append(f"toxin_hit:{w}({','.join(sorted(tox_hits[w])[:3])})")
            h_ext = [a for a in hum_hits.get(w, set()) if a not in parent_accs]
            if h_ext:
                hum_p += 5
                reasons.append(f"human_mimicry:{w}({','.join(sorted(h_ext)[:3])})")
        joined_motif = s1[-4:] + lnk + s2[:4]
        nglyc_p = 1 if re.search(r"N[^P][ST]", joined_motif) else 0
        dicys_p = 1 if "CC" in joined_motif else 0
        if nglyc_p:
            reasons.append(f"nglyc_motif_N[^P][ST]:{joined_motif}")
        if dicys_p:
            reasons.append(f"dicys_motif_CC:{joined_motif}")
        total_p = alg_p + tox_p + hum_p + nglyc_p + dicys_p
        return {
            "total": total_p,
            "allergen_penalty": alg_p,
            "toxin_penalty": tox_p,
            "human_mimicry_penalty": hum_p,
            "nglyc_motif_penalty": nglyc_p,
            "dicys_motif_penalty": dicys_p,
            "reasons": reasons,
        }

    def _pair_cost(s1: str, lnk: str, s2: str) -> int:
        key = (s1, lnk, s2)
        if key in pair_cost_cache:
            return pair_cost_cache[key]
        cost = _pair_cost_details(s1, lnk, s2)["total"]
        pair_cost_cache[key] = cost
        return cost

    opt_blocks: Dict[str, List[EpitopeRecord]] = {k: list(v) for k, v in epitopes_by_block.items()}
    linker_overrides: Dict[Tuple[str, int], str] = {}
    initial_total = 0
    optimized_total = 0
    swaps_applied = 0
    residual_junctions: List[Dict[str, Any]] = []
    residual_totals = {
        "allergen_penalty": 0,
        "toxin_penalty": 0,
        "human_mimicry_penalty": 0,
        "nglyc_motif_penalty": 0,
        "dicys_motif_penalty": 0,
    }

    for blk in block_order:
        eps = opt_blocks.get(blk, [])
        if len(eps) < 2:
            continue
        def_lnk = block_linkers[blk]
        init_cost = sum(_pair_cost(eps[i].epitope, def_lnk, eps[i + 1].epitope) for i in range(len(eps) - 1))
        initial_total += init_cost

        best_order = list(eps)
        best_cost = init_cost
        if best_cost > 0:
            cur = list(eps)
            for _ in range(min(400, max(50, len(eps) * len(eps) * 8))):
                i, j = rng.sample(range(len(cur)), 2)
                cur[i], cur[j] = cur[j], cur[i]
                c = sum(_pair_cost(cur[k].epitope, def_lnk, cur[k + 1].epitope) for k in range(len(cur) - 1))
                if c < best_cost:
                    best_cost = c
                    best_order = list(cur)
                    if best_cost == 0:
                        break
                else:
                    cur[i], cur[j] = cur[j], cur[i]

        opt_blocks[blk] = best_order
        # Linker swap pass for any remaining non-zero within-block junction
        blk_final_cost = 0
        for i in range(len(best_order) - 1):
            s1 = best_order[i].epitope
            s2 = best_order[i + 1].epitope
            c_def = _pair_cost(s1, def_lnk, s2)
            chosen_l = def_lnk
            chosen_c = c_def
            if c_def > 0:
                best_l = def_lnk
                best_lc = c_def
                for cand_l in candidate_linkers:
                    if len(cand_l) <= len(def_lnk) + 2:
                        c_cand = _pair_cost(s1, cand_l, s2)
                        if c_cand < best_lc:
                            best_lc = c_cand
                            best_l = cand_l
                if best_l != def_lnk:
                    linker_overrides[(blk, i)] = best_l
                    swaps_applied += 1
                chosen_l = best_l
                chosen_c = best_lc
            blk_final_cost += chosen_c
            if chosen_c > 0:
                det = _pair_cost_details(s1, chosen_l, s2)
                for k_pen in residual_totals:
                    residual_totals[k_pen] += det[k_pen]
                residual_junctions.append(
                    {
                        "block": blk,
                        "junction_index": i,
                        "left_epitope": s1,
                        "linker": chosen_l,
                        "right_epitope": s2,
                        "penalty_points": det["total"],
                        "reasons": det["reasons"],
                    }
                )
        optimized_total += blk_final_cost

    residual_penalty_breakdown: Dict[str, Any] = {}
    if optimized_total > 0:
        residual_penalty_breakdown = {
            "total_residual_penalty": optimized_total,
            **residual_totals,
            "junctions": residual_junctions,
        }

    summary = {
        "seed": seed,
        "initial_junction_penalty": initial_total,
        "optimized_junction_penalty": optimized_total,
        "linker_swaps_applied": swaps_applied,
        "residual_penalty_breakdown": residual_penalty_breakdown,
    }
    return opt_blocks, linker_overrides, summary


def write_csv(path: Path, rows: Sequence[Dict[str, Any]]) -> None:
    if not rows:
        return
    fieldnames = list(rows[0].keys())
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)


def write_constructs_fasta(path: Path, arch_rows: Sequence[Dict[str, Any]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for r in arch_rows:
            header = (
                f">{r['construct_id']}|adjuvant={r['adjuvant_name']}|uniprot={r['adjuvant_uniprot_id']}"
                f"|len={r['total_length_aa']}aa|epitopes={r['total_epitopes']}"
                f"|padre={r['padre_included']}|histag={r['his_tag_included']}"
            )
            seq = r["construct_sequence"]
            wrapped = "\n".join(seq[i : i + 80] for i in range(0, len(seq), 80))
            fh.write(f"{header}\n{wrapped}\n")


def generate_construct_schematic(
    fig_path: Path,
    arch_rows: Sequence[Dict[str, Any]],
    all_segments: Sequence[ConstructSegment],
) -> None:
    if plt is None or patches is None or not arch_rows:
        return

    n_constructs = len(arch_rows)
    fig_height = max(4.2, 2.1 + 1.55 * n_constructs)
    fig, ax = plt.subplots(figsize=(13.8, fig_height), dpi=160)

    color_map = {
        "Adjuvant": "#7c3aed",
        "PADRE": "#db2777",
        "MHC-I": "#0f766e",
        "MHC-II": "#b45309",
        "Linear-B-cell": "#1d4ed8",
        "Linker": "#cbd5e1",
        "Tag": "#475569",
    }

    segs_by_construct: Dict[str, List[ConstructSegment]] = {}
    for seg in all_segments:
        segs_by_construct.setdefault(seg.construct_id, []).append(seg)

    max_len = max(int(r["total_length_aa"]) for r in arch_rows)
    bar_h = 0.42

    for row_idx, r in enumerate(arch_rows):
        cid = r["construct_id"]
        y_center = n_constructs - 1 - row_idx
        segs = segs_by_construct.get(cid, [])

        # Merge contiguous epitope+linker runs of the same major domain for clean visual blocks
        # while drawing Adjuvant, PADRE, CTL block, HTL block, B-Cell block, and Tag distinctly
        for seg in segs:
            x0 = seg.start_pos - 1
            width = seg.length_aa
            col = color_map.get(seg.component_type, "#94a3b8")
            edge = "#ffffff" if seg.component_type != "Linker" else "none"
            rect = patches.Rectangle(
                (x0, y_center - bar_h / 2),
                width,
                bar_h,
                facecolor=col,
                edgecolor=edge,
                linewidth=0.4 if seg.component_type != "Linker" else 0.0,
            )
            ax.add_patch(rect)

        # Label each major domain span cleanly above the bar
        # Compute spans for Adjuvant, PADRE, MHC-I, MHC-II, Linear-B-cell
        domain_spans: List[Tuple[str, int, int]] = []
        for dtype, dlabel in [
            ("Adjuvant", r["adjuvant_name"]),
            ("PADRE", "PADRE"),
            ("MHC-I", f"CTL ({r['ctl_count']})"),
            ("MHC-II", f"HTL ({r['htl_count']})"),
            ("Linear-B-cell", f"B-Cell ({r['bcell_count']})"),
            ("Tag", "6xHis"),
        ]:
            matching = [s for s in segs if s.component_type == dtype]
            if matching:
                domain_spans.append((dlabel, matching[0].start_pos, matching[-1].end_pos))

        for dlabel, d_start, d_end in domain_spans:
            mid = (d_start + d_end) / 2.0
            span_w = d_end - d_start + 1
            if span_w >= max_len * 0.045:
                ax.text(
                    mid,
                    y_center + bar_h / 2 + 0.08,
                    dlabel,
                    ha="center",
                    va="bottom",
                    fontsize=7.8,
                    fontweight="bold",
                    color="#0f172a",
                )

        # Total length badge at C-terminus
        tot_len = int(r["total_length_aa"])
        ax.text(
            tot_len + max_len * 0.015,
            y_center,
            f"{tot_len} aa",
            ha="left",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="#0f172a",
        )

    y_ticks = [n_constructs - 1 - i for i in range(n_constructs)]
    y_labels = [f"{r['construct_id']}\n({r['adjuvant_name']})" for r in arch_rows]
    ax.set_yticks(y_ticks)
    ax.set_yticklabels(y_labels, fontsize=8.8, fontweight="bold")
    ax.set_xlim(0, max_len * 1.12)
    ax.set_ylim(-0.65, n_constructs - 0.15)
    ax.set_xlabel("Amino Acid Position (N-terminus -> C-terminus)")
    ax.set_title("Step 2.3: Assembled Multi-Epitope Subunit Vaccine (MESV) Construct Architecture", pad=16)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    legend_handles = [
        patches.Patch(color=color_map["Adjuvant"], label="N-Terminal Adjuvant"),
        patches.Patch(color=color_map["PADRE"], label="PADRE Helper"),
        patches.Patch(color=color_map["MHC-I"], label="MHC-I (CTL) Block"),
        patches.Patch(color=color_map["MHC-II"], label="MHC-II (HTL) Block"),
        patches.Patch(color=color_map["Linear-B-cell"], label="Linear B-Cell Block"),
        patches.Patch(color=color_map["Linker"], label="Linkers (EAAAK/AAY/GPGPG/KK)"),
    ]
    if any(r["his_tag_included"] == "YES" for r in arch_rows):
        legend_handles.append(patches.Patch(color=color_map["Tag"], label="C-Terminal His-Tag"))

    ax.legend(
        handles=legend_handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.15),
        ncol=min(4, len(legend_handles)),
        frameon=True,
        facecolor="white",
        edgecolor="#e2e8f0",
        fontsize=8.2,
    )

    plt.tight_layout()
    fig_path.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(fig_path, bbox_inches="tight")
    plt.close(fig)


def update_figure_captions_json(
    figs_dir: Path,
    fig_filename: str,
    metrics_payload: Dict[str, Any],
    arch_rows: Sequence[Dict[str, Any]],
) -> None:
    cap_file = figs_dir / "captions.json"
    captions: Dict[str, str] = {}
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    p = metrics_payload["parameters"]
    c = metrics_payload["counts"]
    construct_blurbs = ", ".join(
        f"{r['construct_id']} ({r['adjuvant_name']}: {r['total_length_aa']} aa)"
        for r in arch_rows
    )
    captions[fig_filename] = (
        f"Step 2.3 Multi-Epitope Subunit Vaccine (MESV) Construct Architecture ({p['assembly_mode']}). "
        f"Assembled {c['constructs_assembled']} vaccine construct(s) combining {c['ctl_epitopes']} MHC-I (CTL), "
        f"{c['htl_epitopes']} MHC-II (HTL), and {c['bcell_epitopes']} Linear B-cell epitopes "
        f"in block order {' -> '.join(p['block_order'])} using linkers "
        f"Adjuvant={p['adjuvant_linker']}, CTL={p['ctl_linker']}, HTL={p['htl_linker']}, B-Cell={p['bcell_linker']} "
        f"(PADRE included: {p['include_padre']}; C-terminal His-tag included: {p['add_his_tag']}). "
        f"Construct lengths: {construct_blurbs}. Each bar scales proportionally from N-terminus to C-terminus "
        f"for downstream physicochemical, allergenicity/toxicity, and 3D structural selection."
    )
    cap_file.write_text(json.dumps(captions, indent=2), encoding="utf-8")


def write_step_summary_markdown(
    summary_path: Path,
    metrics_payload: Dict[str, Any],
    arch_rows: Sequence[Dict[str, Any]],
) -> None:
    p = metrics_payload["parameters"]
    c = metrics_payload["counts"]

    table_lines = [
        "| Construct ID | Adjuvant | UniProt / Source | Mature Region | Adjuvant Len | Total Len (aa) | Epitopes (CTL/HTL/B) | Biological Rationale |",
        "| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |",
    ]
    for r in arch_rows:
        table_lines.append(
            f"| **{r['construct_id']}** | {r['adjuvant_name']} | `{r['adjuvant_uniprot_id']}` | "
            f"{r['adjuvant_region']} | {r['adjuvant_length_aa']} | **{r['total_length_aa']}** | "
            f"{r['ctl_count']} / {r['htl_count']} / {r['bcell_count']} | {r['biological_rationale']} |"
        )
    arch_table_md = "\n".join(table_lines)

    j_summary = metrics_payload.get("junction_audit_summary", {})
    j_lines = []
    for cid, js in j_summary.items():
        j_lines.append(
            f"  - `{cid}`: **{js['total_junction_windows']}** linker-spanning 8/9-mer windows audited "
            f"(Allergen hits: `{js['junction_allergen_hits']}`, Toxin hits: `{js['junction_toxin_hits']}`, "
            f"Human mimicry hits: `{js['junction_human_mimicry_hits']}`)"
        )
    junction_md = "\n".join(j_lines) if j_lines else "  - Not available"

    md_text = f"""# Step 2.3: Multi-Epitope Subunit Vaccine (MESV) Construct Assembly

- **Status:** `{metrics_payload['status']}` (`qc_status`: `{metrics_payload['qc_status']}`).
- **Assembly Mode:** `{p['assembly_mode']}`.
- **Constructs Assembled:** **{c['constructs_assembled']}** vaccine construct(s) ready for downstream physicochemical, safety, and 3D structural evaluation.
- **Epitope Composition:** **{c['ctl_epitopes']} MHC-I (CTL)** + **{c['htl_epitopes']} MHC-II (HTL)** + **{c['bcell_epitopes']} Linear B-Cell** = **{c['total_input_epitopes']}** shortlisted epitopes (Block Order: `{' -> '.join(p['block_order'])}`).
- **Linkers & Auxiliary Elements:** Adjuvant/PADRE Linker: `{p['adjuvant_linker']}` | CTL Linker: `{p['ctl_linker']}` | HTL Linker: `{p['htl_linker']}` | B-Cell Linker: `{p['bcell_linker']}` | PADRE (`{p['padre_sequence'] if p['include_padre'] else 'Excluded'}`) | C-Terminal His-Tag: `{p['his_tag_sequence'] if p['add_his_tag'] else 'Excluded (deferred to cloning)'}`.

## Assembled MESV Construct Architecture & Adjuvant Rationale

{arch_table_md}

## Junctional Neo-Peptide & Self-Mimicry Audit

{junction_md}

## Output Files (Handoff to Physicochemical & 3D Validation)

- Assembled constructs FASTA: `sequences/step2_3_mesv_constructs.fasta`
- Construct architecture summary CSV: `tables/step2_3_construct_architecture.csv`
- Residue-level component map CSV: `tables/step2_3_construct_components.csv`
- Junctional neo-peptide audit CSV: `tables/step2_3_junction_audit.csv`
- Domain architecture schematic: `figures/step2_3_construct_schematic.png`
"""
    summary_path.write_text(md_text, encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Step 2.3: Dynamic Multi-Epitope Subunit Vaccine (MESV) Construct Assembly.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument(
        "--run-dir",
        required=True,
        help="Active run directory (e.g. results/GSE52778_run).",
    )
    parser.add_argument(
        "--master-csv",
        default=None,
        help="Optional override path to step2_2c_master_selected_epitopes.csv.",
    )
    parser.add_argument(
        "--adjuvant",
        action="append",
        default=[],
        help=(
            "Repeatable adjuvant specification: 'Label|UniProtID|Biological rationale' "
            "or 'Label|SEQ:<raw_aa>|Biological rationale' or bare UniProtID."
        ),
    )
    parser.add_argument(
        "--adjuvants-file",
        default=None,
        help="Optional path to .json, .csv, or .txt file listing adjuvant specifications.",
    )
    parser.add_argument(
        "--adjuvant-linker",
        default="EAAAK",
        help="Rigid linker separating Adjuvant (and PADRE) from epitope blocks (default: EAAAK).",
    )
    parser.add_argument(
        "--ctl-linker",
        default="AAY",
        help="Linker joining MHC-I (CTL) epitopes (default: AAY).",
    )
    parser.add_argument(
        "--htl-linker",
        default="GPGPG",
        help="Linker joining MHC-II (HTL) epitopes (default: GPGPG).",
    )
    parser.add_argument(
        "--bcell-linker",
        default="KK",
        help="Linker joining Linear B-cell epitopes (default: KK).",
    )
    parser.add_argument(
        "--block-order",
        default="CTL,HTL,BCELL",
        help="N-to-C order of epitope blocks (default: CTL,HTL,BCELL).",
    )
    parser.add_argument(
        "--padre-seq",
        default=DEFAULT_PADRE_SEQ,
        help=f"Universal Pan HLA-DR helper sequence (default: {DEFAULT_PADRE_SEQ}).",
    )
    parser.add_argument(
        "--no-padre",
        action="store_true",
        help="Exclude universal PADRE helper epitope from constructs.",
    )
    parser.add_argument(
        "--add-his-tag",
        action="store_true",
        help="Append C-terminal 6xHis purification tag (default: False; deferred to in-silico cloning).",
    )
    parser.add_argument(
        "--his-tag-seq",
        default=DEFAULT_HIS_TAG_SEQ,
        help=f"C-terminal purification tag sequence when --add-his-tag is enabled (default: {DEFAULT_HIS_TAG_SEQ}).",
    )
    parser.add_argument(
        "--full-adjuvant-seq",
        action="store_true",
        help="Keep full UniProt precursor sequence instead of stripping Signal/Propeptide.",
    )
    parser.add_argument(
        "--max-construct-aa",
        type=int,
        default=400,
        help="Maximum allowed construct length in amino acids (default: 400).",
    )
    parser.add_argument(
        "--assembly-mode",
        choices=["merged_consensus", "separate_blocks"],
        default=None,
        help="Assembly mode (default: merged_consensus when cross-class overlaps exist, else separate_blocks).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Deterministic seed for within-block order & linker swap optimizer (default: 42).",
    )
    parser.add_argument(
        "--mode-label",
        default="Option 1: Context-Aware Agent-Assisted MESV Assembly",
        help="Provenance label recorded in metrics/summary (Option 1 vs Option 2).",
    )
    parser.add_argument(
        "--timeout",
        type=int,
        default=60,
        help="HTTP timeout in seconds for UniProtKB API requests (default: 60).",
    )
    parser.add_argument(
        "--skip-preflight",
        action="store_true",
        help="Skip lightweight UniProtKB REST API preflight check.",
    )
    return parser.parse_args()


def main() -> int:
    start_time = time.perf_counter()
    args = parse_args()
    run_dir = Path(args.run_dir)
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    metrics_dir = run_dir / "metrics"
    figs_dir = run_dir / "figures"
    cache_dir = run_dir / "cache" / "step2_3"

    for d in (tables_dir, seqs_dir, metrics_dir, figs_dir, cache_dir):
        d.mkdir(parents=True, exist_ok=True)

    raw_adj_specs: List[str] = list(args.adjuvant or [])
    if args.adjuvants_file:
        raw_adj_specs.extend(load_adjuvants_from_file(Path(args.adjuvants_file)))

    if not raw_adj_specs:
        raw_adj_specs = list(DEFAULT_COMPACT_ADJUVANTS)
        print(
            "[Step 2.3] No --adjuvant specified; using default compact 3-adjuvant panel (hBD-3, 50S_L7_L12, RS09).",
            flush=True,
        )

    master_csv = Path(args.master_csv) if args.master_csv else (tables_dir / "step2_2c_master_selected_epitopes.csv")
    epitopes_by_block = load_selected_epitopes(master_csv)
    total_epitopes = sum(len(v) for v in epitopes_by_block.values())
    if total_epitopes == 0:
        raise RuntimeError(f"No valid epitopes found in {master_csv}.")

    block_order = parse_block_order(args.block_order)
    adj_linker = _clean_aa(args.adjuvant_linker, "--adjuvant-linker")
    block_linkers = {
        "CTL": _clean_aa(args.ctl_linker, "--ctl-linker"),
        "HTL": _clean_aa(args.htl_linker, "--htl-linker"),
        "BCELL": _clean_aa(args.bcell_linker, "--bcell-linker"),
    }
    padre_seq = None if args.no_padre else _clean_aa(args.padre_seq, "--padre-seq")
    his_tag_seq = _clean_aa(args.his_tag_seq, "--his-tag-seq") if args.add_his_tag else None

    # Resolve assembly mode (default merged_consensus when cross-class overlaps exist)
    overlaps_detected = has_cross_class_overlaps(epitopes_by_block)
    resolved_assembly_mode = args.assembly_mode or ("merged_consensus" if overlaps_detected else "separate_blocks")

    # Preflight check on first UniProt accession if any UniProt-backed adjuvant is requested
    first_uniprot_acc: Optional[str] = None
    for spec_str in raw_adj_specs:
        parts = [p.strip() for p in spec_str.split("|")]
        tok = parts[0] if len(parts) == 1 else parts[1]
        if UNIPROT_ACC_RE.match(tok):
            first_uniprot_acc = tok.upper()
            break

    if first_uniprot_acc and not args.skip_preflight:
        print(f"[Step 2.3] Running UniProtKB REST API preflight check ({first_uniprot_acc})...", flush=True)
        run_uniprot_preflight(first_uniprot_acc, timeout=min(args.timeout, 30))
        print("[Step 2.3] UniProtKB preflight PASSED.", flush=True)

    adjuvants: List[AdjuvantSpec] = []
    for spec_str in raw_adj_specs:
        adj = resolve_adjuvant_spec(
            raw_spec=spec_str,
            cache_dir=cache_dir,
            keep_full_precursor=args.full_adjuvant_seq,
            timeout=args.timeout,
        )
        print(
            f"[Step 2.3] Loaded adjuvant '{adj.label}' ({adj.uniprot_id}, {len(adj.sequence)} aa, {adj.region_note}).",
            flush=True,
        )
        adjuvants.append(adj)

    max_adj_len = max(len(a.sequence) + (0 if a.sequence.startswith("M") else 1) for a in adjuvants)
    max_overhead_aa = (
        max_adj_len
        + len(adj_linker)
        + ((len(padre_seq) + len(adj_linker)) if padre_seq else 0)
        + (len(his_tag_seq) if his_tag_seq else 0)
    )

    consensus_provenance_rows: List[Dict[str, Any]] = []
    merged_epitope_audit: List[Dict[str, Any]] = []
    if resolved_assembly_mode == "merged_consensus":
        epitopes_by_block, consensus_provenance_rows, merged_epitope_audit = build_merged_consensus_blocks(
            epitopes_by_block,
            ctl_linker=block_linkers["CTL"],
            htl_linker=block_linkers["HTL"],
            return_audit=True,
        )

    epitopes_by_block = enforce_compact_constraints(
        epitopes_by_block=epitopes_by_block,
        block_order=block_order,
        block_linkers=block_linkers,
        max_construct_aa=args.max_construct_aa,
        max_overhead_aa=max_overhead_aa,
        prevent_cross_block_dups=(resolved_assembly_mode == "separate_blocks"),
    )

    epitopes_by_block, junction_linker_overrides, optimizer_summary = optimize_block_order_and_linkers(
        epitopes_by_block=epitopes_by_block,
        block_order=block_order,
        block_linkers=block_linkers,
        adjuvants=adjuvants,
        data_dir=run_dir / "data",
        seed=args.seed,
    )
    total_epitopes = sum(len(v) for v in epitopes_by_block.values())

    arch_rows: List[Dict[str, Any]] = []
    all_segments: List[ConstructSegment] = []
    warnings_list: List[str] = []

    for idx, adj in enumerate(adjuvants, start=1):
        cid = f"MESV_Construct_{idx}"
        initiator_m_prepended = not adj.sequence.startswith("M")
        full_seq, segs = assemble_single_construct(
            construct_id=cid,
            adjuvant=adj,
            epitopes_by_block=epitopes_by_block,
            block_order=block_order,
            adjuvant_linker=adj_linker,
            block_linkers=block_linkers,
            padre_seq=padre_seq,
            his_tag_seq=his_tag_seq,
            junction_linker_overrides=junction_linker_overrides,
        )
        all_segments.extend(segs)
        linker_count = sum(1 for s in segs if s.component_type == "Linker")

        # BIO-V2-19: Explicit E. coli expression caveat for hBD-3 (P81534)
        is_hbd3 = (
            str(adj.uniprot_id).strip().upper() == "P81534"
            or "hbd-3" in adj.label.lower()
            or "hbd3" in adj.label.lower()
        )
        expression_caveat = ""
        if is_hbd3:
            expression_caveat = (
                "hBD-3 (P81534) contains 6 Cysteines (3 native disulfide bonds; high disulfide scrambling risk) "
                "and is strongly bactericidal against E. coli. For recombinant production, use an oxidizing strain "
                "(SHuffle/Origami), inclusion-body refolding, or mRNA/mammalian delivery; prefer 50S_L7_L12 or "
                "RS09 for soluble E. coli expression."
            )
            warnings_list.append(f"{cid} ({adj.label}/P81534): {expression_caveat}")

        arch_rows.append(
            {
                "construct_id": cid,
                "adjuvant_name": adj.label,
                "adjuvant_source": adj.source_type,
                "adjuvant_uniprot_id": adj.uniprot_id,
                "adjuvant_organism": adj.organism,
                "adjuvant_region": adj.region_note,
                "adjuvant_length_aa": len(adj.sequence),
                "initiator_m_prepended": initiator_m_prepended,
                "expression_caveat": expression_caveat,
                "biological_rationale": adj.rationale,
                "padre_included": "YES" if padre_seq else "NO",
                "his_tag_included": "YES" if his_tag_seq else "NO",
                "block_order": " -> ".join(block_order),
                "linkers_used": f"Adj={adj_linker}; CTL={block_linkers['CTL']}; HTL={block_linkers['HTL']}; BCell={block_linkers['BCELL']}",
                "ctl_count": len(epitopes_by_block["CTL"]),
                "htl_count": len(epitopes_by_block["HTL"]),
                "bcell_count": len(epitopes_by_block["BCELL"]),
                "total_epitopes": total_epitopes,
                "linker_segments_count": linker_count,
                "total_length_aa": len(full_seq),
                "construct_sequence": full_seq,
            }
        )

    component_rows = [
        {
            "construct_id": s.construct_id,
            "segment_index": s.segment_index,
            "component_type": s.component_type,
            "component_name": s.component_name,
            "start_pos": s.start_pos,
            "end_pos": s.end_pos,
            "length_aa": s.length_aa,
            "sequence": s.sequence,
        }
        for s in all_segments
    ]

    fasta_path = seqs_dir / "step2_3_mesv_constructs.fasta"
    arch_csv = tables_dir / "step2_3_construct_architecture.csv"
    comp_csv = tables_dir / "step2_3_construct_components.csv"
    junction_csv = tables_dir / "step2_3_junction_audit.csv"
    fig_path = figs_dir / "step2_3_construct_schematic.png"
    metrics_path = metrics_dir / "step2_3_metrics.json"
    summary_md_path = metrics_dir / "step2_3_summary.md"

    junction_rows, junction_summary = run_junction_neo_peptide_audit(
        arch_rows=arch_rows,
        all_segments=all_segments,
        epitopes_by_block=epitopes_by_block,
        adjuvants=adjuvants,
        data_dir=run_dir / "data",
    )

    write_constructs_fasta(fasta_path, arch_rows)
    write_csv(arch_csv, arch_rows)
    write_csv(comp_csv, component_rows)
    write_csv(junction_csv, junction_rows)
    if consensus_provenance_rows:
        prov_csv = tables_dir / "step2_3_merged_consensus_provenance.csv"
        write_csv(prov_csv, consensus_provenance_rows)
    generate_construct_schematic(fig_path, arch_rows, all_segments)

    for cid, js in junction_summary.items():
        if js["junction_allergen_hits"] > 0 or js["junction_toxin_hits"] > 0:
            warnings_list.append(
                f"{cid}: Junctional neo-peptide audit detected {js['junction_allergen_hits']} allergen "
                f"and {js['junction_toxin_hits']} toxin window hit(s)."
            )

    # B-16: zero constructs assembled = progression FAIL (exit 1).
    run_status = "PASS" if len(arch_rows) >= 1 else "FAIL"
    if len(arch_rows) == 0:
        warnings_list.append("FAIL: 0 MESV constructs assembled; evaluation has no input.")
    metrics_payload = {
        "step": "2.3_construct_assembly",
        "step_name": "MESV Construct Assembly & Domain Architecture",
        "status": run_status,
        "qc_status": run_status,
        "input_master_csv": str(master_csv),
        "parameters": {
            "assembly_mode": resolved_assembly_mode,
            "mode_label": args.mode_label,
            "max_construct_aa": args.max_construct_aa,
            "optimizer_seed": args.seed,
            "cross_class_overlaps_detected": overlaps_detected,
            "adjuvant_linker": adj_linker,
            "ctl_linker": block_linkers["CTL"],
            "htl_linker": block_linkers["HTL"],
            "bcell_linker": block_linkers["BCELL"],
            "block_order": block_order,
            "include_padre": padre_seq is not None,
            "padre_sequence": padre_seq or "",
            "add_his_tag": his_tag_seq is not None,
            "his_tag_sequence": his_tag_seq or "",
            "full_adjuvant_seq": args.full_adjuvant_seq,
            "uniprot_preflight_passed": bool(first_uniprot_acc and not args.skip_preflight),
        },
        "counts": {
            "constructs_assembled": len(arch_rows),
            "ctl_epitopes": len(epitopes_by_block["CTL"]),
            "htl_epitopes": len(epitopes_by_block["HTL"]),
            "bcell_epitopes": len(epitopes_by_block["BCELL"]),
            "total_input_epitopes": total_epitopes,
            "min_construct_length_aa": min(r["total_length_aa"] for r in arch_rows),
            "max_construct_length_aa": max(r["total_length_aa"] for r in arch_rows),
        },
        "construct_summaries": [
            {
                "construct_id": r["construct_id"],
                "adjuvant_name": r["adjuvant_name"],
                "adjuvant_uniprot_id": r["adjuvant_uniprot_id"],
                "total_length_aa": r["total_length_aa"],
                "initiator_m_prepended": r["initiator_m_prepended"],
                "expression_caveat": r["expression_caveat"],
            }
            for r in arch_rows
        ],
        "merged_epitope_audit": merged_epitope_audit,
        "junction_audit_summary": junction_summary,
        "junction_optimizer_summary": optimizer_summary,
        "residual_penalty_breakdown": optimizer_summary.get("residual_penalty_breakdown", {}),
        "outputs": {
            "tables": [
                str(arch_csv),
                str(comp_csv),
                str(junction_csv),
            ],
            "figures": [str(fig_path)],
            "mesv_constructs_fasta": str(fasta_path),
            "construct_architecture_csv": str(arch_csv),
            "construct_components_csv": str(comp_csv),
            "junction_audit_csv": str(junction_csv),
            "summary_figure": str(fig_path),
            "summary_markdown": str(summary_md_path),
        },
        "warnings": warnings_list,
    }

    attach_stage2_telemetry(
        metrics_payload,
        start_time=start_time,
        step_id="step2_3",
        run_dir=run_dir,
        summary=f"Assembled {len(arch_rows)} MESV construct(s) ({resolved_assembly_mode})",
        input_files=[master_csv],
    )
    metrics_path.write_text(json.dumps(metrics_payload, indent=2), encoding="utf-8")
    update_figure_captions_json(figs_dir, fig_path.name, metrics_payload, arch_rows)
    write_step_summary_markdown(summary_md_path, metrics_payload, arch_rows)

    print(
        f"[Step 2.3] Completed. Assembled {len(arch_rows)} MESV construct(s) "
        f"({metrics_payload['counts']['min_construct_length_aa']}-{metrics_payload['counts']['max_construct_length_aa']} aa) "
        f"| FASTA -> {fasta_path}",
        flush=True,
    )
    return exit_code_for_status(run_status)


if __name__ == "__main__":
    sys.exit(main())