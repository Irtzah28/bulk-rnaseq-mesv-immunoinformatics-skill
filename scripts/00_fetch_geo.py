#!/usr/bin/env python3
"""
Stage 0 / Step 0.0: Authentic NCBI GEO RNA-Seq Dataset Downloader
Fetches official Series Matrix metadata, auto-detects species & genome build,
downloads official NCBI-computed raw counts (GRCh38.p13 / GRCm39), and exports
deterministic metrics and manuscript-ready summary into <run_dir>/metrics/.
"""

import argparse
import gzip
import json
import os
import re
import sys
import time
from pathlib import Path
import pandas as pd
import requests

from run_state import update_step_state
from stage1_utils import (
    CountValidationError,
    build_execution_telemetry,
    collect_reproducibility_manifest,
    detect_candidate_pairing_columns,
    utc_now_iso,
    validate_raw_count_matrix,
    write_failure_metrics,
    write_json_atomic,
)
from exit_codes import EXIT_CODE_EPILOG, exit_code_for_status


# B-08 (fail-closed species identity): NCBI recomputed RNA-seq counts exist
# only on the human (GRCh38.p13) and mouse (GRCm39) builds. Entrez GeneIDs
# overlap numerically across species, so accepting the other species' build
# silently relabels e.g. mouse loci with human genes/proteins downstream.
# There is therefore NO cross-build fallback: organism and build must match
# exactly, and any other/unknown organism fails here (provide local counts
# to Step 1.1 with an explicit --taxon-id downstream instead).
ORGANISM_GENOME_BUILD = {
    "Homo sapiens": "GRCh38.p13",
    "Mus musculus": "GRCm39",
}
BUILD_TAXON_ID = {"GRCh38.p13": 9606, "GRCm39": 10090}

ORGANISM_MAP = {
    "Homo sapiens": (9606, "hsapiens"),
    "Mus musculus": (10090, "mmusculus"),
    "Rattus norvegicus": (10116, "rnorvegicus"),
    "Danio rerio": (7955, "drerio"),
    "Drosophila melanogaster": (7227, "dmelanogaster"),
    "Caenorhabditis elegans": (6239, "celegans"),
    "Saccharomyces cerevisiae": (559292, "scerevisiae"),
    "Sus scrofa": (9823, "sscrofa"),
    "Bos taurus": (9913, "btaurus"),
    "Gallus gallus": (9031, "ggallus"),
    "Macaca mulatta": (9544, "mmulatta"),
    "Canis lupus familiaris": (9615, "cfamiliaris"),
    "Arabidopsis thaliana": (3702, "athaliana"),
}


def validate_gse(gse_id: str) -> str:
    gse = gse_id.strip().upper()
    if not re.match(r"^GSE\d+$", gse):
        sys.exit(f"ERROR: Invalid GEO ID '{gse_id}'. Expected format like 'GSE52778'.")
    return gse


def expected_counts_build(detected_organism: str | None, gse: str) -> tuple[str, str]:
    """Return the ONLY (genome_build, counts_filename) valid for this organism.

    Raises ValueError for unknown/other organisms: guessing a build would
    attach another species' gene identities to these samples (B-08).
    """
    build = ORGANISM_GENOME_BUILD.get(detected_organism or "")
    if build is None:
        raise ValueError(
            f"Organism '{detected_organism or 'Unknown'}' has no NCBI recomputed "
            f"RNA-seq count build (only Homo sapiens/GRCh38.p13 and Mus "
            f"musculus/GRCm39 are supported); refusing to substitute another "
            f"species' genome build for {gse}. Provide a local raw-counts "
            "matrix to Step 1.1 (scripts/01_ingest_clean.py) and pass an "
            "explicit --taxon-id to Steps 1.3/1.4 instead."
        )
    return build, f"{gse}_raw_counts_{build}_NCBI.tsv.gz"


def validate_species_build(detected_organism: str | None, genome_build: str | None) -> None:
    """Defense-in-depth: a downloaded build must belong to the organism."""
    expected = ORGANISM_GENOME_BUILD.get(detected_organism or "")
    if expected is None or genome_build != expected:
        raise ValueError(
            f"Species/build mismatch: organism '{detected_organism or 'Unknown'}' "
            f"requires build '{expected}' but counts are '{genome_build}'; "
            "refusing cross-species counts (Entrez IDs overlap across species)."
        )


# B-12: bounded, validated, atomic downloads. A single 60 s timeout used to
# kill Step 0.0 with no retry, a partial file could sit at the destination
# path, and failure metrics blamed the Series Matrix URL for a counts
# failure. Downloads now: retry transient failures (timeout/connection/
# 408/429/5xx) with exponential backoff, write to a temp file in the
# destination directory, validate (gzip integrity / header) BEFORE atomic
# promotion via os.replace, clean up partials, and record structured
# attribution in LAST_DOWNLOAD_ERROR. A failed re-download never clobbers
# a previously good file.
TRANSIENT_HTTP_STATUSES = {408, 429, 500, 502, 503, 504}
LAST_DOWNLOAD_ERROR: dict = {}
_DOWNLOAD_CFG: dict = {}
# Validator applied by download calls in main() for the current phase
# (Series Matrix vs counts have different header checks).
ACTIVE_DOWNLOAD_VALIDATOR = None


def resolve_download_config(retries=None, timeout=None, backoff_seconds=None) -> dict:
    """Download retry/timeout config: explicit arg > env > sane default.

    Defaults: 4 attempts per file, 60 s per-attempt timeout, 2 s initial
    backoff doubling per attempt (capped, Retry-After honoured up to 60 s).
    Env: GEO_DOWNLOAD_RETRIES / GEO_DOWNLOAD_TIMEOUT /
    GEO_DOWNLOAD_BACKOFF_SECONDS.
    """
    def _pick(val, env, default, cast):
        if val is not None:
            return cast(val)
        raw = os.environ.get(env)
        if raw not in (None, ""):
            try:
                return cast(raw)
            except (TypeError, ValueError):
                pass
        return default

    cfg = {
        "retries": _pick(retries, "GEO_DOWNLOAD_RETRIES", 4, int),
        "timeout": _pick(timeout, "GEO_DOWNLOAD_TIMEOUT", 60, float),
        "backoff_seconds": _pick(backoff_seconds, "GEO_DOWNLOAD_BACKOFF_SECONDS", 2.0, float),
    }
    cfg["retries"] = max(1, min(10, cfg["retries"]))
    cfg["timeout"] = max(1.0, cfg["timeout"])
    cfg["backoff_seconds"] = max(0.0, cfg["backoff_seconds"])
    return cfg


def validate_gzip_integrity(path: Path) -> None:
    """Fully decompress ``path``; raise ValueError if corrupt/truncated."""
    try:
        with gzip.open(path, "rb") as fh:
            total = 0
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                total += len(chunk)
    except (OSError, EOFError) as exc:
        raise ValueError(f"gzip integrity check failed for {path.name}: {exc}") from exc
    if total == 0:
        raise ValueError(f"gzip integrity check failed for {path.name}: empty payload")


def validate_series_matrix_gzip(path: Path) -> None:
    """Gzip integrity + Series Matrix header contains sample accessions."""
    validate_gzip_integrity(path)
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("!Sample_geo_accession"):
                if len(line.rstrip("\n").split("\t")) >= 2:
                    return
                break
            if line.startswith("!series_matrix_table_begin"):
                break
    raise ValueError(f"Series Matrix header check failed for {path.name}: "
                     "no !Sample_geo_accession line")


def validate_counts_gzip_header(path: Path) -> None:
    """Gzip integrity + counts header is GeneID + unique GSM sample columns."""
    validate_gzip_integrity(path)
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as fh:
        header = fh.readline().rstrip("\n").rstrip("\r")
    fields = [f.strip().strip('"') for f in header.split("\t")]
    if len(fields) < 3:
        raise ValueError(f"counts header check failed for {path.name}: "
                         f"expected gene column + >=2 sample columns, got {fields!r}")
    samples = fields[1:]
    dupes = sorted({c for c in samples if samples.count(c) > 1})
    if dupes:
        raise ValueError(f"counts header check failed for {path.name}: "
                         f"duplicate sample column(s) {dupes}")
    non_gsm = [c for c in samples if not re.fullmatch(r"GSM\d+", c)]
    if non_gsm:
        raise ValueError(f"counts header check failed for {path.name}: "
                         f"non-GSM sample column(s) {non_gsm[:5]}")


def _retry_sleep(attempt: int, backoff_seconds: float, resp=None) -> None:
    wait = min(30.0, backoff_seconds * (2 ** (attempt - 1)))
    if resp is not None:
        retry_after = (getattr(resp, "headers", None) or {}).get("Retry-After")
        if retry_after is not None:
            try:
                wait = min(60.0, max(wait, float(retry_after)))
            except (TypeError, ValueError):
                pass
    if wait > 0:
        time.sleep(wait)


def download_file_with_status(url: str, dest: Path, retries=None, timeout=None,
                              backoff_seconds=None, validator=None,
                              min_bytes: int | None = None) -> tuple[bool, int]:
    """Download ``url`` to ``dest`` atomically with bounded retries (B-12).

    Returns (ok, http_status); status 0 when no HTTP response was received.
    Transient failures and integrity-validation failures (a truncated body
    can be transient) are retried up to ``retries`` total attempts; other
    HTTP statuses fail immediately. The destination is only replaced after
    the temp file passes validation.
    """
    cfg = resolve_download_config(
        retries if retries is not None else _DOWNLOAD_CFG.get("retries"),
        timeout if timeout is not None else _DOWNLOAD_CFG.get("timeout"),
        backoff_seconds if backoff_seconds is not None else _DOWNLOAD_CFG.get("backoff_seconds"),
    )
    validator = validator or ACTIVE_DOWNLOAD_VALIDATOR
    if min_bytes is None:
        min_bytes = 1 if validator is not None else 101
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_status, last_error, last_class = 0, "", "network"

    for attempt in range(1, cfg["retries"] + 1):
        tmp = dest.with_name(f".{dest.name}.part.{os.getpid()}.{attempt}")
        resp = None
        try:
            resp = requests.get(url, stream=True, timeout=cfg["timeout"])
            last_status = int(resp.status_code)
            if last_status != 200:
                last_error = f"HTTP {last_status} from {url}"
                last_class = "network" if last_status in TRANSIENT_HTTP_STATUSES else "http"
                if last_status in TRANSIENT_HTTP_STATUSES and attempt < cfg["retries"]:
                    _retry_sleep(attempt, cfg["backoff_seconds"], resp)
                    continue
                break
            written = 0
            with open(tmp, "wb") as fh:
                for chunk in resp.iter_content(chunk_size=8192):
                    if chunk:
                        fh.write(chunk)
                        written += len(chunk)
            expected = (getattr(resp, "headers", None) or {}).get("Content-Length")
            if expected is not None and str(expected).isdigit() and written != int(expected):
                raise ValueError(
                    f"truncated download from {url}: {written} of {expected} bytes")
            if written < min_bytes:
                raise ValueError(f"download from {url} too small: {written} bytes")
            if validator is not None:
                validator(tmp)
            os.replace(tmp, dest)
            LAST_DOWNLOAD_ERROR.clear()
            return True, last_status
        except requests.RequestException as exc:  # timeout / connection / DNS
            last_error, last_class = f"{type(exc).__name__}: {exc}", "network"
            if attempt < cfg["retries"]:
                _retry_sleep(attempt, cfg["backoff_seconds"], resp)
                continue
        except (ValueError, OSError, EOFError) as exc:  # integrity / local IO
            last_error, last_class = str(exc), "integrity"
            if attempt < cfg["retries"]:
                _retry_sleep(attempt, cfg["backoff_seconds"], resp)
                continue
        finally:
            if resp is not None and hasattr(resp, "close"):
                try:
                    resp.close()
                except Exception:
                    pass
            if tmp.exists():
                tmp.unlink()

    LAST_DOWNLOAD_ERROR.clear()
    LAST_DOWNLOAD_ERROR.update({
        "url": url, "dest": str(dest), "status": last_status,
        "attempts": attempt,
        "error": last_error, "error_class": last_class,
    })
    return False, last_status


def download_file(url: str, dest: Path, **kwargs) -> bool:
    ok, _ = download_file_with_status(url, dest, **kwargs)
    return ok


def discover_multi_platform_matrices(matrix_dir_url: str, gse: str) -> list[tuple[str, str]]:
    """
    Fetch GEO `/matrix/` directory listing and return sorted list of (gpl_id, filename)
    for all matching `GSE*-GPL*_series_matrix.txt.gz` files. Transient
    failures are retried (B-12); a 404 means no listing (returns []), other
    persistent failures raise so they are not misreported as "not found".
    """
    cfg = resolve_download_config(
        _DOWNLOAD_CFG.get("retries"), _DOWNLOAD_CFG.get("timeout"),
        _DOWNLOAD_CFG.get("backoff_seconds"))
    last_error = ""
    for attempt in range(1, cfg["retries"] + 1):
        try:
            resp = requests.get(matrix_dir_url, timeout=cfg["timeout"])
        except requests.RequestException as exc:
            last_error = f"{type(exc).__name__}: {exc}"
            if attempt < cfg["retries"]:
                _retry_sleep(attempt, cfg["backoff_seconds"])
                continue
            raise RuntimeError(
                f"Could not fetch GEO matrix directory listing {matrix_dir_url} "
                f"after {cfg['retries']} attempts: {last_error}") from exc
        if resp.status_code == 404:
            return []
        if resp.status_code != 200:
            last_error = f"HTTP {resp.status_code}"
            if resp.status_code in TRANSIENT_HTTP_STATUSES and attempt < cfg["retries"]:
                _retry_sleep(attempt, cfg["backoff_seconds"], resp)
                continue
            raise RuntimeError(
                f"GEO matrix directory listing {matrix_dir_url} failed: {last_error}")
        pat = re.compile(rf"({re.escape(gse)}-(GPL\d+)_series_matrix\.txt\.gz)", re.IGNORECASE)
        found: dict[str, str] = {}
        for m in pat.finditer(resp.text):
            found[m.group(2).upper()] = m.group(1)
        return sorted(found.items(), key=lambda kv: kv[0])
    return []


def parse_series_matrix(matrix_gz: Path, platform_id: str | None = None) -> tuple[pd.DataFrame, str | None]:
    """Extract sample IDs, titles, source names, organism, platform_id, and characteristics from NCBI Series Matrix."""
    sample_ids = []
    titles = []
    source_names = []
    organisms = []
    sample_platforms = []
    series_platform = None
    char_rows = []

    with gzip.open(matrix_gz, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Series_platform_id"):
                parts = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:] if x.strip().strip('"')]
                if parts:
                    series_platform = parts[0]
            elif line.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_platform_id"):
                sample_platforms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                source_names = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_organism_ch1"):
                organisms = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                char_rows.append(vals)
            elif line.startswith("!series_matrix_table_begin"):
                break

    if not sample_ids:
        raise ValueError("Could not parse !Sample_geo_accession from Series Matrix.")

    distinct_organisms = sorted({o for o in organisms if o})
    if len(distinct_organisms) > 1:
        raise ValueError(
            f"Mixed organisms in Series Matrix {distinct_organisms}; a single "
            "species/build identity cannot be assigned fail-closed (B-08)."
        )
    detected_organism = distinct_organisms[0] if distinct_organisms else None

    data: dict[str, list[str]] = {"sample_id": sample_ids}
    if len(titles) == len(sample_ids):
        data["title"] = titles

    if platform_id:
        data["platform_id"] = [platform_id] * len(sample_ids)
    elif len(sample_platforms) == len(sample_ids) and any(sample_platforms):
        data["platform_id"] = sample_platforms
    elif series_platform:
        data["platform_id"] = [series_platform] * len(sample_ids)

    for idx, row in enumerate(char_rows):
        if len(row) != len(sample_ids):
            continue
        first_val = next((v for v in row if v), row[0])
        if ":" in first_val:
            col_name = first_val.split(":", 1)[0].strip().lower().replace(" ", "_")
            cleaned_vals = [v.split(":", 1)[1].strip() if ":" in v else v for v in row]
        else:
            col_name = f"characteristic_{idx + 1}"
            cleaned_vals = row

        if col_name in data:
            col_name = f"{col_name}_{idx + 1}"
        data[col_name] = cleaned_vals

    if len(source_names) == len(sample_ids) and "source_name" not in data:
        if len(set(source_names)) >= 1 and any(s for s in source_names):
            data["source_name"] = source_names

    return pd.DataFrame(data), detected_organism


def merge_multi_platform_metadata(dfs: list[pd.DataFrame]) -> pd.DataFrame:
    """Merge per-platform Series Matrix metadata DataFrames by GSM sample_id (column union)."""
    if not dfs:
        return pd.DataFrame()
    if len(dfs) == 1:
        return dfs[0].copy()
    merged = pd.concat(dfs, ignore_index=True, sort=False)
    # Consolidate duplicate sample_id rows if any GSM appears across platforms, preferring non-empty values
    if merged["sample_id"].duplicated().any():
        def _first_nonempty(series: pd.Series) -> str:
            for val in series:
                if pd.notna(val) and str(val).strip() != "":
                    return str(val).strip()
            return ""
        merged = merged.groupby("sample_id", as_index=False, sort=False).agg(_first_nonempty)
    merged = merged.fillna("")
    return merged


def write_step0_summary(metrics: dict, meta_df: pd.DataFrame, out_path: Path) -> None:
    """Write deterministic manuscript-ready Methods & Results summary grounded strictly in metrics.json."""
    gse = metrics["gse_accession"]
    org = metrics["detected_organism"] or "Unspecified organism"
    build = metrics["genome_build"]
    tax = metrics["suggested_taxon_id"]
    gp_org = metrics["suggested_gprofiler_organism"]
    n_samp = metrics["samples_found"]
    cols = ", ".join(f"`{c}`" for c in metrics["metadata_columns"])

    group_lines = []
    for col in meta_df.columns:
        if col in ("sample_id", "title"):
            continue
        nunique = meta_df[col].nunique(dropna=False)
        if 1 <= nunique <= 12:
            vc = meta_df[col].value_counts(dropna=False)
            summary_str = "; ".join(f"`{k}` (n = {int(v)})" for k, v in vc.items())
            group_lines.append(f"  - **`{col}`:** {summary_str}")

    group_block = "\n".join(group_lines) if group_lines else "  - Metadata columns parsed cleanly with per-sample annotations."
    warn_block = (
        "None (`0` warnings recorded; raw integer count matrix and Series Matrix metadata downloaded cleanly)."
        if not metrics["warnings"]
        else "; ".join(metrics["warnings"])
    )

    md = f"""# Step 0.0: NCBI GEO Transcriptomic Data Acquisition (`{gse}`)

## Scientific Rationale & Method
To ensure complete data provenance and reproducibility without manual file curation artifacts, raw gene-level RNA-seq read counts and sample-level clinical/experimental annotations for accession **`{gse}`** were retrieved directly from official NCBI Gene Expression Omnibus (GEO) endpoints (`ftp.ncbi.nlm.nih.gov` Series Matrix and NCBI-recomputed RNA-seq count matrix aligned to **`{build}`**). Organism identity was automatically parsed from `!Sample_organism_ch1` to parameterize downstream taxonomic gene annotation and functional enrichment.

## Key Deterministic Findings
- **GEO Series & Reference Assembly:** `{gse}` | Organism: *{org}* (NCBI Taxonomy ID: `{tax}`, g:Profiler code: `{gp_org}`) | Genome build: `{build}`.
- **Cohort Size & Metadata Schema:** **`{n_samp}`** samples extracted across `{len(metrics['metadata_columns'])}` metadata fields ({cols}).
- **Cohort Stratification Breakdown:**
{group_block}

## QC Assessment & Transparency Notes
- **QC Status:** `{metrics['qc_status']}`.
- **Warnings & Provenance:** {warn_block}
"""
    out_path.write_text(md, encoding="utf-8")


def main() -> int:
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Download authentic NCBI GEO RNA-seq raw counts and metadata.",
        epilog=EXIT_CODE_EPILOG,
    )
    parser.add_argument("--gse", required=True, help="Official NCBI GEO Series ID (e.g., GSE52778)")
    parser.add_argument("--run-dir", default="results/geo_run", help="Root run directory (5-folder standard)")
    parser.add_argument("--download-retries", type=int, default=None,
                        help="Max download attempts per file incl. first (default: 4, env GEO_DOWNLOAD_RETRIES)")
    parser.add_argument("--download-timeout", type=float, default=None,
                        help="Per-attempt download timeout seconds (default: 60, env GEO_DOWNLOAD_TIMEOUT)")
    parser.add_argument("--download-backoff-seconds", type=float, default=None,
                        help="Initial retry backoff seconds, doubling per attempt (default: 2, env GEO_DOWNLOAD_BACKOFF_SECONDS)")
    args = parser.parse_args()
    download_cfg = resolve_download_config(args.download_retries, args.download_timeout,
                                           args.download_backoff_seconds)
    _DOWNLOAD_CFG.clear(); _DOWNLOAD_CFG.update(download_cfg)
    # Phase/URL currently in flight, for correct failure attribution (B-12:
    # a counts failure must not be blamed on the Series Matrix URL).
    phase = {"name": "series_matrix_download", "url": ""}
    overlap_warning = ""
    fallbacks_used: list[str] = []

    gse = validate_gse(args.gse)
    run_dir = Path(args.run_dir)
    data_dir = run_dir / "data"
    metrics_dir = run_dir / "metrics"
    data_dir.mkdir(parents=True, exist_ok=True)
    metrics_dir.mkdir(parents=True, exist_ok=True)

    # 1. Download official Series Matrix for metadata & organism detection
    prefix = gse[:-3] + "nnn" if len(gse) > 6 else "GSEnnn"
    matrix_dir_url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{gse}/matrix/"
    matrix_url = f"{matrix_dir_url}{gse}_series_matrix.txt.gz"
    matrix_gz_path = data_dir / f"{gse}_series_matrix.txt.gz"
    meta_csv_path = data_dir / f"{gse}_metadata.csv"

    def _fail_and_exit(err_msg: str, err_url: str = "", extra: dict | None = None,
                       error_class: str = "") -> None:
        err_url = err_url or phase["url"]
        dl = dict(LAST_DOWNLOAD_ERROR) if LAST_DOWNLOAD_ERROR.get("url") == err_url else {}
        write_failure_metrics(
            run_dir=run_dir,
            step_key="step0_0",
            step_name="0.0_fetch_geo_dataset",
            error_message=err_msg,
            started_at_utc=started_at_utc,
            elapsed_seconds=time.monotonic() - t0,
            cli_args=vars(args),
            error_url=err_url,
            error_class=error_class or dl.get("error_class") or "code",
            phase=phase["name"],
            extra={"gse_accession": gse, "download_config": download_cfg,
                   **({"download_error": dl} if dl else {}), **(extra or {})},
        )
        sys.exit(f"ERROR: {err_msg}")

    multi_platform_info: dict = {
        "is_multi_platform": False,
        "platforms_detected": [],
        "matrix_files_downloaded": [],
        "samples_per_platform": {},
    }

    try:
        print(f"[Step 0.0] Fetching official Series Matrix metadata for {gse}...")
        phase.update(name="series_matrix_download", url=matrix_url)
        globals()["ACTIVE_DOWNLOAD_VALIDATOR"] = validate_series_matrix_gzip
        ok_single, status_single = download_file_with_status(matrix_url, matrix_gz_path)
        if ok_single:
            meta_df, detected_organism = parse_series_matrix(matrix_gz_path)
            multi_platform_info["matrix_files_downloaded"] = [matrix_gz_path.name]
            if "platform_id" in meta_df.columns:
                plats = sorted(set(meta_df["platform_id"].astype(str).str.strip()) - {""})
                multi_platform_info["platforms_detected"] = plats
                multi_platform_info["samples_per_platform"] = {
                    str(k): int(v) for k, v in meta_df["platform_id"].value_counts().items()
                }
        elif status_single == 404:
            print(
                f"[Step 0.0] Single-platform Series Matrix returned HTTP 404; "
                f"checking multi-platform directory listing at {matrix_dir_url}..."
            )
            phase.update(name="series_matrix_discovery", url=matrix_dir_url)
            gpl_files = discover_multi_platform_matrices(matrix_dir_url, gse)
            if not gpl_files:
                _fail_and_exit(
                    f"Could not download Series Matrix from {matrix_url} (HTTP 404) and no multi-platform "
                    f"GSE-GPL matrices found at {matrix_dir_url}",
                    err_url=matrix_dir_url,
                )
            plat_dfs: list[pd.DataFrame] = []
            detected_organism = None
            for gpl_id, fname in gpl_files:
                gpl_url = f"{matrix_dir_url}{fname}"
                gpl_dest = data_dir / fname
                phase.update(name="series_matrix_download", url=gpl_url)
                ok_gpl, st_gpl = download_file_with_status(gpl_url, gpl_dest)
                if not ok_gpl:
                    _fail_and_exit(
                        f"Failed to download multi-platform Series Matrix {gpl_url} (HTTP {st_gpl})",
                        err_url=gpl_url,
                    )
                df_part, org_part = parse_series_matrix(gpl_dest, platform_id=gpl_id)
                if org_part and detected_organism and org_part != detected_organism:
                    _fail_and_exit(
                        f"Mixed organisms across platforms ('{detected_organism}' vs "
                        f"'{org_part}'); refusing to assign one species/build (B-08)."
                    )
                if not detected_organism and org_part:
                    detected_organism = org_part
                plat_dfs.append(df_part)
                multi_platform_info["platforms_detected"].append(gpl_id)
                multi_platform_info["matrix_files_downloaded"].append(fname)
                multi_platform_info["samples_per_platform"][gpl_id] = int(len(df_part))

            meta_df = merge_multi_platform_metadata(plat_dfs)
            multi_platform_info["is_multi_platform"] = True
            fallbacks_used.append(
                f"multi_platform_series_matrix_merge ({','.join(multi_platform_info['platforms_detected'])})"
            )
            print(
                f"[Step 0.0] Merged {len(gpl_files)} platform matrices "
                f"({', '.join(multi_platform_info['platforms_detected'])}) -> {len(meta_df)} total samples."
            )
        else:
            _fail_and_exit(
                f"Could not download Series Matrix from {matrix_url} (HTTP {status_single})",
                err_url=matrix_url,
            )

        meta_df.to_csv(meta_csv_path, index=False)

        suggested_taxon_id, suggested_gprofiler_organism = ORGANISM_MAP.get(
            detected_organism, (None, None)
        )

        # 2. Download official NCBI GEO RNA-seq raw counts for the organism's
        # OWN genome build only -- never the other species' build (B-08).
        try:
            builds = [expected_counts_build(detected_organism, gse)]
        except ValueError as exc:
            _fail_and_exit(
                str(exc),
                extra={
                    "detected_organism": detected_organism,
                    "suggested_taxon_id": suggested_taxon_id,
                    "suggested_gprofiler_organism": suggested_gprofiler_organism,
                    "species_validation": {"status": "FAILED", "reason": str(exc)},
                },
            )

        counts_tsv_path = data_dir / f"{gse}_raw_counts.tsv"
        genome_build = None
        counts_gz_path = None
        last_counts_url = ""

        print(f"[Step 0.0] Fetching official NCBI RNA-seq counts for {gse} (organism: {detected_organism or 'Unknown'})...")
        for build_name, counts_filename in builds:
            counts_url = (
                f"https://www.ncbi.nlm.nih.gov/geo/download/"
                f"?type=rnaseq_counts&acc={gse}&format=file&file={counts_filename}"
            )
            last_counts_url = counts_url
            candidate_gz = data_dir / counts_filename
            phase.update(name="counts_download", url=counts_url)
            globals()["ACTIVE_DOWNLOAD_VALIDATOR"] = validate_counts_gzip_header
            if download_file(counts_url, candidate_gz):
                genome_build = build_name
                counts_gz_path = candidate_gz
                break
            if candidate_gz.exists():
                candidate_gz.unlink()

        if genome_build is None or counts_gz_path is None:
            _fail_and_exit(
                f"Official NCBI RNA-seq counts ({builds[0][0]}) not available for {gse} "
                f"(organism: {detected_organism or 'Unknown'}): "
                f"{LAST_DOWNLOAD_ERROR.get('error') or 'download failed'}. "
                "Please provide a local counts matrix directly to Step 1.1 (scripts/01_ingest_clean.py).",
                err_url=last_counts_url,
            )

        try:
            validate_species_build(detected_organism, genome_build)
        except ValueError as exc:
            _fail_and_exit(str(exc), err_url=last_counts_url)

        # Fail-closed download validation (B-01/B-12): a 200 response with
        # the right filename is not evidence of raw integer counts. The
        # counts gzip already passed integrity+header validation before
        # promotion; now decompress to a temp file, verify counts<->
        # metadata GSM overlap and integer counts, and only then promote
        # to the final TSV -- a failed check leaves no PASS-able artifact.
        phase.update(name="counts_validation", url=last_counts_url)
        counts_tmp_path = data_dir / f".{counts_tsv_path.name}.part.{os.getpid()}"
        try:
            with gzip.open(counts_gz_path, "rb") as f_in, open(counts_tmp_path, "wb") as f_out:
                while True:
                    chunk = f_in.read(1 << 20)
                    if not chunk:
                        break
                    f_out.write(chunk)
            counts_check = pd.read_csv(counts_tmp_path, sep="\t", index_col=0)
        except Exception as exc:
            counts_tmp_path.unlink(missing_ok=True)
            _fail_and_exit(
                f"Downloaded counts for {gse} failed gzip/parse validation: {exc}",
                err_url=last_counts_url, error_class="integrity",
            )
        counts_check.columns = [str(c).strip() for c in counts_check.columns]
        meta_sample_ids = (
            [str(s).strip() for s in meta_df["sample_id"]]
            if "sample_id" in meta_df.columns
            else []
        )
        overlap = [s for s in meta_sample_ids if s in set(counts_check.columns)]
        overlap_frac_meta = len(overlap) / len(meta_sample_ids) if meta_sample_ids else 0.0
        overlap_frac_counts = (
            len(overlap) / len(counts_check.columns) if len(counts_check.columns) else 0.0)
        if len(overlap) < 2 or overlap_frac_meta < 0.5 or overlap_frac_counts < 0.5:
            counts_tmp_path.unlink(missing_ok=True)
            _fail_and_exit(
                f"Downloaded counts for {gse} GSM overlap with Series Matrix "
                f"metadata is too low: {len(overlap)} overlapping sample(s) "
                f"({overlap_frac_meta:.0%} of {len(meta_sample_ids)} metadata "
                f"samples, {overlap_frac_counts:.0%} of "
                f"{len(counts_check.columns)} count columns); refusing to "
                "PASS a mismatched download.",
                err_url=last_counts_url, error_class="integrity",
                extra={"gsm_overlap": {
                    "overlapping_samples": len(overlap),
                    "metadata_samples": len(meta_sample_ids),
                    "count_columns": int(len(counts_check.columns)),
                    "overlap_fraction_metadata": round(overlap_frac_meta, 4),
                    "overlap_fraction_counts": round(overlap_frac_counts, 4),
                }},
            )
        if overlap_frac_meta < 1.0 or overlap_frac_counts < 1.0:
            overlap_warning = (
                f"Partial GSM overlap: {len(overlap)}/{len(meta_sample_ids)} "
                f"metadata samples and {len(overlap)}/{len(counts_check.columns)} "
                "count columns overlap; downstream ingest must subset to the "
                "intersection.")
        try:
            _, data_integrity = validate_raw_count_matrix(
                counts_check[overlap],
                allow_non_integer=False,
                context=f"downloaded NCBI counts for {gse}",
            )
        except CountValidationError as exc:
            counts_tmp_path.unlink(missing_ok=True)
            _fail_and_exit(
                str(exc),
                err_url=last_counts_url, error_class="integrity",
                extra={"data_integrity": exc.stats},
            )
        os.replace(counts_tmp_path, counts_tsv_path)
        counts_shape = {
            "genes": int(counts_check.shape[0]),
            "count_columns": int(counts_check.shape[1]),
            "samples_overlapping_metadata": len(overlap),
            "overlap_fraction_metadata": round(overlap_frac_meta, 4),
            "overlap_fraction_counts": round(overlap_frac_counts, 4),
        }
    except SystemExit:
        raise
    except Exception as exc:
        _fail_and_exit(
            f"Step 0.0 fetch failed during {phase['name']} for {gse}: {exc}",
            err_url=phase["url"] or matrix_url,
        )

    # 3. Export authentic metrics.json & manuscript-ready step0_0_summary.md into <run_dir>/metrics/
    candidate_pairing = detect_candidate_pairing_columns(meta_df, "sample_id")
    warnings_list: list[str] = [overlap_warning] if overlap_warning else []
    metrics = {
        "step": "0.0_fetch_geo_dataset",
        "qc_status": "PASS",
        "authenticity_note": "Deterministically computed by 00_fetch_geo.py. Do not manually edit.",
        "gse_accession": gse,
        "detected_organism": detected_organism,
        "genome_build": genome_build,
        "suggested_taxon_id": suggested_taxon_id,
        "suggested_gprofiler_organism": suggested_gprofiler_organism,
        "species_validation": {
            "status": "PASS",
            "organism": detected_organism,
            "taxon_id": suggested_taxon_id,
            "genome_build": genome_build,
            "build_taxon_id": BUILD_TAXON_ID.get(genome_build),
            "cross_species_fallback_used": False,
        },
        "source": f"NCBI GEO Official RNA-Seq Counts ({genome_build}) & Series Matrix",
        "samples_found": len(meta_df),
        "counts_shape": counts_shape,
        "data_integrity": data_integrity,
        "metadata_columns": list(meta_df.columns),
        "multi_platform_merge": multi_platform_info,
        "candidate_pairing_columns": candidate_pairing,
        "download_config": download_cfg,
        "outputs": {
            "raw_counts_tsv": str(counts_tsv_path),
            "metadata_csv": str(meta_csv_path),
            "tables": [str(meta_csv_path)],
            "figures": [],
            "figure_captions": {},
        },
        "warnings": warnings_list,
    }
    try:
        from literature_grounding import attach_step_grounding

        attach_step_grounding("0.0", metrics, run_dir)
    except Exception as exc:
        metrics["warnings"].append(f"Literature grounding skipped: {exc}")

    # qc_status PASS here means the fetch itself validated; any warnings
    # are carried in metrics["warnings"], run_state COMPLETED_WITH_WARNINGS,
    # and the report badge renders PASS (WARN) -- never a bare PASS badge.
    metrics["execution_telemetry"] = build_execution_telemetry(
        started_at_utc=started_at_utc,
        ended_at_utc=utc_now_iso(),
        elapsed_seconds=time.monotonic() - t0,
        cli_args=vars(args),
        warnings=metrics["warnings"],
        fallbacks_used=fallbacks_used,
        input_files=[counts_tsv_path, meta_csv_path],
    )
    collect_reproducibility_manifest(run_dir, dataset_id=gse, raw_inputs=[counts_tsv_path, meta_csv_path])

    metrics_path = metrics_dir / "step0_0_metrics.json"
    summary_path = metrics_dir / "step0_0_summary.md"
    write_json_atomic(metrics_path, metrics)
    write_step0_summary(metrics, meta_df, summary_path)
    try:
        from literature_grounding import update_summary_with_literature

        update_summary_with_literature(summary_path, metrics)
    except Exception:
        pass

    step_status = "COMPLETED_WITH_WARNINGS" if metrics["warnings"] else "COMPLETED"
    update_step_state(
        run_dir,
        "step0_0",
        step_status,
        config_hash=metrics["execution_telemetry"]["config_hash"],
        warnings_count=len(metrics["warnings"]),
        metrics_path=str(metrics_path),
        note=f"{gse} ({len(meta_df)} samples, {detected_organism or 'Unknown'})",
    )

    print(f"[Step 0.0] SUCCESS! {gse} downloaded ({len(meta_df)} samples).")
    print(f"  - Data:    {data_dir}")
    print(f"  - Metrics: {metrics_path}")
    print(f"  - Summary: {summary_path}")
    return exit_code_for_status(metrics["qc_status"])


if __name__ == "__main__":
    sys.exit(main())
