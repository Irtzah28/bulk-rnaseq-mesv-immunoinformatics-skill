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
import re
import sys
import time
from pathlib import Path
import pandas as pd
import requests

from run_state import update_step_state
from stage1_utils import (
    build_execution_telemetry,
    collect_reproducibility_manifest,
    detect_candidate_pairing_columns,
    utc_now_iso,
    write_failure_metrics,
    write_json_atomic,
)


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


def download_file_with_status(url: str, dest: Path) -> tuple[bool, int]:
    resp = requests.get(url, stream=True, timeout=60)
    if resp.status_code != 200:
        return False, resp.status_code
    with open(dest, "wb") as f:
        for chunk in resp.iter_content(chunk_size=8192):
            if chunk:
                f.write(chunk)
    ok = dest.exists() and dest.stat().st_size > 100
    return ok, resp.status_code


def download_file(url: str, dest: Path) -> bool:
    ok, _ = download_file_with_status(url, dest)
    return ok


def discover_multi_platform_matrices(matrix_dir_url: str, gse: str) -> list[tuple[str, str]]:
    """
    Fetch GEO `/matrix/` directory listing and return sorted list of (gpl_id, filename)
    for all matching `GSE*-GPL*_series_matrix.txt.gz` files.
    """
    resp = requests.get(matrix_dir_url, timeout=60)
    if resp.status_code != 200:
        return []
    pat = re.compile(rf"({re.escape(gse)}-(GPL\d+)_series_matrix\.txt\.gz)", re.IGNORECASE)
    found: dict[str, str] = {}
    for m in pat.finditer(resp.text):
        fname = m.group(1)
        gpl = m.group(2).upper()
        found[gpl] = fname
    return sorted(found.items(), key=lambda kv: kv[0])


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

    detected_organism = next((o for o in organisms if o), None)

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


def main():
    started_at_utc = utc_now_iso()
    t0 = time.monotonic()

    parser = argparse.ArgumentParser(
        description="Download authentic NCBI GEO RNA-seq raw counts and metadata."
    )
    parser.add_argument("--gse", required=True, help="Official NCBI GEO Series ID (e.g., GSE52778)")
    parser.add_argument("--run-dir", default="results/geo_run", help="Root run directory (5-folder standard)")
    args = parser.parse_args()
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

    def _fail_and_exit(err_msg: str, err_url: str = "") -> None:
        write_failure_metrics(
            run_dir=run_dir,
            step_key="step0_0",
            step_name="0.0_fetch_geo_dataset",
            error_message=err_msg,
            started_at_utc=started_at_utc,
            elapsed_seconds=time.monotonic() - t0,
            cli_args=vars(args),
            error_url=err_url,
            extra={"gse_accession": gse},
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
                ok_gpl, st_gpl = download_file_with_status(gpl_url, gpl_dest)
                if not ok_gpl:
                    _fail_and_exit(
                        f"Failed to download multi-platform Series Matrix {gpl_url} (HTTP {st_gpl})",
                        err_url=gpl_url,
                    )
                df_part, org_part = parse_series_matrix(gpl_dest, platform_id=gpl_id)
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

        # 2. Download official NCBI GEO RNA-seq raw counts (matching genome build first, then fallback)
        if detected_organism == "Mus musculus":
            builds = [
                ("GRCm39", f"{gse}_raw_counts_GRCm39_NCBI.tsv.gz"),
                ("GRCh38.p13", f"{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
            ]
        else:
            builds = [
                ("GRCh38.p13", f"{gse}_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
                ("GRCm39", f"{gse}_raw_counts_GRCm39_NCBI.tsv.gz"),
            ]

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
            if download_file(counts_url, candidate_gz):
                genome_build = build_name
                counts_gz_path = candidate_gz
                break
            if candidate_gz.exists():
                candidate_gz.unlink()

        if genome_build is None or counts_gz_path is None:
            _fail_and_exit(
                f"Official NCBI RNA-seq counts (GRCh38.p13 or GRCm39) not available for {gse} "
                f"(organism: {detected_organism or 'Unknown'}). "
                "Please provide a local counts matrix directly to Step 1.1 (scripts/01_ingest_clean.py).",
                err_url=last_counts_url,
            )

        with gzip.open(counts_gz_path, "rb") as f_in, open(counts_tsv_path, "wb") as f_out:
            f_out.write(f_in.read())
    except SystemExit:
        raise
    except Exception as exc:
        _fail_and_exit(f"Unhandled Step 0.0 fetch error for {gse}: {exc}", err_url=matrix_url)

    # 3. Export authentic metrics.json & manuscript-ready step0_0_summary.md into <run_dir>/metrics/
    candidate_pairing = detect_candidate_pairing_columns(meta_df, "sample_id")
    warnings_list: list[str] = []
    metrics = {
        "step": "0.0_fetch_geo_dataset",
        "qc_status": "PASS",
        "authenticity_note": "Deterministically computed by 00_fetch_geo.py. Do not manually edit.",
        "gse_accession": gse,
        "detected_organism": detected_organism,
        "genome_build": genome_build,
        "suggested_taxon_id": suggested_taxon_id,
        "suggested_gprofiler_organism": suggested_gprofiler_organism,
        "source": f"NCBI GEO Official RNA-Seq Counts ({genome_build}) & Series Matrix",
        "samples_found": len(meta_df),
        "metadata_columns": list(meta_df.columns),
        "multi_platform_merge": multi_platform_info,
        "candidate_pairing_columns": candidate_pairing,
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


if __name__ == "__main__":
    main()
