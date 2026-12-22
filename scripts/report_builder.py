#!/usr/bin/env python3
"""
Stage 1 Dedicated Interactive Dashboard Builder (Dashboard 01).
Compiles Stage 1 steps (step0_*_metrics.json and step1_*_metrics.json), matching
3-section manuscript summaries (step*_summary.md), verified literature citations,
300 DPI PNG + Vector SVG figures (captions from outputs["figure_captions"] / captions.json),
and interactive searchable/sortable/downloadable CSV tables into:
  <run_dir>/reports/pipeline_report.html

Full Dashboard 02 Parity Features:
  - Tab 0 Executive Overview & End-to-End Attrition Funnel (active by default)
  - Master Stage 1 KPI cards & Global QC & Warnings Rollup
  - Amber PASS (WARN) / WARN header badges with click-to-jump
  - Raw file paths and None values filtered cleanly out of .metrics-grid
  - Dedicated Artifacts & Verified Literature Citations callout boxes
  - Click-to-zoom figure lightbox modal
  - Click-to-sort <th> headers + Download CSV button per table
  - @media print CSS for clean full-report PDF export
"""

from __future__ import annotations

import argparse
import base64
import html
import json
import mimetypes
import re
import sys
import time
from datetime import datetime
from pathlib import Path
from typing import Any, Sequence

import pandas as pd

from run_state import update_step_state, write_stage1_handoff
from stage1_utils import (
    build_execution_telemetry,
    utc_now_iso,
    write_json_atomic,
    write_text_atomic,
)
from exit_codes import (
    EXIT_CODE_EPILOG,
    EXIT_VALIDATION,
    report_integrity_banner,
    resolve_badge,
    run_state_step_statuses,
)


def encode_image_b64(img_path: Path) -> str:
    return base64.b64encode(img_path.read_bytes()).decode("ascii")


def natural_sort_key(path: Path) -> list[Any]:
    parts = re.split(r"(\d+)", path.stem.lower())
    return [int(p) if p.isdigit() else p for p in parts]


def resolve_asset_path(raw_path: str, fallback_dirs: list[Path]) -> Path | None:
    normalized = str(raw_path).replace("\\", "/")
    p = Path(normalized)
    if p.exists():
        return p
    for fdir in fallback_dirs:
        candidate = fdir / p.name
        if candidate.exists():
            return candidate
    return None


def normalized_path_key(raw_path: str) -> str:
    normalized = str(raw_path).replace("\\", "/")
    try:
        return str(Path(normalized).resolve()).replace("\\", "/").casefold()
    except OSError:
        return str(Path(normalized)).replace("\\", "/").casefold()


def collect_output_paths(outputs: dict[str, Any], list_key: str, suffixes: tuple[str, ...]) -> list[str]:
    collected: list[str] = []
    seen: set[str] = set()

    def _add(val: Any) -> None:
        if not isinstance(val, str):
            return
        norm = val.replace("\\", "/")
        if not norm.lower().endswith(suffixes):
            return
        key = normalized_path_key(norm)
        if key not in seen:
            seen.add(key)
            collected.append(val)

    raw_list = outputs.get(list_key)
    if isinstance(raw_list, list):
        for item in raw_list:
            _add(item)

    for k, v in outputs.items():
        if k in (list_key, "figure_captions"):
            continue
        if isinstance(v, str):
            _add(v)
        elif isinstance(v, list):
            for item in v:
                _add(item)

    return collected


def load_csv_preview(csv_path: Path, max_rows: int = 200) -> dict[str, Any] | None:
    if not csv_path.exists():
        return None
    try:
        df = pd.read_csv(csv_path, nrows=max_rows)
        with csv_path.open("r", encoding="utf-8", errors="ignore") as fh:
            total_rows = max(sum(1 for _ in fh) - 1, len(df))
        clean_df = df.astype(object).where(pd.notna(df), "")
        return {
            "name": csv_path.name,
            "total_rows": total_rows,
            "preview_rows": len(clean_df),
            "columns": [str(c) for c in clean_df.columns.tolist()],
            "rows": [[str(cell) for cell in row] for row in clean_df.values.tolist()],
        }
    except Exception:
        return None


def is_identifier_key(key_name: str) -> bool:
    kl = key_name.lower()
    tokens = [t for t in re.split(r"[^a-z0-9]+", kl) if t]
    if any(
        t in ("id", "ids", "taxon", "taxid", "accession", "accessions", "gse", "gsm", "entrez", "ensembl", "uniprot", "pmid")
        for t in tokens
    ):
        return True
    if any(sub in kl for sub in ("_id", "id_", "taxon", "accession", "gse", "gsm", "pmid")):
        return True
    return False


def _is_path_metric(key: str, val: Any) -> bool:
    kl = key.lower()
    if kl.startswith("input_") and kl.endswith(("_file", "_csv", "_tsv")):
        return True
    if kl.endswith(("_csv", "_tsv", "_file", "_pdb", "_fasta", "_png", "_svg", "_gb", "_pdf", "_path", "_table")):
        return True
    if isinstance(val, str):
        vl = val.strip().lower()
        if vl.endswith((".csv", ".tsv", ".fasta", ".fa", ".pdb", ".gb", ".png", ".svg", ".pdf", ".md", ".json")):
            return True
        if "results\\" in vl or "results/" in vl:
            return True
    return False


def format_structured_item(item: object, parent_is_id: bool = False) -> str:
    if isinstance(item, dict):
        if "uniprot_id" in item and ("gene_symbol" in item or "gene_id" in item):
            sym = item.get("gene_symbol") or item.get("gene_id") or ""
            uid = item.get("uniprot_id", "")
            parts = [str(uid)]
            if "log2FoldChange" in item and item["log2FoldChange"] is not None:
                parts.append(f"log2FC={float(item['log2FoldChange']):+.2f}")
            if "tm_helices" in item and item["tm_helices"] is not None:
                parts.append(f"TM={item['tm_helices']}")
            return f"{sym} ({', '.join(parts)})"

        if "log2FoldChange" in item and ("gene_symbol" in item or "gene_id" in item):
            sym = str(item.get("gene_symbol") or item.get("gene_id") or "")
            gid = str(item.get("gene_id") or "")
            id_tag = f" [{gid}]" if gid and gid != sym else ""
            lfc = float(item["log2FoldChange"])
            padj_val = item.get("padj")
            padj_str = f"{float(padj_val):.2e}" if isinstance(padj_val, (int, float)) else str(padj_val)
            return f"{sym}{id_tag} (log2FC={lfc:+.2f}, padj={padj_str})"

        if "term_name" in item or ("name" in item and ("padj" in item or "p_value" in item)):
            tname = item.get("term_name") or item.get("name")
            src = item.get("source")
            prefix = f"[{src}] " if src else ""
            padj_val = item.get("padj", item.get("p_value"))
            padj_str = f"{float(padj_val):.2e}" if isinstance(padj_val, (int, float)) else str(padj_val)
            inter = item.get("intersection_size")
            tsize = item.get("term_size")
            overlap = f", {inter}/{tsize}" if inter is not None and tsize is not None else ""
            return f"{prefix}{tname} (FDR={padj_str}{overlap})"

        return ", ".join(f"{ik}={iv}" for ik, iv in item.items())

    if isinstance(item, int) and not isinstance(item, bool):
        return str(item) if parent_is_id else f"{item:,}"
    return str(item)


def flatten_metrics(d: dict[str, Any], prefix: str = "") -> list[tuple[str, str]]:
    """Flatten deterministic metrics JSON into clean cards (excluding raw paths, None, and metadata blocks)."""
    skip_keys = {
        "sample_ids",
        "outputs",
        "authenticity_note",
        "warnings",
        "literature_citations",
        "dataset_publication",
        "execution_telemetry",
        "flagged_samples_table",
    }
    items: list[tuple[str, str]] = []

    for k, v in d.items():
        if k in skip_keys or v is None:
            continue
        if _is_path_metric(k, v):
            continue
        if isinstance(v, str) and not v.strip():
            continue
        if f"{k}_detailed" in d:
            continue

        display_k = k[:-9] if (k.endswith("_detailed") and k[:-9] in d) else k
        full_key = f"{prefix}{display_k}"
        label = full_key.replace("_", " ").title()

        if isinstance(v, dict):
            if v:
                items.extend(flatten_metrics(v, prefix=f"{display_k} / "))
        elif isinstance(v, list):
            if not v:
                continue
            id_flag = is_identifier_key(full_key)
            rendered = [format_structured_item(x, parent_is_id=id_flag) for x in v[:10]]
            sep = "; " if isinstance(v[0], dict) else ", "
            suffix = f" (+{len(v) - 10} more)" if len(v) > 10 else ""
            items.append((label, sep.join(rendered) + suffix))
        elif isinstance(v, bool):
            items.append((label, "True" if v else "False"))
        elif isinstance(v, int):
            items.append((label, str(v) if is_identifier_key(full_key) else f"{v:,}"))
        elif isinstance(v, float):
            items.append((label, f"{v:.4g}" if (abs(v) < 1e-3 and v != 0.0) else str(round(v, 6))))
        else:
            items.append((label, str(v)))
    return items


def format_inline_md(text: str) -> str:
    """Convert inline Markdown (`code`, **bold**, *italic*) and link PMID:12345 on escaped text."""
    code_spans: list[str] = []

    def _stash_code(m: re.Match[str]) -> str:
        idx = len(code_spans)
        inner = m.group(1)
        pmid_m = re.fullmatch(r"PMID:(\d+)", inner)
        if pmid_m:
            pid = pmid_m.group(1)
            code_spans.append(
                f'<a class="pmid-pill" href="https://pubmed.ncbi.nlm.nih.gov/{pid}/" '
                f'target="_blank" rel="noopener">PMID:{pid}</a>'
            )
        else:
            code_spans.append(f"<code>{inner}</code>")
        return f"\x00CODE{idx}\x00"

    text = re.sub(r"`([^`]+)`", _stash_code, text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<!\*)\*([^*]+)\*(?!\*)", r"<em>\1</em>", text)
    for idx, span in enumerate(code_spans):
        text = text.replace(f"\x00CODE{idx}\x00", span)
    return text


def render_markdown_basic(md_text: str) -> str:
    lines = md_text.splitlines()
    out: list[str] = []
    list_tag: str | None = None
    table_rows: list[list[str]] = []

    def close_list() -> None:
        nonlocal list_tag
        if list_tag:
            out.append(f"</{list_tag}>")
            list_tag = None

    def flush_table() -> None:
        nonlocal table_rows
        if not table_rows:
            return
        header = table_rows[0]
        body = [
            r for r in table_rows[1:]
            if not all(re.match(r"^:?-{2,}:?$", c.strip()) for c in r if c.strip())
        ]
        thead = "<thead><tr>" + "".join(f"<th>{format_inline_md(html.escape(c.strip()))}</th>" for c in header) + "</tr></thead>"
        tbody_rows = [
            "<tr>" + "".join(f"<td>{format_inline_md(html.escape(c.strip()))}</td>" for c in r) + "</tr>"
            for r in body
        ]
        tbody = f"<tbody>{''.join(tbody_rows)}</tbody>" if tbody_rows else ""
        out.append(f"<div class='md-table-wrap'><table class='md-table'>{thead}{tbody}</table></div>")
        table_rows = []

    for raw_line in lines:
        stripped = raw_line.strip()
        if not stripped:
            close_list()
            flush_table()
            continue

        if stripped.startswith("|") and stripped.endswith("|") and stripped.count("|") >= 2:
            close_list()
            table_rows.append(stripped.strip("|").split("|"))
            continue
        flush_table()

        if re.match(r"^-{3,}$", stripped):
            close_list()
            out.append("<hr class='md-hr'/>")
            continue

        heading_match = re.match(r"^(#{1,4})\s+(.*)$", stripped)
        if heading_match:
            close_list()
            hashes = len(heading_match.group(1))
            level = min(hashes + 2, 6)
            cls = "md-h-main" if hashes == 1 else "md-h-sec"
            content = format_inline_md(html.escape(heading_match.group(2)))
            out.append(f"<h{level} class='{cls}'>{content}</h{level}>")
            continue

        bullet_match = re.match(r"^(\s*)[-*]\s+(.*)$", raw_line)
        if bullet_match:
            indent = len(bullet_match.group(1))
            content = format_inline_md(html.escape(bullet_match.group(2).strip()))
            if list_tag != "ul":
                close_list()
                out.append("<ul class='md-list'>")
                list_tag = "ul"
            cls = " class='sub-li'" if indent >= 2 else ""
            out.append(f"<li{cls}>{content}</li>")
            continue

        num_match = re.match(r"^(\s*)\d+\.\s+(.*)$", raw_line)
        if num_match:
            indent = len(num_match.group(1))
            content = format_inline_md(html.escape(num_match.group(2).strip()))
            if list_tag != "ol":
                close_list()
                out.append("<ol class='md-list'>")
                list_tag = "ol"
            cls = " class='sub-li'" if indent >= 2 else ""
            out.append(f"<li{cls}>{content}</li>")
            continue

        close_list()
        out.append(f"<p class='md-p'>{format_inline_md(html.escape(stripped))}</p>")

    close_list()
    flush_table()
    return "\n".join(out)


def format_step_title(step_raw: str, prefix: str) -> str:
    custom = {
        "0.0_fetch_geo_dataset": "0.0 Fetch GEO Dataset",
        "1.1_data_ingestion_and_cleaning": "1.1 Ingestion & Filtering",
        "1.2_exploratory_qc_pca_correlation": "1.2 Exploratory QC & PCA",
        "1.3_differential_expression_pydeseq2": "1.3 Differential Expression",
        "1.4_target_annotation_surfaceome_prioritization": "1.4 Surfaceome Prioritization",
        "1.5_functional_pathway_enrichment": "1.5 Pathway Enrichment",
    }
    if step_raw in custom:
        return custom[step_raw]
    return step_raw.replace("_", " ").title() if step_raw else prefix.replace("_", " ").title()


def _step_code(step_raw: str) -> str:
    m = re.match(r"^(\d+\.\d+)", str(step_raw or "").strip())
    return m.group(1) if m else step_raw


def _step_headline(step_raw: str, data: dict[str, Any]) -> str:
    if step_raw.startswith("0.0"):
        return f"{data.get('gse_accession', 'GEO')} | {data.get('samples_found', '—')} samples ({data.get('detected_organism', '—')}, {data.get('genome_build', '—')})"
    if step_raw.startswith("1.1"):
        gs = data.get("gene_stats") or {}
        ss = data.get("sample_stats") or {}
        return f"{ss.get('aligned_samples', '—')} aligned samples | {gs.get('genes_retained', 0):,} / {gs.get('genes_before_filtering', 0):,} genes ({gs.get('retention_percent', '—')}%)"
    if step_raw.startswith("1.2"):
        pca = data.get("pca_stats") or {}
        wg = data.get("within_group_correlation_stats") or {}
        corr = data.get("correlation_stats") or {}
        return f"PC1+PC2 {pca.get('cumulative_pc1_pc2_percent', '—')}% | Median r={corr.get('median_off_diagonal_r', '—')} | {wg.get('within_group_outlier_count', 0)} outlier(s)"
    if step_raw.startswith("1.3"):
        ds = data.get("deg_stats") or {}
        return f"{ds.get('total_significant_degs', 0):,} DEGs ({ds.get('upregulated_genes', 0):,} Up / {ds.get('downregulated_genes', 0):,} Down) of {ds.get('total_genes_tested', 0):,} genes"
    if step_raw.startswith("1.4"):
        st = data.get("annotation_stats") or {}
        if "tier1_surface_count" in st:
            return (
                f"{st.get('fasta_sequences_exported', 0):,} exported "
                f"(Tier1={st.get('tier1_surface_count', 0):,}, Tier2={st.get('tier2_secreted_count', 0):,}, "
                f"ExcludedT3={st.get('excluded_tier3_peripheral_count', 0):,})"
            )
        return f"{st.get('fasta_sequences_exported', 0):,} exported ({st.get('cell_membrane_proteins', 0):,} Cell Membrane, {st.get('secreted_extracellular_proteins', 0):,} Secreted)"
    if step_raw.startswith("1.5"):
        es = data.get("enrichment_stats") or {}
        return f"{es.get('total_significant_terms', 0):,} terms (GO:BP={es.get('go_bp_terms', 0)}, KEGG={es.get('kegg_pathways', 0)}, REAC={es.get('reactome_pathways', 0)})"
    return str(step_raw)


def discover_steps(run_dir: Path, max_preview_rows: int = 200) -> list[dict[str, Any]]:
    metrics_dir = run_dir / "metrics"
    figures_dir = run_dir / "figures"
    tables_dir = run_dir / "tables"
    data_dir = run_dir / "data"

    if not metrics_dir.exists():
        return []

    captions: dict[str, str] = {}
    cap_file = figures_dir / "captions.json"
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    metric_files = sorted(
        list(metrics_dir.glob("step0_*_metrics.json")) + list(metrics_dir.glob("step1_*_metrics.json")),
        key=natural_sort_key,
    )

    rs_statuses = run_state_step_statuses(run_dir)
    steps: list[dict[str, Any]] = []
    for idx, mf in enumerate(metric_files, start=1):
        prefix = mf.name.replace("_metrics.json", "")
        try:
            metrics = json.loads(mf.read_text(encoding="utf-8"))
        except Exception as exc:
            raise ValueError(f"Required metrics file is corrupt: {mf} ({exc})") from exc
        if not isinstance(metrics, dict):
            raise ValueError(f"Required metrics file is corrupt (not a JSON object): {mf}")
        step_raw = str(metrics.get("step", prefix))
        title = format_step_title(step_raw, prefix)
        warnings_list = metrics.get("warnings") if isinstance(metrics.get("warnings"), list) else []
        qc_raw = str(metrics.get("qc_status") or "UNKNOWN").upper()
        badge_cls, badge_text = resolve_badge(qc_raw, warnings_list)
        # B-16: run_state STALE/FAILED/AWAITING overrides a stale PASS badge.
        rs_status = rs_statuses.get(prefix, "")
        if rs_status in ("STALE", "FAILED", "AWAITING_USER_GATE"):
            badge_cls, badge_text = resolve_badge(rs_status, warnings_list)

        summary_path = metrics_dir / f"{prefix}_summary.md"
        summary_text = summary_path.read_text(encoding="utf-8").strip() if summary_path.exists() else ""

        outputs = metrics.get("outputs") if isinstance(metrics.get("outputs"), dict) else {}
        step_captions = outputs.get("figure_captions") if isinstance(outputs.get("figure_captions"), dict) else {}

        raster_exts = (".png", ".jpg", ".jpeg", ".webp")
        fig_entries = collect_output_paths(outputs, "figures", raster_exts)
        if not fig_entries and figures_dir.exists():
            fig_entries = [p.name for p in sorted(figures_dir.glob(f"{prefix}_*.png"))]

        figures: list[dict[str, Any]] = []
        for f_raw in fig_entries:
            fpath = resolve_asset_path(str(f_raw), [figures_dir, run_dir])
            if not fpath or fpath.suffix.lower() not in raster_exts:
                continue
            svg_path = fpath.with_suffix(".svg")
            mime_type = mimetypes.guess_type(fpath.name)[0] or "image/png"
            cap = step_captions.get(fpath.name) or captions.get(fpath.name)
            if not cap:
                cap = f"{title} analytical figure ({fpath.name})."
            figures.append(
                {
                    "filename": fpath.name,
                    "mime": mime_type,
                    "has_svg": svg_path.exists(),
                    "svg_name": svg_path.name if svg_path.exists() else "",
                    "b64": encode_image_b64(fpath),
                    "caption": cap,
                }
            )

        table_entries = collect_output_paths(outputs, "tables", (".csv",))
        if not table_entries and tables_dir.exists():
            table_entries = [str(p) for p in sorted(tables_dir.glob(f"{prefix}_*.csv"))]

        # BIO-V2-04: Prefer step1_4_excluded_tier3_membrane_unverified.csv over the
        # compatibility copy step1_4_excluded_peripheral_membrane.csv (with fallback).
        if prefix == "step1_4":
            new_t3_name = "step1_4_excluded_tier3_membrane_unverified.csv"
            compat_t3_name = "step1_4_excluded_peripheral_membrane.csv"
            new_t3_path = tables_dir / new_t3_name
            compat_t3_path = tables_dir / compat_t3_name
            if new_t3_path.exists():
                table_entries = [t for t in table_entries if Path(str(t)).name != compat_t3_name]
                if not any(Path(str(t)).name == new_t3_name for t in table_entries):
                    table_entries.append(str(new_t3_path))
            elif compat_t3_path.exists() and not any(Path(str(t)).name == compat_t3_name for t in table_entries):
                table_entries.append(str(compat_t3_path))

        tables: list[dict[str, Any]] = []
        seen_tables: set[str] = set()
        for t_raw in table_entries:
            resolved_tp = resolve_asset_path(str(t_raw), [tables_dir, data_dir, run_dir])
            if not resolved_tp or resolved_tp.name in seen_tables:
                continue
            tbl = load_csv_preview(resolved_tp, max_rows=max_preview_rows)
            if tbl:
                seen_tables.add(resolved_tp.name)
                tables.append(tbl)

        lit = metrics.get("literature_citations") if isinstance(metrics.get("literature_citations"), dict) else {}
        pmids = [str(p) for p in (lit.get("unique_pmids") or []) if str(p).strip()]

        steps.append(
            {
                "tab_idx": idx,
                "id": step_raw,
                "code": _step_code(step_raw),
                "prefix": prefix,
                "metrics_filename": mf.name,
                "title": title,
                "qc_status": qc_raw,
                "run_state_status": rs_status,
                "metrics_path": str(mf),
                "badge_cls": badge_cls,
                "badge_text": badge_text,
                "warnings": warnings_list,
                "metrics": metrics,
                "summary": summary_text,
                "figures": figures,
                "tables": tables,
                "pmids": pmids,
                "literature": lit,
            }
        )
    return steps


def build_citations_box(lit: dict[str, Any]) -> str:
    if not lit:
        return ""
    items: list[str] = []
    displayed_pmids: set[str] = set()

    for pub in lit.get("dataset_publications") or []:
        raw_pid = str(pub.get("pmid", "")).strip()
        if raw_pid:
            displayed_pmids.add(raw_pid)
        pid = html.escape(raw_pid)
        items.append(
            f'<li><strong>Dataset Publication:</strong> '
            f'<a class="pmid-pill" href="https://pubmed.ncbi.nlm.nih.gov/{pid}/" target="_blank" rel="noopener">PMID:{pid}</a> '
            f'{html.escape(str(pub.get("title", "")))} '
            f'<span class="sub">({html.escape(str(pub.get("journal", "")))}, {html.escape(str(pub.get("year", "")))})</span></li>'
        )

    for pub in lit.get("method_citations") or []:
        raw_pid = str(pub.get("pmid", "")).strip()
        if raw_pid:
            displayed_pmids.add(raw_pid)
        pid = html.escape(raw_pid)
        items.append(
            f'<li><strong>Methodological Reference:</strong> '
            f'<a class="pmid-pill" href="https://pubmed.ncbi.nlm.nih.gov/{pid}/" target="_blank" rel="noopener">PMID:{pid}</a> '
            f'{html.escape(str(pub.get("title", "")))} '
            f'<span class="sub">({html.escape(str(pub.get("journal", "")))}, {html.escape(str(pub.get("year", "")))})</span></li>'
        )

    for bq in lit.get("biological_queries") or []:
        label = html.escape(str(bq.get("label") or bq.get("query") or "Literature Query"))
        hits = int(bq.get("hit_count") or 0)
        src = html.escape(str(bq.get("source") or "API"))
        arts = bq.get("articles") or []
        if hits == 0 or not arts:
            items.append(f'<li><strong>{label}:</strong> <code>0 hits</code> <span class="sub">({src})</span></li>')
        else:
            links = []
            for a in arts[:2]:
                raw_pid = str(a.get("pmid", "")).strip()
                if raw_pid:
                    displayed_pmids.add(raw_pid)
                pid = html.escape(raw_pid)
                jrn = html.escape(str(a.get("journal", "")))
                yr = html.escape(str(a.get("year", "")))
                links.append(
                    f'<a class="pmid-pill" href="https://pubmed.ncbi.nlm.nih.gov/{pid}/" target="_blank" rel="noopener">PMID:{pid}</a>'
                    + (f' <span class="sub">({jrn}, {yr})</span>' if jrn else "")
                )
            items.append(
                f'<li><strong>{label}:</strong> <strong>{hits:,}</strong> hits via {src} &rarr; {"; ".join(links)}</li>'
            )

    if not items:
        return ""
    u_cnt = len(lit.get("unique_pmids") or [])
    d_cnt = len(displayed_pmids)
    hdr_cnt = f"{d_cnt} displayed / {u_cnt} total unique PMIDs" if d_cnt < u_cnt else f"{u_cnt} unique PMIDs"
    return (
        f"<div class='citation-box'><strong>Verified Literature Citations ({hdr_cnt} via NCBI E-utilities / Europe PMC):</strong>"
        f"<ul>{''.join(items)}</ul></div>"
    )


def build_artifacts_box(run_dir: Path, metrics: dict[str, Any]) -> str:
    outputs = metrics.get("outputs") if isinstance(metrics.get("outputs"), dict) else {}
    tables_dir = run_dir / "tables"
    data_dir = run_dir / "data"
    figures_dir = run_dir / "figures"

    links: list[str] = []
    seen: set[str] = set()
    allowed_exts = (".fasta", ".fa", ".tsv", ".csv", ".svg", ".txt", ".gz")

    for out_k, out_v in outputs.items():
        if out_k == "figure_captions":
            continue
        vals = [out_v] if isinstance(out_v, str) else out_v if isinstance(out_v, list) else []
        for raw_p in vals:
            if not isinstance(raw_p, str):
                continue
            if not raw_p.lower().endswith(allowed_exts):
                continue
            nk = normalized_path_key(raw_p)
            if nk in seen:
                continue
            seen.add(nk)
            resolved = resolve_asset_path(raw_p, [tables_dir, data_dir, figures_dir, run_dir])
            status_tag = "Verified on disk" if resolved else "Path recorded"
            links.append(
                f"<li><strong>{html.escape(out_k.replace('_', ' ').title())}:</strong> "
                f"<code>{html.escape(raw_p)}</code> <span class='sub'>({status_tag})</span></li>"
            )

    if not links:
        return ""
    return f"<div class='artifact-box'><strong>Stage 1 Data, Sequence &amp; Vector Artifacts:</strong><ul>{''.join(links)}</ul></div>"


def build_telemetry_box(metrics: dict[str, Any]) -> str:
    tel = metrics.get("execution_telemetry")
    if not isinstance(tel, dict) or not tel:
        return ""
    elapsed = tel.get("elapsed_seconds", "—")
    chash = str(tel.get("config_hash") or "")[:12] or "—"
    fallbacks = tel.get("fallbacks_used") or []
    fb_txt = ", ".join(html.escape(str(f)) for f in fallbacks) if fallbacks else "None"
    return (
        f"<div class='telemetry-bar'><strong>Execution Telemetry:</strong> "
        f"Elapsed <code>{elapsed}s</code> &nbsp;|&nbsp; Config Hash <code>{html.escape(chash)}</code> "
        f"&nbsp;|&nbsp; Fallbacks: <code>{fb_txt}</code></div>"
    )


def build_flagged_outliers_box(metrics: dict[str, Any]) -> str:
    rows = metrics.get("flagged_samples_table")
    if not isinstance(rows, list) or not rows:
        return ""
    diag_cls_map = {
        "POSSIBLE_LABEL_SWAP": "fail",
        "LOW_DEPTH_OR_DROPOUT": "warn",
        "BIOLOGICAL_HETEROGENEITY_WARN": "info",
    }
    tr_html = []
    for r in rows:
        diag = str(r.get("diagnostic_classification", ""))
        bcls = diag_cls_map.get(diag, "warn")
        tr_html.append(
            f"<tr>"
            f"<td><code>{html.escape(str(r.get('sample_id', '')))}</code></td>"
            f"<td>{html.escape(str(r.get('group', '')))}</td>"
            f"<td>{int(r.get('library_size', 0)):,} ({r.get('library_pct_of_group_median', '—')}%)</td>"
            f"<td>{int(r.get('detected_genes', 0)):,} ({r.get('detected_pct_of_group_median', '—')}%)</td>"
            f"<td>{r.get('within_group_median_r', '—')}</td>"
            f"<td>{r.get('within_group_min_r', '—')}</td>"
            f"<td>{r.get('robust_z', '—')}</td>"
            f"<td>{r.get('PC1', '—')}, {r.get('PC2', '—')}, {r.get('PC3', '—')}</td>"
            f"<td><span class='badge {bcls}'>{html.escape(diag)}</span></td>"
            f"</tr>"
        )
    return f"""
    <h3>Flagged Outlier Sample Diagnostics</h3>
    <div class="md-table-wrap">
      <table class="md-table">
        <thead>
          <tr>
            <th>Sample</th><th>Group</th><th>Library Size (% Grp Med)</th><th>Detected Genes (% Grp Med)</th>
            <th>Within Median r</th><th>Within Min r</th><th>Robust Z</th><th>PC1, PC2, PC3</th><th>Diagnostic Classification</th>
          </tr>
        </thead>
        <tbody>{''.join(tr_html)}</tbody>
      </table>
    </div>"""


def build_executive_overview_panel(steps: list[dict[str, Any]], banner_html: str = "") -> str:
    by_code = {s["code"]: s["metrics"] for s in steps}

    def _g(code: str, *keys: str, default: Any = "—") -> Any:
        cur: Any = by_code.get(code)
        for k in keys:
            if not isinstance(cur, dict) or k not in cur:
                return default
            cur = cur[k]
        return default if cur is None else cur

    all_pmids: list[str] = []
    seen_p: set[str] = set()
    for s in steps:
        for p in s["pmids"]:
            if p not in seen_p:
                seen_p.add(p)
                all_pmids.append(p)

    ds_pubs = ((_g("0.0", "literature_citations", default={}) or {}).get("dataset_publications") or [])
    ds_pmids = ", ".join(f"PMID:{p['pmid']}" for p in ds_pubs[:3]) if ds_pubs else "None retrieved"

    retained = _g("1.1", "gene_stats", "genes_retained", default=0)
    before = _g("1.1", "gene_stats", "genes_before_filtering", default=0)
    ret_pct = _g("1.1", "gene_stats", "retention_percent", default="—")
    aligned = _g("1.1", "sample_stats", "aligned_samples", default="—")

    n_sig = _g("1.3", "deg_stats", "total_significant_degs", default=0)
    n_test = _g("1.3", "deg_stats", "total_genes_tested", default=0)
    n_up = _g("1.3", "deg_stats", "upregulated_genes", default=0)
    n_down = _g("1.3", "deg_stats", "downregulated_genes", default=0)
    top_up_syms = ", ".join(str(r.get("gene_symbol", "")) for r in (_g("1.3", "deg_stats", "top_5_upregulated", default=[]) or [])[:3])

    n_exp = _g("1.4", "annotation_stats", "fasta_sequences_exported", default=0)
    n_mem = _g("1.4", "annotation_stats", "cell_membrane_proteins", default=0)
    n_sec = _g("1.4", "annotation_stats", "secreted_extracellular_proteins", default=0)

    n_terms = _g("1.5", "enrichment_stats", "total_significant_terms", default=0)
    n_bp = _g("1.5", "enrichment_stats", "go_bp_terms", default=0)
    n_kegg = _g("1.5", "enrichment_stats", "kegg_pathways", default=0)
    n_reac = _g("1.5", "enrichment_stats", "reactome_pathways", default=0)

    kpi_specs = [
        (
            "Dataset & Cohort (0.0)",
            f"{_g('0.0', 'gse_accession')} ({_g('0.0', 'samples_found')} samples)",
            f"{_g('0.0', 'detected_organism')} | {_g('0.0', 'genome_build')}",
        ),
        (
            "Aligned & Filtered Genes (1.1)",
            f"{retained:,} / {before:,}" if isinstance(retained, int) and isinstance(before, int) else "—",
            f"{ret_pct}% retained across {aligned} aligned samples",
        ),
        (
            "Exploratory QC (1.2)",
            f"PC1+PC2 = {_g('1.2', 'pca_stats', 'cumulative_pc1_pc2_percent')}%",
            f"Median r = {_g('1.2', 'correlation_stats', 'median_off_diagonal_r')} | {_g('1.2', 'within_group_correlation_stats', 'within_group_outlier_count', default=0)} within-group outlier(s)",
        ),
        (
            "Significant DEGs (1.3)",
            f"{n_sig:,} / {n_test:,}" if isinstance(n_sig, int) and isinstance(n_test, int) else "—",
            f"padj < {_g('1.3', 'thresholds', 'padj_cutoff')} | |log2FC| >= {_g('1.3', 'thresholds', 'abs_log2fc_cutoff')}",
        ),
        (
            "Up / Down Split (1.3)",
            f"{n_up:,} Up / {n_down:,} Down" if isinstance(n_up, int) and isinstance(n_down, int) else "—",
            f"Top Up: {top_up_syms}" if top_up_syms else "PyDESeq2 Wald test",
        ),
        (
            "Enriched Pathways (1.5)",
            f"{n_terms:,} Terms" if isinstance(n_terms, int) else "—",
            f"{n_bp} GO:BP | {n_kegg} KEGG | {n_reac} Reactome",
        ),
        (
            "Exported Surfaceome Targets (1.4)",
            f"{n_exp:,} Targets -> Stage 2" if isinstance(n_exp, int) else "—",
            f"{n_mem} Cell Membrane | {n_sec} Secreted",
        ),
        (
            "Verified Literature Grounding",
            f"{len(all_pmids)} Unique PMIDs",
            f"Dataset: {ds_pmids}",
        ),
    ]

    kpi_cards_html = "".join(
        f"""<div class="kpi-card">
          <div class="kpi-label">{html.escape(lbl)}</div>
          <div class="kpi-val">{html.escape(val)}</div>
          <div class="kpi-sub">{html.escape(sub)}</div>
        </div>"""
        for lbl, val, sub in kpi_specs
    )

    funnel_rows: list[str] = []
    warn_items: list[str] = []
    total_warnings = 0

    for st in steps:
        tab_idx = st["tab_idx"]
        title = st["title"]
        badge_cls = st["badge_cls"]
        badge_text = st["badge_text"]
        warns = st["warnings"]
        headline = _step_headline(st["id"], st["metrics"])
        warn_cnt = len(warns)
        total_warnings += warn_cnt
        funnel_rows.append(
            f"""<tr>
              <td><strong>{html.escape(title)}</strong></td>
              <td>{html.escape(headline)}</td>
              <td><span class="badge {badge_cls}">{html.escape(badge_text)}</span></td>
              <td>{warn_cnt}</td>
              <td>{len(st['pmids'])}</td>
              <td><button type="button" class="jump-btn" onclick="openTab({tab_idx})">Inspect &rarr;</button></td>
            </tr>"""
        )
        for w in warns:
            warn_items.append(
                f'<li><button type="button" class="jump-link" onclick="openTab({tab_idx})">{html.escape(title)}</button>: '
                f'{html.escape(str(w))}</li>'
            )

    if warn_items:
        warn_steps_cnt = sum(1 for s in steps if s["warnings"])
        rollup_html = (
            f'<div class="warn-box"><strong>Global QC &amp; Warnings Rollup ({total_warnings} warning(s) across '
            f'{warn_steps_cnt} step(s)):</strong><ul>{"".join(warn_items)}</ul></div>'
        )
    else:
        rollup_html = '<div class="summary-box"><strong>Global QC &amp; Warnings Rollup:</strong> Zero warnings triggered across all Stage 1 steps.</div>'

    return f"""
    <section class="tab-panel active" id="panel_0">
      <h2>Executive Overview &amp; End-to-End Attrition Funnel <span class="badge info">{len(steps)} Steps Compiled</span></h2>
      {banner_html}
      <h3>Master Stage 1 KPI Summary</h3>
      <div class="kpi-grid">{kpi_cards_html}</div>
      <h3>End-to-End Stage 1 Attrition Funnel</h3>
      <div class="md-table-wrap">
        <table class="md-table">
          <thead>
            <tr>
              <th>Stage 1 Step</th>
              <th>Deterministic Funnel / Key Outcome</th>
              <th>QC Status</th>
              <th>Warnings</th>
              <th>PMIDs</th>
              <th>Action</th>
            </tr>
          </thead>
          <tbody>
            {"".join(funnel_rows)}
          </tbody>
        </table>
      </div>
      <h3>Global QC &amp; Warnings Rollup</h3>
      {rollup_html}
    </section>
    """


def build_html(run_dir: Path, steps: list[dict[str, Any]]) -> tuple[str, dict[str, int]]:
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    header_badges: list[str] = []
    tab_buttons: list[str] = ['<button class="tab-btn active" onclick="openTab(0)">Overview</button>']
    banner_html = report_integrity_banner(
        run_dir, ("step0_", "step1_"),
        metric_files=[Path(s["metrics_path"]) for s in steps],
        step_keys=[s["prefix"] for s in steps],
        outputs_list=[
            [str(x) for x in ((s["metrics"].get("outputs") or {}).get("tables") or [])]
            for s in steps
        ],
    )
    panels_html: list[str] = [build_executive_overview_panel(steps, banner_html)]

    total_warnings = 0
    total_figures = 0
    total_tables = 0
    unique_pmids: set[str] = set()

    for st in steps:
        idx = st["tab_idx"]
        title = st["title"]
        badge_cls = st["badge_cls"]
        badge_text = st["badge_text"]
        total_warnings += len(st["warnings"])
        unique_pmids.update(st["pmids"])

        header_badges.append(
            f'<button type="button" class="badge {badge_cls} badge-btn" onclick="openTab({idx})">'
            f'{html.escape(title)}: {html.escape(badge_text)}</button>'
        )
        tab_buttons.append(
            f'<button class="tab-btn" onclick="openTab({idx})">{html.escape(title)}</button>'
        )

        if st["summary"]:
            summary_html = f'<div class="summary-box">{render_markdown_basic(st["summary"])}</div>'
        else:
            summary_html = (
                f'<div class="summary-box muted">No manuscript summary found yet '
                f'(metrics/{html.escape(st["prefix"])}_summary.md).</div>'
            )

        warn_html = ""
        if st["warnings"]:
            warn_items = "".join(f"<li>{html.escape(str(w))}</li>" for w in st["warnings"])
            warn_html = f'<div class="warn-box"><strong>Warnings ({len(st["warnings"])}):</strong><ul>{warn_items}</ul></div>'

        citations_html = build_citations_box(st["literature"])
        artifacts_html = build_artifacts_box(run_dir, st["metrics"])
        telemetry_html = build_telemetry_box(st["metrics"])
        flagged_html = build_flagged_outliers_box(st["metrics"])

        kv_rows = flatten_metrics(st["metrics"])
        metrics_cards = "".join(
            f'<div class="metric-card"><div class="m-key">{html.escape(k)}</div>'
            f'<div class="m-val">{html.escape(v)}</div></div>'
            for k, v in kv_rows
        )

        figs_html = ""
        if st["figures"]:
            any_svg = any(f.get("has_svg") for f in st["figures"])
            fig_cards = ""
            for fig in st["figures"]:
                total_figures += 1
                svg_badge = (
                    f' <span class="fmt-tag">300 DPI PNG + Vector SVG ({html.escape(fig["svg_name"])})</span>'
                    if fig.get("has_svg")
                    else ' <span class="fmt-tag">300 DPI PNG</span>'
                )
                fig_cards += f"""
                <div class="fig-card">
                  <img src="data:{html.escape(fig['mime'])};base64,{fig['b64']}" alt="{html.escape(fig['filename'])}" title="Click to zoom" onclick="openLightbox(this)"/>
                  <div class="fig-cap"><strong>{html.escape(fig['filename'])}</strong>{svg_badge}<br>{html.escape(fig['caption'])}</div>
                </div>"""
            hdr_note = "300 DPI PNG + Editable Vector SVG — click any figure to zoom" if any_svg else "300 DPI — click any figure to zoom"
            figs_html = f'<h3>Publication-Ready Figures ({hdr_note})</h3><div class="fig-grid">{fig_cards}</div>'

        tables_html = ""
        for t_idx, tbl in enumerate(st["tables"]):
            total_tables += 1
            uid = f"tbl_{idx}_{t_idx}"
            tbl_json = json.dumps(tbl, ensure_ascii=False).replace("</", "<\\/")
            col_options = '<option value="all" selected>All Columns</option>' + "".join(
                f'<option value="{c_i}">{html.escape(col)}</option>'
                for c_i, col in enumerate(tbl["columns"])
            )
            tables_html += f"""
            <div class="table-section" id="{uid}_wrap">
              <h3>Dataset Explorer: {html.escape(tbl['name'])}
                <span class="sub">(Previewing up to {tbl['preview_rows']:,} of {tbl['total_rows']:,} total rows)</span>
              </h3>
              <div class="controls">
                <label>Rows:
                  <select id="{uid}_limit" onchange="renderTable('{uid}')">
                    <option value="10" selected>10</option>
                    <option value="25">25</option>
                    <option value="50">50</option>
                    <option value="100">100</option>
                    <option value="200">200</option>
                  </select>
                </label>
                <label>Search in:
                  <select id="{uid}_search_col" onchange="renderTable('{uid}')">
                    {col_options}
                  </select>
                </label>
                <input type="text" id="{uid}_search" placeholder="Type gene symbol, ID, or value..." oninput="renderTable('{uid}')" />
                <button type="button" class="dl-btn" onclick="downloadTableCsv('{uid}')">Download CSV</button>
                <span class="match-count" id="{uid}_status"></span>
              </div>
              <div class="col-toggles" id="{uid}_cols"></div>
              <div class="table-scroll"><table id="{uid}_table"></table></div>
              <script>window.TABLE_DATA = window.TABLE_DATA || {{}}; window.TABLE_DATA["{uid}"] = {tbl_json};</script>
            </div>"""

        panels_html.append(
            f"""
        <section class="tab-panel" id="panel_{idx}">
          <h2>{html.escape(title)} <span class="badge {badge_cls}">{html.escape(badge_text)}</span></h2>
          {telemetry_html}
          <h3>Authentic Scientific &amp; Manuscript Summary</h3>
          {summary_html}
          {warn_html}
          {flagged_html}
          {citations_html}
          {artifacts_html}
          <h3>Deterministic Metrics (from metrics/{html.escape(st['metrics_filename'])})</h3>
          <div class="metrics-grid">{metrics_cards}</div>
          {figs_html}
          {tables_html}
        </section>"""
        )

    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8"/>
<title>Stage 1 Bulk RNA-Seq Transcriptomics Dashboard — {html.escape(run_dir.name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: #f8fafc; color: #0f172a; }}
  header {{ background: linear-gradient(135deg, #0f172a 0%, #1e3a8a 100%); color: #fff; padding: 22px 32px; }}
  header h1 {{ margin: 0 0 8px 0; font-size: 22px; letter-spacing: -0.01em; }}
  .meta {{ font-size: 13px; color: #cbd5e1; margin-bottom: 12px; }}
  .badge {{ display: inline-block; padding: 4px 10px; border-radius: 999px; font-size: 12px; font-weight: 600; margin-right: 6px; margin-bottom: 4px; }}
  .badge.pass {{ background: #dcfce7; color: #166534; }}
  .badge.warn {{ background: #fef3c7; color: #92400e; }}
  .badge.fail {{ background: #fee2e2; color: #991b1b; }}
  .badge.info {{ background: #dbeafe; color: #1e40af; }}
  .badge.awaiting {{ background: #ede9fe; color: #5b21b6; }}
  .badge.stale {{ background: #ffedd5; color: #9a3412; border: 1px dashed #ea580c; }}
  .badge.unknown {{ background: #e5e7eb; color: #374151; }}
  .telemetry-bar {{ background: #f1f5f9; border: 1px solid #cbd5e1; padding: 8px 14px; border-radius: 6px; font-size: 12.5px; margin-bottom: 14px; color: #334155; }}
  .badge-btn {{ border: none; cursor: pointer; }}
  .badge-btn:hover {{ filter: brightness(0.95); }}
  .tabs {{ background: #e2e8f0; padding: 8px 32px 0; display: flex; gap: 6px; flex-wrap: wrap; }}
  .tab-btn {{ border: none; background: #cbd5e1; padding: 10px 14px; border-radius: 8px 8px 0 0; cursor: pointer; font-weight: 600; color: #334155; font-size: 13px; }}
  .tab-btn.active {{ background: #f8fafc; color: #1d4ed8; border-top: 3px solid #1d4ed8; }}
  main {{ padding: 24px 32px; max-width: 1440px; margin: auto; }}
  .tab-panel {{ display: none; }}
  .tab-panel.active {{ display: block; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(240px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .kpi-card {{ background: #fff; padding: 14px 16px; border-radius: 8px; border-top: 3px solid #2563eb; box-shadow: 0 1px 3px rgba(0,0,0,0.06); }}
  .kpi-label {{ font-size: 11px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; font-weight: 600; }}
  .kpi-val {{ font-size: 19px; font-weight: 700; color: #0f172a; margin-top: 5px; }}
  .kpi-sub {{ font-size: 12px; color: #475569; margin-top: 4px; }}
  .jump-btn {{ border: 1px solid #2563eb; background: #eff6ff; color: #1d4ed8; padding: 4px 10px; border-radius: 5px; cursor: pointer; font-size: 12px; font-weight: 600; }}
  .jump-btn:hover {{ background: #1d4ed8; color: #fff; }}
  .jump-link {{ border: none; background: none; color: #1d4ed8; font-weight: 700; cursor: pointer; padding: 0; text-decoration: underline; font-size: inherit; }}
  .dl-btn {{ border: 1px solid #1d4ed8; background: #1d4ed8; color: #fff; padding: 6px 12px; border-radius: 6px; font-size: 12.5px; font-weight: 600; cursor: pointer; }}
  .dl-btn:hover {{ background: #1e40af; }}
  .pmid-pill {{ display: inline-block; background: #eff6ff; color: #1d4ed8; border: 1px solid #bfdbfe; padding: 1px 6px; border-radius: 4px; font-size: 12px; font-weight: 600; text-decoration: none; }}
  .pmid-pill:hover {{ background: #dbeafe; text-decoration: underline; }}
  .summary-box {{ background: #fff; border-left: 4px solid #2563eb; padding: 18px 22px; border-radius: 6px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); line-height: 1.65; }}
  .summary-box.muted {{ color: #64748b; font-style: italic; }}
  .summary-box .md-h-main {{ margin: 0 0 12px 0; color: #0f172a; font-size: 17px; border-bottom: 1px solid #e2e8f0; padding-bottom: 6px; }}
  .summary-box .md-h-sec {{ margin: 14px 0 6px 0; color: #1e3a8a; font-size: 14.5px; text-transform: uppercase; letter-spacing: 0.02em; }}
  .summary-box .md-p {{ margin: 6px 0; font-size: 14px; }}
  .summary-box .md-list {{ margin: 6px 0 8px 0; padding-left: 22px; font-size: 14px; }}
  .summary-box .md-list li {{ margin: 4px 0; }}
  .summary-box .md-list li.sub-li {{ margin-left: 18px; list-style-type: circle; }}
  .summary-box code, .artifact-box code, .citation-box code {{ background: #f1f5f9; padding: 1px 6px; border-radius: 4px; font-size: 12.5px; color: #0f172a; }}
  .summary-box .md-hr {{ border: none; border-top: 1px solid #e2e8f0; margin: 12px 0; }}
  .md-table-wrap {{ overflow-x: auto; margin: 12px 0; border: 1px solid #e2e8f0; border-radius: 6px; background: #fff; }}
  .md-table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  .md-table th, .md-table td {{ padding: 8px 12px; border-bottom: 1px solid #e2e8f0; text-align: left; white-space: normal; }}
  .md-table th {{ background: #f1f5f9; font-weight: 600; }}
  .warn-box {{ background: #fffbeb; border-left: 4px solid #d97706; padding: 12px 16px; margin-top: 14px; border-radius: 6px; font-size: 13.5px; }}
  .warn-box ul {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .citation-box {{ background: #f8fafc; border-left: 4px solid #6366f1; padding: 12px 16px; margin-top: 14px; border-radius: 6px; font-size: 13.5px; box-shadow: 0 1px 2px rgba(0,0,0,0.04); }}
  .citation-box ul {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .citation-box li {{ margin: 4px 0; }}
  .artifact-box {{ background: #eff6ff; border-left: 4px solid #3b82f6; padding: 12px 16px; margin-top: 14px; border-radius: 6px; font-size: 13.5px; }}
  .artifact-box ul {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .metrics-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(220px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .metric-card {{ background: #fff; padding: 12px 14px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); }}
  .m-key {{ font-size: 11px; color: #64748b; text-transform: uppercase; letter-spacing: 0.03em; }}
  .m-val {{ font-size: 14.5px; font-weight: 700; margin-top: 4px; word-break: break-word; line-height: 1.4; }}
  .fig-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); gap: 18px; margin-bottom: 24px; }}
  .fig-card {{ background: #fff; padding: 14px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.08); }}
  .fig-card img {{ width: 100%; height: auto; border-radius: 4px; cursor: zoom-in; }}
  .fig-cap {{ font-size: 13px; color: #334155; margin-top: 10px; line-height: 1.45; }}
  .fmt-tag {{ display: inline-block; background: #eff6ff; color: #1d4ed8; font-size: 11px; font-weight: 600; padding: 2px 7px; border-radius: 999px; margin-left: 6px; }}
  .table-section {{ background: #fff; padding: 16px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); margin-bottom: 20px; }}
  .sub {{ font-size: 12px; font-weight: 400; color: #64748b; }}
  .controls {{ display: flex; gap: 12px; align-items: center; margin-bottom: 10px; flex-wrap: wrap; }}
  .controls select, .controls input {{ padding: 6px 10px; border: 1px solid #cbd5e1; border-radius: 6px; font-size: 13px; }}
  .match-count {{ font-size: 12.5px; color: #475569; font-weight: 600; }}
  .col-toggles {{ display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 12px; font-size: 12px; }}
  .col-toggles label {{ background: #f1f5f9; padding: 3px 8px; border-radius: 4px; cursor: pointer; }}
  .table-scroll {{ overflow-x: auto; max-height: 480px; border: 1px solid #e2e8f0; border-radius: 6px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  th, td {{ padding: 7px 10px; border-bottom: 1px solid #e2e8f0; text-align: left; white-space: nowrap; }}
  th {{ background: #f1f5f9; position: sticky; top: 0; font-weight: 600; }}
  th.sortable {{ cursor: pointer; user-select: none; }}
  th.sortable:hover {{ background: #e2e8f0; }}
  mark {{ background: #fef08a; color: #0f172a; padding: 0 2px; border-radius: 2px; }}
  .lightbox {{ display: none; position: fixed; inset: 0; background: rgba(15, 23, 42, 0.88); z-index: 9999; align-items: center; justify-content: center; flex-direction: column; padding: 24px; }}
  .lightbox.open {{ display: flex; }}
  .lightbox img {{ max-width: 94vw; max-height: 84vh; border-radius: 6px; background: #fff; box-shadow: 0 12px 40px rgba(0,0,0,0.45); }}
  .lightbox-cap {{ color: #e2e8f0; margin-top: 12px; font-size: 13px; max-width: 900px; text-align: center; }}
  .lightbox-close {{ position: absolute; top: 18px; right: 26px; background: #fff; color: #0f172a; border: none; border-radius: 999px; width: 34px; height: 34px; font-size: 20px; font-weight: 700; cursor: pointer; }}
  @media print {{
    body {{ background: #fff; }}
    .tabs, .controls, .col-toggles, .jump-btn, .dl-btn, .lightbox {{ display: none !important; }}
    .tab-panel {{ display: block !important; page-break-before: always; }}
    .tab-panel:first-of-type {{ page-break-before: auto; }}
    .table-scroll {{ max-height: none !important; overflow: visible !important; }}
    .fig-card {{ break-inside: avoid; }}
  }}
</style>
</head>
<body>
<header>
  <h1>Stage 1: Bulk RNA-Seq Transcriptomics &amp; Surfaceome Discovery Dashboard</h1>
  <div class="meta">Run Directory: {html.escape(str(run_dir))} &nbsp;|&nbsp; Generated: {timestamp} &nbsp;|&nbsp; Steps: {len(steps)} &nbsp;|&nbsp; Warnings: {total_warnings} &nbsp;|&nbsp; Verified PMIDs: {len(unique_pmids)} &nbsp;|&nbsp; Source of Truth: Deterministic step0/step1 metrics.json</div>
  <div>{"".join(header_badges)}</div>
</header>
<div class="tabs">{"".join(tab_buttons)}</div>
<main>{"".join(panels_html)}</main>
<div class="lightbox" id="lightbox" onclick="if(event.target===this) closeLightbox()">
  <button type="button" class="lightbox-close" onclick="closeLightbox()" aria-label="Close">&times;</button>
  <img id="lightbox_img" src="" alt=""/>
  <div class="lightbox-cap" id="lightbox_cap"></div>
</div>
<script>
window.TABLE_SORT = window.TABLE_SORT || {{}};

function openTab(idx) {{
  document.querySelectorAll('.tab-btn').forEach((b, i) => b.classList.toggle('active', i === idx));
  document.querySelectorAll('.tab-panel').forEach((p, i) => p.classList.toggle('active', i === idx));
  window.scrollTo({{ top: 0, behavior: 'smooth' }});
}}

function openLightbox(imgEl) {{
  const lb = document.getElementById('lightbox');
  const lbImg = document.getElementById('lightbox_img');
  const lbCap = document.getElementById('lightbox_cap');
  if (!lb || !lbImg) return;
  lbImg.src = imgEl.src;
  lbImg.alt = imgEl.alt || '';
  const card = imgEl.closest('.fig-card');
  const capEl = card ? card.querySelector('.fig-cap') : null;
  lbCap.textContent = capEl ? capEl.textContent : (imgEl.alt || '');
  lb.classList.add('open');
}}

function closeLightbox() {{
  const lb = document.getElementById('lightbox');
  if (lb) lb.classList.remove('open');
}}

document.addEventListener('keydown', (e) => {{
  if (e.key === 'Escape') closeLightbox();
}});

function escapeHtml(str) {{
  return String(str).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}}

function escapeRegExp(str) {{
  return str.replace(/[.*+?^${{}}()|[\\]\\\\]/g, '\\\\$&');
}}

function highlightCell(val, query) {{
  const safe = escapeHtml(val);
  if (!query) return safe;
  const re = new RegExp('(' + escapeRegExp(escapeHtml(query)) + ')', 'gi');
  return safe.replace(re, '<mark>$1</mark>');
}}

function getFilteredSortedRows(uid) {{
  const data = (window.TABLE_DATA || {{}})[uid];
  const searchCol = document.getElementById(uid + '_search_col').value;
  const query = (document.getElementById(uid + '_search').value || '').trim();
  const qLower = query.toLowerCase();

  let rows = data.rows.filter(row => {{
    if (!qLower) return true;
    if (searchCol === 'all') return row.some(cell => String(cell).toLowerCase().includes(qLower));
    const idx = parseInt(searchCol, 10);
    return String(row[idx] ?? '').toLowerCase().includes(qLower);
  }});

  const sortState = window.TABLE_SORT[uid];
  if (sortState && typeof sortState.col === 'number') {{
    const {{ col, asc }} = sortState;
    rows = rows.slice().sort((a, b) => {{
      const va = String(a[col] ?? '').trim();
      const vb = String(b[col] ?? '').trim();
      const na = va !== '' && !isNaN(Number(va.replace(/,/g, ''))) ? Number(va.replace(/,/g, '')) : null;
      const nb = vb !== '' && !isNaN(Number(vb.replace(/,/g, ''))) ? Number(vb.replace(/,/g, '')) : null;
      let cmp = 0;
      if (na !== null && nb !== null) {{
        cmp = na - nb;
      }} else {{
        cmp = va.localeCompare(vb, undefined, {{ numeric: true, sensitivity: 'base' }});
      }}
      return asc ? cmp : -cmp;
    }});
  }}
  return {{ rows, query }};
}}

function sortTable(uid, colIdx) {{
  const cur = window.TABLE_SORT[uid];
  if (cur && cur.col === colIdx) {{
    window.TABLE_SORT[uid] = {{ col: colIdx, asc: !cur.asc }};
  }} else {{
    window.TABLE_SORT[uid] = {{ col: colIdx, asc: true }};
  }}
  renderTable(uid);
}}

function downloadTableCsv(uid) {{
  const data = (window.TABLE_DATA || {{}})[uid];
  if (!data) return;
  const visibleCols = [];
  document.querySelectorAll(`#${{uid}}_cols input[type="checkbox"]`).forEach(cb => {{
    if (cb.checked) visibleCols.push(parseInt(cb.dataset.col, 10));
  }});
  const {{ rows }} = getFilteredSortedRows(uid);
  const csvEsc = (v) => '"' + String(v ?? '').replace(/"/g, '""') + '"';
  const lines = [visibleCols.map(c => csvEsc(data.columns[c])).join(',')];
  rows.forEach(r => lines.push(visibleCols.map(c => csvEsc(r[c])).join(',')));
  const blob = new Blob([lines.join('\\n')], {{ type: 'text/csv;charset=utf-8;' }});
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = data.name || (uid + '.csv');
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}}

function renderTable(uid) {{
  const data = (window.TABLE_DATA || {{}})[uid];
  if (!data) return;
  const limit = parseInt(document.getElementById(uid + '_limit').value, 10) || 10;
  const colsDiv = document.getElementById(uid + '_cols');
  if (colsDiv && !colsDiv.dataset.init) {{
    colsDiv.dataset.init = '1';
    colsDiv.innerHTML = data.columns.map((c, i) =>
      `<label><input type="checkbox" checked onchange="renderTable('${{uid}}')" data-col="${{i}}"/> ${{escapeHtml(c)}}</label>`
    ).join('');
  }}
  const visibleCols = Array.from(colsDiv.querySelectorAll('input:checked')).map(cb => parseInt(cb.dataset.col, 10));
  const {{ rows: filtered, query }} = getFilteredSortedRows(uid);
  const shown = filtered.slice(0, limit);
  const statusEl = document.getElementById(uid + '_status');
  if (statusEl) statusEl.textContent = `Showing ${{shown.length}} of ${{filtered.length}} matching rows`;

  const sortState = window.TABLE_SORT[uid];
  const thead = '<thead><tr>' + visibleCols.map(i => {{
    const arrow = (sortState && sortState.col === i) ? (sortState.asc ? ' ▲' : ' ▼') : '';
    return `<th class="sortable" onclick="sortTable('${{uid}}', ${{i}})">${{escapeHtml(data.columns[i])}}${{arrow}}</th>`;
  }}).join('') + '</tr></thead>';
  const tbody = '<tbody>' + shown.map(row =>
    '<tr>' + visibleCols.map(i => `<td>${{highlightCell(row[i] ?? '', query)}}</td>`).join('') + '</tr>'
  ).join('') + '</tbody>';
  document.getElementById(uid + '_table').innerHTML = thead + tbody;
}}

document.addEventListener('DOMContentLoaded', () => {{
  Object.keys(window.TABLE_DATA || {{}}).forEach(renderTable);
}});
</script>
</body>
</html>"""

    stats = {
        "steps": len(steps),
        "warnings": total_warnings,
        "unique_pmids": len(unique_pmids),
        "figures": total_figures,
        "tables": total_tables,
    }
    return html_doc, stats


def main() -> int:
    parser = argparse.ArgumentParser(description="Build Stage 1 interactive HTML pipeline report from run directory.", epilog=EXIT_CODE_EPILOG)
    parser.add_argument("--run-dir", required=True, help="Path to pipeline run directory")
    parser.add_argument("--max-preview-rows", type=int, default=200, help="Max rows per CSV table preview (default: 200)")
    args = parser.parse_args()

    t0 = time.monotonic()
    started_at_utc = utc_now_iso()
    run_dir = Path(args.run_dir)
    try:
        steps = discover_steps(run_dir, max_preview_rows=args.max_preview_rows)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return EXIT_VALIDATION
    if not steps:
        print(f"ERROR: No Stage 1 metrics files found in {run_dir / 'metrics'}",
              file=sys.stderr)
        return EXIT_VALIDATION

    out_dir = run_dir / "reports"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "pipeline_report.html"
    html_doc, stats = build_html(run_dir, steps)
    write_text_atomic(out_path, html_doc, encoding="utf-8")
    html_bytes = int(out_path.stat().st_size)
    size_kb = html_bytes / 1024.0
    elapsed_seconds = round(time.monotonic() - t0, 4)
    ended_at_utc = utc_now_iso()

    metrics_dir = run_dir / "metrics"
    metrics_dir.mkdir(parents=True, exist_ok=True)
    input_metric_files = [metrics_dir / s["metrics_filename"] for s in steps]
    telemetry = build_execution_telemetry(
        started_at_utc=started_at_utc,
        ended_at_utc=ended_at_utc,
        elapsed_seconds=elapsed_seconds,
        cli_args=vars(args),
        warnings=[f"{stats['warnings']} total warning(s) rolled up from Stage 1 steps"] if stats["warnings"] > 0 else [],
        fallbacks_used=[],
        input_files=input_metric_files,
    )
    report_metrics_path = metrics_dir / "stage1_report_metrics.json"
    # B-16: report qc is derived from compiled steps, never hardcoded PASS.
    # The builder itself exits 0 when it compiled stale/awaiting/failed
    # steps (bannered); only missing/corrupt required metrics exit 2.
    badge_classes = {s["badge_cls"] for s in steps}
    if "fail" in badge_classes:
        report_qc = "FAIL"
    elif badge_classes & {"warn", "awaiting", "stale", "unknown"} or stats["warnings"] > 0:
        report_qc = "WARN"
    else:
        report_qc = "PASS"
    report_metrics = {
        "step": "stage1_report",
        "qc_status": report_qc,
        "elapsed_seconds": elapsed_seconds,
        "steps_included": stats["steps"],
        "figures_embedded": stats["figures"],
        "tables_embedded": stats["tables"],
        "verified_pmids": stats["unique_pmids"],
        "html_bytes": html_bytes,
        "warnings_rolled_up": stats["warnings"],
        "outputs": {
            "report_html": str(out_path),
            "metrics_json": str(report_metrics_path),
        },
        "execution_telemetry": telemetry,
    }
    write_json_atomic(report_metrics_path, report_metrics)

    rep_status = "COMPLETED_WITH_WARNINGS" if report_qc != "PASS" else "COMPLETED"
    update_step_state(
        run_dir,
        "stage1_report",
        rep_status,
        config_hash=telemetry["config_hash"],
        warnings_count=stats["warnings"],
        metrics_path=str(report_metrics_path),
        note=f"{stats['steps']} steps, {stats['figures']} figures, {stats['tables']} tables",
    )
    handoff = write_stage1_handoff(run_dir)
    print(
        f"[Stage 1 Dashboard] Generated ({stats['steps']} steps, {stats['warnings']} warnings, "
        f"{stats['unique_pmids']} verified PMIDs, {stats['figures']} figures, {stats['tables']} tables, "
        f"{size_kb:,.1f} KB, {elapsed_seconds:.2f}s, handoff={handoff['run_state_status']}) -> {out_path}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
