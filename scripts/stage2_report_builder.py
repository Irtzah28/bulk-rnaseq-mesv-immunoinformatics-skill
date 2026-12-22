#!/usr/bin/env python3
"""
Stage 2 Dedicated Interactive Dashboard Builder
Compiles all completed Stage 2 (step2_*_metrics.json) immunoinformatics & MESV steps
into a single self-contained interactive HTML report (no network access
at build or view time; the 3Dmol.js viewer is the vendored, checksummed
assets/3Dmol-min.js inlined into the HTML, never a CDN download):
  <run_dir>/reports/stage2_mesv_report.html

Features:
  - Strictly isolated to Stage 2 steps (step2_*_metrics.json) — never mixes Stage 1 tabs
  - Natural step ordering (2.1a -> 2.1b -> 2.1c -> 2.2a -> 2.2b -> ... -> 2.7)
  - Authentic scientific summary rendering (step2_*_summary.md) including Markdown tables
  - Deterministic metrics cards directly from step2_*_metrics.json
  - Explicit QC badges (PASS / WARN / FAIL) & warning callouts
  - Embedded 300 DPI PNG figures (base64) with captions from figures/captions.json
  - Interactive searchable, filterable, column-toggleable CSV tables (no CDN)
"""

import argparse
import base64
import csv
import html
import json
import mimetypes
import re
import hashlib
import sys
from datetime import datetime
from pathlib import Path
from typing import Any, Sequence

import pandas as pd
from exit_codes import (
    EXIT_CODE_EPILOG,
    EXIT_VALIDATION,
    report_integrity_banner,
    resolve_badge,
    run_state_step_statuses,
)


REPO_ROOT = Path(__file__).resolve().parent.parent
THREEDMOL_ASSET = REPO_ROOT / "assets" / "3Dmol-min.js"
# Vendored 3Dmol.js 2.4.2 (assets/3Dmol-min.js, tracked in git). The report
# builder NEVER downloads it: a missing/corrupt asset yields an honest
# "viewer unavailable offline" placeholder instead of a silent CDN fetch
# that would break the offline claim (B-16).
THREEDMOL_SHA256 = "06b6d2fc7d418e8bef62a32cca44373ff21b2b787bd377613dd4039394a4e9ff"


def ensure_3dmol_script_tag() -> str:
    """Inline the vendored, checksum-verified 3Dmol.js; placeholder if absent.

    No network access, no CDN <script src>, no writes into the repo tree.
    Provenance (asset path + SHA-256) is stamped as an HTML comment.
    """
    try:
        js_bytes = THREEDMOL_ASSET.read_bytes()
    except OSError:
        js_bytes = b""
    digest = hashlib.sha256(js_bytes).hexdigest() if js_bytes else ""
    if len(js_bytes) > 50_000 and digest == THREEDMOL_SHA256:
        js_txt = js_bytes.decode("utf-8", errors="replace").replace("</script", r"<\/script")
        return (f"<!-- 3Dmol.js vendored asset: assets/3Dmol-min.js "
                f"sha256={digest} -->\n<script>{js_txt}</script>")
    print(
        "[Stage 2 Dashboard] WARNING: vendored assets/3Dmol-min.js missing "
        f"or checksum mismatch (sha256={digest or 'absent'}); embedding "
        "offline placeholder instead of downloading from a CDN.",
        file=sys.stderr)
    return (
        "<script>window.__3DMOL_UNAVAILABLE_OFFLINE__ = true;</script>"
        '<div class="warn-box">3Dmol.js viewer unavailable offline '
        "(vendored assets/3Dmol-min.js missing or checksum mismatch; no CDN "
        "download attempted). View the 300 DPI PyMOL ray-traced figures "
        "in each step tab.</div>")


STEP_TITLE_OVERRIDES: dict[str, str] = {
    "2.1d_target_evidence_curation": "2.1d Target Evidence Curation",
    "2.6b_nma_dynamics": "2.6b NMA Dynamics",
    "2.8_insilico_cloning": "2.8 In-Silico Cloning",
}

ACRONYM_TOKENS = {"nma", "mhc", "hla", "cds", "cai", "rbs", "tlr4", "3d", "qc"}


def natural_sort_key(path: Path) -> list[Any]:
    """Sort step2_1a, step2_1b, step2_2a, step2_2b, ..., step2_6, step2_6b, ..., step2_9 in order."""
    parts = re.split(r"(\d+)", path.stem.lower())
    return [int(p) if p.isdigit() else p for p in parts]


def format_step_title(step_raw: str) -> str:
    """Convert '2.1a_ectodomain_extraction' -> '2.1a Ectodomain Extraction' with clean overrides."""
    if step_raw in STEP_TITLE_OVERRIDES:
        return STEP_TITLE_OVERRIDES[step_raw]
    parts = step_raw.split("_")
    if not parts:
        return step_raw
    words = []
    for p in parts[1:]:
        low = p.lower()
        if low == "insilico":
            words.append("In-Silico")
        elif low in ACRONYM_TOKENS:
            words.append(low.upper())
        else:
            words.append(p.capitalize())
    return " ".join([parts[0]] + words)


def md_to_html(md_text: str) -> str:
    """Lightweight deterministic Markdown-to-HTML renderer (headings, lists, tables, inline code/bold)."""
    lines = md_text.strip().splitlines()
    out: list[str] = []
    in_list = False
    table_buf: list[str] = []

    def inline_fmt(text: str) -> str:
        esc = html.escape(text)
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

        esc = re.sub(r"`([^`]+)`", _stash_code, esc)
        esc = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", esc)
        for idx, span in enumerate(code_spans):
            esc = esc.replace(f"\x00CODE{idx}\x00", span)
        return esc

    def flush_table() -> None:
        nonlocal table_buf
        if not table_buf:
            return
        parsed_rows: list[list[str]] = []
        for row_line in table_buf:
            cells = [c.strip() for c in row_line.strip().strip("|").split("|")]
            parsed_rows.append(cells)
        if len(parsed_rows) >= 2 and all(re.fullmatch(r":?-{2,}:?", c.replace(" ", "")) for c in parsed_rows[1]):
            header = parsed_rows[0]
            body = parsed_rows[2:]
            out.append("<div class='md-table-wrap'><table class='md-table'><thead><tr>")
            out.append("".join(f"<th>{inline_fmt(c)}</th>" for c in header))
            out.append("</tr></thead><tbody>")
            for b_row in body:
                out.append("<tr>" + "".join(f"<td>{inline_fmt(c)}</td>" for c in b_row) + "</tr>")
            out.append("</tbody></table></div>")
        else:
            for raw_l in table_buf:
                out.append(f"<p class='md-p'>{inline_fmt(raw_l)}</p>")
        table_buf = []

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("|") and "|" in stripped[1:]:
            if in_list:
                out.append("</ul>")
                in_list = False
            table_buf.append(stripped)
            continue

        flush_table()

        if not stripped:
            continue
        if stripped.startswith("#"):
            if in_list:
                out.append("</ul>")
                in_list = False
            heading = stripped.lstrip("#").strip()
            out.append(f"<h3 class='md-h'>{inline_fmt(heading)}</h3>")
        elif stripped.startswith(("- ", "* ")):
            if not in_list:
                out.append("<ul class='md-list'>")
                in_list = True
            indent = len(line) - len(line.lstrip())
            cls = " class='sub-li'" if indent >= 2 else ""
            out.append(f"<li{cls}>{inline_fmt(stripped[2:].strip())}</li>")
        else:
            if in_list:
                out.append("</ul>")
                in_list = False
            out.append(f"<p class='md-p'>{inline_fmt(stripped)}</p>")

    flush_table()
    if in_list:
        out.append("</ul>")
    return "\n".join(out)


def _is_path_metric(key: str, val: Any) -> bool:
    """Return True if a metric key/value represents a raw file path that belongs in artifacts."""
    kl = key.lower()
    if kl.startswith("input_") or kl.endswith(
        ("_csv", "_tsv", "_file", "_pdb", "_fasta", "_png", "_svg", "_gb", "_pdf", "_path")
    ):
        return True
    if isinstance(val, str):
        vl = val.strip().lower()
        if vl.endswith(
            (".csv", ".tsv", ".fasta", ".fa", ".pdb", ".gb", ".png", ".svg", ".pdf", ".pml", ".ipynb", ".md", ".json")
        ):
            return True
        if "results\\" in vl or "results/" in vl:
            return True
    return False


def flatten_metrics(obj: dict[str, Any], prefix: str = "") -> list[tuple[str, str]]:
    """Flatten deterministic metrics JSON into clean key-value cards (excluding raw paths and None)."""
    skip_keys = {"outputs", "warnings", "authenticity_note", "literature_citations", "dataset_publication"}
    items: list[tuple[str, str]] = []

    for k, v in obj.items():
        if k in skip_keys or v is None:
            continue
        if _is_path_metric(k, v):
            continue
        if isinstance(v, str) and not v.strip():
            continue
        label = f"{prefix} / {k.replace('_', ' ').title()}" if prefix else k.replace("_", " ").title()
        if isinstance(v, dict):
            if v:
                items.extend(flatten_metrics(v, label))
        elif isinstance(v, list):
            if not v:
                continue
            if all(isinstance(x, (str, int, float, bool)) for x in v):
                if len(v) <= 6:
                    items.append((label, ", ".join(str(x) for x in v)))
                else:
                    items.append((label, ", ".join(str(x) for x in v[:6]) + f" (+{len(v) - 6} more)"))
            else:
                items.append((label, f"{len(v)} structured entries (see table below)"))
        elif isinstance(v, int) and not isinstance(v, bool):
            items.append((label, f"{v:,}"))
        elif isinstance(v, float):
            items.append((label, f"{v:.4g}" if abs(v) < 0.01 and v != 0 else f"{v:,}"))
        else:
            items.append((label, str(v)))
    return items


def resolve_asset_path(raw_path: str, fallback_dirs: list[Path]) -> Path | None:
    """Resolve asset path across relative, absolute, or cross-OS separators."""
    normalized = raw_path.replace("\\", "/")
    p = Path(normalized)
    if p.exists():
        return p
    for fdir in fallback_dirs:
        candidate = fdir / p.name
        if candidate.exists():
            return candidate
    return None


def normalized_path_key(raw_path: str) -> str:
    """Return a case-insensitive absolute key so path aliases deduplicate reliably."""
    normalized = raw_path.replace("\\", "/")
    try:
        return str(Path(normalized).resolve()).replace("\\", "/").casefold()
    except OSError:
        return str(Path(normalized)).replace("\\", "/").casefold()


def collect_output_paths(outputs: dict[str, Any], list_key: str, suffixes: tuple[str, ...]) -> list[str]:
    """Dynamically collect paths from outputs[list_key] plus any matching string values, deduplicated."""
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
        if k == list_key:
            continue
        if isinstance(v, str):
            _add(v)
        elif isinstance(v, list):
            for item in v:
                _add(item)

    return collected


def encode_image_b64(img_path: Path) -> str:
    data = img_path.read_bytes()
    return base64.b64encode(data).decode("ascii")


def build_table_block(csv_path: Path, tbl_id: str, max_rows: int) -> str:
    """Render an interactive searchable/filterable HTML table block from a CSV file."""
    try:
        df = pd.read_csv(csv_path)
    except Exception as exc:
        return f"<div class='warn-box'>Could not preview table <code>{html.escape(csv_path.name)}</code>: {html.escape(str(exc))}</div>"

    total_rows = len(df)
    raw_preview = df.head(max_rows)
    preview_df = raw_preview.astype(object).where(pd.notna(raw_preview), "")
    cols = [str(c) for c in preview_df.columns.tolist()]
    rows = [[str(cell) for cell in row] for row in preview_df.values.tolist()]

    payload = json.dumps(
        {
            "name": csv_path.name,
            "total_rows": total_rows,
            "preview_rows": len(rows),
            "columns": cols,
            "rows": rows,
        },
        ensure_ascii=False,
    ).replace("</", "<\\/")

    col_options = "".join(
        f'<option value="{idx}">{html.escape(col)}</option>' for idx, col in enumerate(cols)
    )

    return f"""
    <div class="table-section" id="{tbl_id}_wrap">
      <h3>Dataset Explorer: {html.escape(csv_path.name)}
        <span class="sub">(Previewing up to {len(rows):,} of {total_rows:,} total rows)</span>
      </h3>
      <div class="controls">
        <label>Rows:
          <select id="{tbl_id}_limit" onchange="renderTable('{tbl_id}')">
            <option value="10" selected>10</option>
            <option value="25">25</option>
            <option value="50">50</option>
            <option value="100">100</option>
            <option value="200">200</option>
          </select>
        </label>
        <label>Search in:
          <select id="{tbl_id}_search_col" onchange="renderTable('{tbl_id}')">
            <option value="all" selected>All Columns</option>{col_options}
          </select>
        </label>
        <input type="text" id="{tbl_id}_search" placeholder="Type gene, UniProt ID, epitope, status..." oninput="renderTable('{tbl_id}')" />
        <button type="button" class="dl-btn" onclick="downloadTableCsv('{tbl_id}')">Download CSV</button>
        <span class="match-count" id="{tbl_id}_status"></span>
      </div>
      <div class="col-toggles" id="{tbl_id}_cols"></div>
      <div class="table-scroll"><table id="{tbl_id}_table"></table></div>
      <script>window.TABLE_DATA = window.TABLE_DATA || {{}}; window.TABLE_DATA["{tbl_id}"] = {payload};</script>
    </div>
    """


def _step_headline(step_raw: str, data: dict[str, Any]) -> str:
    """Return a concise deterministic attrition/result summary for the Overview table."""
    c = data.get("counts") or {}
    if step_raw.startswith("2.1a"):
        return f"{c.get('input_unique_proteins', '—')} targets → {c.get('ectodomains_extracted', '—')} ectodomains"
    if step_raw.startswith("2.1b"):
        t2_hi = c.get("high_mucosal_risk_caution_count", 0)
        t2_ca = c.get("caution_mucosal_offtarget_count", 0)
        return f"{c.get('input_ectodomains', '—')} ectodomains -> {c.get('safe_targets_passed', '—')} safe (Tier-2 mucosal: {t2_hi} high, {t2_ca} caution)"
    if step_raw.startswith("2.1c"):
        return f"{c.get('input_safe_ectodomains', '—')} safe -> {c.get('screened_antigens_passed', '—')} screened antigens"
    if step_raw.startswith("2.1d"):
        tb = data.get("tier_breakdown") or {}
        return (
            f"{c.get('curated_priority_exported', '—')}/{c.get('input_screened_antigens', '—')} curated "
            f"(T1={tb.get('Tier_1_High_Confidence', 0)}, T2={tb.get('Tier_2_Moderate_Emerging', 0)}, T3={tb.get('Tier_3_Limited_Evidence', 0)})"
        )
    if step_raw.startswith("2.2a"):
        return f"{c.get('total_raw_hits', 0):,} hits -> {c.get('total_unique_epitopes', 0):,} unique epitopes"
    if step_raw.startswith("2.2b"):
        return f"{c.get('input_unique_epitopes', 0):,} unique -> {c.get('final_passed_total', 0):,} passed (NEAR_SELF_CAUTION={c.get('near_self_caution_count', 0)})"
    if step_raw.startswith("2.2c"):
        return (
            f"{c.get('total_selected_epitopes', '—')} shortlisted "
            f"({c.get('selected_mhc_i', '—')} CTL / {c.get('selected_mhc_ii', '—')} HTL / {c.get('selected_bcell', '—')} B)"
        )
    if step_raw.startswith("2.2d"):
        wc = data.get("world_coverage") or {}
        return (
            f"World combined {wc.get('combined_coverage_pct', '—')}% "
            f"(CI {wc.get('class_i_coverage_pct', '—')}% / CII {wc.get('class_ii_coverage_pct', '—')}%)"
        )
    if step_raw.startswith("2.3"):
        return f"{c.get('constructs_assembled', '—')} MESV constructs ({c.get('min_construct_length_aa', '—')}-{c.get('max_construct_length_aa', '—')} aa)"
    if step_raw.startswith("2.4"):
        top = data.get("top_ranked_construct") or {}
        return (
            f"{c.get('exported_for_step2_5', '—')}/{c.get('total_constructs_evaluated', '—')} eligible | "
            f"Winner {top.get('construct_id', '—')} ({top.get('overall_status', '—')}, unpCys={top.get('estimated_unpaired_cys', '—')}, jHits={top.get('junction_total_hits', '—')})"
        )
    if step_raw.startswith("2.5"):
        rs = data.get("ramachandran_stats") or {}
        return f"fold_status={data.get('fold_status', '—')} | dock={data.get('docking_permitted', '—')} | Fav {rs.get('most_favoured_pct', '—')}%"
    if step_raw.startswith("2.6b"):
        ns = data.get("nma_stats") or {}
        return f"[{data.get('nma_mode', 'complex')}] λ₁={ns.get('lowest_eigenvalue', '—')} | Rec B-factor r={ns.get('receptor_bfactor_pearson_r', '—')}"
    if step_raw.startswith("2.6"):
        ds = data.get("docking_stats") or {}
        return f"{ds.get('interface_residue_pairs', '—')} pairs | BSA {ds.get('bsa_angstrom2', '—')} Å² | ΔG {ds.get('delta_g_kcal_mol', '—')} kcal/mol"
    if step_raw.startswith("2.7"):
        cs = data.get("codon_stats") or {}
        return f"[{data.get('cai_mode', cs.get('cai_mode', '—'))}] {cs.get('optimized_length_bp', '—')} bp | CAI {cs.get('optimized_cai', '—')} | rare={data.get('rare_codon_fraction', cs.get('rare_codon_fraction', '—'))}"
    if step_raw.startswith("2.8"):
        cls = data.get("cloning_stats") or {}
        nc = data.get("ncoi_residue2_check") or {}
        return f"{cls.get('vector_name', '—')} {cls.get('recombinant_plasmid_bp', '—'):,} bp (NcoI_res2_ok={nc.get('ncoi_compatible_residue2', '—')})"
    if step_raw.startswith("2.9"):
        im = data.get("immune_metrics") or {}
        return f"Th1/Th2 {im.get('th1_th2_ratio', '—')} | IgM peak {(im.get('IgM') or {}).get('peak', '—')} | IgG1 peak {(im.get('IgG1') or {}).get('peak', '—')}"
    return str(data.get("step_name", ""))


def build_citations_box(lit: dict[str, Any]) -> str:
    """Render Verified Literature Citations box matching Dashboard 01."""
    if not isinstance(lit, dict) or not lit:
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


def build_step2_5_3d_viewer_block(run_dir: Path, data: dict[str, Any], tab_idx: int) -> str:
    """Build interactive PyMOL-style 3Dmol.js viewer for Step 2.5 vaccine 3D structure."""
    outputs = data.get("outputs") or {}
    pdb_raw = str(outputs.get("final_vaccine_pdb") or "structures/step2_5_final_vaccine.pdb")
    pdb_path = resolve_asset_path(pdb_raw, [run_dir / "structures", run_dir])
    if not pdb_path or not pdb_path.exists():
        return ""

    pdb_text = pdb_path.read_text(encoding="utf-8", errors="replace")
    cid = str(data.get("construct_id") or "MESV_Construct")
    domain_colors = {
        "Adjuvant": "#0284c7",
        "PADRE": "#7c3aed",
        "MHC-I": "#059669",
        "MHC-II": "#d97706",
        "Linear-B-cell": "#db2777",
        "Linker": "#64748b",
    }
    domains: list[dict[str, Any]] = []
    comp_csv = run_dir / "tables" / "step2_3_construct_components.csv"
    if comp_csv.exists():
        try:
            cdf = pd.read_csv(comp_csv)
            sub = cdf[cdf["construct_id"].astype(str).str.lower() == cid.lower()]
            for _, row in sub.iterrows():
                ctype = str(row.get("component_type", "")).strip()
                domains.append(
                    {
                        "type": ctype,
                        "start": int(row["start_pos"]),
                        "end": int(row["end_pos"]),
                        "color": domain_colors.get(ctype, "#475569"),
                    }
                )
        except Exception:
            domains = []

    cfg_json = json.dumps(
        {
            "type": "vaccine_2_5",
            "containerId": f"mol3d_stage_{tab_idx}",
            "cid": cid,
            "pdb": pdb_text,
            "domains": domains,
        },
        ensure_ascii=False,
    ).replace("</", "<\\/")

    return f"""
    <div class="mol3d-card" id="mol3d_card_{tab_idx}">
      <h3>Interactive 3D Vaccine Structure Explorer ({html.escape(cid)} — PyMOL-Style WebGL)</h3>
      <div class="mol3d-toolbar">
        <button type="button" class="mol3d-btn active" onclick="mol3dAction({tab_idx}, 'color_plddt', this)">Color by pLDDT Confidence</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'color_domain', this)">Color by Domain</button>
        <span class="mol3d-sep">|</span>
        <button type="button" class="mol3d-btn active" onclick="mol3dAction({tab_idx}, 'rep_cartoon', this)">Cartoon</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'rep_surface', this)">Cartoon + Surface</button>
        <span class="mol3d-sep">|</span>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'reset', this)">Reset</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'spin', this)">Spin</button>
        <button type="button" class="mol3d-btn primary" onclick="mol3dSnapshot({tab_idx}, 'step2_5_{html.escape(cid)}_3d.png')">Download PNG Snapshot</button>
      </div>
      <div class="mol3d-legend">
        <span><strong>pLDDT:</strong> <i style="background:#0053D6"></i>&gt;90 Very High &nbsp;<i style="background:#65CBF3"></i>70–90 Confident &nbsp;<i style="background:#FFDB13"></i>50–70 Low &nbsp;<i style="background:#FF7D45"></i>&lt;50 Very Low</span>
        <span><strong>Domains:</strong> <i style="background:#0284c7"></i>Adjuvant &nbsp;<i style="background:#7c3aed"></i>PADRE &nbsp;<i style="background:#059669"></i>MHC-I &nbsp;<i style="background:#d97706"></i>MHC-II &nbsp;<i style="background:#db2777"></i>B-cell &nbsp;<i style="background:#64748b"></i>Linkers</span>
      </div>
      <div class="mol3d-stage" id="mol3d_stage_{tab_idx}">Loading interactive 3D viewer...</div>
      <script>window.MOL3D_CONFIGS = window.MOL3D_CONFIGS || {{}}; window.MOL3D_CONFIGS[{tab_idx}] = {cfg_json};</script>
    </div>
    """


def build_step2_6_3d_viewer_block(run_dir: Path, data: dict[str, Any], tab_idx: int) -> str:
    """Build interactive PyMOL-style 3Dmol.js docked-complex & interface viewer for Step 2.6."""
    outputs = data.get("outputs") or {}
    pdb_raw = str(outputs.get("docked_complex_pdb") or "structures/step2_6_docked_complex.pdb")
    pdb_path = resolve_asset_path(pdb_raw, [run_dir / "structures", run_dir])
    if not pdb_path or not pdb_path.exists():
        return ""

    pdb_text = pdb_path.read_text(encoding="utf-8", errors="replace")
    ds = data.get("docking_stats") or {}
    rec_chains = [c.strip() for c in str(ds.get("receptor_chains", "A,C")).split(",") if c.strip()]
    vac_chains = [c.strip() for c in str(ds.get("vaccine_chains", "B")).split(",") if c.strip()]

    iface_csv = resolve_asset_path(
        str(outputs.get("interface_interactions_csv") or "tables/step2_6_interface_interactions.csv"),
        [run_dir / "tables", run_dir],
    )
    hbonds: list[dict[str, Any]] = []
    iface_res: list[dict[str, Any]] = []
    seen_res: set[tuple[str, int]] = set()
    if iface_csv and iface_csv.exists():
        try:
            idf = pd.read_csv(iface_csv)
            for _, row in idf.iterrows():
                rc = str(row["receptor_chain"]).strip()
                rr = int(row["receptor_resnum"])
                vc = str(row["vaccine_chain"]).strip()
                vr = int(row["vaccine_resnum"])
                itype = str(row["interaction_type"]).strip()
                if (rc, rr) not in seen_res:
                    seen_res.add((rc, rr))
                    iface_res.append({"chain": rc, "resi": rr, "label": f"{rc}:{row['receptor_residue']}"})
                if (vc, vr) not in seen_res:
                    seen_res.add((vc, vr))
                    iface_res.append({"chain": vc, "resi": vr, "label": f"{vc}:{row['vaccine_residue']}"})
                if itype in {"Hydrogen Bond", "Salt Bridge"}:
                    hbonds.append(
                        {
                            "rc": rc,
                            "rr": rr,
                            "ra": str(row["receptor_atom"]).strip(),
                            "r_lbl": f"{rc}:{row['receptor_residue']}",
                            "vc": vc,
                            "vr": vr,
                            "va": str(row["vaccine_atom"]).strip(),
                            "v_lbl": f"{vc}:{row['vaccine_residue']}",
                            "dist": round(float(row["distance_angstrom"]), 2),
                            "type": itype,
                        }
                    )
        except Exception:
            pass

    cid = str(data.get("construct_id") or "MESV_Construct")
    rec_lbl = str(data.get("receptor") or "TLR4/MD-2")
    cfg_json = json.dumps(
        {
            "type": "docking_2_6",
            "containerId": f"mol3d_stage_{tab_idx}",
            "pdb": pdb_text,
            "recChains": rec_chains,
            "vacChains": vac_chains,
            "ifaceRes": iface_res,
            "hbonds": hbonds,
        },
        ensure_ascii=False,
    ).replace("</", "<\\/")

    return f"""
    <div class="mol3d-card" id="mol3d_card_{tab_idx}">
      <h3>Interactive PyMOL-Style 3D Docked Complex &amp; Interface Viewer ({html.escape(rec_lbl)} + {html.escape(cid)})</h3>
      <div class="mol3d-toolbar">
        <button type="button" class="mol3d-btn active" onclick="mol3dAction({tab_idx}, 'global', this)">Global View</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'zoom_iface', this)">Zoom Interface</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'reset', this)">Reset</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'spin', this)">Spin</button>
        <span class="mol3d-sep">|</span>
        <button type="button" class="mol3d-btn active" onclick="mol3dAction({tab_idx}, 'rep_cartoon', this)">Cartoon</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'rep_surface', this)">Cartoon + Surface</button>
        <button type="button" class="mol3d-btn" onclick="mol3dAction({tab_idx}, 'rep_sticks', this)">Sticks Only</button>
        <span class="mol3d-sep">|</span>
        <label class="mol3d-chk"><input type="checkbox" checked onchange="mol3dChainToggle({tab_idx}, 'A', this.checked)"/> TLR4 A</label>
        <label class="mol3d-chk"><input type="checkbox" checked onchange="mol3dChainToggle({tab_idx}, 'C', this.checked)"/> MD-2 C</label>
        <label class="mol3d-chk"><input type="checkbox" checked onchange="mol3dChainToggle({tab_idx}, 'B', this.checked)"/> Vaccine B</label>
        <span class="mol3d-sep">|</span>
        <button type="button" class="mol3d-btn active" onclick="mol3dAction({tab_idx}, 'toggle_hbonds', this)">Toggle H-Bonds &amp; Labels</button>
        <button type="button" class="mol3d-btn primary" onclick="mol3dSnapshot({tab_idx}, 'step2_6_interactive_3d.png')">Download PNG Snapshot</button>
      </div>
      <div class="mol3d-legend">
        <span><i style="background:#2563EB"></i>Chain A: TLR4 &nbsp;<i style="background:#0D9488"></i>Chain C: MD-2 &nbsp;<i style="background:#9333EA"></i>Chain B: {html.escape(cid)} &nbsp;<i style="background:#F59E0B"></i>H-Bonds ({sum(1 for h in hbonds if h['type']=='Hydrogen Bond')}) &nbsp;<i style="background:#DC2626"></i>Salt Bridges ({sum(1 for h in hbonds if h['type']=='Salt Bridge')})</span>
      </div>
      <div class="mol3d-stage" id="mol3d_stage_{tab_idx}">Loading interactive 3D docked complex...</div>
      <script>window.MOL3D_CONFIGS = window.MOL3D_CONFIGS || {{}}; window.MOL3D_CONFIGS[{tab_idx}] = {cfg_json};</script>
    </div>
    """


def build_step_highlights_box(step_raw: str, data: dict[str, Any], run_dir: Path) -> str:
    """Render structured Batch 2B/2C highlights (safety flags, 2.1d dossier, fold/license, CAI, NcoI, tolerance)."""
    items: list[str] = []
    c = data.get("counts") or {}

    if step_raw.startswith("2.1b"):
        t2_hi = c.get("high_mucosal_risk_caution_count", 0)
        t2_ca = c.get("caution_mucosal_offtarget_count", 0)
        items.append(f"<li><strong>Tier-2 Mucosal/Endocrine Safety Flags:</strong> High risk = <code>{t2_hi}</code>, Caution off-target = <code>{t2_ca}</code></li>")
    elif step_raw.startswith("2.1d"):
        dossier_p = run_dir / "tables" / "step2_1d_target_selection_dossier.csv"
        if not dossier_p.exists():
            dossier_p = run_dir / "tables" / "step2_1d_target_dossier.csv"
        if not dossier_p.exists():
            dossier_p = run_dir / "tables" / "step2_1d_curated_targets.csv"
        if dossier_p.exists():
            with dossier_p.open("r", newline="", encoding="utf-8-sig") as fh:
                d_rows = list(csv.DictReader(fh))
            rec = [r for r in d_rows if str(r.get("dossier_decision") or r.get("curation_decision") or r.get("status") or "").upper() in {"EXPORT_PRIORITY", "PASS", "RECOMMENDED", "INCLUDE"}]
            excl = [r for r in d_rows if r not in rec]
            rec_lbls = ", ".join(f"{r.get('gene') or r.get('parent_gene')} (PMIDs: {r.get('top_pmids') or r.get('verified_pmids') or r.get('pmids') or '-'})" for r in rec[:12]) or "None"
            excl_lbls = ", ".join(f"{r.get('gene') or r.get('parent_gene')} [{r.get('dossier_rationale') or r.get('curation_reason') or r.get('exclusion_reason') or '-'}]" for r in excl[:12]) or "None"
            items.append(f"<li><strong>Recommended Targets ({len(rec)}):</strong> {html.escape(rec_lbls)}</li>")
            items.append(f"<li><strong>Excluded / Cautioned Targets ({len(excl)}):</strong> {html.escape(excl_lbls)}</li>")
    elif step_raw.startswith("2.2b"):
        items.append(f"<li><strong>NEAR_SELF_CAUTION Count:</strong> <code>{c.get('near_self_caution_count', 0)}</code></li>")
    elif step_raw.startswith("2.2c"):
        m22d = run_dir / "metrics" / "step2_2d_metrics.json"
        if m22d.exists():
            try:
                wc = json.loads(m22d.read_text(encoding="utf-8")).get("world_coverage") or {}
                items.append(
                    f"<li><strong>Estimated World HLA Coverage:</strong> Combined = <code>{wc.get('combined_coverage_pct', '-')}%</code> "
                    f"(Class I = <code>{wc.get('class_i_coverage_pct', '-')}%</code>, Class II = <code>{wc.get('class_ii_coverage_pct', '-')}%</code>)</li>"
                )
            except Exception:
                pass
    elif step_raw.startswith("2.4"):
        top = data.get("top_ranked_construct") or {}
        items.append(
            f"<li><strong>Top Construct Cys &amp; Junction Status:</strong> <code>total_cys={top.get('total_cys_count', '-')}</code>, "
            f"<code>estimated_unpaired_cys={top.get('estimated_unpaired_cys', '-')}</code> (<code>{top.get('cys_aggregation_flag', '-')}</code>), "
            f"<code>junction_total_hits={top.get('junction_total_hits', '-')}</code>, <code>overall_status={top.get('overall_status', '-')}</code></li>"
        )
    elif step_raw.startswith("2.5"):
        items.append(
            f"<li><strong>4-Tier Fold &amp; License Gate:</strong> <code>fold_status={data.get('fold_status', '-')}</code>, "
            f"<code>structure_source={data.get('structure_source', '-')}</code>, "
            f"<code>docking_permitted={data.get('docking_permitted', '-')}</code></li>"
        )
    elif step_raw.startswith("2.7"):
        cs = data.get("codon_stats") or {}
        items.append(
            f"<li><strong>Harmonized Codon Metrics:</strong> <code>cai_mode={data.get('cai_mode', cs.get('cai_mode', '-'))}</code>, "
            f"<code>CAI={data.get('cai', cs.get('optimized_cai', '-'))}</code>, "
            f"<code>rare_codon_fraction={data.get('rare_codon_fraction', cs.get('rare_codon_fraction', '-'))}</code></li>"
        )
    elif step_raw.startswith("2.8"):
        nc = data.get("ncoi_residue2_check") or {}
        items.append(
            f"<li><strong>NcoI Residue-2 Check:</strong> residue-2 = <code>{nc.get('residue2_aa', '-')}</code>, "
            f"<code>ncoi_compatible_residue2={nc.get('ncoi_compatible_residue2', '-')}</code>"
            + (f" (Alternatives: <code>{', '.join(nc.get('recommended_alternatives') or [])}</code>)" if nc.get("recommended_alternatives") else "")
            + "</li>"
        )
    elif step_raw.startswith("2.9"):
        cav = data.get("central_tolerance_caveat")
        if cav:
            items.append(f"<li><strong>Central-Tolerance Caveat:</strong> {html.escape(str(cav))}</li>")

    if not items:
        return ""
    return f'<div class="summary-box"><strong>Stage 2 Verification Highlights:</strong><ul>{"".join(items)}</ul></div>'


def build_executive_overview_panel(step_records: list[dict[str, Any]], run_state_banner: str = "") -> str:
    """Build Tab 0 Executive Overview with Master KPI Cards, Attrition Funnel, and Warnings Rollup."""
    by_prefix: dict[str, dict[str, Any]] = {}
    for rec in step_records:
        key = rec["step_raw"].split("_", 1)[0]
        by_prefix[key] = rec["data"]

    def _g(step_key: str, *path: str, default: Any = "—") -> Any:
        cur: Any = by_prefix.get(step_key, {})
        for p in path:
            if not isinstance(cur, dict) or p not in cur:
                return default
            cur = cur[p]
        return cur if cur is not None else default

    kpi_specs = [
        ("Input Targets (2.1a)", f"{_g('2.1a', 'counts', 'input_unique_proteins')}", "Unique Stage 1 proteins"),
        ("Verified Ectodomains (2.1a)", f"{_g('2.1a', 'counts', 'ectodomains_extracted')}", "Extracellular topology passed"),
        ("Safe Targets (2.1b)", f"{_g('2.1b', 'counts', 'safe_targets_passed')}", "Vital-tissue safety passed"),
        ("Screened Antigens (2.1c)", f"{_g('2.1c', 'counts', 'screened_antigens_passed')}", "Antigen / non-allergen / non-toxin"),
        ("Unique Epitopes (2.2a)", f"{_g('2.2a', 'counts', 'total_unique_epitopes'):,}" if isinstance(_g('2.2a', 'counts', 'total_unique_epitopes'), int) else "—", "MHC-I, MHC-II & B-cell"),
        ("Screened Epitopes (2.2b)", f"{_g('2.2b', 'counts', 'final_passed_total'):,}" if isinstance(_g('2.2b', 'counts', 'final_passed_total'), int) else "—", "4-gate safety/antigenicity pass"),
        ("Shortlisted Panel (2.2c)", f"{_g('2.2c', 'counts', 'total_selected_epitopes')}", f"{_g('2.2c', 'counts', 'selected_mhc_i')} CTL / {_g('2.2c', 'counts', 'selected_mhc_ii')} HTL / {_g('2.2c', 'counts', 'selected_bcell')} B"),
        ("World Coverage (2.2d)", f"{_g('2.2d', 'world_coverage', 'combined_coverage_pct')}%", f"CI {_g('2.2d', 'world_coverage', 'class_i_coverage_pct')}% | CII {_g('2.2d', 'world_coverage', 'class_ii_coverage_pct')}%"),
        ("Winning Construct (2.4)", f"{_g('2.4', 'top_ranked_construct', 'construct_id')}", f"{_g('2.4', 'top_ranked_construct', 'solubility_class')} ({_g('2.4', 'top_ranked_construct', 'solubility_score')})"),
        ("Ramachandran Favoured (2.5)", f"{_g('2.5', 'ramachandran_stats', 'most_favoured_pct')}%", f"Fav+Allow {_g('2.5', 'ramachandran_stats', 'favoured_plus_allowed_pct')}% | Clashes {_g('2.5', 'ramachandran_stats', 'ca_steric_clashes')}"),
        ("Docking / BSA / ΔG (2.6)", f"{_g('2.6', 'docking_stats', 'interface_residue_pairs')} pairs", f"BSA {_g('2.6', 'docking_stats', 'bsa_angstrom2')} Å² | ΔG {_g('2.6', 'docking_stats', 'delta_g_kcal_mol')} kcal/mol"),
        ("NMA λ₁ & Rec r (2.6b)", f"λ₁ = {_g('2.6b', 'nma_stats', 'lowest_eigenvalue')}", f"Rec B-factor r = {_g('2.6b', 'nma_stats', 'receptor_bfactor_pearson_r')}"),
        ("Codon CAI & GC% (2.7)", f"CAI {_g('2.7', 'codon_stats', 'optimized_cai')}", f"GC {_g('2.7', 'codon_stats', 'optimized_gc_pct')}% ({_g('2.7', 'codon_stats', 'optimized_length_bp')} bp)"),
        ("Recombinant Plasmid (2.8)", f"{_g('2.8', 'cloning_stats', 'recombinant_plasmid_bp'):,} bp" if isinstance(_g('2.8', 'cloning_stats', 'recombinant_plasmid_bp'), int) else "—", f"{_g('2.8', 'cloning_stats', 'vector_name')} | {_g('2.8', 'parameters', 'enzyme_5p')}/{_g('2.8', 'parameters', 'enzyme_3p')}"),
        ("C-ImmSim Th1/Th2 & Ig (2.9)", f"Th1/Th2 = {_g('2.9', 'immune_metrics', 'th1_th2_ratio')}", f"IgM {_g('2.9', 'immune_metrics', 'IgM', 'peak')} | IgG1 {_g('2.9', 'immune_metrics', 'IgG1', 'peak')}"),
    ]

    all_s2_pmids: set[str] = set()
    for rec in step_records:
        lit = rec["data"].get("literature_citations") or {}
        for p in lit.get("unique_pmids") or []:
            if str(p).strip():
                all_s2_pmids.add(str(p).strip())

    if "2.1d" in by_prefix:
        tb = _g("2.1d", "tier_breakdown", default={})
        kpi_specs.insert(
            4,
            (
                "Curated Priority Targets (2.1d)",
                f"{_g('2.1d', 'counts', 'curated_priority_exported')} / {_g('2.1d', 'counts', 'input_screened_antigens')}",
                f"T1 {tb.get('Tier_1_High_Confidence', 0)} | T2 {tb.get('Tier_2_Moderate_Emerging', 0)} | T3 {tb.get('Tier_3_Limited_Evidence', 0)}",
            ),
        )
    if all_s2_pmids:
        kpi_specs.append(
            (
                "Verified Literature Grounding",
                f"{len(all_s2_pmids)} Unique PMIDs",
                "NCBI E-utilities & Europe PMC",
            )
        )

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

    for rec in step_records:
        tab_idx = rec["tab_idx"]
        title = rec["title"]
        badge_cls = rec["badge_cls"]
        badge_text = rec["badge_text"]
        warns = rec["warnings"]
        headline = _step_headline(rec["step_raw"], rec["data"])
        warn_cnt = len(warns)
        pmid_cnt = len((rec["data"].get("literature_citations") or {}).get("unique_pmids") or [])
        total_warnings += warn_cnt
        funnel_rows.append(
            f"""<tr>
              <td><strong>{html.escape(title)}</strong></td>
              <td>{html.escape(headline)}</td>
              <td><span class="badge {badge_cls}">{html.escape(badge_text)}</span></td>
              <td>{warn_cnt}</td>
              <td>{pmid_cnt}</td>
              <td><button type="button" class="jump-btn" onclick="openTab({tab_idx})">Inspect &rarr;</button></td>
            </tr>"""
        )
        for w in warns:
            warn_items.append(
                f'<li><button type="button" class="jump-link" onclick="openTab({tab_idx})">{html.escape(title)}</button>: '
                f'{html.escape(str(w))}</li>'
            )

    if warn_items:
        rollup_html = (
            f'<div class="warn-box"><strong>Global QC &amp; Warnings Rollup ({total_warnings} warnings across '
            f'{sum(1 for r in step_records if r["warnings"])} steps):</strong><ul>{"".join(warn_items)}</ul></div>'
        )
    else:
        rollup_html = '<div class="summary-box"><strong>Global QC &amp; Warnings Rollup:</strong> Zero warnings triggered across all Stage 2 steps.</div>'

    return f"""
    <section class="tab-panel active" id="panel_0">
      <h2>Executive Overview &amp; End-to-End Attrition Funnel <span class="badge info">{len(step_records)} Steps Compiled</span></h2>
      {run_state_banner}
      <h3>Master Stage 2 KPI Summary</h3>
      <div class="kpi-grid">{kpi_cards_html}</div>
      <h3>End-to-End Attrition Funnel</h3>
      <div class="md-table-wrap">
        <table class="md-table">
          <thead>
            <tr>
              <th>Stage 2 Step</th>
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


def build_stage2_dashboard(run_dir: Path, max_preview_rows: int = 200) -> Path:
    metrics_dir = run_dir / "metrics"
    figures_dir = run_dir / "figures"
    tables_dir = run_dir / "tables"
    seqs_dir = run_dir / "sequences"
    reports_dir = run_dir / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)

    metric_files = sorted(metrics_dir.glob("step2_*_metrics.json"), key=natural_sort_key)
    if not metric_files:
        raise ValueError(
            f"No Stage 2 metrics files (step2_*_metrics.json) found in '{metrics_dir}'. "
            f"Run at least one Stage 2 step (e.g., Step 2.1a) before building the Stage 2 dashboard."
        )

    captions: dict[str, str] = {}
    cap_file = figures_dir / "captions.json"
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    header_badges: list[str] = []
    tab_buttons: list[str] = ['<button class="tab-btn active" onclick="openTab(0)">Overview</button>']
    tab_panels: list[str] = []
    step_records: list[dict[str, Any]] = []
    total_figures = 0
    total_tables = 0

    rs_statuses = run_state_step_statuses(run_dir)
    for idx, mf in enumerate(metric_files, start=1):
        try:
            data = json.loads(mf.read_text(encoding="utf-8"))
        except Exception as exc:
            raise ValueError(f"Required metrics file is corrupt: {mf} ({exc})") from exc
        if not isinstance(data, dict):
            raise ValueError(f"Required metrics file is corrupt (not a JSON object): {mf}")
        step_raw = str(data.get("step", mf.stem.replace("_metrics", "")))
        title = format_step_title(step_raw)
        qc = str(data.get("qc_status") or data.get("status") or "UNKNOWN").upper()
        warnings_list = data.get("warnings") or []
        badge_cls, badge_text = resolve_badge(qc, warnings_list)
        # B-16: run_state STALE/FAILED/AWAITING overrides a stale PASS badge.
        step_key = mf.name.replace("_metrics.json", "")
        rs_status = rs_statuses.get(step_key, "")
        if rs_status in ("STALE", "FAILED", "AWAITING_USER_GATE"):
            badge_cls, badge_text = resolve_badge(rs_status, warnings_list)

        step_records.append(
            {
                "tab_idx": idx,
                "step_raw": step_raw,
                "title": title,
                "qc": qc,
                "step_key": step_key,
                "metrics_path": str(mf),
                "run_state_status": rs_status,
                "badge_cls": badge_cls,
                "badge_text": badge_text,
                "warnings": warnings_list,
                "data": data,
            }
        )

        header_badges.append(
            f'<button type="button" class="badge {badge_cls} badge-btn" onclick="openTab({idx})">'
            f'{html.escape(title)}: {html.escape(badge_text)}</button>'
        )
        tab_buttons.append(
            f'<button class="tab-btn" onclick="openTab({idx})">{html.escape(title)}</button>'
        )

        # Agent-written or auto-generated summary
        summary_file = metrics_dir / mf.name.replace("_metrics.json", "_summary.md")
        if summary_file.exists():
            summary_html = f'<div class="summary-box">{md_to_html(summary_file.read_text(encoding="utf-8"))}</div>'
        else:
            summary_html = (
                f'<div class="summary-box muted">Authentic summary not yet written '
                f'(expected <code>metrics/{html.escape(summary_file.name)}</code>).</div>'
            )

        # Warnings box
        warn_html = ""
        if warnings_list:
            li_items = "".join(f"<li>{html.escape(str(w))}</li>" for w in warnings_list)
            warn_html = f'<div class="warn-box"><strong>Warnings ({len(warnings_list)}):</strong><ul>{li_items}</ul></div>'

        citations_html = build_citations_box(data.get("literature_citations") or {})

        # Metrics grid
        flat = flatten_metrics(data)
        metric_cards = "".join(
            f'<div class="metric-card"><div class="m-key">{html.escape(k)}</div>'
            f'<div class="m-val">{html.escape(v)}</div></div>'
            for k, v in flat
        )

        # Sequence / structural / auxiliary artifacts callout
        outputs = data.get("outputs") or {}
        primary_artifact_exts = (".fasta", ".fa", ".pdb", ".gb", ".svg", ".tsv", ".pdf", ".ipynb", ".pml")
        extra_artifact_exts = (".csv",) if step_raw.startswith("2.2d") else ()
        fasta_links = []
        seen_artifacts: set[str] = set()
        for out_k, out_v in outputs.items():
            values = [out_v] if isinstance(out_v, str) else out_v if isinstance(out_v, list) else []
            for out_path in values:
                if not isinstance(out_path, str):
                    continue
                low_p = out_path.lower()
                if not (low_p.endswith(primary_artifact_exts) or low_p.endswith(extra_artifact_exts)):
                    continue
                norm_key = normalized_path_key(out_path)
                if norm_key in seen_artifacts:
                    continue
                seen_artifacts.add(norm_key)
                resolved = resolve_asset_path(out_path, [figures_dir, seqs_dir, tables_dir, run_dir])
                status_tag = "Verified on disk" if resolved else "Path recorded"
                fasta_links.append(
                    f"<li><strong>{html.escape(out_k.replace('_', ' ').title())}:</strong> "
                    f"<code>{html.escape(out_path)}</code> <span class='sub'>({status_tag})</span></li>"
                )
        if not fasta_links:
            for out_k, out_v in outputs.items():
                values = [out_v] if isinstance(out_v, str) else out_v if isinstance(out_v, list) else []
                for out_path in values:
                    if not isinstance(out_path, str) or not out_path.lower().endswith(".csv"):
                        continue
                    norm_key = normalized_path_key(out_path)
                    if norm_key in seen_artifacts:
                        continue
                    seen_artifacts.add(norm_key)
                    resolved = resolve_asset_path(out_path, [tables_dir, run_dir])
                    status_tag = "Verified on disk" if resolved else "Path recorded"
                    fasta_links.append(
                        f"<li><strong>{html.escape(out_k.replace('_', ' ').title())}:</strong> "
                        f"<code>{html.escape(out_path)}</code> <span class='sub'>({status_tag})</span></li>"
                    )

        artifacts_html = ""
        if fasta_links:
            artifacts_html = (
                "<div class='artifact-box'><strong>Stage 2 Sequence / Structural / Data Artifacts:</strong>"
                f"<ul>{''.join(fasta_links)}</ul></div>"
            )

        # Figure grid (reads outputs["figure_captions"] first, then figures/captions.json)
        step_captions = outputs.get("figure_captions") if isinstance(outputs.get("figure_captions"), dict) else {}
        raster_extensions = (".png", ".jpg", ".jpeg", ".webp")
        fig_entries = collect_output_paths(outputs, "figures", raster_extensions)
        fig_cards: list[str] = []
        for f_raw in fig_entries:
            fpath = resolve_asset_path(str(f_raw), [figures_dir, run_dir])
            if not fpath or fpath.suffix.lower() not in raster_extensions:
                continue
            total_figures += 1
            b64 = encode_image_b64(fpath)
            mime_type = mimetypes.guess_type(fpath.name)[0] or "application/octet-stream"
            cap = step_captions.get(fpath.name) or captions.get(fpath.name) or f"Step {title} figure ({fpath.name})."
            fig_cards.append(
                f"""
                <div class="fig-card">
                  <img src="data:{html.escape(mime_type)};base64,{b64}" alt="{html.escape(fpath.name)}" title="Click to zoom" onclick="openLightbox(this)"/>
                  <div class="fig-cap"><strong>{html.escape(fpath.name)}</strong><br>{html.escape(cap)}</div>
                </div>
                """
            )
        figs_html = (
            f'<h3>Publication-Ready Figures (300 DPI — click any figure to zoom)</h3><div class="fig-grid">{"".join(fig_cards)}</div>'
            if fig_cards
            else ""
        )

        # Interactive 3D molecular viewer (Step 2.5 or Step 2.6)
        mol3d_html = ""
        if step_raw.startswith("2.5_"):
            mol3d_html = build_step2_5_3d_viewer_block(run_dir, data, idx)
        elif step_raw.startswith("2.6_"):
            mol3d_html = build_step2_6_3d_viewer_block(run_dir, data, idx)

        # Tables (supports both outputs["tables"] list and standalone .csv keys)
        table_entries = collect_output_paths(outputs, "tables", (".csv",))
        tbl_blocks: list[str] = []
        for t_idx, t_raw in enumerate(table_entries):
            tpath = resolve_asset_path(str(t_raw), [tables_dir, run_dir])
            if tpath and tpath.suffix.lower() == ".csv":
                total_tables += 1
                tbl_blocks.append(build_table_block(tpath, f"s2_tbl_{idx}_{t_idx}", max_preview_rows))

        highlights_html = build_step_highlights_box(step_raw, data, run_dir)
        panel = f"""
        <section class="tab-panel" id="panel_{idx}">
          <h2>{html.escape(title)} <span class="badge {badge_cls}">{html.escape(badge_text)}</span></h2>
          <h3>Authentic Scientific Summary</h3>
          {highlights_html}
          {summary_html}
          {warn_html}
          {citations_html}
          {artifacts_html}
          <h3>Deterministic Metrics (from metrics/{html.escape(mf.name)})</h3>
          <div class="metrics-grid">{metric_cards}</div>
          {mol3d_html}
          {figs_html}
          {"".join(tbl_blocks)}
        </section>
        """
        tab_panels.append(panel)

    # B-16: stale/failed/awaiting/corrupt-state banner (shared with Stage 1).
    # Compiling such steps still exits 0; only missing/corrupt required
    # metrics exit 2 (see main()).
    run_state_banner = report_integrity_banner(
        run_dir, ("step2_",),
        metric_files=[Path(r["metrics_path"]) for r in step_records],
        step_keys=[r["step_key"] for r in step_records],
        outputs_list=[
            [str(x) for x in ((r["data"].get("outputs") or {}).get("tables") or [])]
            for r in step_records
        ],
    )

    overview_panel = build_executive_overview_panel(step_records, run_state_banner=run_state_banner)
    tab_panels.insert(0, overview_panel)
    total_warnings = sum(len(r["warnings"]) for r in step_records)
    unique_s2_pmids: set[str] = set()
    for r in step_records:
        for p in (r["data"].get("literature_citations") or {}).get("unique_pmids") or []:
            if str(p).strip():
                unique_s2_pmids.add(str(p).strip())
    threedmol_script_tag = ensure_3dmol_script_tag()

    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    html_doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8"/>
<title>Stage 2 Immunoinformatics &amp; MESV Dashboard — {html.escape(run_dir.name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: #f8fafc; color: #0f172a; }}
  header {{ background: linear-gradient(135deg, #0f172a 0%, #134e4a 100%); color: #fff; padding: 22px 32px; }}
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
  .badge-btn {{ border: none; cursor: pointer; }}
  .badge-btn:hover {{ filter: brightness(0.95); }}
  .tabs {{ background: #e2e8f0; padding: 8px 32px 0; display: flex; gap: 6px; flex-wrap: wrap; }}
  .tab-btn {{ border: none; background: #cbd5e1; padding: 10px 14px; border-radius: 8px 8px 0 0; cursor: pointer; font-weight: 600; color: #334155; font-size: 13px; }}
  .tab-btn.active {{ background: #f8fafc; color: #0f766e; border-top: 3px solid #0f766e; }}
  main {{ padding: 24px 32px; max-width: 1440px; margin: auto; }}
  .tab-panel {{ display: none; }}
  .tab-panel.active {{ display: block; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(240px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .kpi-card {{ background: #fff; padding: 14px 16px; border-radius: 8px; border-top: 3px solid #0f766e; box-shadow: 0 1px 3px rgba(0,0,0,0.06); }}
  .kpi-label {{ font-size: 11px; color: #64748b; text-transform: uppercase; letter-spacing: 0.04em; font-weight: 600; }}
  .kpi-val {{ font-size: 19px; font-weight: 700; color: #0f172a; margin-top: 5px; }}
  .kpi-sub {{ font-size: 12px; color: #475569; margin-top: 4px; }}
  .jump-btn {{ border: 1px solid #0f766e; background: #f0fdfa; color: #0f766e; padding: 4px 10px; border-radius: 5px; cursor: pointer; font-size: 12px; font-weight: 600; }}
  .jump-btn:hover {{ background: #0f766e; color: #fff; }}
  .jump-link {{ border: none; background: none; color: #0f766e; font-weight: 700; cursor: pointer; padding: 0; text-decoration: underline; font-size: inherit; }}
  .dl-btn {{ border: 1px solid #0f766e; background: #0f766e; color: #fff; padding: 6px 12px; border-radius: 6px; font-size: 12.5px; font-weight: 600; cursor: pointer; }}
  .dl-btn:hover {{ background: #115e59; }}
  .summary-box {{ background: #fff; border-left: 4px solid #0f766e; padding: 16px 20px; border-radius: 6px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); line-height: 1.6; }}
  .summary-box.muted {{ color: #64748b; font-style: italic; }}
  .summary-box .md-h {{ margin: 14px 0 8px 0; color: #0f172a; font-size: 16px; }}
  .summary-box .md-h:first-child {{ margin-top: 0; }}
  .summary-box .md-p {{ margin: 6px 0; }}
  .summary-box .md-list {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .summary-box .md-list li {{ margin: 4px 0; }}
  .summary-box .md-list li.sub-li {{ margin-left: 20px; list-style-type: circle; }}
  .summary-box code, .artifact-box code, .citation-box code {{ background: #f1f5f9; padding: 1px 6px; border-radius: 4px; font-size: 12.5px; color: #0f172a; }}
  .pmid-pill {{ display: inline-block; background: #eff6ff; color: #1d4ed8; border: 1px solid #bfdbfe; padding: 1px 6px; border-radius: 4px; font-size: 12px; font-weight: 600; text-decoration: none; }}
  .pmid-pill:hover {{ background: #dbeafe; text-decoration: underline; }}
  .citation-box {{ background: #f8fafc; border-left: 4px solid #6366f1; padding: 12px 16px; margin-top: 14px; border-radius: 6px; font-size: 13.5px; box-shadow: 0 1px 2px rgba(0,0,0,0.04); }}
  .citation-box ul {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .citation-box li {{ margin: 4px 0; }}
  .md-table-wrap {{ overflow-x: auto; margin: 12px 0; border: 1px solid #e2e8f0; border-radius: 6px; }}
  .md-table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  .md-table th, .md-table td {{ padding: 7px 10px; border-bottom: 1px solid #e2e8f0; text-align: left; }}
  .md-table th {{ background: #f1f5f9; font-weight: 600; }}
  .warn-box {{ background: #fffbeb; border-left: 4px solid #d97706; padding: 12px 16px; margin-top: 14px; border-radius: 6px; font-size: 13.5px; }}
  .warn-box ul {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .artifact-box {{ background: #f0fdfa; border-left: 4px solid #14b8a6; padding: 12px 16px; margin-top: 14px; border-radius: 6px; font-size: 13.5px; }}
  .artifact-box ul {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .metrics-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(220px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .metric-card {{ background: #fff; padding: 12px 14px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); }}
  .m-key {{ font-size: 11px; color: #64748b; text-transform: uppercase; letter-spacing: 0.03em; }}
  .m-val {{ font-size: 15px; font-weight: 700; margin-top: 4px; word-break: break-word; }}
  .fig-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(440px, 1fr)); gap: 18px; margin-bottom: 24px; }}
  .fig-card {{ background: #fff; padding: 14px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.08); }}
  .fig-card img {{ width: 100%; height: auto; border-radius: 4px; cursor: zoom-in; }}
  .fig-cap {{ font-size: 13px; color: #334155; margin-top: 10px; line-height: 1.45; }}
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
  .mol3d-card {{ background: #fff; padding: 16px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.08); margin-bottom: 24px; border-top: 3px solid #2563eb; }}
  .mol3d-card h3 {{ margin-top: 0; }}
  .mol3d-toolbar {{ display: flex; flex-wrap: wrap; gap: 6px; align-items: center; margin-bottom: 10px; }}
  .mol3d-btn {{ border: 1px solid #cbd5e1; background: #f8fafc; color: #0f172a; padding: 5px 10px; border-radius: 5px; font-size: 12px; font-weight: 600; cursor: pointer; }}
  .mol3d-btn:hover {{ background: #e2e8f0; }}
  .mol3d-btn.active {{ background: #0f766e; color: #fff; border-color: #0f766e; }}
  .mol3d-btn.primary {{ background: #2563eb; color: #fff; border-color: #2563eb; }}
  .mol3d-btn.primary:hover {{ background: #1d4ed8; }}
  .mol3d-sep {{ color: #cbd5e1; margin: 0 2px; }}
  .mol3d-chk {{ font-size: 12px; font-weight: 600; color: #334155; display: inline-flex; align-items: center; gap: 4px; background: #f1f5f9; padding: 4px 8px; border-radius: 5px; cursor: pointer; }}
  .mol3d-legend {{ font-size: 12px; color: #475569; margin-bottom: 8px; display: flex; flex-wrap: wrap; gap: 14px; }}
  .mol3d-legend i {{ display: inline-block; width: 10px; height: 10px; border-radius: 2px; margin-right: 4px; vertical-align: middle; }}
  .mol3d-stage {{ width: 100%; height: 500px; position: relative; border: 1px solid #e2e8f0; border-radius: 6px; background: #fff; overflow: hidden; }}
  @media print {{
    body {{ background: #fff; }}
    .tabs, .controls, .col-toggles, .jump-btn, .dl-btn, .lightbox, .mol3d-toolbar {{ display: none !important; }}
    .tab-panel {{ display: block !important; page-break-before: always; }}
    .tab-panel:first-of-type {{ page-break-before: auto; }}
    .table-scroll {{ max-height: none !important; overflow: visible !important; }}
    .fig-card {{ break-inside: avoid; }}
  }}
</style>
</head>
<body>
<header>
  <h1>Stage 2: Immunoinformatics &amp; MESV Vaccine Design Dashboard</h1>
  <div class="meta">Run Directory: {html.escape(str(run_dir))} &nbsp;|&nbsp; Generated: {timestamp} &nbsp;|&nbsp; Steps: {len(step_records)} &nbsp;|&nbsp; Warnings: {total_warnings} &nbsp;|&nbsp; Verified PMIDs: {len(unique_s2_pmids)} &nbsp;|&nbsp; Source of Truth: Deterministic step2_*_metrics.json</div>
  <div>{"".join(header_badges)}</div>
</header>
<div class="tabs">{"".join(tab_buttons)}</div>
<main>
{"".join(tab_panels)}
</main>
<div class="lightbox" id="lightbox" onclick="if(event.target===this) closeLightbox()">
  <button type="button" class="lightbox-close" onclick="closeLightbox()" aria-label="Close">&times;</button>
  <img id="lightbox_img" src="" alt=""/>
  <div class="lightbox-cap" id="lightbox_cap"></div>
</div>
{threedmol_script_tag}
<script>
window.TABLE_SORT = window.TABLE_SORT || {{}};
window.MOL3D_STATE = window.MOL3D_STATE || {{}};

function openTab(index) {{
  document.querySelectorAll('.tab-btn').forEach((b, i) => b.classList.toggle('active', i === index));
  document.querySelectorAll('.tab-panel').forEach((p, i) => p.classList.toggle('active', i === index));
  window.scrollTo({{ top: 0, behavior: 'smooth' }});
  setTimeout(() => initMol3DForTab(index), 40);
}}

function _plddtColor(atom) {{
  const b = atom.b || 0;
  if (b >= 90) return '#0053D6';
  if (b >= 70) return '#65CBF3';
  if (b >= 50) return '#FFDB13';
  return '#FF7D45';
}}

function _applyStyle2_5(tabIdx) {{
  const st = window.MOL3D_STATE[tabIdx];
  const cfg = window.MOL3D_CONFIGS[tabIdx];
  if (!st || !st.viewer) return;
  const v = st.viewer;
  v.removeAllSurfaces();
  v.setStyle({{}}, {{}});

  if (st.colorMode === 'domain' && cfg.domains && cfg.domains.length) {{
    v.setStyle({{}}, {{cartoon: {{color: '#64748b'}}}});
    cfg.domains.forEach(d => {{
      v.setStyle({{resi: `${{d.start}}-${{d.end}}`}}, {{cartoon: {{color: d.color}}}});
    }});
  }} else {{
    v.setStyle({{}}, {{cartoon: {{colorfunc: _plddtColor}}}});
  }}
  if (st.repMode === 'surface' && typeof $3Dmol !== 'undefined') {{
    v.addSurface($3Dmol.SurfaceType.VDW, {{opacity: 0.35, color: '#cbd5e1'}});
  }}
  v.render();
}}

function _applyStyle2_6(tabIdx) {{
  const st = window.MOL3D_STATE[tabIdx];
  const cfg = window.MOL3D_CONFIGS[tabIdx];
  if (!st || !st.viewer) return;
  const v = st.viewer;
  v.removeAllSurfaces();
  v.removeAllShapes();
  v.removeAllLabels();
  v.setStyle({{}}, {{}});

  const visibleChains = Object.keys(st.chains).filter(c => st.chains[c]);
  const chainColor = (ch) => {{
    if (ch === 'A') return '#2563EB';
    if (ch === 'C') return '#0D9488';
    if (cfg.vacChains.includes(ch)) return '#9333EA';
    return '#2563EB';
  }};

  visibleChains.forEach(ch => {{
    const col = chainColor(ch);
    if (st.repMode === 'sticks') {{
      v.setStyle({{chain: ch}}, {{stick: {{radius: 0.16, colorscheme: {{prop: 'elem', map: {{C: col}}}}}}}});
    }} else {{
      const op = st.repMode === 'surface' ? 0.92 : 1.0;
      v.setStyle({{chain: ch}}, {{cartoon: {{color: col, opacity: op}}}});
    }}
  }});

  if (st.repMode === 'surface' && typeof $3Dmol !== 'undefined') {{
    const recVis = cfg.recChains.filter(c => st.chains[c]);
    if (recVis.length) {{
      v.addSurface($3Dmol.SurfaceType.VDW, {{opacity: 0.25, color: '#93c5fd'}}, {{chain: recVis}});
    }}
  }}

  if (cfg.ifaceRes && st.repMode !== 'sticks') {{
    cfg.ifaceRes.forEach(r => {{
      if (!st.chains[r.chain]) return;
      const col = chainColor(r.chain);
      v.addStyle({{chain: r.chain, resi: r.resi}}, {{stick: {{radius: 0.18, colorscheme: {{prop: 'elem', map: {{C: col}}}}}}}});
    }});
  }}

  if (st.showHbonds && cfg.hbonds && cfg.hbonds.length) {{
    const m = v.getModel();
    const seenLabels = new Set();
    cfg.hbonds.forEach(h => {{
      if (!st.chains[h.rc] || !st.chains[h.vc]) return;
      const a1 = m.selectedAtoms({{chain: h.rc, resi: h.rr, atom: h.ra}})[0];
      const a2 = m.selectedAtoms({{chain: h.vc, resi: h.vr, atom: h.va}})[0];
      if (!a1 || !a2) return;
      const dashCol = h.type === 'Salt Bridge' ? '#DC2626' : '#F59E0B';
      v.addCylinder({{
        start: {{x: a1.x, y: a1.y, z: a1.z}},
        end: {{x: a2.x, y: a2.y, z: a2.z}},
        radius: 0.10,
        dashed: true,
        color: dashCol,
      }});
      const mx = (a1.x + a2.x) / 2, my = (a1.y + a2.y) / 2, mz = (a1.z + a2.z) / 2;
      v.addLabel(h.dist + ' Å', {{
        position: {{x: mx, y: my, z: mz}},
        fontSize: 11,
        fontColor: '#0f172a',
        backgroundColor: '#fef9c3',
        backgroundOpacity: 0.9,
        borderColor: dashCol,
        borderThickness: 1,
      }});
      if (seenLabels.size < 14) {{
        if (!seenLabels.has(h.r_lbl)) {{
          seenLabels.add(h.r_lbl);
          v.addLabel(h.r_lbl, {{position: {{x: a1.x, y: a1.y, z: a1.z}}, fontSize: 11, fontColor: '#1e3a8a', backgroundColor: 'white', backgroundOpacity: 0.85}});
        }}
        if (!seenLabels.has(h.v_lbl)) {{
          seenLabels.add(h.v_lbl);
          v.addLabel(h.v_lbl, {{position: {{x: a2.x, y: a2.y, z: a2.z}}, fontSize: 11, fontColor: '#581c87', backgroundColor: 'white', backgroundOpacity: 0.85}});
        }}
      }}
    }});
  }}
  v.render();
}}

function initMol3DForTab(tabIdx) {{
  if (!window.MOL3D_CONFIGS || !window.MOL3D_CONFIGS[tabIdx]) return;
  const cfg = window.MOL3D_CONFIGS[tabIdx];
  const stage = document.getElementById(cfg.containerId);
  if (!stage) return;
  if (typeof $3Dmol === 'undefined') {{
    stage.innerHTML = '<div class="warn-box">3Dmol.js unavailable offline. View the 300 DPI PyMOL ray-traced figure below.</div>';
    return;
  }}
  if (window.MOL3D_STATE[tabIdx] && window.MOL3D_STATE[tabIdx].viewer) {{
    const v = window.MOL3D_STATE[tabIdx].viewer;
    v.resize();
    v.render();
    return;
  }}

  stage.innerHTML = '';
  const viewer = $3Dmol.createViewer(stage, {{backgroundColor: 'white'}});
  viewer.addModel(cfg.pdb, 'pdb');

  if (cfg.type === 'vaccine_2_5') {{
    window.MOL3D_STATE[tabIdx] = {{ viewer, colorMode: 'plddt', repMode: 'cartoon', spinning: false }};
    _applyStyle2_5(tabIdx);
    viewer.zoomTo();
    viewer.render();
  }} else if (cfg.type === 'docking_2_6') {{
    const chains = {{}};
    (cfg.recChains || []).concat(cfg.vacChains || []).forEach(c => chains[c] = true);
    window.MOL3D_STATE[tabIdx] = {{ viewer, repMode: 'cartoon', showHbonds: true, spinning: false, chains }};
    _applyStyle2_6(tabIdx);
    viewer.zoomTo();
    viewer.render();
  }}
}}

function mol3dAction(tabIdx, action, btnEl) {{
  const st = window.MOL3D_STATE[tabIdx];
  const cfg = window.MOL3D_CONFIGS ? window.MOL3D_CONFIGS[tabIdx] : null;
  if (!st || !st.viewer || !cfg) return;
  const card = document.getElementById('mol3d_card_' + tabIdx);

  if (action === 'spin') {{
    st.spinning = !st.spinning;
    st.viewer.spin(st.spinning ? 'y' : false, 0.8);
    if (btnEl) btnEl.classList.toggle('active', st.spinning);
    return;
  }}
  if (action === 'reset' || action === 'global') {{
    st.viewer.zoomTo();
    st.viewer.render();
    return;
  }}
  if (action === 'zoom_iface' && cfg.ifaceRes && cfg.ifaceRes.length) {{
    const ifacePairs = cfg.ifaceRes.map(r => ({{chain: r.chain, resi: r.resi}}));
    const sel = {{or: ifacePairs}};
    st.viewer.zoomTo(sel, 550);
    return;
  }}

  if (cfg.type === 'vaccine_2_5') {{
    if (action === 'color_plddt' || action === 'color_domain') {{
      st.colorMode = action === 'color_domain' ? 'domain' : 'plddt';
      if (card) card.querySelectorAll('.mol3d-btn').forEach(b => {{
        if (b.textContent.includes('Color by')) b.classList.remove('active');
      }});
      if (btnEl) btnEl.classList.add('active');
    }} else if (action === 'rep_cartoon' || action === 'rep_surface') {{
      st.repMode = action === 'rep_surface' ? 'surface' : 'cartoon';
      if (card) card.querySelectorAll('.mol3d-btn').forEach(b => {{
        if (b.textContent === 'Cartoon' || b.textContent === 'Cartoon + Surface') b.classList.remove('active');
      }});
      if (btnEl) btnEl.classList.add('active');
    }}
    _applyStyle2_5(tabIdx);
  }} else if (cfg.type === 'docking_2_6') {{
    if (action === 'rep_cartoon' || action === 'rep_surface' || action === 'rep_sticks') {{
      st.repMode = action.replace('rep_', '');
      if (card) card.querySelectorAll('.mol3d-btn').forEach(b => {{
        if (['Cartoon', 'Cartoon + Surface', 'Sticks Only'].includes(b.textContent)) b.classList.remove('active');
      }});
      if (btnEl) btnEl.classList.add('active');
    }} else if (action === 'toggle_hbonds') {{
      st.showHbonds = !st.showHbonds;
      if (btnEl) btnEl.classList.toggle('active', st.showHbonds);
    }}
    _applyStyle2_6(tabIdx);
  }}
}}

function mol3dChainToggle(tabIdx, chainId, isChecked) {{
  const st = window.MOL3D_STATE[tabIdx];
  if (!st || !st.chains) return;
  st.chains[chainId] = !!isChecked;
  _applyStyle2_6(tabIdx);
}}

function mol3dSnapshot(tabIdx, filename) {{
  const st = window.MOL3D_STATE[tabIdx];
  if (!st || !st.viewer) return;
  const uri = st.viewer.pngURI();
  const a = document.createElement('a');
  a.href = uri;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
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
  return str.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
}}

function highlightText(text, query) {{
  const safe = escapeHtml(text);
  if (!query) return safe;
  const escapedQ = query.replace(/[.*+?^${{}}()|[\\]\\\\]/g, '\\\\$&');
  return safe.replace(new RegExp('(' + escapedQ + ')', 'gi'), '<mark>$1</mark>');
}}

function getFilteredSortedRows(tblId) {{
  const data = window.TABLE_DATA[tblId];
  const searchCol = document.getElementById(tblId + '_search_col').value;
  const query = (document.getElementById(tblId + '_search').value || '').trim();
  const qLower = query.toLowerCase();

  let rows = data.rows.filter(row => {{
    if (!qLower) return true;
    if (searchCol === 'all') return row.some(cell => String(cell).toLowerCase().includes(qLower));
    const cIdx = parseInt(searchCol, 10);
    return String(row[cIdx] || '').toLowerCase().includes(qLower);
  }});

  const sortState = window.TABLE_SORT[tblId];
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

function sortTable(tblId, colIdx) {{
  const cur = window.TABLE_SORT[tblId];
  if (cur && cur.col === colIdx) {{
    window.TABLE_SORT[tblId] = {{ col: colIdx, asc: !cur.asc }};
  }} else {{
    window.TABLE_SORT[tblId] = {{ col: colIdx, asc: true }};
  }}
  renderTable(tblId);
}}

function downloadTableCsv(tblId) {{
  const data = window.TABLE_DATA[tblId];
  if (!data) return;
  const visibleCols = [];
  document.querySelectorAll(`#${{tblId}}_cols input[type="checkbox"]`).forEach(cb => {{
    if (cb.checked) visibleCols.push(parseInt(cb.dataset.col, 10));
  }});
  const {{ rows }} = getFilteredSortedRows(tblId);
  const csvEsc = (v) => '"' + String(v ?? '').replace(/"/g, '""') + '"';
  const lines = [visibleCols.map(c => csvEsc(data.columns[c])).join(',')];
  rows.forEach(r => lines.push(visibleCols.map(c => csvEsc(r[c])).join(',')));
  const blob = new Blob([lines.join('\\n')], {{ type: 'text/csv;charset=utf-8;' }});
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = data.name || (tblId + '.csv');
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}}

function initTables() {{
  if (!window.TABLE_DATA) return;
  Object.keys(window.TABLE_DATA).forEach(tblId => {{
    const data = window.TABLE_DATA[tblId];
    const toggles = document.getElementById(tblId + '_cols');
    if (toggles) {{
      toggles.innerHTML = data.columns.map((col, idx) =>
        `<label><input type="checkbox" checked onchange="renderTable('${{tblId}}')" data-col="${{idx}}"/> ${{escapeHtml(col)}}</label>`
      ).join('');
    }}
    renderTable(tblId);
  }});
}}

function renderTable(tblId) {{
  const data = window.TABLE_DATA[tblId];
  if (!data) return;
  const limit = parseInt(document.getElementById(tblId + '_limit').value, 10) || 10;

  const visibleCols = [];
  document.querySelectorAll(`#${{tblId}}_cols input[type="checkbox"]`).forEach(cb => {{
    if (cb.checked) visibleCols.push(parseInt(cb.dataset.col, 10));
  }});

  const {{ rows: filtered, query }} = getFilteredSortedRows(tblId);
  const shown = filtered.slice(0, limit);
  const statusEl = document.getElementById(tblId + '_status');
  if (statusEl) statusEl.textContent = `Showing ${{shown.length}} of ${{filtered.length}} matching rows`;

  const sortState = window.TABLE_SORT[tblId];
  const thead = '<thead><tr>' + visibleCols.map(c => {{
    const arrow = (sortState && sortState.col === c) ? (sortState.asc ? ' ▲' : ' ▼') : '';
    return `<th class="sortable" onclick="sortTable('${{tblId}}', ${{c}})">${{escapeHtml(data.columns[c])}}${{arrow}}</th>`;
  }}).join('') + '</tr></thead>';
  const tbody = '<tbody>' + shown.map(row =>
    '<tr>' + visibleCols.map(c => `<td>${{highlightText(String(row[c] ?? ''), query)}}</td>`).join('') + '</tr>'
  ).join('') + '</tbody>';

  document.getElementById(tblId + '_table').innerHTML = thead + tbody;
}}

document.addEventListener('DOMContentLoaded', initTables);
</script>
</body>
</html>
"""

    out_path = reports_dir / "stage2_mesv_report.html"
    out_path.write_text(html_doc, encoding="utf-8")
    try:
        from run_state import update_step_state

        total_warns = sum(len(r["warnings"]) for r in step_records)
        update_step_state(
            run_dir,
            "stage2_report",
            "COMPLETED_WITH_WARNINGS" if (total_warns > 0 or run_state_banner) else "COMPLETED",
            warnings_count=total_warns,
            metrics_path=str(out_path),
            note=f"Compiled {len(metric_files)} Stage 2 steps",
        )
    except Exception:
        pass
    size_kb = out_path.stat().st_size / 1024.0
    print(
        f"[Stage 2 Dashboard] Generated ({len(metric_files)} steps, {total_warnings} warnings, "
        f"{len(unique_s2_pmids)} verified PMIDs, {total_figures} figures, {total_tables} tables, {size_kb:,.1f} KB) -> {out_path}"
    )
    return out_path


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build dedicated offline interactive HTML dashboard for Stage 2 (MESV) steps.",
        epilog=EXIT_CODE_EPILOG + " Report builder: exit 2 if required "
        "metrics are missing/corrupt; exit 0 with a banner when steps are "
        "merely stale/awaiting/failed.",
    )
    parser.add_argument("--run-dir", required=True, help="Root run directory (5-folder standard)")
    parser.add_argument("--max-preview-rows", type=int, default=200, help="Max rows per CSV table preview (default: 200)")
    args = parser.parse_args()
    try:
        build_stage2_dashboard(Path(args.run_dir), args.max_preview_rows)
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return EXIT_VALIDATION
    return 0


if __name__ == "__main__":
    sys.exit(main())