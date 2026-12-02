#!/usr/bin/env python3
"""
Generic Progressive Dashboard Builder for mesv-bio-skill (5-Folder Standard).
Reads <run_dir>/metrics/step*_metrics.json, <run_dir>/metrics/step*_summary.md,
<run_dir>/figures/ (with captions.json), and <run_dir>/tables/ (or paths in metrics),
and outputs <run_dir>/reports/pipeline_report.html.
"""

import argparse
import base64
import html
import json
import re
from datetime import datetime
from pathlib import Path
import pandas as pd


def encode_image_b64(img_path: Path) -> str:
    with open(img_path, "rb") as f:
        return base64.b64encode(f.read()).decode("ascii")


def load_csv_preview(csv_path: Path, max_rows: int = 200) -> dict | None:
    if not csv_path.exists():
        return None
    try:
        df = pd.read_csv(csv_path, nrows=max_rows)
        total_rows = sum(1 for _ in open(csv_path, "r", encoding="utf-8", errors="ignore")) - 1
        return {
            "name": csv_path.name,
            "total_rows": max(total_rows, len(df)),
            "preview_rows": len(df),
            "columns": list(df.columns),
            "rows": df.fillna("").astype(str).values.tolist(),
        }
    except Exception:
        return None


def flatten_metrics(d: dict, prefix: str = "") -> list[tuple[str, str]]:
    items = []
    for k, v in d.items():
        if k in ("sample_ids", "outputs", "authenticity_note", "warnings"):
            continue
        label = f"{prefix}{k}".replace("_", " ").title()
        if isinstance(v, dict):
            items.extend(flatten_metrics(v, prefix=f"{k} / "))
        elif isinstance(v, list):
            items.append((label, ", ".join(map(str, v[:10])) + (" ..." if len(v) > 10 else "")))
        elif isinstance(v, bool):
            items.append((label, "True" if v else "False"))
        elif isinstance(v, int):
            items.append((label, f"{v:,}"))
        else:
            items.append((label, str(v)))
    return items


def format_inline_md(text: str) -> str:
    """Convert basic inline Markdown (**bold**, `code`) on already HTML-escaped text."""
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", text)
    return text


def render_markdown_basic(md_text: str) -> str:
    """Safely render basic Markdown headings, bullets, and inline styles to HTML."""
    lines = md_text.splitlines()
    out = []
    in_list = False

    for raw_line in lines:
        stripped = raw_line.strip()
        if not stripped:
            if in_list:
                out.append("</ul>")
                in_list = False
            continue

        # Headings
        heading_match = re.match(r"^(#{1,4})\s+(.*)$", stripped)
        if heading_match:
            if in_list:
                out.append("</ul>")
                in_list = False
            level = min(len(heading_match.group(1)) + 2, 6)
            content = format_inline_md(html.escape(heading_match.group(2)))
            out.append(f"<h{level} class='md-h'>{content}</h{level}>")
            continue

        # Bullet items (supports top-level and indented sub-bullets)
        bullet_match = re.match(r"^(\s*)[-*]\s+(.*)$", raw_line)
        if bullet_match:
            indent = len(bullet_match.group(1))
            content = format_inline_md(html.escape(bullet_match.group(2).strip()))
            if not in_list:
                out.append("<ul class='md-list'>")
                in_list = True
            cls = " class='sub-li'" if indent >= 2 else ""
            out.append(f"<li{cls}>{content}</li>")
            continue

        # Plain paragraph
        if in_list:
            out.append("</ul>")
            in_list = False
        out.append(f"<p class='md-p'>{format_inline_md(html.escape(stripped))}</p>")

    if in_list:
        out.append("</ul>")

    return "\n".join(out)


def discover_steps(run_dir: Path) -> list[dict]:
    metrics_dir = run_dir / "metrics"
    figures_dir = run_dir / "figures"
    tables_dir = run_dir / "tables"

    if not metrics_dir.exists():
        return []

    captions = {}
    cap_file = figures_dir / "captions.json"
    if cap_file.exists():
        try:
            captions = json.loads(cap_file.read_text(encoding="utf-8"))
        except Exception:
            captions = {}

    metric_files = sorted(metrics_dir.glob("step*_metrics.json"))
    steps = []
    for mf in metric_files:
        prefix = mf.name.replace("_metrics.json", "")
        metrics = json.loads(mf.read_text(encoding="utf-8"))

        # Matching agent summary in metrics/
        summary_path = metrics_dir / f"{prefix}_summary.md"
        summary_text = summary_path.read_text(encoding="utf-8").strip() if summary_path.exists() else ""

        # Matching figures in figures/
        figures = []
        fig_names = metrics.get("outputs", {}).get("figures", [])
        if not fig_names and figures_dir.exists():
            fig_names = [p.name for p in sorted(figures_dir.glob(f"{prefix}_*.png"))]
        for fname in fig_names:
            fpath = figures_dir / fname
            if fpath.exists():
                figures.append({
                    "filename": fpath.name,
                    "b64": encode_image_b64(fpath),
                    "caption": captions.get(fpath.name, fpath.name),
                })

        # Matching CSV tables (from metrics.outputs.tables or tables/<prefix>_*.csv)
        tables = []
        table_paths = [Path(p) for p in metrics.get("outputs", {}).get("tables", [])]
        if not table_paths and tables_dir.exists():
            table_paths = sorted(tables_dir.glob(f"{prefix}_*.csv"))
        for tp in table_paths:
            tbl = load_csv_preview(tp)
            if tbl:
                tables.append(tbl)

        steps.append({
            "id": metrics.get("step", prefix),
            "prefix": prefix,
            "qc_status": metrics.get("qc_status", "UNKNOWN"),
            "metrics": metrics,
            "summary": summary_text,
            "figures": figures,
            "tables": tables,
        })
    return steps


def build_html(run_dir: Path, steps: list[dict]) -> str:
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    badges_html = ""
    tabs_html = ""
    panels_html = ""

    for idx, st in enumerate(steps):
        active = "active" if idx == 0 else ""
        status = st["qc_status"].upper()
        badge_cls = "pass" if status == "PASS" else ("warn" if status == "WARN" else "fail")
        step_title = html.escape(st["id"].replace("_", " ").title())

        badges_html += f'<span class="badge {badge_cls}">{step_title}: {status}</span>'
        tabs_html += f'<button class="tab-btn {active}" onclick="openTab({idx})">{step_title}</button>'

        if st["summary"]:
            summary_html = f'<div class="summary-box">{render_markdown_basic(st["summary"])}</div>'
        else:
            summary_html = f'<div class="summary-box muted">No agent summary found yet (metrics/{html.escape(st["prefix"])}_summary.md).</div>'

        kv_rows = flatten_metrics(st["metrics"])
        metrics_cards = "".join(
            f'<div class="metric-card"><div class="m-key">{html.escape(k)}</div><div class="m-val">{html.escape(v)}</div></div>'
            for k, v in kv_rows
        )

        warnings = st["metrics"].get("warnings", [])
        warn_html = ""
        if warnings:
            warn_items = "".join(f"<li>{html.escape(str(w))}</li>" for w in warnings)
            warn_html = f'<div class="warn-box"><strong>Warnings:</strong><ul>{warn_items}</ul></div>'

        figs_html = ""
        if st["figures"]:
            fig_cards = ""
            for fig in st["figures"]:
                fig_cards += f"""
                <div class="fig-card">
                  <img src="data:image/png;base64,{fig['b64']}" alt="{html.escape(fig['filename'])}"/>
                  <div class="fig-cap"><strong>{html.escape(fig['filename'])}</strong><br>{html.escape(fig['caption'])}</div>
                </div>"""
            figs_html = f'<h3>Publication-Ready Figures (300 DPI — saved in figures/)</h3><div class="fig-grid">{fig_cards}</div>'

        tables_html = ""
        for t_idx, tbl in enumerate(st["tables"]):
            uid = f"tbl_{idx}_{t_idx}"
            tbl_json = json.dumps(tbl).replace("</", "<\\/")
            col_options = '<option value="all" selected>All Columns</option>' + "".join(
                f'<option value="{c_i}">{html.escape(col)}</option>'
                for c_i, col in enumerate(tbl["columns"])
            )
            tables_html += f"""
            <div class="table-section" id="{uid}_wrap">
              <h3>Dataset Explorer: {html.escape(tbl['name'])}
                <span class="sub">(Previewing up to {tbl['preview_rows']} of {tbl['total_rows']:,} total rows)</span>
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
                <input type="text" id="{uid}_search" placeholder="Type value or ID..." oninput="renderTable('{uid}')" />
                <span class="match-count" id="{uid}_status"></span>
              </div>
              <div class="col-toggles" id="{uid}_cols"></div>
              <div class="table-scroll"><table id="{uid}_table"></table></div>
              <script>window.TABLE_DATA = window.TABLE_DATA || {{}}; window.TABLE_DATA["{uid}"] = {tbl_json};</script>
            </div>"""

        panels_html += f"""
        <section class="tab-panel {active}" id="panel_{idx}">
          <h2>{step_title} <span class="badge {badge_cls}">{status}</span></h2>
          <h3>Authentic Scientific Summary</h3>
          {summary_html}
          {warn_html}
          <h3>Deterministic Metrics (from metrics/{html.escape(st['prefix'])}_metrics.json)</h3>
          <div class="metrics-grid">{metrics_cards}</div>
          {figs_html}
          {tables_html}
        </section>"""

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8"/>
<title>mesv-bio-skill Pipeline Report — {html.escape(run_dir.name)}</title>
<style>
  body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif; margin: 0; background: #f8fafc; color: #0f172a; }}
  header {{ background: #0f172a; color: #fff; padding: 20px 32px; }}
  header h1 {{ margin: 0 0 8px 0; font-size: 22px; }}
  .meta {{ font-size: 13px; color: #94a3b8; margin-bottom: 12px; }}
  .badge {{ display: inline-block; padding: 4px 10px; border-radius: 999px; font-size: 12px; font-weight: 600; margin-right: 6px; }}
  .badge.pass {{ background: #dcfce7; color: #166534; }}
  .badge.warn {{ background: #fef3c7; color: #92400e; }}
  .badge.fail {{ background: #fee2e2; color: #991b1b; }}
  .tabs {{ background: #e2e8f0; padding: 8px 32px 0; display: flex; gap: 6px; flex-wrap: wrap; }}
  .tab-btn {{ border: none; background: #cbd5e1; padding: 10px 16px; border-radius: 8px 8px 0 0; cursor: pointer; font-weight: 600; color: #334155; }}
  .tab-btn.active {{ background: #f8fafc; color: #0f172a; }}
  main {{ padding: 24px 32px; max-width: 1400px; margin: auto; }}
  .tab-panel {{ display: none; }}
  .tab-panel.active {{ display: block; }}
  .summary-box {{ background: #fff; border-left: 4px solid #2563eb; padding: 16px 20px; border-radius: 6px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); line-height: 1.6; }}
  .summary-box.muted {{ color: #64748b; font-style: italic; }}
  .summary-box .md-h {{ margin: 0 0 10px 0; color: #0f172a; font-size: 16px; }}
  .summary-box .md-p {{ margin: 6px 0; }}
  .summary-box .md-list {{ margin: 6px 0 0 0; padding-left: 20px; }}
  .summary-box .md-list li {{ margin: 4px 0; }}
  .summary-box .md-list li.sub-li {{ margin-left: 20px; list-style-type: circle; }}
  .summary-box code {{ background: #f1f5f9; padding: 1px 6px; border-radius: 4px; font-size: 12.5px; color: #0f172a; }}
  .warn-box {{ background: #fffbeb; border-left: 4px solid #d97706; padding: 12px 16px; margin-top: 14px; border-radius: 6px; }}
  .metrics-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(220px, 1fr)); gap: 12px; margin-bottom: 24px; }}
  .metric-card {{ background: #fff; padding: 12px 14px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); }}
  .m-key {{ font-size: 11px; color: #64748b; text-transform: uppercase; letter-spacing: 0.03em; }}
  .m-val {{ font-size: 15px; font-weight: 700; margin-top: 4px; word-break: break-word; }}
  .fig-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(420px, 1fr)); gap: 18px; margin-bottom: 24px; }}
  .fig-card {{ background: #fff; padding: 14px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.08); }}
  .fig-card img {{ width: 100%; height: auto; border-radius: 4px; }}
  .fig-cap {{ font-size: 13px; color: #334155; margin-top: 10px; line-height: 1.45; }}
  .table-section {{ background: #fff; padding: 16px; border-radius: 8px; box-shadow: 0 1px 3px rgba(0,0,0,0.06); margin-bottom: 20px; }}
  .sub {{ font-size: 12px; font-weight: 400; color: #64748b; }}
  .controls {{ display: flex; gap: 12px; align-items: center; margin-bottom: 10px; flex-wrap: wrap; }}
  .controls select, .controls input {{ padding: 6px 10px; border: 1px solid #cbd5e1; border-radius: 6px; font-size: 13px; }}
  .match-count {{ font-size: 12.5px; color: #475569; font-weight: 600; }}
  .col-toggles {{ display: flex; flex-wrap: wrap; gap: 8px; margin-bottom: 12px; font-size: 12px; }}
  .col-toggles label {{ background: #f1f5f9; padding: 3px 8px; border-radius: 4px; cursor: pointer; }}
  .table-scroll {{ overflow-x: auto; max-height: 460px; border: 1px solid #e2e8f0; border-radius: 6px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  th, td {{ padding: 7px 10px; border-bottom: 1px solid #e2e8f0; text-align: left; white-space: nowrap; }}
  th {{ background: #f1f5f9; position: sticky; top: 0; font-weight: 600; }}
  mark {{ background: #fef08a; color: #0f172a; padding: 0 2px; border-radius: 2px; }}
</style>
</head>
<body>
<header>
  <h1>mesv-bio-skill — Interactive Pipeline Dashboard</h1>
  <div class="meta">Run Directory: {html.escape(str(run_dir))} &nbsp;|&nbsp; Generated: {timestamp} &nbsp;|&nbsp; Source of Truth: Deterministic metrics.json</div>
  <div>{badges_html}</div>
</header>
<div class="tabs">{tabs_html}</div>
<main>{panels_html}</main>
<script>
function openTab(idx) {{
  document.querySelectorAll('.tab-btn').forEach((b, i) => b.classList.toggle('active', i === idx));
  document.querySelectorAll('.tab-panel').forEach((p, i) => p.classList.toggle('active', i === idx));
}}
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
function renderTable(uid) {{
  const data = (window.TABLE_DATA || {{}})[uid];
  if (!data) return;
  const limit = parseInt(document.getElementById(uid + '_limit').value, 10) || 10;
  const searchCol = document.getElementById(uid + '_search_col').value;
  const query = document.getElementById(uid + '_search').value.trim().toLowerCase();
  const colsDiv = document.getElementById(uid + '_cols');
  if (colsDiv && !colsDiv.dataset.init) {{
    colsDiv.dataset.init = '1';
    colsDiv.innerHTML = data.columns.map((c, i) =>
      `<label><input type="checkbox" checked onchange="renderTable('${{uid}}')" data-col="${{i}}"/> ${{escapeHtml(c)}}</label>`
    ).join('');
  }}
  const visibleCols = Array.from(colsDiv.querySelectorAll('input:checked')).map(cb => parseInt(cb.dataset.col, 10));
  const filtered = data.rows.filter(row => {{
    if (!query) return true;
    if (searchCol === 'all') return row.some(cell => String(cell).toLowerCase().includes(query));
    const idx = parseInt(searchCol, 10);
    return String(row[idx] ?? '').toLowerCase().includes(query);
  }});
  const shown = filtered.slice(0, limit);
  const statusEl = document.getElementById(uid + '_status');
  if (statusEl) statusEl.textContent = `Showing ${{shown.length}} of ${{filtered.length}} matching rows`;
  const tableEl = document.getElementById(uid + '_table');
  const thead = '<thead><tr>' + visibleCols.map(i => `<th>${{escapeHtml(data.columns[i])}}</th>`).join('') + '</tr></thead>';
  const tbody = '<tbody>' + shown.map(row =>
    '<tr>' + visibleCols.map(i => `<td>${{highlightCell(row[i] ?? '', query)}}</td>`).join('') + '</tr>'
  ).join('') + '</tbody>';
  tableEl.innerHTML = thead + tbody;
}}
document.addEventListener('DOMContentLoaded', () => {{
  Object.keys(window.TABLE_DATA || {{}}).forEach(renderTable);
}});
</script>
</body>
</html>"""


def main():
    parser = argparse.ArgumentParser(description="Build interactive HTML pipeline report from run directory.")
    parser.add_argument("--run-dir", required=True, help="Path to pipeline run directory")
    args = parser.parse_args()
    run_dir = Path(args.run_dir)
    steps = discover_steps(run_dir)
    out_dir = run_dir / "reports"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "pipeline_report.html"
    out_path.write_text(build_html(run_dir, steps), encoding="utf-8")
    print(f"[Report Builder] Built dashboard with {len(steps)} step(s) -> {out_path}")


if __name__ == "__main__":
    main()
