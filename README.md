# `bulk-rnaseq-mesv-immunoinformatics-skill`

A **100% pure-Python, zero-R** modular immunoinformatics agent skill and pipeline framework designed for:
1. **Standalone Bulk RNA-Seq Transcriptomics** (Multi-species: Human, Mouse, Rat, and custom local counts)
2. **Surfaceome Target Discovery & Functional Pathway Enrichment** (UniProtKB Swiss-Prot + GO/KEGG/Reactome)
3. **Human Host-Target / Senolytic Multi-Epitope Subunit Vaccine (MESV) Design** *(Stage 2 — Next Milestone)*

Built for AI coding agents (**Claude Code, Google Antigravity, Cursor, Codex CLI, Gemini CLI, VS Code**) as well as standalone CLI execution, with strict scientific rigor, zero-hallucination deterministic metrics, 300 DPI publication-ready figures, and an offline interactive HTML dashboard.

---

## How This Repository Works

Instead of letting an LLM write ad-hoc, error-prone scripts from scratch, this repository separates **deterministic scientific computation** from **agent orchestration**:

- **`SKILL.md` (The Agent Brain):** Instructs any AI agent how to map plain-language user requests to exact CLI flags, auto-resolve Python environment conflicts, enforce QC gates, and write authentic summaries.
- **`scripts/*.py` (Locked Deterministic Engines):** Peer-reviewed Python scripts that never need manual editing. Every step writes a deterministic `step*_metrics.json` file (the sole source of truth), clean CSV/FASTA tables, and 300 DPI figures.
- **Automated Environment Bootstrapper (`scripts/setup_env.py`):** Automatically detects or provisions a wheel-compatible Python interpreter (3.10–3.12) in `.venv/` and installs `requirements.txt`—eliminating C/C++ Build Tools and `numcodecs`/`anndata`/`pydeseq2` compilation failures on Python 3.13+.
- **Progressive Offline Dashboard (`scripts/report_builder.py`):** Automatically compiles all completed steps into a single self-contained `reports/pipeline_report.html` featuring embedded 300 DPI plots, authentic metrics cards, and interactive searchable/filterable data tables.

---

## Modular 3-Mode Execution Architecture

- **Mode A — Bulk RNA-Seq Only (Full Stage 1 or Any Single Step):** Run the complete multi-species Stage 1 workflow or any isolated step (e.g., PCA/QC only, PyDESeq2 only, or GO/KEGG enrichment only).
- **Mode B — Direct Senolytic / Host-Target MESV Design (Stage 2 Only):** Skip Stage 1 completely and pass human target protein FASTA sequences or UniProt IDs directly into Stage 2.
- **Mode C — Combined End-to-End (Stage 1 → Stage 2):** Run Bulk RNA-Seq target discovery through Step 1.4/1.5 and automatically hand off `tables/step1_4_target_proteins.fasta` into Stage 2.

---

## Standardized 5-Folder Run Architecture

Every analysis run is organized under a single `--run-dir` (e.g., `results/GSE52778_run/`) with 5 centralized folders:

```text
results/<run_name>/
├── data/       # Raw NCBI GEO downloads or user-supplied counts & metadata
├── tables/     # Cleaned counts, PCA coordinates, DEGs, UniProt tables, FASTA, GO/KEGG CSVs
├── figures/    # 300 DPI publication PNGs + shared captions.json
├── metrics/    # Deterministic step*_metrics.json + agent-written step*_summary.md
└── reports/    # Self-contained offline interactive dashboard (pipeline_report.html)
```

---

## Stage 1 Pipeline Overview (Locked & Validated)

| Step | Script | Peer-Reviewed Methods & Outputs |
| :--- | :--- | :--- |
| **0.0** | `00_fetch_geo.py` | Official NCBI GEO Series Matrix & RNA-seq raw counts (`GRCh38.p13` / `GRCm39`), auto-organism detection (`Homo sapiens`, `Mus musculus`, `Rattus norvegicus`). |
| **1.1** | `01_ingest_clean.py` | Dynamic CSV/TSV ingestion, sample alignment, duplicate gene merging, low-count filtering, library size & gene filtering plots. |
| **1.2** | `02_exploratory_qc.py` | $\log_2(\text{CPM}+1)$ normalization, SVD PCA on top 500 variable genes (*Love et al., 2014*), Pearson correlation heatmap, MAD Robust Z-Score outlier detection ($Z < -3.5$; *Iglewicz & Hoaglin, 1993*). |
| **1.3** | `03_differential_expression.py` | `PyDESeq2` Negative Binomial GLM, Empirical Bayes dispersion shrinkage, Wald test, BH-FDR (*Love et al., 2014*; *Muzellec et al., 2023*), dynamic multi-factor `--batch-col` control, Volcano & MA plots. |
| **1.4** | `04_target_prioritization.py` | Multi-species UniProtKB Reviewed (Swiss-Prot) canonical mapping, subcellular localization & TM-helix topology classification, Stage 2 FASTA export (`step1_4_target_proteins.fasta`). |
| **1.5** | `05_pathway_enrichment.py` | Multi-species Over-Representation Analysis (Fisher's Exact + BH-FDR) across `GO:BP`, `GO:MF`, `GO:CC`, `KEGG`, and `Reactome` via official g:Profiler REST API (*Kolberg et al., 2023*) + 300 DPI bubble plots. |

---

## Stage 2 Epitope Prediction Overview

| Step | Script | Peer-Reviewed Methods & Outputs |
| :--- | :--- | :--- |
| **2.1a** | `06_ectodomain_extraction.py` | UniProt topology and extracellular ectodomain extraction |
| **2.1b** | `07_vital_tissue_safety.py` | Human Protein Atlas and GTEx vital-tissue safety audit |
| **2.1c** | `08_antigen_screening.py` | Parent ectodomain antigenicity, allergenicity, and toxicity screening |
| **2.2a** | `09_epitope_prediction.py` | Official IEDB Next-Generation API: MHC-I / MHC-II EL predictions with IEDB human reference allele panels and rank-based prioritization, plus BepiPred-3.0 linear B-cell candidates |

Step 2.2a preserves all API-scored peptide rows for inspection and separately exports prioritized candidates. HLA alleles represent the **host**, not necessarily the antigen's source organism; for population-specific work, select a justified allele set and evaluate population coverage. B-cell peptide windows are script-derived candidates, not experimentally validated epitopes.

---

## Quick Install & Agent Integration (1-Command Setup)

No manual cloning required. Install this skill directly into your AI coding agent using the universal **Agent Skills CLI** (requires Node.js):

```bash
npx skills add Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill
```

During installation, select your agent(s) (**Claude Code, Google Antigravity, Cursor, Codex CLI, Gemini CLI, VS Code / GitHub Copilot, Cline, Roo Code**) and choose **Global** (available in all projects) or **Project** scope.

> **Private Repo Note:** While this repository is **Private**, make sure your local Git / GitHub CLI (`gh auth login`) or SSH key is authenticated before running `npx skills add` (or pass a local folder path). Once made **Public**, anyone can install it directly via the single command above.

### How to Use After Installing

Once installed, your agent automatically indexes `SKILL.md`. You can trigger it in two ways:

1. **Auto-Detection (Plain Language):** Simply describe your analysis—the agent automatically detects and activates the skill:
   > *"Download human GEO dataset `GSE52778`, run QC/PCA, batch-adjusted PyDESeq2 (`Dexamethasone` vs `Untreated`), UniProt surfaceome prioritization, and GO/KEGG/Reactome enrichment."*
2. **Explicit Slash Command:** Invoke the skill directly using `/` (or `$` in Codex):
   > `/mesv-bio-skill analyze GSE52778 and generate the HTML dashboard`

### Supported Agents (Auto-Configured)

| Agent / IDE | Install Target | Invocation |
| :--- | :--- | :--- |
| **Claude Code** (Desktop & CLI) | `~/.claude/skills/` | Auto-detect or `/mesv-bio-skill` |
| **Google Antigravity IDE** | `.agent/skills/` or global skills | Auto-detect or `/mesv-bio-skill` |
| **Cursor IDE** | `.cursor/skills/` | Auto-detect or `/mesv-bio-skill` |
| **OpenAI Codex CLI** | `~/.codex/skills/` | Auto-detect or `$mesv-bio-skill` |
| **Gemini CLI** | `~/.gemini/skills/` | Auto-detect or `/mesv-bio-skill` |
| **VS Code** (Copilot / Cline / Roo) | `.github/skills/` or workspace skills | Auto-detect or `/mesv-bio-skill` |

### Standalone Manual CLI (Optional — Without Any Agent)

```bash
# 1. Clone and bootstrap isolated Python 3.10-3.12 virtual environment
git clone [https://github.com/Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill.git](https://github.com/Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill.git)
cd bulk-rnaseq-mesv-immunoinformatics-skill
python scripts/setup_env.py

# 2. Run pipeline steps using the verified .venv interpreter
.venv/Scripts/python.exe scripts/00_fetch_geo.py --gse GSE52778 --run-dir results/GSE52778_run
.venv/Scripts/python.exe scripts/01_ingest_clean.py --counts results/GSE52778_run/data/GSE52778_raw_counts.tsv --metadata results/GSE52778_run/data/GSE52778_metadata.csv --run-dir results/GSE52778_run
.venv/Scripts/python.exe scripts/report_builder.py --run-dir results/GSE52778_run
```
*(On Linux/macOS, replace `.venv/Scripts/python.exe` with `.venv/bin/python`.)*

---

## Example Plain-Language Prompts

- **Full Bulk RNA-Seq Run:** *"Fetch NCBI GEO dataset `GSE52778`, clean the counts, run PCA and correlation QC, perform batch-adjusted PyDESeq2 differential expression (`Dexamethasone` vs `Untreated`), annotate upregulated DEGs with UniProt, run GO/KEGG/Reactome enrichment, and build the HTML dashboard."*
- **Local Animal Dataset:** *"I have mouse RNA-seq counts in `my_counts.csv` and metadata in `my_meta.csv`. Run Stage 1 from Step 1.1 to Step 1.5 using mouse taxon/organism settings."*
- **Single Step Only:** *"Run only Step 1.2 exploratory QC and PCA on `results/GSE52778_run` colored by `treatment` and shaped by `cell_line`."*

---

## Repository Structure

```text
├── SKILL.md                             # Agent execution & zero-hallucination protocol
├── README.md                            # Documentation & multi-agent user guide
├── requirements.txt                     # Pure-Python dependencies (zero R)
├── .gitignore                           # Excludes .venv/, __pycache__/, results/
└── scripts/
    ├── setup_env.py                     # Automated Python 3.10-3.12 environment bootstrapper
    ├── report_builder.py                # Progressive interactive HTML dashboard generator
    ├── 00_fetch_geo.py                  # Step 0.0: Multi-species NCBI GEO fetcher
    ├── 01_ingest_clean.py               # Step 1.1: Data ingestion, alignment & filtering
    ├── 02_exploratory_qc.py             # Step 1.2: log2(CPM+1), PCA, heatmap & MAD outliers
    ├── 03_differential_expression.py    # Step 1.3: PyDESeq2 NB-GLM + Volcano & MA plots
    ├── 04_target_prioritization.py      # Step 1.4: UniProt Swiss-Prot + Surfaceome FASTA
    └── 05_pathway_enrichment.py         # Step 1.5: g:Profiler GO/KEGG/Reactome + Dot plots
```
