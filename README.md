# `bulk-rnaseq-mesv-immunoinformatics-skill`

A **100% pure-Python, zero-R** modular immunoinformatics agent skill and end-to-end discovery pipeline covering:

1. **Stage 1 — Multi-Species Bulk RNA-Seq & Surfaceome Discovery** (`Steps 0.0 – 1.5`: Human, Mouse, Rat, and custom local counts -> `PyDESeq2` -> UniProtKB Swiss-Prot surfaceome -> GO/KEGG/Reactome ORA)
2. **Stage 2 — Multi-Epitope Subunit Vaccine (MESV) Design & Structural/Immune Validation** (`All 16 Steps: 2.1a – 2.9`: ectodomain safety & HPA/GTEx audit -> IEDB epitope prediction & 4-gate screening -> population coverage -> construct assembly & evaluation -> 3D structure & TLR4/MD-2 docking -> CPU ANM dynamics & Colab MD -> codon optimization & pET-28a(+) cloning -> C-ImmSim kinetics)

Both **Stage 1** and **Stage 2** are **100% implemented, upgraded, and end-to-end validated**, built around five core engineering pillars:

- **100% Pure Python (Zero R, Zero Manual Desktop PyMOL/GIS Installs):** Automated `.venv` provisioning on Python 3.10–3.12 via `scripts/setup_env.py` with wheel-safe `requirements.txt` and headless PyMOL/OpenMM-ready workflows.
- **Deterministic Zero-Hallucination Metrics:** Every step writes a machine-computed `step*_metrics.json` (sole source of truth) and a 3-section manuscript summary (`step*_summary.md`) with transparent `"warnings"`.
- **Live NCBI PubMed / Europe PMC Literature Grounding:** `scripts/literature_grounding.py` verifies real `PMIDs` with gene-symbol disambiguation (e.g., `FAP` vs. familial adenomatous polyposis) and local JSON caching (`cache/literature/`).
- **PyMOL Ray-Traced 3D Figures + Offline `3Dmol.js` Interactive Viewports:** Publication 300 DPI + SVG graphics paired with embedded, zero-CDN `3Dmol.js` viewers (`assets/3Dmol-min.js`) inside Tabs `2.5` and `2.6`.
- **Dual Self-Contained Executive HTML Dashboards:** Dedicated offline Stage 1 ([`pipeline_report.html`](scripts/report_builder.py)) and Stage 2 ([`stage2_mesv_report.html`](scripts/stage2_report_builder.py)) reports with interactive tables, figure zoom, print-to-PDF CSS, and global QC rollups.

---

## Quick Install (1-Line Setup)

### Option 1 — 1-Line Terminal Install (Universal Agent Skills CLI, requires Node.js)

```bash
npx skills add Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill
```

During installation, select your agent(s) (**Claude Code, Google Antigravity, Cursor, Codex CLI, Gemini CLI, VS Code / GitHub Copilot, Cline, Roo Code**) and choose **Global** (available in all projects) or **Project** scope.

### Option 2 — 1-Line Copy-Paste Prompt for Any AI Agent

> *"Install the skill `Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill` using `npx skills add Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill`, run `python scripts/setup_env.py` to bootstrap `.venv`, and verify the environment is ready."*

### Supported Agents (Auto-Configured)

| Agent / IDE | Install Target | Invocation |
| :--- | :--- | :--- |
| **Claude Code** (Desktop & CLI) | `~/.claude/skills/` | Auto-detect or `/mesv-bio-skill` |
| **Google Antigravity IDE** | `.agent/skills/` or global skills | Auto-detect or `/mesv-bio-skill` |
| **Cursor IDE** | `.cursor/skills/` | Auto-detect or `/mesv-bio-skill` |
| **OpenAI Codex CLI** | `~/.codex/skills/` | Auto-detect or `$mesv-bio-skill` |
| **Gemini CLI** | `~/.gemini/skills/` | Auto-detect or `/mesv-bio-skill` |
| **VS Code** (Copilot / Cline / Roo) | `.github/skills/` or workspace skills | Auto-detect or `/mesv-bio-skill` |

### How to Use After Installing

1. **Auto-Detection (Plain Language):** Simply describe your biological objective—the agent automatically activates [`SKILL.md`](SKILL.md):
   > *"Fetch `GSE50760`, run primary colorectal cancer vs. normal colon QC and paired PyDESeq2, prioritize surfaceome targets, and run the complete Stage 2 MESV vaccine pipeline."*
2. **Explicit Slash Command:** Invoke directly using `/` (or `$` in Codex):
   > `/mesv-bio-skill analyze GSE52778 and build both Stage 1 and Stage 2 dashboards`

### Standalone Manual CLI (Without Any Agent)

```bash
# 1. Clone and bootstrap isolated Python 3.10-3.12 virtual environment
git clone https://github.com/Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill.git
cd bulk-rnaseq-mesv-immunoinformatics-skill
python scripts/setup_env.py

# 2. Run Stage 1 + literature grounding + Stage 1 Dashboard
.venv/Scripts/python.exe scripts/00_fetch_geo.py --gse GSE52778 --run-dir results/GSE52778_run
.venv/Scripts/python.exe scripts/01_ingest_clean.py --counts results/GSE52778_run/data/GSE52778_raw_counts.tsv --metadata results/GSE52778_run/data/GSE52778_metadata.csv --run-dir results/GSE52778_run
.venv/Scripts/python.exe scripts/literature_grounding.py --run-dir results/GSE52778_run --stage all
.venv/Scripts/python.exe scripts/report_builder.py --run-dir results/GSE52778_run
```
*(On Linux/macOS, replace `.venv/Scripts/python.exe` with `.venv/bin/python`.)*

---

## How This Repository Works & Key Capabilities

Instead of letting an LLM improvise fragile one-off analysis scripts, this repository separates **deterministic scientific computation** from **agent orchestration**:

- **[`SKILL.md`](SKILL.md) (Agent Brain & Governance):** Maps plain-language requests to exact CLI flags, performs autonomous dependency/wheel self-healing (`scripts/setup_env.py`), runs API preflight checks, enforces QC gates, and requires **explicit user-confirmation consent gates** before submitting sequences/structures to external web servers (AlphaFold/ColabFold, HDOCK, C-ImmSim).
- **Locked Deterministic Python Engines ([`scripts/00`–`19`, `08b`, `15b`, `16b`](scripts/)):** Self-contained peer-reviewed engines whose metrics are never edited by hand.
- **Live Literature Grounding ([`scripts/literature_grounding.py`](scripts/literature_grounding.py)):** Queries **NCBI E-utilities (`gds` / `pubmed`)** and **Europe PMC REST API** (`resultType=lite` with local JSON caching under `<run_dir>/cache/literature/` and retry backoff), applies gene-symbol disambiguation (`"gene" OR "protein" OR "expression" OR "mRNA"`, protein aliases, and syndrome exclusions), and renders clickable PubMed `PMID` pills across all Stage 1 and Stage 2 steps under a strict zero-fabrication rule.
- **Free Batch External Screening ([`scripts/fetch_external_screening.py`](scripts/fetch_external_screening.py)):** Queries **AllerCatPro 2.0** (multipart FASTA upload) and **IEDB Next-Gen Class-I Immunogenicity API** for constructs, shortlisted epitopes, and priority targets—providing unlimited free external verification without rate-limited or paid third-party servers.
- **Dual Self-Contained Offline Executive Dashboards:**
  - **Stage 1 Dashboard ([`scripts/report_builder.py`](scripts/report_builder.py) -> `reports/pipeline_report.html`)** & **Stage 2 Dashboard ([`scripts/stage2_report_builder.py`](scripts/stage2_report_builder.py) -> `reports/stage2_mesv_report.html`)** share full parity:
    - **Tab 0 — Executive Overview & End-to-End Attrition Funnel** (active by default) with master KPI cards and clickable `Inspect ->` navigation
    - **Global QC & Warnings Rollup** + amber `PASS (WARN)` / `WARN` header badges
    - **Verified Literature Citations** boxes with clickable PubMed `PMID` pills
    - **Interactive Dataset Explorers:** live search, column toggles, click-to-sort `<th>` headers, and per-table `Download CSV`
    - **Publication Figures & Viewports:** click-to-zoom lightbox modal, `@media print` all-tabs PDF export CSS, and offline-inlined `3Dmol.js` interactive 3D structure & docking viewers (Tabs `2.5` & `2.6`)

---

## Modular 3-Mode Execution Architecture

- **Mode A — Bulk RNA-Seq Only (Full Stage 1 or Any Single Step):** Run the full multi-species Stage 1 workflow (`00`–`05`) or any isolated step (e.g., PCA/QC, `PyDESeq2`, or pathway enrichment).
- **Mode B — Direct Senolytic / Host-Target MESV Design (Stage 2 Only):** Skip Stage 1 and pass custom human target protein FASTA sequences or UniProt IDs directly into Stage 2 (`06`–`19`).
- **Mode C — Combined End-to-End (Stage 1 -> Stage 2):** Run Bulk RNA-Seq discovery through Step `1.4`/`1.5` and automatically hand off `tables/step1_4_target_proteins.fasta` into Stage 2.

---

## Stage 1 Pipeline Overview (`Steps 0.0 – 1.5`)

| Step | Script | Peer-Reviewed Methods & Outputs |
| :--- | :--- | :--- |
| **0.0** | `00_fetch_geo.py` | Official NCBI GEO Series Matrix & RNA-seq raw counts (`GRCh38.p13` / `GRCm39`), auto-organism detection, `candidate_pairing_columns`, `run_manifest.json` & `run_state.json`. |
| **1.1** | `01_ingest_clean.py` | Dynamic CSV/TSV ingestion, group-aware `edgeR::filterByExpr` (*Chen et al., 2016*), `--filter-col` subsetting, regex covariate extraction, `--dry-run`, 300 DPI + SVG plots. |
| **1.2** | `02_exploratory_qc.py` | $\log_2(\text{CPM}+1)$ normalization, SVD PCA, Pearson correlation, within-group MAD QC ($Z < -3.5$), separated `median_r`/`min_r`, and `flagged_samples_table` diagnostics (`POSSIBLE_LABEL_SWAP`, `LOW_DEPTH_OR_DROPOUT`, `BIOLOGICAL_HETEROGENEITY_WARN`). |
| **1.3** | `03_differential_expression.py` | `PyDESeq2` NB-GLM + **apeGLM** LFC shrinkage (*Zhu et al., 2019*), `--paired-col` / `--covariate-cols` rank guard, MyGene.info v3 symbol mapping, Volcano & MA plots. |
| **1.4** | `04_target_prioritization.py` | Local compressed human Swiss-Prot cache (`data/cache/`), strict topology tiers (Tier 1 TM+EC/GPI, Tier 2 SP-Secreted, Excluded Tier 3), bounded Composite Priority Score, `--vaccine-context` (`cancer_taa`, `senolytic`, `host_surfaceome`), unmapped DEG biotype audit, and FASTAs. |
| **1.5** | `05_pathway_enrichment.py` | Expressed-gene-background ORA (Fisher's Exact + BH-FDR) across `GO:BP`, `GO:MF`, `GO:CC`, `KEGG`, and `Reactome` via official g:Profiler REST API (*Kolberg et al., 2023*) + 300 DPI + SVG bubble plots. |
| **State** | `run_state.py` / `stage1_utils.py` | Persistent atomic `run_state.json`, `RUN_PROGRESS.md`, `execution_telemetry` + SHA-256 `config_hash` staleness propagation, and `stage1_handoff.json`. |
| **Lit** | `literature_grounding.py` | Live NCBI E-utilities + Europe PMC grounding (`--stage stage1\|stage2\|all`), gene-symbol disambiguation, `cache/literature/` JSON cache, `figure_captions` & `summary.md` sync. |
| **UI 1** | `report_builder.py` | Compiles Stage 1 into self-contained `reports/pipeline_report.html` (Tab 0 Overview, Global Warnings Rollup, Flagged Outlier Diagnostics, Verified Literature Citations, sortable/downloadable tables, lightbox, print-to-PDF) and emits `stage1_handoff.json`. |

---

## Stage 2 Pipeline Overview (`All 16 Steps: 2.1a – 2.9`)

| Step | Script | Peer-Reviewed Methods & Outputs |
| :--- | :--- | :--- |
| **2.1a** | `06_ectodomain_extraction.py` | UniProtKB topology parsing, signal peptide/TM filtering, extracellular ectodomain slicing, and N-linked glycosylation (`N-X-S/T`) shielding annotation. |
| **2.1b** | `07_vital_tissue_safety.py` | Official Human Protein Atlas (HPA) + GTEx consensus vital-tissue (`Heart`, `Brain Cortex`, `Liver`, `Kidney`, `Lung`, `Bone Marrow`) & blood/immune-cell nTPM safety audit and heatmap. |
| **2.1c** | `08_antigen_screening.py` | Parent ectodomain antigenicity (Kolaskar & Tongaonkar 1990), allergenicity (AlgPred 2.0 / FAO/WHO Codex vs. UniProt `KW-0020`), toxin screening (`KW-0800`), plus optional external-server ingestion (`--external-scores-csv`). |
| **2.1d** | `08b_target_evidence_curation.py` | Automated target evidence dossier combining UniProtKB functional annotations + live Europe PMC literature mining into a 3-tier confidence stratification (`Tier 1`, `Tier 2`, `Tier 3`) and curated priority FASTA. |
| **2.2a** | `09_epitope_prediction.py` | Official IEDB Next-Generation API: MHC-I (`netmhcpan_el`, 27 reference alleles) & MHC-II (`netmhciipan_el`, 27 alleles) predictions plus BepiPred-3.0 linear B-cell epitopes (resumable per-protein cache). |
| **2.2b** | `10_epitope_screening.py` | 4-gate safety & antigenicity screening (allergenicity, toxicity, parent-excluded human proteome 9-mer mimicry, antigenicity) plus IFN-$\gamma$ Th1 scoring, proteasome/TAP processing readiness, and N-glyc overlap audit. |
| **2.2c** | `11_epitope_shortlisting.py` | Adaptive antigen-balanced epitope shortlisting across MHC-I, MHC-II, and Linear B-cell classes with within-class non-overlap, master CSV/FASTA export, and external score merging (`--external-scores-csv`). |
| **2.2d** | `12_population_coverage.py` | Official IEDB Population Coverage API across World & 16 regional populations (`Class I`, `Class II`, `Combined` coverage, `Average Hit`, `PC90`) plus per-allele contribution breakdown. |
| **2.3** | `13_construct_assembly.py` | Modular MESV construct assembly combining adjuvants (`hBD-3`, `50S L7/L12`, `hBD-2`), universal PADRE helper epitope, and `EAAAK`/`AAY`/`GPGPG`/`KK` linkers with junctional neo-peptide/self-mimicry audit. |
| **2.4** | `14_construct_evaluation.py` | Two-gate construct evaluation (Allergen/Toxin/Antigenicity Gate 1 + ExPASy ProtParam Instability Index, Aliphatic Index, GRAVY, MW, pI, and recombinant solubility Gate 2) with external score ingestion. |
| **2.5** | `15_structure_validation.py` | 3D structure validation (AlphaFold/ColabFold `.zip`/`.pdb` ingestion; optional `15b_structure_refinement.py`): 4-region Ramachandran plot, DSSP/dihedral secondary structure, ElliPro-style discontinuous B-cell patches, disulfide scan, and sequence-proportional construct map. |
| **2.6** | `16_molecular_docking.py` | TLR4/MD-2 (`4G8A`) receptor–vaccine docking analysis: length-integrity gate, chemically valid donor–acceptor H-bonds & heavy-atom clashes, BSA (`ShrakeRupley`), PRODIGY-style $\Delta G$ / $K_d$, and PyMOL ray-traced 2-panel 3D cartoon with collision-free callout pills. |
| **2.6b** | `16b_nma_dynamics.py` | Local CPU Anisotropic Network Model (ANM) Normal Mode Analysis (6-panel iMODS-equivalent: deformability, calibrated B-factors, eigenvalues, mode variance, DCCM, elastic network) + one-click Google Colab T4 GPU OpenMM MD notebook export. |
| **2.7** | `17_codon_optimization.py` | *E. coli* K-12 codon optimization using a fair uniform synonymous baseline (`CAI`, `GC%`), sliding-window profiles, 5' mRNA folding $\Delta G$, and zero internal cloning-site/RBS conflict verification. |
| **2.8** | `18_insilico_cloning.py` | Sequence-level `pET-28a(+)` (`NcoI` / `XhoI`) in-silico cloning with ORF & promoter-strand verification, SnapGene `.gb` export, PCR primer design, circular plasmid map, and virtual 1% agarose digest gel. |
| **2.9** | `19_immune_simulation.py` | Two-phase interactive C-ImmSim immune simulation (`--prepare-simulation` with hyper-permissive HLA allele guard -> deterministic PDF curve digitization of Peak & Day-350 `Ag`, `IgM`, `IgG1`, `IgG2`, `BMem`, `TH1`, `TH2`, `IFN-g`, `IL-2`, and `Th1/Th2` ratio). |
| **Ext** | `fetch_external_screening.py` | Batch HTTP verifier querying **AllerCatPro 2.0** and **IEDB Next-Gen Class-I Immunogenicity** for Steps `2.1c`, `2.2c`, and `2.4` external score CSVs. |
| **Gate** | `stage2_gate_renderer.py` | Deterministic Stage 2 gate Markdown renderer with strict arithmetic consistency assertions across `step2_1c`–`step2_9`. |
| **UI 2** | `stage2_report_builder.py` | Compiles Stage 2 into self-contained `reports/stage2_mesv_report.html` (Tab 0 Overview, Global Warnings Rollup, Verified Literature Citations, embedded `3Dmol.js` viewers on Tabs `2.5` & `2.6`, sortable/downloadable tables, lightbox, print-to-PDF). |

---

## Standardized Run Directory Architecture

Every run is organized under `--run-dir` (e.g., `results/GSE50760_run/`) with standardized subdirectories:

```text
results/<run_name>/
├── data/          # Raw NCBI GEO matrices, HPA/GTEx/UniProt caches, or user inputs
├── tables/        # Cleaned counts, DEGs, surface targets, ectodomains, epitopes, cloning & immune CSVs
├── sequences/     # Filtered ectodomain, screened epitope, construct & optimized CDS FASTAs
├── structures/    # 3D PDB models, docked complexes, PyMOL .pml scripts & Colab MD notebooks
├── cloning/       # SnapGene-compatible recombinant pET-28a(+) GenBank (.gb) & FASTA
├── immune_sim/    # C-ImmSim FASTA inputs, submission guides & ingested simulation reports
├── figures/       # 300 DPI publication PNGs + editable vector SVGs + shared captions.json
├── metrics/       # Deterministic step*_metrics.json + 3-section step*_summary.md
├── cache/         # Fault-tolerant API checkpoints (step2_2a/, literature/ PMID caches)
└── reports/       # Offline interactive dashboards: pipeline_report.html & stage2_mesv_report.html
```

---

## Network Access, Scope & Data Privacy

- **Host-Derived Two-Vaccine Scope:** Stage 1 supports strictly **Cancer TAA** (`cancer_taa`) and **Senolytic** (`senolytic`) host-derived human bulk RNA-seq vaccine workflows (plus `host_surfaceome` fallback). Viral/bacterial/parasitic pathogen vaccines are out of scope.
- **Stage 1 External Endpoints:** Stage 1 communicates only with public reference APIs: **NCBI GEO / E-utilities** (`ftp.ncbi.nlm.nih.gov`, `eutils.ncbi.nlm.nih.gov`), **MyGene.info** (`mygene.info`), **UniProtKB** (`rest.uniprot.org`), **g:Profiler** (`biit.cs.ut.ee`), and **Europe PMC** (`www.ebi.ac.uk`).
- **Local-Only Expression Processing & Proteome Cache:** Private raw count matrices and sample metadata are processed **100% locally** and are never uploaded to external servers. Only public gene IDs/symbols (and optional gene/disease literature queries) are sent to annotation endpoints, while reviewed human Swiss-Prot annotations are cached locally under `data/cache/`.

---

## Example Plain-Language Prompts

- **Mode A — Stage 1 Only (Bulk RNA-Seq & Surfaceome Discovery):**
  > *"Fetch NCBI GEO dataset `GSE52778`, clean and align counts, run PCA and correlation QC, perform batch-adjusted PyDESeq2 (`Dexamethasone` vs `Untreated`), prioritize UniProt surfaceome targets, run GO/KEGG/Reactome enrichment, ground citations with `literature_grounding.py`, and build the Stage 1 HTML dashboard."*
- **Mode B — Mode B Direct FASTA (Stage 2 MESV Design Only):**
  > *"Here is my human target protein FASTA `targets.fasta`. Skip Stage 1 and run the complete Stage 2 MESV pipeline from ectodomain extraction (Step 2.1a) through C-ImmSim preparation (Step 2.9), then build `stage2_mesv_report.html`."*
- **Mode C — Full End-to-End (Stage 1 -> Stage 2):**
  > *"Download `GSE50760`, compare `primary colorectal cancer` vs `normal-looking surrounding colonic epithelium` controlling for `patient_id`, prioritize safe cell-membrane/surfaceome targets into Stage 2, run live AllerCatPro 2.0 + IEDB external verification, assemble and evaluate MESV constructs, validate 3D structure and TLR4/MD-2 docking + ANM dynamics, clone into `pET-28a(+)`, ground all Stage 1 + Stage 2 citations, and generate both HTML dashboards."*

---

## Repository Structure

```text
├── .gitignore                             # Excludes .venv/, __pycache__/, results/, local notes & test seqs
├── README.md                              # Documentation, quick install & pipeline guide
├── SKILL.md                               # Agent execution, consent gates & zero-hallucination protocol
├── requirements.txt                       # Pure-Python dependencies (zero R)
├── assets/
│   └── 3Dmol-min.js                       # Offline-inlined 3Dmol.js library for Tabs 2.5 & 2.6
├── data/
│   ├── cache/                             # Local compressed Swiss-Prot human proteome cache (gitignored)
│   └── vectors/
│       └── pET28a.fasta                   # Canonical pET-28a(+) cloning vector sequence
├── docs/
│   ├── BLUEPRINT.md.txt                   # Pipeline architectural blueprint
│   ├── Dataset for MESV pipline.txt       # Benchmark dataset notes
│   └── mesv-bio-skill-pipline.txt         # Stage 2 design notes
├── scripts/
│   ├── setup_env.py                       # Automated Python 3.10-3.12 .venv bootstrapper
│   ├── stage1_utils.py                    # Shared Stage 1 telemetry, SHA-256 config_hash & manifest utils
│   ├── run_state.py                       # Atomic run_state.json, RUN_PROGRESS.md & stage1_handoff.json
│   ├── literature_grounding.py            # Live NCBI E-utilities & Europe PMC PMID grounding
│   ├── fetch_external_screening.py        # Batch AllerCatPro 2.0 & IEDB Class-I immunogenicity fetcher
│   ├── report_builder.py                  # Stage 1 offline interactive dashboard (pipeline_report.html)
│   ├── stage2_gate_renderer.py            # Deterministic Stage 2 gate Markdown & arithmetic auditor
│   ├── stage2_report_builder.py           # Stage 2 offline interactive dashboard (stage2_mesv_report.html)
│   ├── 00_fetch_geo.py                    # Step 0.0: Multi-species NCBI GEO fetcher + pairing detection
│   ├── 01_ingest_clean.py                 # Step 1.1: Ingestion, edgeR::filterByExpr & cleaning
│   ├── 02_exploratory_qc.py               # Step 1.2: log2(CPM+1), PCA, heatmap & outlier diagnostics
│   ├── 03_differential_expression.py      # Step 1.3: PyDESeq2 NB-GLM + apeGLM LFC shrink + Volcano/MA
│   ├── 04_target_prioritization.py        # Step 1.4: Topology-aware surfaceome tiers, priority & FASTAs
│   ├── 05_pathway_enrichment.py           # Step 1.5: g:Profiler GO/KEGG/Reactome ORA + dotplots
│   ├── 06_ectodomain_extraction.py        # Step 2.1a: UniProt topology & ectodomain extraction
│   ├── 07_vital_tissue_safety.py          # Step 2.1b: HPA + GTEx vital-tissue safety audit
│   ├── 08_antigen_screening.py            # Step 2.1c: Antigenicity, allergenicity & toxicity screening
│   ├── 08b_target_evidence_curation.py    # Step 2.1d: UniProt + Europe PMC 3-tier evidence dossier
│   ├── 09_epitope_prediction.py           # Step 2.2a: IEDB Next-Gen MHC-I/II + BepiPred-3.0
│   ├── 10_epitope_screening.py            # Step 2.2b: 4-gate safety + IFN-gamma/TAP/N-glyc audit
│   ├── 11_epitope_shortlisting.py         # Step 2.2c: Adaptive antigen-balanced shortlisting
│   ├── 12_population_coverage.py          # Step 2.2d: IEDB global/regional HLA population coverage
│   ├── 13_construct_assembly.py           # Step 2.3: Modular MESV assembly & junctional audit
│   ├── 14_construct_evaluation.py         # Step 2.4: Two-gate construct safety & ProtParam evaluation
│   ├── 15_structure_validation.py         # Step 2.5: Ramachandran, B-cell patches, disulfide scan
│   ├── 15b_structure_refinement.py        # Step 2.5b: Optional 3D structure refinement & validation
│   ├── 16_molecular_docking.py            # Step 2.6: TLR4/MD-2 docking, PRODIGY & PyMOL 3D figure
│   ├── 16b_nma_dynamics.py                # Step 2.6b: CPU ANM normal modes + Colab OpenMM MD notebook
│   ├── 17_codon_optimization.py           # Step 2.7: E. coli K-12 CAI, GC & 5' mRNA folding
│   ├── 18_insilico_cloning.py             # Step 2.8: pET-28a(+) cloning, primers & virtual gel
│   └── 19_immune_simulation.py            # Step 2.9: C-ImmSim prep & PDF curve digitization
└── tests/
    ├── test_09_epitope_prediction.py      # Unit tests for Step 2.2a epitope prediction
    └── test_stage1_upgrade.py             # Regression tests for Stage 1 upgrades & orchestration
```
