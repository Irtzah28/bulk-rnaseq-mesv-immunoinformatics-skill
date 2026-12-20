# `bulk-rnaseq-mesv-immunoinformatics-skill` (v2)

A **100% pure-Python, zero-R** modular immunoinformatics agent skill and end-to-end discovery pipeline covering:

1. **Stage 1 — Multi-Species Bulk RNA-Seq & Surfaceome Discovery** (`Steps 0.0 – 1.5`): NCBI GEO fetch -> cleaning & `edgeR::filterByExpr` -> PCA/outlier QC -> `PyDESeq2` + apeGLM shrinkage -> UniProtKB Swiss-Prot topology-aware surfaceome -> GO/KEGG/Reactome ORA.
2. **Stage 2 — Multi-Epitope Subunit Vaccine (MESV) Design & Structural/Immune Validation** (`Steps 2.1a – 2.9` + optional `2.5b`, 17 tracked entries in `run_state.json`): ectodomain extraction -> 9-organ vital + pan-somatic HPA safety -> external-server antigen/allergen/toxin screening -> `TITLE/ABSTRACT` literature curation -> IEDB epitope prediction & 4-gate screening -> locus-separated HLA shortlisting & AFND population coverage -> compact `<= 400 aa` construct assembly & evaluation -> zero-key 3D validation -> TLR4/MD-2 docking -> CPU ANM NMA & Colab MD -> harmonized *E. coli* codon optimization -> `pET-28a(+)` in-silico cloning -> C-ImmSim immune simulation.

---

## Key v2 Highlights

- **Zero-Key Researcher-Driven External Server Architecture (`ARCH-V2-01` & `ENG-V2-16`):**
  - **Screening (`2.1c`, `2.2b`, `2.4`):** Default mode exports clean `.fasta` files + CSV return sheets with a `tools_used` provenance column, pauses at `AWAITING_EXTERNAL_SCREENING` (`run_state = AWAITING_USER_GATE`), and ingests completed peer-reviewed server outputs (e.g., VaxiJen v2.0, AllerTOP v2.0, AlgPred 2.0, ToxinPred 2.0/3.0, Protein-Sol) via `--ingest-screening` / `--external-scores`. Local allergen/toxin/Kolaskar–Tongaonkar heuristics run only under explicit `--local-prescreen-only` (stamped as preliminary, non-publication).
  - **3D Folding (`2.5`):** Default mode exports `structures/step2_5_for_3d_server.fasta` + `structures/step2_5_af3_input.json`, prints the full lead construct FASTA verbatim, and pauses at `AWAITING_EXTERNAL_STRUCTURE` (`AWAITING_USER_GATE`). Open-license servers (**ColabFold**, **Boltz-1/2**, **Chai-1**) permit downstream docking; **AlphaFold 3 Server** sets `docking_permitted=False`. Passing `--structure-file <archive.zip>` automatically extracts into `structures/extracted_model/`, prefers `relaxed` over `unrelaxed` and `rank_001` / `model_0`, auto-detects `structure_source`, and verifies exact residue count & sequence match.
- **Scientific & Engineering Guards:**
  - **Topology & Safety (`2.1a`, `2.1b`, `2.1d`):** GPI-anchored ectodomain rescue, **9-organ** vital-tissue panel (including `skeletal muscle` and `retina`) + pan-somatic HPA safety gate, and `TITLE/ABSTRACT` literature curation with sensory/olfactory guards and `--include-caution` control.
  - **Epitopes & Coverage (`2.2a`–`2.2d`):** BepiPred-3.0 peak windowing + `sha256` per-protein caching, class-specific ranking (B-cell-only Kolaskar–Tongaonkar, Calis 2013 P4–P8 for CTL), parent-excluded near-self mimicry accounting, N-glyc motif penalty, and locus-separated Bui et al. HLA proxy paired with official IEDB AFND population coverage.
  - **Constructs (`2.3`, `2.4`):** Compact 3-adjuvant default panel (**`hBD-3`**, **`50S_L7_L12`**, **`RS09`**), `hBD-3` (`P81534`) *E. coli* expression caveats (6 Cysteines / bactericidal risk), `merged_epitope_audit` & `residual_penalty_breakdown`, automatic initiator `M` prepending (and ProtParam `M + seq` half-life handling), and unpaired/high-Cys developability penalties (`-0.10` when `total_cys >= 8` or `unpaired_cys >= 4`).
  - **Structure, Docking & Dynamics (`2.5`, `2.6`, `2.6b`):** Domain-split `adjuvant_mean_plddt` vs `epitope_core_mean_plddt`, 4-tier fold QC (`pLDDT >= 70` / `PAE < 10 A` restricted patches & disulfides; `INVALIDATED_BY_LOW_CONFIDENCE_FOLD` flagging), non-short-circuit license+fold docking gates with opt-in `--exploratory-override` (`EXPLORATORY_NOT_FOR_PUBLICATION`), non-colliding ligand chain `L`, uppercase PDB ID casing, 3-tier construct identity resolver, dynamic truncation failure (`> 10%`), clash reliability stamping (`UNREFINED_CLASH_ESTIMATE`), adjuvant engagement & blind-pose warnings, `--render-mode {fast,publication}` PyMOL timings, per-chain B-factor variance filtering, and chain-break (`CA-CA > 4.2 A`) + Step 2.6 clash propagation in ANM NMA.
  - **Cloning & Immune Sim (`2.7`, `2.8`, `2.9`):** Unified `w < 0.20` rare-codon fraction with tandem cluster breaker, synonymous homopolymer breaker (`>= 6` nt), harmonized `45.0–58.0%` GC target + 54-nt 5' GC window, Biopython `SeqIO.write` circular GenBank output (zero `GenBank/Scanner.py` warnings), and C-ImmSim `SIM_HORIZON_MISMATCH` guard with `end_of_run` / `actual_sim_steps` / `simulated_days` metrics (`day350` populated only when `simulated_days >= 340`) + `hla_panel_mismatch` metadata.
- **Governance, Telemetry & Offline Dashboards:**
  - Canonical [`scripts/stage2_schema.py`](scripts/stage2_schema.py) attaches `elapsed_seconds`, `execution_telemetry`, and failure metrics across Stage 2.
  - [`scripts/run_state.py`](scripts/run_state.py) tracks atomic step states and staleness propagation across Stage 1 and **all 17 Stage 2 entries** (`step2_1a`–`step2_9` + `stage2_report`).
  - [`scripts/stage2_gate_renderer.py`](scripts/stage2_gate_renderer.py) renders deterministic, arithmetic-verified human-in-the-loop checkpoints.
  - Dual self-contained HTML dashboards ([`pipeline_report.html`](scripts/report_builder.py) and [`stage2_mesv_report.html`](scripts/stage2_report_builder.py)) with embedded offline [`3Dmol.js`](assets/3Dmol-min.js) viewers and live verified PubMed/Europe PMC citations ([`scripts/literature_grounding.py`](scripts/literature_grounding.py)).

---

## Installation & Setup

### Option 1 — Universal Agent Skills CLI (Recommended for AI Agents)

```bash
npx skills add Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill
```

Works with **Claude Code**, **Google Antigravity**, **Cursor**, **Codex CLI**, **Gemini CLI**, and **VS Code** (Copilot / Cline / Roo). After installing, ask the agent to bootstrap the environment with `python scripts/setup_env.py`.

### Option 2 — Local `.venv` Setup (Standalone CLI)

```bash
git clone https://github.com/Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill.git
cd bulk-rnaseq-mesv-immunoinformatics-skill

# Option A: Automated environment bootstrapper (Python 3.10-3.12)
python scripts/setup_env.py

# Option B: Manual venv + pip install
python -m venv .venv
# Windows:
.venv\Scripts\python.exe -m pip install -r requirements.txt
# Linux/macOS:
# .venv/bin/python -m pip install -r requirements.txt
```

Core dependencies declared in [`requirements.txt`](requirements.txt): `pandas>=2.0.0`, `numpy>=1.24.0`, `matplotlib>=3.7.0`, `requests>=2.31.0`, `pydeseq2>=0.4.11`, `biopython>=1.83`, `pymupdf>=1.24.0` (required for C-ImmSim PDF report & embedded chart parsing in Step `2.9`), and `pymol-open-source-whl==3.2.0.3` (headless 3D cartoon rendering in Step `2.6`).

*(In the commands below, substitute `.venv/bin/python` for `.venv\Scripts\python.exe` on Linux/macOS.)*

---

## Modular 3-Mode Execution

- **Mode A — Bulk RNA-Seq Only (Stage 1):** Run `00`–`05` (or any single step) and refresh `reports/pipeline_report.html`.
- **Mode B — Direct MESV Design (Stage 2 Only):** Skip Stage 1 and pass custom protein FASTAs or UniProt IDs directly into `06_ectodomain_extraction.py`.
- **Mode C — End-to-End (Stage 1 -> Stage 2):** Run Stage 1 through Step `1.4`/`1.5` and hand off `tables/step1_4_target_proteins.fasta` into Stage 2.

---

## Stage 1 Pipeline Map (`Steps 0.0 – 1.5`)

| Step | Script | Key Method / Current Default |
| :--- | :--- | :--- |
| **0.0** | [`00_fetch_geo.py`](scripts/00_fetch_geo.py) | Multi-species NCBI GEO Series Matrix & raw counts fetch (multi-platform merge, pairing detection, `run_manifest.json`). |
| **1.1** | [`01_ingest_clean.py`](scripts/01_ingest_clean.py) | Dynamic ingestion, native multi-arm group mapping (`--group-map-json`), group-aware `edgeR::filterByExpr`, `--dry-run`. |
| **1.2** | [`02_exploratory_qc.py`](scripts/02_exploratory_qc.py) | `log2(CPM+1)`, SVD PCA with covariate $R^2$, separated `median_r`/`min_r`, within-group MAD outlier diagnostics. |
| **1.3** | [`03_differential_expression.py`](scripts/03_differential_expression.py) | `PyDESeq2` NB-GLM + apeGLM LFC shrinkage, pairing/rank guard, biotype audit, MyGene.info v3 mapping, Volcano/MA plots. |
| **1.4** | [`04_target_prioritization.py`](scripts/04_target_prioritization.py) | Cached Swiss-Prot human proteome (`data/cache/`), Tier 1 (TM+EC/GPI) / Tier 2 (SP-Secreted) / Excluded Tier 3, `--vaccine-context` (`cancer_taa`, `senolytic`, `host_surfaceome`). |
| **1.5** | [`05_pathway_enrichment.py`](scripts/05_pathway_enrichment.py) | Expressed-gene-background ORA (`GO:BP`, `GO:MF`, `GO:CC`, `KEGG`, `Reactome`) via g:Profiler REST API. |
| **UI 1** | [`report_builder.py`](scripts/report_builder.py) | Builds self-contained `reports/pipeline_report.html` and writes `stage1_handoff.json`. |

---

## Stage 2 Pipeline Map (`Steps 2.1a – 2.9` + Optional `2.5b`)

| Step | Script | Key Method / Current Default |
| :--- | :--- | :--- |
| **2.1a** | [`06_ectodomain_extraction.py`](scripts/06_ectodomain_extraction.py) | UniProtKB topology parsing, signal/TM filtering, GPI-anchored rescue, independent extracellular segments & N-glyc annotation. |
| **2.1b** | [`07_vital_tissue_safety.py`](scripts/07_vital_tissue_safety.py) | HPA + GTEx consensus **9-organ** vital-tissue (`skeletal muscle`, `retina`, etc.), pan-somatic, and healthy immune-cell nTPM audit. |
| **2.1c** | [`08_antigen_screening.py`](scripts/08_antigen_screening.py) | **Default (`ARCH-V2-01`):** exports FASTA + CSV return sheet (`AWAITING_EXTERNAL_SCREENING`) -> ingest via `--ingest-screening` (`--local-prescreen-only` non-publication). |
| **2.1d** | [`08b_target_evidence_curation.py`](scripts/08b_target_evidence_curation.py) | UniProtKB + live Europe PMC/PubMed `TITLE/ABSTRACT` curation, sensory/olfactory guards, `--include-caution`, mandatory hard gate. |
| **2.2a** | [`09_epitope_prediction.py`](scripts/09_epitope_prediction.py) | Official IEDB Next-Gen API (`netmhcpan_el`, `netmhciipan_el`, BepiPred-3.0 peak windowing) with `sha256`-keyed per-protein cache. |
| **2.2b** | [`10_epitope_screening.py`](scripts/10_epitope_screening.py) | **Default (`ARCH-V2-01`):** external CSV for Gates 1/2/4 + local Gate 3 parent-excluded 9-mer exact/near-self check; class-specific ranking (KT B-cell-only, Calis P4–P8 CTL). |
| **2.2c** | [`11_epitope_shortlisting.py`](scripts/11_epitope_shortlisting.py) | Adaptive antigen-balanced non-overlapping shortlisting, N-glyc motif penalty, locus-separated Bui et al. HLA proxy. |
| **2.2d** | [`12_population_coverage.py`](scripts/12_population_coverage.py) | Official IEDB AFND Population Coverage API (World + 16 regions, Class I/II/Combined, Average Hit, PC90). |
| **2.3** | [`13_construct_assembly.py`](scripts/13_construct_assembly.py) | Compact `<= 400 aa` assembly (`merged_consensus` default), 3-adjuvant panel (`hBD-3`, `50S_L7_L12`, `RS09`), initiator `M`, `hBD-3` caveat, junction optimizer & penalty breakdown. |
| **2.4** | [`14_construct_evaluation.py`](scripts/14_construct_evaluation.py) | Local ProtParam (`M + seq` half-life), unpaired Cys audit (`-0.10` penalty), `local_solubility_proxy`; **default (`ARCH-V2-01`):** external screening export -> `--ingest-screening` (`--local-prescreen-only` non-publication). |
| **2.5** | [`15_structure_validation.py`](scripts/15_structure_validation.py) | **Default (`ENG-V2-16`):** exports FASTA + AF3 JSON (`AWAITING_EXTERNAL_STRUCTURE`); `--structure-file <path.zip>` auto-extracts & validates ColabFold/Boltz-1/2/Chai-1 (AF3 sets `docking_permitted=False`). 4-region Ramachandran, domain-split pLDDT, 4-tier fold QC. |
| **2.5b** | [`15b_structure_refinement.py`](scripts/15b_structure_refinement.py) | Optional GalaxyRefine ingestion with CA-RMSD & before/after Ramachandran comparison. |
| **2.6** | [`16_molecular_docking.py`](scripts/16_molecular_docking.py) | Receptor–vaccine docking (ClusPro 2.0, HDOCK, HADDOCK 2.4, Boltz-1/2, Chai-1): non-colliding chain `L`, uppercase PDB IDs, 3-tier construct resolver, truncation & clash reliability gates, `--exploratory-override`, `--render-mode {fast,publication}`. |
| **2.6b** | [`16b_nma_dynamics.py`](scripts/16b_nma_dynamics.py) | Pure-Python CPU ANM NMA (per-chain B-factor variance filter, chain-break & RMSF warnings, Step 2.6 clash propagation) + Colab T4 OpenMM MD notebook export. |
| **2.7** | [`17_codon_optimization.py`](scripts/17_codon_optimization.py) | Harmonized *E. coli* K-12 optimization (`CAI 0.80–0.92`, `GC 45.0–58.0%`, 54-nt 5' GC window, unified `w < 0.20` rare-codon cluster & homopolymer breakers, `5' mRNA ΔG`). |
| **2.8** | [`18_insilico_cloning.py`](scripts/18_insilico_cloning.py) | Authentic sequence-level `pET-28a(+)` cloning (NcoI residue-2 guard, ORF/strand checks, primers, virtual gel) + Biopython `SeqIO.write` circular GenBank export. |
| **2.9** | [`19_immune_simulation.py`](scripts/19_immune_simulation.py) | Two-phase C-ImmSim workflow (`--prepare-simulation` -> `--ingest-results <path>`), `SIM_HORIZON_MISMATCH` guard, `end_of_run`/`actual_sim_steps`/`simulated_days`, `hla_panel_mismatch`, `TReg`/`IL-10`/`TGF-b` extraction. |
| **UI 2** | [`stage2_report_builder.py`](scripts/stage2_report_builder.py) | Builds self-contained `reports/stage2_mesv_report.html` with embedded `3Dmol.js` viewers and literature citations. |

### Shared Infrastructure & Governance

| Script | Role |
| :--- | :--- |
| [`setup_env.py`](scripts/setup_env.py) | Automated Python 3.10–3.12 `.venv` bootstrapper and wheel-safe dependency check. |
| [`stage1_utils.py`](scripts/stage1_utils.py) | Stage 1 telemetry, SHA-256 `config_hash`, and atomic JSON/text helpers. |
| [`stage2_schema.py`](scripts/stage2_schema.py) | Canonical Stage 2 filenames, keys, `attach_stage2_telemetry`, and `write_stage2_failure_metrics`. |
| [`run_state.py`](scripts/run_state.py) | Atomic `run_state.json`, `RUN_PROGRESS.md`, staleness propagation, and `stage1_handoff.json`. |
| [`stage2_gate_renderer.py`](scripts/stage2_gate_renderer.py) | Deterministic human-in-the-loop gate Markdown renderer with arithmetic consistency assertions. |
| [`literature_grounding.py`](scripts/literature_grounding.py) | Live NCBI E-utilities & Europe PMC PMID grounding with local JSON cache. |
| [`fetch_external_screening.py`](scripts/fetch_external_screening.py) | Optional batch external screening helper (AllerCatPro 2.0 / IEDB Class-I immunogenicity). |

---

## Quick-Start Examples

```bash
# Stage 1 example (GEO fetch -> ingestion -> dashboard)
.venv\Scripts\python.exe scripts/00_fetch_geo.py --gse GSE52778 --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/01_ingest_clean.py --counts results/GSE52778_run/data/GSE52778_raw_counts.tsv --metadata results/GSE52778_run/data/GSE52778_metadata.csv --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/report_builder.py --run-dir results/GSE52778_run

# Stage 2 external screening export -> researcher return CSV -> ingest (e.g. Step 2.4)
.venv\Scripts\python.exe scripts/14_construct_evaluation.py --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/14_construct_evaluation.py --run-dir results/GSE52778_run --ingest-screening results/GSE52778_run/tables/step2_4_external_template.csv

# Stage 2 zero-key 3D folding export -> native .zip auto-extract & validation (Step 2.5)
.venv\Scripts\python.exe scripts/15_structure_validation.py --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/15_structure_validation.py --run-dir results/GSE52778_run --structure-file path/to/colabfold_result.zip

# Check compact run status & render deterministic gate summary
.venv\Scripts\python.exe scripts/run_state.py --run-dir results/GSE52778_run --status
.venv\Scripts\python.exe scripts/stage2_gate_renderer.py --run-dir results/GSE52778_run --gate step2_1d
```

---

## Standardized Run Directory Layout

```text
results/<run_name>/
├── data/          # Raw GEO matrices, HPA/GTEx/UniProt caches, or user inputs
├── tables/        # CSV/TSV outputs for DEGs, ectodomains, epitopes, templates, cloning & immune metrics
├── sequences/     # Ectodomain, epitope, external-server, construct & optimized CDS FASTAs
├── structures/    # 3D models, extracted_model/, docked complexes & PyMOL .pml scripts
├── dynamics/      # Google Colab T4 GPU OpenMM MD notebook (step2_6b_openmm_colab.ipynb)
├── cloning/       # Circular GenBank (.gb) via Biopython SeqIO & recombinant plasmid FASTA
├── immune_sim/    # C-ImmSim FASTA inputs, submission guides & archived PDF reports
├── figures/       # 300 DPI PNGs + editable vector SVGs + shared captions.json
├── metrics/       # Deterministic step*_metrics.json + 3-section step*_summary.md
├── cache/         # Per-step API checkpoints (step2_2a/, literature/)
└── reports/       # Offline HTML dashboards: pipeline_report.html & stage2_mesv_report.html
```

---

## Scope, Privacy & License Notes

- **Host-Derived Scope:** Stage 1 supports human host-derived **Cancer TAA** (`cancer_taa`) and **Senolytic** (`senolytic`) bulk RNA-seq vaccine workflows (plus `host_surfaceome` fallback). Pathogen vaccines are out of scope.
- **Data Privacy:** Raw count matrices and metadata are processed strictly locally. External web-server submissions (screening, 3D folding, docking, C-ImmSim) are **researcher-driven / consent-gated** with zero silent uploads.
- **Structure Licensing:** AlphaFold 3 Server outputs carry non-commercial terms and automatically set `docking_permitted=False` in Step `2.5`; use open-license predictors (ColabFold, Boltz-1/2, Chai-1) when proceeding to Step `2.6` docking.
