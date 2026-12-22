---
name: mesv-bio-skill
description: "Modular pure-Python bioinformatics framework supporting (1) Standalone Bulk RNA-Seq Transcriptomics (Module 1, Transcriptomic Target Discovery: GEO fetch, cleaning, QC/PCA, PyDESeq2, UniProt annotation/surfaceome, GO/KEGG/Reactome pathway enrichment), (2) Standalone Reverse Vaccinology / MESV Design (Module 2, Multi-Epitope Subunit Vaccine Design: direct from user protein FASTA/UniProt IDs), or (3) Combined End-to-End RNA-Seq to Senolytic/MESV Vaccine Design. Executes deterministically with official API preflight verification, zero hallucination, and separate Module 1 & Module 2 interactive HTML dashboards."
---

# `mesv-bio-skill` — Agent Execution & Authenticity Protocol

## Scope Guardrail (Host-Derived Two-Vaccine Lock)
> This skill is scoped exclusively to host-derived endogenous antigen vaccines (**Cancer TAA** and **Senolytic**) starting from human bulk RNA-seq (with an optional `host_surfaceome` fallback). Viral, bacterial, or parasitic pathogen vaccines require a separate reverse-vaccinology workflow (no host RNA-seq DEG stage, no HPA normal-tissue safety panel, and strict zero-human-homology filtering). If a user requests a pathogen vaccine, stop before running host pipelines, explain the mismatch clearly, and advise using a dedicated pathogen workflow.

## Human-in-the-Loop Contract (Not 100% End-to-End Automation)
This skill is a **researcher-guided decision-support workflow**, not a claim of 100% end-to-end automation. Its designed scope is bulk RNA-seq differential-expression and pathway analysis (**Module 1: Transcriptomic Target Discovery**, Steps 0.0–1.5) feeding host-derived senolytic / cancer-TAA multi-epitope vaccine design (**Module 2: Multi-Epitope Subunit Vaccine Design**, Steps 2.1–2.9). The division of labour is explicit:
- **The agent** runs the deterministic local pipeline, applies the fail-closed gates, exports ready-to-submit input files for external servers (FASTA + CSV templates with exact columns), and ingests/validates the results the researcher returns. Closed gates stay closed: missing external evidence is `NOT_EVALUATED`/awaiting, never a silent PASS, and no external score, structure, docking result or simulation output is ever fabricated.
- **The researcher** provides the study-specific decisions and inputs: dataset and contrast/design, target sign-off, **adjuvant(s) and linker/architecture choices** for construct assembly (a documented default panel exists, but the agent must surface it and let the researcher confirm or replace it with study-appropriate adjuvants/linkers), the **docking receptor** appropriate to the study (the agent must ask/confirm rather than silently assuming one), and submissions to manual/account-gated external servers, returning the raw results to the agent for ingest.
- Before construct assembly (Step 2.3) and docking preparation (Step 2.6), the agent states which adjuvant/linker/receptor inputs it will use and where they came from (researcher-provided vs documented default), so the researcher can supply proper study-related data instead of inheriting silent defaults.

## Module 1 Agent Orchestration Modes & Contracts
- **Persistent Run-State & Context-Efficient Resume:** Check progress via `<PYTHON_EXE> scripts/run_state.py --run-dir <run_dir> --status` (reads compact ~15–25 line `run_state.json` / `RUN_PROGRESS.md` without loading large CSVs).
- **Guided vs. Autopilot Execution (Offer Once After `Step 0.0`):** After `00_fetch_geo.py` completes, summarize detected groups and `candidate_pairing_columns` and ask the user once whether to proceed in **`guided`** mode (pause after each QC/design gate) or **`autopilot`** mode (`run_state.py --set-mode autopilot`, auto-advancing unless a `WARN`/`FAILED`/`STALE` gate triggers). Record explicit overrides with `run_state.py --record-decision`.
- **Pre-Step Brief & Post-Step Evidence-Grounded Debrief:** Before each Module 1 step, state the biological goal, exact inputs, and key parameters; after completion, report exact metrics from `step1_*_metrics.json`, any `warnings`/`fallbacks_used`, and next recommended action.
- **Local-Counts Supersede (S-02):** If Step 0.0 fails closed because NCBI-generated counts are unavailable and the researcher supplies verified local integer counts to Step 1.1, record the provenance explicitly with `run_state.py --supersede-step0-local-counts --counts-source "<file/accession>" --integer-verification "<how integer raw counts were verified>"`. This stamps Step 0.0 `COMPLETED_WITH_WARNINGS` (decision-logged) so a valid run can reach a clean handoff; without recorded provenance the handoff stays `BLOCKED_STALE_OR_FAILED`. Never supersede silently or for unverified/FPKM/TPM input. HTSeq `__`-prefixed summary rows are dropped at Step 1.1 ingest and counted in metrics (S-01).
- **Tier-2 Handoff (S-03):** `stage1_handoff.json` `recommended_fasta` is always the combined Tier 1 + Tier 2 FASTA, in every context including `senolytic` (secreted/SASP targets are biologically central there). Step 2.1a defaults to the combined handoff; a legacy Tier-1-only recommendation is overridden with a loud counted warning, and `--exclude-secreted` is the only, explicit, counted opt-out.
- **Clean Module 1 Handoff (`stage1_handoff.json`):** `report_builder.py` / `run_state.py --write-handoff` exports `vaccine_context`, Tier 1/Tier 2/Excluded Tier 3 counts, and `run_state_status` (refusing `"CLEAN"` if any Module 1 step is `STALE` or `FAILED`).

## Modular 3-Mode Execution Architecture (MANDATORY)
This skill is strictly modular. Detect the user's intent from plain language and execute **only** what is requested—with 100% accuracy and zero unauthorized script modifications:
1. **Mode A — Bulk RNA-Seq Only (Full Module 1 or Any Single Step):** If the user asks for Bulk RNA-Seq analysis (or a specific step like *"clean counts"*, *"run PCA"*, *"find DEGs"*, *"annotate genes"*, *"run GO/KEGG enrichment"*), execute only the requested Module 1 step(s) and refresh the **Module 1 Dashboard** (`pipeline_report.html`).
2. **Mode B — Direct Vaccine / MESV Design (Module 2 Only):** If the user provides protein FASTA sequences or UniProt IDs directly for vaccine/epitope/ectodomain design, **skip Module 1 completely**, start directly at Module 2, and refresh the **Module 2 Dashboard** (`stage2_mesv_report.html`).
3. **Mode C — Combined End-to-End (Module 1 -> Module 2):** If the user asks for Bulk RNA-Seq target discovery followed by Senolytic/MESV vaccine design, run Module 1 through Step 1.4/1.5 (refreshing `pipeline_report.html`) and automatically pass `<run_dir>/tables/step1_4_target_proteins.fasta` into Module 2 (refreshing `stage2_mesv_report.html`).

## Plain-Language Intent Routing (Zero-Friction User Experience)
Users will speak in plain language without naming script files or paths. Automatically map their intent to the locked scripts below and auto-detect the active `<run_dir>` under `results/`:

**Module 1 (Bulk RNA-Seq -> `scripts/report_builder.py` -> `reports/pipeline_report.html`):**
- *"Download / fetch GEO dataset GSE..."* -> **Step 0.0** (`00_fetch_geo.py`)
- *"Clean / filter / align counts and metadata"* -> **Step 1.1** (`01_ingest_clean.py`)
- *"Run QC / PCA / check batch effect or outliers"* -> **Step 1.2** (`02_exploratory_qc.py`)
- *"Run differential expression / find DEGs / PyDESeq2 / Volcano plot"* -> **Step 1.3** (`03_differential_expression.py`)
- *"Annotate DEGs / map to UniProt / find surfaceome targets / export FASTA"* -> **Step 1.4** (`04_target_prioritization.py`)
- *"Run GO/KEGG/Reactome pathway enrichment / functional enrichment"* -> **Step 1.5** (`05_pathway_enrichment.py`)

**Module 2 (Human Host-Target / Senolytic MESV -> `scripts/stage2_report_builder.py` -> `reports/stage2_mesv_report.html`):**
- *"Perform sequence QC / verify membrane topology / extract extracellular ectodomains / check N-linked glycosylation"* -> **Step 2.1a** (`06_ectodomain_extraction.py`)
- *"Check normal tissue expression specificity / vital-organ safety filter / HPA+GTEx safety audit / healthy blood & immune-cell expression"* -> **Step 2.1b** (`07_vital_tissue_safety.py`)
- *"Screen parent ectodomains for antigenicity and allergenicity / rank immunogenic non-allergenic antigens"* -> **Step 2.1c** (`08_antigen_screening.py`)
- *"Curate UniProtKB & Europe PMC/PubMed literature evidence / prioritize top screened antigens"* -> **Step 2.1d** (`08b_target_evidence_curation.py`, optional gate before 2.2a)
- *"Predict MHC-I / CTL, MHC-II / HTL, or linear B-cell epitopes / run epitope prediction"* -> **Step 2.2a** (`09_epitope_prediction.py`)
- *"Screen predicted epitopes for allergenicity, toxicity, human off-target mimicry, and antigenicity"* -> **Step 2.2b** (`10_epitope_screening.py`)
- *"Shortlist final vaccine epitopes / select antigen-balanced epitopes / create master epitope table"* -> **Step 2.2c** (`11_epitope_shortlisting.py`)
- *"Calculate global and regional HLA population coverage / run IEDB population coverage on selected epitopes"* -> **Step 2.2d** (`12_population_coverage.py`)
- *"Assemble multi-epitope subunit vaccine (MESV) construct with linkers and adjuvant / build candidate vaccine constructs / design MESV architecture"* -> **Step 2.3** (`13_construct_assembly.py`)
- *"Evaluate construct safety, allergenicity, toxicity, antigenicity & physicochemical properties / run ProtParam on MESV constructs"* -> **Step 2.4** (`14_construct_evaluation.py`)
- *"Predict or validate 3D structure / convert AlphaFold 3 CIF to PDB / generate Ramachandran plot & pLDDT validation"* -> **Step 2.5** (`15_structure_validation.py`)
- *"Refine 3D vaccine structure / ingest GalaxyRefine model / compare before vs after refinement Ramachandran plot"* -> **Step 2.5b** (`15b_structure_refinement.py`, optional/conditional)
- *"Run receptor-vaccine molecular docking / prepare receptor and vaccine PDBs / analyze docking complex bonds and interface"* -> **Step 2.6** (`16_molecular_docking.py`)
- *"Run normal mode analysis / iMODS / ANM dynamics stability / prepare OpenMM MD Colab notebook"* -> **Step 2.6b** (`16b_nma_dynamics.py`)
- *"Optimize codons / calculate CAI and GC content for E. coli expression / ingest JCat DNA"* -> **Step 2.7** (`17_codon_optimization.py`)
- *"Run in-silico cloning / clone optimized CDS into pET-28a(+) or custom vector / generate recombinant plasmid map"* -> **Step 2.8** (`18_insilico_cloning.py`)
- *"Run C-ImmSim immune simulation / prepare C-ImmSim FASTA & parameters / ingest C-ImmSim graphs or results"* -> **Step 2.9** (`19_immune_simulation.py`)

## Automated Environment & Dependency Resolution (MANDATORY)
**Python requirement: Python 3.12+ (tested on Python 3.12.3 only).** The pinned dependencies (`numpy`, `scipy`, `scikit-learn`, `anndata`, `pydeseq2`) declare `Requires-Python >=3.12` and cannot resolve on Python 3.10/3.11 — do not claim or attempt 3.10/3.11 support with this pin set. If only an older Python is available, say so plainly and ask for a Python 3.12+ interpreter instead of silently loosening pins.
Never fail on missing packages, wheel build errors (e.g., `numcodecs` / `anndata` on Python 3.13–3.15), or ask the user to install C/C++ Build Tools:
1. **Preflight Environment Check:** Before running pipeline steps (or immediately upon any `ImportError` / `pip` build failure), run:
   ```bash
   python scripts/setup_env.py

```

2. **Use Verified Interpreter:** Read `PYTHON_EXE=<path>` from `setup_env.py` output (default `.venv\Scripts\python.exe` on Windows or `.venv/bin/python` on Linux/macOS) and execute **all** subsequent `scripts/*.py` commands with `.venv\Scripts\python.exe` (or `<PYTHON_EXE>`). Never run bare system `python` when `.venv` exists.
3. **Autonomous Package Installation & Dependency Self-Healing:** The agent is authorized and expected to install required Python libraries (such as `pymol-open-source-whl` or `pymol-open-source` for ray-traced 3D cartoon rendering in Step 2.6, or `pymupdf` for C-ImmSim PDF parsing in Step 2.9) directly into `.venv`, lock exact installed versions (`package==version`) into `requirements.txt` without disturbing existing entries, and verify headless execution. If a wheel build, compiler, or dependency conflict occurs, automatically resolve it—switching to prebuilt binary wheels (`--only-binary=:all:`), installing required base build tools, or provisioning an isolated environment (`.venv_3d`, `conda`, or `uv`)—rather than stopping or silently degrading figure/data quality.

## Dynamic External API Preflight, Schema Verification & Canary Protocol (MANDATORY)

Whenever any Module 1 or Module 2 step interacts with an external REST API or web service (**NCBI GEO**, **UniProtKB REST API**, **g:Profiler**, **Human Protein Atlas / GTEx**, **IEDB Next-Generation Tools**, **PDB / AlphaFold**, etc.), the agent MUST act like a senior computational biologist and enforce this 4-step verification protocol:

1. **Use 100% Official Endpoint & Request Schema First:** Always submit requests using the official documented endpoint URL, official `tool_group` / `method` identifiers, and exact parameter keys.
2. **Minimal Canary / Smoke Verification Before Full Batch:** Before submitting multi-protein or large-cohort jobs, verify that the endpoint accepts the payload schema and returns parseable output columns using a lightweight canary check (for example, Step 2.2a runs a 20-aa dummy sequence `>canary_preflight\nACDEFGHIKLMNPQRSTVWY` across `mhci`, `mhcii`, and `bcell_sequence` before submitting real antigens).
3. **Diagnose & Verify Official Schema on Any API Mismatch:** If an external API returns HTTP `400`/`404`/`422`, rejects a `tool_group`/parameter name, or returns `0 parsed rows` due to an upstream response column rename:
* **Never** blindly retry the broken payload in a loop and **never** fabricate or interpolate synthetic biological scores.
* Query the API's official metadata/validation endpoint (e.g., `/api/v1/pipeline/validate` or `/docs/`) or search official API documentation/specifications to verify the exact expected request keys and response column names.
* Test the verified request/response mapping on a single minimal dummy/canary input first to confirm authentic output parsing before running the actual dataset.
* Document any upstream API schema adaptation clearly in `metrics/step*_summary.md` under an execution/provenance note and report it to the user so the deterministic script can be permanently aligned.


4. **Respect Checkpointing, Download Integrity & Polling Limits:** Never reduce scientific resolution (such as changing MHC-II `peptide_shift=1` to `shift=5`) to bypass long API queues. Rely on per-protein checkpointing (`<run_dir>/cache/step*/`), verified `.fasta.gz` database caching in `<run_dir>/data/` with retry/timeout flags (`--refresh-databases`, `--timeout`) rather than ad-hoc edits to deterministic scripts, bounded worker concurrency (`--workers 4`), and adequate polling timeouts (`--max-wait-seconds 2400`).

## Standardized Run Directory Architecture (MANDATORY)

Every run MUST use a single `--run-dir` / `--output-dir` (e.g., `results/GSE52778_run/`) with centralized folders—never create separate per-step subfolders:

* `<run_dir>/data/` — Raw datasets (GEO downloads, HPA consensus cache, UniProtKB allergen/toxin/human proteome caches, or user-provided raw inputs)
* `<run_dir>/tables/` — All processed CSV/TSV/FASTA outputs (prefixed by step)
* `<run_dir>/sequences/` — Deduplicated epitope FASTA outputs (`step2_2a_unique_epitopes.fasta`, `step2_2b_screened_epitopes.fasta`)
* `<run_dir>/figures/` — All 300 DPI publication PNGs + editable vector SVGs (prefixed by step) + shared `captions.json`
* `<run_dir>/metrics/` — All `step*_metrics.json` and `step*_summary.md` files
* `<run_dir>/cache/` — Per-step fault-tolerant API response checkpoints (e.g., `cache/step2_2a/`, `cache/literature/` for NCBI E-utilities & Europe PMC PMID caches)
* `<run_dir>/reports/` — Dedicated offline interactive dashboards:
* `pipeline_report.html` — Module 1 Bulk RNA-Seq dashboard (`scripts/report_builder.py`)
* `stage2_mesv_report.html` — Module 2 Immunoinformatics & MESV dashboard (`scripts/stage2_report_builder.py`)



## Strict Zero-Hallucination & Authenticity Rules (MANDATORY)

1. **Never Edit Deterministic Scripts During Execution:** Execute scripts in `scripts/` via CLI flags only. Do not modify script logic or hardcode paths during a pipeline run.
2. **Never Edit `metrics.json`:** All `<run_dir>/metrics/step*_metrics.json` files are deterministically generated by Python and are the **sole source of truth**.
3. **Universal JSON & Summary Contract:** Every Module 2 `step2_*_metrics.json` MUST contain `"warnings": [...]` (empty list `[]` if none), `"outputs": {"tables": [...], "figures": [...], "figure_captions": {<png_name>: <caption_str>}, ...}`, and a 3-section manuscript summary `<run_dir>/metrics/step*_summary.md` (**`1. Scientific Rationale & Method`**, **`2. Key Deterministic Findings`**, **`3. QC Assessment & Transparency Notes`**) grounded **100% in exact numbers** from `metrics.json` (never invent or extrapolate statistics).
4. **Literature Grounding & Zero-Fabrication PMID Rule (`scripts/literature_grounding.py`):**
   * Both Module 1 (`0.0`–`1.5`) and Module 2 (`2.1a`–`2.9`) support automated live literature grounding via `<PYTHON_EXE> scripts/literature_grounding.py --run-dir <run_dir> --stage all` (querying **NCBI E-utilities `gds`/`pubmed`** and **Europe PMC REST API** with local JSON cache under `cache/literature/` and retry backoff).
   * Short/ambiguous gene symbols (e.g., `FAP` vs. Familial Adenomatous Polyposis) are disambiguated with molecular context (`"gene" OR "protein" OR "expression" OR "mRNA"`), UniProt protein aliases, and exclusion clauses. Only live-verified `PMIDs` actually returned by the APIs are cited; zero-hit queries record `0 hits` transparently.
5. **Mandatory Stage-Specific Dashboard Refresh:**
* After any **Module 1** step (`0.0`–`1.5`), run:
```bash
<PYTHON_EXE> scripts/report_builder.py --run-dir <run_dir>

```


* After any **Module 2** step (`2.1a`–`2.9`), run:
```bash
<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>

```





6. **Fail-Closed Safety Gates (MANDATORY, do not bypass):**
   * **Raw counts only:** Steps 0.0/1.1/1.3 reject non-integer FPKM/TPM/normalized matrices, missing cells, infinities, and negatives (non-zero exit; never silently rounded/imputed). `--allow-non-integer-counts` is an explicit opt-in for fractional estimated counts and stamps outputs non-publication/`WARN`.
   * **Screening ingest (2.1c/2.2b/2.4):** external CSVs must exactly match the exported ID set; verdicts must agree with scores at stated thresholds; blank/contradictory evidence blocks PASS. `--fill-missing-local` fills only missing rows/cells with labelled local methods.
   * **B-cell hits (2.2b):** allergen/toxin matches on Linear-B-cell epitopes FAIL outright (IgE/antibody risk); no CAUTION downgrade. Absent T-cell antigenicity evidence is `NOT_GATED`, never PASS.
   * **Vital-tissue safety (2.1b):** only clean `SAFE` passes by default; caution tiers need explicit `--allow-caution` (stamped `caution_override`); incomplete organ/immune data is `NOT_EVALUATED`, never SAFE.
   * **Docking/NMA identity (2.6/2.6b):** exact sequence identity of vaccine + receptor chains is verified before interface metrics/delta-G; mismatch = `FAIL_IDENTITY_MISMATCH`, exit 2, prior complex preserved; NMA refuses failed Step 2.6 results. PRODIGY delta-G is exploratory.
   * **Exit-code discipline (B-16, all steps):** `0` = PASS/WARN/CONDITIONAL completed; `1` = FAIL/FAILED/error, including zero candidates passing a safety/screening gate, zero genes retained (1.1), zero DEGs at chosen thresholds (1.3), and zero epitopes/constructs/targets (metrics are written first); `2` = validation/identity/input errors where already used; **`3` = AWAITING external/user gate** (export/prepare done, researcher action required). Awaiting exit 3 is **not success**: never proceed downstream from an awaiting step, and never report it as completed. In `set -e`-style sequencing, handle exit 3 as "pause for researcher, then resume with the ingest invocation" — the normal-flow 2.5 export and 2.9 `--prepare-simulation` steps will exit 3 by design. `run_state.py --status` exits 1 if any step is STALE/FAILED, else 3 if any step is AWAITING_USER_GATE, else 0. Report builders exit 2 on missing/corrupt required metrics and 0 with a stale/awaiting/failed banner otherwise; unknown/awaiting/failed statuses are never PASS-badged.

---

## Module 1: Transcriptomic Target Discovery — Bulk RNA-Seq & Surfaceome Prioritisation (LOCKED)

### Step 0.0: Fetch Authentic Multi-Species NCBI GEO Dataset

```bash
<PYTHON_EXE> scripts/00_fetch_geo.py --gse <GSE_ID> --run-dir <run_dir>
```

* **API & Multi-Species Verification:** Queries official NCBI GEO (`ftp.ncbi.nlm.nih.gov`) for `{GSE}_series_matrix.txt.gz` and official NCBI RNA-seq raw count matrices (`GRCh38.p13` / `GRCm39`); extracts `!Sample_organism_ch1`, `!Sample_source_name_ch1`, and `!Sample_characteristics_ch1`; maps 13+ model organisms to `(suggested_taxon_id, suggested_gprofiler_organism)`; detects `candidate_pairing_columns` (`paired_donors` vs `singleton_donors`); writes `run_manifest.json` + `execution_telemetry`; and updates `run_state.json` (`step0_0`).
* **Post-Step:** Inspect `step0_0_metrics.json` (confirm sample groups/covariates, vaccine context `--set-context {cancer_taa,senolytic,host_surfaceome}`, and `guided` vs `autopilot` mode), verify auto-generated 3-section `step0_0_summary.md`, and refresh `pipeline_report.html` via `scripts/report_builder.py`.

### Step 1.1: Dynamic RNA-Seq Ingestion, Group-Aware `edgeR::filterByExpr` & Cleaning

* **Pre-Step 1.1 Multi-Arm Group Mapping Rule:** When multi-arm GEO metadata has `> 2` `treatment` labels, verify a clean binary `condition` mapping with the researcher **first**, then pass `--derived-group-col condition --group-map-json ...` to `01_ingest_clean.py` while keeping `cell_line`/`platform_id` as covariates.

```bash
<PYTHON_EXE> scripts/01_ingest_clean.py \
  --counts <run_dir>/data/<GSE_ID>_raw_counts.tsv \
  --metadata <run_dir>/data/<GSE_ID>_metadata.csv \
  [--group-col <condition_col>] [--derived-group-col <col> --group-map-json <json_or_path>] \
  [--filter-mode edger|fixed] \
  [--filter-col <col> --keep-values "<val1,val2>" | --exclude-values "<val3>"] \
  [--extract-col-from <src_col> --extract-col-name <new_col> --extract-regex "<pattern_with_group>"] \
  --min-count 10 [--min-total-count 15 --large-n 10 --min-prop 0.7 | --min-samples <N>] [--dry-run] --run-dir <run_dir>
```

* **Capabilities & Integrity Checks:** Uses exact Chen et al. (2016) `edgeR::filterByExpr` (`--filter-mode edger` default: `cpm_cutoff = (min_count / median(lib_size)) * 1e6`, `k = n_min` if `n_min <= large_n` else `large_n + (n_min - large_n) * min_prop`, requiring `CPM >= cpm_cutoff` in `>= ceil(k)` samples AND total counts `>= min_total_count`; passing `--min-samples` or `--filter-mode fixed` switches cleanly to fixed count/sample filtering). Includes pre-flight schema validation, `--dry-run`, multi-group subsetting, regex covariate extraction, `execution_telemetry`, and `run_state.json` (`step1_1`).
* **QC Gate & Post-Step:** Verify `qc_status == "PASS"` in `step1_1_metrics.json`, inspect `filtering_rule` and `candidate_pairing_columns`, confirm 3-section `step1_1_summary.md`, and refresh `pipeline_report.html`.

### Step 1.2: Exploratory QC (PCA, Within-Group Outlier Diagnostics & Separated Correlations)

```bash
<PYTHON_EXE> scripts/02_exploratory_qc.py \
  --run-dir <run_dir> --group-col <condition_col> [--shape-col <optional_batch_col>] \
  [--z-thresh -3.5] [--min-corr-drop 0.03] [--min-within-r 0.80]
```

* **Scientific Standard & Outlier Diagnostics:** Computes `log2(CPM + 1)`, PCA on top 500 variable genes (Love et al., 2014), and pairwise Pearson correlation, keeping `within_group_median_r` and `within_group_min_r` strictly separated. Any flagged sample is emitted in `flagged_samples_table` (both JSON and `step1_2_summary.md` Markdown table) with deterministic `diagnostic_classification`: `POSSIBLE_LABEL_SWAP`, `LOW_DEPTH_OR_DROPOUT`, or `BIOLOGICAL_HETEROGENEITY_WARN`.
* **QC Gate & Post-Step:** Base `qc_status` (`PASS` vs `WARN`) strictly on **within-group** outliers. If `qc_status == "WARN"`, present `flagged_samples_table` and confirm retention/exclusion before Step 1.3 (recording decisions via `run_state.py --record-decision`).

### Step 1.3: Differential Expression Analysis (`PyDESeq2` + apeGLM LFC Shrinkage)

```bash
<PYTHON_EXE> scripts/03_differential_expression.py \
  --run-dir <run_dir> --condition-col <condition_col> \
  --case "<case_group>" --control "<control_group>" \
  [--paired-col <donor_col>] [--covariate-cols "<cov1,cov2>"] [--drop-unpaired] [--no-lfc-shrink] \
  [--batch-col <optional_paired_or_batch_col>] [--taxon-id <auto_from_step0_0>] \
  --padj 0.05 --lfc 1.0
```

* **Scientific Standard, Pairing Guard & apeGLM Shrinkage:** Places adjustment covariates before the condition of interest (`~ donor + condition`), checks `paired_donors` vs `singleton_donors` (`--drop-unpaired` supported) and design-matrix full rank before fitting (falling back cleanly if rank-deficient), runs `PyDESeq2` Wald test, snapshots `raw_df` before `lfc_shrink()` (Zhu et al., 2019), exports both `log2FoldChange_raw` and `log2FoldChange_shrunk` (retaining `log2FoldChange` alias for Module 2 compatibility and never overwriting legitimate `NaN` rows), maps IDs via **MyGene.info v3**, and clips `padj` at `1e-300` for `-log10` Volcano plotting.
* **Post-Step:** Inspect `step1_3_metrics.json` (`lfc_shrinkage`, `pairing_audit`), verify 3-section `step1_3_summary.md`, and refresh `pipeline_report.html`.

### Step 1.4: Topology-Aware Surfaceome Prioritization, Composite Ranking & Cached Proteome

```bash
<PYTHON_EXE> scripts/04_target_prioritization.py \
  --run-dir <run_dir> --direction up --target-mode surfaceome \
  --vaccine-context cancer_taa|senolytic|host_surfaceome \
  [--target-class all|membrane_only|secreted_only] [--tier1-only] \
  [--cache-ttl-days 30] [--refresh-uniprot-cache] [--taxon-id <auto_from_step0_0>]
```

* **Topology Tiering, Composite Score & Cache:** Uses run-dir-scoped compressed Reviewed Human Swiss-Prot cache (`<run_dir>/cache/uniprot_human_reviewed_9606.json.gz` by default; `--uniprot-cache-path` overrides; atomic write, 30-day TTL, SHA-256-checksummed provenance stamped in metrics). Cache-missing genes are **always** REST-queried and merged back into the cache — a cache hit never suppresses lookup of missing genes — and a corrupt cache is a loud warning with stream/REST fallback, never a silent empty result. Enforces strict topology tiers: **Tier 1** (`Transmembrane_Surface` with `TM >= 1` and `>= 1` `Extracellular` topological domain, or `GPI_Surface` via `Lipidation`/`KW-0336`; exports `max_ec_domain_len`), **Tier 2** (`Secreted_Extracellular` with Signal Peptide and `TM == 0`), and **Excluded Tier 3** (`Peripheral_or_Intracellular_Membrane` / `Unconventional_or_Unverified_Secreted` -> `step1_4_excluded_peripheral_membrane.csv`). Ranks candidates by bounded Composite Priority Score (`lfc_norm`, `padj_norm`, `expr_norm`, `tier_weight`), applies informational-only `senolytic` tags (`0` bonus weight + `B2M` caution + `step1_4_senolytic_sasp_tier2.csv`), audits unmapped DEG biotypes (`step1_4_unmapped_degs.csv`), and exports `step1_4_target_proteins.fasta` plus separate Tier 1 and Tier 2 FASTAs. If NO Tier 1/2 target qualifies, the handoff FASTA is empty, `qc_status=FAILED`/`handoff_status=EMPTY_NO_QUALIFYING_SURFACEOME_TARGETS`, exit is non-zero, and intracellular proteins are never substituted (`--allow-intracellular-fallback` is a stamped non-publication override only). Species/taxon must validate consistently across Steps 0.0/1.3/1.4/1.5 (no human 9606/hsapiens/GRCh38 fallback; pass `--taxon-id`/`--organism` explicitly for local-count runs).
* **Post-Step:** Inspect `step1_4_metrics.json`, verify 3-section `step1_4_summary.md`, and refresh `pipeline_report.html` (which writes `stage1_handoff.json`).

### Step 1.5: Functional & Pathway Enrichment (Expressed-Gene Background ORA)

```bash
<PYTHON_EXE> scripts/05_pathway_enrichment.py \
  --run-dir <run_dir> --direction up [--organism <auto_from_step0_0>] \
  [--background-mode auto|custom|annotated] [--background-file <auto:step1_3_deseq2_all_genes.csv>] \
  [--max-go-term-size 2000] --padj 0.05 --correction fdr
```

* **API & Statistical Standard:** Over-Representation Analysis (Fisher's Exact / Hypergeometric test with BH-FDR) across GO:BP, GO:MF, GO:CC, KEGG, and Reactome via official **g:Profiler REST API** (`biit.cs.ut.ee/gprofiler/api/gost/profile/`, Kolberg et al., 2023). Reads mapped `gene_symbol`s directly from `step1_3_significant_degs.csv` (logging `input_degs_count`, `unique_valid_query_genes`, and `unmapped_or_dropped_count`) and uses the **tissue-expressed tested gene universe** (`tables/step1_3_deseq2_all_genes.csv`, `domain_scope="custom_annotated"`) by default to eliminate whole-genome tissue bias. Retains all significant terms in `step1_5_enrichment_all.csv` while filtering ultra-generic parent GO terms (`term_size > --max-go-term-size`, default `2000`) from dotplots and `top_5_go_bp` so specific biological mechanisms are highlighted. Exports 300 DPI `.png` + `.svg` dotplots.
* **Post-Step:** Inspect `step1_5_metrics.json`, verify 3-section `step1_5_summary.md`, and refresh `pipeline_report.html` via `scripts/report_builder.py`.
* **Module 1 Literature Grounding Sync (Auto-Wired + Standalone Refresh):** Steps `0.0`–`1.5` automatically attach verified dataset/method/target `PMIDs` via `scripts/literature_grounding.py`; to refresh or backfill Module 1 citations across an existing run without re-downloading GEO matrices, run `<PYTHON_EXE> scripts/literature_grounding.py --run-dir <run_dir> --stage stage1` (or `--stage all`) followed by `<PYTHON_EXE> scripts/report_builder.py --run-dir <run_dir>`.

---

## Module 2: Multi-Epitope Subunit Vaccine Design — Human Host-Target / Senolytic MESV

* **Direct Entry Input:** User-supplied protein FASTA / UniProt IDs (Mode B) OR `<run_dir>/tables/step1_4_target_proteins.fasta` from Module 1 (Mode C).
* **Dedicated Dashboard:** Every Module 2 step MUST refresh `<run_dir>/reports/stage2_mesv_report.html` via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>` (never `report_builder.py`). Both dashboards render **Verified Literature Citations** boxes from `literature_citations` populated by `scripts/literature_grounding.py`.

### Module 2 Researcher-Supervised Compliance Contract (MANDATORY)

1. **Co-Pilot Supervision Rule:** Automate deterministic computation, structure/QC checks, and live literature curation, but **never** finalize major biological selections without explicit researcher review.
2. **Mandatory Deterministic Gate Rendering (`stage2_gate_renderer.py`):** At every Module 2 approval gate (`step2_1c`, `step2_1d`, `step2_2a`, `step2_2b`, `step2_2c`, `step2_3`, `step2_4`, `step2_5`, `step2_7`, `step2_8`, `step2_9`), ALWAYS run `<PYTHON_EXE> scripts/stage2_gate_renderer.py --run-dir <run_dir> --gate <step_id>` and present its verified Markdown output verbatim (zero manual transcription of counts).
3. **Mandatory `step2_1d` Hard Gate (Even in `autopilot` Mode):** After `step2_1d` completes, render `--gate step2_1d` (Recommended vs. Excluded/Cautioned Target Dossier with live PMIDs) and **wait for explicit researcher sign-off** (Approve recommended list / Add or remove specific genes / Provide custom gene list), logged via `run_state.py --record-decision --step step2_1d`, before starting `step2_2a`.
4. **Additional Hard Consent Gates:** Pause for explicit researcher confirmation before:
   - External web-API/server submissions (AllerCatPro 2.0, IEDB, ANTIGENpro, IFNepitope (HTL/MHC-II only), folding, docking, C-ImmSim — see External Servers & Options for per-gate automation status; VaxiJen/AllerTOP are manual-browser only, C-ImmSim/docking servers account-gated)
   - Final epitope shortlist lock (`step2_2c`)
   - `CONDITIONAL` or `FAIL` construct review (`step2_4`)
   - Cloning vector and 5'/3' enzyme confirmation (`step2_8`, including `NCOI_RESIDUE2_MUTATION_WARN` -> `NdeI`/`BamHI` alternatives)
5. **Step `2.5` Non-Trapping Options:** Whenever Step `2.5` yields `CONDITIONAL_REFINABLE`, `WARN_FLEXIBLE_CHIMERA`, or `FAIL_LOW_CONFIDENCE_FOLD`, always offer *"Continue remaining non-docking steps (`17`, `18`, `19`, `stage2_report`)"* alongside construct compaction / `merged_consensus` redesign or local refinement.
6. **Programmatic License & Fold Hard Stops:** `docking_permitted == False` (`structure_source="alphafold3_server"`) or `fold_status == "FAIL_LOW_CONFIDENCE_FOLD"` hard-blocks `16_molecular_docking.py` (and `FAIL_LOW_CONFIDENCE_FOLD` hard-blocks both `complex` and `monomer` modes in `16b_nma_dynamics.py`). `WARN_FLEXIBLE_CHIMERA` blocks docking unless `--force-dock-flexible` is explicitly approved.
7. **Step `2.9` Authenticated Browser Handoff Protocol:** Prohibit temporary guest sessions on C-ImmSim (which block result archive downloads) and **never** ask for login credentials in chat. If the IDE provides an interactive browser, open the C-ImmSim page, pause for the researcher to sign in directly in the browser, then populate the `--prepare-simulation` (`metrics/step2_9_submission_bundle.json`) parameters, download the archive, and run `--ingest-results <path>`. If CLI-only/headless, export via `--prepare-simulation` and ingest the researcher's downloaded file via `--ingest-results <path>`.

### External Servers & Options — Authoritative Gate Reference (MANDATORY)

This section is the authoritative record of which external servers/options each Module 2 gate uses, verified live on **2026-12-21**. Code-emitted guidance mirrors it from the single source `scripts/stage2_schema.py` (`EXTERNAL_SERVER_GUIDANCE` / `external_guidance_lines()`); `README.md` mirrors the essentials. If a server's behaviour changes, update all three together and re-verify live — never silently substitute a different server, model, or threshold.

**Universal rules (every external gate):**

1. **Consent + honesty about automation.** Never submit sequences externally without explicit researcher confirmation. Automation status below is part of the result: *programmatic OK* may be scripted; *manual browser* means the researcher submits in their own browser; *account-gated* means the researcher's own account/key (never create accounts, never ask for credentials in chat); *blocked/unreachable* means record the failure and hand over manual steps. **Never bypass Cloudflare/CAPTCHA/account gates, and never claim automation that did not happen.**
2. **Tell the researcher what remains.** At every awaiting gate (exit 3) and in every summary, state exactly which external checks are still outstanding, which are blocked and why, and what the researcher must do next. A gate with missing external evidence is *incomplete*, not passed.
3. **Never fabricate scores.** No invented, estimated, interpolated, carried-over, or local-proxy scores presented as external results. Blank = not evaluated. `--fill-missing-local` / `--local-prescreen-only` fills are preliminary, labelled as such in metrics/summaries, and never candidate-ready evidence.
4. **Provenance for every external result:** server name + version/model, UTC timestamp, exact options/settings/thresholds used, input sequence SHA-256 (the template `sequence_sha256`), job/result IDs, and the raw server output files (HTML/CSV/PDB/archive) saved under the run directory. Record the method per gate in the `*_method` columns and all tools in `tools_used` — ingest thresholds follow the named method (below), so an unnamed score is ambiguous evidence.
5. **Fail-closed ingest (B-02).** External CSVs must match the exported ID set exactly (no duplicates/extras/missing), sequence length/SHA-256 identity is verified, and verdicts must agree with scores at the *named method's* threshold. Contradictions, blank required evidence, and identity mismatches block PASS and write no screening outputs. Subset scores (e.g. only shortlisted epitopes) are evidence on those sequences only — they do not satisfy a gate whose ingest requires the full exported set unless the step's declared subset option (e.g. `--top-for-external`) was used at export.
6. **What a score does/does not prove.** Every server below is a sequence/structure *prediction model*. A passing score is supporting in-silico evidence, never proof of antigenicity, non-allergenicity, non-toxicity, solubility, binding, or immunogenicity, and never a substitute for the remaining gates or wet-lab validation. Report caveats (warnings, out-of-domain inputs, low confidence) alongside scores, not instead of them.

**Method-aware thresholds (ingest-enforced):** antigenicity — VaxiJen v2.0 tumour `>= 0.4` vs ANTIGENpro probability `>= 0.5` (`resolve_antigenicity_threshold()`; the `antigenicity_method` column is authoritative, and an ambiguous ANTIGENpro-named row without a method uses the stricter 0.5 fail-closed); allergenicity — AlgPred 2.0 score `< 0.3` (AllerCatPro is verdict-based, see below); toxicity — ToxinPred2/3 hybrid `<= 0.6` Non-Toxin vs ToxinPred v1 peptide SVM `< 0.0` Non-Toxin (`resolve_toxin_threshold()`, B-17). **Never mix VaxiJen and ANTIGENpro scores in one column without naming the model per row** — they are different models on different scales.

#### Target screening — Step 2.1c (`08_antigen_screening.py`)

| Property | Server / URL | Exact options & threshold | Automation status | Meaning / limits |
| :--- | :--- | :--- | :--- | :--- |
| Antigenicity | **VaxiJen v2.0** — https://www.ddg-pharmfac.net/vaxijen/VaxiJen/VaxiJen.html | Model **tumour**, threshold **0.4** (record any deviation, e.g. 0.5, in provenance); submit each sequence **singly** | **Manual browser only** — Cloudflare-blocked to programmatic *and* automated-browser clients (verified 2026-12-21; verification looped with no interactive control, no sequence submitted). Never claim automation | Alignment-free antigenicity prediction for the tumour model; a pass supports, never proves, immunogenicity |
| Antigenicity (alternative) | **ANTIGENpro** via SCRATCH — https://scratch.proteomics.igb.uci.edu/ | **One sequence per submission**, tick **only ANTIGENpro**, probability threshold **>= 0.5**; name `ANTIGENpro` in `antigenicity_method` | **Email-delivered** — email is mandatory, results arrive by email (form response ~2 min, delivery 30+ min observed; no on-page score/job ID). Use only an email the researcher explicitly authorizes; never put personal email/data in the repo | Different model/scale from VaxiJen — never average or column-mix the two |
| Allergenicity | **AllerCatPro 2.0** — https://allercatpro.bii.a-star.edu.sg/ | Batch FASTA upload (<= 50/batch via `fetch_external_screening.py`) | **Programmatic OK** — helper appends a sacrificial trailing dummy and verifies each reported length fail-closed (server contaminates the last batch record, B-18) | "No evidence / no hits" = no significant known-allergen hit, **not** proof of non-allergenicity; report sub-threshold hits the server shows |
| Allergenicity (alt.) | AllerTOP v2.0 — https://www.ddg-pharmfac.net/AllerTOP/ ; AlgPred 2.0 — https://webs.iiitd.edu.in/raghava/algpred2/ | AlgPred 2.0 score passes at **< 0.3** | AllerTOP **Cloudflare-blocked** (manual browser only, like VaxiJen); AlgPred2 local CLI is optional/broken against current sklearn (B-15) — its absence/fallback must be loud and stamped | Same prediction-not-proof limit |
| Toxicity | **ToxinPred2** — https://webs.iiitd.edu.in/raghava/toxinpred2/ | **Hybrid** score, **Non-Toxin at <= 0.6** (server default); name `ToxinPred2` in `toxicity_method` | Researcher/manual or consented submission; record job ID + raw output | Protein-level toxin prediction; short segments are near the model's domain edge — flag length when interpreting |

#### Epitope screening — Step 2.2b (`10_epitope_screening.py`, Gates 1/2/4; Gate 3 mimicry is local)

| Gate | Server / URL | Exact options & threshold | Automation status | Meaning / limits |
| :--- | :--- | :--- | :--- | :--- |
| 1 Allergenicity | **AllerCatPro 2.0** — https://allercatpro.bii.a-star.edu.sg/ | Batch as in 2.1c (dummy + length verification, B-18); verdict-based | **Programmatic OK**; AllerTOP Cloudflare-blocked (manual only); AlgPred 2.0 score `< 0.3` if used | "No evidence" ≠ proven non-allergen. B-cell allergen hits FAIL outright (B-03) |
| 2 Toxicity | **ToxinPred v1** (peptide SVM) — https://webs.iiitd.edu.in/raghava/toxinpred/ | SVM decision value, **Non-Toxin at < 0.0**; name the method in `toxicity_method` | Researcher/manual or consented submission | Peptide-domain model — the right tool for 8–20-mers. **ToxinPred2 on short peptides is out-of-domain** (protein model; hybrid threshold 0.6 if used at all): secondary evidence only, never averaged with v1, and an epitope-level toxin flag is not erased by a construct-level Non-Toxin verdict |
| 4 Antigenicity / immunogenicity | **IEDB** — https://api-nextgen-tools.iedb.org/api/v1/pipeline ; https://tools.iedb.org/immunogenicity/ | Class-I immunogenicity (Calis 2013) for MHC-I peptides; B-cell antigenicity via VaxiJen tumour `>= 0.4` (manual, Cloudflare) or ANTIGENpro `>= 0.5` (SCRATCH/email) as in 2.1c | IEDB **epitope prediction + population coverage APIs work programmatically**; the IEDB **immunogenicity API was unreachable from the test VM** (2026-12-21) — save the request payload, retry from another network or manual-submit; never invent the score | T-cell antigenicity absent external evidence is `NOT_GATED`, never PASS. Population coverage is a broad-panel statistic, not immunogenicity evidence |
| HTL IFN-gamma induction | **IFNepitope** — https://webs.iiitd.edu.in/raghava/ifnepitope/predict.php (Dhanda, Vir & Raghava, *Biology Direct* 2013, 8:30, doi:10.1186/1745-6150-8-30; trained on 3,705 IFN-gamma-inducing + 6,728 non-inducing IEDB MHC-II binders) | **HTL/MHC-II (CD4+) epitopes ONLY — never CTL (MHC-I) or B-cell.** `method=hybrid` (server default; MERCI motif first, else SVM), `model=main` (IFN-gamma vs non-IFN-gamma, default; not `rest`/`random`); batch FASTA, email optional, peptides **>30 residues rejected**, **no user threshold** (POSITIVE score > 0, NEGATIVE score < 0). Record `ifnepitope_score` / `ifnepitope_verdict` / `ifnepitope_method` (returned MERCI or SVM) in the external CSV | **Programmatic OK** (verified live 2026-12-21 via form POST, no CAPTCHA/account/payment). Gotchas: use **simple alphanumeric/underscore FASTA IDs only** — hyphenated IDs corrupt results; `refresh_page.php` always shows processing, so fetch `result_page.php?ran=<id>&method=hybrid&model=main&window=No` directly; **results are deleted within 5 days — save the raw HTML** | IFN-gamma induction is desirable for a Th1 response, but this is a prediction, not proof. The local `ifng_verdict` composition heuristic is **preliminary only**: an HTL epitope may be claimed an external IFN-gamma inducer **only with an IFNepitope POSITIVE**; a NEGATIVE contradicts a local `Inducer` claim, and a missing result is `NOT_EVALUATED` — **never assumed inducer**. The agent MUST tell the researcher to run this check on the HTL epitopes and record provenance (server/options/job ID/raw HTML/input SHA-256) like every external gate |

#### Construct screening — Step 2.4 (`14_construct_evaluation.py`)

Same antigenicity/allergenicity/toxicity servers, options, thresholds, and automation status as Step 2.1c (VaxiJen tumour `>= 0.4` manual-only / ANTIGENpro `>= 0.5` email-delivered; AllerCatPro 2.0 batch; ToxinPred2 hybrid `<= 0.6`), applied to each full assembled construct singly where the server requires it, **plus**:

| Property | Server / URL | Exact options & threshold | Automation status | Meaning / limits |
| :--- | :--- | :--- | :--- | :--- |
| Solubility | **Protein-Sol** — https://protein-sol.manchester.ac.uk/ | Scaled solubility vs **PopAvrSol 0.45** (population average): `> 0.45` predicts better-than-average *E. coli* solubility; record score + job ID in `protein_sol_score`/`tools_used` | Researcher/manual or consented submission; blank in strict mode blocks PASS (local proxy only via `--fill-missing-local`, labelled) | Prediction, not measured solubility. **Heed the server's transmembrane-region warning** — the prediction may be invalid for membrane proteins; report the warning with the score |

Construct-level passes do not erase epitope/target-level flags (e.g. a ToxinPred v1 toxin-flagged B-cell epitope inside a ToxinPred2-Non-Toxin construct remains an open safety signal to resolve, e.g. drop/replace the epitope and re-assemble).

#### Folding — Step 2.5 (`15_structure_validation.py`)

| Route | Server / source | Options & provenance | Automation status | Meaning / limits |
| :--- | :--- | :--- | :--- | :--- |
| **ESMFold2** (used 2026-12-21) | Biohub ESMFold2, **MIT licence**, keyless trial endpoint | Ingest PDB via `--structure-file <pdb> --structure-source esmfold2`; verify PDB sequence identity vs construct; record job ID + input SHA-256 | **Programmatic OK** via the trial endpoint (research-demo terms — re-check terms before relying on it) | **No PAE returned; pLDDT is in the PDB B-factor column** (declared source `esmfold2` makes ingest read it as pLDDT). Coordinates are a confidence-scored hypothesis |
| Legacy ESMFold | https://api.esmatlas.com/foldSequence/v1/pdb/ (`--use-esmfold`) | — | **Dead: HTTP 410** (verified 2026-12-21); flag fails fast and falls back to export. Do not present it as a working route | — |
| ColabFold (AlphaFold2) | Notebook: https://colab.research.google.com/github/sokrypton/ColabFold/blob/main/AlphaFold2.ipynb | Save generated **MSAs** (`.a3m`) with provenance; ingest archive via `--structure-file` (source `colabfold`) | **Public API is MSA-only** (no fold endpoint) — PAE-bearing fold requires the **notebook route** in the researcher's Google account/browser | PAE + pLDDT evidence; still a prediction. Shallow/query-only MSA depth must be reported |
| Boltz / Chai hosted | Boltz (MIT, local/GPU) / Chai Lab server | Declare `--structure-source boltz1`/`chai1` | **Account/key-gated** hosted routes (Chai/ClusPro/HADDOCK class); local Boltz needs GPU/adequate RAM | Same prediction limits |
| AlphaFold 3 Server | https://alphafoldserver.com | Export JSON provided for completeness | Researcher account; **non-commercial terms** | Sets `docking_permitted=False` — hard-blocks Step 2.6 docking |

Fold QC is fail-closed (B-06): Ramachandran geometry, pLDDT (only from declared pLDDT-encoding sources), and source licence decide `PASS` / `CONDITIONAL_REFINABLE` / `WARN_FLEXIBLE_CHIMERA` / `FAIL_LOW_CONFIDENCE_FOLD` and docking/NMA permission. Excellent Ramachandran values with low mean pLDDT/pTM (typical for linker-rich chimeras) mean predictor-idealized geometry on a **low-confidence** model — say so plainly.

#### Docking — Step 2.6 (`16_molecular_docking.py`)

| Server | URL | Automation status | Notes |
| :--- | :--- | :--- | :--- |
| HDOCK | http://hdock.phys.hust.edu.cn/ | **Unreachable** (empty reply, verified repeatedly 2026-12-21) | Prepared PDBs are HDOCK-formatted (`HEADER    PROTEIN`, LF endings, ligand chain `L`); retry only with researcher consent, record outcome |
| ClusPro 2.0 | https://cluspro.bu.edu/ | **Account-gated** (researcher's own account) | Prepare-only here: upload receptor + ligand PDBs, download top complex |
| HADDOCK 2.4 | https://wenmr.science.uu.nl/haddock2.4/ | **Account-gated** | As above |
| Chai / Boltz complex prediction | Chai Lab / local Boltz | **Account/key-gated** (hosted) | As above |

Phase 1 (`--prepare-docking`, exit 3) prepares receptor (e.g. TLR4/MD-2 `4G8A` chains A+C) + ligand PDBs and pauses — **zero silent submission**: ask server choice + consent first. Phase 2 ingests the downloaded complex (`--docked-complex`) only after exact chain-identity verification (B-05); interface metrics/PRODIGY ΔG are **exploratory**, doubly so on a low-confidence fold (`--exploratory-override` stamps `EXPLORATORY_NOT_FOR_PUBLICATION`). No docked complex = no docking score — never fabricate one.

#### NMA / dynamics — Step 2.6b (`16b_nma_dynamics.py`)

Local CPU ANM is the default (no external server). Optional: external **iMODS** outputs ingested via `--imods-dir`; **OpenMM Colab notebook** export requires the researcher's Google account/GPU. The fold-confidence gate blocks NMA (complex and monomer) on low-pLDDT/disordered folds fail-closed, even with `--allow-conditional-fold` where the fold is below threshold — a blocked NMA is a reportable result (fold too uncertain for dynamics claims), not an obstacle to bypass silently.

#### Immune simulation — Step 2.9 (`19_immune_simulation.py`)

**C-ImmSim** — https://cimmsim.iac.rm.cnr.it/ — is **account-gated with no headless API: prepare-only**. Phase 1 (`--prepare-simulation`, exit 3) exports the mature-construct FASTA, submission guide (HLA-A/B/DR alleles, random seed, volume µL, simulation steps, injection steps 1/84/168, antigen/adjuvant quantities, `Vaccine (no LPS)`), and submission bundle. The researcher signs in themselves (never ask for credentials in chat; temporary guest sessions are prohibited — they block archive downloads), verifies alleles against the live dropdowns, runs the job, downloads the archive, and Phase 2 (`--ingest-results`) digitizes only authentic outputs. Never generate synthetic immune curves/titers; report the central-tolerance caveat and any allele-panel mismatch with the results.

#### Batch helper — `fetch_external_screening.py`

Queries **only** AllerCatPro 2.0 (batch, B-18 dummy + length verification, per-section persistence/resume, B-14) and IEDB Class-I immunogenicity (unreachable from the test VM 2026-12-21 — failures reported, completed sections kept). It does **not** query VaxiJen/AllerTOP (Cloudflare), ANTIGENpro (email), ToxinPred2/v1, or Protein-Sol; those columns stay blank for the manual/researcher route. Blank means not evaluated, never PASS.

### Step 2.1a: Sequence QC, UniProt Topology & Extracellular Ectodomain Extraction

* **Mode C (From Module 1):**

```bash
<PYTHON_EXE> scripts/06_ectodomain_extraction.py --run-dir <run_dir>

```

* **Mode B (Direct UniProt IDs or Custom FASTA):**

```bash
<PYTHON_EXE> scripts/06_ectodomain_extraction.py --uniprot-ids <ID1,ID2,...> --run-dir <run_dir>

```

* **Optional Flags:** `--fasta <path>`, `--min-ectodomain-len 20`, `--exclude-secreted`, `--allow-unverified-topology`. Tier 2 secreted targets are included BY DEFAULT as mature secreted segments (`segment_type=tier2_secreted_mature`, signal peptide removed, tier label preserved) for downstream safety screening; `--include-secreted` is still accepted, `--exclude-secreted` is the explicit counted opt-out (see `tier_counts` in `step2_1a_metrics.json`).
* **API & Scientific Standard:** Performs strict sequence QC (deduplication, length >= 30 aa, non-standard AA <= 5%), queries official **UniProtKB REST API** (`rest.uniprot.org/uniprotkb/{accession}.json`) for exact `Signal`, `Propeptide`, `Transmembrane`, `Topological domain (Extracellular)`, and `N-linked Glycosylation` coordinates, extracts exposed extracellular ectodomains/loops (`>= 20 aa`), and flags heavily glycosylated domains (`> 5 sites / 100 aa`). Never fabricates missing UniProt topology coordinates.
* **QC Gate & Post-Step:** Inspect `metrics/step2_1a_metrics.json` (proceed to Step 2.1b only if `ectodomains_extracted >= 1`), write `metrics/step2_1a_summary.md` strictly from `step2_1a_metrics.json`, and refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.1b: Healthy Vital-Tissue & Blood/Immune-Cell Safety Audit

```bash
<PYTHON_EXE> scripts/07_vital_tissue_safety.py --run-dir <run_dir>

```

* **Optional Flags:** `--ectodomains-csv <path>`, `--ectodomains-fasta <path>`, `--max-vital-ntpm 15.0`, `--caution-vital-ntpm 50.0`, `--allow-caution`, `--exclude-high-immune`.
* **API & Scientific Standard:** Live-fetches and caches the official **Human Protein Atlas + GTEx Consensus Tissue TSV** (`rna_tissue_consensus.tsv.zip`) and **HPA Blood/Immune-Cell TSV** (`rna_immune_cell.tsv.zip`) in `<run_dir>/data/`. Evaluates exact baseline `nTPM` across 9 vital organs (`heart muscle`, `cerebral cortex`, `liver`, `kidney`, `lung`, `bone marrow`, `skeletal muscle`, `spinal cord`, `retina`), stratifies healthy blood/immune-cell expression, and records direct HPA Tissue IHC & Immune Atlas links. Never fabricates `0.0` for missing genes (`UNVERIFIED` targets are excluded by default).
* **QC Gate & Post-Step:** Inspect `metrics/step2_1b_metrics.json` (proceed to Step 2.1c only if `safe_targets_passed >= 1`, exported to `tables/step2_1b_safe_ectodomains.fasta`), write `metrics/step2_1b_summary.md` strictly from `step2_1b_metrics.json`, and refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.1c: Parent Ectodomain Antigenicity, Allergenicity & Toxicity Screening (`ARCH-V2-01` External Server Default)

* **Default Mode — Researcher-Driven External Gold-Standard Server Export-and-Ingest (`ARCH-V2-01`):**
  * By default (no `--local-prescreen-only` and no `--ingest-screening`), `08_antigen_screening.py` exports `<run_dir>/tables/step2_1c_for_external_servers.fasta` + `<run_dir>/tables/step2_1c_external_template.csv` (`candidate_id`, `segment_id`, `sequence_len`, `sequence_sha256`, antigenicity/allergenicity/toxicity score+verdict+method columns, `tools_used`), sets `qc_status = "AWAITING_EXTERNAL_SCREENING"` (`run_state = "AWAITING_USER_GATE"`), pauses for the researcher to run external servers, and **exits with code 3** (awaiting gate — not success; do not proceed downstream).
  * Use the servers/options/thresholds in **External Servers & Options** above (VaxiJen v2.0 tumour `>= 0.4` manual-browser only; ANTIGENpro `>= 0.5` email-delivered alternative; AllerCatPro 2.0 batch; ToxinPred2 hybrid `<= 0.6`). A different peer-reviewed tool may be used only if named per-row in the `*_method`/`tools_used` columns with its threshold recorded — ingest applies the named method's threshold, and VaxiJen/ANTIGENpro scales must never be mixed unnamed.
  * Resume deterministically via `--ingest-screening <csv>` (alias: `--external-scores-csv` / `--external-scores`).
* **Non-Publication Fallback (`--local-prescreen-only`):** Runs local Kolaskar & Tongaonkar (`>= 1.0`), UniProt `KW-0020` allergen, and UniProt `KW-0800` toxin screening strictly as a **preliminary non-publication local pre-screen** (always stamped with a warning in `step2_1c_metrics.json`).

* **Commands:**

```bash
# 1. Default: export FASTA + CSV return sheet & pause at AWAITING_EXTERNAL_SCREENING
<PYTHON_EXE> scripts/08_antigen_screening.py --run-dir <run_dir>

# 2. Resume after researcher fills external server CSV
<PYTHON_EXE> scripts/08_antigen_screening.py --run-dir <run_dir> --ingest-screening <run_dir>/tables/step2_1c_external_template.csv [--fill-missing-local] [--external-warning "<msg>"]

# 3. Optional non-publication local pre-screen only
<PYTHON_EXE> scripts/08_antigen_screening.py --run-dir <run_dir> --local-prescreen-only
```

* **Optional Flags:** `--safety-csv <path>`, `--safe-fasta <path>`, `--export-template`, `--external-scores-csv <path>` (alias: `--external-scores`), `--fill-missing-local`, `--external-warning "<msg>"` (repeatable; records external server HTTP/timeout warnings in `metrics/step2_1c_metrics.json`), `--kt-threshold 1.0`, `--algpred-threshold 0.3`, `--vaxijen-threshold 0.4`.
* **External Server Matrix & Mandatory User-Confirmation Gate (Applies to Steps `2.1c`, `2.2b`, and `2.4`):** See **External Servers & Options** above for the authoritative per-gate table. In short: antigenicity = VaxiJen v2.0 **tumour** `>= 0.4` (**manual browser only** — Cloudflare-blocked to programmatic and automated-browser clients; submit singly, never claim automation) **or** ANTIGENpro via SCRATCH (`https://scratch.proteomics.igb.uci.edu/`, one sequence per submission, tick only ANTIGENpro, email mandatory/results by email, probability `>= 0.5`, different model — never mix scales); allergenicity = AllerCatPro 2.0 (`https://allercatpro.bii.a-star.edu.sg/`, programmatic batch <= 50 with sacrificial dummy + length verification; AllerTOP is likewise Cloudflare-blocked); toxicity = ToxinPred2 hybrid `<= 0.6` Non-Toxin for targets/constructs, ToxinPred v1 peptide SVM `< 0.0` for short epitopes (ToxinPred2 on 8–20-mers is out-of-domain).
  - **Submission Transport, Consent & Fallback Rule:** **ALWAYS require user confirmation before submitting sequences externally**, and respect each server's automation status (programmatic OK / manual browser / account-gated / blocked). Never bypass Cloudflare/CAPTCHA/account gates. If a server is unreachable, blocked, or pending (e.g. ANTIGENpro email delivery), tell the researcher exactly which check remains outstanding, record an explicit warning (`--external-warning` where supported, metrics `warnings`, summary), and either pause at the awaiting gate or — only with explicit researcher choice — use `--fill-missing-local` labelled preliminary. Never fabricate the missing score.
* **Scientific Standard:** Screens parent ectodomains for antigenicity, allergenicity, and toxicity. Physicochemical profiling (`ProtParam`) is intentionally **not** applied to parent ectodomains and is reserved for the final assembled MESV construct (Step 2.3).
* **QC Gate & Post-Step:** Inspect `metrics/step2_1c_metrics.json` (proceed only if `screened_antigens_passed >= 1`, exported to `tables/step2_1c_screened_antigens.fasta`), write `metrics/step2_1c_summary.md` strictly from `step2_1c_metrics.json`, and refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.1d: UniProtKB & Europe PMC Literature Evidence Curation (`08b_target_evidence_curation.py`)

* **When to Run & User Approval Gate:** Whenever many targets pass Step 2.1c (e.g., `>= 15` antigens), run `08b_target_evidence_curation.py` to fetch curated **UniProtKB** (`Function`, `Subcellular location`, `Disease`, `Tissue specificity`, therapeutic cross-references) and **Europe PMC / PubMed** peer-reviewed literature (`hitCount`, `PMIDs`, titles, journals, years) for each passing target. Read the generated dossier, recommend the **Top-N Tier 1 / Tier 2** priority targets, and **ask the user for approval** (whether to advance `--top-n` curated targets from `sequences/step2_1d_curated_priority_targets.fasta` or `--keep-all` passing targets from `2.1c`) before executing Step 2.2a (`09_epitope_prediction.py`).
* **Command:**
  ```bash
  <PYTHON_EXE> scripts/08b_target_evidence_curation.py --run-dir <run_dir> --disease-context '"colorectal cancer" OR "senescence"' --top-n 15
  ```
* **CLI Flags:** `--input-csv <path>`, `--input-fasta <path>`, `--disease-context <query>`, `--top-n 15`, `--keep-all`, `--max-papers 5`, `--workers 4`, `--timeout 30`.
* **Outputs:** `tables/step2_1d_target_evidence_curation.csv`, `sequences/step2_1d_curated_priority_targets.fasta`, `metrics/step2_1d_metrics.json`, `metrics/step2_1d_summary.md`.
* **QC Gate & Post-Step:** Inspect `metrics/step2_1d_metrics.json`, obtain user approval on the curated target list, and refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.2a: MHC-I, MHC-II & Linear B-Cell Epitope Prediction & Per-Protein Yield Breakdown

* **Default combined run from Step 2.1c:**

```bash
<PYTHON_EXE> scripts/09_epitope_prediction.py \
  --input-fasta <run_dir>/tables/step2_1c_screened_antigens.fasta \
  --output-dir <run_dir>

```

* **Protein-source routing:** Pass `--input-fasta <run_dir>/tables/step2_1c_screened_antigens.fasta` for standard Module 2 progression, or pass a researcher-provided custom protein FASTA path directly for Mode B direct Step 2.2a entry.
* **Host & HLA reference panel routing:** `--mhc-i-alleles` and `--mhc-ii-alleles` accept either a comma-separated list of official allele names or a file path containing alleles. For human hosts without a researcher-specified allele set, the script uses the **27-allele IEDB global reference panels** (global population coverage: >97% for MHC-I and >99% for MHC-II). For population-specific studies or non-human hosts, require the researcher to supply valid IEDB-supported host alleles; never infer host alleles from the antigen's source organism.
* **CLI Flags (`09_epitope_prediction.py`):**
* `--input-fasta <path>` (required; input FASTA from Step 2.1c or custom FASTA)
* `--output-dir <run_dir>` (required; active run directory)
* `--mhc-i-alleles <list_or_path>` (default: 27-allele IEDB MHC-I global reference panel)
* `--mhc-ii-alleles <list_or_path>` (default: 27-allele IEDB MHC-II global reference panel)
* `--mhc-i-lengths 9-9` (MHC-I peptide length or range, default: `9-9`)
* `--mhc-ii-lengths 15-15` (MHC-II peptide length or range, default: `15-15`)
* `--mhc-ii-shift 1` (contiguous 1-aa sliding window step size for MHC-II so no binding cores are missed; default: `1`)
* `--mhc-i-predictor netmhcpan_el` (default: `netmhcpan_el`)
* `--mhc-ii-predictor netmhciipan_el` (default: `netmhciipan_el`)
* `--mhc-i-max-percentile-rank 1.0` (maximum percentile rank threshold for MHC-I binders; default: `1.0`)
* `--mhc-ii-max-percentile-rank 10.0` (maximum percentile rank threshold for MHC-II binders; default: `10.0`)
* `--bcell-lengths 8-20` (candidate linear B-cell peptide length range sliced from positive BepiPred-3.0 islands; default: `8-20`)
* `--bcell-window-size 9` (smoothing window size for BepiPred-3.0 API call; default: `9`)
* `--bcell-min-score <float>` (optional explicit minimum BepiPred-3.0 score cutoff; default: uses BepiPred-3.0 API threshold ~`0.1512`)
* `--bcell-max-per-protein 10` (maximum non-overlapping linear B-cell epitopes retained per antigen; default: `10`)
* `--workers 4` (concurrent protein API jobs; default: `4`)
* `--max-wait-seconds 2400` (maximum polling wait time per IEDB job in seconds; default: `2400`)
* `--timeout 180` (HTTP request timeout in seconds for IEDB Next-Gen API calls; default: `180`)
* `--no-cache` (ignore cached per-protein checkpoints in `cache/step2_2a/` and re-query IEDB from scratch)
* `--skip-preflight` (skip the built-in 20-aa dummy sequence preflight canary check)
* `--refresh-metadata-only` (update `step2_2a_metrics.json`, `step2_2a_summary.md`, and figure captions from existing `step2_2a_*.csv` files without calling remote APIs; `--input-fasta` is optional when set)


* **Official IEDB Next-Gen API Schemas & Preflight Canary:**
* **Endpoint:** `POST [https://api-nextgen-tools.iedb.org/api/v1/pipeline](https://api-nextgen-tools.iedb.org/api/v1/pipeline)` and `GET [https://api-nextgen-tools.iedb.org/api/v1/results/](https://api-nextgen-tools.iedb.org/api/v1/results/){result_id}`.
* **Built-in Canary Verification:** Runs a 20-aa dummy sequence (`>canary_preflight\nACDEFGHIKLMNPQRSTVWY`) across `mhci`, `mhcii`, and `bcell_sequence` before submitting full datasets to verify endpoint acceptance and column resolution.
* **MHC-I (`tool_group="mhci"`):** **NetMHCpan-4.1 EL** (`netmhcpan_el`, `<= 1.0%` percentile rank).
* **MHC-II (`tool_group="mhcii"`):** **NetMHCIIpan-4.1/4.3 EL** (`netmhciipan_el`, `<= 10.0%` percentile rank, `peptide_shift=1` full 1-aa sliding scan).
* **Linear B-Cell (`tool_group="bcell_sequence"`):** **BepiPred-3.0** (`type="ml_based"`, `method="bepipred-3.0"`, `pred="vt_pred"`, `window_size=9`, `add_seq_len=False`), mapping official response columns `bepipred_score` -> `score`, `bepipred_assignment` -> `assignment`, and `bepipred3_score` -> `mean_score`. Retains unmodified continuous regions in `step2_2a_bcell_regions.csv` and extracts non-overlapping `8–20` aa candidate peptides strictly enforcing `mean_score >= api_threshold` (`~0.1512`).


* **Full Unique Epitope Handoff (No Artificial Top-N Cap at Step 2.2a):** Deduplicates all cutoff-passing epitopes into unique sequences (`step2_2a_unique_epitopes.csv` and `step2_2a_unique_epitopes.fasta`) and computes per-protein raw and unique yields across MHC-I, MHC-II, and Linear B-cell (`step2_2a_per_protein_summary.csv`) so Step 2.2b screens the complete unique epitope set without premature Top-N truncation.
* **Outputs:**
* `tables/step2_2a_per_protein_summary.csv` (exact raw and unique counts per parent protein across MHC-I, MHC-II, and Linear B-cell)
* `tables/step2_2a_unique_epitopes.csv` (all unique deduplicated epitopes with parent IDs, positions, bound alleles, and binding metrics)
* `tables/step2_2a_predictions_raw.csv` (all raw cutoff-passing allele-epitope hit rows)
* `tables/step2_2a_bcell_regions.csv` (unmodified IEDB BepiPred-3.0 continuous regions for provenance)
* `sequences/step2_2a_unique_epitopes.fasta` (all unique epitopes FASTA)
* `figures/step2_2a_epitope_summary.png` (300 DPI two-panel summary of unique vs. raw yields and Top 5 MHC-I + Top 5 MHC-II promiscuity)
* `metrics/step2_2a_metrics.json` (deterministic counts, parameters, and `status`/`qc_status` fields)
* `metrics/step2_2a_summary.md` (auto-generated Markdown summary with per-protein table synced with `step2_2a_metrics.json`)


* **QC Gate & Post-Step:** Inspect `metrics/step2_2a_metrics.json` and proceed to Step 2.2b only if `status == "PASS"` (`qc_status == "PASS"`) and `counts.total_unique_epitopes >= 1`. Never fabricate synthetic scores on API timeouts or empty candidate sets (`status == "WARN"`). Refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.
* **References:** [IEDB Next-Gen Tools Usage & Human Reference Panels](https://nextgen-tools.iedb.org/docs/usage/), [IEDB MHC-I Tools](https://nextgen-tools.iedb.org/docs/tools/tcell/), [IEDB MHC-II Tools](https://nextgen-tools.iedb.org/docs/tools/tcell_ii/), [IEDB B-Cell Sequence Tools](https://nextgen-tools.iedb.org/docs/tools/bcell_sequence/), and [IEDB Percentile Rank Cutoffs](https://discuss.iedb.org/t/selecting-thresholds-cut-offs-for-mhc-class-i-and-ii-binding-predictions/182).

### Step 2.2b: Sequential 4-Gate Epitope Screening, Human Off-Target Mimicry & Antigenicity-First Ranking

* **Dynamic Input & FASTA Routing:** Step 2.2b requires `<run_dir>/tables/step2_2a_unique_epitopes.csv` (or a user-provided `--unique-csv <path>`). If the user supplies a raw protein FASTA file for a run/dataset and no matching `step2_2a_unique_epitopes.csv` exists yet, run Step 2.2a (`09_epitope_prediction.py`) on that FASTA first so unique epitopes are generated authentically before running Step 2.2b.
* **Default Mode (`ARCH-V2-01`):** External Gold-Standard Server Export-and-Ingest for Gates 1, 2, and 4 (plus automatic local **Gate 3: Human Off-Target Mimicry [parent-excluded]** with `9-aa` exact + near-self check). Use the **External Servers & Options** table for Step 2.2b (AllerCatPro 2.0 batch; ToxinPred v1 peptide SVM `< 0.0`; IEDB immunogenicity may be unreachable — save payload, never invent scores; **IFNepitope hybrid/main on HTL/MHC-II epitopes only** — the agent MUST tell the researcher to run this IFN-gamma check on the HTL epitopes, see below), export `sequences/step2_2b_for_external_servers.fasta` + `tables/step2_2b_external_template.csv` (recording `tools_used` provenance), and pause for the researcher's completed CSV (`--ingest-screening` / `--external-scores-csv`). The export invocation **exits with code 3** (awaiting gate — not success). Gate 3 mimicry is fail-closed: a corrupt/missing human proteome source scans zero proteins and FAILs (`NOT_EVALUATED`, exit 1, failure metrics with proteins/residues scanned) instead of PASSing epitopes against an empty proteome. `--local-prescreen-only` runs local allergen/toxin/KT heuristics strictly for preliminary non-publication triage.
* **Class-Specific Ranking Policy (`UX-V2-06`):** Before executing Step 2.2b, clearly inform the user of the 4-gate order (`Gate 1: Allergenicity -> Gate 2: Toxicity -> Gate 3: Human Off-Target Mimicry [parent-excluded] -> Gate 4: Class-Specific Immunogenicity / B-Cell Antigenicity`), the `9-aa` human proteome match seed length (exact + near-self), and the actual **class-specific ranking weights** in `10_epitope_screening.py`:
  * **CTL (`MHC-I`):** `0.50` Binding + `0.25` Calis 2013 P4–P8 Class-I Immunogenicity (`PMID:24204222`) + `0.15` Allele Breadth + `0.10` Cross-Class Overlap.
  * **HTL (`MHC-II`):** `0.55` Binding + `0.25` Allele Breadth + `0.20` Cross-Class Overlap.
  * **Linear B-Cell (`LBL`):** `0.60` BepiPred/KT + `0.40` Accessibility/Length (**Kolaskar–Tongaonkar applied strictly to Linear B-cell only, never T-cell**).
  * `parent_breadth` is informational only (weight `0.0`); near-self penalty `-0.15`.
* **Pause & Await Researcher CSV:** When the researcher chooses Option 2 to provide Gate 1, Gate 2, and/or Gate 4 results from external tools/servers (such as **IEDB Next-Gen API**, **AllerCatPro 2.0**, or **ToxinPred v1** (peptides)), the agent MUST **stop/pause before final screening**, export `<run_dir>/tables/step2_2b_external_template.csv` + `<run_dir>/sequences/step2_2b_for_external_servers.fasta` if needed, clearly state the required `.csv` format and exact column names below, and wait for the researcher to provide the filled `.csv` file—**never** fabricating scores or guessing missing results.
* **Required `.csv` Format & Exact Column Names for Researcher Submission:**
* File must be a **`.csv`** file containing `epitope` (or `peptide`) for each screened sequence.
* **Gate 1 (Allergenicity):** `allergenicity_status` (`PASS` / `FAIL` or `Non-Allergen` / `Allergen`) and/or `allergenicity_score` (numeric, e.g., AlgPred 2.0).
* **Gate 2 (Toxicity):** `toxicity_status` (`Non-Toxin` / `Toxin`) and/or `toxicity_score` (ToxinPred v1 peptide SVM `< 0.0` = Non-Toxin; ToxinPred2 hybrid `<= 0.6` only as named secondary evidence — out-of-domain on short peptides). Name the model in `toxicity_method`.
* **Gate 4 (Antigenicity):** `antigenicity_score` + `antigenicity_method` naming the model (VaxiJen tumour `>= 0.4` manual-only, ANTIGENpro probability `>= 0.5`, or IEDB immunogenicity) and/or `antigenicity_status` (`Antigen` / `Non-Antigen`). Never mix VaxiJen/ANTIGENpro scales unnamed.
* Optional method columns: `allergenicity_method`, `toxicity_method`, `antigenicity_method`.
* **HTL IFN-gamma (IFNepitope, MHC-II only):** `ifnepitope_score`, `ifnepitope_verdict` (`POSITIVE` / `NEGATIVE`), `ifnepitope_method` (returned `MERCI` or `SVM` from a `hybrid`/`main` run) — fill **only for MHC-II rows** (evidence on CTL/B-cell rows is rejected at ingest). Partial or verdict/score-contradictory evidence blocks ingest fail-closed; blank/absent columns ingest as `NOT_EVALUATED` (older CSVs still work) and the summary/metrics report POSITIVE/NEGATIVE/NOT_EVALUATED counts among passed HTL epitopes with a warning while any passed HTL epitope is unevaluated or NEGATIVE. Only POSITIVE supports an external IFN-gamma-inducer claim; the local `ifng_verdict` is a preliminary heuristic and a NEGATIVE overrides a local `Inducer` label in reporting.


* **Resume After CSV Is Provided:** Once the researcher provides the `.csv` file, the agent runs `10_epitope_screening.py --external-scores-csv <path>` (alias: `--external-scores`; adding `--fill-missing-local` only if the user asks to fill blank cells locally), automatically runs **Gate 3 (Human Off-Target Mimicry, parent-excluded)** locally, applies the 4-gate filter and ranking, writes all outputs, and refreshes `stage2_mesv_report.html`.




* **Human Off-Target Patch Length Guidance (`9-aa` Default vs. Longer/Shorter Matches):**
* Gate 3 currently checks for exact `9-aa` contiguous matches across reviewed human proteins (`9606`), excluding each epitope's own parent protein(s).
* For a `9-mer` CTL epitope, a `9-aa` match tests full-peptide identity against off-target human proteins; for longer `15-mer` MHC-II or `8–20 aa` linear B-cell peptides, it tests whether any `9-aa` core segment matches an off-target human protein.
* Longer exact matches (e.g., `10–12 aa` or full peptide) are less sensitive and only catch longer exact stretches (not applicable to `9-mer` epitopes), whereas shorter exact matches (e.g., `6–7 aa`) are more sensitive and can reject more peptides due to common short motifs in human proteins.


* **Commands (`10_epitope_screening.py`):**

```bash
# Default: Export template & FASTA for external servers (pause at AWAITING_EXTERNAL_SCREENING)
<PYTHON_EXE> scripts/10_epitope_screening.py --run-dir <run_dir> [--export-template]
# Ingest researcher-provided CSV (Gate 3 Human Off-Target Mimicry runs automatically)
<PYTHON_EXE> scripts/10_epitope_screening.py --run-dir <run_dir> --external-scores-csv <path_to_user_csv> [--fill-missing-local]
# Optional non-publication local pre-screen only
<PYTHON_EXE> scripts/10_epitope_screening.py --run-dir <run_dir> --local-prescreen-only

```

* **Configurable Ranking Weights & Optional Flags (`10_epitope_screening.py`):**
* `--w-antigenicity 0.50` (primary weight on normalized antigenicity score; default: `0.50`)
* `--w-class-support 0.25` (weight on normalized HLA allele promiscuity or BepiPred-3.0 score; default: `0.25`)
* `--w-binding-quality 0.15` (weight on percentile rank / binding strength; default: `0.15`)
* `--w-parent-breadth 0.10` (weight on cross-protein parent breadth; default: `0.10`)
* `--unique-csv <path>` (optional override for unique epitopes CSV)
* `--parent-id <acc_or_gene>` (optional single-parent filter)
* `--external-scores-csv <path>` (alias: `--external-scores`; researcher-filled external scores CSV), `--fill-missing-local`
* `--kt-threshold 1.0`, `--vaxijen-threshold 0.4`, `--algpred-threshold 0.3`, `--refresh-databases`, `--timeout 240`


* **Scientific Standard & Manual Auditability:**
* Hard safety gates (Allergenicity, Toxicity, Parent-Excluded Human Off-Target Mimicry) filter out unsafe peptides before final ranking; composite weights are a configurable pipeline ranking heuristic and are **not** claimed as a universal wet-lab formula.
* All individual scores, match accessions, gate statuses, exact executed method labels, and `failed_gate` labels for every input unique epitope are saved in `tables/step2_2b_epitope_screening_raw.csv` so the researcher can manually verify every row; `tables/step2_2b_epitope_screening_passed.csv` contains only candidates passing all 4 gates, and `tables/step2_2b_screening_waterfall.csv` reports the per-protein x per-class attrition waterfall.


* **Outputs:**
* `tables/step2_2b_screening_waterfall.csv` (per-protein x per-class sequential 4-gate attrition counts)
* `tables/step2_2b_epitope_screening_passed.csv` (all safe & antigenic epitopes ranked per class)
* `tables/step2_2b_epitope_screening_raw.csv` (complete audit table of all input unique epitopes with every score/flag)
* `sequences/step2_2b_screened_epitopes.fasta` (FASTA of all passed epitopes)
* `figures/step2_2b_epitope_screening.png` (300 DPI two-panel waterfall & top candidate chart)
* `metrics/step2_2b_metrics.json` & `metrics/step2_2b_summary.md`


* **QC Gate & Post-Step:** Inspect `metrics/step2_2b_metrics.json`, verify `status == "PASS"` (`qc_status == "PASS"`) and `counts.final_passed_total >= 1` before proceeding to downstream selection/construct steps, ensure `step2_2b_summary.md` matches `step2_2b_metrics.json`, and refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.2c: Final Vaccine Epitope Shortlisting, Adaptive Antigen Balance & Master Table

* **Input Dependency:** Reads Step 2.2b's 4/4-gate safe & antigenic candidates from `<run_dir>/tables/step2_2b_epitope_screening_passed.csv` (and `<run_dir>/tables/step2_2b_epitope_screening_raw.csv` for audit verification). Never shortlist epitopes that failed allergenicity, toxicity, parent-excluded human off-target mimicry, or antigenicity unless the user explicitly asks to inspect failed candidates separately (and never fabricate scores).
* **MANDATORY Pre-Step Option Choice (Unless User Already Specified):** Before executing Step 2.2c, clearly inform the user of the two options and ask which approach they want to use:
1. **Option 1 — Automated Top-Ranked & Adaptive Antigen-Balanced Selection (Default):** Selects top-priority non-overlapping candidates from the Step 2.2b passed pool using class budgets (`--target-ctl 10`, `--target-htl 10`, `--target-bcell 6` by default) and an adaptive per-protein cap (`max(1, ceil(class_target / N_qualifying_proteins))` unless `--max-per-protein-per-class` is set):
* **Few proteins (e.g., 2–3):** Automatically allows multiple top non-overlapping epitopes per qualifying protein so the vaccine construct still has full, multi-epitope strength.
* **Many proteins (e.g., 12–15):** Caps contributions per protein (`1` best epitope per class when `target <= N_qualifying_proteins`) so high-scoring epitopes are prioritized without a single large protein taking over the construct, and fills any remaining budget slots from the next best non-overlapping safe candidates.


2. **Option 2 — Researcher-Selected Sequences / Custom Caps:** Allows the researcher to specify exact epitope sequences (`--selected-epitopes "SEQ1,SEQ2,..."` or `--selected-file <path>`) or custom class/per-protein limits. If the researcher chooses to supply custom sequences and hasn't provided them yet, pause and ask for the sequence list/file before running; verify every requested sequence against Step 2.2b screening results, and compile the Master Table and per-protein count summary.


* **Option 1 Command (Automated Adaptive Antigen-Balanced Shortlisting):**

```bash
<PYTHON_EXE> scripts/11_epitope_shortlisting.py --run-dir <run_dir>

```

* **Option 2 Commands (Researcher-Selected Sequences or Custom Budgets):**

```bash
# Researcher-provided sequence list or .txt/.csv file
<PYTHON_EXE> scripts/11_epitope_shortlisting.py --run-dir <run_dir> --selected-epitopes "SEQ1,SEQ2,..."
<PYTHON_EXE> scripts/11_epitope_shortlisting.py --run-dir <run_dir> --selected-file <path_to_txt_or_csv>

# Custom class targets or explicit per-protein cap
<PYTHON_EXE> scripts/11_epitope_shortlisting.py --run-dir <run_dir> --target-ctl 8 --target-htl 8 --target-bcell 5 --max-per-protein-per-class 1

```

* **Optional Flags (`11_epitope_shortlisting.py`):**
* `--passed-csv <path>` (optional override for Step 2.2b passed epitopes CSV)
* `--target-ctl 10`, `--target-htl 10`, `--target-bcell 6` (default class selection targets for Option 1)
* `--max-per-protein-per-class 0` (default `0` = adaptive `ceil(target / N_qualifying_proteins)`; set `> 0` for a fixed cap)
* `--allow-overlap` (default `False` = skips overlapping sequences/coordinates on the same parent)
* `--selected-epitopes <str>`, `--selected-file <path>` (Option 2 sequence inputs)
* `--external-scores-csv <path>` (alias: `--external-scores`; optional CSV of external server verification scores to attach to the Step 2.2c Master Table)
* `--external-warning "<msg>"` (repeatable; records transparent external server HTTP/timeout warnings in `metrics/step2_2c_metrics.json`)


* **Scientific Standard & Per-Protein Traceability:**
* Enforces non-overlapping selection by default so shifted/nested peptides from the same locus do not waste construct space.
* Every selected epitope is traced to its source parent protein(s) (`primary_uniprot_accession`, `primary_gene_symbol`, `all_parent_ids`, `ectodomain_positions`), and `tables/step2_2c_protein_selection_summary.csv` reports how many epitopes were selected from each parent protein across `MHC-I`, `MHC-II`, and `Linear-B-cell` (`selected_mhc_i`, `selected_mhc_ii`, `selected_bcell`, `total_selected_epitopes`).


* **Outputs:**
* `tables/step2_2c_master_selected_epitopes.csv` (Master Selected Epitopes Table with sequence, class, parent accession/gene, ectodomain position, bound alleles, antigenicity, safety flags, and priority score)
* `tables/step2_2c_protein_selection_summary.csv` (per-protein × per-class selected vs. available safe epitope breakdown)
* `sequences/step2_2c_selected_vaccine_epitopes.fasta` (final selected epitopes FASTA for Step 2.2d & Step 2.3)
* `figures/step2_2c_epitope_shortlisting.png` (300 DPI two-panel summary of per-protein class contribution and top selected candidates)
* `metrics/step2_2c_metrics.json` & `metrics/step2_2c_summary.md`


* **QC Gate & Post-Step:** Inspect `metrics/step2_2c_metrics.json`, verify `status == "PASS"` (`qc_status == "PASS"`) and `counts.total_selected_epitopes >= 1`, ensure `step2_2c_summary.md` matches `step2_2c_metrics.json`, and refresh the **Module 2 Dashboard** via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.


### Step 2.2d: Global & Regional HLA Population Coverage Analysis (Official IEDB API)

- **Plain-Language Intent Triggers:** *"Calculate global/regional HLA population coverage"*, *"run population coverage analysis"*, *"check MHC-I and MHC-II world population coverage"*, or *"run IEDB population coverage on selected epitopes"* -> **Step 2.2d** (`scripts/12_population_coverage.py`).
- **Input Dependency & Scientific Rule:** Reads final selected epitopes from `<run_dir>/tables/step2_2c_master_selected_epitopes.csv` (or `--master-csv <path>`). Uses **strictly MHC-I (CTL) and MHC-II (HTL) epitopes with their exact epitope-specific `bound_alleles`** (never substituting all 27 alleles blindly, and always excluding Linear B-cell epitopes).
- **Official Server Execution (Automated Default — Zero Fabrication):** Queries the official **IEDB Next-Generation Population Coverage API** (`https://api-nextgen-tools.iedb.org/api/v1/pipeline`) after a lightweight 1-epitope canary preflight check. Submits the epitope/allele table using the `population_coverage` tool and retrieves the asynchronous result from `/api/v1/results/{result_id}`. Evaluates **World + 16 standard geographical regions** (or researcher-specified `--populations`) and records official results for **Class I**, **Class II**, and **Combined**: **Projected Population Coverage (%)**, **Average Hit**, and **PC90**. Never fabricate or approximate coverage numbers if the API is unreachable.

- **Zero-Placeholder DNA Rule:** Step 2.8 never generates synthetic or placeholder DNA. It uses authentic full-length expression vector sequences cached in `<run_dir>/data/vectors/` or supplied via `--vector-file` / `--snapgene-file`, performs real sequence-level restriction digestion and orientation-verified directional ligation, and verifies 100% exact translation directly from the exported SnapGene-compatible `.gb` file.
- **Command:**
  ```bash
  <PYTHON_EXE> scripts/12_population_coverage.py --run-dir <run_dir>
  ```

- **Optional Flags (`12_population_coverage.py`):**
  - `--master-csv <path>` (override the Step 2.2c master selected-epitopes CSV)
  - `--populations "World,South Asia,Europe,..."` (comma-separated IEDB populations; default: World + 16 geographical regions)
  - `--timeout 120` (HTTP timeout in seconds for IEDB API calls)
  - `--max-wait-seconds 1800` (maximum wait for the official IEDB result job)
  - `--skip-preflight` (skip the 1-epitope canary check)
  - `--refresh-local-only` (reuse existing `tables/step2_2d_population_coverage_summary.csv` on disk without querying remote IEDB APIs)

- **Outputs:**
  - `tables/step2_2d_population_coverage_summary.csv` (pivoted World + regional table with Class I, Class II, and Combined coverage, Average Hit, and PC90)
  - `tables/step2_2d_population_coverage.csv` (full long-format IEDB results across all modes)
  - `tables/step2_2d_iedb_input.tsv` (exact tab-delimited epitope and `bound_alleles` input sent to IEDB)
  - `figures/step2_2d_population_coverage.png` (300 DPI regional coverage and Average Hit / PC90 chart; caption recorded in `figures/captions.json`)
  - `metrics/step2_2d_metrics.json` and `metrics/step2_2d_summary.md`

- **QC Gate & Post-Step:** Inspect `metrics/step2_2d_metrics.json`, verify `status == "PASS"` (`qc_status == "PASS"`) and `world_coverage.combined_coverage_pct > 0`, confirm `step2_2d_summary.md` matches the metrics, and refresh the Module 2 Dashboard with `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.3: Dynamic Multi-Epitope Subunit Vaccine (MESV) Construct Assembly

- **Input Dependency & Zero-Hardcoding Rule:** Reads the final shortlisted epitopes from `<run_dir>/tables/step2_2c_master_selected_epitopes.csv` (or `--master-csv <path>`). `scripts/13_construct_assembly.py` contains **no hardcoded adjuvants**; supply adjuvant(s) using repeatable `--adjuvant` flags or `--adjuvants-file`. An adjuvant may be an official UniProtKB accession, which is live-fetched with mature-chain extraction, or a researcher-provided sequence using `SEQ:<amino-acids>`.

- **MANDATORY Pre-Step Option Choice (unless the user already specified an approach):**
  1. **Option 1 — Context-Aware Agent-Assisted MESV Assembly (`UX-V2-07` Default — Compact 3-Adjuvant Panel):** When `--adjuvant` is omitted, `13_construct_assembly.py` uses the default compact 3-adjuvant panel tailored for human senolytic / host-target constructs:
     - `hBD-3` (`P81534`) — Human beta-defensin-3 mature peptide (45 aa, signal peptide stripped); host-derived TLR4/CCR6 dendritic-cell activator for Th1/CTL responses. (*E. coli* expression caution: 6 Cysteines / disulfide scrambling & bactericidal activity — prefer oxidizing strain `SHuffle`/`Origami`, inclusion-body refolding, or mRNA/mammalian delivery.)
     - `50S_L7_L12` (`P9WHE3`) — *Mycobacterium tuberculosis* 50S ribosomal protein L7/L12 (~130 aa); TLR4-agonist microbial adjuvant for cellular immunity and soluble *E. coli* expression.
     - `RS09` (`SEQ:APPHALS`) — Synthetic TLR4-agonist peptide (7 aa); ultra-compact adjuvant maximizing epitope density and soluble *E. coli* expression (translational initiator `M` auto-prepended if N-terminus lacks `M`).

     Assemble one construct per selected adjuvant. The default N-to-C block order is `CTL,HTL,BCELL`; use `EAAAK` between the adjuvant/PADRE and epitope blocks, `AAY` between CTL epitopes, `GPGPG` between HTL epitopes, and `KK` between linear B-cell epitopes. Include the universal Pan HLA-DR helper epitope PADRE (`AKFVAAWTLKAAA`) by default. Exclude the C-terminal 6xHis purification tag by default; defer it to in-silico cloning so it does not affect construct property or structure analyses.

     **Option 1 command example (default compact 3-adjuvant panel):**
     ```bash
     <PYTHON_EXE> scripts/13_construct_assembly.py --run-dir <run_dir> \
       --mode-label "Option 1: Context-Aware Agent-Assisted MESV Assembly" \
       --adjuvant "hBD-3|P81534|Human beta-defensin-3 mature peptide (45 aa); host-derived TLR4/CCR6 dendritic-cell activator for Th1/CTL responses" \
       --adjuvant "50S_L7_L12|P9WHE3|Mycobacterial 50S ribosomal protein L7/L12 (~130 aa); TLR4-agonist microbial adjuvant for cellular immunity" \
       --adjuvant "RS09|SEQ:APPHALS|Synthetic TLR4-agonist peptide (7 aa); ultra-compact adjuvant maximizing epitope density"
     ```

  2. **Option 2 — Researcher-Provided Adjuvant(s), Linkers & Architecture:** Accept researcher-supplied UniProtKB accession(s) or raw sequences (`SEQ:<amino-acids>`), custom linkers and block order, and choices to omit PADRE, retain the full adjuvant precursor, or add a His tag. If the user selects this option without providing the custom inputs, pause and ask for them before running.

     **Option 2 command example (custom adjuvant and architecture):**
     ```bash
     <PYTHON_EXE> scripts/13_construct_assembly.py --run-dir <run_dir> \
       --mode-label "Option 2: Researcher-Provided Custom MESV Assembly" \
       --adjuvant "<Custom_Label>|<UniProtID_or_SEQ:AMINOACIDS>|<Biological_Rationale>" \
       --adjuvant-linker EAAAK --ctl-linker AAY --htl-linker GPGPG --bcell-linker KK \
       --block-order CTL,HTL,BCELL
     ```

- **Optional Flags (`13_construct_assembly.py`):**
  - `--master-csv <path>` (override the Step 2.2c master selected-epitopes CSV)
  - `--adjuvant "<Label>|<UniProtID_or_SEQ:aa>|<Rationale>"` (repeatable for multiple candidate constructs)
  - `--adjuvants-file <path>` (load adjuvant specifications from JSON, CSV, or TXT)
  - `--adjuvant-linker EAAAK`, `--ctl-linker AAY`, `--htl-linker GPGPG`, `--bcell-linker KK`
  - `--block-order CTL,HTL,BCELL` (N-to-C order of epitope blocks)
  - `--padre-seq AKFVAAWTLKAAA` / `--no-padre` (include or omit PADRE; included by default)
  - `--add-his-tag` / `--his-tag-seq HHHHHH` (append a C-terminal tag; off by default)
  - `--full-adjuvant-seq` (retain the full UniProt precursor instead of extracting the mature chain)
  - `--mode-label <label>` (record the assembly mode in metrics and summary)
  - `--timeout 60` (UniProtKB API request timeout in seconds)
  - `--skip-preflight` (skip the UniProtKB REST API canary)

- **Outputs:**
  - `sequences/step2_3_mesv_constructs.fasta` (assembled candidate construct sequences)
  - `tables/step2_3_construct_architecture.csv` (construct-level adjuvant metadata, rationale, component counts, length, and full sequence)
  - `tables/step2_3_construct_components.csv` (exact 1-based N-to-C residue coordinates and sequence for every construct component)
  - `figures/step2_3_construct_schematic.png` (300 DPI proportional construct architecture diagram; caption recorded in `figures/captions.json`)
  - `metrics/step2_3_metrics.json` and `metrics/step2_3_summary.md`

- **QC Gate & Post-Step:** Inspect `metrics/step2_3_metrics.json`, verify `status == "PASS"` (`qc_status == "PASS"`) and `counts.constructs_assembled >= 1`, confirm `step2_3_summary.md` matches the metrics, and refresh the Module 2 Dashboard using `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.4: MESV Construct Safety, Antigenicity & Physicochemical Evaluation (2-Option Hybrid)

- **Input Dependency:** Reads assembled candidate MESV constructs from `<run_dir>/sequences/step2_3_mesv_constructs.fasta` and adjuvant metadata from `<run_dir>/tables/step2_3_construct_architecture.csv`.
- **Two-Gate Evaluation Hierarchy:**
  - **Gate 1 (Hard Biological Gate — Whole-Construct Safety & Antigenicity):** Screens full assembled constructs, including new adjuvant/linker junctions, for:
    - **Allergenicity:** Codex Alimentarius / EFSA screening; exact `8-mer` match OR `>= 35%` identity across an `80-aa` sliding window against live-cached UniProtKB Reviewed Allergens (`KW-0020`).
    - **Toxicity:** Exact `8-mer` match against live-cached UniProtKB Reviewed Toxins (`KW-0800`).
    - **Antigenicity:** Kolaskar & Tongaonkar 1990, cutoff `>= 1.0`.
  - **Gate 2 (Developability & Stability — ExPASy ProtParam Standard):** Computes Molecular Weight (kDa), Theoretical pI, Charged Residues, Extinction Coefficient, **Instability Index (`< 40.0` = Stable)**, **Aliphatic Index** (Ikai 1980, thermostability), **GRAVY (`< 0.0` = Hydrophilic/Soluble)**, and N-end rule Estimated Half-Life for Mammalian, Yeast, and *E. coli*.
  - **Status Classification:** `PASS` means Gate 1 and Gate 2 pass; `CONDITIONAL` means Gate 1 passes but Instability Index or GRAVY triggers a warning; `FAIL` means Gate 1 fails. Evaluates candidates side-by-side, ranks them transparently, and exports eligible constructs for Step 2.5.

- **Default Mode — External Server Export-and-Ingest (`ARCH-V2-01`):**
  - Always runs deterministic local **ExPASy ProtParam** physicochemical analysis (assuming initiator `M` for half-life if missing), **Unpaired Cysteine audit**, `local_solubility_proxy` (with penalties for `total_cys >= 8` / `pI > 8.5`), and **junction mimicry** locally.
  - Default mode for whole-construct **antigenicity, allergenicity, toxicity, and Protein-Sol solubility**: exports `sequences/step2_4_for_external_servers.fasta` + `tables/step2_4_external_template.csv` (`candidate_id`, `sequence_len`, `sequence_sha256`, antigenicity/allergenicity/toxicity score+verdict+method columns, `protein_sol_score`, `tools_used`), sets `qc_status = "AWAITING_EXTERNAL_SCREENING"` (`run_state = "AWAITING_USER_GATE"`), pauses, and **exits with code 3** (awaiting gate — not success). Use the **External Servers & Options** table for Step 2.4 (VaxiJen tumour `>= 0.4` manual-only / ANTIGENpro `>= 0.5` email; AllerCatPro 2.0; ToxinPred2 hybrid `<= 0.6`; Protein-Sol PopAvrSol `0.45` with TM-region warning); name every method in the `*_method`/`tools_used` columns.
  - Resume via `--ingest-screening <csv>` (alias: `--external-scores` / `--external-scores-csv`). Local allergen/toxin/KT heuristics require explicit `--local-prescreen-only` (stamped as a **preliminary non-publication local pre-screen**).

  **Default commands (External Server Export-and-Ingest):**
  ```bash
  # 1. Default: run local ProtParam/Cys/junction checks, export FASTA + CSV return sheet & pause
  <PYTHON_EXE> scripts/14_construct_evaluation.py --run-dir <run_dir>

  # 2. Resume after researcher fills external server CSV
  <PYTHON_EXE> scripts/14_construct_evaluation.py --run-dir <run_dir> --ingest-screening <run_dir>/tables/step2_4_external_template.csv [--fill-missing-local] [--external-warning "<msg>"]

  # 3. Optional preliminary non-publication local pre-screen
  <PYTHON_EXE> scripts/14_construct_evaluation.py --run-dir <run_dir> --local-prescreen-only
  ```

- **Optional Flags (`14_construct_evaluation.py`):**
  - `--constructs-fasta <path>`, `--arch-csv <path>` (optional input overrides)
  - `--export-template`, `--external-scores-csv <path>` (alias: `--external-scores`), `--fill-missing-local`, `--external-warning "<msg>"` (repeatable; records external server warnings in `metrics/step2_4_metrics.json`)
  - `--kt-threshold 1.0`, `--vaxijen-threshold 0.4` (ANTIGENpro rows named in `antigenicity_method` use probability `>= 0.5` instead)
  - `--allergen-kmer 8`, `--toxin-kmer 8`
  - `--max-instability 40.0`, `--max-gravy 0.0`
  - `--refresh-databases`, `--timeout 180`

- **Outputs:**
  - `tables/step2_4_construct_evaluation.csv` (complete side-by-side Gate 1 and Gate 2 metrics, statuses, and ranking)
  - `sequences/step2_4_eligible_constructs.fasta` (eligible constructs for Step 2.5 3D modeling)
  - `figures/step2_4_construct_evaluation.png` (300 DPI four-panel comparison of Instability Index, GRAVY, Aliphatic Index, and Antigenicity; caption recorded in `figures/captions.json`)
  - `metrics/step2_4_metrics.json` and `metrics/step2_4_summary.md`

- **QC Gate & Post-Step:** Inspect `metrics/step2_4_metrics.json`, verify `status == "PASS"` (`qc_status == "PASS"`) and `counts.gate1_passed_count >= 1`, confirm `step2_4_summary.md` matches the metrics, and refresh the Module 2 Dashboard using `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.5: Tertiary 3D Structure Prediction / Ingestion & Ramachandran Validation

- **Input Dependency:** Reads the top-ranked eligible construct from `<run_dir>/sequences/step2_4_eligible_constructs.fasta` (or `--eligible-fasta <path>`).
- **Construct Selection & Architecture Map:** If Step 2.4 exports exactly one eligible construct, Step 2.5 selects it automatically for 3D structure prediction, Ramachandran validation, and generation of its final construct architecture map. If multiple constructs are eligible, assess the candidate structures and Ramachandran results using `--construct-id <candidate_id>` for each submitted candidate, compare their Step 2.5 validation results, then select and validate the single final winner; the architecture map is generated for that confirmed construct. The map reconstructs ordered block sequences and residue coordinates from `tables/step2_3_construct_components.csv`, validates them against the selected eligible FASTA, and uses Step 2.4 evaluation values plus Step 2.5 Ramachandran metrics.
- **Researcher-Driven 3D Folding Default (`ENG-V2-16`; see External Servers & Options):**
  1. **Default Mode (Export & Pause — `AWAITING_EXTERNAL_STRUCTURE`):**
     - When neither `--structure-file` nor `--use-esmfold` is provided, exports `<run_dir>/structures/step2_5_for_3d_server.fasta` and `<run_dir>/structures/step2_5_af3_input.json`, prints the **full lead construct FASTA sequence verbatim**, sets `qc_status = "AWAITING_EXTERNAL_STRUCTURE"` (`run_state = "AWAITING_USER_GATE"`), **exits with code 3** (awaiting gate — not success; expected in normal flow), and prints the **External Servers & Options** folding guidance (ESMFold2 MIT/keyless-trial, no PAE, pLDDT in B-factor, `--structure-source esmfold2`; ColabFold public API MSA-only → notebook route for PAE; Chai/Boltz hosted account/key-gated; legacy ESMFold API HTTP 410). **Warning:** **AlphaFold 3 Server** (`https://alphafoldserver.com`) carries non-commercial license restrictions and automatically sets `docking_permitted=False`, hard-blocking Step 2.6 docking.
     - `--structure-file <path>` accepts a raw `.zip` archive directly (automatically extracts into `<run_dir>/structures/extracted_model/`, prefers `relaxed` over `unrelaxed` and `rank_001` / `model_0`, auto-detects `--structure-source` only from unambiguous server artefacts — AF3 `*_summary_confidences_0.json` / `fold_<job>_model_<n>.cif`, ColabFold `rank_001` naming, or a predictor token in the filename; a generic filename is source `unknown`, which reads no pLDDT from B-factors and sets `docking_permitted=False` until `--structure-source` is declared explicitly — reads optional `*_summary_confidences_0.json` / PAE JSON, and verifies exact residue count & sequence match against the target construct **before** replacing any previous `step2_5_final_vaccine.pdb`, so a failed mismatch ingest leaves prior outputs untouched), an unzipped folder, or a direct `.cif` / `.mmcif` / `.pdb` file.
  2. **Legacy Option (`--use-esmfold`, `<= 400 aa`):**
     - The legacy ESMFold API (`https://api.esmatlas.com/foldSequence/v1/pdb/`) returns **HTTP 410** (verified 2026-12-21) — this flag fails fast on attempt 1 and falls back to export; do not present it as a working folding route. ESMFold2 PDBs (Biohub, MIT, keyless trial endpoint, no PAE, pLDDT in B-factor column) ingest via `--structure-file <pdb> --structure-source esmfold2`.

- **Backbone Stereochemistry Standard (Laskowski et al., 1993):** Computes exact `(phi, psi)` backbone dihedral angles via `Biopython.PDB`, applies the standard non-Glycine/non-Proline internal-residue denominator across 4 Ramachandran regions (Most Favoured `[A,B,L]`, Additional Allowed `[a,b,l,p]`, Generously Allowed `[~a,~b,~l,~p]`, Disallowed `[XX]`), extracts per-residue pLDDT confidence scores **only** when the structure source is a predictor that encodes pLDDT in the B-factor column (ESMFold/ColabFold/AlphaFold3/Boltz/Chai; for experimental/refined/other/unknown sources pLDDT is `null`/`not_applicable`, never a reinterpreted B-factor, and the fold is capped at `CONDITIONAL_REFINABLE`), and checks non-adjacent CA–CA steric clashes (`< 2.0 A`). **Fail-closed geometry gate (B-06):** most-favoured `<50%` or disallowed `>10%` is `FAIL_LOW_CONFIDENCE_FOLD` (non-zero exit, `docking_permitted=False`, patches/disulfides invalidated) regardless of pLDDT or `--min-favoured-pct` (which gates PASS, floored at 80%); the conditional tier requires favoured `>=70%` and disallowed `<=5%`.

- **Commands:**
  ```bash
  # Option 1a: Export AlphaFold 3 JSON & FASTA
  <PYTHON_EXE> scripts/15_structure_validation.py --run-dir <run_dir> --export-af3

  # Option 1b: Ingest an AlphaFold 3 ZIP, unzipped model folder, or direct structure file
  <PYTHON_EXE> scripts/15_structure_validation.py --run-dir <run_dir> --structure-file <path_to_af3_zip_folder_or_cif_mmcif_pdb>

  # Option 2: Legacy ESMFold API flag (endpoint HTTP 410; fails fast to export — use ESMFold2/ColabFold notebook instead)
  <PYTHON_EXE> scripts/15_structure_validation.py --run-dir <run_dir> --use-esmfold
  ```

- **Outputs:**
  - `structures/step2_5_final_vaccine.pdb` (docking-ready 3D PDB structure for Step 2.6)
  - `tables/step2_5_structure_summary.csv` and `tables/step2_5_ramachandran_residues.csv`
  - `figures/step2_5_structure_validation.png` (300 DPI two-panel Ramachandran plot and pLDDT profile; caption in `figures/captions.json`)
  - `figures/step2_5_final_construct_map.png` (300 DPI compact landscape domain schematic and full color-coded amino-acid sequence with highlighted linkers)
  - `figures/step2_5_final_construct_map.svg` (editable vector version with live text for Illustrator, Inkscape, or PowerPoint)
  - `metrics/step2_5_metrics.json` and `metrics/step2_5_summary.md`

- **QC Gate & Post-Step:** Inspect `metrics/step2_5_metrics.json`, verify `status == "PASS"` (`qc_status == "PASS"`), confirm `step2_5_summary.md` matches the metrics, and refresh the Module 2 Dashboard using `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

  - **Conditional Refinement Trigger (Link to Step 2.5b):** After inspecting `metrics/step2_5_metrics.json`, evaluate three stereochemical criteria: `most_favoured_pct < 90.0`, `disallowed_pct > 2.0`, or `ca_steric_clashes > 0`.
    - **If ANY criterion is triggered:** Proactively inform the user that stereochemical refinement is recommended and offer to run **Step 2.5b** (`15b_structure_refinement.py --export-guide` -> GalaxyRefine -> `--refined-file`) before proceeding to Step 2.6. `--export-guide` **exits with code 3** (awaiting researcher refinement — not success).
    - **If ALL criteria pass (`most_favoured_pct >= 90.0`, `disallowed_pct <= 2.0`, `ca_steric_clashes == 0`):** Do **not** force refinement; inform the user that the 3D model already meets stereochemical quality targets and is ready for **Step 2.6 (TLR4 Molecular Docking)**. However, if the user explicitly requests refinement anyway, execute **Step 2.5b** cleanly.

### Step 2.5b: Optional / Conditional 3D Structure Refinement & Before/After Validation

- **When to Run:** Triggered automatically as a recommendation when Step 2.5 yields `most_favoured_pct < 90.0%`, `disallowed_pct > 2.0%`, or `ca_steric_clashes > 0`, OR whenever the researcher explicitly requests 3D structure refinement.
- **Input Dependency:** Reads Step 2.5 baseline (`structures/step2_5_final_vaccine.pdb` and `metrics/step2_5_metrics.json`) plus a researcher-provided refined model (`.pdb`, `.cif`, directory, or `.zip` archive from GalaxyRefine or equivalent refinement server).
- **Commands:**
  ```bash
  # 2.5b-1. Export GalaxyRefine submission instructions & input PDB path
  <PYTHON_EXE> scripts/15b_structure_refinement.py --run-dir <run_dir> --export-guide

  # 2.5b-2. Ingest refined model, compute CA-RMSD & Before/After Ramachandran comparison
  <PYTHON_EXE> scripts/15b_structure_refinement.py --run-dir <run_dir> --refined-file <path_to_refined_pdb_or_zip> [--refinement-source GalaxyRefine]
  ```

- **Outputs:**
  - `structures/step2_5b_refined_vaccine.pdb` (preferred docking-ready PDB handoff to Step 2.6 when present; otherwise Step 2.6 uses `structures/step2_5_final_vaccine.pdb`)
  - `tables/step2_5b_refinement_comparison.csv` and `tables/step2_5b_ramachandran_residues.csv`
  - `figures/step2_5b_refinement_comparison.png` (300 DPI refined Ramachandran plot plus Before/After comparison bar chart; caption in `figures/captions.json`)
  - `metrics/step2_5b_metrics.json` and `metrics/step2_5b_summary.md`

- **QC Gate & Post-Step:** Inspect `metrics/step2_5b_metrics.json`, verify stereochemical improvement and preserved fold (`ca_rmsd_angstrom`), confirm `step2_5b_summary.md` matches the metrics, and refresh the Module 2 Dashboard via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.6: Receptor–Vaccine Molecular Docking & Interface Bond Analysis (2-Phase Interactive Workflow)

- **MANDATORY Pre-Step Receptor Selection Rule (Before Phase 1):**
  1. Read `adjuvant_name` from `metrics/step2_5_metrics.json` (and consider the disease/target context).
  2. Recommend the biologically matched receptor:
     - `hBD-3`, `hBD-2`, `50S_L7_L12`, `RS-09` -> **TLR4/MD-2 (`PDB: 4G8A`, chains `A,C`)**
     - `Flagellin` / `FliC` -> **TLR5 (`PDB: 3V47`)**
     - `Lipoproteins` / `ESAT-6` / Gram-positive bacterial -> **TLR2 (`PDB: 2Z7X`)**
     - Viral / RNA-virus MESV -> **TLR3 (`PDB: 1ZIW`)** (or TLR4)
     - Custom target -> researcher-supplied `--receptor-pdb-id` or `--receptor-file`
  3. Ask the researcher for a brief confirmation before executing Phase 1 (`--prepare-docking --receptor-pdb-id <ID> --receptor-name "<NAME>"` or `--receptor-file <PATH>`).
- **Input Dependency:** Automatically selects `structures/step2_5b_refined_vaccine.pdb` if present, otherwise `structures/step2_5_final_vaccine.pdb`, and downloads/cleans the selected receptor from RCSB PDB (retaining chains `A,C` by default for `4G8A`, or all chains for other PDBs, or accepting `--receptor-file`).
- **Mandatory External Docking Consent Gate (Zero Silent Submission):** After Phase 1 prepares both Receptor and Ligand PDBs, **HDOCK** (`http://hdock.phys.hust.edu.cn/`) was **unreachable** (empty reply, 2026-12-21) and **ClusPro 2.0** (`https://cluspro.bu.edu/`) / **HADDOCK 2.4** / **Chai** are **account/key-gated** — docking is prepare-only unless the researcher provides their own account route; **MUST explicitly ask the user for confirmation and preferred server choice BEFORE sending any external request** (zero silent submission, no account creation, no fabricated docking score).
- **2-Phase Interactive Execution Rule:**
  1. **Phase 1 — Prepare PDBs & Ask Server/Submission Confirmation (`--prepare-docking`):**
     - Run `<PYTHON_EXE> scripts/16_molecular_docking.py --run-dir <run_dir> --prepare-docking` (**exits with code 3** — awaiting external docking results, not success).
     - Present the exact paths of both ready-to-upload PDB files to the user:
       - **Receptor PDB:** `<run_dir>/structures/step2_6_receptor_4g8a.pdb` (TLR4/MD-2)
       - **Ligand PDB:** `<run_dir>/structures/step2_6_ligand_vaccine.pdb` (winning MESV construct)
     - Present the servers with their automation status (**HDOCK** unreachable 2026-12-21, **ClusPro 2.0** / **HADDOCK 2.4** / **Chai** account-gated) and ask whether the user will upload manually with their own account and return the downloaded docked complex (`.pdb`, `.cif`, folder, or `.zip`, plus optional server docking score) before running Phase 2.
  2. **Phase 2 — Ingest Docked Complex & Generate Bond Analysis (`--docked-complex <path>`):**
     - Once the docked complex is available, run:
       `<PYTHON_EXE> scripts/16_molecular_docking.py --run-dir <run_dir> --docked-complex <path> [--server-name "<server>"] [--docking-score "<score>"] [--confidence-score "<score>"] [--ligand-rmsd "<rmsd>"]`
     - Optional Phase 2 metadata flags: `--confidence-score "<score>"` (docking confidence score reported by the server, e.g., HDOCK `0.9557`) and `--ligand-rmsd "<rmsd>"` (ligand RMSD reported by the docking server).
- **Outputs:**
  - `structures/step2_6_receptor_4g8a.pdb`, `structures/step2_6_ligand_vaccine.pdb`, `structures/step2_6_docked_complex.pdb`
  - `tables/step2_6_docking_summary.csv` and `tables/step2_6_interface_interactions.csv`
  - `figures/step2_6_docking_analysis.png` (clean bond-breakdown bar chart plus two-column receptor–vaccine bond ladder)
  - `figures/step2_6_docked_complex_3d.png` (300 DPI global and zoomed 3D docked-complex views showing receptor/vaccine backbones, salt bridges, hydrogen bonds, and non-overlapping interface-residue labels)
  - `metrics/step2_6_metrics.json` and `metrics/step2_6_summary.md`
- **Report Figures:** Phase 2 registers both figures in `metrics/step2_6_metrics.json` and `figures/captions.json`; the Module 2 report builder embeds both images with their captions in the Module 2 HTML dashboard.
- **HDOCK PDB Compatibility:** Phase 1 ensures the prepared receptor and ligand PDBs begin with `HEADER    PROTEIN` and use Unix `LF` line endings so HDOCK parses them as structural PDB inputs.
- **3D Publication Figure Visual QC Rule (MANDATORY):** After generating `figures/step2_6_docked_complex_3d.png`, the agent MUST visually inspect the rendered image (`read_file`) to confirm: (a) Panel A shows complete global complex geometry with clear chain colors, (b) Panel B clearly displays sticks and dashed H-bonds/salt bridges with `Å` units, and (c) **zero overlapping residue or distance labels** (and zero clipping outside panel borders). If any overlap, collision, or clipping is detected, adjust label offsets/camera framing and re-render before finalizing the HTML dashboard.
- **QC Gate & Post-Step:** Inspect `metrics/step2_6_metrics.json`, verify `status == "PASS"` (`>= 5` interface residue pairs and `>= 2` hydrogen bonds/salt bridges), confirm `step2_6_summary.md` matches the metrics, and refresh the Module 2 Dashboard via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.6b: Receptor–Vaccine Normal Mode Analysis & Dynamics Stability (`16b_nma_dynamics.py`)

- **Input Dependency:** Automatically loads `<run_dir>/structures/step2_6_docked_complex.pdb` (or `--complex-pdb <path>`) from Step 2.6 and calibrates against `<run_dir>/structures/step2_6_receptor_4g8a.pdb`.
- **Local CPU ANM NMA (Default — 6-Panel iMODS-Equivalent) + Optional External/MD Extensions (see External Servers & Options):** iMODS ingest via `--imods-dir`; OpenMM Colab notebook needs the researcher's Google account/GPU; fold-confidence gate blocks NMA on low-pLDDT folds fail-closed — report a blocked NMA, never bypass silently.
  - Executes pure-Python Anisotropic Network Model (ANM) Normal Mode Analysis on `CA–CA` elastic-network contacts (`--cutoff 15.0`, `--n-modes 20`), computing per-residue deformability, NMA B-factors & RMSF, eigenvalue stiffness spectrum, individual/cumulative mode variance, Dynamic Cross-Correlation Matrix (`DCCM`), and intermolecular ENM spring density.
  - Optionally ingests external iMODS output files via `--imods-dir <path>` and exports a ready-to-run Google Colab T4 GPU OpenMM MD notebook (`dynamics/step2_6b_openmm_colab.ipynb`) via `--export-openmm-colab` (enabled by default; `--no-export-openmm-colab` to skip).
- **Command & CLI Flags (`16b_nma_dynamics.py`):**
  ```bash
  <PYTHON_EXE> scripts/16b_nma_dynamics.py --run-dir <run_dir> [--complex-pdb <path>] [--cutoff 15.0] [--n-modes 20] [--imods-dir <path>] [--export-openmm-colab | --no-export-openmm-colab]
  ```
- **Outputs:**
  - `tables/step2_6b_nma_summary.csv` & `tables/step2_6b_residue_fluctuations.csv`
  - `figures/step2_6b_nma_stability.png` (300 DPI 6-panel iMODS-equivalent figure) & `.svg`
  - `dynamics/step2_6b_openmm_colab.ipynb` (optional T4 GPU explicit-solvent OpenMM MD protocol)
  - `metrics/step2_6b_metrics.json` & `metrics/step2_6b_summary.md`
- **QC Gate & Post-Step:** Inspect `metrics/step2_6b_metrics.json`, verify `connected_components == 1` and `qc_status == "PASS"`, confirm 3-section `step2_6b_summary.md`, and refresh the Module 2 Dashboard via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.7: Codon Optimization & Expression Readiness (E. coli K-12)

- **Input Dependency:** Automatically loads the confirmed winning construct from `metrics/step2_5_metrics.json` and `sequences/step2_4_eligible_constructs.fasta`.
- **Dual-Mode Execution:**
  - **Built-in JCat-Standard Optimization (Default, Zero-Key):** Uses *E. coli* K-12 highly expressed gene relative adaptiveness weights (`w_i`; Sharp & Li, 1987; Grote et al., 2005, JCat), appends a C-terminal 6xHis-tag (`HHHHHH`) and stop codon by default (`--no-his-tag` to omit the tag), and avoids internal BamHI, XhoI, NcoI, NdeI, EcoRI, HindIII, and Shine-Dalgarno (`AGGAGG`) motifs. Optionally pass `--balanced-sampling` to sample synonymous codons proportionally to *E. coli* K-12 weights instead of strict greedy max-`w_i`, with `--seed <int>` (default: `42`) for deterministic reproducibility.
  - **External JCat Server Ingestion (`--jcat-dna <path>`):** Optionally ingests an optimized DNA file downloaded from [JCat](https://www.jcat.de/) and performs the same translation, CAI, GC%, and restriction-site checks.
- **Zero-Placeholder DNA Rule:** Step 2.8 never generates synthetic or placeholder DNA. It uses authentic full-length expression vector sequences cached in `<run_dir>/data/vectors/` or supplied via `--vector-file` / `--snapgene-file`, performs real sequence-level restriction digestion and orientation-verified directional ligation, and verifies 100% exact translation directly from the exported SnapGene-compatible `.gb` file.
- **Command:**
  ```bash
  <PYTHON_EXE> scripts/17_codon_optimization.py --run-dir <run_dir> [--jcat-dna <path>] [--no-his-tag] [--balanced-sampling] [--seed 42]
  ```
- **Outputs:**
  - `sequences/step2_7_optimized_cds.fasta` (handoff to Step 2.8 In-Silico Cloning)
  - `tables/step2_7_codon_optimization_summary.csv` and `tables/step2_7_sliding_window_profile.csv`
  - `figures/step2_7_codon_optimization.png` (300 DPI) and `figures/step2_7_codon_optimization.svg` (vector; caption in `figures/captions.json`)
  - `metrics/step2_7_metrics.json` and `metrics/step2_7_summary.md`
- **QC Gate & Post-Step:** Inspect `metrics/step2_7_metrics.json`, verify `status == "PASS"` (`CAI >= 0.80`, `30% <= GC% <= 70%`, zero internal cloning-site conflicts, and 100% exact translation), confirm `step2_7_summary.md` matches the metrics, and refresh the Module 2 Dashboard via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.8: Dynamic In-Silico Cloning & Recombinant Plasmid Map

- **Input Dependency:** Automatically loads the codon-optimized CDS from `sequences/step2_7_optimized_cds.fasta` and metadata from `metrics/step2_7_metrics.json`.
- **MANDATORY Pre-Step Dynamic Vector Selection Rule:** Before running Step 2.8, inspect `metrics/step2_4_metrics.json` (GRAVY / solubility) and `metrics/step2_7_metrics.json` (expression host) and recommend the biologically matched vector rather than hardcoding one vector for every project:
  - Soluble *E. coli* subunit MESV (GRAVY `<= 0`) -> **`pET-28a(+)`** (`5,369 bp`, T7lac, KanR, 6xHis-tag; default 5' `BamHI` / 3' `XhoI`)
  - Hydrophobic / low-solubility *E. coli* MESV (GRAVY `> 0`) -> **`pET-32a(+)`** (`5,900 bp`, T7lac, TrxA solubility tag, AmpR)
  - Standard Ampicillin *E. coli* setup -> **`pET-21a(+)`** (`5,443 bp`, T7lac, AmpR)
  - DNA vaccine / mammalian expression -> **`pcDNA3.1(+)`** (`5,428 bp`, CMV promoter, AmpR/NeoR)
  - Custom lab vector -> researcher-provided `--vector-file <path.gb|.fasta>`
  Ask the researcher for a brief confirmation (or optional external SnapGene file via `--snapgene-file <path>`) before executing.
- **Zero-Placeholder DNA Rule:** Step 2.8 (`18_insilico_cloning.py`) never generates synthetic or placeholder DNA. It uses authentic full-length expression vector sequences cached in `<run_dir>/data/vectors/` (falling back to repo-level `data/vectors/`) or supplied via `--vector-file` / `--snapgene-file`, syncs `includes_6xHis_tag` from Step 2.7 (auto-selecting 5' `NcoI` + 3' `XhoI` when compatible so only one terminal His-tag is expressed, and warning on explicit `--enzyme-5p BamHI`), performs real sequence-level restriction digestion and orientation-verified directional ligation, and verifies 100% exact translation directly from the exported SnapGene-compatible `.gb` file.
- **Command:**
  ```bash
  <PYTHON_EXE> scripts/18_insilico_cloning.py --run-dir <run_dir> [--vector-name "pET-28a(+)"] [--enzyme-5p NcoI] [--enzyme-3p XhoI] [--vector-file <path>] [--snapgene-file <path>]
  ```
- **Outputs:**
  - `cloning/step2_8_recombinant_<vector>.gb` (SnapGene-compatible GenBank file) & `.fasta`
  - `tables/step2_8_cloning_summary.csv`, `tables/step2_8_plasmid_features.csv`, & `tables/step2_8_cloning_primers.csv`
  - `figures/step2_8_plasmid_map.png` (300 DPI circular map with directional arrowheads) & `.svg`, plus `figures/step2_8_virtual_gel.png` & `.svg`
  - `metrics/step2_8_metrics.json` & `metrics/step2_8_summary.md`
- **QC Gate & Post-Step:** Inspect `metrics/step2_8_metrics.json`, verify `status == "PASS"` (`internal_5p_cuts == 0`, `internal_3p_cuts == 0`, `orf_in_frame_verified == true`), confirm `step2_8_summary.md` matches the metrics, and refresh the Module 2 Dashboard via `<PYTHON_EXE> scripts/stage2_report_builder.py --run-dir <run_dir>`.

### Step 2.9: C-ImmSim Immune Simulation (2-Phase Interactive, Zero-Fabrication Workflow)

- **Input Dependency:** Automatically loads the confirmed winner construct ID from `metrics/step2_5_metrics.json` and mature protein sequence (without 6xHis cloning tag) from `sequences/step2_4_eligible_constructs.fasta`, plus dynamically recommends Host HLA alleles from `tables/step2_2c_master_selected_epitopes.csv` filtered against C-ImmSim's supported PSSM allele set (`A0101, A0201`, `B0702, B0801`, `DRB1_0101, DRB1_0401` fallback).
- **Zero-Fabrication & External Submission Consent Gate:** C-ImmSim (`https://cimmsim.iac.rm.cnr.it/`) is **account-gated, prepare-only** (see External Servers & Options) — a closed-source C++ simulator with no headless Python API. Step 2.9 never generates synthetic immune curves or invented titers. **Before submitting an external C-ImmSim job, ALWAYS ask the user for confirmation**, verify recommended alleles against the live C-ImmSim HLA-A / HLA-B / HLA-DR dropdown options (Phase 1 ranks candidates by `epitope_count * global_freq` and deprioritizes hyper-permissive outlier alleles such as `B5801`), and if any simulated allele yields `> 100` predicted hits in the PDF text pages, flag it explicitly in `metrics/step2_9_metrics.json["warnings"]`.
- **2-Phase Interactive Execution (Authenticated Browser Handoff Protocol):**
  1. **Phase 1 (`--prepare-simulation`, exits with code 3 — awaiting C-ImmSim results, not success; expected in normal flow):** Exports `immune_sim/step2_9_vaccine_for_cimmsim.fasta`, `immune_sim/step2_9_cimmsim_submission_guide.md` (with recommended Host HLA alleles and 3-dose parameters `1,84,168`, `1050` steps, `50 µL`, `Vaccine (no LPS)`), and `metrics/step2_9_submission_bundle.json`. Temporary guest sessions are prohibited (they block result archive downloads), and login details must never be requested in chat: if an interactive browser is available, open C-ImmSim and pause for direct researcher sign-in before populating parameters; otherwise, hand off the exported bundle for manual download.
  2. **Phase 2 (`--ingest-results <path>` / `--cimmsim-results <path>`):** Ingests authentic C-ImmSim outputs (`.zip`, `.tar.gz`, folder, `.dat`/`.txt`, `.png`/`.jpg`, or `.pdf`), deterministically digitizes Peak and Day-350 values (`Ag`, `IgM`, `IgG1`, `IgG2`, `BMem`, `TH1`, `TH2`, `THMem`, `TotTC`, `TCMem`, `IFN-g`, `IL-2`, `IL-12`, `EPinfect`, `th1_th2_ratio`, `prime_to_boost_ig_fold`) and per-allele binder counts, renders 300 DPI PNG + editable SVG (`figures/step2_9_immune_simulation.png` `A-F` & `figures/step2_9_innate_immunity.png` `G-J`), and writes `tables/step2_9_immune_summary.csv`, `metrics/step2_9_metrics.json` (including `central_tolerance_caveat`), and 3-section `metrics/step2_9_summary.md`.
- **Commands:**
  ```bash
  # Phase 1: Prepare FASTA, parameter sheet & submission bundle
  <PYTHON_EXE> scripts/19_immune_simulation.py --run-dir <run_dir> --prepare-simulation
  # Phase 2: Ingest authentic C-ImmSim results
  <PYTHON_EXE> scripts/19_immune_simulation.py --run-dir <run_dir> --ingest-results <path>
  ```
- **QC Gate & Post-Step:** Inspect `metrics/step2_9_metrics.json`, verify `status == "PASS"`, confirm `step2_9_summary.md` matches the metrics, enrich Module 2 literature citations via `<PYTHON_EXE> scripts/literature_grounding.py --run-dir <run_dir> --stage all` (NCBI E-utilities + Europe PMC with local `cache/literature/` and zero-fabrication PMID rule), and refresh both dashboards (`scripts/report_builder.py` and `scripts/stage2_report_builder.py`).
