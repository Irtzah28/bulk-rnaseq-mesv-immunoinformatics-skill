# `bulk-rnaseq-mesv-immunoinformatics-skill` (v2)

A **100% pure-Python, zero-R** modular immunoinformatics agent skill and end-to-end discovery pipeline covering:

1. **Module 1: Transcriptomic Target Discovery** — bulk RNA-seq differential expression, surfaceome/secretome prioritisation (`Steps 0.0 – 1.5`): NCBI GEO fetch -> cleaning & `edgeR::filterByExpr` -> PCA/outlier QC -> `PyDESeq2` + apeGLM shrinkage -> UniProtKB Swiss-Prot topology-aware surfaceome -> GO/KEGG/Reactome ORA.
2. **Module 2: Multi-Epitope Subunit Vaccine Design** — MESV design with structural and immune validation (`Steps 2.1a – 2.9` + optional `2.5b`, 17 tracked entries in `run_state.json`): ectodomain extraction -> 9-organ vital + pan-somatic HPA safety -> external-server antigen/allergen/toxin screening -> `TITLE/ABSTRACT` literature curation -> IEDB epitope prediction & 4-gate screening -> locus-separated HLA shortlisting & AFND population coverage -> compact `<= 400 aa` construct assembly & evaluation -> external-server 3D folding/validation -> TLR4/MD-2 docking -> CPU ANM NMA & Colab MD -> harmonized *E. coli* codon optimization -> `pET-28a(+)` in-silico cloning -> C-ImmSim immune simulation.

---

## Key v2 Highlights

- **Researcher-Driven External Server Architecture (`ARCH-V2-01` & `ENG-V2-16`; per-server automation status below):**
  - **Screening (`2.1c`, `2.2b`, `2.4`):** Default mode exports clean `.fasta` files + CSV return sheets with a `tools_used` provenance column, pauses at `AWAITING_EXTERNAL_SCREENING` (`run_state = AWAITING_USER_GATE`), and ingests completed peer-reviewed server outputs via `--ingest-screening` / `--external-scores` (see **External Servers & Options** below: VaxiJen v2.0 tumour `>= 0.4` manual-browser only / ANTIGENpro `>= 0.5` email-delivered, AllerCatPro 2.0 batch, ToxinPred2 hybrid `<= 0.6` / ToxinPred v1 peptide SVM `< 0.0`, IFNepitope hybrid/main for HTL/MHC-II IFN-gamma induction only, Protein-Sol PopAvrSol `0.45`). Local allergen/toxin/Kolaskar–Tongaonkar heuristics run only under explicit `--local-prescreen-only` (stamped as preliminary, non-publication).
  - **3D Folding (`2.5`):** Default mode exports `structures/step2_5_for_3d_server.fasta` + `structures/step2_5_af3_input.json`, prints the full lead construct FASTA verbatim, and pauses at `AWAITING_EXTERNAL_STRUCTURE` (`AWAITING_USER_GATE`). **ESMFold2** (Biohub, MIT, keyless trial endpoint, no PAE, pLDDT in B-factor column; `--structure-source esmfold2`) and ColabFold-notebook folds permit downstream docking when the fold gate passes; the ColabFold public API is **MSA-only**, Chai/Boltz hosted routes are account/key-gated, the legacy ESMFold API returns **HTTP 410**, and **AlphaFold 3 Server** sets `docking_permitted=False`. Passing `--structure-file <archive.zip>` automatically extracts into `structures/extracted_model/`, prefers `relaxed` over `unrelaxed` and `rank_001` / `model_0`, auto-detects `structure_source`, and verifies exact residue count & sequence match.
- **Scientific & Engineering Guards:**
  - **Topology & Safety (`2.1a`, `2.1b`, `2.1d`):** GPI-anchored ectodomain rescue, **9-organ** vital-tissue panel (including `skeletal muscle` and `retina`) + pan-somatic HPA safety gate, and `TITLE/ABSTRACT` literature curation with sensory/olfactory guards and `--include-caution` control.
  - **Epitopes & Coverage (`2.2a`–`2.2d`):** BepiPred-3.0 peak windowing + `sha256` per-protein caching, class-specific ranking (B-cell-only Kolaskar–Tongaonkar, Calis 2013 P4–P8 for CTL), parent-excluded near-self mimicry accounting, N-glyc motif penalty, and locus-separated Bui et al. HLA proxy paired with official IEDB AFND population coverage.
  - **Constructs (`2.3`, `2.4`):** Compact 3-adjuvant default panel (**`hBD-3`**, **`50S_L7_L12`**, **`RS09`**), `hBD-3` (`P81534`) *E. coli* expression caveats (6 Cysteines / bactericidal risk), `merged_epitope_audit` & `residual_penalty_breakdown`, automatic initiator `M` prepending (and ProtParam `M + seq` half-life handling), and unpaired/high-Cys developability penalties (`-0.10` when `total_cys >= 8` or `unpaired_cys >= 4`).
  - **Structure, Docking & Dynamics (`2.5`, `2.6`, `2.6b`):** Domain-split `adjuvant_mean_plddt` vs `epitope_core_mean_plddt`, 4-tier fold QC (`pLDDT >= 70` / `PAE < 10 A` restricted patches & disulfides; `INVALIDATED_BY_LOW_CONFIDENCE_FOLD` flagging), non-short-circuit license+fold docking gates with opt-in `--exploratory-override` (`EXPLORATORY_NOT_FOR_PUBLICATION`), non-colliding ligand chain `L`, uppercase PDB ID casing, 3-tier construct identity resolver, dynamic truncation failure (`> 10%`), clash reliability stamping (`UNREFINED_CLASH_ESTIMATE`), adjuvant engagement & blind-pose warnings, `--render-mode {fast,publication}` PyMOL timings, per-chain B-factor variance filtering, and chain-break (`CA-CA > 4.2 A`) + Step 2.6 clash propagation in ANM NMA.
  - **Cloning & Immune Sim (`2.7`, `2.8`, `2.9`):** Unified `w < 0.20` rare-codon fraction with tandem cluster breaker, synonymous homopolymer breaker (`>= 6` nt), harmonized `45.0–58.0%` GC target + 54-nt 5' GC window, Biopython `SeqIO.write` circular GenBank output (zero `GenBank/Scanner.py` warnings), and C-ImmSim `SIM_HORIZON_MISMATCH` guard with `end_of_run` / `actual_sim_steps` / `simulated_days` metrics (`day350` populated only when `simulated_days >= 340`) + `hla_panel_mismatch` metadata.
- **Governance, Telemetry & Offline Dashboards:**
  - Canonical [`scripts/stage2_schema.py`](scripts/stage2_schema.py) attaches `elapsed_seconds`, `execution_telemetry`, and failure metrics across Module 2.
  - [`scripts/run_state.py`](scripts/run_state.py) tracks atomic step states and staleness propagation across Module 1 and **all 17 Module 2 entries** (`step2_1a`–`step2_9` + `stage2_report`).
  - [`scripts/stage2_gate_renderer.py`](scripts/stage2_gate_renderer.py) renders deterministic, arithmetic-verified human-in-the-loop checkpoints.
  - Dual self-contained HTML dashboards ([`pipeline_report.html`](scripts/report_builder.py) and [`stage2_mesv_report.html`](scripts/stage2_report_builder.py)) with the vendored, SHA-256-checksummed [`3Dmol.js`](assets/3Dmol-min.js) viewer inlined (never downloaded from a CDN at build time; a missing/corrupt asset yields an honest "viewer unavailable offline" placeholder) and live verified PubMed/Europe PMC citations ([`scripts/literature_grounding.py`](scripts/literature_grounding.py)).

---

## Fail-Closed Safety Gates (critical-fix branch)

- **Raw counts only (Steps 0.0/1.1/1.3):** DESeq2's negative-binomial model assumes raw integer counts. Non-integer FPKM/TPM/normalized matrices, missing/non-numeric cells, infinities, and negatives are rejected with a non-zero exit and are never silently rounded or imputed to zero. Fractional estimated counts (e.g. Salmon/tximport) require the explicit `--allow-non-integer-counts` opt-in, which rounds and stamps outputs `non_publication` / `WARN`.
- **Screening ingest (Steps 2.1c/2.2b/2.4):** External CSVs must match the exported ID set exactly (no duplicates, extras, or missing rows), sequence length/SHA-256 identity is verified when template columns are present, and verdicts must agree with scores at the **named method's** threshold (VaxiJen tumour >= 0.4 vs ANTIGENpro probability >= 0.5 — never mix scales unnamed; AlgPred 2.0 < 0.3; ToxinPred2 hybrid <= 0.6 vs ToxinPred v1 peptide SVM < 0). Blank/contradictory evidence blocks PASS; `--fill-missing-local` fills only missing rows/cells with labelled local methods. Step 2.4 eligible FASTA contains overall-PASS constructs only.
- **B-cell allergen/toxin hits (Step 2.2b):** Allergen/toxin matches on Linear-B-cell epitopes FAIL outright (IgE-mediated allergy is an antibody-epitope risk); there is no CAUTION downgrade. Absent external T-cell antigenicity is labelled `NOT_GATED`, not PASS.
- **Vital-tissue safety (Step 2.1b):** Only clean `SAFE` passes by default. Caution tiers (vital CAUTION, mucosal/other-somatic caution, high-immune caution) require explicit `--allow-caution` and are stamped `caution_override` in CSV/FASTA/metrics; `--exclude-high-mucosal`/`--exclude-high-immune` vetoes still win. Incomplete organ/immune coverage is `NOT_EVALUATED`, never SAFE; UNSAFE/unverified never pass.
- **Docking/NMA identity (Steps 2.6/2.6b):** Chain identity is verified by exact sequence against the expected construct and prepared receptor before any interface metric or PRODIGY delta-G is computed (delta-G is stamped exploratory). Concatenated PDBs, mislabelled chains, and missing vaccine chains fail with `FAIL_IDENTITY_MISMATCH` and exit code 2; a failed ingest never overwrites a previous good complex, and NMA refuses failed/doctored Step 2.6 results.
- **Regression tests:** `python -m pytest tests/ -q`.

## Exit Codes & Orchestration (B-16)

Every script follows one exit-code standard (also in each script's `--help` epilog and [`scripts/exit_codes.py`](scripts/exit_codes.py)):

| Exit | Meaning | Orchestration |
| :---: | :--- | :--- |
| `0` | `PASS` / `WARN` / `CONDITIONAL` completed | May proceed downstream; read warnings in metrics. |
| `1` | `FAIL` / `FAILED` / error — including **zero candidates passing a safety/screening gate**, zero genes retained (1.1), zero DEGs at chosen thresholds (1.3), zero epitopes/constructs/targets | Stop. Metrics are written before exiting; do not proceed on empty handoffs. |
| `2` | Validation / identity / input errors where already used (e.g. docking identity mismatch, empty 2.1a handoff, report builder required metrics missing/corrupt) | Stop; fix the input/identity problem. |
| `3` | **Awaiting external/user gate**: export/prepare finished, researcher action required (2.1c/2.2b/2.4 screening export, 2.5 structure export, 2.5b `--export-guide`, 2.6 `--prepare-docking`, 2.9 `--prepare-simulation`) | **Not success.** Stop and resume with the ingest invocation after the researcher returns results. |

Awaiting is deliberately non-zero so `set -e` sequencing cannot silently proceed past an unfinished gate: in a normal end-to-end run the 2.5 export and 2.9 prepare steps **will exit 3** — handle exit 3 as "pause for researcher", not as failure and not as completion. `run_state.py --status` exits `1` if any step is `STALE`/`FAILED`, else `3` if any step is `AWAITING_USER_GATE`, else `0`. Report builders exit `2` when required metrics are missing/corrupt, and `0` with a stale/awaiting/failed banner (and non-PASS badges) when they compile such steps. Deliberate `WARN`-exit-0 results: Step 1.2 QC warnings, Step 1.5 zero enriched terms (no enrichment is defensible biology; never labelled PASS), Step 2.2d zero population coverage, Step 2.5b WARN refinement, and caution-override-only Step 2.1b passes (stamped).

## External Servers & Options (verified live 2026-12-21)

Authoritative detail: `SKILL.md` "External Servers & Options"; code-emitted guidance mirrors it from `scripts/stage2_schema.py` (`EXTERNAL_SERVER_GUIDANCE`). Universal rules: explicit researcher consent before any external submission; never bypass Cloudflare/CAPTCHA/account gates or claim automation that did not happen; tell the researcher exactly which external checks remain outstanding; **never fabricate scores** (blank = not evaluated; `--fill-missing-local` is labelled preliminary); record provenance per result (server + model/version, UTC timestamp, exact options/thresholds, input sequence SHA-256, job IDs, raw output files); ingest is fail-closed (exact ID set, length/SHA-256 identity, verdict/score consistency at the named method's threshold). Every score below is a prediction, not proof, and never substitutes for remaining gates or wet-lab validation.

| Gate | Server (URL) | Options / threshold | Automation status |
| :--- | :--- | :--- | :--- |
| 2.1c / 2.4 antigenicity | VaxiJen v2.0 (https://www.ddg-pharmfac.net/vaxijen/VaxiJen/VaxiJen.html) | **tumour** model, `>= 0.4`, one sequence at a time | **Manual browser only** — Cloudflare-blocked to programmatic and automated-browser clients |
| 2.1c / 2.4 antigenicity (alt.) | ANTIGENpro via SCRATCH (https://scratch.proteomics.igb.uci.edu/) | One sequence per submission, tick **only ANTIGENpro**, probability `>= 0.5`, name it in `antigenicity_method` | **Email-delivered** (email mandatory, 30+ min; different model from VaxiJen — never mix scales) |
| 2.1c / 2.2b / 2.4 allergenicity | AllerCatPro 2.0 (https://allercatpro.bii.a-star.edu.sg/) | Batch <= 50; sacrificial dummy + reported-length verification (B-18); "no evidence" ≠ proven non-allergen | **Programmatic OK** (AllerTOP is Cloudflare-blocked, manual only; AlgPred 2.0 score `< 0.3` if used) |
| 2.1c / 2.4 toxicity | ToxinPred2 (https://webs.iiitd.edu.in/raghava/toxinpred2/) | Hybrid score, Non-Toxin `<= 0.6`; name method (B-17) | Researcher/consented submission |
| 2.2b toxicity | ToxinPred v1 (https://webs.iiitd.edu.in/raghava/toxinpred/) | Peptide SVM, Non-Toxin `< 0.0` (ToxinPred2 on 8–20-mers is out-of-domain, secondary only) | Researcher/consented submission |
| 2.2b Gate 4 | IEDB (https://api-nextgen-tools.iedb.org/api/v1/pipeline) | Class-I immunogenicity; epitope prediction + population coverage APIs work | Immunogenicity API **unreachable from test VM** 2026-12-21 — save payload, retry/manual-submit, never invent |
| 2.2b HTL IFN-gamma | IFNepitope (https://webs.iiitd.edu.in/raghava/ifnepitope/predict.php) | **HTL/MHC-II epitopes only** (never CTL/B-cell); `method=hybrid`, `model=main`; no user threshold (POSITIVE > 0, NEGATIVE < 0); >30-mers rejected; record `ifnepitope_score`/`ifnepitope_verdict`/`ifnepitope_method` (MERCI or SVM) | **Programmatic OK** (verified 2026-12-21; email optional). Simple alphanumeric/underscore FASTA IDs only (hyphens corrupt results); fetch `result_page.php` directly (refresh page always shows processing); save raw HTML (deleted within 5 days). Missing result = `NOT_EVALUATED`, never assumed inducer; local `ifng_verdict` is preliminary and a NEGATIVE contradicts it |
| 2.4 solubility | Protein-Sol (https://protein-sol.manchester.ac.uk/) | Scaled solubility vs **PopAvrSol 0.45**; heed transmembrane-region warning | Researcher/consented submission; blank blocks strict PASS |
| 2.5 folding | ESMFold2 (Biohub, MIT, keyless trial endpoint) | No PAE; pLDDT in B-factor column; `--structure-source esmfold2` | **Programmatic OK** (trial terms); legacy ESMFold API **HTTP 410** |
| 2.5 folding | ColabFold notebook | Public API is **MSA-only** — save MSAs, notebook route for PAE-bearing fold | Researcher's Google account/browser; Chai/Boltz hosted account/key-gated; AF3 Server non-commercial (`docking_permitted=False`) |
| 2.6 docking | HDOCK / ClusPro / HADDOCK / Chai | Prepare receptor+ligand PDBs, ingest top complex (exact chain identity, B-05); ΔG exploratory | HDOCK **unreachable** (empty reply); ClusPro/HADDOCK/Chai **account-gated, prepare-only** |
| 2.6b NMA | Local ANM; optional iMODS / OpenMM Colab | Fold-confidence gate blocks low-pLDDT folds fail-closed | iMODS ingest via `--imods-dir`; Colab needs researcher's Google account/GPU |
| 2.9 immune sim | C-ImmSim (https://cimmsim.iac.rm.cnr.it/) | Prepared seed/volume/steps/injections 1/84/168/HLA guide; ingest authentic archive only | **Account-gated, prepare-only**; no guest sessions, never ask for credentials |

## Installation & Setup

### Option 1 — Universal Agent Skills CLI (Recommended for AI Agents)

```bash
npx skills add Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill
```

This skill follows the Agent Skills (`SKILL.md`) open standard and is **format-compatible** with **Claude Code**, **Google Antigravity**, **Cursor**, **Codex CLI**, **Gemini CLI**, and **VS Code** (Copilot / Cline / Roo). The skill has been used in **Google Antigravity** and **VS Code (GitHub Copilot)**, and end-to-end validated in a Linux agent environment (Python 3.12.3) on two real datasets (GSE50760 and GSE268487; see Limitations & Validation Status). Claude Code, Codex CLI, Cursor and Gemini CLI are format-compatible via the same standard but have not yet been individually run-tested. The host agent must be able to execute shell commands, and the system needs Python 3.12+ plus internet access for the GEO/UniProt/IEDB APIs. After installing, ask the agent to bootstrap the environment with `python scripts/setup_env.py`.

### Option 2 — Local `.venv` Setup (Standalone CLI)

```bash
git clone https://github.com/Irtzah28/bulk-rnaseq-mesv-immunoinformatics-skill.git
cd bulk-rnaseq-mesv-immunoinformatics-skill

# Option A: Automated environment bootstrapper (Python 3.12+; tested on Python 3.12.3)
python scripts/setup_env.py

# Option B: Manual venv + pip install
python -m venv .venv
# Windows:
.venv\Scripts\python.exe -m pip install -r requirements.txt
# Linux/macOS:
# .venv/bin/python -m pip install -r requirements.txt
```

**Python requirement: Python 3.12+ (tested on Python 3.12.3 only).** The pinned dependencies in [`requirements.txt`](requirements.txt) (`numpy`, `scipy`, `scikit-learn`, `anndata`, `pydeseq2`, …) declare `Requires-Python >=3.12`, so the pinned set cannot even resolve on Python 3.10/3.11; earlier claims of support back to 3.10 do not hold for these pins. Supporting older Pythons would need a separate, separately tested pin set. Dependencies are exact-pinned (`==`) for reproducibility; see the header of `requirements.txt`.

*(In the commands below, substitute `.venv/bin/python` for `.venv\Scripts\python.exe` on Linux/macOS.)*

---

## Modular 3-Mode Execution

- **Mode A — Bulk RNA-Seq Only (Module 1):** Run `00`–`05` (or any single step) and refresh `reports/pipeline_report.html`.
- **Mode B — Direct MESV Design (Module 2 Only):** Skip Module 1 and pass custom protein FASTAs or UniProt IDs directly into `06_ectodomain_extraction.py`.
- **Mode C — End-to-End (Module 1 -> Module 2):** Run Module 1 through Step `1.4`/`1.5` and hand off `tables/step1_4_target_proteins.fasta` into Module 2.

---

## Module 1: Transcriptomic Target Discovery — Pipeline Map (`Steps 0.0 – 1.5`)

| Step | Script | Key Method / Current Default |
| :--- | :--- | :--- |
| **0.0** | [`00_fetch_geo.py`](scripts/00_fetch_geo.py) | Multi-species NCBI GEO Series Matrix & raw counts fetch (multi-platform merge, pairing detection, `run_manifest.json`). |
| **1.1** | [`01_ingest_clean.py`](scripts/01_ingest_clean.py) | Dynamic ingestion, native multi-arm group mapping (`--group-map-json`), group-aware `edgeR::filterByExpr`, `--dry-run`. |
| **1.2** | [`02_exploratory_qc.py`](scripts/02_exploratory_qc.py) | `log2(CPM+1)`, SVD PCA with covariate $R^2$, separated `median_r`/`min_r`, within-group MAD outlier diagnostics. |
| **1.3** | [`03_differential_expression.py`](scripts/03_differential_expression.py) | `PyDESeq2` NB-GLM + apeGLM LFC shrinkage, pairing/rank guard, biotype audit, MyGene.info v3 mapping, Volcano/MA plots. |
| **1.4** | [`04_target_prioritization.py`](scripts/04_target_prioritization.py) | Run-dir-scoped cached Swiss-Prot human proteome (`<run_dir>/cache/`, checksummed provenance; cache-missing genes always REST-queried and merged), Tier 1 (TM+EC/GPI) / Tier 2 (SP-Secreted) / Excluded Tier 3, `--vaccine-context` (`cancer_taa`, `senolytic`, `host_surfaceome`). |
| **1.5** | [`05_pathway_enrichment.py`](scripts/05_pathway_enrichment.py) | Expressed-gene-background ORA (`GO:BP`, `GO:MF`, `GO:CC`, `KEGG`, `Reactome`) via g:Profiler REST API. |
| **UI 1** | [`report_builder.py`](scripts/report_builder.py) | Builds self-contained `reports/pipeline_report.html` and writes `stage1_handoff.json`. |

---

## Module 2: Multi-Epitope Subunit Vaccine Design — Pipeline Map (`Steps 2.1a – 2.9` + Optional `2.5b`)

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
| **2.5** | [`15_structure_validation.py`](scripts/15_structure_validation.py) | **Default (`ENG-V2-16`):** exports FASTA + AF3 JSON (`AWAITING_EXTERNAL_STRUCTURE`); `--structure-file <path.zip>` auto-extracts & validates ColabFold/Boltz-1/2/Chai-1 (AF3 sets `docking_permitted=False`). 4-region Ramachandran, domain-split pLDDT, 4-tier fold QC. **Fail-closed (B-06):** favoured `<50%` or disallowed `>10%` FAILs (non-zero exit, no docking); pLDDT is read from B-factors only for known pLDDT-encoding predictors (otherwise `null`); source auto-detection needs unambiguous server artefacts, else `unknown` with `docking_permitted=False` until `--structure-source` is declared; sequence identity is verified before the prior final PDB is replaced. |
| **2.5b** | [`15b_structure_refinement.py`](scripts/15b_structure_refinement.py) | Optional GalaxyRefine ingestion with CA-RMSD & before/after Ramachandran comparison. |
| **2.6** | [`16_molecular_docking.py`](scripts/16_molecular_docking.py) | Receptor–vaccine docking prepare/ingest (HDOCK unreachable 2026-12-21; ClusPro/HADDOCK/Chai account-gated, prepare-only): non-colliding chain `L`, uppercase PDB IDs, 3-tier construct resolver, truncation & clash reliability gates, `--exploratory-override`, `--render-mode {fast,publication}`. |
| **2.6b** | [`16b_nma_dynamics.py`](scripts/16b_nma_dynamics.py) | Pure-Python CPU ANM NMA (per-chain B-factor variance filter, chain-break & RMSF warnings, Step 2.6 clash propagation) + Colab T4 OpenMM MD notebook export. |
| **2.7** | [`17_codon_optimization.py`](scripts/17_codon_optimization.py) | Harmonized *E. coli* K-12 optimization (`CAI 0.80–0.92`, `GC 45.0–58.0%`, 54-nt 5' GC window, unified `w < 0.20` rare-codon cluster & homopolymer breakers, `5' mRNA ΔG`). |
| **2.8** | [`18_insilico_cloning.py`](scripts/18_insilico_cloning.py) | Authentic sequence-level `pET-28a(+)` cloning (NcoI residue-2 guard, ORF/strand checks, primers, virtual gel) + Biopython `SeqIO.write` circular GenBank export. |
| **2.9** | [`19_immune_simulation.py`](scripts/19_immune_simulation.py) | Two-phase account-gated C-ImmSim workflow, prepare-only (`--prepare-simulation` -> researcher runs it -> `--ingest-results <path>`), `SIM_HORIZON_MISMATCH` guard, `end_of_run`/`actual_sim_steps`/`simulated_days`, `hla_panel_mismatch`, `TReg`/`IL-10`/`TGF-b` extraction. |
| **UI 2** | [`stage2_report_builder.py`](scripts/stage2_report_builder.py) | Builds self-contained `reports/stage2_mesv_report.html` with embedded `3Dmol.js` viewers and literature citations. |

### Shared Infrastructure & Governance

| Script | Role |
| :--- | :--- |
| [`setup_env.py`](scripts/setup_env.py) | Automated Python 3.12+ `.venv` bootstrapper (tested 3.12.3) and wheel-safe dependency check. |
| [`exit_codes.py`](scripts/exit_codes.py) | Canonical exit-code/status discipline + report badge mapping (see Exit Codes below). |
| [`stage1_utils.py`](scripts/stage1_utils.py) | Module 1 telemetry, SHA-256 `config_hash`, and atomic JSON/text helpers. |
| [`stage2_schema.py`](scripts/stage2_schema.py) | Canonical Module 2 filenames, keys, `attach_stage2_telemetry`, and `write_stage2_failure_metrics`. |
| [`run_state.py`](scripts/run_state.py) | Atomic `run_state.json`, `RUN_PROGRESS.md`, staleness propagation, and `stage1_handoff.json`. |
| [`stage2_gate_renderer.py`](scripts/stage2_gate_renderer.py) | Deterministic human-in-the-loop gate Markdown renderer with arithmetic consistency assertions. |
| [`literature_grounding.py`](scripts/literature_grounding.py) | Live NCBI E-utilities & Europe PMC PMID grounding with local JSON cache. |
| [`fetch_external_screening.py`](scripts/fetch_external_screening.py) | Optional batch helper querying **only** AllerCatPro 2.0 + IEDB Class-I immunogenicity (unreachable from test VM 2026-12-21); VaxiJen/AllerTOP/ANTIGENpro/ToxinPred/Protein-Sol columns stay blank for the manual route. |

---

## Quick-Start Examples

```bash
# Module 1 example (GEO fetch -> ingestion -> dashboard)
.venv\Scripts\python.exe scripts/00_fetch_geo.py --gse GSE52778 --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/01_ingest_clean.py --counts results/GSE52778_run/data/GSE52778_raw_counts.tsv --metadata results/GSE52778_run/data/GSE52778_metadata.csv --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/report_builder.py --run-dir results/GSE52778_run

# Module 2 external screening export -> researcher return CSV -> ingest (e.g. Step 2.4)
# NOTE: the export invocation exits 3 (awaiting researcher action), not 0.
.venv\Scripts\python.exe scripts/14_construct_evaluation.py --run-dir results/GSE52778_run
.venv\Scripts\python.exe scripts/14_construct_evaluation.py --run-dir results/GSE52778_run --ingest-screening results/GSE52778_run/tables/step2_4_external_template.csv

# Module 2 external 3D folding export -> native .zip auto-extract & validation (Step 2.5)
# NOTE: the export invocation exits 3 (awaiting researcher structure), not 0.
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


## Limitations & Validation Status

- **Validation scope:** End-to-end validated on two real datasets: GSE50760 (colorectal cancer vs normal colon, 18 vs 18, `cancer_taa`; 2,312 DEGs, 220 prioritised targets) and GSE268487 (replicative senescent vs proliferating human lung fibroblasts, 3 vs 3, `senolytic`; 8,942 DEGs, 917 prioritised targets; Module 2 step 2.1 handoff tested to the researcher sign-off gate), with 255 regression tests. The skill has also been used in Google Antigravity and VS Code (GitHub Copilot). Other contexts/agents remain unvalidated until benchmarked, and each future benchmark dataset will be named here.
- **Module 1 (Transcriptomic Target Discovery) scope:** Human bulk RNA-seq with integer raw counts and a case-vs-control design. FPKM/TPM-only matrices are rejected fail-closed (they are not valid DESeq2 input); single-cell, microarray, and pathogen-vaccine contexts are out of scope.
- **External gates:** Several Module 2 (Multi-Epitope Subunit Vaccine Design) checks are manual or account-gated by design (e.g. VaxiJen, ANTIGENpro, docking servers, C-ImmSim). The skill documents the verified server/options/thresholds and instructs the agent to tell the researcher which checks remain; it never fabricates external scores. Local prescreen scores are preliminary, not substitutes for external evidence.
- **IFNepitope:** Integrated as a documented IFN-gamma claim filter for HTL/MHC-II epitopes with fail-closed ingest validation; there is no auto-fetch mode yet.
- **Constructs are in-silico designs** for researcher decision support, not validated vaccine candidates. Wet-lab validation is required for any candidate claim.
- **Licence:** MIT (see [`LICENSE`](LICENSE)); vendored third-party code and external-server terms are listed in [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md). Citation metadata: [`CITATION.cff`](CITATION.cff).

## Scope, Privacy & License Notes

- **Host-Derived Scope:** Module 1 supports human host-derived **Cancer TAA** (`cancer_taa`) and **Senolytic** (`senolytic`) bulk RNA-seq vaccine workflows (plus `host_surfaceome` fallback). Pathogen vaccines are out of scope.
- **Data Privacy:** Raw count matrices and metadata are processed strictly locally. External web-server submissions (screening, 3D folding, docking, C-ImmSim) are **researcher-driven / consent-gated** with zero silent uploads.
- **Structure Licensing:** AlphaFold 3 Server outputs carry non-commercial terms and automatically set `docking_permitted=False` in Step `2.5`; use open-license predictors (ColabFold, Boltz-1/2, Chai-1) when proceeding to Step `2.6` docking.
