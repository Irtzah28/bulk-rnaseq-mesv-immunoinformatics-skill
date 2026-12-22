#!/usr/bin/env python3
"""
Canonical Stage 2 Schema, Artifact Filenames, Metric Keys & Shared Telemetry Helpers.

Single source of truth imported by Stage 2 scripts, `stage2_gate_renderer.py`,
`stage2_report_builder.py`, and `run_state.py` to prevent filename/key drift.
"""

from __future__ import annotations

import hashlib
import json
import socket
import urllib.error
import math
import os
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Sequence

STAGE2_STEP_IDS: tuple[str, ...] = (
    "step2_1a",
    "step2_1b",
    "step2_1c",
    "step2_1d",
    "step2_2a",
    "step2_2b",
    "step2_2c",
    "step2_2d",
    "step2_3",
    "step2_4",
    "step2_5",
    "step2_6",
    "step2_6b",
    "step2_7",
    "step2_8",
    "step2_9",
    "stage2_report",
)

STAGE2_FILES: Dict[str, str] = {
    # Step 2.1a: Ectodomain Extraction
    "step2_1a_csv": "tables/step2_1a_ectodomains.csv",
    "step2_1a_fasta": "tables/step2_1a_ectodomains.fasta",
    "step2_1a_metrics_json": "metrics/step2_1a_metrics.json",
    # Step 2.1b: Vital-Tissue Safety
    "step2_1b_csv": "tables/step2_1b_vital_tissue_safety.csv",
    "step2_1b_safe_fasta": "tables/step2_1b_safe_ectodomains.fasta",
    "step2_1b_metrics_json": "metrics/step2_1b_metrics.json",
    # Step 2.1c: Antigen Screening
    "step2_1c_csv": "tables/step2_1c_antigen_screening.csv",
    "step2_1c_screened_fasta": "tables/step2_1c_screened_antigens.fasta",
    "step2_1c_external_template_csv": "tables/step2_1c_external_template.csv",
    "step2_1c_metrics_json": "metrics/step2_1c_metrics.json",
    # Step 2.1d: Target Evidence Curation
    "step2_1d_curation_csv": "tables/step2_1d_target_evidence_curation.csv",
    "step2_1d_dossier_csv": "tables/step2_1d_target_selection_dossier.csv",
    "step2_1d_priority_fasta": "sequences/step2_1d_curated_priority_targets.fasta",
    "step2_1d_metrics_json": "metrics/step2_1d_metrics.json",
    # Step 2.2a: Epitope Prediction
    "step2_2a_raw_csv": "tables/step2_2a_predictions_raw.csv",
    "step2_2a_per_protein_csv": "tables/step2_2a_per_protein_summary.csv",
    "step2_2a_unique_csv": "tables/step2_2a_unique_epitopes.csv",
    "step2_2a_unique_fasta": "sequences/step2_2a_unique_epitopes.fasta",
    "step2_2a_bcell_regions_csv": "tables/step2_2a_bcell_regions.csv",
    "step2_2a_metrics_json": "metrics/step2_2a_metrics.json",
    # Step 2.2b: Epitope Screening
    "step2_2b_raw_csv": "tables/step2_2b_epitope_screening_raw.csv",
    "step2_2b_passed_csv": "tables/step2_2b_epitope_screening_passed.csv",
    "step2_2b_waterfall_csv": "tables/step2_2b_screening_waterfall.csv",
    "step2_2b_screened_fasta": "sequences/step2_2b_screened_epitopes.fasta",
    "step2_2b_external_template_csv": "tables/step2_2b_external_template.csv",
    "step2_2b_metrics_json": "metrics/step2_2b_metrics.json",
    # Step 2.2c: Epitope Shortlisting
    "step2_2c_master_csv": "tables/step2_2c_master_selected_epitopes.csv",
    "step2_2c_protein_summary_csv": "tables/step2_2c_protein_selection_summary.csv",
    "step2_2c_selected_fasta": "sequences/step2_2c_selected_vaccine_epitopes.fasta",
    "step2_2c_metrics_json": "metrics/step2_2c_metrics.json",
    # Step 2.2d: Population Coverage
    "step2_2d_coverage_csv": "tables/step2_2d_population_coverage.csv",
    "step2_2d_summary_csv": "tables/step2_2d_population_coverage_summary.csv",
    "step2_2d_allele_csv": "tables/step2_2d_allele_contribution.csv",
    "step2_2d_metrics_json": "metrics/step2_2d_metrics.json",
    # Step 2.3: Construct Assembly
    "step2_3_arch_csv": "tables/step2_3_construct_architecture.csv",
    "step2_3_components_csv": "tables/step2_3_construct_components.csv",
    "step2_3_junction_csv": "tables/step2_3_junction_audit.csv",
    "step2_3_consensus_csv": "tables/step2_3_merged_consensus_provenance.csv",
    "step2_3_constructs_fasta": "tables/step2_3_mesv_constructs.fasta",
    "step2_3_metrics_json": "metrics/step2_3_metrics.json",
    # Step 2.4: Construct Evaluation
    "step2_4_eval_csv": "tables/step2_4_construct_evaluation.csv",
    "step2_4_eligible_fasta": "tables/step2_4_eligible_constructs.fasta",
    "step2_4_external_template_csv": "tables/step2_4_external_template.csv",
    "step2_4_metrics_json": "metrics/step2_4_metrics.json",
    # Step 2.5 / 2.5b: 3D Structure Validation & Refinement
    "step2_5_pdb": "structures/step2_5_final_vaccine.pdb",
    "step2_5_summary_csv": "tables/step2_5_structure_summary.csv",
    "step2_5_ramachandran_csv": "tables/step2_5_ramachandran_residues.csv",
    "step2_5_metrics_json": "metrics/step2_5_metrics.json",
    "step2_5b_pdb": "structures/step2_5b_refined_vaccine.pdb",
    "step2_5b_metrics_json": "metrics/step2_5b_metrics.json",
    # Step 2.6 / 2.6b: Docking & NMA Dynamics
    "step2_6_complex_pdb": "structures/step2_6_docked_complex.pdb",
    "step2_6_summary_csv": "tables/step2_6_docking_summary.csv",
    "step2_6_interactions_csv": "tables/step2_6_interface_interactions.csv",
    "step2_6_metrics_json": "metrics/step2_6_metrics.json",
    "step2_6b_summary_csv": "tables/step2_6b_nma_summary.csv",
    "step2_6b_fluctuations_csv": "tables/step2_6b_residue_fluctuations.csv",
    "step2_6b_metrics_json": "metrics/step2_6b_metrics.json",
    # Step 2.7: Codon Optimization
    "step2_7_summary_csv": "tables/step2_7_codon_optimization_summary.csv",
    "step2_7_cds_fasta": "tables/step2_7_optimized_cds.fasta",
    "step2_7_profile_csv": "tables/step2_7_sliding_window_profile.csv",
    "step2_7_metrics_json": "metrics/step2_7_metrics.json",
    # Step 2.8: In-Silico Cloning
    "step2_8_summary_csv": "tables/step2_8_cloning_summary.csv",
    "step2_8_primers_csv": "tables/step2_8_cloning_primers.csv",
    "step2_8_features_csv": "tables/step2_8_plasmid_features.csv",
    "step2_8_plasmid_fasta": "cloning/step2_8_recombinant_plasmid.fasta",
    "step2_8_plasmid_gb": "cloning/step2_8_recombinant_plasmid.gb",
    "step2_8_metrics_json": "metrics/step2_8_metrics.json",
    # Step 2.9: C-ImmSim Immune Simulation
    "step2_9_summary_csv": "tables/step2_9_immune_summary.csv",
    "step2_9_timecourse_csv": "tables/step2_9_timecourse_peaks.csv",
    "step2_9_vaccine_fasta": "immune_sim/step2_9_vaccine_for_cimmsim.fasta",
    "step2_9_guide_md": "immune_sim/step2_9_cimmsim_submission_guide.md",
    "step2_9_bundle_json": "metrics/step2_9_submission_bundle.json",
    "step2_9_metrics_json": "metrics/step2_9_metrics.json",
    # Stage 2 Report
    "stage2_report_html": "reports/stage2_mesv_report.html",
    "stage2_report_metrics_json": "metrics/stage2_report_metrics.json",
}

STAGE2_KEYS: Dict[str, str] = {
    "orf_in_frame_verified": "orf_in_frame_verified",
    "curated_priority_exported": "curated_priority_exported",
    "include_caution": "include_caution",
    "fold_status": "fold_status",
    "docking_permitted": "docking_permitted",
    "structure_source": "structure_source",
    "execution_telemetry": "execution_telemetry",
    "elapsed_seconds": "elapsed_seconds",
    "fallbacks_used": "fallbacks_used",
}


# ---------------------------------------------------------------------------
# Fail-closed external-screening ingest validation (B-02)
#
# The export-and-ingest design is Stage 2's main safety claim: antigen /
# allergen / toxin verdicts come from peer-reviewed external servers. That
# claim collapses if ingest trusts a free-text verdict over a contradictory
# numeric score, treats blank evidence as evaluated, or silently drops
# duplicate/extra/missing rows -- scores from another sequence, segment or
# stale run could then clear safety gates for a human self-antigen vaccine.
# These helpers enforce: exact gate-specific verdict vocabularies (no
# substring matching, no ambiguous yes/no/pass/fail), verdict/score
# consistency against the named threshold, finite scores, exact ID-set
# equality, and sequence identity via SHA-256.
# ---------------------------------------------------------------------------

SCREENING_BLANK_TOKENS = {"", "nan", "none", "null", "na", "n/a", "-"}

# gate -> (pass verdicts, fail verdicts), normalized lowercase, spaces and
# hyphens preserved as written here (normalization collapses underscores).
GATE_VERDICTS: Dict[str, tuple[frozenset, frozenset]] = {
    "antigenicity": (
        frozenset({"antigen", "antigenic", "probable antigen"}),
        frozenset({"non-antigen", "nonantigen", "non-antigenic", "nonantigenic",
                   "probable non-antigen", "probable nonantigen"}),
    ),
    "allergenicity": (
        frozenset({"non-allergen", "nonallergen", "no evidence",
                   "no evidence of allergenicity", "not allergen"}),
        frozenset({"allergen", "allergenic", "evidence of allergenicity"}),
    ),
    "toxicity": (
        frozenset({"non-toxin", "nontoxin", "non-toxic", "nontoxic", "not toxin"}),
        frozenset({"toxin", "toxic"}),
    ),
}


def resolve_toxin_threshold(method_text: Any = "") -> float:
    """Score threshold for the named toxin server (B-17).

    ToxinPred v1 reports an SVM decision value (toxin when >= 0.0);
    ToxinPred2/3 report a hybrid probability-like score whose server
    default threshold is 0.6 (toxin when > 0.6, so a score of exactly
    0.6 is Non-Toxin and the pass boundary is score < 0.6 + epsilon --
    encoded here as 0.6 with the lt direction plus verdict consistency;
    a score of exactly 0.6 with a Non-Toxin verdict is handled by
    derive_gate_status callers via this threshold value 0.6000001).
    The pipeline's own export directs researchers to ToxinPred2, so
    applying the v1 0.0 threshold to genuine ToxinPred2 scores
    (e.g. 0.32 Non-Toxin) manufactured verdict/score contradictions.
    Unknown/blank method keeps the conservative v1 threshold.
    """
    txt = str(method_text or "").lower().replace(" ", "").replace("-", "").replace("_", "")
    if "toxinpred2" in txt or "toxinpred3" in txt or "toxinpredv2" in txt or "toxinpredv3" in txt:
        return 0.6000001
    return 0.0


def resolve_antigenicity_threshold(
    method_text: Any = "",
    tools_text: Any = "",
    vaxijen_threshold: float = 0.4,
) -> float:
    """Score threshold for the named antigenicity server.

    VaxiJen v2.0 (tumour model by default in this pipeline) and
    ANTIGENpro (SCRATCH) are different models with different score
    scales: a VaxiJen score passes at ``>= vaxijen_threshold``
    (default 0.4), while an ANTIGENpro probability passes at
    ``>= 0.5``. Applying the VaxiJen 0.4 cutoff to an ANTIGENpro
    probability of e.g. 0.45 would manufacture a PASS the server
    itself does not support, so the threshold follows the method
    named for that score -- the same pattern as
    :func:`resolve_toxin_threshold` (B-17).

    The per-gate ``antigenicity_method`` column is authoritative.
    ``tools_used`` is consulted only when the method column names
    neither model; if it names ANTIGENpro (with or without VaxiJen,
    i.e. the score's model is ambiguous) the stricter 0.5 cutoff
    applies fail-closed until ``antigenicity_method`` disambiguates.
    Never mix VaxiJen and ANTIGENpro scores in one column without
    naming the model per row in ``antigenicity_method``.
    """
    def _norm(value: Any) -> str:
        return str(value or "").lower().replace(" ", "").replace("-", "").replace("_", "")

    method = _norm(method_text)
    if "antigenpro" in method:
        return 0.5
    if "vaxijen" in method or "vaxigen" in method:
        return float(vaxijen_threshold)
    if "antigenpro" in _norm(tools_text):
        return 0.5
    return float(vaxijen_threshold)


# ---------------------------------------------------------------------------
# Authoritative external-server guidance (single source for code-emitted
# instructions; SKILL.md "External Servers & Options" is the full text and
# README.md mirrors the essentials -- keep all three in sync).
#
# Automation status was verified live on 2026-12-21. "Blocked" /
# "account-gated" means: do not claim automation, do not bypass
# Cloudflare/CAPTCHA/account gates, hand the researcher the manual steps,
# and never fabricate the missing score.
# ---------------------------------------------------------------------------

EXTERNAL_GUIDANCE_PROVENANCE = (
    "Record provenance for every external result: server + version/model, "
    "UTC timestamp, exact options/thresholds used, input sequence "
    "SHA-256 (template sequence_sha256), job/result IDs, and the raw "
    "server output files. Ingest is fail-closed: exact ID set, "
    "length/SHA-256 identity, verdict/score consistency at the named "
    "method's threshold; blank evidence blocks PASS unless "
    "--fill-missing-local is explicitly chosen and labelled preliminary. "
    "Tell the researcher exactly which external checks remain "
    "outstanding; never fabricate, estimate, or carry over scores."
)

EXTERNAL_SERVER_GUIDANCE: Dict[str, tuple[str, ...]] = {
    "step2_1c": (
        "Antigenicity: VaxiJen v2.0 tumour model, threshold >=0.4 "
        "(https://www.ddg-pharmfac.net/vaxijen/VaxiJen/VaxiJen.html) -- "
        "MANUAL BROWSER ONLY: Cloudflare-blocked to programmatic and "
        "automated-browser clients (verified 2026-12-21); submit each "
        "sequence singly, never claim automation. Alternative: "
        "ANTIGENpro via SCRATCH (https://scratch.proteomics.igb.uci.edu/) "
        "-- one sequence per submission, tick ONLY ANTIGENpro, email "
        "mandatory (results arrive by email, 30+ min; form response "
        "~2 min), probability threshold >=0.5. ANTIGENpro is a different "
        "model from VaxiJen: name it in antigenicity_method and never "
        "mix the two score scales in one column.",
        "Allergenicity: AllerCatPro 2.0 "
        "(https://allercatpro.bii.a-star.edu.sg/) -- programmatic batch "
        "OK (<=50/batch; helper appends a sacrificial dummy and verifies "
        "reported lengths, B-18). 'no evidence' = no significant "
        "known-allergen hit, not proof of non-allergenicity. AllerTOP "
        "is Cloudflare-blocked like VaxiJen (manual browser only). "
        "AlgPred 2.0 score, if used, passes at <0.3.",
        "Toxicity: ToxinPred2 hybrid score, Non-Toxin at <=0.6 "
        "(https://webs.iiitd.edu.in/raghava/toxinpred2/); name the "
        "method in toxicity_method so ingest applies the 0.6 boundary "
        "(B-17), not the ToxinPred v1 peptide-SVM threshold 0.0.",
    ),
    "step2_2b": (
        "Allergenicity (Gate 1): AllerCatPro 2.0 programmatic batch OK "
        "(https://allercatpro.bii.a-star.edu.sg/; sacrificial-dummy + "
        "length verification, B-18); 'no evidence' is not proof of "
        "non-allergenicity. AllerTOP is Cloudflare-blocked (manual "
        "browser only). AlgPred 2.0 score passes at <0.3.",
        "Toxicity (Gate 2): short peptides use the ToxinPred v1 peptide "
        "SVM (Non-Toxin at score <0.0; "
        "https://webs.iiitd.edu.in/raghava/toxinpred/). ToxinPred2 is a "
        "protein model -- on 8-20-mers it is out-of-domain; if used, "
        "name it in toxicity_method (hybrid threshold 0.6, B-17) and "
        "treat it as secondary evidence, never averaged with v1.",
        "IFN-gamma induction (HTL/MHC-II ONLY): tell the researcher to "
        "run IFNepitope (https://webs.iiitd.edu.in/raghava/ifnepitope/"
        "predict.php; Dhanda, Vir & Raghava, Biology Direct 2013, 8:30, "
        "doi:10.1186/1745-6150-8-30) on the MHC-II/T-helper epitopes "
        "only -- never CTL (MHC-I) or B-cell epitopes. Options: "
        "method=hybrid (server default; MERCI motif first, else SVM), "
        "model=main (IFN-gamma vs non-IFN-gamma, default); batch FASTA, "
        "email optional, peptides >30 residues are rejected, and there "
        "is no user threshold (POSITIVE score >0, NEGATIVE score <0). "
        "Use simple alphanumeric/underscore FASTA IDs only -- hyphenated "
        "IDs corrupt results. The refresh page always shows processing; "
        "fetch result_page.php?ran=<id>&method=hybrid&model=main&"
        "window=No directly, and save the raw HTML (results are deleted "
        "within 5 days). Record ifnepitope_score / ifnepitope_verdict / "
        "ifnepitope_method (returned MERCI or SVM) in the external CSV. "
        "The local ifng_verdict is a preliminary composition heuristic "
        "only: an HTL epitope may be claimed an external IFN-gamma "
        "inducer only with an IFNepitope POSITIVE; NEGATIVE contradicts "
        "a local 'Inducer' claim, and a missing result is NOT_EVALUATED "
        "-- never assumed inducer. IFN-gamma induction is desirable "
        "for a Th1 response, but the prediction is not proof.",
                "Antigenicity/immunogenicity (Gate 4): IEDB epitope prediction "
        "and population-coverage APIs work programmatically; the IEDB "
        "Class-I immunogenicity API was unreachable from the test VM "
        "(2026-12-21) -- save the request payload and retry/manual-"
        "submit via https://tools.iedb.org/immunogenicity/ rather than "
        "inventing scores. VaxiJen v2.0 tumour >=0.4 is manual-browser "
        "only (Cloudflare); ANTIGENpro probability >=0.5 via SCRATCH "
        "(https://scratch.proteomics.igb.uci.edu/, email-delivered) is "
        "a different model -- name the method per row, never mix scales.",
    ),
    "step2_4": (
        "Antigenicity: VaxiJen v2.0 tumour model, threshold >=0.4 "
        "(https://www.ddg-pharmfac.net/vaxijen/VaxiJen/VaxiJen.html) -- "
        "MANUAL BROWSER ONLY: Cloudflare-blocked to programmatic and "
        "automated-browser clients (verified 2026-12-21); one construct "
        "per submission, never claim automation. Alternative: "
        "ANTIGENpro via SCRATCH (https://scratch.proteomics.igb.uci.edu/) "
        "-- one construct per submission, tick ONLY ANTIGENpro, email "
        "mandatory (results by email, 30+ min), probability >=0.5; "
        "different model from VaxiJen, name it in antigenicity_method, "
        "never mix score scales.",
        "Allergenicity: AllerCatPro 2.0 "
        "(https://allercatpro.bii.a-star.edu.sg/) programmatic batch OK "
        "(sacrificial dummy + length verification, B-18); 'no evidence' "
        "is not proof of non-allergenicity. AllerTOP Cloudflare-blocked "
        "(manual only). AlgPred 2.0 score passes at <0.3.",
        "Toxicity: ToxinPred2 hybrid score, Non-Toxin at <=0.6 "
        "(https://webs.iiitd.edu.in/raghava/toxinpred2/); name it in "
        "toxicity_method (B-17). Construct-level Non-Toxin does not "
        "erase an epitope-level toxin flag from Step 2.2b.",
        "Solubility: Protein-Sol scaled solubility "
        "(https://protein-sol.manchester.ac.uk/); 0.45 is the population "
        "average (PopAvrSol), so >0.45 predicts better-than-average "
        "E. coli solubility -- not a guarantee. Heed the server's "
        "transmembrane-region warning: the prediction may be invalid "
        "for membrane proteins.",
    ),
    "step2_5": (
        "Folding: ESMFold2 (Biohub, MIT licence) via a keyless trial "
        "endpoint folded constructs programmatically (2026-12-21); it "
        "returns no PAE and encodes pLDDT in the PDB B-factor column -- "
        "ingest with --structure-file <pdb> --structure-source esmfold2 "
        "so pLDDT is read as such. "
        "The legacy ESMFold API (api.esmatlas.com) returns HTTP 410; "
        "--use-esmfold will fail fast and fall back to export.",
        "ColabFold public API is MSA-only (no fold endpoint): save the "
        "generated MSAs and use the ColabFold notebook route "
        "(researcher's Google account/browser) for a PAE-bearing "
        "AlphaFold2 fold. Chai/Boltz hosted routes are account/key-"
        "gated. AlphaFold 3 Server outputs are non-commercial and set "
        "docking_permitted=False.",
        "Low mean pLDDT / pTM on a chimeric construct is a "
        "low-confidence hypothesis, not a validated structure, however "
        "good the Ramachandran geometry looks; the fold gate "
        "(WARN_FLEXIBLE_CHIMERA / FAIL_LOW_CONFIDENCE_FOLD) decides "
        "docking/NMA permission fail-closed.",
    ),
    "step2_6": (
        "Docking servers: HDOCK was unreachable (empty reply, verified "
        "2026-12-21); ClusPro / HADDOCK / Chai require the researcher's "
        "own account/key -- prepare-only here, never create accounts or "
        "fabricate a docking score/delta-G. Upload the prepared "
        "receptor + ligand PDBs manually, download the top complex, "
        "and ingest with --docked-complex (exact chain-identity gate "
        "B-05). PRODIGY delta-G is exploratory, especially on a "
        "low-confidence fold (--exploratory-override stamps "
        "EXPLORATORY_NOT_FOR_PUBLICATION).",
    ),
    "step2_6b": (
        "NMA runs locally (ANM); optional iMODS outputs are ingested "
        "via --imods-dir and the OpenMM Colab notebook needs the "
        "researcher's Google account/GPU. The fold-confidence gate "
        "blocks NMA on low-pLDDT/disordered folds fail-closed -- a "
        "blocked NMA is a result to report, not to bypass silently.",
    ),
    "step2_9": (
        "C-ImmSim (https://cimmsim.iac.rm.cnr.it/) is account-gated "
        "with no headless API: prepare-only here. The researcher signs "
        "in themselves (never ask for credentials in chat, no guest "
        "sessions), runs the prepared parameters (seed, volume, steps, "
        "injections, HLA alleles in the submission guide), downloads "
        "the archive, and results are ingested via --ingest-results. "
        "Never fabricate immune curves or titers.",
    ),
    "fetch_external_screening": (
        "This helper queries ONLY AllerCatPro 2.0 (programmatic batch, "
        "sacrificial dummy + reported-length verification, B-18) and "
        "IEDB Class-I immunogenicity (unreachable from the test VM on "
        "2026-12-21; failures are reported, completed sections "
        "persist). It does NOT query VaxiJen/AllerTOP (Cloudflare-"
        "blocked, manual browser only), ANTIGENpro (SCRATCH, email-"
        "delivered, probability >=0.5), ToxinPred2 (hybrid <=0.6) / "
        "ToxinPred v1 peptides (SVM <0.0), or Protein-Sol (PopAvrSol "
        "0.45) -- those columns stay blank for the researcher/manual "
        "route; blank means not evaluated, never PASS.",
    ),
}


def external_guidance_lines(step_id: str) -> list[str]:
    """Authoritative external-server guidance lines for one gate,
    plus the shared provenance/fail-closed instruction."""
    return list(EXTERNAL_SERVER_GUIDANCE.get(step_id, ())) + [
        EXTERNAL_GUIDANCE_PROVENANCE
    ]


def validate_ifnepitope_evidence(
    ext: dict, epitope_type: str, peptide: str = ""
) -> tuple[str, float | None, str, str | None]:
    """Validate optional IFNepitope evidence for one epitope row.

    IFNepitope predicts IFN-gamma induction for MHC class II / T-helper
    (HTL, CD4+) epitopes only (hybrid method, main model; Dhanda, Vir &
    Raghava, Biology Direct 2013, 8:30). Returns
    ``(verdict, score, method, error)`` where verdict is ``POSITIVE`` /
    ``NEGATIVE`` / ``NOT_EVALUATED``. Absent columns (older CSVs) or blank
    cells are NOT_EVALUATED -- never an assumed inducer -- and are not an
    error, so existing external CSVs keep ingesting. Partial or
    contradictory evidence is an error (fail-closed): a supplied result
    needs score + verdict + returned method (MERCI or SVM), POSITIVE
    requires score > 0 and NEGATIVE score < 0 (no user threshold; 0 is
    ambiguous), evidence on a non-MHC-II row is rejected, and peptides
    over 30 residues are outside the server's accepted input.
    """
    lower = {str(k).strip().lower(): v for k, v in (ext or {}).items()}

    def _field(*keys: str) -> str:
        for k in keys:
            v = lower.get(k)
            if v is not None and str(v).strip().lower() not in SCREENING_BLANK_TOKENS:
                return str(v).strip()
        return ""

    score_raw = _field("ifnepitope_score")
    verdict_raw = _field(
        "ifnepitope_verdict", "ifnepitope_status", "ifnepitope_prediction")
    method = _field("ifnepitope_method")
    model = _field("ifnepitope_model")
    if not (score_raw or verdict_raw or method or model):
        return "NOT_EVALUATED", None, "", None
    if epitope_type != "MHC-II":
        return "NOT_EVALUATED", None, method, (
            "IFNepitope evidence supplied for a non-MHC-II epitope "
            f"({epitope_type}); IFNepitope applies to HTL/MHC-II "
            "epitopes only, never CTL or B-cell epitopes")
    if peptide and len("".join(str(peptide).split())) > 30:
        return "NOT_EVALUATED", None, method, (
            "IFNepitope rejects peptides >30 residues; supplied evidence "
            "cannot come from a valid IFNepitope run for this peptide")
    if model and "main" not in model.lower():
        return "NOT_EVALUATED", None, method, (
            f"IFNepitope model '{model}' is not the required 'main' "
            "(IFN-gamma vs non-IFN-gamma) model")
    if not (score_raw and verdict_raw and method):
        return "NOT_EVALUATED", None, method, (
            "partial IFNepitope evidence: ifnepitope_score, "
            "ifnepitope_verdict and ifnepitope_method (returned MERCI "
            "or SVM) must all be supplied together")
    method_norm = method.lower()
    if not any(tok in method_norm for tok in ("merci", "svm", "hybrid")):
        return "NOT_EVALUATED", None, method, (
            f"unrecognized IFNepitope method '{method}' (expected the "
            "returned MERCI or SVM from a hybrid/main run)")
    verdict = verdict_raw.strip().upper()
    if verdict not in {"POSITIVE", "NEGATIVE"}:
        return "NOT_EVALUATED", None, method, (
            f"unrecognized IFNepitope verdict '{verdict_raw}' "
            "(expected POSITIVE or NEGATIVE)")
    try:
        score = float(score_raw)
    except ValueError:
        return "NOT_EVALUATED", None, method, (
            f"non-numeric IFNepitope score '{score_raw}'")
    if score != score or score in (float("inf"), float("-inf")) or score == 0:
        return "NOT_EVALUATED", None, method, (
            f"IFNepitope score '{score_raw}' is not a usable signed score "
            "(POSITIVE > 0, NEGATIVE < 0; 0 is ambiguous)")
    if (verdict == "POSITIVE") != (score > 0):
        return "NOT_EVALUATED", None, method, (
            f"IFNepitope verdict/score contradiction: {verdict} with "
            f"score {score} (POSITIVE requires >0, NEGATIVE requires <0)")
    return verdict, score, method, None


def sequence_sha256(seq: str) -> str:
    """SHA-256 of the uppercase, whitespace-stripped sequence."""
    return hashlib.sha256("".join(str(seq).split()).upper().encode()).hexdigest()


def _normalize_verdict_text(raw: Any) -> str:
    return " ".join(str(raw).strip().lower().replace("_", "-").split())


def derive_gate_status(
    gate: str,
    *,
    score_raw: Any = None,
    verdict_raw: Any = None,
    threshold: float,
    score_passes_when: str = "ge",
) -> tuple[str | None, float | None, str | None]:
    """Derive PASS/FAIL for one screening gate from score and/or verdict.

    ``score_passes_when="ge"``: score >= threshold passes (antigenicity).
    ``"lt"``: score < threshold passes (allergenicity/toxicity, where a
    high score is the hazard). Returns ``(status, score, error)`` where
    ``status`` is ``"PASS"``/``"FAIL"``/``None`` (no evidence supplied) and
    ``error`` is a human-readable validation failure (unrecognized verdict,
    non-finite score, or verdict/score contradiction). A contradiction is
    always an error -- neither field may silently override the other.
    """
    pass_verdicts, fail_verdicts = GATE_VERDICTS[gate]
    verdict_txt = "" if verdict_raw is None else _normalize_verdict_text(verdict_raw)
    if verdict_txt in SCREENING_BLANK_TOKENS:
        verdict_txt = ""
    verdict_status: str | None = None
    if verdict_txt:
        if verdict_txt in pass_verdicts:
            verdict_status = "PASS"
        elif verdict_txt in fail_verdicts:
            verdict_status = "FAIL"
        else:
            return None, None, (
                f"unrecognized {gate} verdict '{verdict_raw}' "
                f"(expected one of {sorted(pass_verdicts | fail_verdicts)})"
            )
    score: float | None = None
    score_txt = "" if score_raw is None else str(score_raw).strip()
    if score_txt.lower() not in SCREENING_BLANK_TOKENS:
        try:
            score = float(score_txt)
        except (TypeError, ValueError):
            return None, None, f"non-numeric {gate} score '{score_raw}'"
        if not math.isfinite(score):
            return None, None, f"non-finite {gate} score '{score_raw}'"
    if score is None:
        return verdict_status, None, None
    if score_passes_when == "ge":
        score_status = "PASS" if score >= threshold else "FAIL"
    else:
        score_status = "PASS" if score < threshold else "FAIL"
    if verdict_status is not None and verdict_status != score_status:
        return None, score, (
            f"{gate} verdict/score contradiction: verdict '{verdict_raw}' "
            f"({verdict_status}) but score {score} vs threshold {threshold} "
            f"implies {score_status}"
        )
    return score_status, score, None


def validate_exact_id_set(
    expected_ids: Sequence[str],
    received_ids: Sequence[str],
    *,
    label: str = "external screening CSV",
    allow_missing: bool = False,
) -> list[str]:
    """Exact ID-set equality errors: duplicates, extras, and (unless
    ``allow_missing`` for explicit local fill) missing IDs."""
    errors: list[str] = []
    expected = [str(i).strip() for i in expected_ids]
    received = [str(i).strip() for i in received_ids]
    dupes = sorted(i for i, n in Counter(received).items() if n > 1)
    if dupes:
        errors.append(f"{label}: duplicate row(s) for ID(s) {dupes}")
    extra = sorted(set(received) - set(expected))
    if extra:
        errors.append(f"{label}: unexpected extra ID(s) {extra} not in the exported set")
    if not allow_missing:
        missing = sorted(set(expected) - set(received))
        if missing:
            errors.append(f"{label}: missing row(s) for ID(s) {missing}")
    blank = sum(1 for i in received if not i)
    if blank:
        errors.append(f"{label}: {blank} row(s) with blank ID")
    return errors


def _utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _compute_elapsed(start_time: float | None) -> float:
    if start_time is None:
        return 0.0
    if start_time > 1e9:
        return round(max(0.0, time.time() - start_time), 3)
    return round(max(0.0, time.perf_counter() - start_time), 3)


def _write_json_atomic(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    os.replace(tmp_path, path)


def _derive_run_state_status(metrics: Dict[str, Any], explicit_status: str | None = None) -> str:
    cand = str(explicit_status or "").strip().upper()
    if cand in {"FAIL", "FAILED"}:
        return "FAILED"
    if cand in {"COMPLETED", "COMPLETED_WITH_WARNINGS", "SKIPPED", "STALE", "AWAITING_USER_GATE", "RUNNING", "PENDING"}:
        return cand
    qc = str(metrics.get("qc_status") or "").strip().upper()
    top_st = str(metrics.get("status") or "").strip().upper()
    if qc.startswith("AWAITING") or top_st.startswith("AWAITING"):
        return "AWAITING_USER_GATE"
    if qc in {"FAIL", "FAILED"} or top_st in {"FAIL", "FAILED"}:
        return "FAILED"
    if qc == "WARN" or qc.startswith("CONDITIONAL") or bool(metrics.get("warnings")):
        return "COMPLETED_WITH_WARNINGS"
    return "COMPLETED"


def attach_stage2_telemetry(
    metrics: Dict[str, Any],
    start_time: float,
    fallbacks_used: Sequence[str] | None = None,
    step_id: str | None = None,
    run_dir: Path | str | None = None,
    summary: str = "",
    status: str | None = None,
    cli_args: Dict[str, Any] | None = None,
    input_files: Sequence[Path | str] = (),
) -> Dict[str, Any]:
    """
    Attach top-level `elapsed_seconds` and `execution_telemetry` to a Stage 2 metrics dict,
    and optionally update `<run_dir>/run_state.json` via `run_state.py`.
    """
    elapsed_seconds = _compute_elapsed(start_time)
    ended_at = _utc_now_iso()
    warnings_list = [str(w) for w in (metrics.get("warnings") or [])]
    fb_list = [str(f) for f in (fallbacks_used or [])]
    args_dict = dict(cli_args or metrics.get("parameters") or {})

    try:
        from stage1_utils import build_execution_telemetry

        telemetry = build_execution_telemetry(
            started_at_utc=ended_at,
            ended_at_utc=ended_at,
            elapsed_seconds=elapsed_seconds,
            cli_args=args_dict,
            warnings=warnings_list,
            fallbacks_used=fb_list,
            input_files=input_files,
        )
    except Exception:
        telemetry = {
            "started_at_utc": ended_at,
            "ended_at_utc": ended_at,
            "elapsed_seconds": elapsed_seconds,
            "cli_args": args_dict,
            "warnings": warnings_list,
            "fallbacks_used": fb_list,
            "config_hash": "",
        }

    metrics[STAGE2_KEYS["elapsed_seconds"]] = elapsed_seconds
    metrics[STAGE2_KEYS["execution_telemetry"]] = telemetry

    if step_id and run_dir is not None:
        try:
            from run_state import update_step_state

            rd = Path(run_dir)
            mpath = rd / STAGE2_FILES.get(f"{step_id}_metrics_json", f"metrics/{step_id}_metrics.json")
            derived_status = _derive_run_state_status(metrics, explicit_status=status)
            note = summary or str(metrics.get("qc_status") or "")
            update_step_state(
                rd,
                step_id,
                derived_status,
                config_hash=str(telemetry.get("config_hash") or ""),
                warnings_count=len(warnings_list),
                metrics_path=str(mpath),
                note=note[:240],
            )
        except Exception:
            pass

    return metrics


# ---------------------------------------------------------------------------
# Structured failure classification (B-13)
#
# Orchestration must distinguish an API outage (retry later) from a schema
# drift (fix parser/payload) from a code bug, without parsing tracebacks.
# Every step failure metrics payload therefore carries ``error_class`` in
# {"network", "schema", "code"} plus the phase that failed.
# ---------------------------------------------------------------------------

_SCHEMA_HINTS = (
    "no output tables", "did not return a result_id", "missing result_id",
    "missing peptide", "missing columns", "unexpected status",
    "unexpected http", "did not contain", "malformed", "missing metric",
    "residue score column", "incomplete or unexpected", "rejected the request",
    "returned errors", "missing results_uri", "missing peptide_table",
    "unexpected iedb", "canary preflight failed to return",
    "no valid world coverage", "schema",
)
_NETWORK_HINTS = (
    "connection", "timed out", "timeout", "unreachable", "temporarily unavailable",
    "name resolution", "eof occurred", "remote end closed", "broken pipe",
    "http 408", "http 429", "http 500", "http 502", "http 503", "http 504",
    "failed after", "submission failed",
)


def classify_failure_error(exc: BaseException | str) -> str:
    """Classify a failure as ``network`` | ``schema`` | ``code`` (B-13)."""
    explicit = getattr(exc, "error_class", None)
    if explicit in {"network", "schema", "code"}:
        return str(explicit)
    if isinstance(exc, (urllib.error.URLError, TimeoutError, ConnectionError,
                        socket.timeout, socket.gaierror)):
        return "network"
    # requests exceptions without importing requests here.
    if type(exc).__name__ in {"Timeout", "ConnectTimeout", "ReadTimeout",
                              "ConnectionError", "ChunkedEncodingError"}:
        return "network"
    if isinstance(exc, json.JSONDecodeError):
        return "schema"
    msg = str(exc).lower()
    if any(h in msg for h in _SCHEMA_HINTS):
        return "schema"
    if isinstance(exc, OSError) or any(h in msg for h in _NETWORK_HINTS):
        return "network"
    return "code"


def write_stage2_failure_metrics(
    run_dir: Path | str,
    step_id: str,
    error_message: str,
    start_time: float | None = None,
    error_url: str | None = None,
    warnings: Sequence[str] | None = None,
    fallbacks_used: Sequence[str] | None = None,
    extra: Dict[str, Any] | None = None,
    error_class: str | None = None,
    phase: str | None = None,
) -> Path:
    """
    Atomically write `metrics/<step_id>_metrics.json` with `status="FAILED"` and
    `qc_status="FAILED"`, attach telemetry, and mark `step_id` as `FAILED` in `run_state.json`.
    """
    rd = Path(run_dir)
    metrics_path = rd / STAGE2_FILES.get(f"{step_id}_metrics_json", f"metrics/{step_id}_metrics.json")
    err_str = str(error_message)
    warn_list = [str(w) for w in (warnings or [])]
    if err_str and err_str not in warn_list:
        warn_list.append(err_str)

    elapsed_seconds = _compute_elapsed(start_time)
    ended_at = _utc_now_iso()
    fb_list = [str(f) for f in (fallbacks_used or [])]

    try:
        from stage1_utils import build_execution_telemetry

        telemetry = build_execution_telemetry(
            started_at_utc=ended_at,
            ended_at_utc=ended_at,
            elapsed_seconds=elapsed_seconds,
            cli_args={},
            warnings=warn_list,
            fallbacks_used=fb_list,
            input_files=[],
        )
    except Exception:
        telemetry = {
            "started_at_utc": ended_at,
            "ended_at_utc": ended_at,
            "elapsed_seconds": elapsed_seconds,
            "cli_args": {},
            "warnings": warn_list,
            "fallbacks_used": fb_list,
            "config_hash": "",
        }

    payload: Dict[str, Any] = {
        "step": step_id,
        "status": "FAILED",
        "qc_status": "FAILED",
        "error_message": err_str,
        "error_class": error_class or classify_failure_error(err_str),
        "phase": phase or "",
        "error_url": str(error_url or ""),
        STAGE2_KEYS["elapsed_seconds"]: elapsed_seconds,
        "warnings": warn_list,
        STAGE2_KEYS["execution_telemetry"]: telemetry,
    }
    if extra:
        payload.update(extra)

    _write_json_atomic(metrics_path, payload)

    try:
        from run_state import update_step_state

        update_step_state(
            rd,
            step_id,
            "FAILED",
            config_hash=str(telemetry.get("config_hash") or ""),
            warnings_count=len(warn_list),
            metrics_path=str(metrics_path),
            note=err_str[:240],
        )
    except Exception:
        pass

    return metrics_path
