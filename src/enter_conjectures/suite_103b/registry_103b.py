"""
Unified Suite 103B (v5.0) Study Registry & Preflight/Execution Orchestrator.
Covers all 7 upgraded studies:
  - 103BvA (Study 1 v3): Dose- & Tissue-Stratified Montelukast L1000 Reversal vs. AD & Benchmarks
  - 103BvD (Study 4 v4): 4-Cohort AD Endotyping, LT/PDE4 Dissection, Cluster-Robust MixedLM & Leakage-Free 6-Gene LOCO
  - 103BvE (Study 5 v3): FDA FAERS Neuropsychiatric Disproportionality, Full-DB Contrasts & Fluticasone Control (Key-Safe)
  - 103BvF (v3.2):       Two-Tier Standardized GOBP/KEGG 451k-Cell Skin Atlas (Fixed Patient Donor Column + Drive Cache)
  - 103BvG (v3.2):       Cross-Drug Rescue Engine, Patient-Level DiD, Canonical Probe Lock & Stratum 12-Node Atlas
  - 103BvH (v5):         Standardized GOBP, Reactome & KEGG External Validation of Stratum 6-Gene Classifier
  - 103BvI (v4):         Host-S. aureus Permissiveness, DEFB1/DEFB4A Divergence, Design-Matched DiD & 3-Cohort Meta
"""
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List
import pandas as pd

from .core_103b import CFG_DIR, GOVERNANCE_103B, RES_DIR, WORK_DIR, sha256_file, write_strict_json

STUDY_SPECS: List[Dict[str, Any]] = [
    {
        "study_id": "103BvA",
        "legacy_name": "Study 1 v2 -> v3",
        "title": "Dose- & Tissue-Stratified Montelukast L1000 Reversal vs. AD Skin & Clinical Benchmarks",
        "upgrades_v5": [
            "Shared Google Drive cache for GPL570, GSE130588, GSE133477, GSE121212, GSE157194",
            "Strict RFC-8259 JSON summary & SHA-256 artifact sealing",
            "Headless-safe export (no browser-only files.download crash)",
        ],
        "bot_miss_codes": [
            "bot_MISS[MONTELUKAST_LOW_DOSE_LE_1UM_ABSENT_IN_SIGCOM_LINCS]",
            "bot_MISS[L1000_IN_VITRO_REVERSAL_NOT_CLINICAL_EFFICACY]",
        ],
        "expected_outputs": ["results_dose_stratified_reversal.csv", "study1_montelukast_ad_master_summary.txt"],
    },
    {
        "study_id": "103BvD",
        "legacy_name": "Study 4 v3 -> v4",
        "title": "4-Cohort AD Endotyping, LT/PDE4 Dissection, Cluster-Robust MixedLM & Leakage-Free 6-Gene LOCO",
        "upgrades_v5": [
            "Resolves MixedLM SingularMatrixWarning via boundary check + cluster-robust OLS fallback",
            "Training-only within-fold gene scaling inside 6-gene LOCO classifier (zero transductive leakage)",
            "Shared Drive cache for GPL570 & 4 GEO cohorts",
        ],
        "bot_miss_codes": [
            "bot_MISS[MICROARRAY_BULK_NOT_SINGLE_CELL_RESOLUTION]",
        ],
        "expected_outputs": ["results_h1_compact_6gene_loco_classifier.csv", "study4_v3_ad_lt_endotype_master_summary.txt"],
    },
    {
        "study_id": "103BvE",
        "legacy_name": "Study 5 v2 -> v3",
        "title": "FDA FAERS Neuropsychiatric Disproportionality, Full-DB Contrasts & Fluticasone Active Control",
        "upgrades_v5": [
            "Removed hardcoded OpenFDA API key (reads os.environ.get('OPENFDA_API_KEY', ''))",
            "Dynamic UTC DATE_END instead of frozen 20261126",
            "Strict RFC-8259 JSON export + SHA-256 manifest",
        ],
        "bot_miss_codes": [
            "bot_MISS[FAERS_SPONTANEOUS_REPORTING_NOT_CAUSAL_INCIDENCE]",
            "bot_MISS[MISSING_DOSE_IN_GENERAL_SAMPLE_MITIGATED_BY_FULLDB_CONTRASTS]",
        ],
        "expected_outputs": ["results_phase1_cross_drug_disproportionality.csv", "study5_faers_montelukast_master_summary.txt"],
    },
    {
        "study_id": "103BvF",
        "legacy_name": "103F v3.1 -> v3.2",
        "title": "Two-Tier Standardized GOBP/KEGG 451k-Cell Skin Atlas, Paired Wilcoxon & GSE153760 Replication",
        "upgrades_v5": [
            "CRITICAL BUGFIX: Excluded 'Enrichment' (FACS sorting label) from resolve_true_patient_donor_col()",
            "Enabled persistent Google Drive cache by default for 3.9 GB submission_210120.h5ad & Tier A/B caches",
            "Strict RFC-8259 JSON summary & SHA-256 sealing",
        ],
        "bot_miss_codes": [
            "bot_MISS[SUCTION_BLISTER_GSE153760_DIFFERENT_TISSUE_SAMPLING_FROM_BIOPSY]",
            "bot_MISS[SINGLE_CELL_DROPOUT_ON_LOW_ABUNDANCE_PDE4C]",
        ],
        "expected_outputs": ["results_103F_v3_1_therapeutic_coverage_simulator.csv", "study_103F_v3_1_standardized_gobp_kegg_master_summary.txt"],
    },
    {
        "study_id": "103BvG",
        "legacy_name": "103G v3.1 -> v3.2",
        "title": "Cross-Drug Rescue Engine, Patient-Level DiD, Canonical Probe Lock & Stratum 12-Node Atlas",
        "upgrades_v5": [
            "Shared Drive cache for GPL570, GSE130588, GSE133477, GSE99802, GSE182740, GSE58558",
            "Strict RFC-8259 JSON payload validation & SHA-256 sealing",
        ],
        "bot_miss_codes": [
            "bot_MISS[CROSS_TRIAL_COMPARISONS_ARE_INDIRECT_NOT_HEAD_TO_HEAD_RCT]",
        ],
        "expected_outputs": ["results_103G_v3_1_did_master.csv", "study_103G_v3_1_master_summary.txt"],
    },
    {
        "study_id": "103BvH",
        "legacy_name": "103H v4 -> v5",
        "title": "Standardized GOBP, Reactome & KEGG External Validation of Stratum 6-Gene Classifier",
        "upgrades_v5": [
            "Shared Drive cache for GSE121212, GSE157194, GSE193309 & MSigDB gene sets",
            "Strict RFC-8259 JSON summary & SHA-256 sealing",
        ],
        "bot_miss_codes": [
            "bot_MISS[MICROARRAY_WEIGHTS_APPLIED_ZERO_SHOT_TO_RNASEQ_REQUIRES_PLATT_CALIBRATION]",
        ],
        "expected_outputs": ["results_103H_v4_meta_auc.csv", "study_103H_v4_master_summary.txt"],
    },
    {
        "study_id": "103BvI",
        "legacy_name": "103I v3 -> v4",
        "title": "Host-S. aureus Permissiveness, DEFB1/DEFB4A Divergence, Design-Matched DiD & 3-Cohort Meta",
        "upgrades_v5": [
            "Shared Drive cache for GPL570, GSE121212, GSE130588, GSE133477",
            "Explicit bot_MISS ceiling when optional S. aureus 16S CSV is not provided",
        ],
        "bot_miss_codes": [
            "bot_MISS[SAUREUS_ABUNDANCE_INFERRED_FROM_HOST_TRANSCRIPTOME_WITHOUT_16S_CSV]",
        ],
        "expected_outputs": ["results_103I_v3_3cohort_meta_beta.csv", "study_103I_v3_host_microbiome_master_summary.txt"],
    },
]

def run_103b_preflight_and_seal() -> Dict[str, Any]:
    RES_DIR.mkdir(parents=True, exist_ok=True)
    CFG_DIR.mkdir(parents=True, exist_ok=True)

    study_summaries = {}
    bm_rows = []
    for spec in STUDY_SPECS:
        sid = spec["study_id"]
        sdir = RES_DIR / sid
        sdir.mkdir(parents=True, exist_ok=True)
        present = [f for f in spec["expected_outputs"] if (sdir / f).exists()]
        status = "COMPLETED_EMPIRICAL" if len(present) == len(spec["expected_outputs"]) else "PREFLIGHT_READY_FOR_COLAB_EXECUTION"
        rec = {
            **spec,
            "status": status,
            "outputs_present": present,
        }
        write_strict_json(sdir / f"{sid}_summary.json", rec)
        study_summaries[sid] = rec
        for code in spec["bot_miss_codes"]:
            bm_rows.append({"study_id": sid, "bot_miss_code": code})

    pd.DataFrame(bm_rows).to_csv(RES_DIR / "103B_BOT_MISS_LEDGER.csv", index=False)
    write_strict_json(CFG_DIR / "103B_suite_registry_v5.json", {
        "governance": GOVERNANCE_103B,
        "n_studies": len(STUDY_SPECS),
        "studies": STUDY_SPECS,
    })

    master = {
        "programme": "EC-2026",
        "suite": "103B",
        "version": "5.0.0",
        "governance": GOVERNANCE_103B,
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "studies": study_summaries,
    }
    write_strict_json(RES_DIR / "103B_MASTER_SUMMARY.json", master)

    hashes = []
    for fp in sorted(RES_DIR.rglob("*")):
        if fp.is_file() and fp.name != "SHA256_MANIFEST_103B.json":
            hashes.append({
                "relative_path": str(fp.relative_to(WORK_DIR)),
                "bytes": fp.stat().st_size,
                "sha256": sha256_file(fp),
            })
    write_strict_json(RES_DIR / "SHA256_MANIFEST_103B.json", {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "n_files": len(hashes),
        "files": hashes,
    })
    return master
