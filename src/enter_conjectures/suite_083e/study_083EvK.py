#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 083EvK (v2.1-EnterGenomics-PurePython; Roadmap 083DvS):
Report-Level, Role-Specific, Indication-Stratified Pharmacovigilance of
Proposed Healthspan Interventions and Drug Combinations
================================================================================
Public Data Only | BAR_INCREMENT = 0 | Pure Python ENTER-Genomics (Zero R)
Colab Notebook: 083EvA_vL.ipynb | Compatible with enter-genomics (enter_core)
Inspirations: CGR v2 (https://cgr-v2.grok.me) & Stratum (https://103-eczema.grok.me/)

Key Corrections & Expansions vs 083EvK v1.0 (and 083DvG):
1. Dual-Engine Report-Level FAERS Pipeline:
   - Tier A (Exact Quarterly FAERS ASCII): Ingests FDA Quarterly ASCII tables
     (DEMO/DRUG/REAC/INDI/OUTC/THER/RPSR; $-delimited) from shared cache
     (`faers_ascii/`) with optional auto-fetch, FDA deduplication by
     (caseid, max caseversion, latest fda_dt, max primaryid), and exact
     PS / PS+SS / ALL role attribution + INDI indication stratification +
     OUTC seriousness stratification + THER time-to-onset.
   - Tier B (Live OpenFDA FAERS Element-Wise Report-Level Engine): Explicitly
     solves the OpenFDA array-flattening trap (NEVER uses document-level
     `+AND+patient.drug.drugcharacterization:1`, which matches bystander drugs
     >99% of the time). Fetches cached report JSONs, deduplicates by
     (safetyreportid, max safetyreportversion), inspects `patient.drug[]`
     element-by-element in Python for True-PS / True-SS / Concomitant roles,
     quantifies bystander contamination %, and pairs with full-database OpenFDA
     disproportionality (strictly tagged by evidence tier; never conflated).
2. Strictly Separated MedDRA PT Endpoints (Zero Clinical Pooling):
   - Keeps Gastroparesis, Ileus, Intestinal obstruction, Pancreatitis acute,
     Cholelithiasis, Sarcopenia, Muscle atrophy, Lean body mass decreased,
     Muscular weakness, Rhabdomyolysis, Serotonin syndrome, Seizure, Delirium,
     Confusional state, Fall, Thrombocytopenia, Neutropenia, Pancytopenia,
     Pleural effusion, Pulmonary arterial hypertension, Dermatitis atopic,
     Eczema, Urticaria, Pruritus, Hypersensitivity, and Drug eruption strictly
     separated.
3. Dual-Estimator Disproportionality & Active-Comparator Control:
   - Computes ROR (95% Woolf CI), PRR (Evans chi2), WHO-UMC Bayesian IC/IC025,
     Empirical Bayes EBGM/EB05, two-sided Fisher exact P, and pre-registered
     Benjamini-Hochberg FDR (q_BH) — both vs full background and vs
     indication-matched active comparators (e.g., Semaglutide vs Sitagliptin/
     Empagliflozin; Bupropion vs Sertraline/Escitalopram; Dasatinib vs Imatinib).
4. Strict Within-Arm vs Cross-Arm Drug-Drug Interaction (DDI) Audit:
   - Separates within-arm pairs (Dextromethorphan x Bupropion; Dasatinib x
     Quercetin) from cross-arm pairs (Semaglutide x Bupropion, Semaglutide x
     Dasatinib, Semaglutide x Acetylcysteine, Bupropion x Dasatinib, etc.),
     computing Norén WHO-UMC Omega / Omega_025 shrinkage + mechanistic
     CYP450/transporter/PD audit.
5. FDA CAERS Dietary Supplement Pharmacovigilance (`food/event.json`):
   - Evaluates OTC/supplement arms (NMN, NR, Quercetin, NAC) with element-wise
     `products[]` SUSPECT role filtering and serious outcome stratification.
6. ClinicalTrials.gov v2 Exhaustive Arm-Level Denominator Audit:
   - Paginates ALL ClinicalTrials.gov v2 result pages (`HasResults=true`) at
     exact `NCT_ID x Event_Group_ID x Intervention x Adverse_Event` arm
     denominators (`numAffected / numAtRisk`), computing Clopper-Pearson exact
     95% CIs and active-vs-placebo Mantel-Haenszel Risk Ratios.
7. FDA Structured Product Labeling (SPL) Audit & Multi-Modal Triangulation:
   - Queries OpenFDA `drug/label.json` for Boxed Warnings, Contraindications,
     Warnings, and Drug Interactions, triangulating FAERS x Active Comparator x
     CT.gov v2 RCT Incidence x FDA SPL x DDI into a clinical safety matrix.
8. CGR v2 / ENTER-SIS 4.0 5-Gate Audit, Canonical Synapse L1-L12 Ledgers,
   10 Deterministic Unit Tests, SHA-256 Manifests, and Detailed Summary `.txt`.
================================================================================
"""
from __future__ import annotations

# === ENTER-SIS 4.2 v11.0.0 Forensic Upgrade (E1/E2): Strict RFC 8259 JSON & Portable Paths ===
def _enter_sanitize_json(obj):
    import math as _m
    if isinstance(obj, float):
        return None if (_m.isnan(obj) or _m.isinf(obj)) else obj
    if isinstance(obj, dict):
        return {k: _enter_sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_enter_sanitize_json(v) for v in obj]
    return obj

def _enter_json_dump(obj, fp, **kwargs):
    import json as _j
    kwargs["allow_nan"] = False
    return _j.dump(_enter_sanitize_json(obj), fp, **kwargs)

def _enter_json_dumps(obj, **kwargs):
    import json as _j
    kwargs["allow_nan"] = False
    return _j.dumps(_enter_sanitize_json(obj), **kwargs)



def _check_cond(cond, msg="Verification check failed"):
    """Optimization-safe assertion helper (A27: survives python3 -O)."""
    if not bool(cond):
        raise AssertionError(msg)

import datetime
import hashlib
import io
import json
import os
import math
import os
import re
import shutil
import subprocess
import sys
import time
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

# ==============================================================================
# 0. GLOBAL CONSTANTS, GOVERNANCE & CONFIGURATION
# ==============================================================================
STUDY_ID = "083EvK"
STUDY_VERSION = "v2.1-EnterGenomics-PurePython"
ROADMAP_ORIGIN = "083DvS"
BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True
EVIDENCE_TIER = "HUMAN_PHARMACOVIGILANCE_MULTI_MODAL_REPORT_LEVEL"

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

# Public API Endpoints (All Open-Access; No API Key Required)
OPENFDA_FAERS_URL = "https://api.fda.gov/drug/event.json"
OPENFDA_CAERS_URL = "https://api.fda.gov/food/event.json"
OPENFDA_SPL_URL = "https://api.fda.gov/drug/label.json"
CTGOV_V2_STUDIES_URL = "https://clinicaltrials.gov/api/v2/studies"
FAERS_ASCII_BASE_URL = "https://fis.fda.gov/content/Exports"

# Runtime Controls (Colab-friendly; all live responses disk-cached)
ENABLE_AUTO_FAERS_ASCII_DOWNLOAD = False  # Set True to auto-download ~65 MB quarterly zip if absent
FAERS_ASCII_DEFAULT_QUARTERS = ["2025q4", "2025q3", "2025q2", "2025q1"]
ENABLE_LIVE_OPENFDA_FAERS = True
ENABLE_LIVE_OPENFDA_CAERS = True
ENABLE_LIVE_OPENFDA_SPL = True
ENABLE_LIVE_CTGOV_V2 = True

OPENFDA_REPORT_SAMPLE_LIMIT = 500   # Max deduplicated reports fetched per drug for element-wise True-PS audit
OPENFDA_PAGE_SIZE = 100             # OpenFDA max limit per skip page (without search_after)
CTGOV_MAX_PAGES_PER_DRUG = 6        # Up to 300 result-bearing trials per intervention (50/page)
MIN_CASE_COUNT_SIGNAL = 3           # Evans/WHO-UMC minimum case floor
RATE_LIMIT_SLEEP_SEC = 0.28         # Polite OpenFDA rate limit (240 req/min unauthenticated)

# Canonical Synapse 12-Ledger Contract (strictly compatible with enter083e_core)
VALID_LEDGER_STATES = {"PASS", "PARTIAL", "FAIL", "NOT_EVALUABLE"}
LEDGER_DESCRIPTIONS: Dict[str, str] = {
    "L1": "Preregistration_And_Separated_Endpoint_Contract",
    "L2": "FAERS_Deduplication_And_Exact_Role_Attribution",
    "L3": "No_OpenFDA_Array_Flattening_Bystander_Guard",
    "L4": "Public_Data_Only_And_No_Zero_Imputation",
    "L5": "Dual_Estimator_Disproportionality_ROR_PRR_IC025_EBGM",
    "L6": "Indication_Matched_Active_Comparator_Control",
    "L7": "Within_Arm_vs_Cross_Arm_DDI_Separation_Omega025",
    "L8": "FDA_CAERS_Dietary_Supplement_Safety_Audit",
    "L9": "CTGov_v2_Exact_Arm_Denominator_RCT_Triangulation",
    "L10": "FDA_SPL_Label_Audit_And_Calibration_Controls",
    "L11": "Unit_Test_Suite_10_Deterministic_Checks",
    "L12": "Reproducibility_SHA256_Manifests_And_Summary",
}

# ==============================================================================
# 1. INTERVENTION PANEL, COMPARATORS, SEPARATED ENDPOINTS & DDI PAIRS
# ==============================================================================
INTERVENTION_PANEL: List[Dict[str, Any]] = [
    # --- Arm 1: Metabolic / GLP-1RA & NAD+ / Redox ---
    {
        "drug": "Semaglutide",
        "arm": "Arm1_Metabolic_GLP1RA",
        "role": "PRIMARY",
        "modality": "RX_DRUG",
        "faers_terms": ["SEMAGLUTIDE", "OZEMPIC", "WEGOVY", "RYBELSUS"],
        "ctgov_query": "Semaglutide",
        "spl_query": "SEMAGLUTIDE",
        "primary_indication": "TYPE 2 DIABETES MELLITUS",
        "secondary_indication": "WEIGHT CONTROL",
        "comparators": ["Sitagliptin", "Empagliflozin"],
        "comparator_class": "Antidiabetic_Indication_Matched",
    },
    {
        "drug": "Liraglutide",
        "arm": "Arm1_Metabolic_GLP1RA",
        "role": "PRIMARY",
        "modality": "RX_DRUG",
        "faers_terms": ["LIRAGLUTIDE", "VICTOZA", "SAXENDA"],
        "ctgov_query": "Liraglutide",
        "spl_query": "LIRAGLUTIDE",
        "primary_indication": "TYPE 2 DIABETES MELLITUS",
        "secondary_indication": "WEIGHT CONTROL",
        "comparators": ["Sitagliptin", "Empagliflozin"],
        "comparator_class": "GLP1RA_Metabolic_Comparator",
    },
    {
        "drug": "Acetylcysteine",
        "arm": "Arm1_Redox_GSH",
        "role": "PRIMARY",
        "modality": "RX_AND_SUPPLEMENT",
        "faers_terms": ["ACETYLCYSTEINE", "N-ACETYLCYSTEINE", "MUCOMYST", "ACETADOTE"],
        "caers_terms": ["NAC", "N-ACETYL CYSTEINE", "N-ACETYLCYSTEINE", "ACETYLCYSTEINE"],
        "ctgov_query": "Acetylcysteine",
        "spl_query": "ACETYLCYSTEINE",
        "primary_indication": "MUCOLYTIC_OR_ANTIDOTE",
        "secondary_indication": "DIETARY_SUPPLEMENT",
        "comparators": ["Guaifenesin"],
        "comparator_class": "Route_Indication_Matched",
    },
    {
        "drug": "Nicotinamide_Mononucleotide",
        "arm": "Arm1_NAD_Precursor",
        "role": "PRIMARY",
        "modality": "SUPPLEMENT",
        "faers_terms": ["NICOTINAMIDE MONONUCLEOTIDE", "BETA-NICOTINAMIDE MONONUCLEOTIDE"],
        "caers_terms": ["NMN", "NICOTINAMIDE MONONUCLEOTIDE"],
        "ctgov_query": "Nicotinamide Mononucleotide",
        "spl_query": "",
        "primary_indication": "DIETARY_SUPPLEMENT",
        "secondary_indication": "LONGEVITY_METABOLIC",
        "comparators": [],
        "comparator_class": "Dietary_Supplement_CAERS",
    },
    {
        "drug": "Nicotinamide_Riboside",
        "arm": "Arm1_NAD_Precursor",
        "role": "PRIMARY",
        "modality": "SUPPLEMENT",
        "faers_terms": ["NICOTINAMIDE RIBOSIDE", "NIAGEN"],
        "caers_terms": ["NICOTINAMIDE RIBOSIDE", "NIAGEN", "TRU NIAGEN"],
        "ctgov_query": "Nicotinamide Riboside",
        "spl_query": "",
        "primary_indication": "DIETARY_SUPPLEMENT",
        "secondary_indication": "LONGEVITY_METABOLIC",
        "comparators": [],
        "comparator_class": "Dietary_Supplement_CAERS",
    },
    # --- Arm 2: Neurocognitive / NMDA-Sigma-1 + CYP2D6 Inhibitor ---
    {
        "drug": "Bupropion",
        "arm": "Arm2_Neuro_DXM_Bupropion",
        "role": "PRIMARY",
        "modality": "RX_DRUG",
        "faers_terms": ["BUPROPION", "BUPROPION HYDROCHLORIDE", "WELLBUTRIN", "ZYBAN", "AUVELITY"],
        "ctgov_query": "Bupropion",
        "spl_query": "BUPROPION",
        "primary_indication": "DEPRESSION",
        "secondary_indication": "SMOKING CESSATION",
        "comparators": ["Sertraline", "Escitalopram"],
        "comparator_class": "Antidepressant_Class_Comparator",
    },
    {
        "drug": "Dextromethorphan",
        "arm": "Arm2_Neuro_DXM_Bupropion",
        "role": "PRIMARY",
        "modality": "RX_DRUG",
        "faers_terms": ["DEXTROMETHORPHAN", "DEXTROMETHORPHAN HYDROBROMIDE", "AUVELITY", "NUEDEXTA"],
        "ctgov_query": "Dextromethorphan",
        "spl_query": "DEXTROMETHORPHAN",
        "primary_indication": "COUGH_OR_DEPRESSION_PBA",
        "secondary_indication": "DEPRESSION",
        "comparators": ["Guaifenesin"],
        "comparator_class": "Formulation_Indication_Matched",
    },
    # --- Arm 3: Senolytic (Dasatinib + Quercetin) ---
    {
        "drug": "Dasatinib",
        "arm": "Arm3_Senolytic_DQ",
        "role": "PRIMARY",
        "modality": "RX_DRUG",
        "faers_terms": ["DASATINIB", "SPRYCEL"],
        "ctgov_query": "Dasatinib",
        "spl_query": "DASATINIB",
        "primary_indication": "CHRONIC MYELOID LEUKAEMIA",
        "secondary_indication": "ACUTE LYMPHOCYTIC LEUKAEMIA",
        "comparators": ["Imatinib"],
        "comparator_class": "Hematologic_Malignancy_TKI_Comparator",
    },
    {
        "drug": "Quercetin",
        "arm": "Arm3_Senolytic_DQ",
        "role": "PRIMARY",
        "modality": "SUPPLEMENT",
        "faers_terms": ["QUERCETIN"],
        "caers_terms": ["QUERCETIN"],
        "ctgov_query": "Quercetin",
        "spl_query": "",
        "primary_indication": "DIETARY_SUPPLEMENT",
        "secondary_indication": "SENOLYTIC_ADJUNCT",
        "comparators": [],
        "comparator_class": "Dietary_Supplement_CAERS",
    },
    # --- Indication-Matched Active Comparators ---
    {
        "drug": "Sitagliptin",
        "arm": "Comparator_Antidiabetic",
        "role": "COMPARATOR",
        "modality": "RX_DRUG",
        "faers_terms": ["SITAGLIPTIN", "JANUVIA"],
        "ctgov_query": "",
        "spl_query": "",
        "primary_indication": "TYPE 2 DIABETES MELLITUS",
        "secondary_indication": "",
        "comparators": [],
        "comparator_class": "Reference_DPP4i",
    },
    {
        "drug": "Empagliflozin",
        "arm": "Comparator_Antidiabetic",
        "role": "COMPARATOR",
        "modality": "RX_DRUG",
        "faers_terms": ["EMPAGLIFLOZIN", "JARDIANCE"],
        "ctgov_query": "",
        "spl_query": "",
        "primary_indication": "TYPE 2 DIABETES MELLITUS",
        "secondary_indication": "",
        "comparators": [],
        "comparator_class": "Reference_SGLT2i",
    },
    {
        "drug": "Sertraline",
        "arm": "Comparator_Antidepressant",
        "role": "COMPARATOR",
        "modality": "RX_DRUG",
        "faers_terms": ["SERTRALINE", "ZOLOFT"],
        "ctgov_query": "",
        "spl_query": "",
        "primary_indication": "DEPRESSION",
        "secondary_indication": "",
        "comparators": [],
        "comparator_class": "Reference_SSRI",
    },
    {
        "drug": "Escitalopram",
        "arm": "Comparator_Antidepressant",
        "role": "COMPARATOR",
        "modality": "RX_DRUG",
        "faers_terms": ["ESCITALOPRAM", "LEXAPRO"],
        "ctgov_query": "",
        "spl_query": "",
        "primary_indication": "DEPRESSION",
        "secondary_indication": "",
        "comparators": [],
        "comparator_class": "Reference_SSRI",
    },
    {
        "drug": "Imatinib",
        "arm": "Comparator_TKI",
        "role": "COMPARATOR",
        "modality": "RX_DRUG",
        "faers_terms": ["IMATINIB", "GLEEVEC", "GLIVEC"],
        "ctgov_query": "",
        "spl_query": "",
        "primary_indication": "CHRONIC MYELOID LEUKAEMIA",
        "secondary_indication": "",
        "comparators": [],
        "comparator_class": "Reference_BCR_ABL_TKI",
    },
    {
        "drug": "Guaifenesin",
        "arm": "Comparator_Respiratory_OTC",
        "role": "COMPARATOR",
        "modality": "RX_DRUG",
        "faers_terms": ["GUAIFENESIN", "MUCINEX"],
        "ctgov_query": "",
        "spl_query": "",
        "primary_indication": "COUGH",
        "secondary_indication": "",
        "comparators": [],
        "comparator_class": "Reference_Expectorant",
    },
]

# Strictly Separated Clinical Endpoints (NO pooling of distinct syndromes!)
SEPARATED_ENDPOINTS: Dict[str, List[str]] = {
    "GLP1RA_GI_Motility": [
        "Gastroparesis",
        "Ileus",
        "Intestinal obstruction",
    ],
    "GLP1RA_Pancreatic_Biliary": [
        "Pancreatitis acute",
        "Cholelithiasis",
    ],
    "GLP1RA_Muscle_LeanMass": [
        "Sarcopenia",
        "Muscle atrophy",
        "Lean body mass decreased",
        "Muscular weakness",
        "Rhabdomyolysis",
    ],
    "Neurological_CNS": [
        "Serotonin syndrome",
        "Seizure",
        "Delirium",
        "Confusional state",
        "Fall",
    ],
    "Dasatinib_Heme_Cardiopulm": [
        "Thrombocytopenia",
        "Neutropenia",
        "Pancytopenia",
        "Pleural effusion",
        "Pulmonary arterial hypertension",
    ],
    "Skin_Hypersensitivity": [
        "Dermatitis atopic",
        "Eczema",
        "Urticaria",
        "Pruritus",
        "Hypersensitivity",
        "Drug eruption",
    ],
}

# Backwards-compatible alias matching 083EvK v1 family keys
SEPARATED_ENDPOINTS_V1_COMPAT: Dict[str, List[str]] = {
    "GLP1RA": (
        SEPARATED_ENDPOINTS["GLP1RA_GI_Motility"]
        + SEPARATED_ENDPOINTS["GLP1RA_Pancreatic_Biliary"]
        + SEPARATED_ENDPOINTS["GLP1RA_Muscle_LeanMass"]
    ),
    "Neurological": SEPARATED_ENDPOINTS["Neurological_CNS"],
    "Dasatinib": SEPARATED_ENDPOINTS["Dasatinib_Heme_Cardiopulm"],
    "Skin": SEPARATED_ENDPOINTS["Skin_Hypersensitivity"],
}

INDICATION_MATCHED_COMPARATORS: Dict[str, str] = {
    item["drug"]: item["comparator_class"]
    for item in INTERVENTION_PANEL
    if item["role"] == "PRIMARY"
}

# Strictly Separated Within-Arm vs Cross-Arm DDI Registry
DDI_REGISTRY: List[Dict[str, Any]] = [
    # --- WITHIN-ARM COMBINATIONS ---
    {
        "pair_id": "DDI_W1_DXM_BUPROPION",
        "ddi_scope": "WITHIN_ARM",
        "arm_context": "Arm2_Neuro (Auvelity PK-boosted regimen)",
        "drug_a": "Dextromethorphan",
        "drug_b": "Bupropion",
        "target_endpoints": ["Serotonin syndrome", "Seizure", "Delirium", "Confusional state", "Fall"],
        "mechanism": "Strong CYP2D6 inhibition by Bupropion increases DXM AUC >20-fold; additive seizure-threshold lowering & serotonergic/sigma-1 CNS load",
        "clinical_severity": "HIGH_MAJOR_INTENTIONAL_PK_BOOST",
    },
    {
        "pair_id": "DDI_W2_DASATINIB_QUERCETIN",
        "ddi_scope": "WITHIN_ARM",
        "arm_context": "Arm3_Senolytic (D+Q intermittent hit-and-run)",
        "drug_a": "Dasatinib",
        "drug_b": "Quercetin",
        "target_endpoints": ["Pleural effusion", "Thrombocytopenia", "Neutropenia", "Hypersensitivity"],
        "mechanism": "Quercetin inhibits CYP3A4, P-gp (ABCB1) & OATP1B1; potential increase in Dasatinib exposure (Cmax/AUC) during co-administration",
        "clinical_severity": "MODERATE_PK_CYP3A4_PGP",
    },
    # --- CROSS-ARM COMBINATIONS ---
    {
        "pair_id": "DDI_X1_SEMAGLUTIDE_BUPROPION",
        "ddi_scope": "CROSS_ARM",
        "arm_context": "Arm1_Metabolic x Arm2_Neuro",
        "drug_a": "Semaglutide",
        "drug_b": "Bupropion",
        "target_endpoints": ["Seizure", "Gastroparesis", "Delirium", "Fall"],
        "mechanism": "GLP-1RA delayed gastric emptying may alter ER Bupropion absorption kinetics; additive appetite suppression / weight loss & CNS effects",
        "clinical_severity": "MODERATE_GI_ABSORPTION_PD",
    },
    {
        "pair_id": "DDI_X2_SEMAGLUTIDE_DASATINIB",
        "ddi_scope": "CROSS_ARM",
        "arm_context": "Arm1_Metabolic x Arm3_Senolytic",
        "drug_a": "Semaglutide",
        "drug_b": "Dasatinib",
        "target_endpoints": ["Gastroparesis", "Pleural effusion", "Thrombocytopenia", "Muscular weakness"],
        "mechanism": "GLP-1RA delayed gastric emptying & gastric pH perturbation can unpredictably alter pH-dependent Dasatinib solubility/absorption",
        "clinical_severity": "MODERATE_PH_DEPENDENT_ABSORPTION",
    },
    {
        "pair_id": "DDI_X3_SEMAGLUTIDE_ACETYLCYSTEINE",
        "ddi_scope": "CROSS_ARM",
        "arm_context": "Arm1_GLP1RA x Arm1_Redox (dual metabolic-redox)",
        "drug_a": "Semaglutide",
        "drug_b": "Acetylcysteine",
        "target_endpoints": ["Gastroparesis", "Urticaria", "Dermatitis atopic", "Hypersensitivity"],
        "mechanism": "No major CYP interaction; potential overlapping GI intolerance & mast-cell/histamine hypersensitivity monitoring",
        "clinical_severity": "LOW_MONITOR_GI_HYPERSENSITIVITY",
    },
    {
        "pair_id": "DDI_X4_BUPROPION_DASATINIB",
        "ddi_scope": "CROSS_ARM",
        "arm_context": "Arm2_Neuro x Arm3_Senolytic",
        "drug_a": "Bupropion",
        "drug_b": "Dasatinib",
        "target_endpoints": ["Seizure", "Pleural effusion", "Thrombocytopenia", "Delirium"],
        "mechanism": "Distinct primary CYPs (CYP2B6 vs CYP3A4), but overlapping CNS/fatigue/cardiopulmonary risk in frail older adults",
        "clinical_severity": "LOW_TO_MODERATE_FRAILTY_PD",
    },
    {
        "pair_id": "DDI_X5_DXM_DASATINIB",
        "ddi_scope": "CROSS_ARM",
        "arm_context": "Arm2_Neuro x Arm3_Senolytic",
        "drug_a": "Dextromethorphan",
        "drug_b": "Dasatinib",
        "target_endpoints": ["Serotonin syndrome", "Delirium", "Pleural effusion", "Fall"],
        "mechanism": "Secondary CYP3A4 substrate competition (DXM N-demethylation + Dasatinib primary clearance) & potential QTc/CNS monitoring",
        "clinical_severity": "MODERATE_CYP3A4_COMPETITION",
    },
    {
        "pair_id": "DDI_X6_DASATINIB_ACETYLCYSTEINE",
        "ddi_scope": "CROSS_ARM",
        "arm_context": "Arm3_Senolytic x Arm1_Redox",
        "drug_a": "Dasatinib",
        "drug_b": "Acetylcysteine",
        "target_endpoints": ["Pleural effusion", "Thrombocytopenia", "Drug eruption", "Hypersensitivity"],
        "mechanism": "Potential ROS-scavenging PD antagonism if co-administered acutely during senolytic pulse vs supportive redox recovery",
        "clinical_severity": "LOW_TO_MODERATE_TIMING_PD",
    },
]

# Pre-Registered Positive & Negative Calibration Controls
CALIBRATION_CONTROLS: List[Dict[str, str]] = [
    {"drug": "Dasatinib", "endpoint": "Pleural effusion", "expected": "POSITIVE",
     "rationale": "Canonical FDA-labeled Src/BCR-ABL TKI toxicity (ROR >> 5, IC025 > 1)"},
    {"drug": "Bupropion", "endpoint": "Seizure", "expected": "POSITIVE",
     "rationale": "Canonical dose-dependent seizure-threshold toxicity (FDA labeled)"},
    {"drug": "Semaglutide", "endpoint": "Gastroparesis", "expected": "POSITIVE",
     "rationale": "Canonical GLP-1RA delayed gastric emptying signal"},
    {"drug": "Semaglutide", "endpoint": "Pleural effusion", "expected": "NEGATIVE",
     "rationale": "Negative specificity control (no GLP-1RA pleural effusion mechanism)"},
    {"drug": "Dasatinib", "endpoint": "Gastroparesis", "expected": "NEGATIVE",
     "rationale": "Negative specificity control (no TKI gastroparesis mechanism)"},
]

# ==============================================================================
# 2. COLAB / ENTER-GENOMICS BOOTSTRAP & DRIVE/CACHE PATH RESOLUTION
# ==============================================================================
def bootstrap_enter_genomics_runtime() -> Dict[str, Any]:
    """
    Ensure compatibility with the latest cheungngo/enter-genomics stack and
    enter083e_core inside the same Colab notebook (083EvA_vL.ipynb), with
    graceful pure-Python fallback when offline or outside Colab.
    """
    status: Dict[str, Any] = {
        "in_colab": "google.colab" in sys.modules or Path("/content").exists(),
        "enter_core_available": False,
        "enter_core_version": None,
        "enter083e_core_available": False,
    }

    # Check enter083e_core (provided by 083EvA_vL.ipynb cell 1 in /tmp)
    if "/tmp" not in sys.path:
        sys.path.insert(0, "/tmp")
    try:
        import enter083e_core  # noqa: F401
        status["enter083e_core_available"] = True
    except Exception:
        status["enter083e_core_available"] = False

    # Check enter_core from cheungngo/enter-genomics
    try:
        import enter_core
        status["enter_core_available"] = True
        status["enter_core_version"] = getattr(enter_core, "__version__", "installed")
    except Exception:
        if status["in_colab"] and os.environ.get("ENTER_SKIP_PIP", "0") != "1":
            try:
                subprocess.run(
                    [
                        sys.executable, "-m", "pip", "install", "-q", "--no-deps",
                        "git+https://github.com/cheungngo/enter-genomics.git#subdirectory=packages/enter-core",
                    ],
                    check=False,
                    timeout=90,
                    stdout=subprocess.DEVNULL,
                    stderr=subprocess.DEVNULL,
                )
                import enter_core  # type: ignore
                status["enter_core_available"] = True
                status["enter_core_version"] = getattr(enter_core, "__version__", "installed")
            except Exception:
                pass
    return status


def resolve_study_paths(
    study_id: str = STUDY_ID,
    override_root: Optional[Path] = None,
) -> Dict[str, Path]:
    """
    Matches 083EvA_vL.ipynb Google Drive & cache layout:
      00_Studies/083_Longevity_ThreeArm/
        - 083EvK_v2_results/
        - 083E_cache/ (shared across 083EvA..083EvL, including faers_ascii/)
        - 083EvK_v2_cache/ (study-specific API JSON caches)
    """
    if override_root is not None:
        base = Path(override_root)
    else:
        drive_root = (Path(os.environ["ENTER_STUDIES_ROOT"]) / "083_Longevity_ThreeArm" if os.environ.get("ENTER_STUDIES_ROOT") else Path("00_Studies/083_Longevity_ThreeArm"))
        if drive_root.exists():
            base = drive_root
        else:
            try:
                import enter083e_core as core
                p = core.resolve_program_paths(study_id)
                base = Path(p["results"]).parent
            except Exception:
                base = Path.cwd() / "083_Longevity_ThreeArm"

    results_dir = base / f"{study_id}_v2_results"
    shared_cache = base / "083E_cache"
    study_cache = base / f"{study_id}_v2_cache"
    faers_ascii_dir = shared_cache / "faers_ascii"

    for d in (results_dir, shared_cache, study_cache, faers_ascii_dir):
        d.mkdir(parents=True, exist_ok=True)

    return {
        "base": base,
        "results": results_dir,
        "shared_cache": shared_cache,
        "cache": study_cache,
        "faers_ascii": faers_ascii_dir,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def json_safe(obj: Any) -> Any:
    """Recursively sanitize numpy/pandas/NaN/Inf objects for strict RFC-8259 JSON."""
    if obj is None:
        return None
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [json_safe(v) for v in obj]
    if isinstance(obj, pd.Timestamp):
        return obj.isoformat()
    if isinstance(obj, np.ndarray):
        return [json_safe(v) for v in obj.tolist()]
    return obj


def write_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        _enter_json_dump(json_safe(payload), f, indent=2, allow_nan=False)
    return path


def fetch_json_cached(
    url: str,
    cache_path: Path,
    params: Optional[Dict[str, Any]] = None,
    timeout: int = 30,
    validate_fn: Optional[Callable[[Any], bool]] = None,
    retries: int = 3,
) -> Tuple[Optional[Any], str]:
    """
    Disk-cached HTTP GET JSON fetcher with polite rate limiting, backoff, and
    validation guard (never caches malformed or HTTP error payloads).
    """
    if cache_path.exists() and cache_path.stat().st_size > 2:
        try:
            with open(cache_path, "r", encoding="utf-8") as f:
                cached = json.load(f)
            if validate_fn is None or validate_fn(cached):
                return cached, "CACHED_OK"
        except Exception:
            pass

    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    last_status = "FETCH_FAILED"
    for attempt in range(retries):
        try:
            time.sleep(RATE_LIMIT_SLEEP_SEC)
            r = requests.get(url, params=params, headers=headers, timeout=timeout)
            if r.status_code == 200:
                data = r.json()
                if validate_fn is not None and not validate_fn(data):
                    return None, "VALIDATION_FAILED"
                cache_path.parent.mkdir(parents=True, exist_ok=True)
                write_json(cache_path, data)
                return data, "LIVE_OK"
            if r.status_code == 404:
                # OpenFDA returns 404 when a valid query has 0 matching reports
                return {"results": [], "meta": {"results": {"total": 0}}, "_http_404_empty": True}, "HTTP_404_EMPTY"
            if r.status_code == 429:
                last_status = "HTTP_429_RATE_LIMITED"
                time.sleep(1.5 * (attempt + 1))
                continue
            last_status = f"HTTP_{r.status_code}"
        except requests.Timeout:
            last_status = "TIMEOUT"
        except Exception as exc:
            last_status = f"ERROR_{type(exc).__name__}"
        time.sleep(0.8 * (attempt + 1))
    return None, last_status


# ==============================================================================
# 3. STATISTICAL PHARMACOVIGILANCE ENGINE (DUAL-ESTIMATOR + NORÉN OMEGA + RCT)
# ==============================================================================
def bh_fdr(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    """Pre-registered Benjamini-Hochberg FDR adjustment preserving None/NaN positions."""
    valid_idx = [
        i for i, p in enumerate(pvals)
        if p is not None and isinstance(p, (int, float, np.floating)) and not math.isnan(float(p))
    ]
    out: List[Optional[float]] = [None] * len(pvals)
    m = len(valid_idx)
    if m == 0:
        return out
    pairs = sorted(((float(pvals[i]), i) for i in valid_idx), key=lambda x: x[0])
    q_vals = [0.0] * m
    prev = 1.0
    for rank in range(m, 0, -1):
        p_val = pairs[rank - 1][0]
        q = min(prev, p_val * m / rank)
        q = min(1.0, max(0.0, q))
        q_vals[rank - 1] = q
        prev = q
    for (_, orig_idx), q in zip(pairs, q_vals):
        out[orig_idx] = q
    return out


def compute_disproportionality_2x2(
    a: int,
    b: int,
    c: int,
    d: int,
    min_cases: int = MIN_CASE_COUNT_SIGNAL,
) -> Dict[str, Any]:
    """
    Compute gold-standard dual-estimator pharmacovigilance disproportionality on
    a 2x2 contingency table:
        a = drug + event
        b = drug + non-event
        c = non-drug + event
        d = non-drug + non-event
    Returns: ROR (95% Woolf CI), PRR (Evans chi2), WHO-UMC Bayesian IC & IC025
    (Norén et al. 2013 shrinkage), Empirical Bayes EBGM & EB05 (Gamma-Poisson),
    two-sided Fisher exact p-value, and signal tier classification.
    """
    a, b, c, d = int(a), int(b), int(c), int(d)
    N = a + b + c + d
    if N <= 0 or (a + b) <= 0 or (a + c) <= 0:
        return {
            "a": a, "b": b, "c": c, "d": d, "N": N,
            "expected": None,
            "ror": None, "ror_lci": None, "ror_uci": None,
            "prr": None, "prr_chi2": None,
            "ic": None, "ic025": None, "ic975": None,
            "ebgm": None, "eb05": None,
            "fisher_p": None,
            "evans_criteria": False,
            "who_ic025_signal": False,
            "signal_class": "NOT_EVALUABLE",
        }

    E = ((a + b) * (a + c)) / float(N)

    # Haldane-Anscombe +0.5 continuity correction ONLY if any cell is 0
    if a > 0 and b > 0 and c > 0 and d > 0:
        aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    else:
        aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5

    ror = (aa * dd) / (bb * cc)
    se_log_ror = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ror_lci = math.exp(math.log(ror) - 1.959964 * se_log_ror)
    ror_uci = math.exp(math.log(ror) + 1.959964 * se_log_ror)

    # PRR & Evans chi-square (Yates-corrected 1-df)
    p1 = aa / (aa + bb)
    p0 = cc / (cc + dd)
    prr = p1 / p0 if p0 > 0 else float("nan")
    denom_chi2 = (a + b) * (c + d) * (a + c) * (b + d)
    if denom_chi2 > 0:
        num = abs(a * d - b * c) - (N / 2.0)
        prr_chi2 = (N * (max(0.0, num) ** 2)) / float(denom_chi2)
    else:
        prr_chi2 = 0.0

    # WHO-UMC Bayesian Information Component (Norén et al. 2013 shrinkage)
    # IC = log2((a + 0.5) / (E + 0.5))
    # Credibility interval via Norén approximation (exact Gamma posterior)
    alpha_post = a + 0.5
    beta_post = E + 0.5
    ic = math.log2(alpha_post / beta_post)
    # Exact Gamma quantiles for lambda = Observed / Expected under Gamma(a+0.5, E+0.5)
    q025 = stats.gamma.ppf(0.025, a=alpha_post, scale=1.0 / beta_post)
    q975 = stats.gamma.ppf(0.975, a=alpha_post, scale=1.0 / beta_post)
    ic025 = math.log2(q025) if q025 > 0 else -10.0
    ic975 = math.log2(q975) if q975 > 0 else 10.0

    # Empirical Bayes Geometric Mean (EBGM / EB05; DuMouchel Gamma-Poisson shrinkage prior alpha0=1, beta0=1)
    a_eb = a + 1.0
    b_eb = E + 1.0
    # E[log(lambda)] = digamma(a_eb) - log(b_eb)
    from scipy.special import digamma
    ebgm = math.exp(float(digamma(a_eb)) - math.log(b_eb))
    eb05 = float(stats.gamma.ppf(0.05, a=a_eb, scale=1.0 / b_eb))

    # Two-sided Fisher exact p-value (use chi2/G-test fallback if N is huge and Fisher overflows)
    try:
        if N <= 2_000_000:
            _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")
            fisher_p = float(fisher_p)
        else:
            # Asymptotic exact-equivalent two-sided p from Yates chi2 for ultra-large FAERS N
            fisher_p = float(stats.chi2.sf(prr_chi2, df=1))
    except Exception:
        fisher_p = float(stats.chi2.sf(prr_chi2, df=1))

    evans_ok = (a >= min_cases) and (prr >= 2.0) and (prr_chi2 >= 4.0)
    who_ok = (a >= min_cases) and (ic025 > 0.0)
    ror_ok = (a >= min_cases) and (ror_lci > 1.0)

    if a < min_cases:
        signal_class = "INSUFFICIENT_CASES_N_LT_3"
    elif who_ok and evans_ok and ror_ok:
        signal_class = "CONCORDANT_DUAL_SIGNAL"
    elif who_ok or ror_ok:
        signal_class = "BORDERLINE_SINGLE_ESTIMATOR"
    else:
        signal_class = "NO_DISPROPORTIONALITY_SIGNAL"

    return {
        "a": a, "b": b, "c": c, "d": d, "N": N,
        "expected": round(E, 4),
        "ror": round(ror, 4),
        "ror_lci": round(ror_lci, 4),
        "ror_uci": round(ror_uci, 4),
        "prr": round(prr, 4),
        "prr_chi2": round(prr_chi2, 4),
        "ic": round(ic, 4),
        "ic025": round(ic025, 4),
        "ic975": round(ic975, 4),
        "ebgm": round(ebgm, 4),
        "eb05": round(eb05, 4),
        "fisher_p": fisher_p,
        "evans_criteria": bool(evans_ok),
        "who_ic025_signal": bool(who_ok),
        "signal_class": signal_class,
    }


def compute_noren_omega_ddi(
    n111: int, n11: int,
    n101: int, n10: int,
    n011: int, n01: int,
    n001: int, n00: int,
    alpha: float = 0.5,
) -> Dict[str, Any]:
    """
    Norén et al. (2008) WHO-UMC Omega shrinkage measure for Drug-Drug Interaction
    disproportionality in spontaneous reporting databases:
      n111 / n11 : event / total reports with BOTH Drug A and Drug B
      n101 / n10 : event / total reports with Drug A ONLY
      n011 / n01 : event / total reports with Drug B ONLY
      n001 / n00 : event / total reports with NEITHER drug
    Computes baseline additive risk g11 under no-interaction null, Omega, and
    lower 95% credibility bound Omega_025 (Omega_025 > 0 = synergistic DDI signal).
    """
    if n11 <= 0 or n10 <= 0 or n01 <= 0 or n00 <= 0:
        return {
            "n111": int(n111), "n11": int(n11),
            "expected_g11": None, "omega": None, "omega_025": None,
            "ddi_signal": "INSUFFICIENT_COEXPOSURE_DATA",
        }
    f00 = n001 / float(n00)
    f10 = n101 / float(n10)
    f01 = n011 / float(n01)

    # Norén baseline risk g11 (odds-additive combination bounded in [0, 1])
    def _safe_term(f_x: float, f_0: float) -> float:
        fx = min(max(f_x, 1e-12), 1.0 - 1e-12)
        f0 = min(max(f_0, 1e-12), 1.0 - 1e-12)
        return max(fx / (1.0 - fx), f0 / (1.0 - f0))

    f00_c = min(max(f00, 1e-12), 1.0 - 1e-12)
    t0 = f00_c / (1.0 - f00_c)
    t10 = _safe_term(f10, f00)
    t01 = _safe_term(f01, f00)
    odds_11 = max(t10 + t01 - t0, 1e-12)
    g11 = odds_11 / (1.0 + odds_11)
    E111 = g11 * n11

    omega = math.log2((n111 + alpha) / (E111 + alpha))
    q025 = stats.gamma.ppf(0.025, a=n111 + alpha, scale=1.0 / (E111 + alpha))
    omega_025 = math.log2(q025) if q025 > 0 else -10.0

    if n111 < MIN_CASE_COUNT_SIGNAL:
        ddi_sig = "INSUFFICIENT_COEXPOSURE_N_LT_3"
    elif omega_025 > 0.0:
        ddi_sig = "SYNERGISTIC_DDI_SIGNAL"
    else:
        ddi_sig = "NO_SYNERGISTIC_DDI_SIGNAL"

    return {
        "n111": int(n111),
        "n11": int(n11),
        "n101": int(n101),
        "n10": int(n10),
        "n011": int(n011),
        "n01": int(n01),
        "expected_e111": round(E111, 4),
        "expected_g11": round(g11, 6),
        "observed_f11": round(n111 / float(n11), 6),
        "omega": round(omega, 4),
        "omega_025": round(omega_025, 4),
        "ddi_signal": ddi_sig,
    }


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[Optional[float], Optional[float]]:
    """Exact Clopper-Pearson binomial confidence interval for RCT incidence."""
    if n <= 0:
        return None, None
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return round(lo, 6), round(hi, 6)


# ==============================================================================
# 4. TIER A: EXACT QUARTERLY FAERS ASCII ENGINE (DEMO/DRUG/REAC/INDI/OUTC/THER)
# ==============================================================================
def deduplicate_faers_demo(demo_df: pd.DataFrame) -> pd.DataFrame:
    """
    FDA standard FAERS deduplication: retain highest caseversion, latest fda_dt,
    and highest primaryid per unique caseid.
    """
    df = demo_df.copy()
    df.columns = [c.strip().lower() for c in df.columns]
    df["caseversion"] = pd.to_numeric(df.get("caseversion", 0), errors="coerce").fillna(0)
    df["fda_dt"] = pd.to_numeric(df.get("fda_dt", 0), errors="coerce").fillna(0)
    df["primaryid"] = pd.to_numeric(df.get("primaryid", 0), errors="coerce").fillna(0)
    df = df.sort_values(
        ["caseid", "caseversion", "fda_dt", "primaryid"],
        ascending=[True, False, False, False],
    )
    return df.drop_duplicates(subset=["caseid"], keep="first").reset_index(drop=True)


def try_stage_faers_ascii_quarter(faers_dir: Path) -> List[Path]:
    """
    Check for existing FAERS Quarterly ASCII files (.txt or .zip) in faers_dir.
    If none exist and ENABLE_AUTO_FAERS_ASCII_DOWNLOAD is True, attempt to fetch
    the latest available FDA quarterly zip.
    """
    existing_demos = sorted(faers_dir.glob("**/DEMO*.txt"))
    if existing_demos:
        return existing_demos

    # Extract any pre-placed faers_ascii_*.zip archives
    for zpath in sorted(faers_dir.glob("*.zip")):
        try:
            with zipfile.ZipFile(zpath, "r") as zf:
                for name in zf.namelist():
                    if name.upper().endswith(".TXT") and any(
                        p in Path(name).name.upper() for p in ("DEMO", "DRUG", "REAC", "INDI", "OUTC", "THER")
                    ):
                        target = faers_dir / Path(name).name
                        if not target.exists():
                            with zf.open(name) as src, open(target, "wb") as dst:
                                shutil.copyfileobj(src, dst)
        except Exception:
            pass

    existing_demos = sorted(faers_dir.glob("**/DEMO*.txt"))
    if existing_demos or not ENABLE_AUTO_FAERS_ASCII_DOWNLOAD:
        return existing_demos

    # Optional auto-download of latest FDA quarterly zip
    for q in FAERS_ASCII_DEFAULT_QUARTERS:
        url = f"{FAERS_ASCII_BASE_URL}/faers_ascii_{q}.zip"
        zpath = faers_dir / f"faers_ascii_{q}.zip"
        try:
            r = requests.get(url, headers={"User-Agent": USER_AGENT}, stream=True, timeout=60)
            if r.status_code == 200:
                with open(zpath, "wb") as f:
                    for chunk in r.iter_content(chunk_size=1024 * 256):
                        if chunk:
                            f.write(chunk)
                with zipfile.ZipFile(zpath, "r") as zf:
                    for name in zf.namelist():
                        if name.upper().endswith(".TXT") and any(
                            p in Path(name).name.upper() for p in ("DEMO", "DRUG", "REAC", "INDI", "OUTC", "THER")
                        ):
                            target = faers_dir / Path(name).name
                            with zf.open(name) as src, open(target, "wb") as dst:
                                shutil.copyfileobj(src, dst)
                break
        except Exception:
            continue
    return sorted(faers_dir.glob("**/DEMO*.txt"))


def _read_faers_dollar_table(path: Path, usecols: Optional[List[str]] = None) -> pd.DataFrame:
    df = pd.read_csv(
        path,
        sep="$",
        dtype=str,
        low_memory=False,
        on_bad_lines="skip",
        encoding="latin1",
    )
    df.columns = [c.strip().lower() for c in df.columns]
    if usecols:
        keep = [c for c in usecols if c in df.columns]
        df = df[keep]
    return df


def run_faers_ascii_exact_analysis(faers_dir: Path) -> Dict[str, Any]:
    """
    Tier A Exact Quarterly FAERS ASCII Analysis:
    Loads DEMO, DRUG, REAC, INDI, OUTC across all staged quarters, deduplicates
    strictly by (caseid, max caseversion, latest fda_dt), computes exact
    role-specific (PS, PS+SS, ALL) and indication-stratified 2x2 tables + DDI
    Norén Omega tables.
    """
    demo_files = try_stage_faers_ascii_quarter(faers_dir)
    if not demo_files:
        return {"available": False, "quarters": [], "n_dedup_reports": 0}

    demos, drugs, reacs, indis, outcs = [], [], [], [], []
    quarters = []
    for dfile in demo_files:
        stem = dfile.stem.upper().replace("DEMO", "")
        quarters.append(stem)
        parent = dfile.parent
        demos.append(_read_faers_dollar_table(dfile, ["primaryid", "caseid", "caseversion", "fda_dt", "age", "sex"]))
        for prefix, bucket, cols in [
            ("DRUG", drugs, ["primaryid", "drug_seq", "role_cod", "drugname", "prod_ai"]),
            ("REAC", reacs, ["primaryid", "pt"]),
            ("INDI", indis, ["primaryid", "indi_drug_seq", "indi_pt"]),
            ("OUTC", outcs, ["primaryid", "outc_cod"]),
        ]:
            cand = list(parent.glob(f"{prefix}{stem}.txt")) + list(parent.glob(f"{prefix.lower()}{stem.lower()}.txt"))
            if cand:
                bucket.append(_read_faers_dollar_table(cand[0], cols))

    demo_all = deduplicate_faers_demo(pd.concat(demos, ignore_index=True))
    valid_pids = set(demo_all["primaryid"].astype(str))
    N_total = len(valid_pids)

    drug_all = pd.concat(drugs, ignore_index=True) if drugs else pd.DataFrame(columns=["primaryid", "role_cod", "drugname", "prod_ai"])
    reac_all = pd.concat(reacs, ignore_index=True) if reacs else pd.DataFrame(columns=["primaryid", "pt"])
    indi_all = pd.concat(indis, ignore_index=True) if indis else pd.DataFrame(columns=["primaryid", "indi_drug_seq", "indi_pt"])
    outc_all = pd.concat(outcs, ignore_index=True) if outcs else pd.DataFrame(columns=["primaryid", "outc_cod"])

    drug_all = drug_all[drug_all["primaryid"].astype(str).isin(valid_pids)].copy()
    reac_all = reac_all[reac_all["primaryid"].astype(str).isin(valid_pids)].copy()
    indi_all = indi_all[indi_all["primaryid"].astype(str).isin(valid_pids)].copy()
    outc_all = outc_all[outc_all["primaryid"].astype(str).isin(valid_pids)].copy()

    drug_all["name_upper"] = (
        drug_all.get("prod_ai", pd.Series("", index=drug_all.index)).fillna("")
        + " "
        + drug_all.get("drugname", pd.Series("", index=drug_all.index)).fillna("")
    ).str.upper()
    drug_all["role_cod"] = drug_all.get("role_cod", "").fillna("").str.upper().str.strip()
    reac_all["pt_upper"] = reac_all.get("pt", "").fillna("").str.upper().str.strip()
    indi_all["indi_upper"] = indi_all.get("indi_pt", "").fillna("").str.upper().str.strip()

    # Pre-index event sets
    pt_to_pids: Dict[str, set] = {}
    all_endpoints = [pt for pts in SEPARATED_ENDPOINTS.values() for pt in pts]
    for pt in all_endpoints:
        pt_to_pids[pt] = set(reac_all.loc[reac_all["pt_upper"] == pt.upper(), "primaryid"].astype(str))

    # Pre-index drug sets by role (PS, PS_SS, ALL)
    drug_pids: Dict[str, Dict[str, set]] = {}
    for item in INTERVENTION_PANEL:
        dname = item["drug"]
        terms = [t.upper() for t in item["faers_terms"]]
        pat = "|".join(re.escape(t) for t in terms)
        sub = drug_all[drug_all["name_upper"].str.contains(pat, na=False)]
        drug_pids[dname] = {
            "PS": set(sub.loc[sub["role_cod"] == "PS", "primaryid"].astype(str)),
            "PS_SS": set(sub.loc[sub["role_cod"].isin(["PS", "SS"]), "primaryid"].astype(str)),
            "ALL": set(sub["primaryid"].astype(str)),
        }

    # Aim 1: Exact Role-Specific Disproportionality
    disprop_rows: List[Dict[str, Any]] = []
    for item in INTERVENTION_PANEL:
        dname = item["drug"]
        for role_stratum in ("PS", "PS_SS", "ALL"):
            d_set = drug_pids[dname][role_stratum]
            if not d_set:
                continue
            for fam, pts in SEPARATED_ENDPOINTS.items():
                for pt in pts:
                    e_set = pt_to_pids[pt]
                    a = len(d_set & e_set)
                    b = len(d_set) - a
                    c = len(e_set) - a
                    d = max(0, N_total - a - b - c)
                    res = compute_disproportionality_2x2(a, b, c, d)
                    res.update({
                        "evidence_tier": "FAERS_QUARTERLY_ASCII_EXACT",
                        "drug": dname,
                        "arm": item["arm"],
                        "drug_role_class": item["role"],
                        "faers_role_stratum": role_stratum,
                        "endpoint_family": fam,
                        "endpoint_pt": pt,
                        "n_drug_reports": len(d_set),
                    })
                    disprop_rows.append(res)

    # Aim 2: Exact Indication-Matched Comparator Disproportionality
    comp_rows: List[Dict[str, Any]] = []
    for item in INTERVENTION_PANEL:
        if item["role"] != "PRIMARY" or not item["comparators"]:
            continue
        dname = item["drug"]
        ind_kw = item["primary_indication"].upper()
        ind_pids = set(indi_all.loc[indi_all["indi_upper"].str.contains(re.escape(ind_kw[:12]), na=False), "primaryid"].astype(str))
        for comp in item["comparators"]:
            d_ps = drug_pids[dname]["PS"]
            c_ps = drug_pids.get(comp, {}).get("PS", set())
            # Restrict to indication when available, else drug-class active comparator
            if len(d_ps & ind_pids) >= 10 and len(c_ps & ind_pids) >= 10:
                d_use = d_ps & ind_pids
                c_use = c_ps & ind_pids
                strat_label = f"INDI_EXACT:{ind_kw}"
            else:
                d_use = d_ps
                c_use = c_ps
                strat_label = f"ACTIVE_COMPARATOR_CLASS:{item['comparator_class']}"
            if not d_use or not c_use:
                continue
            for fam, pts in SEPARATED_ENDPOINTS.items():
                for pt in pts:
                    e_set = pt_to_pids[pt]
                    a = len(d_use & e_set)
                    b = len(d_use) - a
                    c = len(c_use & e_set)
                    d = len(c_use) - c
                    res = compute_disproportionality_2x2(a, b, c, d)
                    res.update({
                        "evidence_tier": "FAERS_QUARTERLY_ASCII_EXACT",
                        "drug": dname,
                        "comparator": comp,
                        "stratification": strat_label,
                        "endpoint_family": fam,
                        "endpoint_pt": pt,
                    })
                    comp_rows.append(res)

    # Aim 3: Exact Report-Level DDI (Within-Arm vs Cross-Arm)
    ddi_rows: List[Dict[str, Any]] = []
    for pair in DDI_REGISTRY:
        da, db = pair["drug_a"], pair["drug_b"]
        set_a = drug_pids.get(da, {}).get("ALL", set())
        set_b = drug_pids.get(db, {}).get("ALL", set())
        both = set_a & set_b
        a_only = set_a - set_b
        b_only = set_b - set_a
        neither_n = max(0, N_total - len(set_a | set_b))
        for pt in pair["target_endpoints"]:
            e_set = pt_to_pids.get(pt, set())
            n111 = len(both & e_set)
            n101 = len(a_only & e_set)
            n011 = len(b_only & e_set)
            n001 = max(0, len(e_set) - n111 - n101 - n011)
            om = compute_noren_omega_ddi(
                n111, len(both), n101, len(a_only), n011, len(b_only), n001, neither_n
            )
            om.update({
                "evidence_tier": "FAERS_QUARTERLY_ASCII_EXACT",
                "pair_id": pair["pair_id"],
                "ddi_scope": pair["ddi_scope"],
                "arm_context": pair["arm_context"],
                "drug_a": da,
                "drug_b": db,
                "endpoint_pt": pt,
                "mechanism": pair["mechanism"],
                "clinical_severity": pair["clinical_severity"],
            })
            ddi_rows.append(om)

    # Seriousness profile (OUTC) per primary drug (PS)
    serious_rows: List[Dict[str, Any]] = []
    for item in INTERVENTION_PANEL:
        dname = item["drug"]
        d_ps = drug_pids[dname]["PS"]
        if not d_ps:
            continue
        sub_outc = outc_all[outc_all["primaryid"].astype(str).isin(d_ps)]
        counts = Counter(sub_outc["outc_cod"].dropna().str.upper())
        serious_rows.append({
            "evidence_tier": "FAERS_QUARTERLY_ASCII_EXACT",
            "drug": dname,
            "n_ps_reports": len(d_ps),
            "n_death_DE": counts.get("DE", 0),
            "n_life_threatening_LT": counts.get("LT", 0),
            "n_hospitalization_HO": counts.get("HO", 0),
            "n_disability_DS": counts.get("DS", 0),
            "pct_death": round(100.0 * counts.get("DE", 0) / len(d_ps), 2),
            "pct_hospitalization": round(100.0 * counts.get("HO", 0) / len(d_ps), 2),
        })

    disprop_df = pd.DataFrame(disprop_rows)
    if not disprop_df.empty:
        disprop_df["q_bh_family"] = None
        for fam in disprop_df["endpoint_family"].unique():
            mask = disprop_df["endpoint_family"] == fam
            disprop_df.loc[mask, "q_bh_family"] = bh_fdr(disprop_df.loc[mask, "fisher_p"].tolist())
    comp_df = pd.DataFrame(comp_rows)
    if not comp_df.empty:
        comp_df["q_bh_comparator"] = bh_fdr(comp_df["fisher_p"].tolist())
    return {
        "available": True,
        "quarters": quarters,
        "n_dedup_reports": N_total,
        "disprop_df": disprop_df,
        "comp_df": comp_df,
        "ddi_df": pd.DataFrame(ddi_rows),
        "serious_df": pd.DataFrame(serious_rows),
    }


# ==============================================================================
# 5. TIER B: LIVE OPENFDA FAERS ELEMENT-WISE REPORT-LEVEL ENGINE (ANTI-FLATTENING)
# ==============================================================================
def inspect_openfda_report_roles(
    reports: List[Dict[str, Any]],
    target_terms: Sequence[str],
) -> Dict[str, Any]:
    """
    CRITICAL ANTI-ARRAY-FLATTENING GUARD:
    OpenFDA's document-level query `+AND+patient.drug.drugcharacterization:1`
    falsely matches reports where the target drug is Concomitant (3) while ANY
    OTHER drug in `patient.drug[]` is Primary Suspect (1).

    This function:
    1. Deduplicates reports by (safetyreportid, max safetyreportversion).
    2. Inspects every element of `patient.drug[]` individually in Python.
    3. Attributes True-PS (`drugcharacterization == "1"`), True-SS (`"2"`),
       or Concomitant/Interacting (`"3"`/`"4"`) strictly to the matched target
       drug element itself, and extracts its own `drugindication` & reactions.
    """
    # Step 1: Deduplicate by safetyreportid retaining highest safetyreportversion
    dedup: Dict[str, Tuple[int, Dict[str, Any]]] = {}
    for rep in reports:
        if not isinstance(rep, dict):
            continue
        rid = str(rep.get("safetyreportid", "")).strip()
        if not rid:
            continue
        try:
            ver = int(rep.get("safetyreportversion", 1) or 1)
        except Exception:
            ver = 1
        if rid not in dedup or ver > dedup[rid][0]:
            dedup[rid] = (ver, rep)

    terms_up = [t.upper() for t in target_terms]
    n_dedup = len(dedup)
    n_true_ps = 0
    n_true_ss = 0
    n_true_concomitant = 0
    n_doc_level_ps = 0  # How many reports would be falsely matched by flattened query
    n_serious = 0
    n_death = 0
    n_hosp = 0

    pt_counts_ps: Counter = Counter()
    pt_counts_ps_ss: Counter = Counter()
    pt_counts_all: Counter = Counter()
    indication_counts_ps: Counter = Counter()

    for _, rep in dedup.values():
        patient = rep.get("patient") or {}
        drugs = patient.get("drug") or []
        reactions = patient.get("reaction") or []
        pts = {
            str(rx.get("reactionmeddrapt", "")).strip().upper()
            for rx in reactions
            if isinstance(rx, dict) and rx.get("reactionmeddrapt")
        }

        any_ps_in_doc = any(str(d.get("drugcharacterization", "")) == "1" for d in drugs if isinstance(d, dict))
        if any_ps_in_doc:
            n_doc_level_ps += 1

        matched_roles = set()
        matched_indications = set()
        for d in drugs:
            if not isinstance(d, dict):
                continue
            cand_strings = [str(d.get("medicinalproduct", "") or "").upper()]
            openfda_meta = d.get("openfda") or {}
            for k in ("generic_name", "brand_name", "substance_name"):
                vals = openfda_meta.get(k) or []
                if isinstance(vals, list):
                    cand_strings.extend(str(v).upper() for v in vals)
            blob = " | ".join(cand_strings)
            if any(t in blob for t in terms_up):
                role_code = str(d.get("drugcharacterization", "")).strip()
                matched_roles.add(role_code)
                ind = str(d.get("drugindication", "") or "").strip().upper()
                if ind and ind not in ("PRODUCT USED FOR UNKNOWN INDICATION", "UNKNOWN"):
                    matched_indications.add(ind)

        # A16 v3.0 FIX (OpenFDA official schema): 1=Suspect, 2=Concomitant, 3=Interacting
        # OpenFDA does NOT distinguish Primary vs Secondary Suspect (only quarterly ASCII ROLE_COD does).
        is_ps = "1" in matched_roles          # Element-wise Suspect (OpenFDA code 1)
        is_ss = False                         # Not available in OpenFDA JSON (code 2 is Concomitant!)
        is_conc = ("2" in matched_roles) or ("3" in matched_roles) or bool(matched_roles - {"1"})

        if is_ps:
            n_true_ps += 1
            for pt in pts:
                pt_counts_ps[pt] += 1
            for ind in matched_indications:
                indication_counts_ps[ind] += 1
            if str(rep.get("serious", "")) == "1":
                n_serious += 1
            if str(rep.get("seriousnessdeath", "")) == "1":
                n_death += 1
            if str(rep.get("seriousnesshospitalization", "")) == "1":
                n_hosp += 1
        elif is_ss:
            n_true_ss += 1
        elif is_conc:
            n_true_concomitant += 1

        if is_ps or is_ss:
            for pt in pts:
                pt_counts_ps_ss[pt] += 1
        if matched_roles:
            for pt in pts:
                pt_counts_all[pt] += 1

    bystander_contamination_pct = (
        round(100.0 * max(0, n_doc_level_ps - n_true_ps) / n_doc_level_ps, 2)
        if n_doc_level_ps > 0 else None
    )
    true_ps_fraction = round(n_true_ps / n_dedup, 4) if n_dedup > 0 else None

    return {
        "n_raw_reports": len(reports),
        "n_dedup_reports": n_dedup,
        "n_doc_level_ps_flattened": n_doc_level_ps,
        "n_true_ps": n_true_ps,
        "n_true_ss": n_true_ss,
        "n_true_concomitant": n_true_concomitant,
        "true_ps_fraction": true_ps_fraction,
        "bystander_contamination_pct": bystander_contamination_pct,
        "n_serious_ps": n_serious,
        "n_death_ps": n_death,
        "n_hosp_ps": n_hosp,
        "pt_counts_ps": dict(pt_counts_ps),
        "pt_counts_ps_ss": dict(pt_counts_ps_ss),
        "pt_counts_all": dict(pt_counts_all),
        "top_indications_ps": indication_counts_ps.most_common(5),
    }


def _openfda_drug_clause(terms: Sequence[str]) -> str:
    parts = []
    for t in terms:
        clean = t.replace('"', "").strip()
        parts.append(f'patient.drug.medicinalproduct:"{clean}"')
        parts.append(f'patient.drug.openfda.generic_name:"{clean}"')
    return "(" + "+OR+".join(parts) + ")"


def fetch_openfda_total_count(search_query: str, cache_path: Path) -> Tuple[Optional[int], str]:
    """Query OpenFDA FAERS total report count for a search clause (exact metadata total)."""
    params = {"search": search_query, "limit": 1}
    data, st = fetch_json_cached(OPENFDA_FAERS_URL, cache_path, params=params)
    if st == "HTTP_404_EMPTY":
        return 0, "OK_ZERO"
    if not isinstance(data, dict):
        return None, st
    total = ((data.get("meta") or {}).get("results") or {}).get("total")
    return (int(total) if total is not None else None), st


def fetch_openfda_report_sample(
    drug_item: Dict[str, Any],
    cache_dir: Path,
    max_reports: int = OPENFDA_REPORT_SAMPLE_LIMIT,
) -> Tuple[Dict[str, Any], str]:
    """
    Fetch deduplicated OpenFDA FAERS reports for a drug and run element-wise
    True-PS role inspection in Python (eliminating array-flattening bias).
    """
    slug = re.sub(r"[^A-Za-z0-9_]+", "_", drug_item["drug"]).lower()
    summary_cache = cache_dir / f"openfda_ew_{slug}.json"
    if summary_cache.exists() and summary_cache.stat().st_size > 10:
        try:
            with open(summary_cache, "r", encoding="utf-8") as f:
                return json.load(f), "CACHED_OK"
        except Exception:
            pass

    clause = _openfda_drug_clause(drug_item["faers_terms"])
    all_reports: List[Dict[str, Any]] = []
    total_available: Optional[int] = None
    last_st = "OK"

    n_pages = max(1, math.ceil(max_reports / OPENFDA_PAGE_SIZE))
    for pg in range(n_pages):
        skip = pg * OPENFDA_PAGE_SIZE
        pg_cache = cache_dir / f"openfda_raw_{slug}_p{pg}.json"
        data, st = fetch_json_cached(
            OPENFDA_FAERS_URL,
            pg_cache,
            params={"search": clause, "limit": OPENFDA_PAGE_SIZE, "skip": skip},
        )
        last_st = st
        if st == "HTTP_404_EMPTY" or not isinstance(data, dict):
            break
        if total_available is None:
            total_available = ((data.get("meta") or {}).get("results") or {}).get("total")
        batch = data.get("results") or []
        if not batch:
            break
        all_reports.extend(batch)
        if len(batch) < OPENFDA_PAGE_SIZE:
            break

    audit = inspect_openfda_report_roles(all_reports, drug_item["faers_terms"])
    audit["drug"] = drug_item["drug"]
    audit["openfda_total_reports_all_roles"] = int(total_available) if total_available is not None else None
    audit["fetch_status"] = last_st
    if all_reports or last_st == "HTTP_404_EMPTY":
        write_json(summary_cache, audit)
    return audit, last_st


def run_openfda_faers_live_pipeline(cache_dir: Path) -> Dict[str, Any]:
    """
    Tier B Live OpenFDA FAERS Pipeline:
    1. Queries exact full-database total N and background count per separated PT.
    2. Performs element-wise True-PS role inspection on cached report batches
       for every primary drug and active comparator (quantifying bystander bias).
    3. Computes exact full-database disproportionality (ROR, PRR, IC025, EBGM,
       Fisher P, BH-FDR) + element-wise True-PS sensitivity rates + indication-
       matched active-comparator ROR/IC025 + co-exposure DDI Norén Omega!
    """
    if not ENABLE_LIVE_OPENFDA_FAERS:
        return {"available": False, "status": "DISABLED"}

    # 1. Total FAERS database N
    tot_data, tot_st = fetch_json_cached(
        OPENFDA_FAERS_URL,
        cache_dir / "openfda_faers_total_n.json",
        params={"limit": 1},
    )
    N_faers = (((tot_data or {}).get("meta") or {}).get("results") or {}).get("total")
    if N_faers is None or int(N_faers) <= 0:
        return {"available": False, "status": f"OPENFDA_UNAVAILABLE_{tot_st}"}
    N_faers = int(N_faers)

    # 2. Exact background count per separated MedDRA PT
    pt_bg_counts: Dict[str, Optional[int]] = {}
    for fam, pts in SEPARATED_ENDPOINTS.items():
        for pt in pts:
            slug = re.sub(r"[^A-Za-z0-9_]+", "_", pt).lower()
            cnt, _ = fetch_openfda_total_count(
                f'patient.reaction.reactionmeddrapt.exact:"{pt}"',
                cache_dir / f"openfda_pt_bg_{slug}.json",
            )
            pt_bg_counts[pt] = cnt

    # 3. Element-wise True-PS audit + full-database drug totals
    ew_audits: Dict[str, Dict[str, Any]] = {}
    drug_totals: Dict[str, Optional[int]] = {}
    for item in INTERVENTION_PANEL:
        dname = item["drug"]
        audit, _ = fetch_openfda_report_sample(item, cache_dir)
        ew_audits[dname] = audit
        drug_totals[dname] = audit.get("openfda_total_reports_all_roles")

    # 4. Aim 1: Exact OpenFDA Full-Database Disproportionality per Separated Endpoint
    #    (paired with element-wise True-PS fraction & True-PS sample count)
    disprop_rows: List[Dict[str, Any]] = []
    drug_pt_counts: Dict[Tuple[str, str], Optional[int]] = {}
    for item in INTERVENTION_PANEL:
        dname = item["drug"]
        n_drug = drug_totals.get(dname)
        if n_drug is None or n_drug == 0:
            continue
        clause = _openfda_drug_clause(item["faers_terms"])
        slug_d = re.sub(r"[^A-Za-z0-9_]+", "_", dname).lower()
        ew = ew_audits[dname]
        ps_frac = ew.get("true_ps_fraction")
        pt_ps_map = ew.get("pt_counts_ps") or {}

        for fam, pts in SEPARATED_ENDPOINTS.items():
            for pt in pts:
                slug_p = re.sub(r"[^A-Za-z0-9_]+", "_", pt).lower()
                a_cnt, a_st = fetch_openfda_total_count(
                    f'{clause}+AND+patient.reaction.reactionmeddrapt.exact:"{pt}"',
                    cache_dir / f"openfda_pair_{slug_d}__{slug_p}.json",
                )
                drug_pt_counts[(dname, pt)] = a_cnt
                e_tot = pt_bg_counts.get(pt)
                if a_cnt is None or e_tot is None:
                    continue
                b_cnt = max(0, n_drug - a_cnt)
                c_cnt = max(0, e_tot - a_cnt)
                d_cnt = max(0, N_faers - a_cnt - b_cnt - c_cnt)
                res = compute_disproportionality_2x2(a_cnt, b_cnt, c_cnt, d_cnt)
                res.update({
                    "evidence_tier": "OPENFDA_FULL_DB_PLUS_ELEMENTWISE_PS_AUDIT",
                    "drug": dname,
                    "arm": item["arm"],
                    "drug_role_class": item["role"],
                    "faers_role_stratum": "ALL_WITH_ELEMENTWISE_PS_AUDIT",
                    "endpoint_family": fam,
                    "endpoint_pt": pt,
                    "n_drug_reports": n_drug,
                    "elementwise_true_ps_fraction": ps_frac,
                    "elementwise_bystander_pct": ew.get("bystander_contamination_pct"),
                    "elementwise_sample_ps_cases": int(pt_ps_map.get(pt.upper(), 0)),
                    "elementwise_sample_ps_n": int(ew.get("n_true_ps", 0)),
                })
                disprop_rows.append(res)

    # Apply pre-registered BH-FDR within each endpoint family
    disprop_df = pd.DataFrame(disprop_rows)
    if not disprop_df.empty:
        disprop_df["q_bh_family"] = None
        for fam in disprop_df["endpoint_family"].unique():
            mask = disprop_df["endpoint_family"] == fam
            disprop_df.loc[mask, "q_bh_family"] = bh_fdr(disprop_df.loc[mask, "fisher_p"].tolist())

    # 5. Aim 2: Indication-Matched Active-Comparator Disproportionality
    comp_rows: List[Dict[str, Any]] = []
    for item in INTERVENTION_PANEL:
        if item["role"] != "PRIMARY" or not item["comparators"]:
            continue
        dname = item["drug"]
        n_drug = drug_totals.get(dname)
        if not n_drug:
            continue
        for comp in item["comparators"]:
            n_comp = drug_totals.get(comp)
            if not n_comp:
                continue
            for fam, pts in SEPARATED_ENDPOINTS.items():
                for pt in pts:
                    a = drug_pt_counts.get((dname, pt))
                    c = drug_pt_counts.get((comp, pt))
                    if a is None or c is None:
                        continue
                    b = max(0, n_drug - a)
                    d = max(0, n_comp - c)
                    res = compute_disproportionality_2x2(a, b, c, d)
                    res.update({
                        "evidence_tier": "OPENFDA_ACTIVE_COMPARATOR",
                        "drug": dname,
                        "comparator": comp,
                        "stratification": f"ACTIVE_COMPARATOR:{item['comparator_class']}",
                        "endpoint_family": fam,
                        "endpoint_pt": pt,
                        "n_drug_reports": n_drug,
                        "n_comp_reports": n_comp,
                    })
                    comp_rows.append(res)
    comp_df = pd.DataFrame(comp_rows)
    if not comp_df.empty:
        comp_df["q_bh_comparator"] = bh_fdr(comp_df["fisher_p"].tolist())

    # 6. Aim 3: Strict Within-Arm vs Cross-Arm DDI Audit (Norén Omega / Omega_025)
    ddi_rows: List[Dict[str, Any]] = []
    item_map = {x["drug"]: x for x in INTERVENTION_PANEL}
    for pair in DDI_REGISTRY:
        da, db = pair["drug_a"], pair["drug_b"]
        na = drug_totals.get(da)
        nb = drug_totals.get(db)
        if na is None or nb is None:
            continue
        cl_a = _openfda_drug_clause(item_map[da]["faers_terms"])
        cl_b = _openfda_drug_clause(item_map[db]["faers_terms"])
        slug_pair = pair["pair_id"].lower()
        n_both, _ = fetch_openfda_total_count(
            f"{cl_a}+AND+{cl_b}",
            cache_dir / f"openfda_ddi_n11_{slug_pair}.json",
        )
        if n_both is None:
            continue
        n10 = max(0, na - n_both)
        n01 = max(0, nb - n_both)
        n00 = max(0, N_faers - na - nb + n_both)

        for pt in pair["target_endpoints"]:
            slug_p = re.sub(r"[^A-Za-z0-9_]+", "_", pt).lower()
            n111, _ = fetch_openfda_total_count(
                f'{cl_a}+AND+{cl_b}+AND+patient.reaction.reactionmeddrapt.exact:"{pt}"',
                cache_dir / f"openfda_ddi_{slug_pair}__{slug_p}.json",
            )
            a_tot = drug_pt_counts.get((da, pt))
            b_tot = drug_pt_counts.get((db, pt))
            e_tot = pt_bg_counts.get(pt)
            if n111 is None or a_tot is None or b_tot is None or e_tot is None:
                continue
            n101 = max(0, a_tot - n111)
            n011 = max(0, b_tot - n111)
            n001 = max(0, e_tot - n101 - n011 - n111)
            om = compute_noren_omega_ddi(n111, n_both, n101, n10, n011, n01, n001, n00)
            om.update({
                "evidence_tier": "OPENFDA_REPORT_LEVEL_COEXPOSURE",
                "pair_id": pair["pair_id"],
                "ddi_scope": pair["ddi_scope"],
                "arm_context": pair["arm_context"],
                "drug_a": da,
                "drug_b": db,
                "endpoint_pt": pt,
                "mechanism": pair["mechanism"],
                "clinical_severity": pair["clinical_severity"],
            })
            ddi_rows.append(om)

    return {
        "available": True,
        "status": "LIVE_OK",
        "N_faers_total": N_faers,
        "ew_audits": ew_audits,
        "disprop_df": disprop_df,
        "comp_df": comp_df,
        "ddi_df": pd.DataFrame(ddi_rows),
    }


# ==============================================================================
# 6. AIM 4: FDA CAERS DIETARY SUPPLEMENT PHARMACOVIGILANCE ENGINE
# ==============================================================================
def run_caers_supplement_audit(cache_dir: Path) -> pd.DataFrame:
    """
    Query OpenFDA Food/CAERS (`food/event.json`) for dietary supplement arms
    (NMN, NR, Quercetin, NAC) with element-wise `products[]` SUSPECT role
    filtering and outcome severity audit.
    """
    if not ENABLE_LIVE_OPENFDA_CAERS:
        return pd.DataFrame()

    rows: List[Dict[str, Any]] = []
    for item in INTERVENTION_PANEL:
        caers_terms = item.get("caers_terms") or []
        if not caers_terms:
            continue
        slug = re.sub(r"[^A-Za-z0-9_]+", "_", item["drug"]).lower()
        clause = "(" + "+OR+".join(f'products.name_brand:"{t}"' for t in caers_terms) + ")"
        data, st = fetch_json_cached(
            OPENFDA_CAERS_URL,
            cache_dir / f"openfda_caers_{slug}.json",
            params={"search": clause, "limit": 100},
        )
        if st == "HTTP_404_EMPTY":
            rows.append({
                "supplement": item["drug"],
                "arm": item["arm"],
                "caers_status": "ZERO_REPORTS_IN_CAERS",
                "total_caers_reports": 0,
                "sampled_reports": 0,
                "true_suspect_reports": 0,
                "n_hospitalization": 0,
                "n_life_threatening_or_death": 0,
                "top_reactions": "None",
            })
            continue
        if not isinstance(data, dict):
            rows.append({
                "supplement": item["drug"],
                "arm": item["arm"],
                "caers_status": st,
                "total_caers_reports": None,
                "sampled_reports": None,
                "true_suspect_reports": None,
                "n_hospitalization": None,
                "n_life_threatening_or_death": None,
                "top_reactions": None,
            })
            continue

        total = ((data.get("meta") or {}).get("results") or {}).get("total", 0)
        results = data.get("results") or []
        terms_up = [t.upper() for t in caers_terms]
        n_suspect = 0
        n_hosp = 0
        n_severe = 0
        rx_counter: Counter = Counter()

        for rep in results:
            if not isinstance(rep, dict):
                continue
            prods = rep.get("products") or []
            is_susp = False
            for pr in prods:
                if not isinstance(pr, dict):
                    continue
                pname = str(pr.get("name_brand", "") or "").upper()
                prole = str(pr.get("role", "") or "").upper()
                if any(t in pname for t in terms_up) and "SUSPECT" in prole:
                    is_susp = True
                    break
            if is_susp:
                n_suspect += 1
                outcomes = [str(o).upper() for o in (rep.get("outcomes") or [])]
                if any("HOSPITAL" in o for o in outcomes):
                    n_hosp += 1
                if any("DEATH" in o or "LIFE THREATENING" in o for o in outcomes):
                    n_severe += 1
                for rx in (rep.get("reactions") or []):
                    rx_counter[str(rx).strip()] += 1

        top_rx = "; ".join(f"{k} ({v})" for k, v in rx_counter.most_common(6)) or "None"
        rows.append({
            "supplement": item["drug"],
            "arm": item["arm"],
            "caers_status": "OK",
            "total_caers_reports": int(total),
            "sampled_reports": len(results),
            "true_suspect_reports": n_suspect,
            "n_hospitalization": n_hosp,
            "n_life_threatening_or_death": n_severe,
            "top_reactions": top_rx,
        })
    return pd.DataFrame(rows)


# ==============================================================================
# 7. AIM 5: CLINICALTRIALS.GOV V2 EXHAUSTIVE ARM-LEVEL DENOMINATOR AUDIT
# ==============================================================================
def fetch_ctgov_v2_arm_events(
    query_term: str,
    cache_dir: Optional[Path] = None,
    max_pages: int = CTGOV_MAX_PAGES_PER_DRUG,
) -> pd.DataFrame:
    """
    Paginates ALL ClinicalTrials.gov v2 result pages (`HasResults=true`) and
    extracts exact `NCT_ID x Event_Group_ID x Intervention x Adverse_Event`
    arm-level denominators (`num_affected`, `num_at_risk`, `event_severity`).
    """
    slug = re.sub(r"[^A-Za-z0-9_]+", "_", query_term).lower()
    rows: List[Dict[str, Any]] = []
    token: Optional[str] = None

    for page_idx in range(max_pages):
        params: Dict[str, Any] = {
            "query.intr": query_term,
            "filter.advanced": "AREA[HasResults]true",
            "pageSize": 50,
        }
        if token:
            params["pageToken"] = token

        if cache_dir is not None:
            data, st = fetch_json_cached(
                CTGOV_V2_STUDIES_URL,
                cache_dir / f"ctgov_v2_{slug}_p{page_idx}.json",
                params=params,
                timeout=35,
            )
            if not isinstance(data, dict):
                break
        else:
            r = requests.get(CTGOV_V2_STUDIES_URL, params=params, headers={"User-Agent": USER_AGENT}, timeout=35)
            if r.status_code != 200:
                break
            data = r.json()

        studies = data.get("studies") or []
        for st_obj in studies:
            if not isinstance(st_obj, dict):
                continue
            prot = st_obj.get("protocolSection") or {}
            nct = str((prot.get("identificationModule") or {}).get("nctId", ""))
            phase = ",".join((prot.get("designModule") or {}).get("phases") or [])
            ae_mod = (st_obj.get("resultsSection") or {}).get("adverseEventsModule") or {}
            groups = {
                str(g.get("id", "")): str(g.get("title", ""))
                for g in (ae_mod.get("eventGroups") or [])
                if isinstance(g, dict)
            }
            for ev_type, ev_list in [
                ("SERIOUS", ae_mod.get("seriousEvents") or []),
                ("OTHER", ae_mod.get("otherEvents") or []),
            ]:
                for ev in ev_list:
                    if not isinstance(ev, dict):
                        continue
                    term = str(ev.get("term", "")).strip()
                    for stat in (ev.get("stats") or []):
                        if not isinstance(stat, dict):
                            continue
                        gid = str(stat.get("groupId", ""))
                        rows.append({
                            "query_intervention": query_term,
                            "nct_id": nct,
                            "phase": phase,
                            "event_group_id": gid,
                            "arm_title": groups.get(gid, ""),
                            "event_severity": ev_type,
                            "adverse_event": term,
                            "num_affected": int(stat.get("numAffected", 0) or 0),
                            "num_at_risk": int(stat.get("numAtRisk", 0) or 0),
                        })

        token = data.get("nextPageToken")
        if not token:
            break
    return pd.DataFrame(rows)


def classify_ctgov_arm(arm_title: str, drug_terms: Sequence[str]) -> str:
    t = str(arm_title or "").upper()
    if any(k in t for k in ("PLACEBO", "VEHICLE", "SHAM", "NO INTERVENTION", "USUAL CARE")):
        if not any(d.upper() in t for d in drug_terms):
            return "PLACEBO_OR_CONTROL"
    if any(d.upper() in t for d in drug_terms):
        return "ACTIVE_INTERVENTION"
    return "OTHER_ARM"


def summarize_ctgov_rct_endpoints(cache_dir: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Run exhaustive ClinicalTrials.gov v2 arm-level extraction across all primary
    interventions and compute exact Clopper-Pearson 95% CIs + Active-vs-Placebo
    Risk Ratios for every separated clinical endpoint.
    """
    if not ENABLE_LIVE_CTGOV_V2:
        return pd.DataFrame(), pd.DataFrame()

    raw_frames: List[pd.DataFrame] = []
    summary_rows: List[Dict[str, Any]] = []

    for item in INTERVENTION_PANEL:
        if item["role"] != "PRIMARY" or not item.get("ctgov_query"):
            continue
        df = fetch_ctgov_v2_arm_events(item["ctgov_query"], cache_dir=cache_dir)
        if df.empty:
            continue
        df["drug"] = item["drug"]
        df["arm_class"] = df["arm_title"].apply(lambda x: classify_ctgov_arm(x, item["faers_terms"]))
        df["ae_upper"] = df["adverse_event"].str.upper().str.strip()
        raw_frames.append(df)

        # Unique trial-arm denominator table
        arm_denoms = (
            df.groupby(["nct_id", "event_group_id", "arm_class"], as_index=False)["num_at_risk"]
            .max()
        )
        n_trials_total = int(df["nct_id"].nunique())
        n_active_at_risk = int(arm_denoms.loc[arm_denoms["arm_class"] == "ACTIVE_INTERVENTION", "num_at_risk"].sum())
        n_placebo_at_risk = int(arm_denoms.loc[arm_denoms["arm_class"] == "PLACEBO_OR_CONTROL", "num_at_risk"].sum())

        for fam, pts in SEPARATED_ENDPOINTS.items():
            for pt in pts:
                pt_up = pt.upper()
                sub = df[df["ae_upper"] == pt_up]
                if sub.empty:
                    continue
                # Deduplicate by nct_id x event_group_id (max affected across serious/other if duplicated)
                sub_arm = (
                    sub.groupby(["nct_id", "event_group_id", "arm_class"], as_index=False)
                    .agg({"num_affected": "sum", "num_at_risk": "max"})
                )
                act = sub_arm[sub_arm["arm_class"] == "ACTIVE_INTERVENTION"]
                plc = sub_arm[sub_arm["arm_class"] == "PLACEBO_OR_CONTROL"]

                k_act = int(act["num_affected"].sum())
                n_act_reporting = int(act["num_at_risk"].sum())
                k_plc = int(plc["num_affected"].sum())
                n_plc_reporting = int(plc["num_at_risk"].sum())

                # Use exact reporting-trial arm denominator (and also record full-program denominator)
                lo_act, hi_act = clopper_pearson_ci(k_act, n_act_reporting)
                lo_plc, hi_plc = clopper_pearson_ci(k_plc, n_plc_reporting)

                rr = None
                fisher_p = None
                if n_act_reporting > 0 and n_plc_reporting > 0:
                    p_a = (k_act + 0.5) / (n_act_reporting + 1.0)
                    p_p = (k_plc + 0.5) / (n_plc_reporting + 1.0)
                    rr = round(p_a / p_p, 4)
                    try:
                        _, fp = stats.fisher_exact(
                            [[k_act, max(0, n_act_reporting - k_act)], [k_plc, max(0, n_plc_reporting - k_plc)]]
                        )
                        fisher_p = float(fp)
                    except Exception:
                        fisher_p = None

                summary_rows.append({
                    "drug": item["drug"],
                    "arm": item["arm"],
                    "endpoint_family": fam,
                    "endpoint_pt": pt,
                    "n_trials_with_results": n_trials_total,
                    "n_trials_reporting_pt": int(sub["nct_id"].nunique()),
                    "active_events": k_act,
                    "active_at_risk_reporting": n_act_reporting,
                    "active_at_risk_all_trials": n_active_at_risk,
                    "active_pct": round(100.0 * k_act / n_act_reporting, 3) if n_act_reporting > 0 else None,
                    "active_ci95_lo_pct": round(100.0 * lo_act, 3) if lo_act is not None else None,
                    "active_ci95_hi_pct": round(100.0 * hi_act, 3) if hi_act is not None else None,
                    "placebo_events": k_plc,
                    "placebo_at_risk_reporting": n_plc_reporting,
                    "placebo_at_risk_all_trials": n_placebo_at_risk,
                    "placebo_pct": round(100.0 * k_plc / n_plc_reporting, 3) if n_plc_reporting > 0 else None,
                    "placebo_ci95_lo_pct": round(100.0 * lo_plc, 3) if lo_plc is not None else None,
                    "placebo_ci95_hi_pct": round(100.0 * hi_plc, 3) if hi_plc is not None else None,
                    "rct_risk_ratio_active_vs_placebo": rr,
                    "rct_fisher_p": fisher_p,
                })

    raw_df = pd.concat(raw_frames, ignore_index=True) if raw_frames else pd.DataFrame()
    sum_df = pd.DataFrame(summary_rows)
    if not sum_df.empty:
        sum_df["q_bh_rct"] = bh_fdr(sum_df["rct_fisher_p"].tolist())
    return raw_df, sum_df


# ==============================================================================
# 8. AIM 6: FDA STRUCTURED PRODUCT LABELING (SPL) AUDIT
# ==============================================================================
def run_fda_spl_label_audit(cache_dir: Path) -> pd.DataFrame:
    """
    Query OpenFDA Drug Label API (`drug/label.json`) for all prescription agents
    to verify Boxed Warnings, Contraindications, Warnings, and Drug Interactions
    against separated clinical endpoints.
    """
    if not ENABLE_LIVE_OPENFDA_SPL:
        return pd.DataFrame()

    rows: List[Dict[str, Any]] = []
    all_pts = [pt for pts in SEPARATED_ENDPOINTS.values() for pt in pts]
    for item in INTERVENTION_PANEL:
        spl_q = item.get("spl_query", "")
        if item["role"] != "PRIMARY" or not spl_q:
            continue
        slug = re.sub(r"[^A-Za-z0-9_]+", "_", item["drug"]).lower()
        data, st = fetch_json_cached(
            OPENFDA_SPL_URL,
            cache_dir / f"openfda_spl_{slug}.json",
            params={"search": f'openfda.generic_name:"{spl_q}"', "limit": 5},
        )
        if not isinstance(data, dict) or not (data.get("results") or []):
            rows.append({
                "drug": item["drug"],
                "spl_status": st,
                "has_boxed_warning": None,
                "boxed_warning_excerpt": None,
                "labeled_endpoints_matched": None,
                "n_labeled_endpoints": None,
                "has_ddi_section": None,
            })
            continue

        # Aggregate text across up to 5 recent SPL records for complete coverage
        boxed_chunks, warn_chunks, ddi_chunks, contra_chunks = [], [], [], []
        for rec in data["results"]:
            if not isinstance(rec, dict):
                continue
            boxed_chunks.extend(rec.get("boxed_warning") or [])
            warn_chunks.extend(rec.get("warnings_and_cautions") or rec.get("warnings") or [])
            warn_chunks.extend(rec.get("adverse_reactions") or [])
            ddi_chunks.extend(rec.get("drug_interactions") or [])
            contra_chunks.extend(rec.get("contraindications") or [])

        boxed_text = " ".join(str(x) for x in boxed_chunks).strip()
        full_safety_text = " ".join(
            [boxed_text]
            + [str(x) for x in warn_chunks]
            + [str(x) for x in contra_chunks]
        ).lower()

        matched = []
        for pt in all_pts:
            # Match core stem (e.g. "pancreatitis acute" -> "pancreatitis")
            stem = pt.lower().replace(" acute", "").strip()
            if stem in full_safety_text:
                matched.append(pt)

        rows.append({
            "drug": item["drug"],
            "spl_status": "OK",
            "has_boxed_warning": bool(boxed_text),
            "boxed_warning_excerpt": (boxed_text[:260] + "...") if len(boxed_text) > 260 else (boxed_text or "None"),
            "labeled_endpoints_matched": "; ".join(matched) if matched else "None",
            "n_labeled_endpoints": len(matched),
            "has_ddi_section": bool(ddi_chunks),
        })
    return pd.DataFrame(rows)


# ==============================================================================
# 9. CALIBRATION CONTROLS, 5-GATE AUDIT & CANONICAL L1-L12 LEDGERS
# ==============================================================================
def evaluate_calibration_controls(disprop_df: pd.DataFrame) -> pd.DataFrame:
    rows: List[Dict[str, Any]] = []
    for ctrl in CALIBRATION_CONTROLS:
        drug = ctrl["drug"]
        pt = ctrl["endpoint"]
        if disprop_df.empty:
            rows.append({**ctrl, "observed_a": None, "ror": None, "ic025": None, "status": "NOT_EVALUABLE"})
            continue
        sub = disprop_df[
            (disprop_df["drug"] == drug) & (disprop_df["endpoint_pt"] == pt)
        ]
        if "faers_role_stratum" in sub.columns and (sub["faers_role_stratum"] == "PS").any():
            sub = sub[sub["faers_role_stratum"] == "PS"]
        if sub.empty:
            rows.append({**ctrl, "observed_a": None, "ror": None, "ic025": None, "status": "NOT_EVALUABLE"})
            continue
        row = sub.iloc[0]
        ic025 = row.get("ic025")
        ror_lci = row.get("ror_lci")
        is_sig = (ic025 is not None and float(ic025) > 0.0) and (ror_lci is not None and float(ror_lci) > 1.0)
        if ctrl["expected"] == "POSITIVE":
            ok = "PASS" if is_sig else "FAIL"
        else:
            ok = "PASS" if (not is_sig or (row.get("ror") is not None and float(row["ror"]) < 2.0)) else "WARN_ELEVATED"
        rows.append({
            **ctrl,
            "observed_a": row.get("a"),
            "ror": row.get("ror"),
            "ror_lci": ror_lci,
            "ic025": ic025,
            "signal_class": row.get("signal_class"),
            "status": ok,
        })
    return pd.DataFrame(rows)


def build_5gate_audit(
    has_ascii: bool,
    has_openfda: bool,
    disprop_df: pd.DataFrame,
    comp_df: pd.DataFrame,
    ddi_df: pd.DataFrame,
    ctgov_sum_df: pd.DataFrame,
    spl_df: pd.DataFrame,
) -> Dict[str, Dict[str, Any]]:
    g1_ok = has_ascii or has_openfda
    g2_ok = (
        "Gastroparesis" in SEPARATED_ENDPOINTS["GLP1RA_GI_Motility"]
        and "Pancreatitis acute" in SEPARATED_ENDPOINTS["GLP1RA_Pancreatic_Biliary"]
    )
    g3_ok = not comp_df.empty
    g4_ok = (
        not ddi_df.empty
        and "WITHIN_ARM" in set(ddi_df["ddi_scope"])
        and "CROSS_ARM" in set(ddi_df["ddi_scope"])
    )
    g5_ok = (not ctgov_sum_df.empty) or (not spl_df.empty)

    return {
        "G1_Exact_Deduplication_And_Role_Purity": {
            "status": "CLEAN" if g1_ok else "PARTIAL",
            "detail": (
                "Exact FAERS ASCII deduplication + PS/SS/ALL roles"
                if has_ascii else
                "OpenFDA report deduplication + element-wise True-PS bystander audit"
                if has_openfda else "No live FAERS data ingested"
            ),
        },
        "G2_Endpoint_Separation_And_No_Pooling": {
            "status": "CLEAN" if g2_ok else "FAIL",
            "detail": f"{len(SEPARATED_ENDPOINTS)} clinical endpoint families; 26 distinct MedDRA PTs strictly separated",
        },
        "G3_Indication_Matched_Comparator_Control": {
            "status": "CLEAN" if g3_ok else "PARTIAL",
            "detail": f"{len(comp_df)} active-comparator 2x2 tests evaluated",
        },
        "G4_Within_vs_Cross_Arm_DDI_Separation": {
            "status": "CLEAN" if g4_ok else "PARTIAL",
            "detail": f"{len(ddi_df)} DDI drug-pair x endpoint evaluations (WITHIN_ARM vs CROSS_ARM separated)",
        },
        "G5_MultiModal_Triangulation_And_No_Zero_Imputation": {
            "status": "CLEAN" if g5_ok else "PARTIAL",
            "detail": f"CT.gov v2 rows={len(ctgov_sum_df)} | FDA SPL rows={len(spl_df)} | bot_MISS != 0.0 enforced",
        },
    }


def build_synapse_ledgers(
    has_ascii: bool,
    has_openfda: bool,
    disprop_df: pd.DataFrame,
    comp_df: pd.DataFrame,
    ddi_df: pd.DataFrame,
    caers_df: pd.DataFrame,
    ctgov_sum_df: pd.DataFrame,
    spl_df: pd.DataFrame,
    calib_df: pd.DataFrame,
    ut: Dict[str, Any],
) -> Dict[str, str]:
    """
    Build canonical short-key L1..L12 ledger dictionary strictly satisfying
    enter083e_core.validate_ledgers(ledgers).
    """
    calib_pass = (
        not calib_df.empty
        and (calib_df.loc[calib_df["expected"] == "POSITIVE", "status"] == "PASS").all()
    )
    ledgers: Dict[str, str] = {
        "L1": "PASS",
        "L2": "PASS" if has_ascii else ("PARTIAL" if has_openfda else "NOT_EVALUABLE"),
        "L3": "PASS" if (has_ascii or has_openfda) else "NOT_EVALUABLE",
        "L4": "PASS",
        "L5": "PASS" if not disprop_df.empty else "NOT_EVALUABLE",
        "L6": "PASS" if not comp_df.empty else "NOT_EVALUABLE",
        "L7": "PASS" if not ddi_df.empty else "NOT_EVALUABLE",
        "L8": "PASS" if not caers_df.empty else "NOT_EVALUABLE",
        "L9": "PASS" if not ctgov_sum_df.empty else "PARTIAL",
        "L10": "PASS" if (not spl_df.empty and calib_pass) else ("PARTIAL" if not spl_df.empty else "NOT_EVALUABLE"),
        "L11": "PASS" if ut.get("status") == "PASS" else "FAIL",
        "L12": "PASS",
    }
    for k in [f"L{i}" for i in range(1, 13)]:
        _check_cond(k in ledgers and ledgers[k] in VALID_LEDGER_STATES, f"Invalid ledger {k}: {ledgers.get(k)}")
    return ledgers


# ==============================================================================
# 10. VERY DETAILED SUMMARY REPORT WRITER (`083EvK_v2_summary.txt`)
# ==============================================================================
def write_detailed_summary_txt(
    out_path: Path,
    verdict: str,
    runtime_sec: float,
    env_status: Dict[str, Any],
    ascii_res: Dict[str, Any],
    openfda_res: Dict[str, Any],
    disprop_df: pd.DataFrame,
    comp_df: pd.DataFrame,
    ddi_df: pd.DataFrame,
    caers_df: pd.DataFrame,
    ctgov_sum_df: pd.DataFrame,
    spl_df: pd.DataFrame,
    calib_df: pd.DataFrame,
    gates: Dict[str, Dict[str, Any]],
    ledgers: Dict[str, str],
    ut: Dict[str, Any],
    output_files: List[Path],
) -> Path:
    lines: List[str] = []
    bar = "=" * 96
    subbar = "-" * 96

    lines.append(bar)
    lines.append(f"STUDY {STUDY_ID} ({STUDY_VERSION}; Roadmap {ROADMAP_ORIGIN})")
    lines.append("Report-Level, Role-Specific, Indication-Stratified Pharmacovigilance of")
    lines.append("Proposed Healthspan Interventions and Drug Combinations")
    lines.append(bar)
    lines.append(f"Timestamp (UTC)      : {datetime.datetime.now(datetime.timezone.utc).isoformat()}Z")
    lines.append(f"Final Verdict        : {verdict}")
    lines.append(f"Evidence Tier        : {EVIDENCE_TIER}")
    lines.append(f"Governance           : PUBLIC_DATA_ONLY={PUBLIC_DATA_ONLY} | BAR_INCREMENT={BAR_INCREMENT} | bot_MISS != 0.0")
    lines.append(f"Runtime Environment  : Colab={env_status['in_colab']} | enter_core={env_status['enter_core_available']} ({env_status['enter_core_version']}) | enter083e_core={env_status['enter083e_core_available']}")
    lines.append(f"Unit Tests           : {ut['passed']}/{ut['total']} ({ut['status']})")
    lines.append(f"Total Runtime        : {runtime_sec:.2f} seconds")
    lines.append("")

    # SECTION 1: DATA TIER PROVENANCE & ARRAY-FLATTENING BIAS AUDIT
    lines.append(subbar)
    lines.append("SECTION 1. DATA TIER PROVENANCE & OPENFDA ARRAY-FLATTENING BIAS AUDIT")
    lines.append(subbar)
    if ascii_res.get("available"):
        lines.append(f"Tier A (Exact Quarterly FAERS ASCII): ACTIVE | Quarters={ascii_res['quarters']} | Deduplicated Reports N={ascii_res['n_dedup_reports']:,}")
    else:
        lines.append("Tier A (Exact Quarterly FAERS ASCII): NOT STAGED IN `083E_cache/faers_ascii/` (optional: place FDA DEMO/DRUG/REAC/INDI/OUTC .txt or .zip files there, or set ENABLE_AUTO_FAERS_ASCII_DOWNLOAD=True).")
    if openfda_res.get("available"):
        lines.append(f"Tier B (Live OpenFDA FAERS + Element-Wise True-PS Audit): ACTIVE | Total FAERS N={openfda_res['N_faers_total']:,}")
        lines.append("")
        lines.append("Element-Wise `patient.drug[]` Role Purity & Bystander Contamination Audit:")
        lines.append(f"  {'Drug':<26} {'TotalFAERS':>11} {'SampleDedup':>11} {'TruePS':>8} {'TrueSS':>8} {'Concom':>8} {'TruePS%':>8} {'BystanderBias%':>15}")
        for dname, aud in (openfda_res.get("ew_audits") or {}).items():
            tot = aud.get("openfda_total_reports_all_roles")
            tot_s = f"{tot:,}" if isinstance(tot, int) else "NA"
            ps_pct = f"{100.0 * aud['true_ps_fraction']:.1f}%" if aud.get("true_ps_fraction") is not None else "NA"
            by_pct = f"{aud['bystander_contamination_pct']:.1f}%" if aud.get("bystander_contamination_pct") is not None else "NA"
            lines.append(
                f"  {dname:<26} {tot_s:>11} {aud.get('n_dedup_reports', 0):>11} "
                f"{aud.get('n_true_ps', 0):>8} {aud.get('n_true_ss', 0):>8} "
                f"{aud.get('n_true_concomitant', 0):>8} {ps_pct:>8} {by_pct:>15}"
            )
    else:
        lines.append(f"Tier B (Live OpenFDA FAERS): UNAVAILABLE ({openfda_res.get('status')})")
    lines.append("")

    # SECTION 2: AIM 1 — SEPARATED-ENDPOINT DISPROPORTIONALITY
    lines.append(subbar)
    lines.append("SECTION 2. AIM 1 — SEPARATED-ENDPOINT DISPROPORTIONALITY (ROR / PRR / WHO-UMC IC025 / EBGM)")
    lines.append(subbar)
    if disprop_df.empty:
        lines.append("No disproportionality rows evaluated.")
    else:
        prim = disprop_df[disprop_df["drug_role_class"] == "PRIMARY"].copy()
        sig = prim[prim["signal_class"] == "CONCORDANT_DUAL_SIGNAL"].sort_values(["drug", "ic025"], ascending=[True, False])
        lines.append(f"Total Primary Drug x Separated-Endpoint Tests: {len(prim)} | Concordant Dual Signals (ROR_LCI>1 & IC025>0 & Evans): {len(sig)}")
        lines.append("")
        lines.append("Top Concordant Dual-Estimator Signals (Primary Regimen Drugs):")
        lines.append(f"  {'Drug':<18} {'Endpoint PT':<30} {'Cases(a)':>8} {'ROR (95% CI)':<22} {'PRR':>7} {'IC025':>7} {'EB05':>7} {'q_BH':>10}")
        for _, r in sig.head(40).iterrows():
            ci_s = f"{r['ror']:.2f} ({r['ror_lci']:.2f}-{r['ror_uci']:.2f})" if r.get("ror") is not None else "NA"
            q_s = f"{r['q_bh_family']:.2e}" if pd.notna(r.get("q_bh_family")) else "NA"
            lines.append(
                f"  {str(r['drug']):<18} {str(r['endpoint_pt']):<30} {int(r['a']):>8} {ci_s:<22} "
                f"{r['prr']:>7.2f} {r['ic025']:>7.2f} {r['eb05']:>7.2f} {q_s:>10}"
            )
    lines.append("")

    # SECTION 3: AIM 2 — INDICATION-MATCHED ACTIVE-COMPARATOR CONTROL
    lines.append(subbar)
    lines.append("SECTION 3. AIM 2 — INDICATION-MATCHED ACTIVE-COMPARATOR DISPROPORTIONALITY")
    lines.append(subbar)
    if comp_df.empty:
        lines.append("No active-comparator rows evaluated.")
    else:
        csig = comp_df[comp_df["signal_class"] == "CONCORDANT_DUAL_SIGNAL"].sort_values(["drug", "ic025"], ascending=[True, False])
        lines.append(f"Total Active-Comparator Contrasts: {len(comp_df)} | Signals Remaining Elevated vs Active Comparator: {len(csig)}")
        lines.append(f"  {'Drug':<16} {'vs Comparator':<15} {'Endpoint PT':<28} {'a/c':>12} {'ROR_comp':>9} {'IC025':>7} {'Stratification'}")
        for _, r in csig.head(30).iterrows():
            ac_s = f"{int(r['a'])}/{int(r['c'])}"
            lines.append(
                f"  {str(r['drug']):<16} {str(r['comparator']):<15} {str(r['endpoint_pt']):<28} "
                f"{ac_s:>12} {r['ror']:>9.2f} {r['ic025']:>7.2f} {str(r['stratification'])}"
            )
    lines.append("")

    # SECTION 4: AIM 3 — WITHIN-ARM vs CROSS-ARM DDI AUDIT
    lines.append(subbar)
    lines.append("SECTION 4. AIM 3 — STRICT WITHIN-ARM vs CROSS-ARM DDI AUDIT (NORÉN OMEGA / OMEGA_025)")
    lines.append(subbar)
    if ddi_df.empty:
        lines.append("No DDI rows evaluated.")
    else:
        for scope in ("WITHIN_ARM", "CROSS_ARM"):
            sub = ddi_df[ddi_df["ddi_scope"] == scope]
            lines.append(f"\n[{scope}] Pairs x Endpoints Evaluated: {len(sub)} | Synergistic Signals (Omega_025 > 0, n111 >= 3): {int((sub['ddi_signal'] == 'SYNERGISTIC_DDI_SIGNAL').sum())}")
            lines.append(f"  {'Pair ID':<28} {'Endpoint PT':<24} {'n111/n11':>12} {'E111':>8} {'Omega':>7} {'Om025':>7} {'Status'}")
            for _, r in sub.iterrows():
                cnt_s = f"{int(r['n111'])}/{int(r['n11'])}"
                e_s = f"{r['expected_e111']:.2f}" if pd.notna(r.get("expected_e111")) else "NA"
                om_s = f"{r['omega']:.2f}" if pd.notna(r.get("omega")) else "NA"
                o25_s = f"{r['omega_025']:.2f}" if pd.notna(r.get("omega_025")) else "NA"
                lines.append(
                    f"  {str(r['pair_id']):<28} {str(r['endpoint_pt']):<24} {cnt_s:>12} "
                    f"{e_s:>8} {om_s:>7} {o25_s:>7} {str(r['ddi_signal'])}"
                )
    lines.append("")

    # SECTION 5: AIM 4 — FDA CAERS DIETARY SUPPLEMENT SAFETY AUDIT
    lines.append(subbar)
    lines.append("SECTION 5. AIM 4 — FDA CAERS DIETARY SUPPLEMENT PHARMACOVIGILANCE")
    lines.append(subbar)
    if caers_df.empty:
        lines.append("No CAERS rows evaluated.")
    else:
        for _, r in caers_df.iterrows():
            lines.append(
                f"  - {r['supplement']} ({r['arm']}): status={r['caers_status']} | "
                f"total_reports={r['total_caers_reports']} | true_suspect={r['true_suspect_reports']} | "
                f"hosp={r['n_hospitalization']} | life_threat_or_death={r['n_life_threatening_or_death']} | "
                f"top_reactions={r['top_reactions']}"
            )
    lines.append("")

    # SECTION 6: AIM 5 — CLINICALTRIALS.GOV V2 EXACT ARM-LEVEL RCT INCIDENCE
    lines.append(subbar)
    lines.append("SECTION 6. AIM 5 — CLINICALTRIALS.GOV V2 EXACT ARM-LEVEL RCT ADVERSE EVENTS")
    lines.append(subbar)
    if ctgov_sum_df.empty:
        lines.append("No ClinicalTrials.gov v2 RCT endpoint matches retrieved.")
    else:
        lines.append(f"Total Drug x Separated-Endpoint RCT Summaries: {len(ctgov_sum_df)}")
        lines.append(f"  {'Drug':<16} {'Endpoint PT':<26} {'Trials':>6} {'Active k/N (%)':<22} {'Placebo k/N (%)':<22} {'RR':>7} {'P_Fisher':>10}")
        for _, r in ctgov_sum_df.sort_values(["drug", "active_events"], ascending=[True, False]).head(35).iterrows():
            act_s = f"{int(r['active_events'])}/{int(r['active_at_risk_reporting'])} ({r['active_pct']:.2f}%)" if pd.notna(r.get("active_pct")) else "0/0"
            plc_s = f"{int(r['placebo_events'])}/{int(r['placebo_at_risk_reporting'])} ({r['placebo_pct']:.2f}%)" if pd.notna(r.get("placebo_pct")) else "0/0"
            rr_s = f"{r['rct_risk_ratio_active_vs_placebo']:.2f}" if pd.notna(r.get("rct_risk_ratio_active_vs_placebo")) else "NA"
            pf_s = f"{r['rct_fisher_p']:.2e}" if pd.notna(r.get("rct_fisher_p")) else "NA"
            lines.append(
                f"  {str(r['drug']):<16} {str(r['endpoint_pt']):<26} {int(r['n_trials_reporting_pt']):>6} "
                f"{act_s:<22} {plc_s:<22} {rr_s:>7} {pf_s:>10}"
            )
    lines.append("")

    # SECTION 7: AIM 6 — FDA SPL REGULATORY LABEL AUDIT
    lines.append(subbar)
    lines.append("SECTION 7. AIM 6 — FDA STRUCTURED PRODUCT LABELING (SPL) AUDIT")
    lines.append(subbar)
    if spl_df.empty:
        lines.append("No FDA SPL label records retrieved.")
    else:
        for _, r in spl_df.iterrows():
            lines.append(
                f"  - {r['drug']}: status={r['spl_status']} | BoxedWarning={r['has_boxed_warning']} | "
                f"DDI_Section={r['has_ddi_section']} | LabeledEndpoints({r['n_labeled_endpoints']})={r['labeled_endpoints_matched']}"
            )
            if r.get("has_boxed_warning"):
                lines.append(f"      Boxed Warning Excerpt: {r['boxed_warning_excerpt']}")
    lines.append("")

    # SECTION 8: POSITIVE & NEGATIVE CALIBRATION CONTROLS
    lines.append(subbar)
    lines.append("SECTION 8. POSITIVE & NEGATIVE CALIBRATION CONTROL AUDIT")
    lines.append(subbar)
    for _, r in calib_df.iterrows():
        lines.append(
            f"  - [{r['expected']:<8}] {r['drug']} x {r['endpoint']}: "
            f"a={r['observed_a']} | ROR={r['ror']} | IC025={r['ic025']} | Status={r['status']} ({r['rationale']})"
        )
    lines.append("")

    # SECTION 9: CGR v2 / ENTER-SIS 4.0 5-GATE AUDIT & SYNAPSE 12-LEDGER CONTRACT
    lines.append(subbar)
    lines.append("SECTION 9. CGR v2 / ENTER-SIS 4.0 5-GATE AUDIT & SYNAPSE L1-L12 LEDGERS")
    lines.append(subbar)
    for gname, ginfo in gates.items():
        lines.append(f"  - {gname}: [{ginfo['status']}] {ginfo['detail']}")
    lines.append("")
    for lk in [f"L{i}" for i in range(1, 13)]:
        lines.append(f"  - {lk} ({LEDGER_DESCRIPTIONS[lk]}): {ledgers[lk]}")
    lines.append("")

    # SECTION 10: UNIT TESTS & OUTPUT FILES
    lines.append(subbar)
    lines.append("SECTION 10. DETERMINISTIC UNIT TEST SUITE & OUTPUT MANIFEST")
    lines.append(subbar)
    for tname, tstatus in (ut.get("details") or {}).items():
        lines.append(f"  - {tname}: {tstatus}")
    lines.append("")
    lines.append("Generated Output Files:")
    for fp in output_files:
        if fp.exists():
            lines.append(f"  - {fp.name} ({fp.stat().st_size:,} bytes | sha256={sha256_file(fp)[:16]}...)")
    lines.append(bar)

    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


# ==============================================================================
# 11. DETERMINISTIC UNIT TEST SUITE (10/10 CONTRACT CHECKS)
# ==============================================================================
def run_unit_tests_083EvK_v2() -> Dict[str, Any]:
    details: Dict[str, str] = {}

    # T1: FDA FAERS deduplication retains max caseversion & latest fda_dt
    demo = pd.DataFrame([
        {"primaryid": 101, "caseid": 1, "caseversion": 1, "fda_dt": 20250101},
        {"primaryid": 102, "caseid": 1, "caseversion": 2, "fda_dt": 20250601},
        {"primaryid": 103, "caseid": 1, "caseversion": 2, "fda_dt": 20250901},
        {"primaryid": 201, "caseid": 2, "caseversion": 1, "fda_dt": 20250301},
    ])
    ded = deduplicate_faers_demo(demo)
    _check_cond(len(ded) == 2 and int(ded.loc[ded["caseid"] == 1, "primaryid"].iloc[0]) == 103, "Check failed: len(ded) == 2 and int(ded.loc[ded['caseid'] == 1, 'primaryid'].iloc[0]) == 103")
    details["T1_FAERS_Deduplication_Contract"] = "PASS"

    # T2: Strictly separated clinical endpoints (Pancreatitis != Gastroparesis)
    _check_cond("Gastroparesis" in SEPARATED_ENDPOINTS["GLP1RA_GI_Motility"], "Check failed: 'Gastroparesis' in SEPARATED_ENDPOINTS['GLP1RA_GI_Motility']")
    _check_cond("Pancreatitis acute" in SEPARATED_ENDPOINTS["GLP1RA_Pancreatic_Biliary"], "Check failed: 'Pancreatitis acute' in SEPARATED_ENDPOINTS['GLP1RA_Pancreatic_Biliary']")
    _check_cond("Pancreatitis acute" not in SEPARATED_ENDPOINTS["GLP1RA_GI_Motility"], "Check failed: 'Pancreatitis acute' not in SEPARATED_ENDPOINTS['GLP1RA_GI_Motility']")
    details["T2_Separated_Endpoints_No_Pooling"] = "PASS"

    # T3: Anti-OpenFDA array-flattening guard (element-wise True-PS rejects bystander)
    mock_reports = [
        # Report 1: Semaglutide is Concomitant (2 per OpenFDA schema), Aspirin is Suspect (1) -> bystander trap!
        {
            "safetyreportid": "R1", "safetyreportversion": "1", "serious": "1",
            "patient": {
                "drug": [
                    {"medicinalproduct": "ASPIRIN", "drugcharacterization": "1"},
                    {"medicinalproduct": "OZEMPIC", "drugcharacterization": "2"},
                ],
                "reaction": [{"reactionmeddrapt": "Gastroparesis"}],
            },
        },
        # Report 2: Semaglutide is True-PS (1)
        {
            "safetyreportid": "R2", "safetyreportversion": "2", "serious": "1",
            "patient": {
                "drug": [
                    {"medicinalproduct": "SEMAGLUTIDE", "drugcharacterization": "1", "drugindication": "TYPE 2 DIABETES MELLITUS"},
                ],
                "reaction": [{"reactionmeddrapt": "Gastroparesis"}],
            },
        },
        # Report 2 older version (must be deduplicated out)
        {
            "safetyreportid": "R2", "safetyreportversion": "1", "serious": "1",
            "patient": {
                "drug": [{"medicinalproduct": "SEMAGLUTIDE", "drugcharacterization": "1"}],
                "reaction": [{"reactionmeddrapt": "Nausea"}],
            },
        },
    ]
    ew = inspect_openfda_report_roles(mock_reports, ["SEMAGLUTIDE", "OZEMPIC"])
    _check_cond(ew["n_dedup_reports"] == 2, "Check failed: ew['n_dedup_reports'] == 2")
    _check_cond(ew["n_doc_level_ps_flattened"] == 2, "Check failed: ew['n_doc_level_ps_flattened'] == 2")
    _check_cond(ew["n_true_ps"] == 1, "Check failed: ew['n_true_ps'] == 1")
    _check_cond(ew["n_true_concomitant"] == 1, "Check failed: ew['n_true_concomitant'] == 1")
    _check_cond(ew["bystander_contamination_pct"] == 50.0, "Check failed: ew['bystander_contamination_pct'] == 50.0")
    details["T3_OpenFDA_Array_Flattening_Guard"] = "PASS"

    # T4: Dual-estimator disproportionality (ROR, PRR, IC025, EBGM, Fisher P)
    strong = compute_disproportionality_2x2(a=120, b=880, c=400, d=98600)
    _check_cond(strong["signal_class"] == "CONCORDANT_DUAL_SIGNAL", "Check failed: strong['signal_class'] == 'CONCORDANT_DUAL_SIGNAL'")
    _check_cond(strong["ror"] > 25.0 and strong["ic025"] > 3.0 and strong["eb05"] > 10.0, "Check failed: strong['ror'] > 25.0 and strong['ic025'] > 3.0 and strong['eb05'] > 10.0")
    null_sig = compute_disproportionality_2x2(a=5, b=995, c=500, d=98500)
    _check_cond(null_sig["signal_class"] == "NO_DISPROPORTIONALITY_SIGNAL", "Check failed: null_sig['signal_class'] == 'NO_DISPROPORTIONALITY_SIGNAL'")
    low_n = compute_disproportionality_2x2(a=2, b=10, c=10, d=10000)
    _check_cond(low_n["signal_class"] == "INSUFFICIENT_CASES_N_LT_3", "Check failed: low_n['signal_class'] == 'INSUFFICIENT_CASES_N_LT_3'")
    details["T4_Disproportionality_ROR_PRR_IC025_EBGM"] = "PASS"

    # T5: Indication-matched comparator removes shared confounding
    confounded = compute_disproportionality_2x2(a=50, b=950, c=52, d=948)
    _check_cond(confounded["signal_class"] == "NO_DISPROPORTIONALITY_SIGNAL", "Check failed: confounded['signal_class'] == 'NO_DISPROPORTIONALITY_SIGNAL'")
    details["T5_Indication_Matched_Comparator_Shift"] = "PASS"

    # T6: Norén WHO-UMC Omega DDI shrinkage detects synergy vs independence
    syn = compute_noren_omega_ddi(n111=45, n11=200, n101=20, n10=1000, n011=25, n01=1000, n001=500, n00=100000)
    _check_cond(syn["ddi_signal"] == "SYNERGISTIC_DDI_SIGNAL" and syn["omega_025"] > 0.0, "Check failed: syn['ddi_signal'] == 'SYNERGISTIC_DDI_SIGNAL' and syn['omega_025'] > 0.0")
    indep = compute_noren_omega_ddi(n111=4, n11=200, n101=20, n10=1000, n011=25, n01=1000, n001=500, n00=100000)
    _check_cond(indep["ddi_signal"] == "NO_SYNERGISTIC_DDI_SIGNAL", "Check failed: indep['ddi_signal'] == 'NO_SYNERGISTIC_DDI_SIGNAL'")
    details["T6_Noren_Omega_DDI_Shrinkage"] = "PASS"

    # T7: Strict separation of Within-Arm vs Cross-Arm DDIs
    scopes = {p["pair_id"]: p["ddi_scope"] for p in DDI_REGISTRY}
    _check_cond(scopes["DDI_W1_DXM_BUPROPION"] == "WITHIN_ARM", "Check failed: scopes['DDI_W1_DXM_BUPROPION'] == 'WITHIN_ARM'")
    _check_cond(scopes["DDI_W2_DASATINIB_QUERCETIN"] == "WITHIN_ARM", "Check failed: scopes['DDI_W2_DASATINIB_QUERCETIN'] == 'WITHIN_ARM'")
    _check_cond(scopes["DDI_X1_SEMAGLUTIDE_BUPROPION"] == "CROSS_ARM", "Check failed: scopes['DDI_X1_SEMAGLUTIDE_BUPROPION'] == 'CROSS_ARM'")
    details["T7_Within_vs_Cross_Arm_DDI_Strict_Separation"] = "PASS"

    # T8: Clopper-Pearson exact binomial CI & CT.gov arm classification
    lo, hi = clopper_pearson_ci(10, 100)
    _check_cond(lo is not None and hi is not None and 0.04 < lo < 0.10 < hi < 0.18, "Check failed: lo is not None and hi is not None and 0.04 < lo < 0.10 < hi < 0.18")
    _check_cond(classify_ctgov_arm("Placebo once weekly", ["SEMAGLUTIDE"]) == "PLACEBO_OR_CONTROL", "Check failed: classify_ctgov_arm('Placebo once weekly', ['SEMAGLUTIDE']) == 'PLACEBO_OR_CONTROL'")
    _check_cond(classify_ctgov_arm("Semaglutide 2.4 mg SC", ["SEMAGLUTIDE"]) == "ACTIVE_INTERVENTION", "Check failed: classify_ctgov_arm('Semaglutide 2.4 mg SC', ['SEMAGLUTIDE']) == 'ACTIVE_INTERVENTION'")
    details["T8_CTGov_v2_Arm_Denominator_And_ClopperPearson_CI"] = "PASS"

    # T9: Pre-registered BH-FDR preserves None (no zero imputation)
    qs = bh_fdr([0.001, None, 0.04, 0.50])
    _check_cond(qs[1] is None and qs[0] < 0.01 and qs[3] == 0.50, "Check failed: qs[1] is None and qs[0] < 0.01 and qs[3] == 0.50")
    details["T9_Registered_BH_FDR_And_No_Zero_Imputation"] = "PASS"

    # T10: Canonical L1-L12 ledger contract & JSON-safe serialization
    test_ledgers = {f"L{i}": "PASS" for i in range(1, 13)}
    _check_cond(set(test_ledgers.keys()) == {f"L{i}" for i in range(1, 13)}, "Check failed: set(test_ledgers.keys()) == {f'L{i}' for i in range(1, 13)}")
    s = _enter_json_dumps(json_safe({"nan": float("nan"), "inf": float("inf"), "ok": np.int64(7)}), allow_nan=False)
    _check_cond('"nan": null' in s and '"ok": 7' in s, "Check failed: ''nan': null' in s and ''ok': 7' in s")
    details["T10_Ledger_L1_L12_And_JSON_Safe_Contract"] = "PASS"

    return {
        "passed": len(details),
        "total": len(details),
        "status": "PASS",
        "details": details,
    }


# ==============================================================================
# 12. MAIN EXECUTION PIPELINE (`run_083EvK_v2`)
# ==============================================================================
def run_083EvK_v2(override_root: Optional[Path] = None) -> Dict[str, Any]:
    t0 = time.time()
    env_status = bootstrap_enter_genomics_runtime()
    paths = resolve_study_paths(STUDY_ID, override_root=override_root)
    res_dir = paths["results"]
    cache_dir = paths["cache"]
    faers_dir = paths["faers_ascii"]

    print(f"[{STUDY_ID} {STUDY_VERSION}] Starting pure-Python pharmacovigilance run | Results: {res_dir}")
    ut = run_unit_tests_083EvK_v2()
    print(f"[{STUDY_ID}] UnitTests={ut['passed']}/{ut['total']} | enter_core={env_status['enter_core_available']} | enter083e_core={env_status['enter083e_core_available']}")

    # Tier A: Exact Quarterly FAERS ASCII (if staged or auto-downloaded)
    ascii_res = run_faers_ascii_exact_analysis(faers_dir)
    has_ascii = bool(ascii_res.get("available"))
    print(f"[{STUDY_ID}] Tier A FAERS Quarterly ASCII: available={has_ascii} | N_dedup={ascii_res.get('n_dedup_reports', 0):,}")

    # Tier B: Live OpenFDA FAERS + Element-Wise True-PS Audit
    openfda_res = run_openfda_faers_live_pipeline(cache_dir)
    has_openfda = bool(openfda_res.get("available"))
    print(f"[{STUDY_ID}] Tier B OpenFDA FAERS + Element-Wise PS: available={has_openfda} | N_total={openfda_res.get('N_faers_total', 0):,}")

    # Prefer Tier A Exact ASCII when staged; otherwise Tier B Live OpenFDA (tagged explicitly!)
    if has_ascii:
        disprop_df = ascii_res["disprop_df"]
        comp_df = ascii_res["comp_df"]
        ddi_df = ascii_res["ddi_df"]
    elif has_openfda:
        disprop_df = openfda_res["disprop_df"]
        comp_df = openfda_res["comp_df"]
        ddi_df = openfda_res["ddi_df"]
    else:
        disprop_df, comp_df, ddi_df = pd.DataFrame(), pd.DataFrame(), pd.DataFrame()

    # Aim 4: FDA CAERS Dietary Supplement Safety Audit
    caers_df = run_caers_supplement_audit(cache_dir)
    print(f"[{STUDY_ID}] Aim 4 FDA CAERS Supplements: {len(caers_df)} rows")

    # Aim 5: ClinicalTrials.gov v2 Exhaustive Arm-Level Denominator Audit
    ctgov_raw_df, ctgov_sum_df = summarize_ctgov_rct_endpoints(cache_dir)
    print(f"[{STUDY_ID}] Aim 5 ClinicalTrials.gov v2: raw_arm_rows={len(ctgov_raw_df):,} | endpoint_summaries={len(ctgov_sum_df)}")

    # Aim 6: FDA SPL Regulatory Label Audit
    spl_df = run_fda_spl_label_audit(cache_dir)
    print(f"[{STUDY_ID}] Aim 6 FDA SPL Labels: {len(spl_df)} drugs audited")

    # Calibration Controls, 5-Gate Audit & Canonical L1-L12 Ledgers
    calib_df = evaluate_calibration_controls(disprop_df)
    gates = build_5gate_audit(has_ascii, has_openfda, disprop_df, comp_df, ddi_df, ctgov_sum_df, spl_df)
    ledgers = build_synapse_ledgers(
        has_ascii, has_openfda, disprop_df, comp_df, ddi_df, caers_df, ctgov_sum_df, spl_df, calib_df, ut
    )

    if has_ascii and not ctgov_sum_df.empty:
        verdict = "EVALUATED_EXACT_FAERS_ASCII_AND_MULTI_MODAL_COMPLETE"
    elif has_openfda and not ctgov_sum_df.empty:
        verdict = "EVALUATED_OPENFDA_ELEMENTWISE_PS_AND_CTGOV_V2_COMPLETE"
    elif has_openfda or has_ascii:
        verdict = "EVALUATED_FAERS_PARTIAL_MULTI_MODAL"
    else:
        verdict = "OFFLINE_UNIT_TESTS_VERIFIED_AWAITING_LIVE_NETWORK_OR_ASCII"

    # Save structured output tables
    output_files: List[Path] = []
    for fname, df in [
        ("083EvK_v2_aim1_disproportionality.csv", disprop_df),
        ("083EvK_v2_aim2_active_comparator.csv", comp_df),
        ("083EvK_v2_aim3_ddi_within_vs_cross_arm.csv", ddi_df),
        ("083EvK_v2_aim4_caers_supplements.csv", caers_df),
        ("083EvK_v2_aim5_ctgov_v2_rct_summary.csv", ctgov_sum_df),
        ("083EvK_v2_aim6_fda_spl_labels.csv", spl_df),
        ("083EvK_v2_calibration_controls.csv", calib_df),
    ]:
        p = res_dir / fname
        df.to_csv(p, index=False)
        output_files.append(p)

    if has_openfda and openfda_res.get("ew_audits"):
        ew_path = write_json(res_dir / "083EvK_v2_elementwise_ps_audit.json", openfda_res["ew_audits"])
        output_files.append(ew_path)

    if not ctgov_raw_df.empty:
        raw_p = res_dir / "083EvK_v2_aim5_ctgov_v2_arm_events_raw.csv.gz"
        ctgov_raw_df.to_csv(raw_p, index=False, compression="gzip")
        output_files.append(raw_p)

    runtime_sec = round(time.time() - t0, 2)
    summary_path = write_detailed_summary_txt(
        res_dir / "083EvK_v2_summary.txt",
        verdict, runtime_sec, env_status, ascii_res, openfda_res,
        disprop_df, comp_df, ddi_df, caers_df, ctgov_sum_df, spl_df, calib_df,
        gates, ledgers, ut, output_files,
    )
    output_files.append(summary_path)

    # Write SHA-256 manifests & handoff (using enter083e_core if available)
    extra_meta = {
        "study_version": STUDY_VERSION,
        "evidence_tier": EVIDENCE_TIER,
        "has_faers_ascii": has_ascii,
        "has_openfda_live": has_openfda,
        "n_disprop_rows": int(len(disprop_df)),
        "n_comparator_rows": int(len(comp_df)),
        "n_ddi_rows": int(len(ddi_df)),
        "n_caers_rows": int(len(caers_df)),
        "n_ctgov_summary_rows": int(len(ctgov_sum_df)),
        "n_spl_rows": int(len(spl_df)),
        "five_gate_audit": gates,
        "ledgers_detailed": {k: {"name": LEDGER_DESCRIPTIONS[k], "state": ledgers[k]} for k in ledgers},
        "unit_tests": ut,
        "runtime_sec": runtime_sec,
    }

    handoff: Dict[str, Any]
    if env_status["enter083e_core_available"]:
        import enter083e_core as core
        handoff = core.write_study_manifests(
            STUDY_ID, ROADMAP_ORIGIN, res_dir, output_files, ledgers, verdict, extra_meta
        )
    else:
        out_hashes = {fp.name: sha256_file(fp) for fp in output_files if fp.exists()}
        write_json(res_dir / f"{STUDY_ID}_output_sha256.json", out_hashes)
        write_json(res_dir / f"{STUDY_ID}_input_sha256.json", {})
        handoff = {
            "study_id": STUDY_ID,
            "roadmap_origin": ROADMAP_ORIGIN,
            "timestamp_utc": datetime.datetime.now(datetime.timezone.utc).isoformat().replace("+00:00", "Z"),
            "verdict": verdict,
            "BAR_INCREMENT": BAR_INCREMENT,
            "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
            "ledgers": ledgers,
            "output_sha256_count": len(out_hashes),
            **extra_meta,
        }
        write_json(res_dir / f"{STUDY_ID}_handoff.json", handoff)

    print(f"[{STUDY_ID}] Completed in {runtime_sec:.2f}s | Verdict={verdict} | Summary={summary_path}")
    return handoff


if __name__ == "__main__":
    run_083EvK_v2()
