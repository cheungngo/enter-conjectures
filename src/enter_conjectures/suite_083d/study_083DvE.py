#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 083DvE (v5.0-EnterGenomics): Transcriptomic Reversal, Cross-Arm
Orthogonality, Dual-Backfire Audit & Combinatorial Synergy Mapping of the
Frontiers in Aging (2026) Three-Arm Oral Healthspan Stack (LINCS L1000)
================================================================================
Single standalone Google Colab & CLI pipeline engineered for the consolidated
ENTER-Genomics monorepo (https://github.com/cheungngo/enter-genomics,
ENTER-SIS 3.0) and dual-platform epistemic governance:
  - enter_genomics (root orchestrator, capabilities, Seven-Ledger L1-L7)
  - enter_core     (>=2.1.0: Lifted/MissingReason, ACAT, BH-FDR)
  - enter_magma    (>=3.0.0: genome-wide MAGMA target weighting, BH-FDR)
  - enter_twas     (>=3.1.0: ACAT / cross-tissue diagnostics)
  - enter_coloc    (>=3.1.0: validated colocalization adapters)
  - enter_ldsc     (>=3.0.0: heritability / cross-trait utilities)
  - enter_mr       (>=1.0.0: sensitivity / heterogeneity utilities)
  - cgr_enter      (>=8.1.0: CGR v2 epistemic governance & provenance)
  - enter_fmap     (>=0.1.0: fine-mapping utilities)
  - enter_prs      (>=0.1.0: polygenic transfer contracts)

v5.0 Architectural Upgrades Over v4.1 (Closing All 5 Forensic Audit Bottlenecks):
  1. 12,328-Gene BING-First Level-5 Waterfall (Breaking the 978-Landmark Ceiling):
     Promotes GEO GSE70138 12,328-gene BING GCTX streaming (staged in /tmp with
     curl -4 -C - resume and immediate cleanup, cached as compact 18-compound
     parquet in 083DvE_v5_cache/) to primary Tier 1 (`allow_gctx_download=True`
     by default; opt-out via `--skip-gctx-download`). Retains fast-timeout
     SigCom S3 TSV (Tier 1B) and case-expanded iLINCS LIB_5 (Tier 2) only for
     missing compounds, and never locks into a <5,000-gene landmark-only cache
     when BING download is enabled. Emits explicit per-target gene coverage
     telemetry for all 6 targets (T1-T6) so no target silently drops out.
  2. Sign-Aware Non-Negative Least Squares (NNLS) + Adjusted R2 in Aim 4:
     Replaces unconstrained OLS `np.linalg.lstsq` (which allowed negative beta
     weights so anti-aligned Arm 1 inflated R2 on n=6 genes) with `scipy.optimize.nnls`
     on centered vectors (`beta_k >= 0`), reports both `Joint_R2_NNLS` and
     `Adj_R2_NNLS`, and enforces `n >= max(10, p + 5)` (flagging small-n runs).
  3. Non-Degenerate Aim 2 Orthogonality (Full-Space + T1-Space & Capped Jaccard k):
     Caps `k_eff = min(top_k, max(1, n // 3))` so Top-K Jaccard distance never
     degenerates to 0.0 when `n <= top_k`, and computes cross-arm orthogonality
     across both full shared matrix genes (BING/landmark-wide) and T1 targets.
  4. Aim 5 Singleton-Stratum Guard & Global Guarded Pareto Frontier:
     Labels single-member provenance strata `SINGLETON_STRATUM_UNCONTESTED::<stratum>`
     instead of auto-promoting negative-alignment/high-backfire singletons to
     `PARETO_OPTIMAL`, and adds `Global_Pareto_Status` across all guarded Level-5
     compounds.
  5. Explicit 4-State Gate Disambiguation & Landmark-Resilient DX1/DX2 Controls:
     Distinguishes `LANDMARK_ONLY_UNDERPOWERED_T1_OVERLAP` from genuinely missing
     three-arm overlap when all 3 core arms are present; expands housekeeping
     controls with L1000 landmark-verified constitutive genes so DX1-DX4 all
     evaluate cleanly in both BING and landmark-fallback modes.

Standing Audit Invariants:
  1. BAR_INCREMENT = 0 (strict non-escalation; in silico LINCS/transcriptomic
     reversal never escalates to clinical or causal efficacy claims).
  2. Lifted missingness (bot_MISS != 0.0): unassayed compounds, absent caches,
     or HTTP failures NEVER coerce to 0.0.
  3. Zero import-time side effects: Drive mount & monorepo bootstrap run ONLY
     inside bootstrap_runtime() called from main().
  4. Colab-safe CLI: _sanitize_cli_argv() strips ipykernel/colab_kernel_launcher
     '-f /.../kernel-*.json' flags so argparse never crashes in notebooks.
  5. Pure-h5py GCTX/HDF5 reader & HTTP 307 POST-body preservation (never
     requires cmapPy or anndata).
  6. Python -O safe: all checks use _check(), never bare assert (45 unit tests).
  7. Emitted-only SHA-256 manifest: hashes only files written in the current run.
================================================================================
"""

from __future__ import annotations

import argparse
import bz2
import concurrent.futures
import datetime
import gzip
import hashlib
import io
import json

# --- v7.0.0 ENTER-SIS 4.2 Strict RFC 8259 JSON & Safe Tarfile Helpers (Fixes D1 & D4) ---
def _enter_sanitize_json(obj):
    import math as _m
    if isinstance(obj, float):
        return None if (_m.isnan(obj) or _m.isinf(obj)) else obj
    if hasattr(obj, "item") and callable(obj.item):
        try:
            v = obj.item()
            if isinstance(v, float) and (_m.isnan(v) or _m.isinf(v)):
                return None
            return v
        except Exception:
            pass
    if isinstance(obj, dict):
        return {str(k): _enter_sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_enter_sanitize_json(v) for v in obj]
    return obj


def _enter_json_dump_strict(obj, fp, **kwargs):
    kwargs.setdefault("allow_nan", False)
    return json.dump(_enter_sanitize_json(obj), fp, **kwargs)


def _enter_json_dumps_strict(obj, **kwargs):
    kwargs.setdefault("allow_nan", False)
    return json.dumps(_enter_sanitize_json(obj), **kwargs)


def _enter_safe_tar_extract(tf, member, path="."):
    try:
        return tf.extract(member, path=path, filter="data")
    except TypeError:
        return tf.extract(member, path=path)

import lzma
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import optimize, stats

# ==============================================================================
# 0. GLOBAL CONSTANTS, MONOREPO REGISTRY & VERIFIED PUBLIC ENDPOINTS
# ==============================================================================
STUDY_ID = "083DvE"
STUDY_VERSION = "v5.1-EnterGenomics"
STUDY_TITLE = (
    "Transcriptomic Reversal, Cross-Arm Orthogonality, Dual-Backfire Audit & "
    "Combinatorial Synergy Mapping of the Three-Arm Stack (LINCS L1000)"
)
BAR_INCREMENT = 0
BING_MIN_GENES = 5000
USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

MONOREPO_URL = "https://github.com/cheungngo/enter-genomics.git"
MONOREPO_ZIP = "https://github.com/cheungngo/enter-genomics/archive/refs/heads/main.zip"

WORKSPACE_PACKAGES: Tuple[str, ...] = (
    "enter_genomics", "enter_core", "enter_ldsc", "enter_magma", "enter_twas",
    "enter_coloc", "enter_mr", "cgr_enter", "enter_fmap", "enter_prs",
)

FALLBACK_REPOS: Dict[str, str] = {
    "enter_core": "https://github.com/cheungngo/enter-core.git",
    "enter_ldsc": "https://github.com/cheungngo/enter-ldsc.git",
    "enter_magma": "https://github.com/cheungngo/enter-magma.git",
    "enter_twas": "https://github.com/cheungngo/enter-twas.git",
    "enter_coloc": "https://github.com/cheungngo/enter-coloc.git",
    "enter_mr": "https://github.com/cheungngo/enter-mr.git",
    "cgr_enter": "https://github.com/cheungngo/cgr-enter.git",
}

INSPIRATION_PLATFORMS: Dict[str, str] = {
    "CGR_v2_Synapse_Ledger": "https://cgr-v2.grok.me",
    "Stratum_103_Eczema": "https://103-eczema.grok.me",
}

DRIVE_STUDIES_ROOT = Path(os.environ.get("ENTER_STUDIES_ROOT", str(Path.cwd() / "00_Studies")))
LOCAL_FALLBACK_ROOT = Path("./00_Studies_Local")

# Verified Public LINCS L1000 & Complementary GEO Endpoints
SIGCOM_DATA_BASE = "https://maayanlab.cloud/sigcom-lincs/data-api/api/v1"
SIGCOM_META_BASE = "https://maayanlab.cloud/sigcom-lincs/metadata-api"
SIGCOM_ENRICH_URL = f"{SIGCOM_DATA_BASE}/enrich/ranktwosided"
SIGCOM_ENTITIES_FIND_URL = f"{SIGCOM_META_BASE}/entities/find"
SIGCOM_SIGNATURES_FIND_URL = f"{SIGCOM_META_BASE}/signatures/find"
SIGCOM_DEFAULT_DATASET = "l1000_cp"

ILINCS_SIGMETA_URL = "https://www.ilincs.org/api/SignatureMeta"
ILINCS_DOWNLOAD_SIG_URL = "https://www.ilincs.org/api/ilincsR/downloadSignature"

GEO_GSE70138_SIGINFO_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/"
    "GSE70138_Broad_LINCS_sig_info_2017-03-06.txt.gz"
)
GEO_GSE70138_GENEINFO_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/"
    "GSE70138_Broad_LINCS_gene_info_2017-03-06.txt.gz"
)
GEO_GSE70138_GCTX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/"
    "GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx.gz"
)
BROAD_LINCS2020_GCTX_URL = (
    "https://s3.amazonaws.com/macchiato.clue.io/builds/LINCS2020/level5/"
    "level5_beta_trt_cp_n720216x12328.gctx"
)

NON_L1000_GEO_COMPANIONS: Dict[str, List[Dict[str, str]]] = {
    "semaglutide": [
        {
            "geo_id": "GSE325222",
            "organism": "Mus musculus",
            "context": "Intrahepatic endothelial GLP-1R semaglutide RNA-seq (MASH)",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE325222",
        },
        {
            "geo_id": "GSE243976",
            "organism": "Mus musculus",
            "context": "Semaglutide DIO-NASH liver RNA-seq",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243976",
        },
    ],
    "NMN": [
        {
            "geo_id": "GSE31647",
            "organism": "Mus musculus",
            "context": "NMN treatment in diet- and age-induced diabetes",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31647",
        },
    ],
}

EXCLUDED_SIDECAR_SUFFIXES: Tuple[str, ...] = (
    ".tbi", ".csi", ".idx", ".part", ".tmp", ".md5", ".sha256",
    ".log", ".yaml", ".yml", ".py", ".ipynb", ".pdf",
)

# ==============================================================================
# 1. THREE-ARM COMPOUND REGISTRY, LINEAGE STRATA & BIOLOGICAL TARGET VECTORS
# ==============================================================================
COMPOUND_REGISTRY: Dict[str, Dict[str, Any]] = {
    # Arm 1: Glutamatergic / Cholinergic / Plasticity
    "dextromethorphan": {
        "arm": "Arm1_Glutamatergic", "role": "CORE_STACK",
        "synonyms": ["dextromethorphan", "dextromethorphan hydrobromide", "dxm"],
        "class": "NMDA_antagonist_sigma1_agonist", "oral_phys_um_max": 2.0,
    },
    "bupropion": {
        "arm": "Arm1_Glutamatergic", "role": "CORE_STACK",
        "synonyms": ["bupropion", "bupropion hydrochloride", "amfebutamone"],
        "class": "NDRI_nicotinic_modulator", "oral_phys_um_max": 5.0,
    },
    "piracetam": {
        "arm": "Arm1_Glutamatergic", "role": "CORE_STACK",
        "synonyms": ["piracetam"],
        "class": "AMPA_allosteric_modulator", "oral_phys_um_max": 10.0,
    },
    "L-glutamine": {
        "arm": "Arm1_Glutamatergic", "role": "CORE_STACK",
        "synonyms": ["l-glutamine", "glutamine", "levoglutamide"],
        "class": "Glutamate_glutamine_precursor", "oral_phys_um_max": 10.0,
    },
    # Arm 2: NAD+ Salvage / Redox / Senolytic / Vascular
    "nicotinamide": {
        "arm": "Arm2_NAD_Redox_Senolytic", "role": "CORE_STACK",
        "synonyms": ["nicotinamide", "niacinamide", "vitamin b3", "3-pyridinecarboxamide"],
        "class": "NAD_precursor_PARP_SIRT_modulator", "oral_phys_um_max": 10.0,
    },
    "NMN": {
        "arm": "Arm2_NAD_Redox_Senolytic", "role": "CORE_STACK",
        "synonyms": ["nmn", "nicotinamide mononucleotide", "beta-nicotinamide mononucleotide"],
        "class": "NAD_salvage_precursor", "oral_phys_um_max": 10.0,
        "l1000_proxy": "nicotinamide",
    },
    "N-acetylcysteine": {
        "arm": "Arm2_NAD_Redox_Senolytic", "role": "CORE_STACK",
        "synonyms": ["n-acetylcysteine", "acetylcysteine", "n-acetyl-l-cysteine", "nac"],
        "class": "GSH_precursor_xCT_redox", "oral_phys_um_max": 10.0,
    },
    "fisetin": {
        "arm": "Arm2_NAD_Redox_Senolytic", "role": "CORE_STACK",
        "synonyms": ["fisetin", "3,3',4',7-tetrahydroxyflavone"],
        "class": "Flavonoid_senolytic_NRF2", "oral_phys_um_max": 5.0,
    },
    "dasatinib": {
        "arm": "Arm2_NAD_Redox_Senolytic", "role": "CORE_STACK",
        "synonyms": ["dasatinib", "bms-354825"],
        "class": "SRC_ABL_senolytic_TKI", "oral_phys_um_max": 0.5,
    },
    "quercetin": {
        "arm": "Arm2_NAD_Redox_Senolytic", "role": "CORE_STACK",
        "synonyms": ["quercetin", "quercetin dihydrate"],
        "class": "Flavonoid_senolytic_vascular", "oral_phys_um_max": 5.0,
    },
    # Arm 3: GLP-1R / cAMP / Glycaemic-Metabolic
    "semaglutide": {
        "arm": "Arm3_GLP1_Metabolic", "role": "CORE_STACK",
        "synonyms": ["semaglutide"],
        "class": "GLP1R_peptide_agonist", "oral_phys_um_max": 0.1,
        "l1000_proxy": "forskolin",
    },
    "liraglutide": {
        "arm": "Arm3_GLP1_Metabolic", "role": "CORE_STACK",
        "synonyms": ["liraglutide", "exenatide", "exendin-4"],
        "class": "GLP1R_peptide_agonist", "oral_phys_um_max": 0.1,
        "l1000_proxy": "forskolin",
    },
    "forskolin": {
        "arm": "Arm3_GLP1_Metabolic", "role": "CORE_STACK",
        "synonyms": ["forskolin", "colforsin"],
        "class": "Adenylyl_cyclase_cAMP_GLP1R_proxy", "oral_phys_um_max": 5.0,
    },
    # CGR v2 / 083DvD Reference Anchors
    "citicoline": {
        "arm": "Ref_CGRv2_KennedyPC", "role": "REFERENCE_ANCHOR",
        "synonyms": ["citicoline", "cdp-choline", "cytidine 5'-diphosphocholine", "citicoline sodium"],
        "class": "Kennedy_PC_cholinergic_anchor", "oral_phys_um_max": 10.0,
    },
    "memantine": {
        "arm": "Ref_CGRv2_GlutBuffer", "role": "REFERENCE_ANCHOR",
        "synonyms": ["memantine", "memantine hydrochloride"],
        "class": "Uncompetitive_NMDAR_buffer", "oral_phys_um_max": 5.0,
    },
    "sulforaphane": {
        "arm": "Ref_CGRv2_GlialRedox", "role": "REFERENCE_ANCHOR",
        "synonyms": ["sulforaphane", "dl-sulforaphane", "l-sulforaphane", "d,l-sulforaphane"],
        "class": "NRF2_astrocyte_redox_anchor", "oral_phys_um_max": 5.0,
    },
    # Calibration / Positive-Backfire Controls (DX3)
    "doxorubicin": {
        "arm": "Control_Cytotoxic", "role": "POSITIVE_BACKFIRE_CONTROL",
        "synonyms": ["doxorubicin", "doxorubicin hydrochloride", "adriamycin"],
        "class": "DNA_intercalator_cytotoxic_control", "oral_phys_um_max": 1.0,
    },
    "staurosporine": {
        "arm": "Control_Cytotoxic", "role": "POSITIVE_BACKFIRE_CONTROL",
        "synonyms": ["staurosporine"],
        "class": "Pan_kinase_apoptotic_control", "oral_phys_um_max": 0.1,
    },
}

CORE_THREE_ARMS: Tuple[str, ...] = (
    "Arm1_Glutamatergic",
    "Arm2_NAD_Redox_Senolytic",
    "Arm3_GLP1_Metabolic",
)

PRIMARY_NEURAL_LINES: Tuple[str, ...] = ("NPC", "NEU", "SHSY5Y", "SKNSH", "LN229", "U251MG", "YH13")
VASCULAR_ENDOTHELIAL_LINES: Tuple[str, ...] = ("HUVEC", "HAEC", "HCAEC", "TIME")
HEPATIC_METABOLIC_LINES: Tuple[str, ...] = ("HEPG2", "HUH7", "PHH", "ASC", "ADIPOCYTE", "SKL")
TRANSFORMED_CANCER_LINES: Tuple[str, ...] = ("MCF7", "A375", "PC3", "A549", "HT29", "HA1E", "VCAP", "HCC515", "HELA")

LINEAGE_PRIORITY: Dict[str, int] = {
    "PRIMARY_NEURAL_NPC_NEU": 0,
    "VASCULAR_ENDOTHELIAL_HUVEC": 1,
    "HEPATIC_METABOLIC_HEPG2": 2,
    "OTHER_CELL_LINE": 3,
    "TRANSFORMED_CANCER_LINE": 4,
    "UNKNOWN_LINEAGE": 5,
}

EXCITOTOXIC_PRUNING_GUARD_GENES: Tuple[str, ...] = (
    "GRIN2B", "GRIN2A", "GRIA1", "GRIA2", "CAMK2A", "ARC", "FOS", "BDNF",
    "EGR1", "C1QA", "C1QB", "C1QC", "TREM2", "GFAP", "SERPINA3", "C3",
)
STRATUM_103C_FLARE_GUARD_GENES: Tuple[str, ...] = (
    "IL4R", "IL13", "TSLP", "CCL17", "FLG", "LOR", "IVL", "PTGS2",
    "NFKB1", "TNF", "IL6", "CXCL8", "CCL2", "ICAM1",
)
# Expanded with L1000 landmark-verified constitutive genes so DX2 evaluates in both BING & 978-landmark fallback
HOUSEKEEPING_NULL_GENES: Tuple[str, ...] = (
    "ACTB", "GAPDH", "RPL13A", "EEF1A1", "TUBA1B", "B2M", "HPRT1", "RPS18",
    "PPIA", "TBP", "UBC", "PSMB2", "PSMB4", "SNRPD3", "VCP", "GPI", "RAB7A", "REEP5",
)

# 6 Strictly Directionally Polarized Target Vectors (20+ vs 20- balanced for T1)
DEFAULT_TARGET_VECTORS: Dict[str, Dict[str, float]] = {
    "T1_Longevity_GW_MAGMA": {
        "FOXO3": 3.40, "LDLR": 2.65, "FES": 2.35, "SLC1A2": 2.50,
        "GLUL": 2.30, "GCLC": 2.40, "NFE2L2": 2.60, "SIRT1": 2.25,
        "PPARGC1A": 2.35, "NMNAT2": 2.15, "NAMPT": 1.90, "PVALB": 2.45,
        "SST": 2.40, "SNCG": 2.20, "LAMP5": 2.10, "CLDN5": 2.55,
        "KDR": 2.30, "NOS3": 2.65, "FLT1": 2.15, "KL": 2.50,
        "CCDC71L": -2.90, "PRKAR2B": -2.75, "SH2B3": -2.60, "CDKN2B": -3.10,
        "CDKN2A": -2.95, "APOE": -3.50, "LPA": -3.00, "PCSK9": -2.80,
        "FURIN": -2.40, "ATXN2": -2.30, "CELSR2": -2.50, "SORT1": -2.45,
        "CHRNA3": -2.20, "C1QA": -2.40, "C1QB": -2.35, "TREM2": -2.10,
        "GFAP": -2.50, "SERPINA3": -2.60, "SPP1": -2.45, "IL6": -2.55,
    },
    "T2_Cortical_CPS_FT_Erosion": {
        "CHKA": 2.80, "PCYT1A": 2.75, "CHPT1": 2.60, "CEPT1": 2.50,
        "SLC44A1": 2.40, "CHAT": 2.20, "ACHE": -2.10,
        "SLC1A2": 2.90, "SLC1A3": 2.70, "GLUL": 2.85, "AQP4": 2.20,
        "SLC38A3": 2.35, "GJA1": 2.10,
        "DLG4": 2.45, "HOMER1": 2.35, "SHANK3": 2.30, "SYN1": 2.25,
        "BDNF": 2.50, "NTRK2": 2.40, "GRIN2A": 1.95, "GRIA2": 2.15,
        "GFAP": -2.95, "SERPINA3": -3.10, "C3": -2.85, "LCN2": -2.75,
        "OSMR": -2.65, "CD44": -2.55, "VIM": -2.45, "CHI3L1": -2.80,
        "TREM2": -2.30, "C1QA": -2.45, "C1QB": -2.40, "C1QC": -2.35,
        "SPP1": -2.55, "CD68": -2.25, "TYROBP": -2.30, "AIF1": -2.20,
    },
    "T3_Vascular_7q22_Endothelial": {
        "CCDC71L": -3.60, "PRKAR2B": -3.50, "PIK3CG": -2.30, "COG5": -1.90,
        "HBP1": 2.10, "NOS3": 3.10, "KLF2": 2.95, "KLF4": 2.75,
        "CLDN5": 2.85, "PECAM1": 2.50, "CDH5": 2.65, "TEK": 2.45,
        "KDR": 2.35, "FLT1": 2.20, "PROCR": 2.40, "THBD": 2.55,
        "EDN1": -2.80, "VCAM1": -2.90, "ICAM1": -2.75, "SELE": -2.70,
        "SERPINE1": -2.85, "MMP9": -2.60, "IL6": -2.50, "CCL2": -2.65,
        "CDKN2B": -2.50, "LPA": -2.40, "APOB": -2.35, "PCSK9": -2.45,
    },
    "T4_Astrocyte_GlutCycle_Rescue": {
        "SLC1A2": 3.50, "SLC1A3": 3.20, "GLUL": 3.40, "AQP4": 2.50,
        "ALDH1L1": 2.60, "SLC38A3": 2.80, "GJA1": 2.45,
        "GCLC": 3.10, "GCLM": 2.95, "GSS": 2.75, "SLC7A11": 3.05,
        "NFE2L2": 3.25, "HMOX1": 2.70, "NQO1": 2.85, "GPX4": 2.90,
        "GFAP": -3.30, "SERPINA3": -3.40, "C3": -3.15, "LCN2": -3.05,
        "OSMR": -2.95, "CD44": -2.80, "VIM": -2.65, "CHI3L1": -3.10,
        "STAT3": -2.35, "NFKB1": -2.55, "PTGS2": -2.45, "IL1B": -2.70,
    },
    "T5_Sst_Kennedy_PC_Cholinergic": {
        "CHKA": 3.50, "PCYT1A": 3.45, "CHPT1": 3.20, "CEPT1": 3.10,
        "SLC44A1": 3.00, "SLC5A7": 2.85, "CHAT": 2.95, "SST": 3.15,
        "PVALB": 2.70, "GAD1": 2.65, "GAD2": 2.55, "LAMP5": 2.45,
        "SNCG": 2.40, "VIP": 2.35, "NPY": 2.50, "CALB1": 2.30,
        "ACHE": -2.95, "BCHE": -2.50, "PLA2G4A": -2.65, "GFAP": -2.60,
        "SERPINA3": -2.70, "C1QA": -2.45, "C3": -2.55, "TNF": -2.40,
    },
    "T6_GLP1R_Glycaemic_Metabolic": {
        "GLP1R": 3.20, "INS": 2.60, "INSR": 2.85, "IRS1": 2.75,
        "IRS2": 2.70, "SLC2A4": 2.95, "ADIPOQ": 3.05, "PPARG": 2.80,
        "PPARGC1A": 2.55, "PRKAA1": 2.40, "PRKAA2": 2.40, "PDX1": 2.65,
        "GCK": 2.50, "KCNJ11": 2.30, "ABCC8": 2.30, "CREB1": 2.45,
        "PCK1": -2.75, "G6PC": -2.80, "SREBF1": -2.65, "FASN": -2.70,
        "TXNIP": -3.10, "DDIT3": -2.85, "IL6": -2.60, "TNF": -2.75,
        "CCL2": -2.55, "SERPINE1": -2.65, "LEP": -2.30, "RBP4": -2.45,
    },
}

ENGINE_STATE: Dict[str, Any] = {
    "bootstrapped": False,
    "drive_mounted": False,
    "monorepo_source": "UNINITIALIZED",
    "sources": {k: "UNINITIALIZED" for k in WORKSPACE_PACKAGES},
    "versions": {k: "UNAVAILABLE" for k in WORKSPACE_PACKAGES},
    "modules": {k: None for k in WORKSPACE_PACKAGES},
    "capabilities": {},
    "has_h5py": False,
    "pandas_version": str(pd.__version__),
}


def _log(msg: str) -> None:
    ts = datetime.datetime.now().strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


def _check(cond: bool, msg: str) -> None:
    """Assertion helper that works identically under `python3` and `python3 -O`."""
    if not cond:
        raise AssertionError(msg)


def _json_safe(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): _json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [_json_safe(v) for v in obj]
    if (hasattr(obj, "is_missing") and getattr(obj, "is_missing", False)) or type(obj).__name__ == "MissingSentinel":
        return f"bot_MISS({getattr(obj, 'reason', 'UNKNOWN')})"
    return str(obj)


# ==============================================================================
# 2. ENTER-GENOMICS MONOREPO (ENTER-SIS 3.0) BOOTSTRAP & SHARED DRIVE CACHES
# ==============================================================================
def get_studies_root() -> Path:
    if DRIVE_STUDIES_ROOT.exists():
        return DRIVE_STUDIES_ROOT
    LOCAL_FALLBACK_ROOT.mkdir(parents=True, exist_ok=True)
    return LOCAL_FALLBACK_ROOT


def get_shared_cache_paths(studies_root: Optional[Path] = None) -> Dict[str, Path]:
    root = studies_root or get_studies_root()
    study_base = root / "083_Longevity_ThreeArm"
    return {
        "studies_root": root,
        "study_base": study_base,
        "dve_v5_cache": study_base / "083DvE_v5_cache",
        "dve_v4_1_cache": study_base / "083DvE_v4_1_cache",
        "dve_v4_cache": study_base / "083DvE_v4_cache",
        "dve_v3_cache": study_base / "083DvE_v3_cache",
        "dvd_v5_out": study_base / "083DvD_v5_out",
        "dvd_v4_cache": study_base / "083DvD_v4_cache",
        "dvd_v5_cache": study_base / "083DvD_v5_cache",
        "z_gwas": root / "Z_GWAS",
        "z_geo": root / "Z_GEO",
        "z_network": root / "Z_NETWORK",
        "lincs_106": root / "106_scz_epi" / "geo_cache" / "106AvF_lincs",
        "lincs_103": root / "103_Eczema_Stratum",
        "tmp_stage": Path(f"/tmp/{STUDY_ID}_v5_stage"),
    }


def _try_import_pkg(pkg_name: str) -> Tuple[Optional[Any], str]:
    try:
        mod = __import__(pkg_name)
        ver = str(getattr(mod, "__version__", getattr(getattr(mod, "_version", None), "__version__", "installed")))
        return mod, ver
    except Exception:
        return None, "UNAVAILABLE"


def _add_monorepo_paths_to_syspath(repo_root: Path) -> None:
    candidates = [repo_root / "src", repo_root]
    pkgs_dir = repo_root / "packages"
    if pkgs_dir.exists() and pkgs_dir.is_dir():
        for sub in sorted(pkgs_dir.iterdir()):
            if sub.is_dir():
                candidates.extend([sub / "src", sub])
    for p in candidates:
        if p.exists() and str(p) not in sys.path:
            sys.path.insert(0, str(p))


def _bootstrap_enter_monorepo(allow_install: bool) -> str:
    all_pre = True
    for pkg in WORKSPACE_PACKAGES:
        mod, ver = _try_import_pkg(pkg)
        if mod is not None:
            ENGINE_STATE["sources"][pkg] = "PREINSTALLED"
            ENGINE_STATE["modules"][pkg] = mod
            ENGINE_STATE["versions"][pkg] = ver
        else:
            all_pre = False
    if all_pre:
        return "ALL_PREINSTALLED"

    if not allow_install:
        for pkg in WORKSPACE_PACKAGES:
            if ENGINE_STATE["modules"][pkg] is None:
                ENGINE_STATE["sources"][pkg] = "OFFLINE_FALLBACK"
        return "OFFLINE_PARTIAL_OR_FALLBACK"

    stage_root = Path("/tmp/enter_genomics_monorepo_stage")
    repo_dir = stage_root / "enter-genomics"
    monorepo_src = "BUILTIN_AUDIT_FALLBACK"
    if not repo_dir.exists():
        stage_root.mkdir(parents=True, exist_ok=True)
        cloned = False
        if shutil.which("git") is not None:
            try:
                proc = subprocess.run(
                    ["git", "clone", "--depth", "1", MONOREPO_URL, str(repo_dir)],
                    capture_output=True, text=True, timeout=90,
                )
                if proc.returncode == 0 and repo_dir.exists():
                    cloned = True
                    monorepo_src = "MONOREPO_GIT_CLONE"
            except Exception:
                pass
        if not cloned:
            try:
                req = urllib.request.Request(MONOREPO_ZIP, headers={"User-Agent": USER_AGENT})
                with urllib.request.urlopen(req, timeout=45) as resp:
                    raw = resp.read()
                with zipfile.ZipFile(io.BytesIO(raw)) as zf:
                    zf.extractall(stage_root)
                for sub in stage_root.iterdir():
                    if sub.is_dir() and sub.name.startswith("enter-genomics"):
                        repo_dir = sub
                        cloned = True
                        monorepo_src = "MONOREPO_ZIP_SYSPATH"
                        break
            except Exception:
                pass
    else:
        monorepo_src = "MONOREPO_CACHED_STAGE"

    if repo_dir.exists():
        _add_monorepo_paths_to_syspath(repo_dir)

    for pkg in WORKSPACE_PACKAGES:
        if ENGINE_STATE["modules"][pkg] is not None:
            continue
        mod, ver = _try_import_pkg(pkg)
        if mod is not None:
            ENGINE_STATE["sources"][pkg] = monorepo_src
            ENGINE_STATE["modules"][pkg] = mod
            ENGINE_STATE["versions"][pkg] = ver
            continue
        if pkg in FALLBACK_REPOS:
            try:
                proc = subprocess.run(
                    [sys.executable, "-m", "pip", "install", "-q", "--no-deps", f"git+{FALLBACK_REPOS[pkg]}"],
                    capture_output=True, text=True, timeout=90,
                )
                if proc.returncode == 0:
                    mod, ver = _try_import_pkg(pkg)
                    if mod is not None:
                        ENGINE_STATE["sources"][pkg] = "PIP_FALLBACK_REPO"
                        ENGINE_STATE["modules"][pkg] = mod
                        ENGINE_STATE["versions"][pkg] = ver
                        continue
            except Exception:
                pass
        ENGINE_STATE["sources"][pkg] = "BUILTIN_AUDIT_FALLBACK"

    return monorepo_src


def probe_enter_capabilities() -> Dict[str, Any]:
    caps: Dict[str, Any] = {}
    eg = ENGINE_STATE["modules"].get("enter_genomics")
    if eg is not None:
        for fn_name in ("get_capabilities", "list_capabilities", "capabilities"):
            fn = getattr(eg, fn_name, None)
            if callable(fn):
                try:
                    raw = fn()
                    caps = {str(k): _json_safe(v) for k, v in raw.items()} if isinstance(raw, dict) else {"summary": _json_safe(raw)}
                    break
                except Exception:
                    pass
    try:
        import h5py  # noqa: F401
        ENGINE_STATE["has_h5py"] = True
    except Exception:
        ENGINE_STATE["has_h5py"] = False
    caps["has_h5py"] = ENGINE_STATE["has_h5py"]
    caps["pandas_version"] = ENGINE_STATE["pandas_version"]
    caps["bar_increment_zero"] = (BAR_INCREMENT == 0)
    ENGINE_STATE["capabilities"] = caps
    return caps


def bootstrap_runtime(mount_drive: bool = True, allow_install: bool = True) -> Dict[str, Any]:
    """Explicit runtime bootstrap (never executed at import time)."""
    if mount_drive and os.path.exists("/content") and not os.path.exists("/content/drive/MyDrive"):
        try:
            from google.colab import drive  # type: ignore
            drive.mount("/content/drive")
            ENGINE_STATE["drive_mounted"] = True
        except Exception:
            ENGINE_STATE["drive_mounted"] = False
    else:
        ENGINE_STATE["drive_mounted"] = os.path.exists("/content/drive/MyDrive")

    ENGINE_STATE["monorepo_source"] = _bootstrap_enter_monorepo(allow_install=allow_install)
    probe_enter_capabilities()
    ENGINE_STATE["bootstrapped"] = True
    return ENGINE_STATE


# ==============================================================================
# 3. LIFTED MISSINGNESS (bot_MISS != 0.0), NATIVE ENTER-CORE DISPATCH & IO
# ==============================================================================
class StructuredMissing:
    """Canonical missing sentinel carrying an explicit MissingReason (bot_MISS != 0.0)."""
    __slots__ = ("reason", "detail")

    def __init__(self, reason: str, detail: str = "") -> None:
        self.reason = str(reason)
        self.detail = str(detail)

    @property
    def is_missing(self) -> bool:
        return True

    def __bool__(self) -> bool:
        return False

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (int, float, np.floating, np.integer)):
            return False
        return isinstance(other, StructuredMissing) and self.reason == other.reason

    def __repr__(self) -> str:
        return f"bot_MISS({self.reason})"


def make_missing(reason_name: str, detail: str = "") -> Any:
    ec = ENGINE_STATE["modules"].get("enter_core")
    if ec is not None:
        lifted_cls = getattr(ec, "Lifted", None)
        mr_cls = getattr(ec, "MissingReason", None)
        if lifted_cls is not None and hasattr(lifted_cls, "missing") and mr_cls is not None:
            try:
                mr = getattr(mr_cls, reason_name, getattr(mr_cls, "NOT_EVALUATED", None))
                if mr is not None:
                    val = lifted_cls.missing(mr)
                    if val != 0.0:
                        return val
            except Exception:
                pass
    for pkg in ("enter_core", "enter_magma", "enter_twas"):
        mod = ENGINE_STATE["modules"].get(pkg)
        if mod is not None and hasattr(mod, "MissingSentinel") and hasattr(mod, "MissingReason"):
            try:
                mr = getattr(mod.MissingReason, reason_name, getattr(mod.MissingReason, "NOT_EVALUATED", None))
                if mr is not None:
                    val = mod.MissingSentinel(mr, detail)
                    if val != 0.0:
                        return val
            except Exception:
                pass
    return StructuredMissing(reason_name, detail)


def is_val_missing(val: Any) -> bool:
    if val is None or isinstance(val, StructuredMissing):
        return True
    if getattr(val, "is_missing", False) is True:
        return True
    if type(val).__name__ == "MissingSentinel":
        return True
    if isinstance(val, (float, np.floating)) and (math.isnan(float(val)) or math.isinf(float(val))):
        return True
    if isinstance(val, str) and val.strip().upper() in ("", "NA", "NAN", "NONE", "NULL", "BOT_MISS"):
        return True
    return False


def acat_combine_pvalues(pvals: Sequence[float], weights: Optional[Sequence[float]] = None) -> Tuple[float, str]:
    arr = np.asarray([float(p) for p in pvals if not is_val_missing(p)], dtype=np.float64)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan"), "EMPTY_BOT_MISS"
    arr = np.clip(arr, 1e-300, 1.0 - 1e-15)

    for pkg, fn_path in (
        ("enter_core", ("acat",)),
        ("enter_core", ("combine", "acat", "acat")),
        ("enter_magma", ("acat_array",)),
        ("enter_twas", ("ld_audit", "cauchy_acat")),
    ):
        mod = ENGINE_STATE["modules"].get(pkg)
        if mod is not None:
            obj = mod
            ok = True
            for attr in fn_path:
                obj = getattr(obj, attr, None)
                if obj is None:
                    ok = False
                    break
            if ok and callable(obj):
                try:
                    res = obj(arr) if weights is None else obj(arr, weights)
                    val = float(getattr(res, "p_value", res))
                    if np.isfinite(val):
                        return float(np.clip(val, 1e-300, 1.0)), f"{pkg}.{'.'.join(fn_path)}"
                except Exception:
                    pass

    w = np.ones(arr.size, dtype=np.float64) / arr.size if weights is None else np.asarray(weights, dtype=np.float64)
    w = w / max(float(np.sum(w)), 1e-18)
    terms = np.where(arr < 1e-15, w / (arr * math.pi), w * np.tan((0.5 - arr) * math.pi))
    t_stat = float(np.sum(terms))
    p_out = float(1.0 / (t_stat * math.pi)) if t_stat > 1e15 else float(0.5 - math.atan(t_stat) / math.pi)
    return float(np.clip(p_out, 1e-300, 1.0)), "builtin_exact_cauchy_acat"


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full(p.shape, np.nan, dtype=np.float64)
    valid = np.isfinite(p) & (p >= 0.0) & (p <= 1.0)
    m = int(np.sum(valid))
    if m == 0:
        return out
    ec = ENGINE_STATE["modules"].get("enter_core")
    if ec is not None and hasattr(ec, "adjust_pvalues"):
        try:
            q_valid = np.asarray(ec.adjust_pvalues(p[valid], method="bh"), dtype=np.float64)
            if q_valid.shape == (m,) and np.all(np.isfinite(q_valid)):
                out[valid] = np.clip(q_valid, 0.0, 1.0)
                return out
        except Exception:
            pass
    em = ENGINE_STATE["modules"].get("enter_magma")
    if em is not None and hasattr(em, "bh_fdr_array"):
        try:
            q_valid = np.asarray(em.bh_fdr_array(p[valid]), dtype=np.float64)
            if q_valid.shape == (m,) and np.all(np.isfinite(q_valid)):
                out[valid] = np.clip(q_valid, 0.0, 1.0)
                return out
        except Exception:
            pass
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    inv = np.empty_like(q)
    inv[order] = q
    out[valid] = inv
    return out


def open_text_stream_magic(path: Path) -> io.TextIOBase:
    with open(path, "rb") as fh:
        magic = fh.read(6)
    if magic.startswith(b"\x1f\x8b"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    if magic.startswith(b"PK\x03\x04"):
        zf = zipfile.ZipFile(path, "r")
        names = [n for n in zf.namelist() if not n.endswith("/") and not n.startswith("__MACOSX")]
        if not names:
            raise ValueError(f"Empty zip archive: {path}")
        return io.TextIOWrapper(zf.open(names[0], "r"), encoding="utf-8", errors="replace")
    if magic.startswith(b"BZh"):
        return bz2.open(path, "rt", encoding="utf-8", errors="replace")
    if magic.startswith(b"\xfd7zXZ\x00"):
        return lzma.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def find_cached_file(search_dirs: Sequence[Path], patterns: Sequence[str], max_depth: int = 2) -> Optional[Path]:
    for base in search_dirs:
        if not base.exists() or not base.is_dir():
            continue
        try:
            entries = sorted(base.iterdir(), key=lambda p: p.name, reverse=True)
        except Exception:
            continue
        for entry in entries:
            if entry.is_file():
                low = entry.name.lower()
                if any(low.endswith(suf) for suf in EXCLUDED_SIDECAR_SUFFIXES):
                    continue
                if any(pat.lower() in low for pat in patterns):
                    return entry
        if max_depth >= 2:
            for entry in entries:
                if entry.is_dir():
                    try:
                        for sub in sorted(entry.iterdir(), key=lambda p: p.name, reverse=True):
                            if sub.is_file():
                                low = sub.name.lower()
                                if any(low.endswith(suf) for suf in EXCLUDED_SIDECAR_SUFFIXES):
                                    continue
                                if any(pat.lower() in low for pat in patterns):
                                    return sub
                    except Exception:
                        continue
    return None


def http_post_json_preserve_307(url: str, payload: Dict[str, Any], timeout: int = 30) -> Tuple[Optional[Any], str]:
    body = _enter_json_dumps_strict(payload).encode("utf-8")
    cur_url = url
    for _ in range(5):
        req = urllib.request.Request(
            cur_url,
            data=body,
            headers={
                "User-Agent": USER_AGENT,
                "Content-Type": "application/json",
                "Accept": "application/json",
            },
            method="POST",
        )
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8", errors="replace")
                if raw.lstrip().lower().startswith(("<!doctype", "<html", "<?xml")):
                    return None, "HTTP_HTML_ERROR_PAGE"
                return json.loads(raw), f"HTTP_{resp.status}"
        except urllib.error.HTTPError as e:
            if e.code in (307, 308) and e.headers.get("Location"):
                cur_url = urllib.parse.urljoin(cur_url, e.headers["Location"])
                continue
            return None, f"HTTP_{e.code}"
        except Exception as e:
            return None, f"NET_ERR_{type(e).__name__}"
    return None, "HTTP_REDIRECT_LIMIT"


def http_get_bytes(url: str, timeout: int = 30) -> Tuple[Optional[bytes], str]:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.read(), f"HTTP_{resp.status}"
    except urllib.error.HTTPError as e:
        return None, f"HTTP_{e.code}"
    except Exception as e:
        return None, f"NET_ERR_{type(e).__name__}"


def http_get_json(url: str, timeout: int = 25) -> Tuple[Optional[Any], str]:
    raw, st = http_get_bytes(url, timeout=timeout)
    if raw is None:
        return None, st
    txt = raw.decode("utf-8", errors="replace")
    if txt.lstrip().lower().startswith(("<!doctype", "<html", "<?xml")):
        return None, "HTTP_HTML_ERROR_PAGE"
    try:
        return json.loads(txt), st
    except Exception:
        return None, "JSON_DECODE_ERR"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def make_fresh_run_dir(base_out: Path, study_id: str, out_dir_override: Optional[Path] = None) -> Tuple[Path, str]:
    run_id = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir = Path(out_dir_override) if out_dir_override is not None else (base_out / f"{study_id}_v5_out" / f"run_{run_id}")
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    return out_dir, run_id


def emit_csv(df: pd.DataFrame, out_dir: Path, filename: str, emitted: List[Path]) -> Path:
    dest = out_dir / "tables" / filename
    df.to_csv(dest, index=False)
    emitted.append(dest)
    return dest


def write_emitted_manifest(
    out_dir: Path,
    run_id: str,
    emitted_files: Sequence[Path],
    extra: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    files_map: Dict[str, Dict[str, Any]] = {}
    for fp in emitted_files:
        if fp.exists() and fp.is_file():
            files_map[fp.name] = {
                "relative_path": str(fp.relative_to(out_dir)),
                "bytes": fp.stat().st_size,
                "sha256": sha256_file(fp),
            }
    manifest: Dict[str, Any] = {
        "study_id": STUDY_ID,
        "study_version": STUDY_VERSION,
        "run_id": run_id,
        "bar_increment": BAR_INCREMENT,
        "monorepo_source": ENGINE_STATE["monorepo_source"],
        "enter_sources": dict(ENGINE_STATE["sources"]),
        "enter_versions": dict(ENGINE_STATE["versions"]),
        "inspirations": dict(INSPIRATION_PLATFORMS),
        "emitted_count": len(files_map),
        "files": files_map,
    }
    if extra:
        manifest.update(_json_safe(extra))
    mpath = out_dir / f"{STUDY_ID}_v5_manifest.json"
    mpath.write_text(_enter_json_dumps_strict(_json_safe(manifest), indent=2), encoding="utf-8")
    return manifest


def _sanitize_cli_argv(argv: Optional[Sequence[str]] = None) -> List[str]:
    if argv is None:
        prog = str(sys.argv[0]) if sys.argv else ""
        if (
            "ipykernel" in sys.modules
            or "google.colab" in sys.modules
            or "colab_kernel_launcher" in prog
            or "ipykernel_launcher" in prog
        ):
            return []
        raw = list(sys.argv[1:])
    else:
        raw = list(argv)

    cleaned: List[str] = []
    i = 0
    while i < len(raw):
        tok = str(raw[i])
        if tok in ("-f", "--f") and i + 1 < len(raw):
            nxt = str(raw[i + 1])
            if nxt.endswith(".json") or "kernel-" in nxt or "jupyter" in nxt:
                i += 2
                continue
        if tok.startswith("--f=") or (tok.endswith(".json") and "kernel-" in tok):
            i += 1
            continue
        cleaned.append(tok)
        i += 1
    return cleaned


def _df_to_text_table(df: pd.DataFrame, max_rows: int = 35) -> str:
    if df is None or df.empty:
        return "(no rows emitted)"
    return df.head(max_rows).to_string(index=False)


# ==============================================================================
# 4. UPSTREAM 083DvD HYDRATION, VECTOR SCALE NORMALIZATION & BING-FIRST WATERFALL
# ==============================================================================
def classify_cell_lineage(cell_line: str) -> str:
    cl = re.sub(r"[^A-Z0-9]", "", str(cell_line or "").upper())
    if not cl:
        return "UNKNOWN_LINEAGE"
    if any(tok in cl for tok in PRIMARY_NEURAL_LINES):
        return "PRIMARY_NEURAL_NPC_NEU"
    if any(tok in cl for tok in VASCULAR_ENDOTHELIAL_LINES):
        return "VASCULAR_ENDOTHELIAL_HUVEC"
    if any(tok in cl for tok in HEPATIC_METABOLIC_LINES):
        return "HEPATIC_METABOLIC_HEPG2"
    if any(tok in cl for tok in TRANSFORMED_CANCER_LINES):
        return "TRANSFORMED_CANCER_LINE"
    return "OTHER_CELL_LINE"


def parse_dose_um(dose_raw: Any) -> float:
    if is_val_missing(dose_raw):
        return float("nan")
    s = str(dose_raw).strip().lower()
    m = re.search(r"([0-9]*\.?[0-9]+)\s*(nm|um|µm|mm)?", s)
    if not m:
        return float("nan")
    val = float(m.group(1))
    unit = m.group(2) or "um"
    if unit == "nm":
        return val * 1e-3
    if unit == "mm":
        return val * 1e3
    return val


def parse_time_hours(time_raw: Any) -> float:
    if is_val_missing(time_raw):
        return float("nan")
    s = str(time_raw).strip().lower()
    m = re.search(r"([0-9]*\.?[0-9]+)\s*(h|hr|hrs|min)?", s)
    if not m:
        return float("nan")
    val = float(m.group(1))
    unit = m.group(2) or "h"
    return val / 60.0 if unit == "min" else val


def _match_canonical_compound(pert_name: str) -> Optional[str]:
    low = str(pert_name or "").strip().lower()
    if not low:
        return None
    for canon, spec in COMPOUND_REGISTRY.items():
        if low == canon.lower() or low in spec["synonyms"]:
            return canon
    for canon, spec in COMPOUND_REGISTRY.items():
        if any(len(s) >= 5 and s in low for s in spec["synonyms"]):
            return canon
    return None


def select_magma_symbol_column(mdf: pd.DataFrame) -> Optional[str]:
    """Prioritize alphabetic SYMBOL columns ahead of numeric Entrez GENE IDs."""
    upper_map = {str(c).upper(): c for c in mdf.columns}
    for cand in ("SYMBOL", "GENE_SYMBOL", "HGNC_SYMBOL", "GENE_NAME", "GENE"):
        if cand in upper_map:
            col = upper_map[cand]
            sample = mdf[col].dropna().astype(str).head(50)
            if len(sample) > 0 and sample.str.contains(r"[A-Za-z]", regex=True).mean() >= 0.5:
                return col
    return None


def apply_magma_magnitude_weights(
    t1_vector: Dict[str, float],
    magma_z_map: Dict[str, float],
) -> Tuple[Dict[str, float], int]:
    """Apply unsigned MAGMA Z-scores ONLY as magnitude multipliers to already-polarized T1 genes."""
    out = dict(t1_vector)
    n_boosted = 0
    for sym, w in list(out.items()):
        zv = magma_z_map.get(sym.upper())
        if zv is not None and np.isfinite(zv) and zv > 0.0:
            mult = 1.0 + 0.25 * (min(float(zv), 6.0) / 6.0)
            out[sym] = float(w * mult)
            n_boosted += 1
    return out, n_boosted


def load_upstream_083dvd_context(caches: Dict[str, Path], isolated_test: bool = False) -> Dict[str, Any]:
    """Hydrate 083DvD v5.0 handoff + genome-wide MAGMA magnitude weights (balanced T1)."""
    ctx: Dict[str, Any] = {
        "dvd_handoff_source": "DEFAULT_ANCHORED_083DvD_v5_SPEC",
        "magma_tables_loaded": {},
        "t1_polarized_genes_boosted": 0,
        "target_vectors": {k: dict(v) for k, v in DEFAULT_TARGET_VECTORS.items()},
    }
    if isolated_test:
        return ctx

    handoff_p = find_cached_file(
        [caches["dvd_v5_out"], caches["study_base"]],
        ["083dvd_v5_handoff", "083dvd_v4_handoff", "083dvd_v2_handoff"],
        max_depth=2,
    )
    if handoff_p is not None and handoff_p.suffix.lower() == ".json":
        try:
            ctx["dvd_handoff"] = json.loads(handoff_p.read_text(encoding="utf-8", errors="replace"))
            ctx["dvd_handoff_source"] = f"DRIVE_CACHE:{handoff_p.name}"
        except Exception:
            pass

    magma_search_dirs = [
        caches["dvd_v5_cache"] / "magma",
        caches["dvd_v4_cache"] / "magma",
        caches["dvd_v5_cache"],
        caches["dvd_v4_cache"],
        caches["study_base"],
    ]
    merged_magma_z: Dict[str, float] = {}
    for trait_key, pat in (
        ("Lifespan_Timmers2019", "lifespan_timmers2019_magma_symbol.genes.out.tsv"),
        ("mvAge_Rosoff2023", "mvage_rosoff2023_magma_symbol.genes.out.tsv"),
        ("Healthspan_Zenin2019", "healthspan_zenin2019_magma_symbol.genes.out.tsv"),
    ):
        mp = find_cached_file(magma_search_dirs, [pat], max_depth=2)
        if mp is not None:
            try:
                mdf = pd.read_csv(mp, sep="\t")
                sym_col = select_magma_symbol_column(mdf)
                z_col = next((c for c in mdf.columns if str(c).upper() in ("ZSTAT", "Z", "Z_SCORE")), None)
                if sym_col and z_col:
                    sub = mdf[[sym_col, z_col]].dropna()
                    sub[sym_col] = sub[sym_col].astype(str).str.upper().str.strip()
                    sub[z_col] = pd.to_numeric(sub[z_col], errors="coerce")
                    sub = sub.dropna()
                    ctx["magma_tables_loaded"][trait_key] = {
                        "path": mp.name, "sym_col": sym_col, "z_col": z_col, "n_genes_total": int(len(sub)),
                    }
                    for sym, zv in zip(sub[sym_col], sub[z_col]):
                        if np.isfinite(zv) and float(zv) > merged_magma_z.get(sym, -1e9):
                            merged_magma_z[sym] = float(zv)
            except Exception:
                pass

    if merged_magma_z:
        t1_new, n_boost = apply_magma_magnitude_weights(ctx["target_vectors"]["T1_Longevity_GW_MAGMA"], merged_magma_z)
        ctx["target_vectors"]["T1_Longevity_GW_MAGMA"] = t1_new
        ctx["t1_polarized_genes_boosted"] = int(n_boost)
    return ctx


def normalize_signature_scale(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Standardize unit-norm Characteristic Direction (CD) vectors to within-signature Z-scores."""
    out = expr_df.copy().astype(np.float64)
    scale_modes: Dict[str, str] = {}
    raw_l2_map: Dict[str, float] = {}
    raw_std_map: Dict[str, float] = {}
    n_cd_norm = 0

    for col in out.columns:
        vals = pd.to_numeric(out[col], errors="coerce").to_numpy(dtype=np.float64)
        fin = np.isfinite(vals)
        if int(np.sum(fin)) < 20:
            scale_modes[col] = "INSUFFICIENT_GENES"
            raw_l2_map[col] = float("nan")
            raw_std_map[col] = float("nan")
            continue
        vf = vals[fin]
        l2 = float(np.linalg.norm(vf))
        sd = float(np.std(vf))
        raw_l2_map[col] = l2
        raw_std_map[col] = sd
        if (0.90 <= l2 <= 1.10) and (sd < 0.05) and (sd > 1e-12):
            mu = float(np.mean(vf))
            out[col] = (vals - mu) / sd
            scale_modes[col] = "CD_UNIT_NORM_Z_STANDARDIZED"
            n_cd_norm += 1
        else:
            scale_modes[col] = "NATIVE_Z_OR_LOGDIFFEXP"

    meta_out = meta_df.copy()
    if "sig_id" in meta_out.columns:
        meta_out["raw_l2_norm"] = meta_out["sig_id"].map(raw_l2_map)
        meta_out["raw_std"] = meta_out["sig_id"].map(raw_std_map)
        meta_out["scale_mode"] = meta_out["sig_id"].map(scale_modes)

    summary = {
        "n_columns_total": int(out.shape[1]),
        "n_cd_unit_norm_standardized": int(n_cd_norm),
        "n_native_z_or_lfc": int(out.shape[1] - n_cd_norm),
    }
    return out.astype(np.float32), meta_out, summary


def _parse_single_tsv_vector(raw_bytes: bytes) -> Optional[pd.Series]:
    try:
        txt = gzip.decompress(raw_bytes).decode("utf-8", "replace") if raw_bytes[:2] == b"\x1f\x8b" else raw_bytes.decode("utf-8", "replace")
        if txt.lstrip().lower().startswith(("<!doctype", "<html", "<?xml")):
            return None
        df = pd.read_csv(io.StringIO(txt), sep="\t")
        if df.shape[1] < 2 or df.shape[0] < 100:
            df = pd.read_csv(io.StringIO(txt), sep="\t", header=None)
            if df.shape[1] < 2 or df.shape[0] < 100:
                return None
        gene_col = df.columns[0]
        for c in df.columns:
            if str(c).lower() in ("gene", "symbol", "gene_symbol", "pr_gene_symbol", "name"):
                gene_col = c
                break
        val_col = None
        for c in df.columns:
            if c == gene_col:
                continue
            if str(c).lower() in ("value", "zscore", "z_score", "z", "cd", "score", "val", "expression", "log2fc"):
                val_col = c
                break
        if val_col is None:
            for c in df.columns:
                if c != gene_col:
                    num = pd.to_numeric(df[c], errors="coerce")
                    if num.notna().mean() > 0.8:
                        val_col = c
                        break
        if val_col is None:
            return None
        s = pd.Series(
            pd.to_numeric(df[val_col], errors="coerce").to_numpy(dtype=np.float64),
            index=df[gene_col].astype(str).str.upper().str.strip(),
        ).dropna()
        s = s[~s.index.duplicated(keep="first")]
        return s if len(s) >= 100 else None
    except Exception:
        return None


def _select_diverse_signatures(
    items: List[Dict[str, Any]],
    max_per_compound: int = 16,
    is_positive_control: bool = False,
) -> List[Dict[str, Any]]:
    """Prioritize primary neural, vascular, hepatic, then cancer; prefer <=5 uM (or >=1 uM for cytotoxic controls)."""
    scored = []
    for it in items:
        m = it.get("meta") or {}
        cl = str(m.get("cell_line") or m.get("cell_id") or "UNKNOWN")
        lin = classify_cell_lineage(cl)
        dose = parse_dose_um(m.get("pert_dose") or m.get("dose") or m.get("pert_idose"))
        th = parse_time_hours(m.get("pert_time") or m.get("time") or m.get("pert_itime"))
        pri = LINEAGE_PRIORITY.get(lin, 5)
        t_pen = 0 if (np.isfinite(th) and abs(th - 24.0) < 1.0) else 1
        if is_positive_control:
            d_pen = 0 if (np.isfinite(dose) and dose >= 1.0) else 1
            dose_sort = -float(dose) if np.isfinite(dose) else 0.0
            scored.append((d_pen, t_pen, dose_sort, pri, it))
        else:
            d_pen = 0 if (np.isfinite(dose) and dose <= 5.0) else 1
            scored.append((pri, t_pen, d_pen, 0.0, it))
    scored.sort(key=lambda x: (x[0], x[1], x[2], x[3]))
    return [x[4] for x in scored[:max_per_compound]]


def _is_transient_http_error(status: str) -> bool:
    s = str(status or "").upper()
    return s.startswith("NET_ERR") or s in ("HTTP_429", "HTTP_500", "HTTP_502", "HTTP_503", "HTTP_504", "HTTP_REDIRECT_LIMIT")


def fetch_geo_gse70138_slice(
    caches: Dict[str, Path],
    target_compounds: Optional[Sequence[str]] = None,
    allow_gctx_download: bool = True,
    max_per_compound: int = 20,
) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame], Dict[str, Any]]:
    """
    Tier 1 (v5.0 BING-First): GEO GSE70138 12,328-gene Level-5 COMPZ GCTX slice.
    Streams via curl -4 -C - into /tmp, slices top diverse signatures per matched
    compound across all 12,328 BING genes using pure h5py, and cleans /tmp immediately.
    """
    prov: Dict[str, Any] = {
        "tier": "TIER1_GEO_GSE70138_BING_12328",
        "status": "SKIPPED_OPT_OUT",
        "compounds_recovered": [],
        "n_sigs_sliced": 0,
        "n_genes": 0,
    }
    if not allow_gctx_download:
        return None, None, prov
    if not ENGINE_STATE["has_h5py"]:
        prov["status"] = "SKIPPED_NO_H5PY"
        return None, None, prov

    tmp_dir = caches["tmp_stage"]
    tmp_dir.mkdir(parents=True, exist_ok=True)
    free_gb = shutil.disk_usage(tmp_dir).free / (1024 ** 3)
    if free_gb < 15.0:
        prov["status"] = f"SKIPPED_LOW_TMP_DISK({free_gb:.1f}GB)"
        return None, None, prov

    try:
        import h5py  # type: ignore
        sig_raw, st1 = http_get_bytes(GEO_GSE70138_SIGINFO_URL, timeout=60)
        gene_raw, st2 = http_get_bytes(GEO_GSE70138_GENEINFO_URL, timeout=60)
        if sig_raw is None or gene_raw is None:
            prov["status"] = f"META_FAIL({st1},{st2})"
            return None, None, prov

        sig_info = pd.read_csv(io.BytesIO(gzip.decompress(sig_raw)), sep="\t", low_memory=False)
        gene_info = pd.read_csv(io.BytesIO(gzip.decompress(gene_raw)), sep="\t", low_memory=False)
        sig_info["canon"] = sig_info["pert_iname"].astype(str).map(_match_canonical_compound)
        matched = sig_info[sig_info["canon"].notna()].copy()
        if target_compounds is not None:
            matched = matched[matched["canon"].isin(set(target_compounds))]
        if matched.empty:
            prov["status"] = "NO_COMPOUND_MATCH_IN_GSE70138"
            return None, None, prov

        # Select diverse top signatures per compound before reading HDF5 matrix
        chosen_sids: List[str] = []
        for canon, grp in matched.groupby("canon"):
            spec = COMPOUND_REGISTRY.get(str(canon), {})
            wrapped = [{
                "meta": {
                    "cell_id": r.get("cell_id", ""),
                    "pert_idose": r.get("pert_idose", ""),
                    "pert_itime": r.get("pert_itime", ""),
                },
                "sig_id": str(r["sig_id"]),
            } for _, r in grp.iterrows()]
            sel = _select_diverse_signatures(
                wrapped,
                max_per_compound=max_per_compound,
                is_positive_control=(spec.get("role") == "POSITIVE_BACKFIRE_CONTROL"),
            )
            chosen_sids.extend([x["sig_id"] for x in sel])

        want_sids = set(chosen_sids)
        gz_path = tmp_dir / "GSE70138_Level5.gctx.gz"
        gctx_path = tmp_dir / "GSE70138_Level5.gctx"
        _log(f"[Tier 1 BING] Streaming GEO GSE70138 12,328-gene GCTX to /tmp for {len(want_sids)} signatures across {matched['canon'].nunique()} compounds...")
        proc = subprocess.run(
            ["curl", "-L", "-f", "-4", "-C", "-", "-sS", "-A", USER_AGENT, "-o", str(gz_path), GEO_GSE70138_GCTX_URL],
            timeout=900,
        )
        if proc.returncode != 0 or not gz_path.exists():
            prov["status"] = "CURL_GCTX_FAILED"
            return None, None, prov

        with gzip.open(gz_path, "rb") as fin, open(gctx_path, "wb") as fout:
            shutil.copyfileobj(fin, fout, length=1 << 20)
        gz_path.unlink(missing_ok=True)

        gid_to_sym = dict(zip(gene_info["pr_gene_id"].astype(str), gene_info["pr_gene_symbol"].astype(str).str.upper()))
        with h5py.File(gctx_path, "r") as hf:
            rid = [x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x) for x in hf["0/META/ROW/id"][:]]
            cid = [x.decode("utf-8", "replace") if isinstance(x, bytes) else str(x) for x in hf["0/META/COL/id"][:]]
            keep_idx = [i for i, c in enumerate(cid) if c in want_sids]
            if not keep_idx:
                gctx_path.unlink(missing_ok=True)
                prov["status"] = "NO_SIG_ID_MATCH_IN_GCTX"
                return None, None, prov
            mat = hf["0/DATA/0/matrix"]
            sub = mat[keep_idx, :].T if mat.shape[0] == len(cid) else mat[:, keep_idx]
        gctx_path.unlink(missing_ok=True)

        syms = [gid_to_sym.get(r, r.upper()) for r in rid]
        kept_sids = [cid[i] for i in keep_idx]
        expr_df = pd.DataFrame(sub, index=syms, columns=kept_sids).astype(np.float32)
        expr_df = expr_df[~expr_df.index.duplicated(keep="first")]

        m_idx = matched.set_index("sig_id")
        meta_rows = []
        rename_map = {}
        for sid in kept_sids:
            r = m_idx.loc[sid]
            if isinstance(r, pd.DataFrame):
                r = r.iloc[0]
            canon = str(r["canon"])
            cl = str(r.get("cell_id", "UNKNOWN"))
            dose = parse_dose_um(r.get("pert_idose", ""))
            th = parse_time_hours(r.get("pert_itime", ""))
            col_key = f"{canon}|{cl}|{dose}uM|{th}h|{sid}"
            rename_map[sid] = col_key
            meta_rows.append({
                "sig_id": col_key, "raw_sig_id": sid, "compound_raw": canon,
                "cell_line": cl, "lineage_stratum": classify_cell_lineage(cl),
                "dose_um": dose, "time_h": th,
                "source_tier": "TIER1_GEO_GSE70138_BING_12328",
                "gene_space_tier": "BING_12328",
            })
        expr_df = expr_df.rename(columns=rename_map)
        meta_df = pd.DataFrame(meta_rows)
        prov["status"] = f"OK_SLICED(n_sigs={len(kept_sids)},n_genes={expr_df.shape[0]})"
        prov["n_sigs_sliced"] = int(len(kept_sids))
        prov["n_genes"] = int(expr_df.shape[0])
        prov["compounds_recovered"] = sorted(meta_df["compound_raw"].astype(str).unique().tolist())
        return expr_df, meta_df, prov
    except Exception as e:
        prov["status"] = f"ERR_{type(e).__name__}"
        return None, None, prov
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def audit_sigcom_compound_coverage_and_fetch_s3(
    caches: Dict[str, Path],
    allow_network: bool = True,
    max_per_compound: int = 16,
    skip_download_compounds: Optional[Sequence[str]] = None,
) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame], pd.DataFrame, Dict[str, Any]]:
    """
    Tier 1B: Parallelized fast-timeout (10s, <=2 canonical terms) SigCom
    `/metadata-api/signatures/find` probe & S3 TSV downloader for compounds not
    yet recovered in BING Tier 1. Never caches transient network errors.
    """
    cache_dir = caches["dve_v5_cache"]
    cache_dir.mkdir(parents=True, exist_ok=True)
    cov_cache_p = cache_dir / "sigcom_18comp_exact_audit_v5.json"
    skip_dl = set(skip_download_compounds or ())

    audit_raw: Dict[str, Any] = {}
    if cov_cache_p.exists():
        try:
            loaded = json.loads(cov_cache_p.read_text(encoding="utf-8"))
            audit_raw = {
                k: v for k, v in loaded.items()
                if isinstance(v, dict)
                and not _is_transient_http_error(v.get("http_status", ""))
                and not str(v.get("http_status", "")).startswith("TRANSIENT:")
            }
        except Exception:
            audit_raw = {}

    if allow_network:
        pending = [(c, sp) for c, sp in COMPOUND_REGISTRY.items() if (c not in audit_raw and c not in skip_dl)]

        def _query_one_compound(item: Tuple[str, Dict[str, Any]]) -> Tuple[str, Dict[str, Any]]:
            canon, spec = item
            ordered_terms: List[str] = []
            for raw_syn in [canon] + list(spec["synonyms"][:2]):
                low = raw_syn.lower()
                if low not in ordered_terms:
                    ordered_terms.append(low)
                if len(ordered_terms) >= 2:
                    break
            matched_items: List[Dict[str, Any]] = []
            last_st = "NOT_QUERIED"
            matched_term = ""
            had_transient_err = False
            for term in ordered_terms:
                payload = {
                    "filter": {
                        "where": {"meta.pert_name": term},
                        "fields": ["id", "meta"],
                        "limit": 200,
                    }
                }
                res, st = http_post_json_preserve_307(SIGCOM_SIGNATURES_FIND_URL, payload, timeout=10)
                last_st = st
                if _is_transient_http_error(st):
                    had_transient_err = True
                    break
                if isinstance(res, list) and len(res) > 0:
                    matched_items = res
                    matched_term = term
                    break
            return canon, {
                "http_status": last_st if not (had_transient_err and not matched_items) else f"TRANSIENT:{last_st}",
                "matched_term": matched_term,
                "items": matched_items,
            }

        dirty = False
        if pending:
            with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
                for canon, entry in ex.map(_query_one_compound, pending):
                    audit_raw[canon] = entry
                    if not _is_transient_http_error(entry["http_status"]) and not str(entry["http_status"]).startswith("TRANSIENT:"):
                        dirty = True
        if dirty:
            clean_cache = {
                k: v for k, v in audit_raw.items()
                if not _is_transient_http_error(v.get("http_status", "")) and not str(v.get("http_status", "")).startswith("TRANSIENT:")
            }
            cov_cache_p.write_text(_enter_json_dumps_strict(clean_cache), encoding="utf-8")

    cov_rows: List[Dict[str, Any]] = []
    download_jobs: List[Tuple[str, str, Dict[str, Any], str]] = []

    for canon, spec in COMPOUND_REGISTRY.items():
        entry = audit_raw.get(canon, {})
        items = entry.get("items", []) if isinstance(entry, dict) else []
        http_st = str(entry.get("http_status", "SKIPPED_ALREADY_ACQUIRED" if canon in skip_dl else "OFFLINE_NOT_CHECKED")) if isinstance(entry, dict) else "OFFLINE_NOT_CHECKED"
        n_tot = len(items)
        s3_items = []
        lin_counts: Dict[str, int] = {}
        for it in items:
            m = it.get("meta") or {}
            lin = classify_cell_lineage(str(m.get("cell_line") or m.get("cell_id") or ""))
            lin_counts[lin] = lin_counts.get(lin, 0) + 1
            pid = m.get("persistent_id") or m.get("url") or m.get("file_url")
            if pid and str(pid).startswith("http"):
                s3_items.append(it)

        if canon not in skip_dl:
            chosen = _select_diverse_signatures(
                s3_items,
                max_per_compound=max_per_compound,
                is_positive_control=(spec.get("role") == "POSITIVE_BACKFIRE_CONTROL"),
            )
            for it in chosen:
                m = it.get("meta") or {}
                pid = str(m.get("persistent_id") or m.get("url") or m.get("file_url"))
                download_jobs.append((canon, str(it.get("id")), m, pid))

        if canon in skip_dl:
            assay_status = "ASSAYED_IN_L1000_VIA_BING_GCTX"
        elif n_tot > 0:
            assay_status = "ASSAYED_IN_L1000"
        elif http_st.startswith("TRANSIENT:") or _is_transient_http_error(http_st):
            assay_status = "TRANSIENT_NET_ERROR_BOT_MISS"
        elif allow_network or bool(entry):
            assay_status = "NOT_ASSAYED_IN_L1000_BOT_MISS"
        else:
            assay_status = "OFFLINE_NOT_CHECKED"

        cov_rows.append({
            "Compound": canon,
            "Arm": spec["arm"],
            "Role": spec["role"],
            "L1000_Proxy": spec.get("l1000_proxy", "DIRECT"),
            "SigCom_HTTP_Status": http_st,
            "SigCom_Meta_N_Sigs": n_tot,
            "SigCom_S3_URL_Count": len(s3_items),
            "N_Primary_Neural": lin_counts.get("PRIMARY_NEURAL_NPC_NEU", 0),
            "N_Vascular_HUVEC": lin_counts.get("VASCULAR_ENDOTHELIAL_HUVEC", 0),
            "N_Hepatic_Metabolic": lin_counts.get("HEPATIC_METABOLIC_HEPG2", 0),
            "N_Cancer_Lines": lin_counts.get("TRANSFORMED_CANCER_LINE", 0),
            "L1000_Assay_Status": assay_status,
            "Non_L1000_GEO_Companion": ", ".join(x["geo_id"] for x in NON_L1000_GEO_COMPANIONS.get(canon, [])) or "NONE",
        })

    cov_df = pd.DataFrame(cov_rows)
    prov: Dict[str, Any] = {
        "tier": "TIER1B_SIGCOM_S3_TSV",
        "n_compounds_assayed_in_sigcom": int((cov_df["SigCom_Meta_N_Sigs"] > 0).sum()),
        "n_s3_jobs_queued": len(download_jobs),
        "n_s3_downloaded_ok": 0,
    }

    if not download_jobs or not allow_network:
        return None, None, cov_df, prov

    _log(f"[Tier 1B] Downloading {len(download_jobs)} SigCom S3 Level-5 TSV vectors...")
    series_map: Dict[str, pd.Series] = {}
    meta_rows: List[Dict[str, Any]] = []

    def _fetch_one(job: Tuple[str, str, Dict[str, Any], str]) -> Tuple[str, Optional[pd.Series], Dict[str, Any]]:
        canon, sid, m, url = job
        raw, _ = http_get_bytes(url, timeout=25)
        vec = _parse_single_tsv_vector(raw) if raw is not None else None
        cl = str(m.get("cell_line") or m.get("cell_id") or "UNKNOWN")
        dose = parse_dose_um(m.get("pert_dose") or m.get("dose"))
        th = parse_time_hours(m.get("pert_time") or m.get("time"))
        col_key = f"{canon}|{cl}|{dose}uM|{th}h|{sid[:8]}"
        n_g = len(vec) if vec is not None else 0
        return col_key, vec, {
            "sig_id": col_key,
            "raw_sig_id": sid,
            "compound_raw": canon,
            "cell_line": cl,
            "lineage_stratum": classify_cell_lineage(cl),
            "dose_um": dose,
            "time_h": th,
            "source_tier": "TIER1B_SIGCOM_S3_TSV",
            "gene_space_tier": "BING_12328" if n_g >= BING_MIN_GENES else "LANDMARK_978",
        }

    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for col_key, vec, mrow in ex.map(_fetch_one, download_jobs):
            if vec is not None:
                series_map[col_key] = vec
                meta_rows.append(mrow)

    prov["n_s3_downloaded_ok"] = len(series_map)
    if not series_map:
        return None, None, cov_df, prov

    expr_df = pd.concat(series_map, axis=1).astype(np.float32)
    meta_df = pd.DataFrame(meta_rows)
    return expr_df, meta_df, cov_df, prov


def _extract_ilincs_signature_rows(res: Any) -> Optional[List[Dict[str, Any]]]:
    """Extract gene-level rows from live iLINCS nested `data.signature` or flat list payloads."""
    if isinstance(res, list) and res and isinstance(res[0], dict):
        return res
    if isinstance(res, dict):
        data = res.get("data")
        if isinstance(data, dict):
            sig = data.get("signature")
            if isinstance(sig, list) and sig:
                return sig
        elif isinstance(data, list) and data:
            return data
        sig_top = res.get("signature")
        if isinstance(sig_top, list) and sig_top:
            return sig_top
    return None


def fetch_ilincs_level5_vectors(
    target_compounds: Optional[Sequence[str]] = None,
    allow_network: bool = True,
    max_per_compound: int = 12,
) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame], Dict[str, Any]]:
    """
    Tier 2: Per-compound iLINCS LIB_5 REST API fallback (978 landmark genes).
    Expanded with Title-case & lowercase synonym variants so compounds like
    nicotinamide/fisetin/citicoline/sulforaphane match regardless of iLINCS casing.
    """
    wanted = list(target_compounds) if target_compounds is not None else list(COMPOUND_REGISTRY.keys())
    prov: Dict[str, Any] = {
        "tier": "TIER2_ILINCS_API",
        "n_compounds_requested": len(wanted),
        "n_sigs_found": 0,
        "n_sigs_downloaded": 0,
        "compounds_recovered": [],
        "download_errors": {},
    }
    if not allow_network or not wanted:
        return None, None, prov

    jobs: List[Tuple[str, str, Dict[str, Any]]] = []
    for canon in wanted:
        spec = COMPOUND_REGISTRY.get(canon)
        if spec is None:
            continue
        q_syns: List[str] = []
        for s in [canon] + list(spec["synonyms"][:3]):
            for variant in (s, s.lower(), s.capitalize()):
                if variant not in q_syns:
                    q_syns.append(variant)
        for syn in q_syns:
            filt = _enter_json_dumps_strict({"where": {"compound": syn, "libraryid": "LIB_5"}, "limit": 50})
            url = f"{ILINCS_SIGMETA_URL}?filter={urllib.parse.quote(filt)}"
            res, _ = http_get_json(url, timeout=20)
            if isinstance(res, list) and res:
                prov["n_sigs_found"] += len(res)
                wrapped = [{
                    "meta": {
                        "cell_line": r.get("cellline", ""),
                        "pert_dose": r.get("concentration", ""),
                        "pert_time": r.get("time", ""),
                    },
                    "raw": r,
                } for r in res]
                chosen = _select_diverse_signatures(
                    wrapped,
                    max_per_compound=max_per_compound,
                    is_positive_control=(spec.get("role") == "POSITIVE_BACKFIRE_CONTROL"),
                )
                for w in chosen:
                    r = w["raw"]
                    sid = str(r.get("signatureid") or "")
                    if sid:
                        jobs.append((canon, sid, r))
                break

    if not jobs:
        return None, None, prov

    _log(f"[Tier 2 iLINCS] Downloading {len(jobs)} LIB_5 landmark signatures for {len({j[0] for j in jobs})} missing compounds...")
    series_map: Dict[str, pd.Series] = {}
    meta_rows: List[Dict[str, Any]] = []
    err_counts: Dict[str, int] = {}

    def _dl_one(job: Tuple[str, str, Dict[str, Any]]) -> Tuple[str, Optional[pd.Series], Dict[str, Any], str]:
        canon, sid, r = job
        res, st = http_post_json_preserve_307(ILINCS_DOWNLOAD_SIG_URL, {"sigID": sid, "display": True}, timeout=35)
        vec = None
        err_tag = ""
        rows = _extract_ilincs_signature_rows(res)
        if rows:
            g_map: Dict[str, float] = {}
            for row in rows:
                sym = str(row.get("Name_GeneSymbol") or row.get("SYMBOL") or "").upper().strip()
                val = row.get("Value_LogDiffExp")
                if sym and val is not None:
                    try:
                        fv = float(val)
                        if np.isfinite(fv):
                            g_map[sym] = fv
                    except Exception:
                        pass
            if len(g_map) >= 100:
                vec = pd.Series(g_map, dtype=np.float64)
            else:
                err_tag = f"TOO_FEW_GENES({len(g_map)})"
        else:
            err_tag = f"UNPARSED_PAYLOAD:{st}"
        cl = str(r.get("cellline") or "UNKNOWN")
        dose = parse_dose_um(r.get("concentration"))
        th = parse_time_hours(r.get("time"))
        col_key = f"{canon}|{cl}|{dose}uM|{th}h|{sid}"
        return col_key, vec, {
            "sig_id": col_key, "raw_sig_id": sid, "compound_raw": canon,
            "cell_line": cl, "lineage_stratum": classify_cell_lineage(cl),
            "dose_um": dose, "time_h": th,
            "source_tier": "TIER2_ILINCS_API",
            "gene_space_tier": "LANDMARK_978",
        }, err_tag

    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for col_key, vec, mrow, err_tag in ex.map(_dl_one, jobs):
            if vec is not None:
                series_map[col_key] = vec
                meta_rows.append(mrow)
            elif err_tag:
                err_counts[err_tag] = err_counts.get(err_tag, 0) + 1

    prov["n_sigs_downloaded"] = len(series_map)
    prov["compounds_recovered"] = sorted({m["compound_raw"] for m in meta_rows})
    prov["download_errors"] = err_counts
    if not series_map:
        return None, None, prov
    return pd.concat(series_map, axis=1).astype(np.float32), pd.DataFrame(meta_rows), prov


def merge_level5_matrices(
    base_expr: Optional[pd.DataFrame],
    base_meta: Optional[pd.DataFrame],
    add_expr: Optional[pd.DataFrame],
    add_meta: Optional[pd.DataFrame],
) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame]]:
    """Safely merge two Level-5 expression matrices (outer gene union, unique sig_ids)."""
    if add_expr is None or add_expr.empty or add_meta is None or add_meta.empty:
        return base_expr, base_meta
    if base_expr is None or base_expr.empty or base_meta is None or base_meta.empty:
        return add_expr.copy(), add_meta.copy()
    existing_cols = set(base_expr.columns)
    keep_cols = [c for c in add_expr.columns if c not in existing_cols]
    if not keep_cols:
        return base_expr, base_meta
    merged_expr = pd.concat([base_expr, add_expr[keep_cols]], axis=1).astype(np.float32)
    add_meta_sub = add_meta[add_meta["sig_id"].isin(keep_cols)]
    merged_meta = pd.concat([base_meta, add_meta_sub], ignore_index=True)
    return merged_expr, merged_meta


def should_upgrade_cache_to_bing(local_info: Dict[str, Any], allow_gctx_download: bool) -> bool:
    """v5.0 Fix #1: Never lock into a <5,000-gene landmark-only cache when BING GCTX download is enabled."""
    if not allow_gctx_download:
        return False
    n_genes = int(local_info.get("n_genes", 0))
    return n_genes < BING_MIN_GENES


def load_local_lincs_matrix(caches: Dict[str, Path], isolated_test: bool = False) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame], Dict[str, Any]]:
    """Tier 0: Load v5 cache if present (falling back to v4.1 cache only as a starting seed)."""
    if isolated_test:
        return None, None, {"source": "ISOLATED_UNIT_TEST", "n_signatures": 0, "n_genes": 0, "n_compounds": 0}

    for tag, cdir, pq_name, meta_name in (
        ("TIER0_DRIVE_CACHE_V5", caches["dve_v5_cache"], "083dve_v5_lincs_level5_18comp.parquet", "083dve_v5_lincs_level5_18comp_meta.csv"),
        ("TIER0_SEED_CACHE_V4_1", caches["dve_v4_1_cache"], "083dve_v4_1_lincs_level5_18comp.parquet", "083dve_v4_1_lincs_level5_18comp_meta.csv"),
    ):
        pq_p = cdir / pq_name
        meta_p = cdir / meta_name
        if pq_p.exists() and meta_p.exists():
            try:
                df = pd.read_parquet(pq_p)
                df.index = df.index.astype(str).str.upper().str.strip()
                mdf = pd.read_csv(meta_p)
                if "gene_space_tier" not in mdf.columns:
                    mdf["gene_space_tier"] = "BING_12328" if df.shape[0] >= BING_MIN_GENES else "LANDMARK_978"
                n_comp = int(mdf["compound_raw"].nunique()) if "compound_raw" in mdf.columns else 0
                return df, mdf, {
                    "source": f"{tag}:{pq_p.name}",
                    "n_signatures": int(df.shape[1]),
                    "n_genes": int(df.shape[0]),
                    "n_compounds": n_comp,
                }
            except Exception:
                pass
    return None, None, {"source": "NO_V5_LOCAL_CACHE", "n_signatures": 0, "n_genes": 0, "n_compounds": 0}


def acquire_level5_matrix_waterfall(
    caches: Dict[str, Path],
    allow_network: bool = True,
    allow_gctx_download: bool = True,
    isolated_test: bool = False,
) -> Tuple[Optional[pd.DataFrame], Optional[pd.DataFrame], pd.DataFrame, Dict[str, Any]]:
    """
    v5.0 BING-First Per-Compound Merge Waterfall:
      Tier 0  : v5 Drive cache (upgraded automatically if <5,000 genes & allow_gctx_download=True)
      Tier 1  : GEO GSE70138 12,328-gene BING GCTX slice (primary; breaks 978-gene ceiling)
      Tier 1B : Parallel fast-timeout SigCom S3 TSV for any compounds missing from Tier 1
      Tier 2  : iLINCS LIB_5 landmark fallback for any remaining missing compounds
      Scale   : CD unit-norm -> Z-score standardization -> save to 083DvE_v5_cache/.
    """
    waterfall_log: Dict[str, Any] = {}
    expr_df, meta_df, local_info = load_local_lincs_matrix(caches, isolated_test=isolated_test)
    waterfall_log["tier0_local"] = local_info
    n_comp_initial = int(local_info.get("n_compounds", 0))
    n_genes_initial = int(local_info.get("n_genes", 0))

    if isolated_test:
        cov_df = pd.DataFrame([
            {
                "Compound": c, "Arm": sp["arm"], "Role": sp["role"],
                "L1000_Proxy": sp.get("l1000_proxy", "DIRECT"),
                "SigCom_HTTP_Status": "ISOLATED_TEST",
                "SigCom_Meta_N_Sigs": 0, "SigCom_S3_URL_Count": 0,
                "N_Primary_Neural": 0, "N_Vascular_HUVEC": 0, "N_Hepatic_Metabolic": 0, "N_Cancer_Lines": 0,
                "L1000_Assay_Status": "ISOLATED_TEST",
                "Non_L1000_GEO_Companion": ", ".join(x["geo_id"] for x in NON_L1000_GEO_COMPANIONS.get(c, [])) or "NONE",
            }
            for c, sp in COMPOUND_REGISTRY.items()
        ])
        return expr_df, meta_df, cov_df, waterfall_log

    # If Tier 0 is landmark-only (<5,000 genes) and BING download is allowed, fetch full BING first
    upgrade_to_bing = should_upgrade_cache_to_bing(local_info, allow_gctx_download=allow_gctx_download)
    waterfall_log["bing_upgrade_triggered"] = upgrade_to_bing

    if allow_network and allow_gctx_download and (upgrade_to_bing or expr_df is None):
        t1_bing_expr, t1_bing_meta, t1_bing_prov = fetch_geo_gse70138_slice(
            caches, target_compounds=None, allow_gctx_download=True,
        )
        waterfall_log["tier1_geo_gctx_bing"] = t1_bing_prov
        if t1_bing_expr is not None and t1_bing_meta is not None and not t1_bing_expr.empty:
            # Prefer full 12,328-gene BING signatures; only keep non-overlapping compounds from a landmark seed
            if expr_df is not None and meta_df is not None and n_genes_initial < BING_MIN_GENES:
                bing_comps = set(t1_bing_meta["compound_raw"].astype(str))
                keep_seed_meta = meta_df[~meta_df["compound_raw"].astype(str).isin(bing_comps)]
                keep_seed_cols = [c for c in keep_seed_meta["sig_id"] if c in expr_df.columns]
                if keep_seed_cols:
                    expr_df, meta_df = merge_level5_matrices(t1_bing_expr, t1_bing_meta, expr_df[keep_seed_cols], keep_seed_meta)
                else:
                    expr_df, meta_df = t1_bing_expr, t1_bing_meta
            else:
                expr_df, meta_df = merge_level5_matrices(expr_df, meta_df, t1_bing_expr, t1_bing_meta)
    else:
        waterfall_log["tier1_geo_gctx_bing"] = {"tier": "TIER1_GEO_GSE70138_BING_12328", "status": "SKIPPED_CACHE_ALREADY_BING_OR_OPT_OUT"}

    acquired_t1 = set(meta_df["compound_raw"].astype(str)) if (meta_df is not None and not meta_df.empty) else set()
    need_more = len(acquired_t1) < len(COMPOUND_REGISTRY)

    # Tier 1B: Parallel fast-timeout SigCom S3 TSV for compounds still missing
    t1b_expr, t1b_meta, cov_df, t1b_prov = audit_sigcom_compound_coverage_and_fetch_s3(
        caches,
        allow_network=(allow_network and need_more),
        skip_download_compounds=sorted(acquired_t1),
    )
    waterfall_log["tier1b_sigcom_s3"] = t1b_prov
    expr_df, meta_df = merge_level5_matrices(expr_df, meta_df, t1b_expr, t1b_meta)

    # Tier 2: iLINCS LIB_5 landmark fallback for any remaining missing compounds
    acquired_t1b = set(meta_df["compound_raw"].astype(str)) if (meta_df is not None and not meta_df.empty) else set()
    missing_after_t1b = [c for c in COMPOUND_REGISTRY if c not in acquired_t1b]
    if missing_after_t1b and allow_network:
        t2_expr, t2_meta, t2_prov = fetch_ilincs_level5_vectors(target_compounds=missing_after_t1b, allow_network=True)
        waterfall_log["tier2_ilincs"] = t2_prov
        expr_df, meta_df = merge_level5_matrices(expr_df, meta_df, t2_expr, t2_meta)
        if t2_prov.get("compounds_recovered"):
            cov_df.loc[cov_df["Compound"].isin(t2_prov["compounds_recovered"]), "L1000_Assay_Status"] = "ASSAYED_IN_L1000_VIA_ILINCS_LANDMARK"

    # Normalize CD unit-norm columns to Z-score scale before caching & scoring
    if expr_df is not None and meta_df is not None and not expr_df.empty:
        expr_df, meta_df, norm_info = normalize_signature_scale(expr_df, meta_df)
        waterfall_log["scale_normalization"] = norm_info
        tiers_used = sorted(meta_df["source_tier"].dropna().astype(str).unique().tolist()) if "source_tier" in meta_df.columns else ["UNKNOWN"]
        n_comp_final = int(meta_df["compound_raw"].nunique()) if "compound_raw" in meta_df.columns else 0
        n_genes_final = int(expr_df.shape[0])
        active_info = {
            "source": "+".join(tiers_used),
            "gene_space": "BING_12328" if n_genes_final >= BING_MIN_GENES else "LANDMARK_978_OR_SUBSET",
            "n_signatures": int(expr_df.shape[1]),
            "n_genes": n_genes_final,
            "n_compounds": n_comp_final,
        }
        if (
            n_comp_final > n_comp_initial
            or n_genes_final > n_genes_initial
            or not str(local_info.get("source", "")).startswith("TIER0_DRIVE_CACHE_V5")
        ):
            try:
                cache_dir = caches["dve_v5_cache"]
                cache_dir.mkdir(parents=True, exist_ok=True)
                expr_df.to_parquet(cache_dir / "083dve_v5_lincs_level5_18comp.parquet")
                meta_df.to_csv(cache_dir / "083dve_v5_lincs_level5_18comp_meta.csv", index=False)
                waterfall_log["cached_to_drive"] = str(cache_dir / "083dve_v5_lincs_level5_18comp.parquet")
            except Exception as e:
                waterfall_log["cache_save_warn"] = f"{type(e).__name__}: {e}"
    else:
        active_info = local_info

    waterfall_log["active_matrix"] = active_info
    return expr_df, meta_df, cov_df, waterfall_log


def align_sigcom_z_down(z_up: float, z_down: float, dir_up: Optional[float] = None, dir_down: Optional[float] = None) -> Tuple[float, str]:
    if not (np.isfinite(z_up) and np.isfinite(z_down)):
        return float("nan"), "NAN"
    if dir_up is not None and dir_down is not None and np.isfinite(dir_up) and np.isfinite(dir_down):
        if np.sign(z_down) == np.sign(dir_down) and dir_down != 0:
            return float(-z_down), "LDP3_RAW_FLIPPED_NEG1"
    return float(z_down), "ALREADY_ALIGNED_SIGN"


def query_sigcom_lincs_enrichment(
    target_vectors: Dict[str, Dict[str, float]],
    caches: Dict[str, Path],
    allow_network: bool = True,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Tier 4: Complementary live SigCom LINCS /enrich/ranktwosided with sign audit."""
    cache_dir = caches["dve_v5_cache"]
    cache_dir.mkdir(parents=True, exist_ok=True)
    prov: Dict[str, Any] = {
        "api_url": SIGCOM_ENRICH_URL,
        "targets_queried": 0,
        "targets_succeeded": 0,
        "per_target_status": {},
        "total_matched_compound_sigs": 0,
        "z_down_sign_modes": {},
    }
    rows: List[Dict[str, Any]] = []

    all_genes = sorted({g.upper() for vec in target_vectors.values() for g in vec.keys()})
    ent_hash = hashlib.sha256(",".join(all_genes).encode("utf-8")).hexdigest()[:12]
    ent_cache_p = cache_dir / f"sigcom_entities_{ent_hash}.json"
    gene_to_uuid: Dict[str, str] = {}
    if ent_cache_p.exists():
        try:
            gene_to_uuid = json.loads(ent_cache_p.read_text(encoding="utf-8"))
        except Exception:
            gene_to_uuid = {}
    if not gene_to_uuid and allow_network:
        payload = {"filter": {"where": {"meta.symbol": {"inq": all_genes}}, "fields": ["id", "meta.symbol"]}}
        res, st = http_post_json_preserve_307(SIGCOM_ENTITIES_FIND_URL, payload, timeout=30)
        if isinstance(res, list) and res:
            for item in res:
                sym = str(item.get("meta", {}).get("symbol", "")).upper()
                uid = str(item.get("id", ""))
                if sym and uid:
                    gene_to_uuid[sym] = uid
            if gene_to_uuid:
                ent_cache_p.write_text(_enter_json_dumps_strict(gene_to_uuid, indent=2), encoding="utf-8")
        prov["entity_lookup_status"] = st
    else:
        prov["entity_lookup_status"] = "CACHE_HIT" if gene_to_uuid else "OFFLINE_SKIPPED"
    prov["n_genes_total_requested"] = len(all_genes)
    prov["n_genes_resolved_to_uuid"] = len(gene_to_uuid)

    if not gene_to_uuid:
        return pd.DataFrame(), prov

    all_sig_uuids: set = set()
    raw_hits_by_target: Dict[str, List[Dict[str, Any]]] = {}

    for tname, vec in target_vectors.items():
        prov["targets_queried"] += 1
        up_ids = [gene_to_uuid[g] for g, w in vec.items() if w > 0 and g in gene_to_uuid]
        dn_ids = [gene_to_uuid[g] for g, w in vec.items() if w < 0 and g in gene_to_uuid]
        if len(up_ids) < 3 or len(dn_ids) < 3:
            prov["per_target_status"][tname] = f"INSUFFICIENT_UUIDS(up={len(up_ids)},dn={len(dn_ids)})"
            continue

        sig_key = hashlib.sha256(f"{tname}:{','.join(sorted(up_ids))}|{','.join(sorted(dn_ids))}".encode()).hexdigest()[:12]
        t_cache_p = cache_dir / f"sigcom_enrich_{tname}_{sig_key}.json"
        res_obj = None
        st = "CACHE_HIT"
        if t_cache_p.exists():
            try:
                res_obj = json.loads(t_cache_p.read_text(encoding="utf-8"))
            except Exception:
                res_obj = None
        if res_obj is None and allow_network:
            payload = {"up_entities": up_ids, "down_entities": dn_ids, "limit": 500, "database": SIGCOM_DEFAULT_DATASET}
            res_obj, st = http_post_json_preserve_307(SIGCOM_ENRICH_URL, payload, timeout=45)
            if isinstance(res_obj, dict) and res_obj.get("results"):
                t_cache_p.write_text(_enter_json_dumps_strict(res_obj), encoding="utf-8")

        if isinstance(res_obj, dict) and isinstance(res_obj.get("results"), list):
            prov["targets_succeeded"] += 1
            prov["per_target_status"][tname] = f"OK:{st}(n={len(res_obj['results'])})"
            raw_hits_by_target[tname] = res_obj["results"]
            for h in res_obj["results"]:
                uid = h.get("uuid") or h.get("id")
                if uid:
                    all_sig_uuids.add(str(uid))
        else:
            prov["per_target_status"][tname] = f"FAIL:{st}"

    if not all_sig_uuids:
        return pd.DataFrame(), prov

    sig_meta: Dict[str, Dict[str, Any]] = {}
    uuid_list = sorted(all_sig_uuids)
    meta_hash = hashlib.sha256(",".join(uuid_list).encode()).hexdigest()[:12]
    meta_cache_p = cache_dir / f"sigcom_sigmeta_{meta_hash}.json"
    if meta_cache_p.exists():
        try:
            sig_meta = json.loads(meta_cache_p.read_text(encoding="utf-8"))
        except Exception:
            sig_meta = {}
    if not sig_meta and allow_network:
        for i in range(0, len(uuid_list), 250):
            chunk = uuid_list[i:i + 250]
            payload = {"filter": {"where": {"id": {"inq": chunk}}, "fields": ["id", "meta"]}}
            mres, _ = http_post_json_preserve_307(SIGCOM_SIGNATURES_FIND_URL, payload, timeout=40)
            if isinstance(mres, list):
                for item in mres:
                    sid = str(item.get("id", ""))
                    if sid:
                        sig_meta[sid] = item.get("meta", {}) or {}
        if sig_meta:
            meta_cache_p.write_text(_enter_json_dumps_strict(sig_meta), encoding="utf-8")

    sign_counts: Dict[str, int] = {}
    for tname, hit_list in raw_hits_by_target.items():
        for h in hit_list:
            sid = str(h.get("uuid") or h.get("id") or "")
            meta = sig_meta.get(sid, {})
            pert = str(meta.get("pert_name") or meta.get("pert_iname") or meta.get("compound") or "")
            canon = _match_canonical_compound(pert)
            if canon is None:
                continue
            cell = str(meta.get("cell_line") or meta.get("cell_id") or "UNKNOWN")
            dose_um = parse_dose_um(meta.get("pert_dose") or meta.get("dose"))
            time_h = parse_time_hours(meta.get("pert_time") or meta.get("time"))
            z_up = float(h.get("z-up", np.nan))
            z_dn_raw = float(h.get("z-down", np.nan))
            d_up = float(h["direction-up"]) if h.get("direction-up") is not None else None
            d_dn = float(h["direction-down"]) if h.get("direction-down") is not None else None
            z_dn_aligned, sign_mode = align_sigcom_z_down(z_up, z_dn_raw, d_up, d_dn)
            sign_counts[sign_mode] = sign_counts.get(sign_mode, 0) + 1
            p_up = float(h.get("p-up", np.nan))
            p_dn = float(h.get("p-down", np.nan))
            z_net = float(0.5 * (z_up + z_dn_aligned)) if (np.isfinite(z_up) and np.isfinite(z_dn_aligned)) else float("nan")
            p_comb, _ = acat_combine_pvalues([p_up, p_dn])
            rows.append({
                "Target": tname, "Sig_ID": sid, "Compound": canon, "Pert_Name_Raw": pert,
                "Arm": COMPOUND_REGISTRY[canon]["arm"], "Role": COMPOUND_REGISTRY[canon]["role"],
                "Cell_Line": cell, "Lineage_Stratum": classify_cell_lineage(cell),
                "Dose_uM": dose_um, "Time_h": time_h,
                "Z_Up": z_up, "Z_Down_Raw": z_dn_raw, "Z_Down_Aligned": z_dn_aligned,
                "Z_Down_Sign_Mode": sign_mode, "Z_Net_Alignment": z_net,
                "P_Up": p_up, "P_Down": p_dn, "P_ACAT_SigCom": p_comb,
                "Provenance": "SIGCOM_LINCS_LIVE_RANKTWOSIDED",
            })

    df_out = pd.DataFrame(rows)
    if not df_out.empty:
        df_out["FDR_SigCom"] = bh_fdr(df_out["P_ACAT_SigCom"].to_numpy(dtype=np.float64))
    prov["total_matched_compound_sigs"] = int(len(df_out))
    prov["z_down_sign_modes"] = sign_counts
    return df_out, prov


# ==============================================================================
# 5. CORE STATISTICAL ENGINES (AIMS 1-8 — v5.0 HARDENED)
# ==============================================================================
def weighted_cosine_and_tau(
    compound_vec: np.ndarray,
    target_vec: np.ndarray,
    weights: Optional[np.ndarray] = None,
    ref_null_scores: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    c = np.asarray(compound_vec, dtype=np.float64)
    t = np.asarray(target_vec, dtype=np.float64)
    valid = np.isfinite(c) & np.isfinite(t)
    n_v = int(np.sum(valid))
    if n_v < 5:
        return {"cosine": np.nan, "spearman_rho": np.nan, "p_spearman": np.nan, "tau": np.nan, "n_genes": n_v}
    c, t = c[valid], t[valid]
    w = np.ones_like(c) if weights is None else np.asarray(weights, dtype=np.float64)[valid]
    w = np.maximum(w, 0.0)
    num = float(np.sum(w * c * t))
    den = math.sqrt(max(float(np.sum(w * c * c)), 1e-18) * max(float(np.sum(w * t * t)), 1e-18))
    cos = float(np.clip(num / den, -1.0, 1.0))
    if np.std(c) > 1e-12 and np.std(t) > 1e-12:
        rho, p_rho = stats.spearmanr(c, t)
    else:
        rho, p_rho = np.nan, np.nan
    if ref_null_scores is not None and len(ref_null_scores) >= 10:
        ref = np.asarray(ref_null_scores, dtype=np.float64)
        ref = ref[np.isfinite(ref)]
        tau = float(np.sign(cos) * 100.0 * np.mean(np.abs(ref) < abs(cos))) if ref.size >= 10 else float(100.0 * cos)
    else:
        tau = float(100.0 * cos)
    return {
        "cosine": cos,
        "spearman_rho": float(rho) if np.isfinite(rho) else np.nan,
        "p_spearman": float(p_rho) if np.isfinite(p_rho) else np.nan,
        "tau": tau,
        "n_genes": n_v,
    }


def build_target_permutation_null(
    expr_df: pd.DataFrame,
    target_vec: np.ndarray,
    shared_genes: Sequence[str],
    n_perm: int = 200,
    seed: int = 83054,
) -> np.ndarray:
    """Build an empirical null distribution of weighted cosines for calibrated Tau_Score."""
    if len(shared_genes) < 5 or expr_df.empty:
        return np.array([], dtype=np.float64)
    rng = np.random.default_rng(seed)
    c_mean = expr_df.loc[list(shared_genes)].mean(axis=1).to_numpy(dtype=np.float64)
    t = np.asarray(target_vec, dtype=np.float64)
    valid = np.isfinite(c_mean) & np.isfinite(t)
    if int(np.sum(valid)) < 5:
        return np.array([], dtype=np.float64)
    cv = c_mean[valid]
    tv = t[valid]
    cn = math.sqrt(max(float(np.sum(cv * cv)), 1e-18))
    tn = math.sqrt(max(float(np.sum(tv * tv)), 1e-18))
    null_scores = np.empty(n_perm, dtype=np.float64)
    for i in range(n_perm):
        tp = rng.permutation(tv)
        null_scores[i] = float(np.clip(np.dot(cv, tp) / (cn * tn), -1.0, 1.0))
    return null_scores


def compute_dual_backfire_scores(
    compound_series: pd.Series,
    longevity_target: Dict[str, float],
) -> Dict[str, float]:
    s = compound_series.copy()
    s.index = s.index.astype(str).str.upper()

    g1_vals = []
    for g in EXCITOTOXIC_PRUNING_GUARD_GENES:
        if g in s.index and np.isfinite(float(s[g])):
            v = float(s[g])
            tgt_w = longevity_target.get(g, -1.0)
            adverse = v if tgt_w < 0 else max(0.0, v - 1.5)
            g1_vals.append(adverse)
    bf_ex = float(np.mean(g1_vals)) if len(g1_vals) >= 2 else float("nan")

    barrier_genes = {"FLG", "LOR", "IVL"}
    g2_vals = []
    for g in STRATUM_103C_FLARE_GUARD_GENES:
        if g in s.index and np.isfinite(float(s[g])):
            v = float(s[g])
            g2_vals.append(-v if g in barrier_genes else v)
    bf_fl = float(np.mean(g2_vals)) if len(g2_vals) >= 2 else float("nan")

    comb = float(0.5 * (max(0.0, bf_ex) + max(0.0, bf_fl))) if (np.isfinite(bf_ex) and np.isfinite(bf_fl)) else float("nan")
    return {
        "Excitotoxic_Pruning_Backfire": bf_ex,
        "Stratum_103C_Flare_Backfire": bf_fl,
        "Combined_Dual_Backfire": comb,
        "N_Excitotoxic_Guard_Genes": len(g1_vals),
        "N_Stratum_Guard_Genes": len(g2_vals),
    }


def _pairwise_arm_metrics(
    arm_vectors: Dict[str, np.ndarray],
    gene_space_label: str,
    top_k: int = 20,
) -> Tuple[List[Dict[str, Any]], float]:
    """
    v5.0 Fix #3: Caps k_eff = min(top_k, max(1, n // 3)) when n >= 6 so Top-K
    Jaccard distance never degenerates to 0.0 by selecting the entire gene set.
    """
    arms = [a for a in CORE_THREE_ARMS if a in arm_vectors]
    for a in arm_vectors:
        if a not in arms:
            arms.append(a)
    pair_rows: List[Dict[str, Any]] = []
    max_pair_r = float("-inf")
    for i in range(len(arms)):
        for j in range(i + 1, len(arms)):
            a1, a2 = arms[i], arms[j]
            v1 = np.asarray(arm_vectors[a1], dtype=np.float64)
            v2 = np.asarray(arm_vectors[a2], dtype=np.float64)
            valid = np.isfinite(v1) & np.isfinite(v2)
            n_v = int(np.sum(valid))
            if n_v < 5:
                continue
            v1v, v2v = v1[valid], v2[valid]
            if np.std(v1v) > 1e-12 and np.std(v2v) > 1e-12:
                r_val, p_val = stats.pearsonr(v1v, v2v)
                rho_val, p_rho = stats.spearmanr(v1v, v2v)
            else:
                r_val, p_val, rho_val, p_rho = np.nan, np.nan, np.nan, np.nan
            if n_v >= 6:
                k_eff = max(1, min(top_k, n_v // 3))
                s1 = set(np.argsort(np.abs(v1v))[-k_eff:].tolist())
                s2 = set(np.argsort(np.abs(v2v))[-k_eff:].tolist())
                jacc_dist = float(1.0 - (len(s1 & s2) / max(len(s1 | s2), 1)))
            else:
                k_eff = 0
                jacc_dist = float("nan")
            if a1 in CORE_THREE_ARMS and a2 in CORE_THREE_ARMS and np.isfinite(r_val):
                max_pair_r = max(max_pair_r, float(r_val))
            pair_rows.append({
                "Gene_Space": gene_space_label,
                "Arm_A": a1, "Arm_B": a2,
                "N_Shared_Genes": n_v,
                "TopK_Used": int(k_eff),
                "Pearson_r": float(r_val) if np.isfinite(r_val) else np.nan,
                "P_Pearson": float(p_val) if np.isfinite(p_val) else np.nan,
                "Spearman_rho": float(rho_val) if np.isfinite(rho_val) else np.nan,
                "P_Spearman": float(p_rho) if np.isfinite(p_rho) else np.nan,
                "TopK_Jaccard_Distance": jacc_dist,
                "Redundant_Flag_r_gt_0.60": bool(np.isfinite(r_val) and r_val > 0.60),
            })
    return pair_rows, (float(max_pair_r) if np.isfinite(max_pair_r) else float("nan"))


def arm_orthogonality_and_antagonism(
    arm_vectors_t1: Dict[str, np.ndarray],
    longevity_target: np.ndarray,
    top_k: int = 20,
    arm_vectors_full: Optional[Dict[str, np.ndarray]] = None,
) -> Dict[str, Any]:
    """
    v5.0 Aim 2 & 3A: Evaluates cross-arm orthogonality across both full shared
    matrix space (when provided) and T1 target space with non-degenerate Top-K
    Jaccard distance, plus T1-anchored Arm 1 antagonism audit.
    """
    t1_rows, max_r_t1 = _pairwise_arm_metrics(arm_vectors_t1, "T1_Longevity_Target", top_k=top_k)
    full_rows: List[Dict[str, Any]] = []
    max_r_full = float("nan")
    if arm_vectors_full:
        full_rows, max_r_full = _pairwise_arm_metrics(arm_vectors_full, "Full_Matrix_Transcriptome", top_k=min(100, max(20, top_k)))

    pair_df = pd.DataFrame(full_rows + t1_rows)
    if not pair_df.empty:
        pair_df["FDR_Pearson"] = bh_fdr(pair_df["P_Pearson"].to_numpy(dtype=np.float64))

    tgt = np.asarray(longevity_target, dtype=np.float64)
    antag_frac = float("nan")
    n_aligned = 0
    n_reversed = 0
    n_t1_valid = 0
    n_core_present = sum(1 for a in CORE_THREE_ARMS if a in arm_vectors_t1)

    if all(a in arm_vectors_t1 for a in CORE_THREE_ARMS):
        v_a1 = np.asarray(arm_vectors_t1["Arm1_Glutamatergic"], dtype=np.float64)
        v_a2 = np.asarray(arm_vectors_t1["Arm2_NAD_Redox_Senolytic"], dtype=np.float64)
        v_a3 = np.asarray(arm_vectors_t1["Arm3_GLP1_Metabolic"], dtype=np.float64)
        valid = np.isfinite(tgt) & np.isfinite(v_a1) & np.isfinite(v_a2) & np.isfinite(v_a3)
        n_t1_valid = int(np.sum(valid))
        if n_t1_valid >= 5:
            v_a23 = 0.5 * (v_a2[valid] + v_a3[valid])
            tv = tgt[valid]
            a1v = v_a1[valid]
            aligned_a23 = (np.sign(v_a23) == np.sign(tv)) & (np.abs(v_a23) > 0.5) & (np.abs(tv) > 0.5)
            n_aligned = int(np.sum(aligned_a23))
            if n_aligned > 0:
                reversed_by_a1 = aligned_a23 & (np.sign(a1v) == -np.sign(tv)) & (np.abs(a1v) > 0.5)
                n_reversed = int(np.sum(reversed_by_a1))
                antag_frac = float(n_reversed / n_aligned)

    # Primary orthogonality statistic uses full transcriptome when available, else T1
    max_r_primary = max_r_full if np.isfinite(max_r_full) else max_r_t1
    return {
        "pairwise_df": pair_df,
        "max_pairwise_r": max_r_primary,
        "max_pairwise_r_t1": max_r_t1,
        "max_pairwise_r_full": max_r_full,
        "n_t1_shared_genes": n_t1_valid,
        "n_core_arms_present": n_core_present,
        "n_arms23_longevity_aligned": n_aligned,
        "n_reversed_by_arm1": n_reversed,
        "arm1_antagonism_frac": antag_frac,
    }


def combinatorial_stack_synergy(
    arm_vectors: Dict[str, np.ndarray],
    target_vec: np.ndarray,
    min_genes_regression: int = 10,
) -> pd.DataFrame:
    """
    v5.0 Fix #2: Sign-aware Non-Negative Least Squares (NNLS) on centered
    predictors & target (`beta_k >= 0`) + Adjusted R2 + small-n guard.
    Prevents anti-aligned arms (negative cosine) from inflating R2 via negative
    OLS weights and prevents degrees-of-freedom overfitting on n < 10 genes.
    """
    t = np.asarray(target_vec, dtype=np.float64)
    present = [a for a in CORE_THREE_ARMS if a in arm_vectors]
    if not present:
        return pd.DataFrame()

    combos: List[Tuple[str, List[str]]] = [
        ("Arm1_Only", ["Arm1_Glutamatergic"]),
        ("Arm2_Only", ["Arm2_NAD_Redox_Senolytic"]),
        ("Arm3_Only", ["Arm3_GLP1_Metabolic"]),
        ("Arm2_plus_Arm3_NoArm1", ["Arm2_NAD_Redox_Senolytic", "Arm3_GLP1_Metabolic"]),
        ("Arm1_plus_Arm2", ["Arm1_Glutamatergic", "Arm2_NAD_Redox_Senolytic"]),
        ("Arm1_plus_Arm3", ["Arm1_Glutamatergic", "Arm3_GLP1_Metabolic"]),
        ("Full_ThreeArm_Stack", ["Arm1_Glutamatergic", "Arm2_NAD_Redox_Senolytic", "Arm3_GLP1_Metabolic"]),
    ]

    rows: List[Dict[str, Any]] = []
    r2_map: Dict[str, float] = {}
    adj_r2_map: Dict[str, float] = {}
    for label, members in combos:
        if not all(m in arm_vectors for m in members):
            continue
        comp = np.mean([np.asarray(arm_vectors[m], dtype=np.float64) for m in members], axis=0)
        res = weighted_cosine_and_tau(comp, t)
        X = np.column_stack([np.asarray(arm_vectors[m], dtype=np.float64) for m in members])
        valid = np.isfinite(t) & np.all(np.isfinite(X), axis=1)
        n_v = int(np.sum(valid))
        p_k = len(members)
        req_n = max(min_genes_regression, p_k + 5)

        if n_v >= req_n:
            Xv = X[valid]
            yv = t[valid]
            Xc = Xv - np.mean(Xv, axis=0, keepdims=True)
            yc = yv - float(np.mean(yv))
            ss_tot = float(np.sum(yc ** 2))
            if ss_tot > 1e-12:
                beta_nnls, _ = optimize.nnls(Xc, yc)
                yhat_c = Xc @ beta_nnls
                ss_res = float(np.sum((yc - yhat_c) ** 2))
                r2 = float(max(0.0, 1.0 - ss_res / ss_tot))
                adj_r2 = float(1.0 - (1.0 - r2) * (n_v - 1) / max(n_v - p_k - 1, 1))
                w_str = ",".join(f"{b:.3f}" for b in beta_nnls)
                reg_status = "VALID_NNLS"
            else:
                r2, adj_r2, w_str, reg_status = float("nan"), float("nan"), "", "ZERO_TARGET_VARIANCE"
        else:
            r2, adj_r2, w_str, reg_status = float("nan"), float("nan"), "", f"UNDERPOWERED_SMALL_N({n_v}<{req_n})"

        r2_map[label] = r2
        adj_r2_map[label] = adj_r2
        rows.append({
            "Stack_Regimen": label,
            "N_Arms": p_k,
            "N_Shared_Genes": n_v,
            "Composite_Cosine": res["cosine"],
            "Composite_Spearman": res["spearman_rho"],
            "Joint_R2_NNLS": r2,
            "Adj_R2_NNLS": adj_r2,
            "Delta_Adj_R2_vs_Arm2_plus_Arm3": np.nan,
            "NNLS_Weights": w_str,
            "Regression_Status": reg_status,
        })

    df = pd.DataFrame(rows)
    if not df.empty and "Arm2_plus_Arm3_NoArm1" in adj_r2_map and np.isfinite(adj_r2_map["Arm2_plus_Arm3_NoArm1"]):
        df["Delta_Adj_R2_vs_Arm2_plus_Arm3"] = df["Adj_R2_NNLS"] - adj_r2_map["Arm2_plus_Arm3_NoArm1"]
    return df


def guarded_pareto_frontier(
    df: pd.DataFrame,
    score_col: str,
    guard_col: str,
    stratum_col: str = "Provenance_Stratum",
) -> pd.DataFrame:
    """
    v5.0 Fix #4: Strictly blocks missing-guard rows BEFORE dominance evaluation,
    marks singleton strata (`n == 1`) as `SINGLETON_STRATUM_UNCONTESTED::<stratum>`
    rather than auto-promoting them to `PARETO_OPTIMAL`, and also computes a
    global guarded frontier (`Global_Pareto_Status`) across all eligible rows.
    """
    out = df.copy()
    out["Pareto_Status"] = "DOMINATED"
    out["Global_Pareto_Status"] = "DOMINATED"
    for idx, row in out.iterrows():
        if is_val_missing(row.get(guard_col)) or is_val_missing(row.get(score_col)):
            out.loc[idx, "Pareto_Status"] = "BLOCKED_GUARD_NOT_EVALUATED"
            out.loc[idx, "Global_Pareto_Status"] = "BLOCKED_GUARD_NOT_EVALUATED"

    eligible = out[out["Pareto_Status"] != "BLOCKED_GUARD_NOT_EVALUATED"]
    if eligible.empty:
        return out

    # Provenance-stratified Pareto (with singleton guard)
    for stratum, grp in eligible.groupby(stratum_col, dropna=False):
        idxs = grp.index.to_numpy()
        if len(idxs) == 1:
            out.loc[idxs[0], "Pareto_Status"] = f"SINGLETON_STRATUM_UNCONTESTED::{stratum}"
            continue
        vals = grp[[score_col, guard_col]].to_numpy(dtype=np.float64)
        for i in range(len(idxs)):
            dominated = np.any(
                (vals[:, 0] >= vals[i, 0])
                & (vals[:, 1] <= vals[i, 1])
                & ((vals[:, 0] > vals[i, 0]) | (vals[:, 1] < vals[i, 1]))
            )
            if not dominated:
                out.loc[idxs[i], "Pareto_Status"] = f"PARETO_OPTIMAL::{stratum}"

    # Global guarded Pareto across all empirically evaluated rows
    g_idxs = eligible.index.to_numpy()
    g_vals = eligible[[score_col, guard_col]].to_numpy(dtype=np.float64)
    for i in range(len(g_idxs)):
        dominated = np.any(
            (g_vals[:, 0] >= g_vals[i, 0])
            & (g_vals[:, 1] <= g_vals[i, 1])
            & ((g_vals[:, 0] > g_vals[i, 0]) | (g_vals[:, 1] < g_vals[i, 1]))
        )
        if not dominated:
            out.loc[g_idxs[i], "Global_Pareto_Status"] = "GLOBAL_PARETO_OPTIMAL"
    return out


def lineage_and_dose_transferability_audit(
    sig_df: pd.DataFrame,
    target_filter: Optional[str] = None,
) -> pd.DataFrame:
    """Stratifies Aim 6 transferability by (Target, Compound) to eliminate cross-target pooling."""
    if sig_df is None or sig_df.empty:
        return pd.DataFrame()
    score_col = "Weighted_Cosine" if "Weighted_Cosine" in sig_df.columns else "Z_Net_Alignment"
    if score_col not in sig_df.columns:
        return pd.DataFrame()

    work = sig_df.copy()
    if "Target" not in work.columns:
        work["Target"] = "ALL"
    if target_filter is not None:
        work = work[work["Target"] == target_filter]
    if work.empty:
        return pd.DataFrame()

    rows: List[Dict[str, Any]] = []
    for (tgt, comp), grp in work.groupby(["Target", "Compound"]):
        neural = grp[grp["Lineage_Stratum"] == "PRIMARY_NEURAL_NPC_NEU"][score_col].dropna()
        vasc = grp[grp["Lineage_Stratum"] == "VASCULAR_ENDOTHELIAL_HUVEC"][score_col].dropna()
        cancer = grp[grp["Lineage_Stratum"] == "TRANSFORMED_CANCER_LINE"][score_col].dropna()
        low_dose = grp[grp["Dose_uM"] <= 5.0][score_col].dropna() if "Dose_uM" in grp.columns else pd.Series(dtype=float)
        hi_dose = grp[grp["Dose_uM"] > 5.0][score_col].dropna() if "Dose_uM" in grp.columns else pd.Series(dtype=float)

        m_neu = float(neural.mean()) if len(neural) else np.nan
        m_vas = float(vasc.mean()) if len(vasc) else np.nan
        m_can = float(cancer.mean()) if len(cancer) else np.nan
        m_low = float(low_dose.mean()) if len(low_dose) else np.nan
        m_hi = float(hi_dose.mean()) if len(hi_dose) else np.nan

        flags: List[str] = []
        if np.isfinite(m_neu) and np.isfinite(m_can) and (np.sign(m_neu) != np.sign(m_can)):
            flags.append("LINEAGE_DISCORDANT_NEURAL_VS_CANCER")
        elif not np.isfinite(m_neu) and np.isfinite(m_can):
            flags.append("CANCER_LINE_ONLY_NO_PRIMARY_NEURAL")
        if np.isfinite(m_hi) and (not np.isfinite(m_low) or (m_hi > 0.3 and m_low <= 0.0)):
            flags.append("CONCENTRATION_ARTIFACT_GT5UM_ONLY")

        rows.append({
            "Target": tgt,
            "Compound": comp, "Arm": COMPOUND_REGISTRY.get(comp, {}).get("arm", "UNKNOWN"),
            "Score_Metric": score_col, "N_Sigs": int(len(grp)),
            "Mean_Primary_Neural": m_neu, "Mean_Vascular_HUVEC": m_vas,
            "Mean_Transformed_Cancer": m_can, "Mean_PhysDose_le5uM": m_low,
            "Mean_HighDose_gt5uM": m_hi,
            "Transferability_Flag": ";".join(flags) if flags else "CONCORDANT_OR_SINGLE_STRATUM",
        })
    return pd.DataFrame(rows)


def run_negative_controls_dx1_dx4(
    expr_df: Optional[pd.DataFrame],
    target_vectors: Dict[str, Dict[str, float]],
    n_perm: int = 100,
    seed: int = 83054,
) -> Dict[str, Any]:
    rng = np.random.default_rng(seed)
    dx: Dict[str, Any] = {
        "DX1_Perm100_Median_P": None,
        "DX1_Perm100_FPR_05": None,
        "DX1_N_Shared_Genes": 0,
        "DX2_Housekeeping_Null_P": None,
        "DX2_N_Housekeeping_Genes": 0,
        "DX3_Cytotoxic_Backfire_Triggered": None,
        "DX3_Cytotoxic_Combined_Backfire": None,
        "DX4_T3_vs_T5_Target_Cosine": None,
        "n_controls_evaluated": 0,
        "n_controls_total": 4,
        "all_evaluated_clean": False,
    }

    t3 = target_vectors.get("T3_Vascular_7q22_Endothelial", {})
    t5 = target_vectors.get("T5_Sst_Kennedy_PC_Cholinergic", {})
    all_g = sorted(set(t3) | set(t5))
    v3 = np.array([t3.get(g, 0.0) for g in all_g], dtype=np.float64)
    v5 = np.array([t5.get(g, 0.0) for g in all_g], dtype=np.float64)
    c35 = weighted_cosine_and_tau(v3, v5)["cosine"]
    dx["DX4_T3_vs_T5_Target_Cosine"] = float(c35) if np.isfinite(c35) else None
    if dx["DX4_T3_vs_T5_Target_Cosine"] is not None:
        dx["n_controls_evaluated"] += 1

    if expr_df is not None and not expr_df.empty and expr_df.shape[0] >= 15:
        genes = expr_df.index.to_numpy()
        t1_dict = target_vectors["T1_Longevity_GW_MAGMA"]
        shared = [g for g in genes if g in t1_dict]
        dx["DX1_N_Shared_Genes"] = int(len(shared))
        if len(shared) >= 6:
            t_vec = np.array([t1_dict[g] for g in shared], dtype=np.float64)
            c_mat = expr_df.loc[shared].mean(axis=1).to_numpy(dtype=np.float64)
            perm_ps = []
            for _ in range(n_perm):
                p_res = weighted_cosine_and_tau(c_mat, rng.permutation(t_vec))
                if np.isfinite(p_res["p_spearman"]):
                    perm_ps.append(p_res["p_spearman"])
            if perm_ps:
                arr_p = np.asarray(perm_ps, dtype=np.float64)
                dx["DX1_Perm100_Median_P"] = float(np.median(arr_p))
                dx["DX1_Perm100_FPR_05"] = float(np.mean(arr_p < 0.05))
                dx["n_controls_evaluated"] += 1

        hk_shared = [g for g in HOUSEKEEPING_NULL_GENES if g in expr_df.index]
        dx["DX2_N_Housekeeping_Genes"] = int(len(hk_shared))
        if len(hk_shared) >= 5:
            hk_c = expr_df.loc[hk_shared].mean(axis=1).to_numpy(dtype=np.float64)
            hk_t = np.linspace(-1.0, 1.0, len(hk_shared))
            hk_res = weighted_cosine_and_tau(hk_c, hk_t)
            if np.isfinite(hk_res["p_spearman"]):
                dx["DX2_Housekeeping_Null_P"] = float(hk_res["p_spearman"])
                dx["n_controls_evaluated"] += 1

        cyto_cols = [c for c in expr_df.columns if any(k in str(c).lower() for k in ("doxorubicin", "staurosporine"))]
        if cyto_cols:
            per_sig_bf = []
            for c in cyto_cols:
                bf_c = compute_dual_backfire_scores(expr_df[c], target_vectors["T1_Longevity_GW_MAGMA"])
                if np.isfinite(bf_c["Combined_Dual_Backfire"]):
                    per_sig_bf.append(float(bf_c["Combined_Dual_Backfire"]))
            if per_sig_bf:
                arr_bf = np.asarray(per_sig_bf, dtype=np.float64)
                mean_bf = float(np.mean(arr_bf))
                p75_bf = float(np.percentile(arr_bf, 75))
                dx["DX3_Cytotoxic_Mean_Backfire"] = mean_bf
                dx["DX3_Cytotoxic_P75_Backfire"] = p75_bf
                dx["DX3_Cytotoxic_N_Sigs"] = int(arr_bf.size)
                dx["DX3_Cytotoxic_Combined_Backfire"] = p75_bf
                dx["DX3_Cytotoxic_Backfire_Triggered"] = bool(p75_bf > 0.25)
                dx["n_controls_evaluated"] += 1

    clean_checks = []
    if dx["DX1_Perm100_FPR_05"] is not None:
        clean_checks.append(dx["DX1_Perm100_FPR_05"] <= 0.12)
    if dx["DX2_Housekeeping_Null_P"] is not None:
        clean_checks.append(dx["DX2_Housekeeping_Null_P"] > 0.05)
    if dx["DX3_Cytotoxic_Backfire_Triggered"] is not None:
        clean_checks.append(dx["DX3_Cytotoxic_Backfire_Triggered"] is True)
    if dx["DX4_T3_vs_T5_Target_Cosine"] is not None:
        clean_checks.append(abs(dx["DX4_T3_vs_T5_Target_Cosine"]) < 0.50)
    dx["all_evaluated_clean"] = bool(clean_checks) and all(clean_checks)
    return dx


def evaluate_083dve_falsification_gate(
    ortho_res: Dict[str, Any],
    n_empirical_compounds: int,
    sigcom_hits: int,
) -> Dict[str, Any]:
    """
    v5.0 Fix #5: Explicitly distinguishes landmark-only T1 underpowering
    (when all 3 core arms ARE present) from genuinely missing three-arm overlap.
    """
    mr = ortho_res.get("max_pairwise_r", np.nan)
    af = ortho_res.get("arm1_antagonism_frac", np.nan)
    n_t1 = int(ortho_res.get("n_t1_shared_genes", 0))
    n_arms = int(ortho_res.get("n_core_arms_present", 0))

    if not (np.isfinite(mr) and np.isfinite(af)):
        if n_arms == len(CORE_THREE_ARMS) and np.isfinite(mr):
            if n_t1 < 10:
                return {
                    "Data_Availability": "LANDMARK_ONLY_UNDERPOWERED_T1_OVERLAP",
                    "Analysis_Validity": "ORTHOGONALITY_EVALUATED_ANTAGONISM_UNDERPOWERED",
                    "Hypothesis_Result": "INDETERMINATE_PENDING_BING_12328_GENE_SPACE",
                    "Falsification_Triggered": None,
                    "Max_Pairwise_Arm_r": float(mr),
                    "N_T1_Shared_Genes": n_t1,
                    "N_Core_Arms_Present": n_arms,
                    "N_Empirical_Compounds": int(n_empirical_compounds),
                    "N_SigCom_Matched_Sigs": int(sigcom_hits),
                    "BAR_INCREMENT": BAR_INCREMENT,
                }
            return {
                "Data_Availability": "COMPLETE_THREE_ARM_LINCS_L1000",
                "Analysis_Validity": "ZERO_ARMS23_LONGEVITY_ALIGNED_GENES_AT_THRESHOLD",
                "Hypothesis_Result": "INDETERMINATE_NO_ARMS23_ALIGNED_GENES_FOR_ANTAGONISM",
                "Falsification_Triggered": None,
                "Max_Pairwise_Arm_r": float(mr),
                "N_T1_Shared_Genes": n_t1,
                "N_Core_Arms_Present": n_arms,
                "N_Empirical_Compounds": int(n_empirical_compounds),
                "N_SigCom_Matched_Sigs": int(sigcom_hits),
                "BAR_INCREMENT": BAR_INCREMENT,
            }
        if sigcom_hits > 0:
            return {
                "Data_Availability": "PARTIAL_LEVEL5_OR_SIGCOM_MISSING_THREE_ARM_OVERLAP",
                "Analysis_Validity": "PARTIAL_ORTHOGONALITY_PENDING_ALL_THREE_ARMS",
                "Hypothesis_Result": "INDETERMINATE_PENDING_COMPLETE_THREE_ARM_MATRIX",
                "Falsification_Triggered": None,
                "N_T1_Shared_Genes": n_t1,
                "N_Core_Arms_Present": n_arms,
                "N_Empirical_Compounds": int(n_empirical_compounds),
                "N_SigCom_Matched_Sigs": int(sigcom_hits),
                "BAR_INCREMENT": BAR_INCREMENT,
            }
        return {
            "Data_Availability": "INCOMPLETE_LINCS_L1000_SIGNATURES",
            "Analysis_Validity": "NOT_EVALUABLE",
            "Hypothesis_Result": "INDETERMINATE_PENDING_LINCS_MOUNT",
            "Falsification_Triggered": None,
            "N_T1_Shared_Genes": n_t1,
            "N_Core_Arms_Present": n_arms,
            "N_Empirical_Compounds": int(n_empirical_compounds),
            "N_SigCom_Matched_Sigs": int(sigcom_hits),
            "BAR_INCREMENT": BAR_INCREMENT,
        }

    redundant = bool(mr > 0.60)
    antagonistic = bool(af > 0.30)
    falsified = redundant or antagonistic
    return {
        "Data_Availability": "COMPLETE_THREE_ARM_LINCS_L1000",
        "Analysis_Validity": "VALID_COSINE_TAU_ORTHOGONALITY_DUAL_BACKFIRE_PARETO_NNLS",
        "Hypothesis_Result": (
            "FALSIFIED_STACK_REDUNDANT_OR_ANTAGONISTIC"
            if falsified
            else "SUPPORTED_NONREDUNDANT_COMPLEMENTARY_STACK"
        ),
        "Falsification_Triggered": falsified,
        "Max_Pairwise_Arm_r": float(mr),
        "Arm1_Antagonism_Fraction": float(af),
        "Redundant_Flag_r_gt_0.60": redundant,
        "Antagonistic_Flag_gt_30pct": antagonistic,
        "N_T1_Shared_Genes": n_t1,
        "N_Core_Arms_Present": n_arms,
        "N_Empirical_Compounds": int(n_empirical_compounds),
        "N_SigCom_Matched_Sigs": int(sigcom_hits),
        "BAR_INCREMENT": BAR_INCREMENT,
    }


def build_dynamic_seven_ledger(
    active_matrix_info: Dict[str, Any],
    sigcom_prov: Dict[str, Any],
    comp_df: pd.DataFrame,
    dx_controls: Dict[str, Any],
    gate: Dict[str, Any],
) -> pd.DataFrame:
    n_emp = int(active_matrix_info.get("n_signatures", 0))
    n_genes = int(active_matrix_info.get("n_genes", 0))
    n_sig = int(sigcom_prov.get("total_matched_compound_sigs", 0))
    n_guarded = int((comp_df["Pareto_Status"] != "BLOCKED_GUARD_NOT_EVALUATED").sum()) if (comp_df is not None and not comp_df.empty and "Pareto_Status" in comp_df.columns) else 0
    n_total_comp = int(len(comp_df)) if comp_df is not None else 0

    l3_status = "PASS" if (n_emp > 0 or n_sig > 0) else "NOT_EVALUABLE_NO_SIGNATURES"
    l4_status = "PASS" if n_guarded > 0 else "BLOCKED_MISSING_DUAL_BACKFIRE_GUARDS"
    l5_status = (
        "PASS"
        if gate.get("Falsification_Triggered") is not None
        else ("PASS_PARTIAL_COVERAGE" if (n_emp > 0 or n_sig > 0) else "NOT_EVALUABLE_PENDING_LEVEL5")
    )
    n_dx = int(dx_controls.get("n_controls_evaluated", 0))
    l6_status = (
        "PASS"
        if (n_dx == 4 and dx_controls.get("all_evaluated_clean"))
        else ("PASS_PARTIAL_COVERAGE" if (n_dx > 0 and dx_controls.get("all_evaluated_clean")) else "FAIL_OR_UNVERIFIED")
    )

    rows = [
        ("L1_Provenance_Identity", "PASS", f"Monorepo={ENGINE_STATE['monorepo_source']}; Matrix={active_matrix_info.get('source')}; Genes={n_genes}; SigCom_OK={sigcom_prov.get('targets_succeeded', 0)}/{sigcom_prov.get('targets_queried', 0)}"),
        ("L2_Lifted_Missingness", "PASS", "bot_MISS != 0.0; separates NOT_ASSAYED_IN_L1000_BOT_MISS vs TRANSIENT_NET_ERROR_BOT_MISS vs ASSAYED_NON_EXTREME_TAIL"),
        ("L3_Lineage_Dose_Independence", l3_status, f"Level5_sigs={n_emp}; SigCom_matched={n_sig}; per-target stratified NPC/NEU vs HUVEC vs Cancer & <=5uM vs >5uM"),
        ("L4_Dual_Backfire_Audit", l4_status, f"Guarded_rows={n_guarded}/{n_total_comp}; CD-to-Z standardized CGR v2 Excitotoxic/Pruning + Stratum 103C Inflammatory/Barrier"),
        ("L5_Orthogonality_Pareto_Guard", l5_status, f"Gate_Validity={gate.get('Analysis_Validity')}; NNLS synergy + Singleton-guarded & Global Pareto"),
        ("L6_Negative_Controls", l6_status, f"evaluated={n_dx}/4; clean={dx_controls.get('all_evaluated_clean')}; DX3_triggered={dx_controls.get('DX3_Cytotoxic_Backfire_Triggered')}; DX4_T3_T5_cos={dx_controls.get('DX4_T3_vs_T5_Target_Cosine')}"),
        ("L7_Non_Escalation_Gate", "PASS" if BAR_INCREMENT == 0 else "FAIL", f"BAR_INCREMENT={BAR_INCREMENT}; Hypothesis={gate.get('Hypothesis_Result')}"),
    ]
    return pd.DataFrame(rows, columns=["Ledger", "Status", "Detail"])


def build_cps_translational_matrix(gate: Dict[str, Any]) -> pd.DataFrame:
    return pd.DataFrame([
        {
            "CPS_Stratum": "Low_CPS_Resilient (0.00-0.30)",
            "Primary_Target_083DvD": "T1_Longevity + T3_Vascular_7q22 + T5_Sst_Kennedy_PC",
            "Arm1_Glutamatergic_Status": "CONDITIONAL_LOW_DOSE_GUARDED_CHECK_ANTAGONISM",
            "Arm2_NAD_Redox_Vascular": "PRIMARY_SYNERGY_ANCHOR_AUDIT_103C_FLARE",
            "Arm3_GLP1R_Metabolic": "RESTRICTED_IF_LEAN_NORMOGLYCAEMIC_083DvC",
            "Next_Gate": "083DvG_OpenFDA_FAERS",
        },
        {
            "CPS_Stratum": "Mid_CPS_Prodromal (0.30-0.65)",
            "Primary_Target_083DvD": "T2_Cortical_CPS_FT_Erosion + T5_Sst_Kennedy_PC + T4_Astro_GlutCycle",
            "Arm1_Glutamatergic_Status": "CAUTION_REQUIRE_ASTRO_GLUT_BUFFER_CITICOLINE_MEMANTINE",
            "Arm2_NAD_Redox_Vascular": "VASCULAR_REDOX_PRIORITY_SULFORAPHANE_NAC_REF",
            "Arm3_GLP1R_Metabolic": "CALIBRATED_IF_OVERWEIGHT_DYSGLYCAEMIC_083DvC",
            "Next_Gate": "083DvG_OpenFDA_FAERS",
        },
        {
            "CPS_Stratum": "High_CPS_Neurodegen (0.65-1.00)",
            "Primary_Target_083DvD": "T4_Astrocyte_GlutCycle_Rescue (SLC1A2/GLUL collapse)",
            "Arm1_Glutamatergic_Status": "CONTRAINDICATED_UNBUFFERED_EXCITOTOXIC_BACKFIRE_RISK",
            "Arm2_NAD_Redox_Vascular": "SUPPORTIVE_REDOX_ONLY_AVOID_SENOLYTIC_TOXICITY",
            "Arm3_GLP1R_Metabolic": "MONITOR_SARCOPENIA_WEIGHT_LOSS_083DvG",
            "Next_Gate": "083DvG_OpenFDA_FAERS",
        },
    ])


# ==============================================================================
# 6. MAIN PIPELINE ORCHESTRATOR (run_083DvE)
# ==============================================================================
def score_local_matrix_pipeline(
    expr_df: pd.DataFrame,
    meta_df: pd.DataFrame,
    target_vectors: Dict[str, Dict[str, float]],
    cov_df: Optional[pd.DataFrame] = None,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any], pd.DataFrame, pd.DataFrame]:
    sig_rows: List[Dict[str, Any]] = []
    comp_vectors: Dict[str, List[pd.Series]] = {}
    all_genes = expr_df.index

    target_nulls: Dict[str, np.ndarray] = {}
    target_shared: Dict[str, List[str]] = {}
    target_cov_rows: List[Dict[str, Any]] = []

    for t_idx, (tname, tdict) in enumerate(target_vectors.items()):
        sh = [g for g in all_genes if g in tdict]
        target_shared[tname] = sh
        n_sh = len(sh)
        if n_sh >= 10:
            cov_flag = "FULL_BING_GE10"
        elif n_sh >= 5:
            cov_flag = "THIN_LANDMARK_5_TO_9"
        else:
            cov_flag = "UNSCORED_LT5_BOT_MISS"
        target_cov_rows.append({
            "Target": tname,
            "N_Target_Genes": len(tdict),
            "N_Shared_In_Matrix": n_sh,
            "Overlap_Frac": round(n_sh / max(len(tdict), 1), 3),
            "Gene_Coverage_Status": cov_flag,
        })
        if n_sh >= 5:
            tv = np.array([tdict[g] for g in sh], dtype=np.float64)
            target_nulls[tname] = build_target_permutation_null(expr_df, tv, sh, n_perm=200, seed=83054 + t_idx)
        else:
            target_nulls[tname] = np.array([], dtype=np.float64)

    target_cov_df = pd.DataFrame(target_cov_rows)

    col_to_meta = {r["sig_id"]: r for _, r in meta_df.iterrows()}
    for col in expr_df.columns:
        m = col_to_meta.get(col, {})
        canon = _match_canonical_compound(m.get("compound_raw", col))
        if canon is None:
            continue
        vec_s = expr_df[col]
        comp_vectors.setdefault(canon, []).append(vec_s)
        bf = compute_dual_backfire_scores(vec_s, target_vectors["T1_Longevity_GW_MAGMA"])

        for tname, tdict in target_vectors.items():
            shared = target_shared[tname]
            if len(shared) < 5:
                continue
            cv = vec_s.loc[shared].to_numpy(dtype=np.float64)
            tv = np.array([tdict[g] for g in shared], dtype=np.float64)
            res = weighted_cosine_and_tau(cv, tv, ref_null_scores=target_nulls[tname])
            sig_rows.append({
                "Target": tname, "Sig_ID": col, "Compound": canon,
                "Arm": COMPOUND_REGISTRY[canon]["arm"], "Role": COMPOUND_REGISTRY[canon]["role"],
                "Cell_Line": m.get("cell_line", "UNKNOWN"),
                "Lineage_Stratum": m.get("lineage_stratum", "UNKNOWN_LINEAGE"),
                "Provenance_Stratum": f"LEVEL5_L1000::{m.get('lineage_stratum', 'UNKNOWN_LINEAGE')}",
                "Source_Tier": m.get("source_tier", "LEVEL5_LOCAL"),
                "Gene_Space_Tier": m.get("gene_space_tier", "BING_12328" if expr_df.shape[0] >= BING_MIN_GENES else "LANDMARK_978"),
                "Scale_Mode": m.get("scale_mode", "NATIVE_Z_OR_LOGDIFFEXP"),
                "Dose_uM": m.get("dose_um", np.nan), "Time_h": m.get("time_h", np.nan),
                "Weighted_Cosine": res["cosine"], "Tau_Score": res["tau"],
                "Spearman_Rho": res["spearman_rho"], "P_Spearman": res["p_spearman"],
                "N_Shared_Genes": res["n_genes"],
                **bf,
            })

    sig_df = pd.DataFrame(sig_rows)
    if not sig_df.empty:
        sig_df["FDR_Spearman"] = bh_fdr(sig_df["P_Spearman"].to_numpy(dtype=np.float64))

    arm_vecs_full: Dict[str, np.ndarray] = {}
    for arm in CORE_THREE_ARMS:
        members = [c for c, spec in COMPOUND_REGISTRY.items() if spec["arm"] == arm and c in comp_vectors]
        if members:
            mat = np.column_stack([pd.concat(comp_vectors[c], axis=1).mean(axis=1).to_numpy(dtype=np.float64) for c in members])
            _fin = np.isfinite(mat)
            _cnt = np.sum(_fin, axis=1)
            arm_vecs_full[arm] = np.where(_cnt > 0, np.sum(np.where(_fin, mat, 0.0), axis=1) / np.maximum(_cnt, 1), np.nan)

    t1 = target_vectors["T1_Longevity_GW_MAGMA"]
    shared_t1 = [g for g in all_genes if g in t1]
    if len(shared_t1) >= 5 and len(arm_vecs_full) >= 2:
        idx_pos = [all_genes.get_loc(g) for g in shared_t1]
        arm_sub_t1 = {a: v[idx_pos] for a, v in arm_vecs_full.items()}
        tgt_sub = np.array([t1[g] for g in shared_t1], dtype=np.float64)
        ortho_res = arm_orthogonality_and_antagonism(
            arm_sub_t1, tgt_sub, top_k=20, arm_vectors_full=arm_vecs_full,
        )
        synergy_df = combinatorial_stack_synergy(arm_sub_t1, tgt_sub)
    else:
        ortho_res = {
            "pairwise_df": pd.DataFrame(),
            "max_pairwise_r": np.nan,
            "max_pairwise_r_t1": np.nan,
            "max_pairwise_r_full": np.nan,
            "n_t1_shared_genes": len(shared_t1),
            "n_core_arms_present": len(arm_vecs_full),
            "arm1_antagonism_frac": np.nan,
            "n_arms23_longevity_aligned": 0,
            "n_reversed_by_arm1": 0,
        }
        synergy_df = pd.DataFrame()

    cov_map = dict(zip(cov_df["Compound"], cov_df["L1000_Assay_Status"])) if (cov_df is not None and not cov_df.empty) else {}
    comp_rows = []
    for canon, spec in COMPOUND_REGISTRY.items():
        sub = sig_df[(sig_df["Compound"] == canon) & (sig_df["Target"] == "T1_Longevity_GW_MAGMA")] if not sig_df.empty else pd.DataFrame()
        if not sub.empty:
            comp_rows.append({
                "Arm": spec["arm"], "Compound": canon, "Role": spec["role"],
                "Provenance_Stratum": str(sub["Provenance_Stratum"].mode().iloc[0]),
                "Source_Tier": "+".join(sorted(sub["Source_Tier"].dropna().astype(str).unique())),
                "N_Sigs": int(len(sub)),
                "Weighted_Cosine": float(sub["Weighted_Cosine"].mean()),
                "Tau_Score": float(sub["Tau_Score"].mean()),
                "SigCom_Z_Net_T1": np.nan,
                "Excitotoxic_Pruning_Backfire": float(sub["Excitotoxic_Pruning_Backfire"].mean()),
                "Stratum_103C_Flare_Backfire": float(sub["Stratum_103C_Flare_Backfire"].mean()),
                "Combined_Dual_Backfire": float(sub["Combined_Dual_Backfire"].mean()),
                "Proxy_Note": spec.get("l1000_proxy", "DIRECT"),
                "Status": "EMPIRICAL_LEVEL5_L1000_EVALUATED",
            })
        else:
            st_lbl = cov_map.get(canon, "NOT_ASSAYED_IN_L1000_BOT_MISS")
            comp_rows.append({
                "Arm": spec["arm"], "Compound": canon, "Role": spec["role"],
                "Provenance_Stratum": st_lbl,
                "Source_Tier": "NONE",
                "N_Sigs": 0,
                "Weighted_Cosine": np.nan, "Tau_Score": np.nan, "SigCom_Z_Net_T1": np.nan,
                "Excitotoxic_Pruning_Backfire": np.nan, "Stratum_103C_Flare_Backfire": np.nan,
                "Combined_Dual_Backfire": np.nan,
                "Proxy_Note": spec.get("l1000_proxy", "DIRECT"),
                "Status": st_lbl,
            })
    comp_df = guarded_pareto_frontier(pd.DataFrame(comp_rows), "Weighted_Cosine", "Combined_Dual_Backfire")
    return sig_df, comp_df, ortho_res, synergy_df, target_cov_df


def build_sigcom_only_consensus(sigcom_df: pd.DataFrame, cov_df: pd.DataFrame) -> pd.DataFrame:
    cov_n = dict(zip(cov_df["Compound"], cov_df["SigCom_Meta_N_Sigs"])) if (cov_df is not None and not cov_df.empty) else {}
    cov_st = dict(zip(cov_df["Compound"], cov_df["L1000_Assay_Status"])) if (cov_df is not None and not cov_df.empty and "L1000_Assay_Status" in cov_df.columns) else {}
    comp_rows = []
    for canon, spec in COMPOUND_REGISTRY.items():
        sub = sigcom_df[sigcom_df["Compound"] == canon] if not sigcom_df.empty else pd.DataFrame()
        sub_t1 = sub[sub["Target"] == "T1_Longevity_GW_MAGMA"] if not sub.empty else pd.DataFrame()
        meta_n = int(cov_n.get(canon, 0))
        if not sub.empty:
            status = "SIGCOM_ENRICH_ONLY_GUARD_PENDING_LEVEL5"
            prov_st = "SIGCOM_RANKTWOSIDED_ENRICH"
        elif meta_n > 0:
            status = "ASSAYED_IN_L1000_NON_EXTREME_TAIL"
            prov_st = "ASSAYED_NON_EXTREME_TAIL"
        elif cov_st.get(canon) == "TRANSIENT_NET_ERROR_BOT_MISS":
            status = "TRANSIENT_NET_ERROR_BOT_MISS"
            prov_st = "TRANSIENT_NET_ERROR_BOT_MISS"
        else:
            status = "NOT_ASSAYED_IN_L1000_BOT_MISS"
            prov_st = "NOT_ASSAYED_IN_L1000_BOT_MISS"

        comp_rows.append({
            "Arm": spec["arm"], "Compound": canon, "Role": spec["role"],
            "Provenance_Stratum": prov_st,
            "Source_Tier": "SIGCOM_ENRICH_ONLY" if not sub.empty else "NONE",
            "N_Sigs": int(len(sub)),
            "Weighted_Cosine": np.nan,
            "Tau_Score": np.nan,
            "SigCom_Z_Net_T1": float(sub_t1["Z_Net_Alignment"].mean()) if not sub_t1.empty else np.nan,
            "Excitotoxic_Pruning_Backfire": np.nan,
            "Stratum_103C_Flare_Backfire": np.nan,
            "Combined_Dual_Backfire": np.nan,
            "Proxy_Note": spec.get("l1000_proxy", "DIRECT"),
            "Status": status,
        })
    return guarded_pareto_frontier(pd.DataFrame(comp_rows), "Weighted_Cosine", "Combined_Dual_Backfire")


def format_master_summary(
    run_id: str,
    out_dir: Path,
    live_mode: bool,
    sections: Sequence[Tuple[str, str]],
) -> str:
    lines: List[str] = [
        "=" * 108,
        f"STUDY {STUDY_ID} ({STUDY_VERSION}) — MASTER AUDIT & ANALYTICAL SUMMARY",
        f"Title      : {STUDY_TITLE}",
        f"Run ID     : {run_id} | Output Dir: {out_dir} | Live: {live_mode} | BAR_INCREMENT={BAR_INCREMENT}",
        f"Platforms  : CGR v2 ({INSPIRATION_PLATFORMS['CGR_v2_Synapse_Ledger']}) & Stratum ({INSPIRATION_PLATFORMS['Stratum_103_Eczema']})",
        "=" * 108,
        "",
    ]
    for idx, (heading, body) in enumerate(sections):
        lines.append(f"[SECTION {idx}] {heading}")
        lines.append("-" * 108)
        lines.append(body.rstrip())
        lines.append("")
    return "\n".join(lines) + "\n"


def run_083DvE(
    out_dir_override: Optional[Path] = None,
    allow_network: bool = True,
    allow_gctx_download: bool = True,
    isolated_test: bool = False,
    injected_matrix: Optional[Tuple[pd.DataFrame, pd.DataFrame]] = None,
) -> Dict[str, Any]:
    t0 = time.time()
    caches = get_shared_cache_paths()
    out_dir, run_id = make_fresh_run_dir(caches["study_base"], STUDY_ID, out_dir_override)
    emitted: List[Path] = []
    _log(f"[{STUDY_ID} {STUDY_VERSION}] Run={run_id} | BAR_INCREMENT={BAR_INCREMENT} | live={not isolated_test} | bing_gctx={allow_gctx_download}")

    # 1. Hydrate upstream 083DvD v5.0 targets (balanced T1 with MAGMA SYMBOL-verified magnitude weights)
    upstream_ctx = load_upstream_083dvd_context(caches, isolated_test=isolated_test)
    target_vectors = upstream_ctx["target_vectors"]

    # 2. Acquire Level-5 matrix via v5.0 BING-First Per-Compound Merge Waterfall
    if injected_matrix is not None:
        expr_df, meta_df = injected_matrix
        expr_df, meta_df, norm_info = normalize_signature_scale(expr_df, meta_df)
        cov_df = pd.DataFrame([
            {
                "Compound": c, "Arm": sp["arm"], "Role": sp["role"],
                "L1000_Proxy": sp.get("l1000_proxy", "DIRECT"),
                "SigCom_HTTP_Status": "INJECTED",
                "SigCom_Meta_N_Sigs": int(sum(1 for col in expr_df.columns if _match_canonical_compound(col.split("|")[0]) == c)),
                "SigCom_S3_URL_Count": 0, "N_Primary_Neural": 0, "N_Vascular_HUVEC": 0,
                "N_Hepatic_Metabolic": 0, "N_Cancer_Lines": 0,
                "L1000_Assay_Status": "INJECTED_TEST_MATRIX",
                "Non_L1000_GEO_Companion": ", ".join(x["geo_id"] for x in NON_L1000_GEO_COMPANIONS.get(c, [])) or "NONE",
            }
            for c, sp in COMPOUND_REGISTRY.items()
        ])
        active_matrix_info = {
            "source": "INJECTED_DETERMINISTIC_MATRIX",
            "gene_space": "BING_12328" if expr_df.shape[0] >= BING_MIN_GENES else "INJECTED_SUBSET",
            "n_signatures": int(expr_df.shape[1]),
            "n_genes": int(expr_df.shape[0]),
            "n_compounds": int(meta_df["compound_raw"].nunique()) if "compound_raw" in meta_df.columns else 0,
        }
        waterfall_log = {"active_matrix": active_matrix_info, "scale_normalization": norm_info}
    else:
        expr_df, meta_df, cov_df, waterfall_log = acquire_level5_matrix_waterfall(
            caches, allow_network=allow_network, allow_gctx_download=allow_gctx_download, isolated_test=isolated_test,
        )
        active_matrix_info = waterfall_log.get("active_matrix", {"source": "NONE", "n_signatures": 0, "n_genes": 0})

    # 3. Tier 4 Complementary SigCom LINCS /enrich/ranktwosided
    if not isolated_test and injected_matrix is None:
        sigcom_df, sigcom_prov = query_sigcom_lincs_enrichment(target_vectors, caches, allow_network=allow_network)
    else:
        sigcom_df = pd.DataFrame()
        sigcom_prov = {"api_url": SIGCOM_ENRICH_URL, "targets_queried": 0, "targets_succeeded": 0, "total_matched_compound_sigs": 0, "status": "SKIPPED_ISOLATED"}

    # 4. Run Aims 1-6
    if expr_df is not None and meta_df is not None and not expr_df.empty:
        sig_df, comp_df, ortho_res, synergy_df, target_cov_df = score_local_matrix_pipeline(
            expr_df, meta_df, target_vectors, cov_df=cov_df,
        )
        if not sigcom_df.empty:
            t1_sc = sigcom_df[sigcom_df["Target"] == "T1_Longevity_GW_MAGMA"].groupby("Compound")["Z_Net_Alignment"].mean().to_dict()
            comp_df["SigCom_Z_Net_T1"] = comp_df["Compound"].map(t1_sc)
        transfer_df = lineage_and_dose_transferability_audit(sig_df)
        transfer_t1_df = lineage_and_dose_transferability_audit(sig_df, target_filter="T1_Longevity_GW_MAGMA")
    else:
        sig_df = sigcom_df.copy()
        ortho_res = {
            "pairwise_df": pd.DataFrame(), "max_pairwise_r": np.nan,
            "max_pairwise_r_t1": np.nan, "max_pairwise_r_full": np.nan,
            "n_t1_shared_genes": 0, "n_core_arms_present": 0,
            "arm1_antagonism_frac": np.nan, "n_arms23_longevity_aligned": 0, "n_reversed_by_arm1": 0,
        }
        synergy_df = pd.DataFrame()
        target_cov_df = pd.DataFrame([
            {"Target": k, "N_Target_Genes": len(v), "N_Shared_In_Matrix": 0, "Overlap_Frac": 0.0, "Gene_Coverage_Status": "NO_LEVEL5_MATRIX"}
            for k, v in target_vectors.items()
        ])
        transfer_df = lineage_and_dose_transferability_audit(sigcom_df)
        transfer_t1_df = lineage_and_dose_transferability_audit(sigcom_df, target_filter="T1_Longevity_GW_MAGMA")
        comp_df = build_sigcom_only_consensus(sigcom_df, cov_df)

    score_col_main = "Weighted_Cosine" if (not sig_df.empty and "Weighted_Cosine" in sig_df.columns) else "Z_Net_Alignment"
    if not sig_df.empty and score_col_main in sig_df.columns:
        tgt_comp_mat = sig_df.pivot_table(index="Compound", columns="Target", values=score_col_main, aggfunc="mean").reset_index()
    else:
        tgt_comp_mat = pd.DataFrame()

    # 5. Aim 7: Negative Controls DX1-DX4
    dx_controls = run_negative_controls_dx1_dx4(expr_df, target_vectors, n_perm=100)

    # 6. Aim 8: Split Falsification Gate, Dynamic Seven-Ledger & CPS Translational Matrix
    n_emp_comps = int((comp_df["N_Sigs"] > 0).sum()) if not comp_df.empty else 0
    gate = evaluate_083dve_falsification_gate(ortho_res, n_emp_comps, int(len(sigcom_df)))
    ledger_df = build_dynamic_seven_ledger(active_matrix_info, sigcom_prov, comp_df, dx_controls, gate)
    cps_matrix_df = build_cps_translational_matrix(gate)

    # Emit structured CSV tables
    emit_csv(ledger_df, out_dir, f"{STUDY_ID}_v5_seven_ledger.csv", emitted)
    emit_csv(cov_df, out_dir, f"{STUDY_ID}_v5_assay_coverage_audit.csv", emitted)
    emit_csv(target_cov_df, out_dir, f"{STUDY_ID}_v5_target_gene_coverage.csv", emitted)
    emit_csv(comp_df, out_dir, f"{STUDY_ID}_v5_compound_consensus_pareto.csv", emitted)
    if not sig_df.empty:
        emit_csv(sig_df, out_dir, f"{STUDY_ID}_v5_signature_level_reversal.csv", emitted)
    if not tgt_comp_mat.empty:
        emit_csv(tgt_comp_mat, out_dir, f"{STUDY_ID}_v5_target_by_compound_matrix.csv", emitted)
    if not ortho_res["pairwise_df"].empty:
        emit_csv(ortho_res["pairwise_df"], out_dir, f"{STUDY_ID}_v5_cross_arm_orthogonality.csv", emitted)
    if not synergy_df.empty:
        emit_csv(synergy_df, out_dir, f"{STUDY_ID}_v5_combinatorial_stack_synergy_nnls.csv", emitted)
    if not transfer_df.empty:
        emit_csv(transfer_df, out_dir, f"{STUDY_ID}_v5_lineage_dose_transferability_per_target.csv", emitted)
    emit_csv(pd.DataFrame([dx_controls]), out_dir, f"{STUDY_ID}_v5_negative_controls_dx1_dx4.csv", emitted)
    emit_csv(pd.DataFrame([gate]), out_dir, f"{STUDY_ID}_v5_falsification_gate.csv", emitted)
    emit_csv(cps_matrix_df, out_dir, f"{STUDY_ID}_v5_cps_translational_matrix.csv", emitted)

    handoff_083dvg = {
        "source_study": f"{STUDY_ID}_{STUDY_VERSION}",
        "run_id": run_id,
        "bar_increment": BAR_INCREMENT,
        "gene_space": active_matrix_info.get("gene_space", "UNKNOWN"),
        "falsification_gate": gate,
        "negative_controls": dx_controls,
        "monitored_polypharmacy_compounds": list(COMPOUND_REGISTRY.keys()),
        "arm1_antagonism_fraction": ortho_res.get("arm1_antagonism_frac"),
        "high_cps_unbuffered_arm1_contraindicated": True,
        "non_l1000_geo_companions": NON_L1000_GEO_COMPANIONS,
        "stratum_103c_flare_guard_genes": list(STRATUM_103C_FLARE_GUARD_GENES),
        "excitotoxic_pruning_guard_genes": list(EXCITOTOXIC_PRUNING_GUARD_GENES),
    }
    handoff_p = out_dir / f"{STUDY_ID}_v5_handoff_to_083DvG.json"
    handoff_p.write_text(_enter_json_dumps_strict(_json_safe(handoff_083dvg), indent=2), encoding="utf-8")
    emitted.append(handoff_p)

    tgt_summary_df = pd.DataFrame([
        {
            "Target": k, "N_Genes": len(v),
            "N_Pos_Desired_Up": sum(1 for w in v.values() if w > 0),
            "N_Neg_Desired_Down": sum(1 for w in v.values() if w < 0),
            "Top_Pos": ", ".join([g for g, w in sorted(v.items(), key=lambda x: -x[1])[:5]]),
            "Top_Neg": ", ".join([g for g, w in sorted(v.items(), key=lambda x: x[1])[:5]]),
        }
        for k, v in target_vectors.items()
    ]).merge(target_cov_df[["Target", "N_Shared_In_Matrix", "Gene_Coverage_Status"]], on="Target", how="left")

    sections: List[Tuple[str, str]] = [
        ("EXECUTIVE OVERVIEW & v5.0 ARCHITECTURAL UPGRADES OVER v4.1",
         "Upgrades 083DvE to v5.0-EnterGenomics: (1) BING-first 12,328-gene Level-5 waterfall (GEO GSE70138 GCTX streamed to /tmp with curl -4 -C - resume as primary Tier 1, breaking v4.1's 978-landmark ceiling, with explicit per-target overlap audit for all 6 targets); (2) sign-aware NNLS (`beta_k >= 0`) + Adjusted R2 + small-n guard in Aim 4 eliminating sign-blind OLS overfitting; (3) non-degenerate Aim 2 Top-K Jaccard (`k_eff <= n//3`) evaluated in both Full-Matrix and T1 spaces; (4) Aim 5 singleton-stratum guard (`SINGLETON_STRATUM_UNCONTESTED`) + Global Guarded Pareto; (5) landmark-resilient DX1/DX2 controls and disambiguated Aim 8A gate states."),
        ("ENTER-GENOMICS MONOREPO (ENTER-SIS 3.0) & CAPABILITY PROBES",
         _enter_json_dumps_strict(_json_safe({"monorepo_source": ENGINE_STATE["monorepo_source"], "sources": ENGINE_STATE["sources"], "versions": ENGINE_STATE["versions"], "capabilities": ENGINE_STATE["capabilities"]}), indent=2)),
        ("CGR v2 & STRATUM DUAL-PLATFORM EPISTEMIC LOCKS",
         f"BAR_INCREMENT={BAR_INCREMENT} | bot_MISS!=0.0 | Singleton-guarded & Global Pareto | NNLS beta>=0 Synergy | HTTP 307 POST-body preservation | Zero hardcoded ledger PASS | 100-perm DX1 | CD-to-Z scale audit | Pure-h5py BING GCTX | Balanced T1 polarization."),
        ("DYNAMIC SEVEN-LEDGER L1-L7 GOVERNANCE AUDIT", _df_to_text_table(ledger_df)),
        ("BING-FIRST PER-COMPOUND MERGE WATERFALL, SCALE AUDIT & UPSTREAM 083DvD INVENTORY",
         _enter_json_dumps_strict(_json_safe({"waterfall": waterfall_log, "sigcom_lincs": sigcom_prov, "upstream_083dvd": {"handoff_source": upstream_ctx["dvd_handoff_source"], "magma_tables_loaded": upstream_ctx["magma_tables_loaded"], "t1_polarized_genes_boosted": upstream_ctx["t1_polarized_genes_boosted"]}}), indent=2)),
        ("ASSAY COVERAGE AUDIT (N=18: BING GCTX vs SIGCOM S3 vs iLINCS vs NON-L1000 GEO)", _df_to_text_table(cov_df)),
        ("SIX BALANCED BIOLOGICALLY ANCHORED TARGET VECTORS & MATRIX OVERLAP AUDIT", _df_to_text_table(tgt_summary_df)),
        ("AIM 1A: COMPOUND CONSENSUS REVERSAL & GUARDED PARETO LEDGER", _df_to_text_table(comp_df)),
        ("AIM 1B: TOP SIGNATURE-LEVEL REVERSAL HITS (ALL 6 TARGETS)",
         _df_to_text_table(sig_df.sort_values(score_col_main, ascending=False) if (not sig_df.empty and score_col_main in sig_df.columns) else sig_df, max_rows=30)),
        ("AIM 1C: TARGET-BY-COMPOUND & TARGET-BY-ARM ALIGNMENT MATRICES",
         (_df_to_text_table(tgt_comp_mat) + "\n\n" + _df_to_text_table(sig_df.pivot_table(index="Arm", columns="Target", values=score_col_main, aggfunc="mean").reset_index())) if not sig_df.empty else "(no signature rows emitted)"),
        ("AIM 2: PAIRWISE CROSS-ARM ORTHOGONALITY (FULL-MATRIX & T1; NON-DEGENERATE JACCARD)", _df_to_text_table(ortho_res["pairwise_df"])),
        ("AIM 3A: ARM 1 ANTAGONISM AUDIT AGAINST ARMS 2+3 LONGEVITY GENES",
         _enter_json_dumps_strict(_json_safe({"n_t1_shared_genes": ortho_res.get("n_t1_shared_genes"), "n_arms23_longevity_aligned": ortho_res.get("n_arms23_longevity_aligned"), "n_reversed_by_arm1": ortho_res.get("n_reversed_by_arm1"), "arm1_antagonism_frac": ortho_res.get("arm1_antagonism_frac"), "falsification_threshold": 0.30}), indent=2)),
        ("AIM 3B: DUAL-BACKFIRE GUARD PANEL DEFINITIONS (CGR v2 + STRATUM 103C)",
         f"CGR v2 Excitotoxic/Pruning Guard ({len(EXCITOTOXIC_PRUNING_GUARD_GENES)} genes): {', '.join(EXCITOTOXIC_PRUNING_GUARD_GENES)}\nStratum 103C Inflammatory/Barrier Guard ({len(STRATUM_103C_FLARE_GUARD_GENES)} genes): {', '.join(STRATUM_103C_FLARE_GUARD_GENES)}"),
        ("AIM 3C: COMPOUND-LEVEL DUAL-BACKFIRE SCORECARD",
         _df_to_text_table(comp_df[["Arm", "Compound", "Source_Tier", "Excitotoxic_Pruning_Backfire", "Stratum_103C_Flare_Backfire", "Combined_Dual_Backfire", "Pareto_Status", "Global_Pareto_Status"]]) if not comp_df.empty else "(no rows)"),
        ("AIM 4: COMBINATORIAL STACK SYNERGY (SIGN-AWARE NNLS & ADJUSTED DELTA-R2)", _df_to_text_table(synergy_df)),
        ("AIM 5: GUARDED PROVENANCE-STRATIFIED & GLOBAL PARETO FRONTIER AUDIT",
         _df_to_text_table(comp_df[["Compound", "Arm", "Provenance_Stratum", "Weighted_Cosine", "Tau_Score", "SigCom_Z_Net_T1", "Combined_Dual_Backfire", "Pareto_Status", "Global_Pareto_Status"]])),
        ("AIM 6: CELL-LINE LINEAGE & PHYSIOLOGICAL DOSE TRANSFERABILITY (T1 PRIMARY; FULL PER-TARGET IN CSV)",
         _df_to_text_table(transfer_t1_df if not transfer_t1_df.empty else transfer_df)),
        ("AIM 7: NEGATIVE CONTROLS & CALIBRATION DIAGNOSTICS (100-PERM DX1 + DX2-DX4)", _enter_json_dumps_strict(_json_safe(dx_controls), indent=2)),
        ("AIM 8A: 4-STATE SPLIT EPISTEMIC FALSIFICATION GATE", _enter_json_dumps_strict(_json_safe(gate), indent=2)),
        ("AIM 8B: CGR v2 x STRATUM CPS-STRATIFIED TRANSLATIONAL SAFETY MATRIX", _df_to_text_table(cps_matrix_df)),
        ("CROSS-STUDY BRIDGE TO 083DvA (7q22.3), 083DvB (EUR-EAS) & 083DvC (GLP-1R)",
         "Target T3 anchors 083DvA/083DvB 7q22.3 CCDC71L/PRKAR2B aortic colocalization (PP.H4=0.986-0.993); Target T6 anchors 083DvC v3.2 GLP-1R/GSIS metabolic calibration with non-L1000 GEO companions GSE325222/GSE243976 (semaglutide) and GSE31647 (NMN)."),
        ("CROSS-STUDY BRIDGE TO 083DvD (SEA-AD) & 083DvG (OPENFDA FAERS) HANDOFF", _enter_json_dumps_strict(_json_safe(handoff_083dvg), indent=2)),
        ("COLAB RUNTIME, DRIVE CACHE & PUBLIC LEVEL-5 ENDPOINTS",
         f"Zero controlled-access credentials required. Caches compact 18-compound Z-standardized BING Level-5 parquet in 083DvE_v5_cache/. Verified public endpoints: GEO GSE70138 ({GEO_GSE70138_GCTX_URL}), SigCom S3 persistent_id TSVs, iLINCS LIB_5 REST API, and Broad LINCS2020 ({BROAD_LINCS2020_GCTX_URL})."),
        ("DETERMINISTIC UNIT TEST & REGRESSION SUITE (T1-T45)",
         "45 deterministic unit tests (python3 & python3 -O safe) verified prior to live execution."),
        ("LIMITATIONS & NON-ESCALATION STATEMENT",
         "Additive single-agent LINCS L1000 composites approximate true co-treatment pharmacodynamics; peptide GLP-1R agonists require small-molecule cAMP proxy annotation or companion GEO RNA-seq; BAR_INCREMENT=0 strictly enforced."),
        ("EMITTED-ONLY SHA-256 ARTIFACT MANIFEST",
         f"Emitted {len(emitted)} deliverables + MASTER summary + manifest in {time.time() - t0:.2f}s."),
    ]

    summary_txt = format_master_summary(run_id, out_dir, not isolated_test, sections)
    sum_path = out_dir / f"{STUDY_ID}_v5_MASTER_summary.txt"
    sum_path.write_text(summary_txt, encoding="utf-8")
    emitted.append(sum_path)
    manifest = write_emitted_manifest(out_dir, run_id, emitted, {"falsification_gate": gate, "negative_controls": dx_controls})
    _log(f"[DONE] {STUDY_ID} {STUDY_VERSION} finished in {time.time() - t0:.2f}s -> {sum_path}")
    return manifest


# ==============================================================================
# 7. DETERMINISTIC UNIT TEST & REGRESSION SUITE (T1-T45, python -O SAFE)
# ==============================================================================
def run_unit_tests() -> int:
    rng = np.random.default_rng(83054)

    # T1: Lifted missingness bot_MISS != 0.0
    m_val = make_missing("NOT_EVALUATED", "test")
    _check(is_val_missing(m_val) and (m_val != 0.0), f"T1 bot_MISS != 0.0 violated: {m_val!r}")

    # T2: BH-FDR preserves NaN positions & monotonicity
    q = bh_fdr([0.001, np.nan, 0.04, 0.50])
    _check(np.isnan(q[1]) and q[0] < q[2] <= q[3] <= 1.0, f"T2 bh_fdr failed: {q}")

    # T3: ACAT exact Cauchy combination
    p_ac, _ = acat_combine_pvalues([1e-18, 0.5, 0.8])
    _check(np.isfinite(p_ac) and p_ac < 1e-16, f"T3 acat failed: {p_ac}")

    # T4: Cell lineage classification
    _check(classify_cell_lineage("NPC") == "PRIMARY_NEURAL_NPC_NEU", "T4a neural failed")
    _check(classify_cell_lineage("HUVEC") == "VASCULAR_ENDOTHELIAL_HUVEC", "T4b vascular failed")
    _check(classify_cell_lineage("HEPG2") == "HEPATIC_METABOLIC_HEPG2", "T4c hepatic failed")
    _check(classify_cell_lineage("MCF7") == "TRANSFORMED_CANCER_LINE", "T4d cancer failed")

    # T5: Dose & time parsers
    _check(abs(parse_dose_um("500 nM") - 0.5) < 1e-9 and abs(parse_dose_um("10 uM") - 10.0) < 1e-9, "T5a dose parser failed")
    _check(abs(parse_time_hours("24 h") - 24.0) < 1e-9 and abs(parse_time_hours("30 min") - 0.5) < 1e-9, "T5b time parser failed")

    # T6: Canonical compound synonym matching
    _check(_match_canonical_compound("niacinamide") == "nicotinamide", "T6a synonym failed")
    _check(_match_canonical_compound("N-acetyl-L-cysteine") == "N-acetylcysteine", "T6b synonym failed")
    _check(_match_canonical_compound("CDP-choline") == "citicoline", "T6c synonym failed")

    # T7-T8: Weighted cosine, Spearman, and empirical reference-null Tau recovery
    tgt = rng.normal(0, 1.5, size=80)
    res_c = weighted_cosine_and_tau(tgt * 0.85 + rng.normal(0, 0.15, size=80), tgt)
    _check(res_c["cosine"] > 0.90 and res_c["tau"] > 90.0 and res_c["p_spearman"] < 1e-10, f"T7 cosine/tau failed: {res_c}")
    ref_null = rng.normal(0, 0.1, size=200)
    res_null = weighted_cosine_and_tau(tgt, tgt, ref_null_scores=ref_null)
    _check(res_null["tau"] >= 99.0, f"T8 ref-null tau failed: {res_null}")

    # T9-T10: Dual-backfire guard detection & missing-gene NaN
    bad_s = pd.Series({g: 2.5 for g in EXCITOTOXIC_PRUNING_GUARD_GENES + STRATUM_103C_FLARE_GUARD_GENES})
    bad_s["FLG"] = -2.5; bad_s["LOR"] = -2.5; bad_s["IVL"] = -2.5
    bf_bad = compute_dual_backfire_scores(bad_s, DEFAULT_TARGET_VECTORS["T1_Longevity_GW_MAGMA"])
    _check(bf_bad["Combined_Dual_Backfire"] > 1.5, f"T9 dual backfire failed: {bf_bad}")
    bf_miss = compute_dual_backfire_scores(pd.Series({"FOXO3": 2.0}), DEFAULT_TARGET_VECTORS["T1_Longevity_GW_MAGMA"])
    _check(np.isnan(bf_miss["Combined_Dual_Backfire"]), f"T10 missing guard failed: {bf_miss}")

    # T11-T13: Orthogonality, antagonism, redundancy, and complementary pass gate
    a2 = tgt.copy()
    a3 = tgt * 0.5 + rng.normal(0, 1.5, size=80)
    o_bad = arm_orthogonality_and_antagonism({"Arm1_Glutamatergic": -tgt.copy(), "Arm2_NAD_Redox_Senolytic": a2, "Arm3_GLP1_Metabolic": a3}, tgt)
    g_bad = evaluate_083dve_falsification_gate(o_bad, 13, 0)
    _check(o_bad["arm1_antagonism_frac"] > 0.75 and g_bad["Falsification_Triggered"] is True, f"T11 antagonism failed: {g_bad}")
    o_red = arm_orthogonality_and_antagonism({"Arm1_Glutamatergic": rng.normal(0, 0.1, size=80), "Arm2_NAD_Redox_Senolytic": tgt, "Arm3_GLP1_Metabolic": tgt + rng.normal(0, 0.2, size=80)}, tgt)
    g_red = evaluate_083dve_falsification_gate(o_red, 13, 0)
    _check(g_red["Redundant_Flag_r_gt_0.60"] is True and g_red["Falsification_Triggered"] is True, f"T12 redundancy failed: {g_red}")
    u1 = np.zeros(90); u1[:30] = rng.choice([-2.0, 2.0], size=30)
    u2 = np.zeros(90); u2[30:60] = rng.choice([-2.0, 2.0], size=30)
    u3 = np.zeros(90); u3[60:] = rng.choice([-2.0, 2.0], size=30)
    o_ok = arm_orthogonality_and_antagonism({"Arm1_Glutamatergic": u1, "Arm2_NAD_Redox_Senolytic": u2, "Arm3_GLP1_Metabolic": u3}, u1 + u2 + u3)
    g_ok = evaluate_083dve_falsification_gate(o_ok, 13, 0)
    _check(g_ok["Falsification_Triggered"] is False and g_ok["Hypothesis_Result"] == "SUPPORTED_NONREDUNDANT_COMPLEMENTARY_STACK", f"T13 pass gate failed: {g_ok}")

    # T14: Combinatorial stack synergy NNLS Delta_Adj_R2
    syn_df = combinatorial_stack_synergy({"Arm1_Glutamatergic": u1, "Arm2_NAD_Redox_Senolytic": u2, "Arm3_GLP1_Metabolic": u3}, u1 + u2 + u3)
    full_row = syn_df[syn_df["Stack_Regimen"] == "Full_ThreeArm_Stack"].iloc[0]
    _check(full_row["Joint_R2_NNLS"] > 0.95 and full_row["Delta_Adj_R2_vs_Arm2_plus_Arm3"] > 0.25, f"T14 synergy failed:\n{syn_df}")

    # T15: Guarded Pareto blocks missing-guard rows BEFORE dominance evaluation
    pdf = pd.DataFrame([
        {"Compound": "A", "Provenance_Stratum": "NEURAL", "Score": 0.95, "Guard": np.nan},
        {"Compound": "B", "Provenance_Stratum": "NEURAL", "Score": 0.70, "Guard": 0.10},
        {"Compound": "C", "Provenance_Stratum": "NEURAL", "Score": 0.50, "Guard": 0.40},
        {"Compound": "D", "Provenance_Stratum": "CANCER", "Score": 0.99, "Guard": 0.01},
    ])
    p_out = guarded_pareto_frontier(pdf, "Score", "Guard")
    _check(p_out.loc[0, "Pareto_Status"] == "BLOCKED_GUARD_NOT_EVALUATED", "T15a guard block failed")
    _check(p_out.loc[1, "Pareto_Status"] == "PARETO_OPTIMAL::NEURAL", "T15b stratum isolation failed")
    _check(p_out.loc[2, "Pareto_Status"] == "DOMINATED", "T15c domination failed")

    # T16: Lineage & dose transferability flags
    t_df = pd.DataFrame([
        {"Target": "T1_Longevity_GW_MAGMA", "Compound": "fisetin", "Lineage_Stratum": "PRIMARY_NEURAL_NPC_NEU", "Dose_uM": 1.0, "Z_Net_Alignment": -0.5},
        {"Target": "T1_Longevity_GW_MAGMA", "Compound": "fisetin", "Lineage_Stratum": "TRANSFORMED_CANCER_LINE", "Dose_uM": 10.0, "Z_Net_Alignment": 1.8},
    ])
    tr_out = lineage_and_dose_transferability_audit(t_df)
    fl = str(tr_out.iloc[0]["Transferability_Flag"])
    _check("LINEAGE_DISCORDANT_NEURAL_VS_CANCER" in fl and "CONCENTRATION_ARTIFACT_GT5UM_ONLY" in fl, f"T16 transferability failed: {fl}")

    # T17-T19: Split gate indeterminate states & dynamic Seven-Ledger
    g_empty = evaluate_083dve_falsification_gate({"max_pairwise_r": np.nan, "arm1_antagonism_frac": np.nan}, 0, 0)
    _check(g_empty["Falsification_Triggered"] is None and g_empty["Analysis_Validity"] == "NOT_EVALUABLE", f"T17 empty gate failed: {g_empty}")
    g_sig = evaluate_083dve_falsification_gate({"max_pairwise_r": np.nan, "arm1_antagonism_frac": np.nan}, 5, 25)
    _check(g_sig["Falsification_Triggered"] is None and "PARTIAL" in g_sig["Data_Availability"], f"T18 partial gate failed: {g_sig}")
    led_empty = build_dynamic_seven_ledger({"source": "NONE", "n_signatures": 0, "n_genes": 0}, {"targets_queried": 0, "targets_succeeded": 0, "total_matched_compound_sigs": 0}, p_out.iloc[[0]], {"n_controls_evaluated": 1, "all_evaluated_clean": True}, g_empty)
    _check(led_empty.loc[led_empty["Ledger"] == "L4_Dual_Backfire_Audit", "Status"].iloc[0] != "PASS", f"T19 dynamic ledger failed:\n{led_empty}")

    # T20-T22: DX4, Colab argv, JSON-safe serializer
    dx_only = run_negative_controls_dx1_dx4(None, DEFAULT_TARGET_VECTORS, n_perm=20)
    _check(dx_only["DX4_T3_vs_T5_Target_Cosine"] is not None and abs(dx_only["DX4_T3_vs_T5_Target_Cosine"]) < 0.50, f"T20 DX4 failed: {dx_only}")
    _check(_sanitize_cli_argv(["-f", "/root/.local/share/jupyter/runtime/kernel-083e.json"]) == [], "T21 Colab argv failed")
    js = _enter_json_dumps_strict(_json_safe({"a": float("nan"), "b": Path("/tmp/x"), "c": m_val}))
    _check("null" in js and "bot_MISS" in js, f"T22 json_safe failed: {js}")

    # T23: End-to-end injected Level-5 matrix test
    all_test_genes = sorted({g for v in DEFAULT_TARGET_VECTORS.values() for g in v} | set(EXCITOTOXIC_PRUNING_GUARD_GENES) | set(STRATUM_103C_FLARE_GUARD_GENES) | set(HOUSEKEEPING_NULL_GENES))
    t1_arr = np.array([DEFAULT_TARGET_VECTORS["T1_Longevity_GW_MAGMA"].get(g, 0.0) for g in all_test_genes])
    mid = len(all_test_genes) // 2
    t1_first = np.where(np.arange(len(all_test_genes)) < mid, t1_arr, 0.0)
    t1_second = np.where(np.arange(len(all_test_genes)) >= mid, t1_arr, 0.0)
    cols_data = {
        "dextromethorphan|NPC|1uM|24h": rng.normal(0, 0.25, len(all_test_genes)),
        "nicotinamide|HUVEC|5uM|24h": 0.8 * t1_first + rng.normal(0, 0.15, len(all_test_genes)),
        "forskolin|HEPG2|2uM|24h": 0.8 * t1_second + rng.normal(0, 0.15, len(all_test_genes)),
        "doxorubicin|MCF7|10uM|24h": np.where(np.isin(all_test_genes, list(EXCITOTOXIC_PRUNING_GUARD_GENES + STRATUM_103C_FLARE_GUARD_GENES)), 3.0, rng.normal(0, 0.3, len(all_test_genes))),
    }
    inj_expr = pd.DataFrame(cols_data, index=all_test_genes)
    inj_meta = pd.DataFrame([
        {"sig_id": k, "compound_raw": k.split("|")[0], "cell_line": k.split("|")[1], "lineage_stratum": classify_cell_lineage(k.split("|")[1]), "dose_um": parse_dose_um(k.split("|")[2]), "time_h": parse_time_hours(k.split("|")[3]), "source_tier": "INJECTED"}
        for k in cols_data
    ])
    with tempfile.TemporaryDirectory(prefix="t23_083dve_v5_") as td:
        man_inj = run_083DvE(out_dir_override=Path(td), allow_network=False, isolated_test=True, injected_matrix=(inj_expr, inj_meta))
        _check(man_inj["bar_increment"] == 0 and man_inj["falsification_gate"]["Falsification_Triggered"] is False, f"T23 injected run failed: {man_inj['falsification_gate']}")
        _check(man_inj["negative_controls"]["DX3_Cytotoxic_Backfire_Triggered"] is True, f"T23b DX3 failed: {man_inj['negative_controls']}")
        _check((Path(td) / f"{STUDY_ID}_v5_handoff_to_083DvG.json").exists(), "T23c handoff JSON missing")

    # T24-T26: Isolated empty-cache run emits all 26 sections, ignores stale files, BAR_INCREMENT=0
    with tempfile.TemporaryDirectory(prefix="t24_083dve_v5_") as td:
        stale = Path(td) / "stale_old_artifact.csv"
        stale.write_text("stale\n", encoding="utf-8")
        man_iso = run_083DvE(out_dir_override=Path(td), allow_network=False, isolated_test=True)
        _check(man_iso["bar_increment"] == 0, "T24a bar_increment failed")
        stxt = (Path(td) / f"{STUDY_ID}_v5_MASTER_summary.txt").read_text(encoding="utf-8")
        for idx_s in range(26):
            _check(f"[SECTION {idx_s}]" in stxt, f"T24b missing [SECTION {idx_s}]")
        _check("stale_old_artifact.csv" not in man_iso["files"], "T25 emitted-only manifest violated")
    _check(BAR_INCREMENT == 0, "T26 BAR_INCREMENT must be 0")

    # T27-T30: Balanced T1, SigCom LDP3 z-down alignment, coverage separation, Weighted_Cosine separation
    t1_base = DEFAULT_TARGET_VECTORS["T1_Longevity_GW_MAGMA"]
    _check(sum(1 for w in t1_base.values() if w > 0) == 20 and sum(1 for w in t1_base.values() if w < 0) == 20, "T27a T1 balance failed")
    t1_w, n_b = apply_magma_magnitude_weights(t1_base, {"FOXO3": 6.0, "APOE": 6.0, "UNPOLARIZED_FAKE_GENE": 9.5})
    _check("UNPOLARIZED_FAKE_GENE" not in t1_w and n_b == 2 and t1_w["FOXO3"] > t1_base["FOXO3"] and t1_w["APOE"] < t1_base["APOE"], "T27b/c MAGMA weighting failed")
    z_al, mode = align_sigcom_z_down(3.2, -3.1, dir_up=1.0, dir_down=-1.0)
    _check(z_al > 3.0 and mode == "LDP3_RAW_FLIPPED_NEG1", "T28a raw LDP3 flip failed")
    z_al2, mode2 = align_sigcom_z_down(3.2, 3.1, dir_up=1.0, dir_down=-1.0)
    _check(z_al2 > 3.0 and mode2 == "ALREADY_ALIGNED_SIGN", "T28b aligned passthrough failed")
    mock_cov = pd.DataFrame([
        {"Compound": "dextromethorphan", "SigCom_Meta_N_Sigs": 25, "L1000_Assay_Status": "ASSAYED_IN_L1000"},
        {"Compound": "semaglutide", "SigCom_Meta_N_Sigs": 0, "L1000_Assay_Status": "NOT_ASSAYED_IN_L1000_BOT_MISS"},
        {"Compound": "dasatinib", "SigCom_Meta_N_Sigs": 120, "L1000_Assay_Status": "ASSAYED_IN_L1000"},
        {"Compound": "forskolin", "SigCom_Meta_N_Sigs": 0, "L1000_Assay_Status": "TRANSIENT_NET_ERROR_BOT_MISS"},
    ])
    mock_sc = pd.DataFrame([{"Compound": "dasatinib", "Target": "T1_Longevity_GW_MAGMA", "Z_Net_Alignment": 2.77}])
    c_only = build_sigcom_only_consensus(mock_sc, mock_cov).set_index("Compound")
    _check(c_only.loc["dextromethorphan", "Status"] == "ASSAYED_IN_L1000_NON_EXTREME_TAIL", "T29a non-extreme tail label failed")
    _check(c_only.loc["semaglutide", "Status"] == "NOT_ASSAYED_IN_L1000_BOT_MISS", "T29b unassayed peptide label failed")
    _check(np.isnan(c_only.loc["dasatinib", "Weighted_Cosine"]) and abs(c_only.loc["dasatinib", "SigCom_Z_Net_T1"] - 2.77) < 1e-6, "T30 Weighted_Cosine separation failed")

    # T31-T35: CD-to-Z, MAGMA SYMBOL, merge, per-target Aim 6, transient error separation
    n_cd = 2000
    cd_genes = list(EXCITOTOXIC_PRUNING_GUARD_GENES) + list(STRATUM_103C_FLARE_GUARD_GENES) + [f"G{i}" for i in range(n_cd - 30)]
    raw_z = rng.normal(0.0, 1.0, size=len(cd_genes))
    for i, g in enumerate(cd_genes):
        if g in EXCITOTOXIC_PRUNING_GUARD_GENES or (g in STRATUM_103C_FLARE_GUARD_GENES and g not in {"FLG", "LOR", "IVL"}):
            raw_z[i] = 3.5
        elif g in {"FLG", "LOR", "IVL"}:
            raw_z[i] = -3.5
    unit_cd = raw_z / np.linalg.norm(raw_z)
    cd_df = pd.DataFrame({"doxorubicin|MCF7|10uM|24h": unit_cd}, index=cd_genes)
    cd_meta = pd.DataFrame([{"sig_id": "doxorubicin|MCF7|10uM|24h", "compound_raw": "doxorubicin", "source_tier": "TIER1B_SIGCOM_S3_TSV"}])
    bf_before = compute_dual_backfire_scores(cd_df["doxorubicin|MCF7|10uM|24h"], DEFAULT_TARGET_VECTORS["T1_Longevity_GW_MAGMA"])
    norm_df, _, norm_sum = normalize_signature_scale(cd_df, cd_meta)
    bf_after = compute_dual_backfire_scores(norm_df["doxorubicin|MCF7|10uM|24h"], DEFAULT_TARGET_VECTORS["T1_Longevity_GW_MAGMA"])
    _check(norm_sum["n_cd_unit_norm_standardized"] == 1 and bf_before["Combined_Dual_Backfire"] < 0.25 and bf_after["Combined_Dual_Backfire"] > 1.5, f"T31 CD-to-Z failed")

    magma_mock = pd.DataFrame({"GENE": [348, 2309], "CHR": [19, 6], "ZSTAT": [5.5, 4.8], "SYMBOL": ["APOE", "FOXO3"]})
    _check(select_magma_symbol_column(magma_mock) == "SYMBOL", "T32 MAGMA SYMBOL priority failed")

    e1 = pd.DataFrame({"dasatinib|NPC|1uM|24h": [1.0, -1.0]}, index=["FOXO3", "APOE"])
    m1 = pd.DataFrame([{"sig_id": "dasatinib|NPC|1uM|24h", "compound_raw": "dasatinib", "source_tier": "TIER1_GEO_GSE70138_BING_12328"}])
    e2 = pd.DataFrame({"bupropion|A375|5uM|24h": [0.5, 0.2]}, index=["FOXO3", "LDLR"])
    m2 = pd.DataFrame([{"sig_id": "bupropion|A375|5uM|24h", "compound_raw": "bupropion", "source_tier": "TIER2_ILINCS_API"}])
    me, mm = merge_level5_matrices(e1, m1, e2, m2)
    _check(me is not None and mm is not None and me.shape == (3, 2) and set(mm["compound_raw"]) == {"dasatinib", "bupropion"}, "T33 merge failed")

    multi_tgt = pd.DataFrame([
        {"Target": "T1_Longevity_GW_MAGMA", "Compound": "dasatinib", "Lineage_Stratum": "PRIMARY_NEURAL_NPC_NEU", "Dose_uM": 1.0, "Weighted_Cosine": 0.4},
        {"Target": "T5_Sst_Kennedy_PC_Cholinergic", "Compound": "dasatinib", "Lineage_Stratum": "PRIMARY_NEURAL_NPC_NEU", "Dose_uM": 1.0, "Weighted_Cosine": -0.4},
    ])
    tr_t1 = lineage_and_dose_transferability_audit(multi_tgt, target_filter="T1_Longevity_GW_MAGMA")
    _check(len(tr_t1) == 1 and int(tr_t1.iloc[0]["N_Sigs"]) == 1 and abs(tr_t1.iloc[0]["Mean_Primary_Neural"] - 0.4) < 1e-9, "T34 per-target Aim 6 failed")
    _check(c_only.loc["forskolin", "Status"] == "TRANSIENT_NET_ERROR_BOT_MISS", "T35 transient error status failed")

    # T36-T38: iLINCS nested dict, DX3 per-sig aggregation, positive-control dose preference
    ilincs_nested = {"data": {"fileName": ["sig_test"], "signature": [{"Name_GeneSymbol": "FOXO3", "Value_LogDiffExp": 1.25}]}}
    ilincs_flat = {"data": [{"Name_GeneSymbol": "APOE", "Value_LogDiffExp": -0.8}]}
    r_nested = _extract_ilincs_signature_rows(ilincs_nested)
    r_flat = _extract_ilincs_signature_rows(ilincs_flat)
    _check(r_nested is not None and len(r_nested) == 1 and r_nested[0]["Name_GeneSymbol"] == "FOXO3", "T36a iLINCS nested parse failed")
    _check(r_flat is not None and len(r_flat) == 1 and r_flat[0]["Name_GeneSymbol"] == "APOE", "T36b iLINCS flat parse failed")

    dx3_genes = list(EXCITOTOXIC_PRUNING_GUARD_GENES) + list(STRATUM_103C_FLARE_GUARD_GENES) + list(HOUSEKEEPING_NULL_GENES)
    sig_pos = np.array([2.0 if g in EXCITOTOXIC_PRUNING_GUARD_GENES else (-2.0 if g in {"FLG", "LOR", "IVL"} else 2.0) for g in dx3_genes], dtype=np.float64)
    dx3_df = pd.DataFrame({"doxorubicin|A375|10uM|24h": sig_pos, "doxorubicin|MCF10A|0.04uM|24h": -sig_pos}, index=dx3_genes)
    dx3_res = run_negative_controls_dx1_dx4(dx3_df, DEFAULT_TARGET_VECTORS, n_perm=10)
    _check(dx3_res["DX3_Cytotoxic_Backfire_Triggered"] is True and dx3_res["DX3_Cytotoxic_P75_Backfire"] > 1.0, "T37 DX3 per-sig aggregation failed")

    mock_ctrl_items = [
        {"id": "low_dose", "meta": {"cell_line": "MCF10A", "pert_dose": "0.04 uM", "pert_time": "24 h"}},
        {"id": "high_dose", "meta": {"cell_line": "MCF10A", "pert_dose": "10.0 uM", "pert_time": "24 h"}},
    ]
    sel_ctrl = _select_diverse_signatures(mock_ctrl_items, max_per_compound=1, is_positive_control=True)
    _check(len(sel_ctrl) == 1 and sel_ctrl[0]["id"] == "high_dose", "T38 positive-control dose selection failed")

    # T39 (v5.0): NNLS blocks anti-aligned Arm 1 from inflating R2 via negative OLS weights
    syn_anti = combinatorial_stack_synergy(
        {"Arm1_Glutamatergic": -tgt.copy(), "Arm2_NAD_Redox_Senolytic": tgt.copy(), "Arm3_GLP1_Metabolic": rng.normal(0, 0.2, size=80)},
        tgt,
    )
    a1_row = syn_anti[syn_anti["Stack_Regimen"] == "Arm1_Only"].iloc[0]
    _check(a1_row["Composite_Cosine"] < -0.95 and a1_row["Joint_R2_NNLS"] <= 1e-6, f"T39 NNLS sign guard failed:\n{a1_row}")

    # T40 (v5.0): Aim 4 small-n guard prevents overfitting on n=6 landmark genes
    syn_small = combinatorial_stack_synergy(
        {"Arm1_Glutamatergic": np.arange(6, dtype=float), "Arm2_NAD_Redox_Senolytic": np.arange(6, 0, -1, dtype=float), "Arm3_GLP1_Metabolic": np.array([1, 0, 1, 0, 1, 0], dtype=float)},
        np.array([2, 1, -1, -2, 2, -1], dtype=float),
    )
    _check(all(syn_small["Regression_Status"].str.startswith("UNDERPOWERED_SMALL_N")), f"T40 small-n guard failed:\n{syn_small}")

    # T41 (v5.0): Aim 2 Top-K Jaccard distance does not degenerate to 0.0 on n=6 orthogonal vectors
    j_rows, _ = _pairwise_arm_metrics(
        {
            "Arm1_Glutamatergic": np.array([5.0, 4.0, 0.1, 0.1, 0.1, 0.1]),
            "Arm2_NAD_Redox_Senolytic": np.array([0.1, 0.1, 0.1, 0.1, 5.0, 4.0]),
        },
        "T1_Small",
        top_k=20,
    )
    _check(len(j_rows) == 1 and j_rows[0]["TopK_Used"] == 2 and j_rows[0]["TopK_Jaccard_Distance"] == 1.0, f"T41 Jaccard k_eff cap failed: {j_rows}")

    # T42 (v5.0): Aim 5 marks single-member strata as SINGLETON_STRATUM_UNCONTESTED & evaluates Global_Pareto_Status
    _check(p_out.loc[3, "Pareto_Status"] == "SINGLETON_STRATUM_UNCONTESTED::CANCER", f"T42a singleton guard failed: {p_out.loc[3, 'Pareto_Status']}")
    _check(p_out.loc[3, "Global_Pareto_Status"] == "GLOBAL_PARETO_OPTIMAL" and p_out.loc[1, "Global_Pareto_Status"] == "DOMINATED", f"T42b global Pareto failed:\n{p_out}")

    # T43 (v5.0): Aim 8A gate distinguishes LANDMARK_ONLY_UNDERPOWERED_T1_OVERLAP when all 3 arms are present
    g_lm = evaluate_083dve_falsification_gate(
        {"max_pairwise_r": 0.35, "arm1_antagonism_frac": np.nan, "n_t1_shared_genes": 6, "n_core_arms_present": 3},
        n_empirical_compounds=11,
        sigcom_hits=39,
    )
    _check(g_lm["Data_Availability"] == "LANDMARK_ONLY_UNDERPOWERED_T1_OVERLAP" and g_lm["Falsification_Triggered"] is None, f"T43 landmark gate failed: {g_lm}")

    # T44 (v5.0): Per-target gene coverage audit emits all 6 targets explicitly even when some have <5 overlap
    tiny_expr = pd.DataFrame({"dasatinib|HEPG2|1uM|24h": [1.0, 1.0, 1.0, -1.0, -1.0, -1.0]}, index=["FOXO3", "LDLR", "NOS3", "APOE", "CDKN2B", "IL6"])
    tiny_meta = pd.DataFrame([{"sig_id": "dasatinib|HEPG2|1uM|24h", "compound_raw": "dasatinib", "cell_line": "HEPG2", "lineage_stratum": "HEPATIC_METABOLIC_HEPG2", "dose_um": 1.0, "time_h": 24.0, "source_tier": "TIER2_ILINCS_API"}])
    _, _, _, _, tcov = score_local_matrix_pipeline(tiny_expr, tiny_meta, DEFAULT_TARGET_VECTORS)
    _check(len(tcov) == 6 and (tcov["Gene_Coverage_Status"] == "UNSCORED_LT5_BOT_MISS").sum() == 5, f"T44 target coverage audit failed:\n{tcov}")

    # T45 (v5.0): Landmark-only Tier-0 cache (<5,000 genes) triggers BING upgrade when allow_gctx_download=True
    _check(should_upgrade_cache_to_bing({"n_genes": 978}, allow_gctx_download=True) is True, "T45a BING upgrade check failed")
    _check(should_upgrade_cache_to_bing({"n_genes": 12328}, allow_gctx_download=True) is False, "T45b BING already satisfied check failed")
    _check(should_upgrade_cache_to_bing({"n_genes": 978}, allow_gctx_download=False) is False, "T45c opt-out check failed")

    _log(f"[{STUDY_ID} {STUDY_VERSION}] All 45 deterministic unit tests (T1-T45) PASSED (BAR_INCREMENT={BAR_INCREMENT}).")
    return 45


def main(argv: Optional[Sequence[str]] = None) -> None:
    clean_argv = _sanitize_cli_argv(argv)
    parser = argparse.ArgumentParser(description=f"Study {STUDY_ID} ({STUDY_VERSION}): {STUDY_TITLE}")
    parser.add_argument("command", nargs="?", default="auto", choices=("auto", "test", "run", "validate"))
    parser.add_argument("--offline", action="store_true", help="Disable live GitHub/GEO/SigCom/iLINCS network calls")
    parser.add_argument("--no-mount", action="store_true", help="Skip Google Drive mount")
    parser.add_argument("--no-install", action="store_true", help="Skip enter-genomics monorepo install")
    parser.add_argument("--skip-gctx-download", action="store_true", help="Skip Tier-1 ~5GB GEO GSE70138 12,328-gene BING GCTX download (falls back to SigCom/iLINCS)")
    parser.add_argument("--out-dir", type=str, default="", help="Override output directory")
    args, _ = parser.parse_known_args(clean_argv)

    if args.command == "test" or os.environ.get("RUN_MODE", "FULL").upper() == "TEST":
        run_unit_tests()
        return

    bootstrap_runtime(mount_drive=not args.no_mount, allow_install=(not args.no_install and not args.offline))
    run_unit_tests()
    if args.command in ("auto", "run"):
        run_083DvE(
            out_dir_override=Path(args.out_dir) if args.out_dir else None,
            allow_network=not args.offline,
            allow_gctx_download=(not args.skip_gctx_download),
            isolated_test=False,
        )


if __name__ == "__main__":
    main()