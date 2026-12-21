#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 105B (Revision 105B-R2, v2.0.0)
Common governance, enter-genomics bindings, 96 frozen gene modules (24 axes),
48 prespecified hypotheses, 24 forensic audits, and ENTER-SIS 4.4 helpers.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import time
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# Workspace & Data Paths (portable, repo-relative, env-overridable)
# ---------------------------------------------------------------------------
REPO_ROOT = Path(
    os.environ.get("ENTER_CONJECTURES_ROOT", str(Path(__file__).resolve().parents[3]))
)
WORK_ROOT = Path(os.environ.get("SUITE_105B_WORK_ROOT", str(REPO_ROOT)))
DATA_DIR = Path(os.environ.get("SUITE_105B_DATA_DIR", str(WORK_ROOT / "data" / "105B")))
SHARED_106B_DATA = Path(
    os.environ.get("SUITE_106B_DATA_DIR", str(WORK_ROOT / "data" / "106B"))
)
SHARED_106A_CACHE = Path(
    os.environ.get("SUITE_106A_CACHE_DIR", str(WORK_ROOT / "data" / "106A"))
)
RESULTS_DIR = Path(
    os.environ.get("SUITE_105B_RESULTS_DIR", str(REPO_ROOT / "results" / "105B"))
)
FIG_DIR = RESULTS_DIR / "figures"
CONFIG_DIR = Path(
    os.environ.get("SUITE_105B_CONFIG_DIR", str(REPO_ROOT / "config" / "105B"))
)
TEST_DIR = REPO_ROOT / "tests"
OUTPUT_DIR = Path(os.environ.get("SUITE_105B_OUTPUT_DIR", str(RESULTS_DIR)))


def ensure_workspace_dirs() -> None:
    """Create workspace directories on demand (never unconditionally on import)."""
    for _d in (DATA_DIR, RESULTS_DIR, FIG_DIR, CONFIG_DIR, OUTPUT_DIR):
        _d.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Attach optional cheungngo/enter-genomics packages when configured via env
# ---------------------------------------------------------------------------
_eg_root_env = os.environ.get("ENTER_GENOMICS_ROOT", "").strip()
ENTER_GENOMICS_ROOT = Path(_eg_root_env) if _eg_root_env else None
_cgr_src_env = os.environ.get("CGR_ENTER_SRC", "").strip()
CGR_ENTER_SRC = Path(_cgr_src_env) if _cgr_src_env else None
if ENTER_GENOMICS_ROOT is not None and ENTER_GENOMICS_ROOT.is_dir():
    for _pkg in sorted(ENTER_GENOMICS_ROOT.glob("*/src")):
        if str(_pkg) not in sys.path:
            sys.path.insert(0, str(_pkg))
if CGR_ENTER_SRC is not None and CGR_ENTER_SRC.is_dir() and str(CGR_ENTER_SRC) not in sys.path:
    sys.path.insert(0, str(CGR_ENTER_SRC))

ENTER_GENOMICS_MODULES: Dict[str, str] = {}
for _mod_name in (
    "enter_core",
    "enter_coloc",
    "enter_magma",
    "enter_mr",
    "enter_fmap",
    "enter_cell",
    "enter_spatial",
    "enter_prs",
    "cgr_enter",
):
    try:
        _m = __import__(_mod_name)
        ENTER_GENOMICS_MODULES[_mod_name] = getattr(_m, "__version__", "loaded")
    except Exception as _e:
        ENTER_GENOMICS_MODULES[_mod_name] = f"unavailable:{type(_e).__name__}"

# ---------------------------------------------------------------------------
# Governance Contract (105B-R2 / ENTER-SIS 4.4)
# ---------------------------------------------------------------------------
GOVERNANCE = {
    "programme": "EC-2026",
    "suite": "105B",
    "revision": "105B-R2",
    "version": "2.0.0",
    "specification_target": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_ALLOWED": False,
    "ACCOUNT_REQUIRED_DATA_ALLOWED": False,
    "PRIVATE_DRIVE_REQUIRED": False,
    "AUTHOR_REQUEST_REQUIRED": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "SILENT_IMPUTATION": False,
    "DONOR_LEVEL_INFERENCE": True,
    "BAR_INCREMENT": 0,
    "STRICT_RFC8259_JSON": True,
    "primary_bh_fdr": 0.05,
    "primary_confidence_interval": 0.95,
    "exploratory_permutations": 1000,
    "confirmatory_permutations": 10000,
    "bootstrap_iterations": 2000,
    "matched_negative_control_panels": 500,
}

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# ---------------------------------------------------------------------------
# 24 Biological Axes & 96 Frozen Gene Modules (4 submodules per axis)
# ---------------------------------------------------------------------------
AXES_24: Dict[str, Dict[str, Any]] = {
    "MR01": {
        "theme": "Synaptic plasticity",
        "submodules": {
            "MR01_LTP": ["HOMER1", "CAMK2A", "CAMK2B", "GRIN1", "GRIN2A", "PRKCA", "ARC"],
            "MR01_LTD": ["GRM5", "GRM1", "PPP3CA", "PPP1CA", "PICK1", "GRIA2"],
            "MR01_CREB": ["CREB1", "CREBBP", "EP300", "ATF4", "FOS", "EGR1", "NPAS4"],
            "MR01_BDNF": ["BDNF", "NTRK2", "NGFR", "SORT1", "NTF3", "VGF"],
        },
    },
    "MR02": {
        "theme": "TrkB-mTOR",
        "submodules": {
            "MR02_TrkB": ["NTRK2", "SHC1", "GRB2", "SOS1", "PLCG1", "PIK3CA"],
            "MR02_AKT": ["AKT1", "AKT2", "AKT3", "PDPK1", "PTEN", "GSK3B"],
            "MR02_mTOR": ["MTOR", "RPTOR", "RICTOR", "TSC1", "TSC2", "RHEB"],
            "MR02_Translation": ["RPS6KB1", "EIF4EBP1", "EIF4E", "EIF4G1", "EEF2", "RPS6"],
        },
    },
    "MR03": {
        "theme": "Glutamate receptors",
        "submodules": {
            "MR03_NMDA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIN3A"],
            "MR03_AMPA": ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG8"],
            "MR03_Kainate": ["GRIK1", "GRIK2", "GRIK3", "GRIK4", "GRIK5"],
            "MR03_Metabotropic": ["GRM1", "GRM2", "GRM3", "GRM4", "GRM5", "GRM7", "GRM8"],
        },
    },
    "MR04": {
        "theme": "Glutamate cycling",
        "submodules": {
            "MR04_EAAT": ["SLC1A2", "SLC1A3", "SLC1A1", "SLC1A6", "SLC7A11"],
            "MR04_Glutamine": ["GLUL", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5"],
            "MR04_GLS": ["GLS", "GLS2", "GLUD1", "GLUD2", "GOT1", "GOT2"],
            "MR04_Vesicular": ["SLC17A6", "SLC17A7", "SLC17A8", "SYT1", "VAMP2", "SNAP25"],
        },
    },
    "MR05": {
        "theme": "Synaptic architecture",
        "submodules": {
            "MR05_Scaffolds": ["DLG4", "DLG3", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2"],
            "MR05_Adhesion": ["NRXN1", "NRXN2", "NRXN3", "NLGN1", "NLGN2", "NLGN3", "CNTNAP2"],
            "MR05_PSD": ["SYNGAP1", "GRIP1", "PICK1", "BEGAIN", "DLGAP1", "DLGAP2"],
            "MR05_Spines": ["SYN1", "SYN2", "SV2A", "CFL1", "ACTB", "RAC1", "PAK1"],
        },
    },
    "MR06": {
        "theme": "Inhibitory neurotransmission",
        "submodules": {
            "MR06_GABA": ["GAD1", "GAD2", "SLC32A1", "SLC6A1", "GABRA1", "GABRB2", "GABRG2"],
            "MR06_PV": ["PVALB", "KCNC1", "KCNC2", "ERBB4", "SYT2", "TAC1"],
            "MR06_SST": ["SST", "NPY", "CORT", "CALB1", "GRIK1", "CHODL"],
            "MR06_InterneuronMat": ["LHX6", "SOX6", "DLX1", "DLX2", "VIP", "CALB2"],
        },
    },
    "MR07": {
        "theme": "Chloride and ion balance",
        "submodules": {
            "MR07_KCC2": ["SLC12A5", "WNK1", "WNK3", "OXSR1", "STK39"],
            "MR07_NKCC1": ["SLC12A2", "SLC12A1", "SLC12A4", "SLC12A6", "SLC12A7"],
            "MR07_Sodium": ["SCN1A", "SCN2A", "SCN8A", "ATP1A1", "ATP1A2", "ATP1A3"],
            "MR07_Potassium": ["KCNJ10", "KCNQ2", "KCNQ3", "KCNA1", "KCNA2", "KCNB1"],
        },
    },
    "MR08": {
        "theme": "Calcium-associated biology",
        "submodules": {
            "MR08_ER": ["ATP2A2", "ATP2A3", "ITPR1", "ITPR2", "ITPR3", "RYR2", "CALR"],
            "MR08_CaEntry": ["ORAI1", "ORAI2", "STIM1", "STIM2", "TRPC1", "TRPC3"],
            "MR08_Channels": ["CACNA1C", "CACNA1D", "CACNA1G", "CACNA1I", "CACNB2", "CACNA2D1"],
            "MR08_Contacts": ["MFN2", "VDAC1", "HSPA9", "VAPB", "RMDN3", "MCU", "MICU1"],
        },
    },
    "MR09": {
        "theme": "Astrocyte maintenance",
        "submodules": {
            "MR09_Uptake": ["SLC1A2", "SLC1A3", "KCNJ10", "AQP4", "GJA1", "GJB6"],
            "MR09_Metabolic": ["GLUL", "PYGB", "SLC2A1", "LDHA", "LDHB", "SLC16A1"],
            "MR09_Identity": ["GFAP", "ALDH1L1", "SOX9", "S100B", "VIM", "CLU"],
            "MR09_Redox": ["SLC7A11", "GCLC", "GCLM", "GSS", "NFE2L2", "HMOX1"],
        },
    },
    "MR10": {
        "theme": "Oligodendrocyte maintenance",
        "submodules": {
            "MR10_OPC": ["PDGFRA", "CSPG4", "SOX10", "OLIG1", "OLIG2", "NKX2-2"],
            "MR10_Diff": ["MYRF", "TCF7L2", "ENPP6", "GPR17", "BCAS1", "CNP"],
            "MR10_Myelin": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CLDN11"],
            "MR10_WhiteMatter": ["ERMN", "OPALIN", "TF", "FA2H", "UGT8", "MAL"],
        },
    },
    "MR11": {
        "theme": "Lipid metabolism",
        "submodules": {
            "MR11_Cholesterol": ["HMGCR", "HMGCS1", "SREBF2", "DHCR24", "SQLE", "CYP46A1"],
            "MR11_Kennedy": ["CHPT1", "CHKA", "CHKB", "PCYT1A", "PCYT1B", "CEPT1"],
            "MR11_Phospholipids": ["PEMT", "PISD", "PTDSS1", "CDS1", "AGPAT1", "LPCAT1"],
            "MR11_Transport": ["ABCA8", "ABCA1", "ABCG1", "APOE", "LDLR", "LRP1"],
        },
    },
    "MR12": {
        "theme": "Mitochondrial respiration",
        "submodules": {
            "MR12_CI": ["NDUFA6", "NDUFS1", "NDUFS2", "NDUFV1", "NDUFB8", "NDUFA9"],
            "MR12_CII": ["SDHA", "SDHB", "SDHC", "SDHD"],
            "MR12_CIII": ["UQCRC1", "UQCRC2", "UQCRFS1", "CYC1", "UQCRB"],
            "MR12_CIV_V": ["COX4I1", "COX5A", "COX6C", "ATP5F1A", "ATP5F1B", "SLC25A3"],
        },
    },
    "MR13": {
        "theme": "Mitochondrial maintenance",
        "submodules": {
            "MR13_mtRNA": ["LRPPRC", "TFAM", "POLRMT", "TWNK", "POLG", "MRPL12"],
            "MR13_Dynamics": ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "MFF"],
            "MR13_Mitophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "OPTN"],
            "MR13_ERContacts": ["VDAC1", "VDAC2", "HSPA9", "MICOS13", "IMMT", "CHCHD3"],
        },
    },
    "MR14": {
        "theme": "NAD-associated biology",
        "submodules": {
            "MR14_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2"],
            "MR14_Synthesis": ["NAPRT", "NADSYN1", "QPRT", "IDO1", "KMO", "KYNU"],
            "MR14_Consumption": ["CD38", "BST1", "PARP1", "PARP2", "SARM1"],
            "MR14_Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6"],
        },
    },
    "MR15": {
        "theme": "Oxidative resilience",
        "submodules": {
            "MR15_GSH": ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "SLC7A11"],
            "MR15_Peroxide": ["SOD1", "SOD2", "CAT", "PRDX1", "PRDX2", "PRDX3", "PRDX5"],
            "MR15_Thioredoxin": ["TXN", "TXN2", "TXNRD1", "TXNRD2", "GLRX", "GLRX2"],
            "MR15_RedoxHub": ["IDH2", "IDH1", "G6PD", "NQO1", "KEAP1", "NFE2L2"],
        },
    },
    "MR16": {
        "theme": "Protein maintenance",
        "submodules": {
            "MR16_CCT": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
            "MR16_HSP": ["HSPA1A", "HSPA8", "HSP90AA1", "HSP90AB1", "HSPB1", "DNAJB1"],
            "MR16_Proteasome": ["PSMA1", "PSMB5", "PSMC1", "PSMD1", "UBE2D1", "UBB"],
            "MR16_Autophagy": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "ULK1", "LAMP2"],
        },
    },
    "MR17": {
        "theme": "Polyamine and translation",
        "submodules": {
            "MR17_Synthesis": ["ODC1", "SRM", "SMS", "AMD1", "ARG2", "AZIN1"],
            "MR17_Catabolism": ["SAT1", "SMOX", "PAOX", "OAZ1", "OAZ2"],
            "MR17_Hypusination": ["EIF5A", "EIF5A2", "DHPS", "DOHH"],
            "MR17_EIF": ["EIF2S1", "EIF2B1", "EIF3A", "EIF4A1", "EIF4B", "RPL13"],
        },
    },
    "MR18": {
        "theme": "Neuroimmune architecture",
        "submodules": {
            "MR18_Microglia": ["AIF1", "P2RY12", "TMEM119", "CX3CR1", "TREM2", "TYROBP", "SPI1"],
            "MR18_Complement": ["C1QA", "C1QB", "C1QC", "C3", "C4A", "C4B"],
            "MR18_Cytokines": ["IL1B", "IL6", "TNF", "CCL2", "CD40", "NFKB1"],
            "MR18_ImmuneReg": ["CD200", "CD200R1", "TGFB1", "CSF1R", "CD68", "HLA-DRA"],
        },
    },
    "MR19": {
        "theme": "Neurovascular unit",
        "submodules": {
            "MR19_Endothelium": ["PECAM1", "VWF", "CDH5", "FLT1", "KDR", "ERG"],
            "MR19_Pericytes": ["PDGFRB", "RGS5", "CSPG4", "MCAM", "ANPEP", "NOTCH3"],
            "MR19_BBB": ["CLDN5", "OCLN", "TJP1", "ABCB1", "ABCG2", "SLC2A1"],
            "MR19_VascularOrg": ["AQP4", "COL4A1", "COL4A2", "LAMA2", "FN1", "CD40"],
        },
    },
    "MR20": {
        "theme": "DNA maintenance",
        "submodules": {
            "MR20_BER": ["OGG1", "APEX1", "XRCC1", "POLB", "LIG3", "PARP1"],
            "MR20_NER": ["ERCC1", "ERCC2", "ERCC3", "XPA", "XPC", "DDB2"],
            "MR20_HR": ["BRCA1", "BRCA2", "RAD51", "RAD50", "MRE11", "NBN"],
            "MR20_DDR": ["ATM", "ATR", "TP53", "CHEK1", "CHEK2", "H2AX"],
        },
    },
    "MR21": {
        "theme": "Chromatin regulation",
        "submodules": {
            "MR21_DNMT": ["DNMT1", "DNMT3A", "DNMT3B", "UHRF1", "MECP2", "MBD2"],
            "MR21_TET": ["TET1", "TET2", "TET3", "TDG", "GADD45A", "GADD45B"],
            "MR21_Polycomb": ["EZH2", "EED", "SUZ12", "JARID2", "BMI1", "RING1"],
            "MR21_Access": ["SMARCA4", "ARID1A", "CHD8", "KMT2A", "KDM6A", "HDAC2"],
        },
    },
    "MR22": {
        "theme": "Biological ageing",
        "submodules": {
            "MR22_Clocks": ["ELOVL2", "FHL2", "KLF14", "EDARADD", "PENK", "TRIM59"],
            "MR22_Variability": ["CDKN2A", "CDKN1A", "LMNB1", "HMGB1", "IGFBP7", "GDF15"],
            "MR22_DevTiming": ["DCX", "SOX2", "PAX6", "NEUROD1", "RBFOX3", "MAP2"],
            "MR22_Maintenance": ["FOXO3", "KL", "TERT", "TERF1", "TERF2", "WRN"],
        },
    },
    "MR23": {
        "theme": "Spatial organization",
        "submodules": {
            "MR23_Layers": ["CUX2", "RORB", "PCP4", "FEZF2", "FOXP2", "RELN"],
            "MR23_Neuropil": ["SNAP25", "SYP", "CAMK2A", "MAP2", "NEFL", "NEFM"],
            "MR23_Neighborhood": ["NT5E", "ENTPD1", "P2RY12", "SLC1A2", "SLC7A11", "AQP4"],
            "MR23_WhiteMatter": ["MOBP", "MBP", "PLP1", "MOG", "OLIG2", "ABCA8"],
        },
    },
    "MR24": {
        "theme": "Cross-disorder resilience",
        "submodules": {
            "MR24_Persistence": ["HOMER1", "SLC7A11", "SLC1A2", "GLUL", "MAPK3", "PDE4B"],
            "MR24_Compensation": ["BDNF", "NTRK2", "NAMPT", "NMNAT2", "NFE2L2", "SOD2"],
            "MR24_Specificity": ["ABCB1", "OCLN", "CHPT1", "SPI1", "CD40", "NRXN2"],
            "MR24_Replication": ["GRIN2A", "ERBB4", "SLC12A5", "ATP2A2", "ABCA8", "PDE4D"],
        },
    },
}

# Flatten 96 frozen modules
FROZEN_MODULES_96: Dict[str, List[str]] = {}
for _ax_id, _ax in AXES_24.items():
    for _sub_id, _genes in _ax["submodules"].items():
        FROZEN_MODULES_96[_sub_id] = list(dict.fromkeys(_genes))

if len(AXES_24) != 24:
    raise RuntimeError(f"Expected 24 axes, got {len(AXES_24)}")
if len(FROZEN_MODULES_96) != 96:
    raise RuntimeError(f"Expected 96 modules, got {len(FROZEN_MODULES_96)}")

CANDIDATE_PANEL: Dict[str, List[str]] = {
    "Principal_105A_anchors": ["HOMER1", "ABCB1", "OCLN", "SLC7A11", "CHPT1", "SPI1"],
    "Glutamate_clearance": ["SLC1A2", "SLC1A3", "GLUL"],
    "Glutamine_transport": ["SLC38A1", "SLC38A3", "GLS"],
    "Synaptic_plasticity": ["BDNF", "NTRK2", "CREB1", "CAMK2A"],
    "Synaptic_structure": ["SHANK1", "NRXN2", "DLG4", "SYN2"],
    "Glutamate_receptors": ["GRIN1", "GRIN2A", "GRIN2B", "GRIK3"],
    "AMPA": ["GRIA1", "GRIA2"],
    "EI_chloride": ["SLC12A2", "SLC12A5"],
    "Calcium": ["ATP2A2", "ITPR1", "ORAI1", "CACNA1G"],
    "NAD_associated": ["NAMPT", "NMNAT2", "SIRT3", "SARM1"],
    "Mitochondrial": ["IDH2", "SLC25A3", "NDUFA6", "COX5A"],
    "Oligodendrocytes": ["OLIG2", "ABCA8", "MOG", "MOBP"],
    "Microglia": ["CD40", "TREM2", "P2RY12", "C1QA"],
    "Neurovascular": ["CLDN5", "PECAM1", "VWF", "AQP4"],
    "Polyamine": ["ODC1", "SRM", "EIF5A", "DHPS"],
    "Epigenetics": ["JARID2", "DNMT1", "TET2"],
    "Pharmacological_anchors": ["PDE4B", "PDE4D"],
}

ALL_CANDIDATE_GENES: List[str] = list(
    dict.fromkeys(g for genes in CANDIDATE_PANEL.values() for g in genes)
)

# ---------------------------------------------------------------------------
# 48 Prespecified Hypotheses (105B-H01 to 105B-H48)
# ---------------------------------------------------------------------------
HYPOTHESES_48: List[Dict[str, str]] = [
    {"id": "105B-H01", "study": "105BvA", "axis": "MR23", "claim": "AD-associated and psychiatric-associated gene sets exhibit divergent spatial enrichment distributions across cortical layers."},
    {"id": "105B-H02", "study": "105BvA", "axis": "MR23", "claim": "AD vs psychiatric spatial enrichment divergence persists after accounting for cell-type composition and spatial autocorrelation."},
    {"id": "105B-H03", "study": "105BvB", "axis": "MR23", "claim": "Spatial coupling of glutamatergic and resilience modules decays monotonically across multiscale neighborhoods (k=0,1,6,12,18,36)."},
    {"id": "105B-H04", "study": "105BvB", "axis": "MR23", "claim": "Within-donor neighborhood retention exceeds layer-preserving and tissue-mask-preserving spatial nulls."},
    {"id": "105B-H05", "study": "105BvC", "axis": "MR09", "claim": "Donor-collapsed SLC7A11 x Astro_Glutamate_Cycle coupling is reduced in SCZ dlPFC (re-testing 105AvB t=-2.653, p=0.0052)."},
    {"id": "105B-H06", "study": "105BvC", "axis": "MR09", "claim": "Diagnosis-by-sex interaction modulates SLC7A11-glutamate uncoupling while explicitly flagging allele-specific XCI as bot_MISS."},
    {"id": "105B-H07", "study": "105BvD", "axis": "MR04", "claim": "SCZ alters spatial coordination between astrocytic glutamate clearance (SLC1A2/GLUL) and neuronal glutamate synthesis/receptors."},
    {"id": "105B-H08", "study": "105BvD", "axis": "MR04", "claim": "SLC7A11 uncoupling persists after driver-gene removal from overlapping astrocyte/redox modules."},
    {"id": "105B-H09", "study": "105BvE", "axis": "MR08", "claim": "ER calcium handling (ATP2A2/ITPR1/ORAI1/MFN2) is dysregulated in SCZ cortex and couples with mitochondrial maintenance."},
    {"id": "105B-H10", "study": "105BvE", "axis": "MR12", "claim": "108BvG OXPHOS-adjustment test: mitochondrial RNA maintenance association shifts direction or magnitude after OXPHOS adjustment."},
    {"id": "105B-H11", "study": "105BvF", "axis": "MR14", "claim": "NAD salvage/consumption transcriptional ratio (NAMPT/NMNAT2 vs CD38/PARP1/SARM1) differs between psychiatric and neurodegenerative cohorts."},
    {"id": "105B-H12", "study": "105BvF", "axis": "MR15", "claim": "NAD-redox transcriptional balance remains associated with glutathione/mitochondrial maintenance after OXPHOS adjustment."},
    {"id": "105B-H13", "study": "105BvG", "axis": "MR01", "claim": "HOMER1 exhibits allele-aligned cross-disorder genetic divergence between SCZ and MDD (re-evaluating 105AvC Z_diff=+3.629)."},
    {"id": "105B-H14", "study": "105BvG", "axis": "MR24", "claim": "Cross-disorder genetic correlation separates psychiatric (SCZ/BD/MDD) from neurodegenerative (AD/ALS) candidate loci."},
    {"id": "105B-H15", "study": "105BvH", "axis": "MR24", "claim": "Brain cell-type cis-eQTL colocalization (enter_coloc ABF/SuSiE) identifies shared signals (PP.H4>=0.80) at prioritized 105B loci."},
    {"id": "105B-H16", "study": "105BvH", "axis": "MR21", "claim": "Brain mQTL vs eQTL colocalization concordance distinguishes regulatory classes and flags weak/incomplete regions as bot_MISS."},
    {"id": "105B-H17", "study": "105BvI", "axis": "MR05", "claim": "eQTL Catalogue R8 splicing/isoform QTL inventory covers prioritized 105B genes (HOMER1, SLC1A2, GRIN2A, NRXN2, ERBB4) across brain tissues."},
    {"id": "105B-H18", "study": "105BvI", "axis": "MR05", "claim": "Transcript-specific splicing regulatory specificity diverges from gene-level eQTL signals at synaptic/transporter loci."},
    {"id": "105B-H19", "study": "105BvJ", "axis": "MR23", "claim": "SEA-AD public multi-region inventory establishes exact RNA, ATAC, spatial, and pathology donor overlap across cortical and subcortical regions."},
    {"id": "105B-H20", "study": "105BvJ", "axis": "MR24", "claim": "Continuous pseudoprogression and Braak/CERAD pathology correlate with cognitive decline and regional vulnerability in SEA-AD donors."},
    {"id": "105B-H21", "study": "105BvK", "axis": "MR18", "claim": "Quantitative IBA1, amyloid (6e10), and tau (AT8) neuropathology correlate with microglial/cognitive burden in SEA-AD."},
    {"id": "105B-H22", "study": "105BvK", "axis": "MR18", "claim": "Re-audit of legacy 56.7% IBA1 mediation shows cross-sectional statistical decomposition cannot prove causal laminar disruption."},
    {"id": "105B-H23", "study": "105BvL", "axis": "MR19", "claim": "Cortical L5 vs L4 transcriptional vulnerability couples with neurovascular unit markers (CLDN5/OCLN/ABCB1/AQP4) in dlPFC/MTG."},
    {"id": "105B-H24", "study": "105BvL", "axis": "MR19", "claim": "Noncortical caudate (CaH) is explicitly excluded from cortical L5-L4 laminar contrasts (bot_MISS[NONCORTICAL_LAYER_CONTRAST])."},
    {"id": "105B-H25", "study": "105BvM", "axis": "MR22", "claim": "LTP/synaptic (HOMER1/CAMK2A) and astrocyte-metabolism (SLC1A2/GLUL) modules undergo pronounced prenatal-to-postnatal upregulation in BrainSpan."},
    {"id": "105B-H26", "study": "105BvM", "axis": "MR10", "claim": "Glial maturation (OLIG2/MOG) and neurovascular modules show distinct developmental onset/peak trajectories robust to leave-one-donor-out."},
    {"id": "105B-H27", "study": "105BvN", "axis": "MR21", "claim": "SCZ cortical DNA methylation (GSE61380/GSE280053/106AvA-C) exhibits mean-shift (DMP) and variance-shift (VMP) orthogonality."},
    {"id": "105B-H28", "study": "105BvN", "axis": "MR21", "claim": "Candidate 105B loci show directional DNAm polarity across brain and blood cohorts after cell-composition adjustment."},
    {"id": "105B-H29", "study": "105BvO", "axis": "MR22", "claim": "Epigenetic age acceleration (Horvath/Cortical clocks) and diagnosis-by-age interaction are calibrated against cell composition."},
    {"id": "105B-H30", "study": "105BvO", "axis": "MR22", "claim": "Subtelomeric (0-1 Mb / 1-5 Mb) methylation enrichment is tested against chromosome-arm and CpG-density matched nulls with telomere ceiling."},
    {"id": "105B-H31", "study": "105BvP", "axis": "MR24", "claim": "Direct cross-diagnosis contrasts (SCZ vs BD, SCZ vs MDD, BD vs MDD) in GSE53987 separate shared from SCZ-specific transcriptional modules."},
    {"id": "105B-H32", "study": "105BvP", "axis": "MR24", "claim": "Diagnosis-by-region interactions across PFC, HIP, and STR reveal region-specific psychiatric polarity in GSE53987."},
    {"id": "105B-H33", "study": "105BvQ", "axis": "MR24", "claim": "ALS/FTD prefrontal expression (GSE314526) shares glutamatergic/mitochondrial/proteostasis convergence with AD and psychiatric cohorts."},
    {"id": "105B-H34", "study": "105BvQ", "axis": "MR09", "claim": "SLC7A11 and L5-IT vs L5-ET neuronal markers show disorder-dependent concordance across AD, ALS/FTD, and SCZ."},
    {"id": "105B-H35", "study": "105BvR", "axis": "MR07", "claim": "E/I chloride homeostasis (SLC12A5/SLC12A2) and GABAergic markers show coordinated dysregulation across psychiatric and neurodegenerative cohorts."},
    {"id": "105B-H36", "study": "105BvR", "axis": "MR16", "claim": "CCT chaperonin subunit coordination (TCP1/CCT2-8) and polyamine-hypusination (ODC1/EIF5A/DHPS) remain coupled after translation adjustment."},
    {"id": "105B-H37", "study": "105BvS", "axis": "MR10", "claim": "Oligodendrocyte myelin and lipid transport modules (MBP/PLP1/ABCA8/CHPT1) distinguish gray-matter from white-matter resilience in HumanPilot/GSE107638."},
    {"id": "105B-H38", "study": "105BvS", "axis": "MR11", "claim": "White-matter lipid resilience signal persists after ABCA8 driver-gene removal and OLIG2 vs NeuN compartment stratification."},
    {"id": "105B-H39", "study": "105BvT", "axis": "MR24", "claim": "Measured LINCS/L1000 chemical signatures for prespecified compounds (Roflumilast, Memantine, Metformin, Sulforaphane, NAC, Ceftriaxone, Riluzole) are audited without missing-as-zero imputation."},
    {"id": "105B-H40", "study": "105BvT", "axis": "MR24", "claim": "PDE4B vs PDE4D genetic/chemical signature comparison is strictly framed as a retrospective molecular audit, not systemic toxicity proof."},
    {"id": "105B-H41", "study": "105BvU", "axis": "MR24", "claim": "Live openFDA FAERS True-Primary-Suspect audit re-evaluates depression/suicidality reporting proportions for Roflumilast (legacy 6.38%) vs Memantine and Metformin (legacy 0.00%)."},
    {"id": "105B-H42", "study": "105BvU", "axis": "MR24", "claim": "ClinicalTrials.gov v2 registry audit catalogs active/completed psychiatric and neurodegenerative trials across all 7 candidate compounds."},
    {"id": "105B-H43", "study": "105BvV", "axis": "MR24", "claim": "Leakage-free donor-grouped nested 5x5 CV and LORO-CV quantify generalization of molecular resilience signatures in GSE53987 and GSE307403."},
    {"id": "105B-H44", "study": "105BvV", "axis": "MR24", "claim": "Resilience signature AUROC/R2 is benchmarked against 500 matched random-gene negative-control panels, donor-label permutations, and covariate-only baselines."},
    {"id": "105B-H45", "study": "105BvW", "axis": "MR24", "claim": "All 24 mandatory forensic audits (105B-AUDIT-01 to 105B-AUDIT-24) are executed and documented with zero silent failures."},
    {"id": "105B-H46", "study": "105BvW", "axis": "MR24", "claim": "Mechanistic ceilings and bot_MISS sentinels downgrade unsupported causal or clinical claims across all 24 research modules."},
    {"id": "105B-H47", "study": "105BvX", "axis": "MR24", "claim": "Two-axis automated grading (S1-S4 x A+-M) synthesizes all 48 hypotheses and 96 modules into a cryptographic SHA-256 Resilience Atlas."},
    {"id": "105B-H48", "study": "105BvX", "axis": "MR24", "claim": "Cross-track integration distinguishes disorder-specific spatial/genetic signatures from shared neuronal-glial resilience mechanisms."},
]
if len(HYPOTHESES_48) != 48:
    raise RuntimeError(f"Expected 48 hypotheses, got {len(HYPOTHESES_48)}")

# ---------------------------------------------------------------------------
# 24 Mandatory Audits (105B-AUDIT-01 to 105B-AUDIT-24)
# ---------------------------------------------------------------------------
MANDATORY_AUDITS_24: List[Tuple[str, str]] = [
    ("105B-AUDIT-01", "Public download without authentication"),
    ("105B-AUDIT-02", "Donor-versus-section distinction"),
    ("105B-AUDIT-03", "Cohort and donor reuse"),
    ("105B-AUDIT-04", "Technical replicate resolution"),
    ("105B-AUDIT-05", "Gene identifier harmonization"),
    ("105B-AUDIT-06", "Genome-build verification"),
    ("105B-AUDIT-07", "Cell-type composition"),
    ("105B-AUDIT-08", "Spatial autocorrelation"),
    ("105B-AUDIT-09", "Tissue-mask-preserving spatial nulls"),
    ("105B-AUDIT-10", "Physical-distance comparability"),
    ("105B-AUDIT-11", "Gene-panel measurement coverage"),
    ("105B-AUDIT-12", "Disease-by-sex interaction"),
    ("105B-AUDIT-13", "Region and platform confounding"),
    ("105B-AUDIT-14", "QTL allele alignment"),
    ("105B-AUDIT-15", "Ancestry-compatible LD"),
    ("105B-AUDIT-16", "Shared-versus-distinct genetic signals"),
    ("105B-AUDIT-17", "Gene-set driver removal"),
    ("105B-AUDIT-18", "Direct cross-disorder contrasts"),
    ("105B-AUDIT-19", "Predictive leakage"),
    ("105B-AUDIT-20", "Matched negative-control panels"),
    ("105B-AUDIT-21", "Drug-signature proxy substitution"),
    ("105B-AUDIT-22", "Adverse-event denominator integrity"),
    ("105B-AUDIT-23", "Mechanistic interpretation limits"),
    ("105B-AUDIT-24", "Evidence grading and result consistency"),
]

MECHANISTIC_CEILINGS: List[Dict[str, str]] = [
    {"measurement": "Spatial RNA", "permitted": "Spatial molecular association", "unsupported": "Physical signaling"},
    {"measurement": "GWAS enrichment", "permitted": "Genetic association enrichment", "unsupported": "Individual disease probability"},
    {"measurement": "Colocalization", "permitted": "Shared genetic signal candidate", "unsupported": "Proven causal mechanism"},
    {"measurement": "Chromatin accessibility", "permitted": "Regulatory accessibility association", "unsupported": "Guaranteed transcription"},
    {"measurement": "DNA methylation", "permitted": "Epigenetic association", "unsupported": "Confirmed gene repression"},
    {"measurement": "NAD gene module", "permitted": "Transcriptional proxy", "unsupported": "Measured NAD concentration"},
    {"measurement": "OXPHOS module", "permitted": "Respiratory gene expression", "unsupported": "Respiratory flux"},
    {"measurement": "SLC7A11 expression", "permitted": "Transporter-associated transcription", "unsupported": "Measured glutamate exchange"},
    {"measurement": "E/I module", "permitted": "Neurotransmission-associated profile", "unsupported": "Electrophysiological E/I balance"},
    {"measurement": "LINCS reversal", "permitted": "Molecular signature relationship", "unsupported": "Clinical efficacy"},
    {"measurement": "FDA reports", "permitted": "Reporting signal", "unsupported": "Incidence or causal toxicity"},
]

# ---------------------------------------------------------------------------
# Strict RFC-8259 JSON, SHA-256, Stats, and GraphML Helpers
# ---------------------------------------------------------------------------
def sanitize_for_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_for_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return val
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_for_json(obj.tolist())
    return obj


def write_strict_json(path: Path, payload: Any) -> None:
    clean = sanitize_for_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text + "\n", encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan, dtype=float)
    valid = np.isfinite(arr)
    m = int(valid.sum())
    if m == 0:
        return out
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / (np.arange(1, m + 1, dtype=float))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty(m, dtype=float)
    res[order] = q
    out[valid] = res
    return out


def zscore_rows(df: pd.DataFrame) -> pd.DataFrame:
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=1).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0)


def compute_module_scores(expr_genes_by_samples: pd.DataFrame, modules: Dict[str, List[str]]) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Compute mean z-scored module activity per sample without missing-as-zero."""
    z = zscore_rows(expr_genes_by_samples)
    gene_index = set(z.index)
    scores = {}
    cov = {}
    for mod_name, genes in modules.items():
        present = [g for g in genes if g in gene_index]
        cov[mod_name] = len(present)
        if len(present) >= 1:
            scores[mod_name] = z.loc[present].mean(axis=0, skipna=True)
        else:
            scores[mod_name] = pd.Series(np.nan, index=z.columns)
    return pd.DataFrame(scores).T, cov


def hedges_g(x: np.ndarray, y: np.ndarray) -> Tuple[float, float, float]:
    """Hedges' g (x vs y), Welch t, two-sided p."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return np.nan, np.nan, np.nan
    s1, s2 = np.var(x, ddof=1), np.var(y, ddof=1)
    sp = math.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / max(n1 + n2 - 2, 1))
    d = (np.mean(x) - np.mean(y)) / sp if sp > 0 else 0.0
    df = n1 + n2 - 2
    j = 1.0 - 3.0 / max(4.0 * df - 1.0, 1.0)
    g = d * j
    t_stat, p_val = stats.ttest_ind(x, y, equal_var=False)
    return float(g), float(t_stat), float(p_val)


def write_graphml(path: Path, nodes: List[Dict[str, Any]], edges: List[Dict[str, Any]]) -> None:
    """Write valid GraphML XML without requiring networkx."""
    ns = "http://graphml.graphdrawing.org/xmlns"
    ET.register_namespace("", ns)
    root = ET.Element(f"{{{ns}}}graphml")
    node_keys = sorted({k for n in nodes for k in n.keys() if k != "id"})
    edge_keys = sorted({k for e in edges for k in e.keys() if k not in ("source", "target")})
    for k in node_keys:
        ET.SubElement(root, f"{{{ns}}}key", id=f"n_{k}", **{"for": "node", "attr.name": k, "attr.type": "string"})
    for k in edge_keys:
        ET.SubElement(root, f"{{{ns}}}key", id=f"e_{k}", **{"for": "edge", "attr.name": k, "attr.type": "string"})
    graph = ET.SubElement(root, f"{{{ns}}}graph", id="G", edgedefault="undirected")
    for n in nodes:
        nel = ET.SubElement(graph, f"{{{ns}}}node", id=str(n["id"]))
        for k in node_keys:
            if k in n and n[k] is not None:
                d = ET.SubElement(nel, f"{{{ns}}}data", key=f"n_{k}")
                d.text = str(n[k])
    for idx, e in enumerate(edges):
        eel = ET.SubElement(graph, f"{{{ns}}}edge", id=f"e{idx}", source=str(e["source"]), target=str(e["target"]))
        for k in edge_keys:
            if k in e and e[k] is not None:
                d = ET.SubElement(eel, f"{{{ns}}}data", key=f"e_{k}")
                d.text = str(e[k])
    tree = ET.ElementTree(root)
    path.parent.mkdir(parents=True, exist_ok=True)
    tree.write(path, encoding="utf-8", xml_declaration=True)


def export_frozen_configs() -> None:
    write_strict_json(CONFIG_DIR / "frozen_modules_96.json", FROZEN_MODULES_96)
    write_strict_json(CONFIG_DIR / "biological_axes_24.json", AXES_24)
    write_strict_json(CONFIG_DIR / "hypotheses_48.json", HYPOTHESES_48)
    rows = []
    for cat, genes in CANDIDATE_PANEL.items():
        for g in genes:
            rows.append({"category": cat, "gene": g})
    pd.DataFrame(rows).to_csv(CONFIG_DIR / "candidate_genes.tsv", sep="\t", index=False)


if __name__ == "__main__":
    export_frozen_configs()
    print(f"Suite 105B common loaded: {len(AXES_24)} axes, {len(FROZEN_MODULES_96)} modules, {len(HYPOTHESES_48)} hypotheses")
    print("enter-genomics modules:", ENTER_GENOMICS_MODULES)
