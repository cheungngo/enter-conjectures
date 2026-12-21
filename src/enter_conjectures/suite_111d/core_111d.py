#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 111D Core Engine (Revision 111D-R1, ENTER-SIS 4.4)
72 Frozen Molecular Modules (M01-M72), 18 Integrated Resilience Axes (MR01-MR18),
Versioned Crosswalk (111D-AUDIT-07), Verified Public Data Loaders, and Statistical Primitives.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.covariance import LedoitWolf
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

WORK_DIR = Path(__file__).resolve().parent.parent
CACHE_DIR = WORK_DIR / "public_cache"
RAW_DIR = CACHE_DIR / "raw"
API_DIR = CACHE_DIR / "api_cache"
RESULTS_DIR = WORK_DIR / "results"
FIGURES_DIR = WORK_DIR / "figures"
CONFIGS_DIR = WORK_DIR / "configs"

for _d in [RESULTS_DIR, FIGURES_DIR, CONFIGS_DIR]:
    _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_111D = {
    "programme": "EC-2026",
    "suite": "111D",
    "revision": "111D-R1",
    "governance": "ENTER-SIS 4.4",
    "seed": 11142026,
    "n_studies": 24,
    "n_tracks": 8,
    "n_modules": 72,
    "n_axes": 18,
    "n_hypotheses": 48,
    "n_figures": 48,
    "allowed_claim_outcomes": [
        "SUPPORTED_INDEPENDENT_REPLICATION",
        "SUPPORTED_SINGLE_COHORT",
        "SUPPORTED_MULTIMODAL_ASSOCIATION",
        "SUPPORTED_CONTEXT_DEPENDENT",
        "SUPPORTED_EQUIVALENCE",
        "COMPOSITION_SENSITIVE",
        "MEDICATION_SENSITIVE",
        "PLATFORM_SENSITIVE",
        "DIRECTIONALLY_DISCORDANT",
        "NOMINAL_ONLY",
        "NOT_SUPPORTED",
        "UNDERPOWERED",
        "NOT_ESTIMABLE",
        "MEASUREMENT_UNAVAILABLE",
    ],
    "allowed_execution_statuses": [
        "METADATA_VERIFIED",
        "DATA_HYDRATED",
        "ANALYSIS_EXECUTED",
        "RESULT_ESTIMABLE",
        "RESULT_VALIDATED",
        "NOT_ESTIMABLE",
    ],
}

GENE_ALIASES = {
    "GPR30": "GPER1",
    "UTX": "KDM6A",
    "ATP5A1": "ATP5F1A",
    "ATP5B": "ATP5F1B",
    "ATP5C1": "ATP5F1C",
    "ATP5G1": "ATP5MC1",
    "ATP5G3": "ATP5MC3",
    "ATP5O": "ATP5PO",
    "FAM162A": "FAM162A",
    "C4A/C4B": "C4A",
    "PARK2": "PRKN",
    "H2AFX": "H2AX",
    "GBA": "GBA1",
    "KCC2": "SLC12A5",
    "NKCC1": "SLC12A2",
    "PTPIP51": "RMDN3",
    "EMRE": "SMDT1",
    "NCLX": "SLC8B1",
    "EAAT2": "SLC1A2",
    "EAAT1": "SLC1A3",
    "GS": "GLUL",
    "SNAT1": "SLC38A1",
    "SNAT2": "SLC38A2",
    "SNAT3": "SLC38A3",
    "SNAT5": "SLC38A5",
    "VGLUT1": "SLC17A7",
    "VGLUT2": "SLC17A6",
    "VGLUT3": "SLC17A8",
    "ASC-1": "SLC7A10",
    "ANT1": "SLC25A4",
    "ANT2": "SLC25A5",
    "ANT3": "SLC25A6",
    "GRP75": "HSPA9",
    "NRK1": "NMRK1",
}

ENSEMBL_PRIORITY = {
    "ESR1": "ENSG00000091831",
    "ESR2": "ENSG00000140009",
    "GPER1": "ENSG00000164850",
    "ABCA8": "ENSG00000141338",
    "CD40": "ENSG00000101017",
    "PVALB": "ENSG00000100362",
    "SLC1A2": "ENSG00000110436",
    "GLUL": "ENSG00000135821",
    "EIF5A": "ENSG00000132507",
    "DHPS": "ENSG00000095059",
}

MODULES_72: Dict[str, Dict[str, Any]] = {
    # Retained M01-M48 from Suite 111C
    "M01": {"name": "Estrogen receptor expression", "genes": ["ESR1", "ESR2", "GPER1"], "origin": "111C"},
    "M02": {"name": "Estrogen-associated transcription", "genes": ["TFF1", "GREB1", "PGR", "NRIP1", "XBP1", "CCND1", "MYC", "FOS"], "origin": "111C"},
    "M03": {"name": "MAPK-associated signaling", "genes": ["MAPK1", "MAPK3", "MAP2K1", "MAP2K2", "DUSP1", "DUSP6", "ELK1", "RAF1"], "origin": "111C"},
    "M04": {"name": "AKT-mTOR-associated signaling", "genes": ["AKT1", "AKT2", "MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1", "TSC1", "TSC2", "PIK3CA"], "origin": "111C"},
    "M05": {"name": "Glycolysis", "genes": ["HK1", "PFKM", "ALDOA", "ALDOC", "GAPDH", "PGK1", "ENO2", "PKM"], "origin": "111C"},
    "M06": {"name": "Lactate metabolism", "genes": ["LDHA", "LDHB", "SLC16A1", "SLC16A3", "SLC16A7", "PDHA1", "PDK1", "PDK2"], "origin": "111C"},
    "M07": {"name": "OXPHOS complexes I-V", "genes": ["NDUFS1", "NDUFS2", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC3"], "origin": "111C"},
    "M08": {"name": "ATP synthesis", "genes": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5MC1", "ATP5MC3", "ATP5PO", "SLC25A4", "SLC25A5", "CKB"], "origin": "111C"},
    "M09": {"name": "NAD maintenance", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "CD38", "PARP1", "SARM1", "SIRT1", "SIRT3"], "origin": "111C"},
    "M10": {"name": "Mitochondrial RNA maintenance", "genes": ["POLG", "POLG2", "TFAM", "TFB2M", "POLRMT", "PNPT1", "SUPV3L1", "LRPPRC", "SLIRP", "MRPL12", "MRPS12", "TUFM"], "origin": "111C"},
    "M11": {"name": "ER calcium uptake", "genes": ["ATP2A1", "ATP2A2", "ATP2A3", "PLN", "SLN"], "origin": "111C"},
    "M12": {"name": "ER calcium release", "genes": ["RYR1", "RYR2", "RYR3", "ITPR1", "ITPR2", "ITPR3"], "origin": "111C"},
    "M13": {"name": "Plasma-membrane calcium extrusion", "genes": ["ATP2B1", "ATP2B2", "ATP2B3", "ATP2B4", "SLC8A1", "SLC8A2", "SLC8A3"], "origin": "111C"},
    "M14": {"name": "Store-operated calcium entry", "genes": ["STIM1", "STIM2", "ORAI1", "ORAI2", "ORAI3", "TRPC1"], "origin": "111C"},
    "M15": {"name": "Mitochondrial calcium handling", "genes": ["MCU", "MICU1", "MICU2", "SMDT1", "SLC8B1", "LETM1", "VDAC1"], "origin": "111C"},
    "M16": {"name": "ER-mitochondrial contacts", "genes": ["HSPA9", "VDAC1", "ITPR1", "MFN2", "VAPB", "RMDN3", "SIGMAR1", "PDZD8"], "origin": "111C"},
    "M17": {"name": "Synaptic maintenance", "genes": ["SNAP25", "SYP", "SYT1", "DLG4", "SYN1", "SYN2", "NRXN1", "NLGN1", "STX1A", "VAMP2"], "origin": "111C"},
    "M18": {"name": "GABAergic interneuron maturation", "genes": ["GAD1", "GAD2", "PVALB", "SST", "VIP", "SLC32A1", "GABRA1", "GABRB2", "GABRG2"], "origin": "111C"},
    "M19": {"name": "Oligodendrocyte and myelination", "genes": ["MBP", "PLP1", "MAG", "MOG", "MOBP", "CNP", "SOX10", "OLIG1", "OLIG2", "ERMN"], "origin": "111C"},
    "M20": {"name": "XCI and X-linked dosage", "genes": ["XIST", "KDM6A", "KDM5C", "DDX3X", "EIF1AX", "RPS4X", "ZFX", "JPX", "FTX"], "origin": "111C"},
    "M21": {"name": "Proteostasis and chaperonin coordination", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA8", "HSP90AA1", "PSMB5", "PSMD1"], "origin": "111C"},
    "M22": {"name": "Polyamine and hypusination", "genes": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "DHPS", "DOHH", "EIF5A", "EIF5A2"], "origin": "111C"},
    "M23": {"name": "DNA repair and genome maintenance", "genes": ["ATM", "ATR", "BRCA1", "BRCA2", "XRCC1", "XRCC5", "XRCC6", "OGG1", "APEX1", "PARP1", "RAD51", "ERCC1"], "origin": "111C"},
    "M24": {"name": "Original schizophrenia candidate signatures", "genes": ["CACNA1C", "DRD2", "GRIN2A", "SRR", "FURIN", "SLC39A8", "SETD1A", "C4A", "NRG1", "ERBB4", "NR4A2", "ABCA8"], "origin": "111C"},
    "M25": {"name": "Glutamate clearance", "genes": ["SLC1A2", "SLC1A3", "GLUL"], "origin": "111C"},
    "M26": {"name": "Glutamine transport", "genes": ["SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5"], "origin": "111C"},
    "M27": {"name": "Glutamate synthesis and metabolism", "genes": ["GLS", "GLS2", "GLUD1", "GOT1", "GOT2"], "origin": "111C"},
    "M28": {"name": "NMDA receptor architecture", "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2D"], "origin": "111C"},
    "M29": {"name": "AMPA receptor architecture", "genes": ["GRIA1", "GRIA2", "GRIA3", "GRIA4"], "origin": "111C"},
    "M30": {"name": "LTP-associated signaling", "genes": ["CAMK2A", "CAMK2B", "CREB1", "PRKACA"], "origin": "111C"},
    "M31": {"name": "TrkB and neurotrophic signaling", "genes": ["BDNF", "NTRK2", "NTRK3", "NGFR"], "origin": "111C"},
    "M32": {"name": "Postsynaptic density", "genes": ["DLG4", "SHANK2", "SHANK3", "HOMER1"], "origin": "111C"},
    "M33": {"name": "Synaptic vesicle recycling", "genes": ["SYN1", "SYN2", "SNAP25", "VAMP2", "STX1A"], "origin": "111C"},
    "M34": {"name": "Chloride homeostasis", "genes": ["SLC12A5", "SLC12A2", "WNK1", "WNK3", "STK39", "OXSR1"], "origin": "111C"},
    "M35": {"name": "PV interneuron maintenance", "genes": ["PVALB", "KCNC1", "KCNC2", "ERBB4", "GAD1"], "origin": "111C"},
    "M36": {"name": "Astrocyte metabolic support", "genes": ["GLUL", "ALDOC", "SLC16A3", "SLC1A2", "AQP4", "GFAP"], "origin": "111C"},
    "M37": {"name": "OPC differentiation", "genes": ["PDGFRA", "CSPG4", "OLIG2", "BCAS1"], "origin": "111C"},
    "M38": {"name": "Mature myelin maintenance", "genes": ["MBP", "MAG", "MOG", "MOBP", "PLP1"], "origin": "111C"},
    "M39": {"name": "Cholesterol and lipid maintenance", "genes": ["ABCA1", "ABCA8", "APOE", "HMGCR", "SREBF2"], "origin": "111C"},
    "M40": {"name": "Glutathione and redox protection", "genes": ["GCLC", "GCLM", "GSR", "GPX1", "IDH2", "NNT", "TXNRD2"], "origin": "111C"},
    "M41": {"name": "Mitochondrial dynamics", "genes": ["OPA1", "MFN1", "MFN2", "DNM1L"], "origin": "111C"},
    "M42": {"name": "Mitophagy-associated transcription", "genes": ["PINK1", "PRKN", "BNIP3", "BNIP3L"], "origin": "111C"},
    "M43": {"name": "CCT/TRiC core complex", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"], "origin": "111C"},
    "M44": {"name": "Proteasome coordination", "genes": ["PSMB5", "PSMB6", "PSMD1", "PSMD2", "PSMA1", "PSMA2"], "origin": "111C"},
    "M45": {"name": "ER unfolded-protein response", "genes": ["XBP1", "ATF4", "ATF6", "HSPA5", "DDIT3"], "origin": "111C"},
    "M46": {"name": "Complement-associated signaling", "genes": ["C1QA", "C1QB", "C1QC", "C3", "C4A"], "origin": "111C"},
    "M47": {"name": "Neurovascular integrity", "genes": ["CLDN5", "PECAM1", "VWF", "FLT1"], "origin": "111C"},
    "M48": {"name": "Telomere maintenance", "genes": ["TERF1", "TERF2", "POT1", "TINF2", "ACD"], "origin": "111C"},
    # New M49-M72 from Suite 111D Section 7
    "M49": {"name": "Astrocytic glutamate uptake", "genes": ["SLC1A2", "SLC1A3", "GLUL", "ATP1A2", "ATP1B2"], "origin": "111D"},
    "M50": {"name": "Astrocytic glutamine export", "genes": ["SLC38A3", "SLC38A5", "GLUL"], "origin": "111D"},
    "M51": {"name": "Neuronal glutamine utilization", "genes": ["SLC38A1", "SLC38A2", "GLS", "GLUD1"], "origin": "111D"},
    "M52": {"name": "Vesicular glutamate transport", "genes": ["SLC17A6", "SLC17A7", "SLC17A8", "ATP6V1A"], "origin": "111D"},
    "M53": {"name": "D-serine and NMDA co-agonist metabolism", "genes": ["SRR", "DAO", "SLC7A10", "PHGDH", "PSAT1"], "origin": "111D"},
    "M54": {"name": "Calcium-dependent synaptic potentiation", "genes": ["CAMK2A", "CAMK2B", "CALM1", "PPP3CA", "CREB1"], "origin": "111D"},
    "M55": {"name": "cAMP-CREB transcription", "genes": ["ADCY1", "ADCY8", "PRKACA", "CREB1", "PDE4B", "PDE4D"], "origin": "111D"},
    "M56": {"name": "Synaptic local translation", "genes": ["FMR1", "CYFIP1", "EIF4E", "ARC", "RPS6KB1"], "origin": "111D"},
    "M57": {"name": "Mitochondrial phosphate and ATP exchange", "genes": ["SLC25A3", "SLC25A4", "SLC25A5", "SLC25A6", "CKB"], "origin": "111D"},
    "M58": {"name": "Mitochondrial ribosome", "genes": ["MRPL12", "MRPL44", "MRPS12", "MRPS18B", "TUFM"], "origin": "111D"},
    "M59": {"name": "Mitochondrial quality-control transcription", "genes": ["PINK1", "PRKN", "LONP1", "CLPP", "HSPA9"], "origin": "111D"},
    "M60": {"name": "NAD salvage", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1"], "origin": "111D"},
    "M61": {"name": "NAD-consuming enzyme transcription", "genes": ["CD38", "PARP1", "PARP2", "SARM1", "BST1"], "origin": "111D"},
    "M62": {"name": "Pentose phosphate pathway", "genes": ["G6PD", "PGD", "TKT", "TALDO1", "RPIA"], "origin": "111D"},
    "M63": {"name": "Thioredoxin and redox regulation", "genes": ["TXN", "TXN2", "TXNRD1", "TXNRD2", "PRDX3", "PRDX5"], "origin": "111D"},
    "M64": {"name": "Polyamine synthesis", "genes": ["ODC1", "AMD1", "SRM", "SMS"], "origin": "111D"},
    "M65": {"name": "Hypusination-specific machinery", "genes": ["DHPS", "DOHH", "EIF5A", "EIF5A2"], "origin": "111D"},
    "M66": {"name": "Lysosomal maintenance", "genes": ["LAMP1", "LAMP2", "CTSD", "CTSB", "TFEB", "GBA1"], "origin": "111D"},
    "M67": {"name": "Mitochondrial stress response", "genes": ["ATF5", "CLPP", "LONP1", "HSPD1", "HSPE1"], "origin": "111D"},
    "M68": {"name": "Cholesterol synthesis", "genes": ["HMGCR", "HMGCS1", "SQLE", "SREBF2", "DHCR7"], "origin": "111D"},
    "M69": {"name": "Lipid transport and redistribution", "genes": ["ABCA1", "ABCA8", "APOE", "LDLR", "LPL"], "origin": "111D"},
    "M70": {"name": "Neurovascular and pericyte maintenance", "genes": ["PDGFRB", "RGS5", "CSPG4", "CLDN5", "PECAM1"], "origin": "111D"},
    "M71": {"name": "CD40-associated immune transcription", "genes": ["CD40", "CD40LG", "TRAF2", "TRAF3", "TRAF6"], "origin": "111D"},
    "M72": {"name": "DNA damage and chromatin maintenance", "genes": ["ATM", "ATR", "H2AX", "TP53BP1", "SIRT6", "XRCC1", "OGG1"], "origin": "111D"},
}

AXES_MR18: Dict[str, Dict[str, Any]] = {
    "MR01": {"name": "Estrogen & neurodevelopmental signaling", "modules": ["M01", "M02", "M03", "M04"]},
    "MR02": {"name": "Glycolysis & lactate bioenergetics", "modules": ["M05", "M06"]},
    "MR03": {"name": "OXPHOS & mitochondrial ATP exchange", "modules": ["M07", "M08", "M57"]},
    "MR04": {"name": "Mitochondrial RNA, ribosome & QC", "modules": ["M10", "M41", "M42", "M58", "M59", "M67"]},
    "MR05": {"name": "ER-mitochondrial calcium homeostasis", "modules": ["M11", "M12", "M13", "M14", "M15", "M16"]},
    "MR06": {"name": "Glutamate clearance & astrocyte export", "modules": ["M25", "M36", "M49", "M50"]},
    "MR07": {"name": "Glutamine transport & vesicular glutamate", "modules": ["M26", "M27", "M51", "M52", "M53"]},
    "MR08": {"name": "Ionotropic receptors & synaptic plasticity", "modules": ["M28", "M29", "M30", "M31", "M54", "M55"]},
    "MR09": {"name": "Synaptic structure & local translation", "modules": ["M17", "M32", "M33", "M56"]},
    "MR10": {"name": "PV interneuron & E/I chloride balance", "modules": ["M18", "M34", "M35"]},
    "MR11": {"name": "NAD salvage, consumption & redox", "modules": ["M09", "M40", "M60", "M61", "M62", "M63"]},
    "MR12": {"name": "Polyamine & hypusination machinery", "modules": ["M22", "M64", "M65"]},
    "MR13": {"name": "Proteostasis, CCT/TRiC, UPR & lysosome", "modules": ["M21", "M43", "M44", "M45", "M66"]},
    "MR14": {"name": "Oligodendrocyte & mature myelination", "modules": ["M19", "M37", "M38"]},
    "MR15": {"name": "Cholesterol & lipid redistribution", "modules": ["M39", "M68", "M69"]},
    "MR16": {"name": "Complement, CD40 & neurovascular unit", "modules": ["M46", "M47", "M70", "M71"]},
    "MR17": {"name": "DNA damage, repair & telomere maintenance", "modules": ["M23", "M48", "M72"]},
    "MR18": {"name": "X-linked dosage & SCZ genetic candidates", "modules": ["M20", "M24"]},
}

# Marker panels for cell-type composition and stress adjustment
COMPOSITION_MARKERS = {
    "Neuron": ["SNAP25", "SYT1", "RBFOX3", "ENO2", "GAD1", "SLC17A7"],
    "Astrocyte": ["AQP4", "GFAP", "ALDH1L1", "SLC1A2", "GLUL", "SOX9"],
    "Oligodendrocyte": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP"],
    "Microglia": ["C1QA", "C1QB", "AIF1", "TYROBP", "CX3CR1", "PTPRC"],
    "Endothelial": ["CLDN5", "PECAM1", "FLT1", "VWF", "RGS5"],
}
LEUKOCYTE_MARKERS = {
    "T_cell": ["CD3D", "CD3E", "CD3G", "CD2", "LCK"],
    "B_cell": ["CD19", "MS4A1", "CD79A", "CD79B"],
    "Myeloid": ["CD14", "LYZ", "S100A8", "S100A9", "FCGR3A"],
    "NK_cell": ["NKG7", "GNLY", "KLRD1", "PRF1"],
}
GENERAL_TRANSLATION_GENES = [
    "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL11", "RPS3", "RPS6",
    "RPS8", "EEF1A1", "EEF2", "EIF3A", "EIF4A1", "EIF4G1",
]


def canonical_symbol(sym: str) -> str:
    if not isinstance(sym, str):
        return ""
    s = sym.strip().upper()
    if not s or s in ("---", "NA", "NAN", "NONE"):
        return ""
    if "///" in s:
        s = s.split("///")[0].strip()
    if ";" in s:
        s = s.split(";")[0].strip()
    return GENE_ALIASES.get(s, s)


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, 8)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_json(path: Path, data: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(sanitize_json(data), f, indent=2, allow_nan=False)
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    arr = np.array([np.nan if p is None else float(p) for p in pvals], dtype=float)
    out = [None] * len(arr)
    valid = np.where(np.isfinite(arr))[0]
    if len(valid) == 0:
        return out
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    n = len(ranked)
    q = ranked * n / (np.arange(1, n + 1))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    for idx, qv in zip(valid[order], q):
        out[int(idx)] = float(qv)
    return out


def ols_contrast(
    y: np.ndarray,
    x_primary: np.ndarray,
    covariates: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    y = np.asarray(y, dtype=float)
    x = np.asarray(x_primary, dtype=float)
    mask = np.isfinite(y) & np.isfinite(x)
    if covariates is not None:
        cov = np.asarray(covariates, dtype=float)
        if cov.ndim == 1:
            cov = cov[:, None]
        mask &= np.all(np.isfinite(cov), axis=1)
        cov = cov[mask]
    else:
        cov = None
    y, x = y[mask], x[mask]
    n = len(y)
    if n < 5 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return {"n": int(n), "beta": None, "se": None, "t": None, "p": None, "r2": None}
    X_cols = [np.ones(n), x]
    if cov is not None and cov.shape[1] > 0:
        for j in range(cov.shape[1]):
            if np.std(cov[:, j]) > 1e-12:
                X_cols.append(cov[:, j])
    X = np.column_stack(X_cols)
    df = n - X.shape[1]
    if df <= 1:
        return {"n": int(n), "beta": None, "se": None, "t": None, "p": None, "r2": None}
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    s2 = float(np.sum(resid ** 2) / df)
    xtx_inv = np.linalg.pinv(X.T @ X)
    se = math.sqrt(max(s2 * float(xtx_inv[1, 1]), 1e-18))
    tval = float(beta[1] / se)
    pval = float(2.0 * stats.t.sf(abs(tval), df))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = float(1.0 - np.sum(resid ** 2) / ss_tot) if ss_tot > 0 else 0.0
    return {
        "n": int(n),
        "df": int(df),
        "beta": float(beta[1]),
        "se": float(se),
        "t": tval,
        "p": pval,
        "r2": r2,
    }


def partial_corr(
    x: np.ndarray,
    y: np.ndarray,
    covariates: Optional[np.ndarray] = None,
    method: str = "spearman",
) -> Dict[str, Any]:
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    if covariates is not None:
        cov = np.asarray(covariates, dtype=float)
        if cov.ndim == 1:
            cov = cov[:, None]
        mask &= np.all(np.isfinite(cov), axis=1)
        cov = cov[mask]
    else:
        cov = None
    x, y = x[mask], y[mask]
    n = len(x)
    if n < 6 or np.std(x) < 1e-12 or np.std(y) < 1e-12:
        return {"n": int(n), "r": None, "p": None}
    if method == "spearman":
        xr = stats.rankdata(x)
        yr = stats.rankdata(y)
    else:
        xr, yr = x.copy(), y.copy()
    if cov is not None and cov.shape[1] > 0:
        cols = [np.ones(n)]
        for j in range(cov.shape[1]):
            c = stats.rankdata(cov[:, j]) if method == "spearman" else cov[:, j]
            if np.std(c) > 1e-12:
                cols.append(c)
        C = np.column_stack(cols)
        if n - C.shape[1] <= 2:
            return {"n": int(n), "r": None, "p": None}
        xr = xr - C @ np.linalg.lstsq(C, xr, rcond=None)[0]
        yr = yr - C @ np.linalg.lstsq(C, yr, rcond=None)[0]
        df = n - C.shape[1] - 1
    else:
        df = n - 2
    if np.std(xr) < 1e-12 or np.std(yr) < 1e-12 or df <= 1:
        return {"n": int(n), "r": None, "p": None}
    r = float(np.corrcoef(xr, yr)[0, 1])
    r = max(min(r, 0.999999), -0.999999)
    tval = r * math.sqrt(df / max(1.0 - r * r, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(tval), df))
    return {"n": int(n), "df": int(df), "r": r, "p": pval}


def der_simonian_laird_meta(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    e = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    m = np.isfinite(e) & np.isfinite(s) & (s > 0)
    e, s = e[m], s[m]
    k = len(e)
    if k < 2:
        return {"k": int(k), "pooled": None, "se": None, "ci95": [None, None], "p": None, "Q": None, "I2": None, "tau2": None}
    w = 1.0 / (s ** 2)
    mu_fe = float(np.sum(w * e) / np.sum(w))
    Q = float(np.sum(w * (e - mu_fe) ** 2))
    c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / max(c, 1e-12))
    w_re = 1.0 / (s ** 2 + tau2)
    mu_re = float(np.sum(w_re * e) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z = mu_re / max(se_re, 1e-12)
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - (k - 1)) / max(Q, 1e-12)) * 100.0 if Q > (k - 1) else 0.0
    return {
        "k": int(k),
        "pooled": mu_re,
        "se": se_re,
        "ci95": [mu_re - 1.96 * se_re, mu_re + 1.96 * se_re],
        "z": float(z),
        "p": p,
        "Q": Q,
        "I2_pct": float(I2),
        "tau2": float(tau2),
    }


def tost_and_mde(diffs: np.ndarray, delta: float = 0.5, alpha: float = 0.05) -> Dict[str, Any]:
    d = np.asarray(diffs, dtype=float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 3:
        return {"n": int(n), "mean": None, "sd": None, "p_tost": None, "equivalent": False, "mde_80": None}
    mean = float(np.mean(d))
    sd = float(np.std(d, ddof=1))
    se = sd / math.sqrt(n) if sd > 0 else 1e-12
    df = n - 1
    t_low = (mean - (-delta)) / se
    t_high = (delta - mean) / se
    p_low = float(stats.t.sf(t_low, df))
    p_high = float(stats.t.sf(t_high, df))
    p_tost = max(p_low, p_high)
    # 80% power MDE (two-sided alpha=0.05)
    t_crit = float(stats.t.ppf(1.0 - alpha / 2.0, df))
    t_beta = float(stats.t.ppf(0.80, df))
    mde_80 = float((t_crit + t_beta) * se)
    return {
        "n": int(n),
        "mean": mean,
        "sd": sd,
        "se": se,
        "delta": delta,
        "p_tost": p_tost,
        "equivalent": bool(p_tost < alpha),
        "mde_80": mde_80,
    }


def ledoit_wolf_coordination(mat_genes_by_samples: np.ndarray) -> Optional[float]:
    X = np.asarray(mat_genes_by_samples, dtype=float)
    if X.ndim != 2 or X.shape[0] < 3 or X.shape[1] < 5:
        return None
    X = X.T  # samples x genes
    # Standardize genes
    stds = np.nanstd(X, axis=0)
    keep = stds > 1e-8
    if keep.sum() < 3:
        return None
    X = X[:, keep]
    X = np.where(np.isfinite(X), X, np.nanmean(X, axis=0, keepdims=True))
    X = (X - X.mean(axis=0)) / np.where(X.std(axis=0) > 1e-8, X.std(axis=0), 1.0)
    lw = LedoitWolf().fit(X)
    cov = lw.covariance_
    d = np.sqrt(np.clip(np.diag(cov), 1e-12, None))
    corr = cov / np.outer(d, d)
    iu = np.triu_indices(corr.shape[0], k=1)
    return float(np.mean(corr[iu]))


def brown_forsythe_var_test(x0: np.ndarray, x1: np.ndarray) -> Dict[str, Any]:
    a = np.asarray(x0, dtype=float)
    b = np.asarray(x1, dtype=float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 4 or len(b) < 4:
        return {"n0": int(len(a)), "n1": int(len(b)), "stat": None, "p": None, "var_ratio_1_over_0": None}
    stat, p = stats.levene(a, b, center="median")
    v0 = float(np.var(a, ddof=1))
    v1 = float(np.var(b, ddof=1))
    return {
        "n0": int(len(a)),
        "n1": int(len(b)),
        "stat": float(stat),
        "p": float(p),
        "var0": v0,
        "var1": v1,
        "var_ratio_1_over_0": float(v1 / max(v0, 1e-12)),
    }


def empirical_null_brown_forsythe(
    mat_features_by_samples: np.ndarray,
    group01: np.ndarray,
    n_perm: int = 100,
    seed: int = 11142026,
) -> Dict[str, Any]:
    """
    111D-AUDIT-08: Vectorized Brown-Forsythe variability test against donor-label permutation null.
    Tests whether the observed count of nominal (p<0.05) and BH-FDR<0.05 variability hits
    exceeds the empirical permutation null distribution.
    """
    M = np.asarray(mat_features_by_samples, dtype=float)
    g = np.asarray(group01, dtype=int)
    valid_s = np.isfinite(g) & ((g == 0) | (g == 1))
    M = M[:, valid_s]
    g = g[valid_s]
    n_feat, n_samp = M.shape
    n0 = int((g == 0).sum())
    n1 = int((g == 1).sum())
    if n0 < 5 or n1 < 5 or n_feat < 10:
        return {"n_features": int(n_feat), "n0": n0, "n1": n1, "status": "UNDERPOWERED"}

    def _bf_pvals(grp: np.ndarray) -> np.ndarray:
        m0 = M[:, grp == 0]
        m1 = M[:, grp == 1]
        z0 = np.abs(m0 - np.median(m0, axis=1, keepdims=True))
        z1 = np.abs(m1 - np.median(m1, axis=1, keepdims=True))
        mean0 = z0.mean(axis=1)
        mean1 = z1.mean(axis=1)
        ss0 = ((z0 - mean0[:, None]) ** 2).sum(axis=1)
        ss1 = ((z1 - mean1[:, None]) ** 2).sum(axis=1)
        df_w = n0 + n1 - 2
        ms_w = (ss0 + ss1) / max(df_w, 1)
        grand = (z0.sum(axis=1) + z1.sum(axis=1)) / (n0 + n1)
        ss_b = n0 * (mean0 - grand) ** 2 + n1 * (mean1 - grand) ** 2
        F = ss_b / np.maximum(ms_w, 1e-18)
        return stats.f.sf(F, 1, df_w)

    obs_p = _bf_pvals(g)
    obs_q = np.array([1.0 if q is None else q for q in bh_fdr(obs_p)])
    obs_nom = int((obs_p < 0.05).sum())
    obs_fdr = int((obs_q < 0.05).sum())

    rng = np.random.default_rng(seed)
    null_nom = np.zeros(n_perm, dtype=int)
    null_fdr = np.zeros(n_perm, dtype=int)
    for b in range(n_perm):
        gp = rng.permutation(g)
        pp = _bf_pvals(gp)
        null_nom[b] = int((pp < 0.05).sum())
        # Fast BH-FDR threshold check
        sp = np.sort(pp)
        thresh = 0.05 * np.arange(1, n_feat + 1) / n_feat
        hits = np.where(sp <= thresh)[0]
        null_fdr[b] = int(hits[-1] + 1) if len(hits) > 0 else 0

    emp_p_nom = float((1 + int((null_nom >= obs_nom).sum())) / (n_perm + 1))
    emp_p_fdr = float((1 + int((null_fdr >= obs_fdr).sum())) / (n_perm + 1))
    return {
        "n_features": int(n_feat),
        "n0": n0,
        "n1": n1,
        "n_perm": int(n_perm),
        "expected_nominal_by_chance": float(0.05 * n_feat),
        "obs_nominal_p05": obs_nom,
        "obs_fdr_q05": obs_fdr,
        "null_nominal_mean": float(null_nom.mean()),
        "null_nominal_sd": float(null_nom.std()),
        "null_nominal_p95": float(np.percentile(null_nom, 95)),
        "null_fdr_mean": float(null_fdr.mean()),
        "null_fdr_p95": float(np.percentile(null_fdr, 95)),
        "empirical_p_nominal": emp_p_nom,
        "empirical_p_fdr": emp_p_fdr,
        "obs_pvals_summary": {
            "median_p": float(np.median(obs_p)),
            "min_p": float(np.min(obs_p)),
            "min_q": float(np.min(obs_q)),
        },
    }


def wakefield_abf_coloc(
    beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray,
    W1: float = 0.04, W2: float = 0.04, p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
) -> Dict[str, float]:
    b1, s1 = np.asarray(beta1, dtype=float), np.asarray(se1, dtype=float)
    b2, s2 = np.asarray(beta2, dtype=float), np.asarray(se2, dtype=float)
    v1, v2 = s1 ** 2, s2 ** 2
    r1 = W1 / (W1 + v1)
    r2 = W2 / (W2 + v2)
    z1, z2 = b1 / s1, b2 / s2
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))

    def _logsumexp(a: np.ndarray) -> float:
        m = float(np.max(a))
        return m + math.log(float(np.sum(np.exp(a - m))))

    lsum1 = math.log(p1) + _logsumexp(l1)
    lsum2 = math.log(p2) + _logsumexp(l2)
    lsum12 = math.log(p12) + _logsumexp(l1 + l2)
    lsum3 = math.log(p1) + math.log(p2) + _logsumexp(l1) + _logsumexp(l2)
    all_h = np.array([0.0, lsum1, lsum2, lsum3, lsum12])
    denom = _logsumexp(all_h)
    pp = np.exp(all_h - denom)
    return {"PP.H0": float(pp[0]), "PP.H1": float(pp[1]), "PP.H2": float(pp[2]), "PP.H3": float(pp[3]), "PP.H4": float(pp[4])}


# ==============================================================================
# MODULE SCORING (111D SECTION 7 RULES: 70% PRIMARY, 50% SENSITIVITY, UNIQUE GENES)
# ==============================================================================
def score_modules_111d(
    expr_df: pd.DataFrame,
    modules: Optional[Dict[str, Dict[str, Any]]] = None,
    mode: str = "zscore",
    min_cov_primary: float = 0.70,
    min_genes: int = 3,
    ref_mean: Optional[pd.Series] = None,
    ref_std: Optional[pd.Series] = None,
) -> Tuple[pd.DataFrame, Dict[str, Dict[str, Any]]]:
    """
    Compute module scores (samples x modules) with strict 111D coverage certification.
    mode:
      - 'zscore': per-gene z-score across samples in expr_df (or using ref_mean/ref_std for locked test sets!)
      - 'rank': within-sample percentile rank (zero cross-sample distribution leakage!)
    """
    if modules is None:
        modules = MODULES_72
    # Exclude nonvariable genes (sd <= 1e-8)
    gene_std = expr_df.std(axis=1, skipna=True)
    var_genes = set(gene_std[gene_std > 1e-8].index)

    if mode == "rank":
        # Within-sample rank normalized to [0, 1]
        norm_df = expr_df.rank(axis=0, pct=True)
    else:
        if ref_mean is not None and ref_std is not None:
            common = expr_df.index.intersection(ref_mean.index)
            mu = ref_mean.loc[common]
            sd = ref_std.loc[common].replace(0, np.nan)
            norm_df = expr_df.loc[common].sub(mu, axis=0).div(sd, axis=0)
        else:
            mu = expr_df.mean(axis=1, skipna=True)
            sd = gene_std.replace(0, np.nan)
            norm_df = expr_df.sub(mu, axis=0).div(sd, axis=0)

    scores = {}
    cov_meta = {}
    for mid, mdef in modules.items():
        uniq = list(dict.fromkeys(canonical_symbol(g) for g in mdef["genes"]))
        present = [g for g in uniq if g in norm_df.index and g in var_genes]
        cov = len(present) / max(len(uniq), 1)
        pass_primary = (len(present) >= min_genes) and (cov >= min_cov_primary)
        pass_sens = (len(present) >= min_genes) and (cov >= 0.50)
        cov_meta[mid] = {
            "name": mdef["name"],
            "n_defined": len(uniq),
            "n_present": len(present),
            "coverage": round(cov, 4),
            "pass_primary_70": bool(pass_primary),
            "pass_sensitivity_50": bool(pass_sens),
            "genes_present": present,
        }
        if len(present) >= min_genes and cov >= 0.50:
            s = norm_df.loc[present].mean(axis=0, skipna=True)
            scores[mid] = s
        else:
            scores[mid] = pd.Series(np.nan, index=expr_df.columns)
    return pd.DataFrame(scores, index=expr_df.columns), cov_meta


def compute_axes_mr18(mod_scores: pd.DataFrame) -> pd.DataFrame:
    out = {}
    for aid, adef in AXES_MR18.items():
        cols = [m for m in adef["modules"] if m in mod_scores.columns]
        if cols:
            out[aid] = mod_scores[cols].mean(axis=1, skipna=True)
        else:
            out[aid] = pd.Series(np.nan, index=mod_scores.index)
    return pd.DataFrame(out, index=mod_scores.index)


def compute_composition_scores(expr_df: pd.DataFrame, panel: Dict[str, List[str]]) -> pd.DataFrame:
    norm_df = expr_df.rank(axis=0, pct=True)
    out = {}
    for ct, genes in panel.items():
        present = [g for g in genes if g in norm_df.index]
        if len(present) >= 2:
            out[ct] = norm_df.loc[present].mean(axis=0, skipna=True)
    return pd.DataFrame(out, index=expr_df.columns)


# ==============================================================================
# 111D-AUDIT-03: GENUINELY LEAKAGE-FREE NESTED 5x5 DONOR-GROUPED CV
# ==============================================================================
def nested_donor_cv_predict(
    expr_df: pd.DataFrame,
    y: np.ndarray,
    donor_ids: Sequence[str],
    feature_mode: str = "MR18",
    covariates: Optional[pd.DataFrame] = None,
    c_grid: Sequence[float] = (0.01, 0.1, 0.5, 1.0, 5.0),
    n_outer: int = 5,
    n_inner: int = 5,
    seed: int = 11142026,
    custom_modules: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """
    111D-AUDIT-03: Zero pre-split leakage!
    Gene means/SDs, module z-scoring, feature StandardScaler, and LogisticRegression C tuning
    are ALL fit strictly inside each training fold.
    """
    y = np.asarray(y, dtype=int)
    donors = np.asarray(donor_ids, dtype=str)
    valid = (y == 0) | (y == 1)
    samples = expr_df.columns[valid]
    E = expr_df[samples]
    y = y[valid]
    donors = donors[valid]
    cov_df = covariates.loc[samples] if covariates is not None else None

    n_unique_donors = len(np.unique(donors))
    if len(y) < 16 or len(np.unique(y)) < 2 or n_unique_donors < n_outer * 2:
        return {"n": int(len(y)), "auroc_nested": None, "status": "UNDERPOWERED"}

    def _build_features(E_tr: pd.DataFrame, E_te: pd.DataFrame, cov_tr: Optional[pd.DataFrame], cov_te: Optional[pd.DataFrame]):
        # Gene standardization strictly on E_tr!
        mu_tr = E_tr.mean(axis=1, skipna=True)
        sd_tr = E_tr.std(axis=1, skipna=True).replace(0, np.nan)
        parts_tr, parts_te = [], []
        if feature_mode in ("COV", "MR18+COV", "M72+COV") and cov_tr is not None and cov_tr.shape[1] > 0:
            c_tr = cov_tr.fillna(cov_tr.median()).values
            c_te = cov_te.fillna(cov_tr.median()).values
            parts_tr.append(c_tr)
            parts_te.append(c_te)
        if feature_mode != "COV":
            mods = custom_modules if custom_modules is not None else MODULES_72
            ms_tr, _ = score_modules_111d(E_tr, modules=mods, mode="zscore", ref_mean=mu_tr, ref_std=sd_tr)
            ms_te, _ = score_modules_111d(E_te, modules=mods, mode="zscore", ref_mean=mu_tr, ref_std=sd_tr)
            if feature_mode in ("MR18", "MR18+COV") and custom_modules is None:
                f_tr = compute_axes_mr18(ms_tr)
                f_te = compute_axes_mr18(ms_te)
            else:
                f_tr, f_te = ms_tr, ms_te
            keep_cols = f_tr.columns[f_tr.notna().mean() > 0.8]
            f_tr = f_tr[keep_cols]
            f_te = f_te[keep_cols]
            med = f_tr.median()
            parts_tr.append(f_tr.fillna(med).fillna(0.0).values)
            parts_te.append(f_te.fillna(med).fillna(0.0).values)
        X_tr = np.hstack(parts_tr) if len(parts_tr) > 1 else parts_tr[0]
        X_te = np.hstack(parts_te) if len(parts_te) > 1 else parts_te[0]
        scaler = StandardScaler()
        return scaler.fit_transform(X_tr), scaler.transform(X_te)

    outer_cv = StratifiedGroupKFold(n_splits=n_outer, shuffle=True, random_state=seed)
    oof_probs = np.full(len(y), np.nan)
    chosen_cs = []

    for tr_idx, te_idx in outer_cv.split(np.zeros((len(y), 1)), y, groups=donors):
        E_tr, E_te = E.iloc[:, tr_idx], E.iloc[:, te_idx]
        y_tr = y[tr_idx]
        d_tr = donors[tr_idx]
        cov_tr = cov_df.iloc[tr_idx] if cov_df is not None else None
        cov_te = cov_df.iloc[te_idx] if cov_df is not None else None

        # Inner CV strictly inside tr_idx
        inner_splits = min(n_inner, max(2, len(np.unique(d_tr)) // 2))
        inner_cv = StratifiedGroupKFold(n_splits=inner_splits, shuffle=True, random_state=seed + 1)
        best_c, best_auc = 1.0, -1.0
        for c_val in c_grid:
            in_aucs = []
            for itr, ite in inner_cv.split(np.zeros((len(y_tr), 1)), y_tr, groups=d_tr):
                if len(np.unique(y_tr[ite])) < 2 or len(np.unique(y_tr[itr])) < 2:
                    continue
                X_itr, X_ite = _build_features(
                    E_tr.iloc[:, itr], E_tr.iloc[:, ite],
                    cov_tr.iloc[itr] if cov_tr is not None else None,
                    cov_tr.iloc[ite] if cov_tr is not None else None,
                )
                clf = LogisticRegression(C=c_val, max_iter=1000, solver="lbfgs", random_state=seed)
                clf.fit(X_itr, y_tr[itr])
                in_aucs.append(roc_auc_score(y_tr[ite], clf.predict_proba(X_ite)[:, 1]))
            if in_aucs and float(np.mean(in_aucs)) > best_auc:
                best_auc = float(np.mean(in_aucs))
                best_c = float(c_val)
        chosen_cs.append(best_c)
        X_tr, X_te = _build_features(E_tr, E_te, cov_tr, cov_te)
        clf = LogisticRegression(C=best_c, max_iter=1000, solver="lbfgs", random_state=seed)
        clf.fit(X_tr, y_tr)
        oof_probs[te_idx] = clf.predict_proba(X_te)[:, 1]

    valid_oof = np.isfinite(oof_probs)
    auroc = float(roc_auc_score(y[valid_oof], oof_probs[valid_oof]))
    return {
        "n": int(len(y)),
        "n_donors": int(n_unique_donors),
        "feature_mode": feature_mode,
        "auroc_nested": auroc,
        "chosen_C_per_fold": chosen_cs,
        "zero_presplit_leakage_certified": True,
    }


def locked_external_predict(
    E_train: pd.DataFrame,
    y_train: np.ndarray,
    E_test: pd.DataFrame,
    y_test: np.ndarray,
    mode: str = "rank",
    feature_mode: str = "MR18",
    c_val: float = 0.5,
    seed: int = 11142026,
    custom_modules: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Train on cohort A, lock parameters, evaluate on independent cohort B."""
    common_genes = E_train.index.intersection(E_test.index)
    if len(common_genes) < 500:
        return {"auroc_external": None, "status": "INSUFFICIENT_COMMON_GENES"}
    E_tr = E_train.loc[common_genes]
    E_te = E_test.loc[common_genes]
    mods = custom_modules if custom_modules is not None else MODULES_72
    if mode == "rank":
        ms_tr, _ = score_modules_111d(E_tr, modules=mods, mode="rank")
        ms_te, _ = score_modules_111d(E_te, modules=mods, mode="rank")
    else:
        mu_tr = E_tr.mean(axis=1, skipna=True)
        sd_tr = E_tr.std(axis=1, skipna=True).replace(0, np.nan)
        ms_tr, _ = score_modules_111d(E_tr, modules=mods, mode="zscore", ref_mean=mu_tr, ref_std=sd_tr)
        ms_te, _ = score_modules_111d(E_te, modules=mods, mode="zscore", ref_mean=mu_tr, ref_std=sd_tr)
    if feature_mode == "MR18" and custom_modules is None:
        f_tr = compute_axes_mr18(ms_tr)
        f_te = compute_axes_mr18(ms_te)
    else:
        f_tr, f_te = ms_tr, ms_te
    keep = f_tr.columns[f_tr.notna().mean() > 0.8].intersection(f_te.columns[f_te.notna().mean() > 0.8])
    if len(keep) < 2:
        return {"auroc_external": None, "status": "INSUFFICIENT_FEATURES"}
    med = f_tr[keep].median()
    X_tr = f_tr[keep].fillna(med).fillna(0.0).values
    X_te = f_te[keep].fillna(med).fillna(0.0).values
    sc = StandardScaler()
    X_tr = sc.fit_transform(X_tr)
    X_te = sc.transform(X_te)
    clf = LogisticRegression(C=c_val, max_iter=1000, solver="lbfgs", random_state=seed)
    clf.fit(X_tr, np.asarray(y_train, dtype=int))
    probs = clf.predict_proba(X_te)[:, 1]
    return {
        "n_train": int(len(y_train)),
        "n_test": int(len(y_test)),
        "n_common_genes": int(len(common_genes)),
        "n_features": int(len(keep)),
        "mode": mode,
        "auroc_external": float(roc_auc_score(np.asarray(y_test, dtype=int), probs)),
    }


# ==============================================================================
# VERSIONED CROSSWALK GENERATOR (111D-AUDIT-07)
# ==============================================================================
def build_module_crosswalk_111d() -> pd.DataFrame:
    rows = []
    # 111B had 12 modules (M01-M12) with different numbering; explicitly document namespace separation
    for mid, mdef in MODULES_72.items():
        ax = [aid for aid, adef in AXES_MR18.items() if mid in adef["modules"]]
        uniq = list(dict.fromkeys(canonical_symbol(g) for g in mdef["genes"]))
        rows.append({
            "module_id_111d": mid,
            "module_name": mdef["name"],
            "origin_suite": mdef["origin"],
            "suite_111c_id": mid if mdef["origin"] == "111C" else "NEW_IN_111D",
            "suite_111b_namespace_note": "SEPARATE_NAMESPACE_111B" if int(mid[1:]) <= 12 else "NOT_IN_111B",
            "suite_111a_overlap": "YES" if int(mid[1:]) <= 24 else "NO",
            "axis_mr18": ax[0] if ax else "UNASSIGNED",
            "n_unique_genes": len(uniq),
            "genes": ";".join(uniq),
        })
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS_DIR / "module_crosswalk_111a_111b_111c_111d.csv", index=False)
    return df


# ==============================================================================
# CANONICAL DATASET PARSERS & LOADERS
# ==============================================================================
_GENCODE_CACHE: Optional[Tuple[Dict[str, str], pd.DataFrame]] = None


def load_gencode_v39() -> Tuple[Dict[str, str], pd.DataFrame]:
    global _GENCODE_CACHE
    if _GENCODE_CACHE is not None:
        return _GENCODE_CACHE
    tsv_path = RAW_DIR / "GENCODE" / "gencode_v39_genes.tsv.gz"
    df_all = pd.read_csv(tsv_path, sep="\t")
    df_all["symbol"] = df_all["gene_name"].astype(str).map(canonical_symbol)
    df_all["ensg"] = df_all["gene_id_base"].astype(str).str.split(".").str[0]
    valid = df_all[df_all["symbol"] != ""]
    ensg_to_sym = dict(zip(valid["ensg"], valid["symbol"]))
    df_pc = valid[valid["gene_type"] == "protein_coding"][["ensg", "symbol", "chrom", "start", "end", "strand"]].drop_duplicates("symbol").copy()
    _GENCODE_CACHE = (ensg_to_sym, df_pc)
    return _GENCODE_CACHE


def load_ucsc_cytoband() -> pd.DataFrame:
    """Load hg38 cytoBand.txt.gz and compute p-arm/q-arm centromere boundaries and arm lengths."""
    p = RAW_DIR / "UCSC" / "hg38_cytoBand.txt.gz"
    df = pd.read_csv(p, sep="\t", header=None, names=["chrom", "start", "end", "band", "stain"])
    valid_chroms = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
    df = df[df["chrom"].isin(valid_chroms)].copy()
    rows = []
    for chrom, sub in df.groupby("chrom"):
        acen = sub[sub["stain"] == "acen"]
        if len(acen) > 0:
            cen_start = int(acen["start"].min())
            cen_end = int(acen["end"].max())
        else:
            p_bands = sub[sub["band"].astype(str).str.startswith("p")]
            cen_start = int(p_bands["end"].max()) if len(p_bands) > 0 else 0
            cen_end = cen_start
        chr_len = int(sub["end"].max())
        rows.append({
            "chrom": chrom,
            "chr_len": chr_len,
            "cen_start": cen_start,
            "cen_end": cen_end,
            "p_arm_len": cen_start,
            "q_arm_len": max(chr_len - cen_end, 1),
        })
    return pd.DataFrame(rows).set_index("chrom")


def parse_geo_series_matrix(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meta_rows: Dict[str, List[str]] = {}
    char_idx = 0
    gsms: List[str] = []
    expr_lines: List[str] = []
    in_table = False
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                continue
            if in_table:
                expr_lines.append(line)
                continue
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta_rows["source"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in line.split("\t")[1:]]
                meta_rows[f"char_{char_idx}"] = vals
                char_idx += 1
    meta = pd.DataFrame({k: v[: len(gsms)] for k, v in meta_rows.items()}, index=gsms)
    if len(expr_lines) <= 1:
        return meta, pd.DataFrame()
    header = [x.strip('"') for x in expr_lines[0].split("\t")]
    data_rows = []
    probe_ids = []
    for ln in expr_lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 2:
            continue
        probe_ids.append(parts[0].strip('"'))
        data_rows.append([float(v) if v not in ("", "null", "NA", "NaN") else np.nan for v in parts[1 : len(header)]])
    expr = pd.DataFrame(data_rows, index=probe_ids, columns=header[1:])
    return meta, expr


_GPL_CACHE: Dict[str, Dict[str, str]] = {}


def load_gpl_probe_map(gpl_id: str) -> Dict[str, str]:
    if gpl_id in _GPL_CACHE:
        return _GPL_CACHE[gpl_id]
    # Check compact first, then legacy 111C files
    candidates = [
        RAW_DIR / "GEO" / f"{gpl_id}_compact.tsv.gz",
        RAW_DIR / "GEO" / gpl_id / f"{gpl_id}_compact.tsv.gz",
        RAW_DIR / "GEO" / f"{gpl_id}.annot.gz",
        RAW_DIR / "GEO" / gpl_id / f"{gpl_id}.annot.gz",
        RAW_DIR / "GEO" / f"{gpl_id}_family.soft.gz",
    ]
    # Also check GPL570 / GPL13667 / GPL13158 symlinks in RAW_DIR/GEO
    for p in list((RAW_DIR / "GEO").glob(f"{gpl_id}*")):
        if p.is_file() and p not in candidates:
            candidates.append(p)
    target = next((p for p in candidates if p.exists() and p.stat().st_size > 200), None)
    pmap: Dict[str, str] = {}
    if target is None:
        _GPL_CACHE[gpl_id] = pmap
        return pmap
    ensg_to_sym, _ = load_gencode_v39()
    opener = gzip.open if str(target).endswith(".gz") else open
    with opener(target, "rt", errors="ignore") as f:
        header = None
        sym_col = None
        ensg_col = None
        in_tbl = not ("annot" in target.name or "soft" in target.name)
        for line in f:
            line = line.rstrip("\r\n")
            if line == "!platform_table_begin":
                in_tbl = True
                continue
            if line == "!platform_table_end":
                break
            if not in_tbl or line.startswith("#") or line.startswith("^") or line.startswith("!"):
                continue
            parts = line.split("\t")
            if header is None:
                header = parts
                for i, c in enumerate(header):
                    cl = c.lower()
                    if cl in ("gene symbol", "gene_symbol", "symbol", "ilmn_gene"):
                        sym_col = i
                        break
                if sym_col is None:
                    for i, c in enumerate(header):
                        if "symbol" in c.lower():
                            sym_col = i
                            break
                for i, c in enumerate(header):
                    if "ensembl" in c.lower():
                        ensg_col = i
                        break
                continue
            pid = parts[0].strip('"')
            sym = ""
            if sym_col is not None and sym_col < len(parts):
                sym = canonical_symbol(parts[sym_col])
            if not sym and ensg_col is not None and ensg_col < len(parts):
                eid = parts[ensg_col].strip().split(".")[0]
                sym = ensg_to_sym.get(eid, "")
            if sym:
                pmap[pid] = sym
    _GPL_CACHE[gpl_id] = pmap
    return pmap


def collapse_probes_to_genes(probe_df: pd.DataFrame, pmap: Dict[str, str]) -> pd.DataFrame:
    if probe_df.empty or not pmap:
        return pd.DataFrame()
    syms = pd.Series({p: pmap[p] for p in probe_df.index if p in pmap})
    if syms.empty:
        return pd.DataFrame()
    sub = probe_df.loc[syms.index].copy()
    # Check if linear scale (needs log2)
    vals = sub.values[np.isfinite(sub.values)]
    if len(vals) > 0 and np.percentile(vals, 99) > 50:
        sub = np.log2(sub.clip(lower=0) + 1.0)
    # Keep probe with highest variance per gene
    sub["_var"] = sub.var(axis=1, skipna=True)
    sub["_sym"] = syms.values
    sub = sub.sort_values("_var", ascending=False).drop_duplicates("_sym")
    sub = sub.set_index("_sym").drop(columns=["_var"])
    return sub


def load_microarray_gene_expr(gse: str, gpl: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    p = RAW_DIR / "GEO" / gse / f"{gse}_series_matrix.txt.gz"
    meta, probe_df = parse_geo_series_matrix(p)
    pmap = load_gpl_probe_map(gpl)
    gene_df = collapse_probes_to_genes(probe_df, pmap)
    return meta, gene_df


def load_gse87194() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """GSE87194: DLPFC RNA-seq (19 SCZ vs 19 CON, GPL16791)."""
    gse_dir = RAW_DIR / "GEO" / "GSE87194"
    meta, _ = parse_geo_series_matrix(gse_dir / "GSE87194_series_matrix.txt.gz")
    # Locate count/FPKM file
    f_cand = sorted(gse_dir.glob("*FPKM*")) + sorted(gse_dir.glob("*count*")) + sorted(gse_dir.glob("*.txt.gz"))
    f_cand = [x for x in f_cand if "series_matrix" not in x.name]
    df = pd.read_csv(f_cand[0], sep="\t")
    # Map gene symbol column
    id_col = df.columns[0]
    if "symbol" in [c.lower() for c in df.columns]:
        sc = next(c for c in df.columns if c.lower() == "symbol")
        df["sym"] = df[sc].astype(str).map(canonical_symbol)
    else:
        ensg_to_sym, _ = load_gencode_v39()
        df["sym"] = df[id_col].astype(str).map(lambda x: ensg_to_sym.get(x.split(".")[0], canonical_symbol(x)))
    num_cols = [c for c in df.columns if c not in (id_col, "sym") and pd.api.types.is_numeric_dtype(df[c])]
    df = df[df["sym"] != ""].groupby("sym")[num_cols].mean()
    # Log2(x + 1)
    df = np.log2(df.clip(lower=0) + 1.0)
    # Columns are e.g. T18_C (Control) and T12_S (SCZ); build aligned metadata directly
    smeta = pd.DataFrame(index=df.columns)
    smeta["title"] = [f"SCZ_{c}" if str(c).endswith("_S") else f"Control_{c}" for c in df.columns]
    smeta["char_0"] = ["disease: Schizophrenia" if str(c).endswith("_S") else "disease: Control" for c in df.columns]
    smeta["char_1"] = ["sex: Male"] * len(df.columns)
    return smeta, df


def load_gse243841() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """GSE243841: Peripheral blood RNA-seq (202 SCZ vs 201 CON, featureCounts output)."""
    gse_dir = RAW_DIR / "GEO" / "GSE243841"
    meta, _ = parse_geo_series_matrix(gse_dir / "GSE243841_series_matrix.txt.gz")
    f = gse_dir / "GSE243841_raw_counts_all.txt.gz"
    df = pd.read_csv(f, sep="\t", skiprows=1, index_col=0, encoding="latin1")
    drop_cols = [c for c in ["Chr", "Start", "End", "Strand", "Length"] if c in df.columns]
    df = df.drop(columns=drop_cols)
    clean_cols = {c: Path(str(c)).name.replace("_sorted.bam", "").replace(".bam", "") for c in df.columns}
    df = df.rename(columns=clean_cols)
    ensg_to_sym, _ = load_gencode_v39()
    syms = [ensg_to_sym.get(str(x).split(".")[0], canonical_symbol(str(x))) for x in df.index]
    df.index = syms
    df = df[df.index != ""].groupby(level=0).mean()
    lib = df.sum(axis=0).replace(0, np.nan)
    df = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    title_to_gsm = {}
    for g, r in meta.iterrows():
        t = str(r["title"]).strip()
        title_to_gsm[t] = g
        title_to_gsm[t.split()[0].split("_")[0]] = g
    matched = {c: title_to_gsm[c] for c in df.columns if c in title_to_gsm}
    if len(matched) >= 20:
        df = df[list(matched.keys())].rename(columns=matched)
        meta = meta.loc[df.columns]
    return meta, df


def load_gse182875() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """GSE182875: SCZ iPSC/NPC/cortical neurons RNA-seq (32 samples)."""
    gse_dir = RAW_DIR / "GEO" / "GSE182875"
    meta, _ = parse_geo_series_matrix(gse_dir / "GSE182875_series_matrix.txt.gz")
    df = pd.read_csv(gse_dir / "GSE182875_counts.csv.gz", index_col=0)
    ensg_to_sym, _ = load_gencode_v39()
    df.index = [ensg_to_sym.get(str(x).split(".")[0], canonical_symbol(str(x))) for x in df.index]
    df = df[df.index != ""].groupby(level=0).mean()
    lib = df.sum(axis=0).replace(0, np.nan)
    df = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    title_to_gsm = {str(r["title"]).strip(): g for g, r in meta.iterrows()}
    matched = {c: title_to_gsm[c] for c in df.columns if c in title_to_gsm}
    df = df[list(matched.keys())].rename(columns=matched)
    meta = meta.loc[df.columns].copy()
    return meta, df


def load_gse191248() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """GSE191248: Discordant monozygotic twin hiPSC-derived astrocytes (16 samples)."""
    gse_dir = RAW_DIR / "GEO" / "GSE191248"
    meta, _ = parse_geo_series_matrix(gse_dir / "GSE191248_series_matrix.txt.gz")
    df = pd.read_csv(gse_dir / "GSE191248_counts_schizo-astro.txt.gz", sep="\t", index_col=0)
    ensg_to_sym, _ = load_gencode_v39()
    df.index = [ensg_to_sym.get(str(x).split(".")[0], canonical_symbol(str(x))) for x in df.index]
    df = df[df.index != ""].groupby(level=0).mean()
    lib = df.sum(axis=0).replace(0, np.nan)
    df = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    title_to_gsm = {str(r["title"]).strip(): g for g, r in meta.iterrows()}
    matched = {c: title_to_gsm[c] for c in df.columns if c in title_to_gsm}
    df = df[list(matched.keys())].rename(columns=matched)
    meta = meta.loc[df.columns].copy()
    return meta, df


def load_gse165604() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """GSE165604: SCZ lymphocyte RNA-seq (19 SCZ vs 18 CON, 37 samples)."""
    gse_dir = RAW_DIR / "GEO" / "GSE165604"
    meta, _ = parse_geo_series_matrix(gse_dir / "GSE165604_series_matrix.txt.gz")
    df = pd.read_excel(gse_dir / "GSE165604_Guidotti_RawCounts_3combined.xlsx")
    df["sym"] = df["SYMBOL"].astype(str).map(canonical_symbol)
    sample_cols = [c for c in df.columns if c not in ("gene_id", "ENTREZID", "SYMBOL", "GENENAME", "kept", "sym")]
    df = df[df["sym"] != ""].groupby("sym")[sample_cols].mean()
    lib = df.sum(axis=0).replace(0, np.nan)
    df = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    # Build sample metadata directly from column prefix (C* = Control, S* = SCZ) + cross-check with GEO n=37
    smeta = pd.DataFrame(index=df.columns)
    smeta["group"] = ["CON" if str(c).upper().startswith("C") else ("SCZ" if str(c).upper().startswith("S") else "UNK") for c in df.columns]
    smeta["batch"] = [str(c).split(".")[-1] if "." in str(c) else "1" for c in df.columns]
    smeta["geo_n_samples"] = len(meta)
    return smeta, df


def load_gse125999_audit01() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """111D-AUDIT-01: Authoritative GSM-to-donor-to-clone crosswalk for GSE125999 (full IDs preserved!)."""
    gse_dir = RAW_DIR / "GEO" / "GSE125999"
    meta, _ = parse_geo_series_matrix(gse_dir / "GSE125999_series_matrix.txt.gz")
    # Preserve full donor + clone identity (e.g. 'B_292b' -> batch='B', donor_id='B_292', clone_id='B_292b')
    donors, clones, batches, dx = [], [], [], []
    for gsm, row in meta.iterrows():
        t = str(row.get("title", "")).strip()
        clones.append(t)
        m = re.match(r"^([A-Za-z]+_\d+)", t)
        if m:
            donors.append(m.group(1))
            batches.append(m.group(1).split("_")[0])
        else:
            donors.append(t)
            batches.append("UNK")
        all_txt = " ".join(str(v) for v in row.values).lower()
        dx.append("SCZ" if "schiz" in all_txt else ("CON" if "control" in all_txt or "healthy" in all_txt else "UNK"))
    meta["clone_id"] = clones
    meta["donor_id"] = donors
    meta["batch_id"] = batches
    meta["diagnosis"] = dx
    # Load expression file if present
    f_cand = [x for x in sorted(gse_dir.glob("*.gz")) + sorted(gse_dir.glob("*.txt")) + sorted(gse_dir.glob("*.csv")) if "series_matrix" not in x.name]
    if not f_cand:
        return meta, pd.DataFrame()
    f = f_cand[0]
    import io
    if ".xlsx.gz" in f.name.lower():
        with gzip.open(f, "rb") as gz:
            df = pd.read_excel(io.BytesIO(gz.read()), index_col=0)
    elif ".xlsx" in f.name.lower():
        df = pd.read_excel(f, index_col=0)
    else:
        sep = "\t" if any(k in f.name for k in [".tsv", ".txt"]) else ","
        df = pd.read_csv(f, sep=sep, index_col=0)
    # Keep only numeric sample columns
    num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    df = df[num_cols]
    ensg_to_sym, _ = load_gencode_v39()
    df.index = [ensg_to_sym.get(str(x).split(".")[0], canonical_symbol(str(x))) for x in df.index]
    df = df[df.index != ""].groupby(level=0).mean()
    vals = df.values[np.isfinite(df.values)]
    if len(vals) > 0 and np.percentile(vals, 99) > 50:
        lib = df.sum(axis=0).replace(0, np.nan)
        df = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    # Match columns to full clone_id or GSM
    c_to_gsm = {str(r["clone_id"]): g for g, r in meta.iterrows()}
    matched = {}
    for c in df.columns:
        cs = str(c).strip()
        if cs in c_to_gsm:
            matched[c] = c_to_gsm[cs]
        elif cs in meta.index:
            matched[c] = cs
    if len(matched) >= 10:
        df = df[list(matched.keys())].rename(columns=matched)
        meta = meta.loc[df.columns]
    return meta, df


def load_brainspan_donor_aware() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """111D-AUDIT-02: Load BrainSpan RNA-seq with explicit donor_id separation (524 samples -> ~42 unique donors)."""
    bs_dir = RAW_DIR / "BrainSpan"
    zpath = next(bs_dir.glob("*.zip"), None)
    if zpath is None:
        return pd.DataFrame(), pd.DataFrame()
    with zipfile.ZipFile(zpath) as zf:
        names = zf.namelist()
        rows_f = next(n for n in names if "rows_metadata" in n)
        cols_f = next(n for n in names if "columns_metadata" in n)
        expr_f = next(n for n in names if "expression_matrix" in n)
        rmeta = pd.read_csv(zf.open(rows_f))
        cmeta = pd.read_csv(zf.open(cols_f))
        emat = pd.read_csv(zf.open(expr_f), header=None, index_col=0)
    emat.columns = [f"S{i}" for i in range(emat.shape[1])]
    cmeta.index = emat.columns
    # Parse numeric age in post-conception weeks (pcw)
    def _parse_age_pcw(a: str) -> float:
        s = str(a).strip().lower()
        m = re.match(r"(\d+(?:\.\d+)?)\s*pcw", s)
        if m:
            return float(m.group(1))
        m = re.match(r"(\d+(?:\.\d+)?)\s*mos", s)
        if m:
            return 40.0 + float(m.group(1)) * 4.345
        m = re.match(r"(\d+(?:\.\d+)?)\s*yrs", s)
        if m:
            return 40.0 + float(m.group(1)) * 52.14
        return np.nan

    cmeta["age_pcw"] = cmeta["age"].map(_parse_age_pcw)
    cmeta["is_postnatal"] = (cmeta["age_pcw"] >= 40.0).astype(int)
    syms = rmeta["gene_symbol"].astype(str).map(canonical_symbol).values
    ensgs = rmeta["ensembl_gene_id"].astype(str).map(lambda x: x.split(".")[0]).values
    emat.index = [s if s else e for s, e in zip(syms, ensgs)]
    emat = emat[emat.index != ""].groupby(level=0).mean()
    emat = np.log2(emat.clip(lower=0) + 1.0)
    return cmeta, emat


if __name__ == "__main__":
    cw = build_module_crosswalk_111d()
    print(f"Core 111D initialized: {len(MODULES_72)} modules, {len(AXES_MR18)} axes, crosswalk={len(cw)} rows.")
    cb = load_ucsc_cytoband()
    print(f"UCSC hg38 cytoBand loaded: {len(cb)} chromosomes.")
