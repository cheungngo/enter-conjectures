import tempfile
"""
Core governance, frozen 24-module registry (M01-M24), gene alias resolution,
enter-genomics statistical primitives, strict RFC-8259 JSON serialization,
and two-axis grading (S1-S5 x A++-M) for Programme EC-2026 Suite 111A (Revision 111A-R2, ENTER-SIS 4.4).
"""
import gzip
import hashlib
import json
import math
import os
import re
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

WORK_DIR = Path(os.environ.get("EC2026_111A_WORK_DIR", str(Path(__file__).resolve().parents[3] / "results" / "111A")))
RAW_DIR = WORK_DIR / "public_cache" / "raw"
API_DIR = WORK_DIR / "public_cache" / "api_cache"
RES_DIR = WORK_DIR / "results"
FIG_DIR = WORK_DIR / "figures"
REPO_ENTER_GENOMICS = Path(os.environ.get("ENTER_GENOMICS_SRC", str(Path(tempfile.gettempdir()) / "enter-genomics" / "src")))

if REPO_ENTER_GENOMICS.exists() and str(REPO_ENTER_GENOMICS / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ENTER_GENOMICS / "src"))

# Governance constants (111A-R2 / ENTER-SIS 4.4)
GOVERNANCE = {
    "programme": "EC-2026",
    "suite": "111A",
    "revision": "111A-R2",
    "governance_spec": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "DONOR_LEVEL_INFERENCE": True,
    "PSEUDOREPLICATION_ALLOWED": False,
    "SEX_INTERACTION_REQUIRED_FOR_SEX_SPECIFIC_CLAIMS": True,
    "XIST_ONLY_SEX_CLASSIFICATION": False,
    "BH_FDR_THRESHOLD": 0.05,
    "TOST_ALPHA": 0.05,
    "TOST_CONFIDENCE_INTERVAL": 0.90,
    "PRIMARY_EQUIVALENCE_MARGIN_SD": 0.35,
    "SENSITIVITY_EQUIVALENCE_MARGIN_SD": 0.50,
    "RANDOM_SEED": 2026111,
}

# Frozen gene alias map (111A-DRIFT-11)
GENE_ALIASES = {
    "ATP5G3": "ATP5MC3",
    "ATP5A1": "ATP5F1A",
    "ATP5B": "ATP5F1B",
    "GPR30": "GPER1",
    "ER-ALPHA": "ESR1",
    "ER-BETA": "ESR2",
    "SERCA2": "ATP2A2",
    "SERCA3": "ATP2A3",
    "PMCA1": "ATP2B1",
    "PMCA2": "ATP2B2",
    "PMCA3": "ATP2B3",
    "PMCA4": "ATP2B4",
    "EMRE": "SMDT1",
    "PTPIP51": "RMDN3",
    "PSD95": "DLG4",
    "NURR1": "NR4A2",
    "MCT1": "SLC16A1",
    "MCT4": "SLC16A3",
}

def canonical_gene(sym: str) -> str:
    if not isinstance(sym, str):
        return ""
    s = sym.strip().upper()
    if "///" in s:
        s = s.split("///")[0].strip()
    return GENE_ALIASES.get(s, s)

# Frozen 24-module registry (M01-M24)
MODULE_REGISTRY: Dict[str, Dict[str, Any]] = {
    "M01": {"name": "Estrogen receptor expression", "studies": ["A","B","D","F"], "min_cov": 0.5,
            "genes": ["GPER1", "ESR1", "ESR2", "CYP19A1"]},
    "M02": {"name": "Estrogen-associated transcription", "studies": ["B","D","I"], "min_cov": 0.7,
            "genes": ["GREB1", "PGR", "TFF1", "XBP1", "CCND1", "MYC", "FOS", "IGFBP4", "CA12", "NRIP1", "PDZK1", "SLC9A3R1"]},
    "M03": {"name": "MAPK-associated signaling", "studies": ["B","C","D"], "min_cov": 0.7,
            "genes": ["MAPK1", "MAPK3", "MAP2K1", "MAP2K2", "RAF1", "BRAF", "EGFR", "SRC", "DUSP1", "DUSP6", "FOS", "JUN"]},
    "M04": {"name": "AKT-mTOR-associated signaling", "studies": ["B","C","D"], "min_cov": 0.7,
            "genes": ["AKT1", "AKT2", "PIK3CA", "PIK3R1", "MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1", "TSC1", "TSC2", "PTEN", "GSK3B"]},
    "M05": {"name": "Glycolysis", "studies": ["B","C","D","E","F","I"], "min_cov": 0.7,
            "genes": ["HK1", "HK2", "GPI", "PFKM", "PFKP", "ALDOA", "ALDOC", "TPI1", "GAPDH", "PGK1", "PGAM1", "ENO1", "ENO2", "PKM"]},
    "M06": {"name": "Lactate metabolism", "studies": ["D","E","I"], "min_cov": 0.7,
            "genes": ["LDHA", "LDHB", "SLC16A1", "SLC16A3", "BSG", "PDHA1", "PDK1", "PDK3"]},
    "M07": {"name": "OXPHOS complexes I-V", "studies": ["D","E","F","I"], "min_cov": 0.7,
            "genes": ["NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "CYC1", "COX4I1", "COX5A", "COX6C", "ATP5F1A", "ATP5F1B", "ATP5MC3", "ATP5PO"]},
    "M08": {"name": "ATP synthesis", "studies": ["B","D","E"], "min_cov": 0.7,
            "genes": ["ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5PB", "ATP5PD", "ATP5PO", "SLC25A4", "SLC25A5", "SLC25A6"]},
    "M09": {"name": "NAD+ maintenance", "studies": ["C","D","E"], "min_cov": 0.7,
            "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "QPRT", "SIRT1", "SIRT3", "SIRT5", "PARP1", "CD38"]},
    "M10": {"name": "Mitochondrial RNA maintenance", "studies": ["D","E"], "min_cov": 0.7,
            "genes": ["POLRMT", "TFAM", "TFB2M", "TEFM", "LRPPRC", "SLIRP", "PNPT1", "SUPV3L1", "FASTKD2", "MRPL12", "MRPS12", "TWNK"]},
    "M11": {"name": "ER calcium uptake", "studies": ["B","D","E","G"], "min_cov": 0.6,
            "genes": ["ATP2A1", "ATP2A2", "ATP2A3", "PLN", "SLN", "CALR", "CANX", "HSPA5"]},
    "M12": {"name": "ER calcium release", "studies": ["B","D","E","G"], "min_cov": 0.7,
            "genes": ["ITPR1", "ITPR2", "ITPR3", "RYR1", "RYR2", "RYR3", "TMCO1"]},
    "M13": {"name": "Plasma-membrane calcium extrusion", "studies": ["D","E","G"], "min_cov": 0.7,
            "genes": ["ATP2B1", "ATP2B2", "ATP2B3", "ATP2B4", "SLC8A1", "SLC8A2", "SLC8A3"]},
    "M14": {"name": "Store-operated calcium entry", "studies": ["B","D","E"], "min_cov": 0.7,
            "genes": ["STIM1", "STIM2", "ORAI1", "ORAI2", "ORAI3", "TRPC1", "SARAF"]},
    "M15": {"name": "Mitochondrial calcium handling", "studies": ["D","E"], "min_cov": 0.7,
            "genes": ["MCU", "MCUB", "MICU1", "MICU2", "MICU3", "SMDT1", "SLC8B1", "VDAC1", "VDAC2"]},
    "M16": {"name": "ER-mitochondrial contact", "studies": ["D","E"], "min_cov": 0.7,
            "genes": ["MFN1", "MFN2", "VAPB", "RMDN3", "PACS2", "SIGMAR1", "HSPA9", "FIS1", "BCAP31"]},
    "M17": {"name": "Synaptic maintenance", "studies": ["B","D","F","G"], "min_cov": 0.7,
            "genes": ["GRIN1", "GRIN2A", "GRIN2B", "CACNA1C", "CACNA1D", "SNAP25", "SYP", "DLG4", "SHANK2", "SHANK3", "SYN1", "SYT1", "NRXN1"]},
    "M18": {"name": "GABAergic interneuron maturation", "studies": ["D","F"], "min_cov": 0.7,
            "genes": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP", "LHX6", "DLX1", "DLX2", "ERBB4", "NKX2-1"]},
    "M19": {"name": "Oligodendrocyte and myelination", "studies": ["D","F"], "min_cov": 0.7,
            "genes": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP", "OLIG1", "OLIG2", "SOX10", "ABCA8", "CLDN11"]},
    "M20": {"name": "XCI erosion and X-linked dosage", "studies": ["A","C","D"], "min_cov": 0.7,
            "genes": ["XIST", "TSIX", "JPX", "FTX", "KDM6A", "KDM5C", "DDX3X", "EIF1AX", "RPS4X", "ZFX", "ATRX", "MECP2", "HUWE1", "OGT", "PGK1", "HPRT1"]},
    "M21": {"name": "Proteostasis and chaperonin coordination", "studies": ["C","D","E"], "min_cov": 0.7,
            "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "PSMB5", "PSMB6", "PSMD1", "HSPA8", "HSP90AA1", "BECN1", "MAP1LC3B", "SQSTM1"]},
    "M22": {"name": "Polyamine and hypusination", "studies": ["C","D","E"], "min_cov": 0.7,
            "genes": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "DHPS", "DOHH", "EIF5A", "EIF5A2", "AZIN1"]},
    "M23": {"name": "DNA repair and genome maintenance", "studies": ["C","D","E"], "min_cov": 0.7,
            "genes": ["OGG1", "APEX1", "XRCC1", "POLB", "PARP1", "ATM", "ATR", "BRCA1", "RAD51", "TP53", "MDM2", "CDKN1A", "KPNA2", "XPO1", "RAN"]},
    "M24": {"name": "Original schizophrenia candidate signatures", "studies": ["A","B","C","D","E","F","G","H","I"], "min_cov": 0.5,
            "genes": ["ENO1", "LDHA", "LDHB", "ATP5MC3", "ATP2A2", "PLN", "GPER1", "ABCA8", "IL13RA2", "NR4A2", "FAM20A", "EMCN", "PRPH2", "OSR2", "CST1", "SULT1B1"]},
}

PRIMARY_RECEPTORS = ["GPER1", "ESR1", "ESR2", "CYP19A1"]
FEMALE_SCZ_CANDIDATES = ["FAM20A", "PLN", "EMCN", "PRPH2", "OSR2", "CST1", "ABCA8", "NR4A2", "SULT1B1"]
PRIMARY_12_CANDIDATES = ["ENO1", "LDHA", "LDHB", "ATP5MC3", "ATP2A2", "PLN", "GPER1", "ABCA8", "IL13RA2", "NR4A2", "FAM20A", "EMCN"]
ISOFORM_PRIMARY_20 = ["ATP2A2", "ATP2B1", "ATP2B2", "ATP2B3", "ATP2B4", "RYR1", "RYR2", "RYR3",
                      "ITPR1", "ITPR2", "ITPR3", "CACNA1C", "GPER1", "ENO1", "LDHA", "LDHB",
                      "ATP5MC3", "PLN", "NR4A2", "ABCA8"]
ISOFORM_SYNAPTIC_9 = ["GRIN1", "GRIN2A", "GRIN2B", "CACNA1D", "SNAP25", "SYP", "DLG4", "SHANK2", "SHANK3"]

# Cell-type & cortical-layer marker panels for 111AvF / 111AvE composition adjustment
CELL_MARKERS = {
    "Excitatory": ["SLC17A7", "SATB2", "CAMK2A", "NRGN", "NEUROD6"],
    "Inhibitory": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP"],
    "Astrocyte": ["AQP4", "GFAP", "ALDH1L1", "SLC1A2", "SLC1A3", "GJA1"],
    "Oligodendrocyte": ["MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP"],
    "OPC": ["PDGFRA", "CSPG4", "VCAN", "OLIG1", "OLIG2"],
    "Microglia": ["CX3CR1", "P2RY12", "TMEM119", "AIF1", "CSF1R", "C1QA"],
    "Vascular": ["CLDN5", "FLT1", "PECAM1", "VWF", "EMCN"],
}
LAYER_MARKERS = {
    "L1": ["RELN", "AQP4", "NDNF", "CXCL14"],
    "L2_3": ["CUX2", "LAMP5", "CARTPT", "RASGRF2", "CALB1"],
    "L4": ["RORB", "KCNIP2", "PCP4"],
    "L5": ["PCP4", "FEZF2", "BCL11B", "VAT1L", "HTR2C"],
    "L6": ["NR4A2", "FOXP2", "TLE4", "SYT6", "OPRK1"],
    "WM": ["MBP", "PLP1", "MOBP", "MOG", "MAG", "ABCA8"],
}
LEUKOCYTE_MARKERS = {
    "Neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9"],
    "Monocyte": ["CD14", "LYZ", "VCAN", "FCN1", "CSF1R"],
    "T_cell": ["CD3D", "CD3E", "CD3G", "IL7R", "TCF7"],
    "B_cell": ["CD19", "MS4A1", "CD79A", "CD79B", "BANK1"],
    "NK_cell": ["GNLY", "NKG7", "KLRD1", "NCAM1", "PRF1"],
}


def sanitize_json(obj: Any) -> Any:
    """Strict RFC-8259 JSON sanitizer: converts NaN/Inf/numpy scalars cleanly (ALLOW_NAN=False)."""
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return [sanitize_json(x) for x in obj.tolist()]
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(x) for x in obj]
    return str(obj)


def write_strict_json(path: Path, data: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(data)
    text = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(text, encoding="utf-8")
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---- Statistical Primitives (ENTER-GENOMICS / ENTER-SIS 4.4) ----

def bh_fdr(pvals: List[Optional[float]]) -> List[Optional[float]]:
    """Benjamini-Hochberg FDR within a prespecified testing family, preserving None."""
    indexed = [(i, float(p)) for i, p in enumerate(pvals) if p is not None and not np.isnan(p)]
    out: List[Optional[float]] = [None] * len(pvals)
    m = len(indexed)
    if m == 0:
        return out
    indexed.sort(key=lambda x: x[1])
    q_arr = [0.0] * m
    prev = 1.0
    for rank_idx in range(m - 1, -1, -1):
        rank = rank_idx + 1
        p = indexed[rank_idx][1]
        q = min(prev, p * m / rank)
        q_arr[rank_idx] = min(1.0, max(0.0, q))
        prev = q_arr[rank_idx]
    for (orig_i, _), q in zip(indexed, q_arr):
        out[orig_i] = q
    return out


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> Dict[str, Any]:
    """Donor-level Hedges' g with exact small-sample J correction, Welch t-test, and 95% CI."""
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"n1": n1, "n0": n0, "g": None, "se": None, "ci_lo": None, "ci_hi": None, "p": None}
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    df = n1 + n0 - 2
    sp = math.sqrt(max(((n1 - 1) * v1 + (n0 - 1) * v0) / df, 1e-12))
    d = (m1 - m0) / sp
    J = 1.0 - 3.0 / max(4.0 * df - 1.0, 1.0)
    g = J * d
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return {
        "n1": n1, "n0": n0, "mean1": m1, "mean0": m0, "diff": m1 - m0,
        "g": g, "se": se, "ci_lo": g - 1.96 * se, "ci_hi": g + 1.96 * se,
        "p": float(p) if np.isfinite(p) else None,
    }


def paired_tost_and_signflip(diffs: np.ndarray, margin_primary: float = 0.35, margin_sens: float = 0.50) -> Dict[str, Any]:
    """
    Paired standardized effect d_z = mean(diff)/sd(diff), formal TOST equivalence at alpha=0.05 (90% CI),
    and exact paired sign-flip permutation p-value (when n <= 16; else 10,000 Monte Carlo sign-flips).
    """
    d = np.asarray(diffs, dtype=float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 2:
        return {"n_pairs": n, "status": "UNDERPOWERED", "p_min_exact": None}
    mu = float(np.mean(d))
    sd = float(np.std(d, ddof=1))
    se = sd / math.sqrt(n) if sd > 0 else 1e-12
    dz = mu / sd if sd > 0 else 0.0
    se_dz = math.sqrt(1.0 / n + (dz ** 2) / (2.0 * n))
    t_stat, p_ttest = stats.ttest_1samp(d, 0.0)
    t_crit_90 = float(stats.t.ppf(0.95, df=n - 1))
    ci90_lo = dz - t_crit_90 * se_dz
    ci90_hi = dz + t_crit_90 * se_dz

    # TOST on standardized dz scale
    t_lo_p = (dz - (-margin_primary)) / se_dz
    t_hi_p = (margin_primary - dz) / se_dz
    p_tost_primary = max(float(stats.t.sf(t_lo_p, df=n - 1)), float(stats.t.sf(t_hi_p, df=n - 1)))

    t_lo_s = (dz - (-margin_sens)) / se_dz
    t_hi_s = (margin_sens - dz) / se_dz
    p_tost_sens = max(float(stats.t.sf(t_lo_s, df=n - 1)), float(stats.t.sf(t_hi_s, df=n - 1)))

    # Exact sign-flip permutation test
    p_min_exact = 2.0 / (2 ** n) if n <= 20 else 1e-6
    obs = abs(mu)
    if n <= 15:
        # Exact enumeration of all 2^n sign flips
        signs = np.array(np.meshgrid(*[[-1, 1]] * n)).T.reshape(-1, n)
        perm_means = np.abs(signs @ d) / n
        p_exact = float(np.mean(perm_means >= obs - 1e-12))
    else:
        rng = np.random.default_rng(GOVERNANCE["RANDOM_SEED"])
        signs = rng.choice([-1.0, 1.0], size=(10000, n))
        perm_means = np.abs(signs @ d) / n
        p_exact = float((np.sum(perm_means >= obs - 1e-12) + 1) / 10001)

    sig_diff = (p_ttest < 0.05)
    equiv_primary = (p_tost_primary < 0.05)
    equiv_sens = (p_tost_sens < 0.05)
    if sig_diff and not equiv_primary:
        interp = "DETECTABLE_RESPONSE"
    elif (not sig_diff) and equiv_primary:
        interp = "EQUIVALENCE_ESTABLISHED_0.35"
    elif (not sig_diff) and equiv_sens:
        interp = "EQUIVALENCE_ESTABLISHED_0.50_SENS"
    elif sig_diff and equiv_primary:
        interp = "DETECTABLE_BUT_SMALL"
    else:
        interp = "INCONCLUSIVE"

    return {
        "n_pairs": n, "mean_diff": mu, "sd_diff": sd, "dz": dz, "se_dz": se_dz,
        "ci90_lo": ci90_lo, "ci90_hi": ci90_hi,
        "t_stat": float(t_stat), "p_ttest": float(p_ttest),
        "p_exact_signflip": p_exact, "p_min_exact": p_min_exact,
        "p_tost_035": p_tost_primary, "p_tost_050": p_tost_sens,
        "equiv_035": equiv_primary, "equiv_050": equiv_sens,
        "interpretation": interp,
    }


def paule_mandel_meta(effects: List[float], ses: List[float]) -> Dict[str, Any]:
    """Random-effects Paule-Mandel meta-analysis with I^2 and HKSJ sensitivity."""
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    mask = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[mask], s[mask]
    k = len(y)
    if k == 0:
        return {"k": 0, "mu": None, "se": None, "p": None, "tau2": None, "I2": None}
    if k == 1:
        z = y[0] / s[0]
        return {"k": 1, "mu": float(y[0]), "se": float(s[0]), "ci_lo": float(y[0] - 1.96 * s[0]),
                "ci_hi": float(y[0] + 1.96 * s[0]), "p": float(2 * stats.norm.sf(abs(z))), "tau2": 0.0, "I2": 0.0}
    v = s ** 2
    # Fixed-effect Q
    w_fe = 1.0 / v
    mu_fe = np.sum(w_fe * y) / np.sum(w_fe)
    Q = float(np.sum(w_fe * (y - mu_fe) ** 2))
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100.0 if Q > 0 else 0.0

    # Iterative Paule-Mandel tau^2
    tau2 = 0.0
    for _ in range(100):
        w = 1.0 / (v + tau2)
        mu = np.sum(w * y) / np.sum(w)
        F_tau = np.sum(w * (y - mu) ** 2) - (k - 1)
        if F_tau <= 0 and tau2 == 0.0:
            break
        if abs(F_tau) < 1e-8:
            break
        denom = np.sum((w ** 2) * ((y - mu) ** 2))
        if denom <= 1e-12:
            break
        step = F_tau / denom
        tau2 = max(0.0, tau2 + step)

    w = 1.0 / (v + tau2)
    mu = float(np.sum(w * y) / np.sum(w))
    se = float(math.sqrt(1.0 / np.sum(w)))
    z = mu / se if se > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    # HKSJ adjustment
    q_star = float(np.sum(w * (y - mu) ** 2) / (k - 1))
    se_hksj = se * math.sqrt(max(q_star, 1.0))
    t_hksj = mu / se_hksj if se_hksj > 0 else 0.0
    p_hksj = float(2.0 * stats.t.sf(abs(t_hksj), df=k - 1))
    return {
        "k": k, "mu": mu, "se": se, "ci_lo": mu - 1.96 * se, "ci_hi": mu + 1.96 * se,
        "p": p, "tau2": float(tau2), "Q": Q, "I2": I2, "se_hksj": se_hksj, "p_hksj": p_hksj,
    }


def ols_interaction(y: np.ndarray, diag: np.ndarray, sex: np.ndarray, covs: Optional[np.ndarray] = None) -> Dict[str, Any]:
    """
    Formal OLS model: Y ~ Diagnosis + Sex + Diagnosis*Sex (+ optional covariates).
    Returns coefficients, SEs, and p-values for Diagnosis, Sex, and Diagnosis x Sex.
    """
    y = np.asarray(y, dtype=float)
    d = np.asarray(diag, dtype=float)
    s = np.asarray(sex, dtype=float)
    mask = np.isfinite(y) & np.isfinite(d) & np.isfinite(s)
    if covs is not None:
        covs = np.asarray(covs, dtype=float)
        if covs.ndim == 1:
            covs = covs[:, None]
        mask = mask & np.all(np.isfinite(covs), axis=1)
        covs = covs[mask]
    y, d, s = y[mask], d[mask], s[mask]
    n = len(y)
    # Require >= 2 per Diagnosis x Sex cell
    cells = [np.sum((d == dv) & (s == sv)) for dv in (0, 1) for sv in (0, 1)]
    if min(cells) < 2:
        return {"n": n, "cell_counts": [int(c) for c in cells], "estimable": False,
                "beta_diag": None, "p_diag": None, "beta_inter": None, "p_inter": None}
    X_cols = [np.ones(n), d, s, d * s]
    if covs is not None and covs.shape[1] > 0:
        for j in range(covs.shape[1]):
            c = covs[:, j]
            if np.std(c) > 1e-8:
                X_cols.append((c - np.mean(c)) / np.std(c))
    X = np.column_stack(X_cols)
    p_cols = X.shape[1]
    if n <= p_cols + 1:
        return {"n": n, "cell_counts": [int(c) for c in cells], "estimable": False,
                "beta_diag": None, "p_diag": None, "beta_inter": None, "p_inter": None}
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = n - p_cols
    s2 = float(np.sum(resid ** 2) / df)
    cov_b = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(cov_b), 1e-18))
    t_vals = beta / se
    p_vals = 2.0 * stats.t.sf(np.abs(t_vals), df=df)
    return {
        "n": int(n), "df": int(df), "cell_counts": [int(c) for c in cells], "estimable": True,
        "beta_diag": float(beta[1]), "se_diag": float(se[1]), "p_diag": float(p_vals[1]),
        "beta_sex": float(beta[2]), "se_sex": float(se[2]), "p_sex": float(p_vals[2]),
        "beta_inter": float(beta[3]), "se_inter": float(se[3]), "p_inter": float(p_vals[3]),
    }


def yanai_tau(vals: np.ndarray, min_threshold: float = 1.0) -> Optional[float]:
    """Yanai tissue specificity tau; returns None if max expression < min_threshold."""
    x = np.asarray(vals, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 2 or np.max(x) < min_threshold:
        return None
    x_norm = np.maximum(x, 0.0) / np.max(x)
    return float(np.sum(1.0 - x_norm) / (len(x) - 1))


def ledoit_wolf_corr(X: np.ndarray) -> np.ndarray:
    """Ledoit-Wolf shrinkage correlation matrix (samples x features)."""
    X = np.asarray(X, dtype=float)
    if X.shape[0] < 3 or X.shape[1] < 2:
        return np.eye(X.shape[1])
    # Standardize columns
    mu = np.nanmean(X, axis=0)
    sd = np.nanstd(X, axis=0, ddof=1)
    sd[sd < 1e-12] = 1.0
    Z = (X - mu) / sd
    Z = np.nan_to_num(Z, nan=0.0)
    n, p = Z.shape
    S = (Z.T @ Z) / n
    # Target: identity (since standardized)
    F = np.eye(p)
    # Oracle approximating shrinkage intensity
    delta = np.sum((S - F) ** 2)
    if delta < 1e-12:
        return F
    # Compute pi_hat
    pi_sum = 0.0
    for i in range(n):
        zi = Z[i:i+1, :].T @ Z[i:i+1, :]
        pi_sum += np.sum((zi - S) ** 2)
    pi_hat = pi_sum / (n ** 2)
    lam = min(1.0, max(0.0, pi_hat / delta))
    C = (1.0 - lam) * S + lam * F
    d = np.sqrt(np.maximum(np.diag(C), 1e-12))
    R = C / np.outer(d, d)
    np.fill_diagonal(R, 1.0)
    return np.clip(R, -1.0, 1.0)


def mean_offdiag(R: np.ndarray) -> float:
    p = R.shape[0]
    if p < 2:
        return float("nan")
    iu = np.triu_indices(p, k=1)
    return float(np.mean(R[iu]))


def score_module_z(expr_df: pd.DataFrame, genes: List[str], min_cov: float = 0.5, min_genes: int = 3) -> Tuple[Optional[pd.Series], Dict[str, Any]]:
    """
    Compute sample-level z-scored module score (genes x samples DataFrame).
    Requires >= min_genes and coverage >= min_cov (or explicit reporting if below).
    """
    present = [g for g in genes if g in expr_df.index]
    cov = len(present) / max(len(genes), 1)
    meta = {"n_total": len(genes), "n_present": len(present), "coverage": round(cov, 4), "present_genes": present}
    if len(present) < min_genes or cov < min_cov:
        return None, meta
    sub = expr_df.loc[present].astype(float)
    # Row-wise z-score across samples
    mu = sub.mean(axis=1)
    sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    score = z.mean(axis=0, skipna=True)
    return score, meta


def score_module_rank_within_sample(expr_df: pd.DataFrame, genes: List[str]) -> Tuple[Optional[pd.Series], Dict[str, Any]]:
    """
    Frozen within-sample percentile-rank module score for leakage-free cross-tissue transport (111AvI.1).
    Does NOT use test-cohort gene means/SDs or phenotype labels.
    """
    present = [g for g in genes if g in expr_df.index]
    cov = len(present) / max(len(genes), 1)
    meta = {"n_total": len(genes), "n_present": len(present), "coverage": round(cov, 4)}
    if len(present) < 2:
        return None, meta
    ranks = expr_df.rank(axis=0, pct=True)
    score = ranks.loc[present].mean(axis=0)
    return score, meta


def auroc_with_bootstrap(y_true: np.ndarray, scores: np.ndarray, n_boot: int = 1000, seed: int = 2026111) -> Dict[str, Any]:
    """Non-parametric AUROC (Mann-Whitney U) & AUPRC with stratified bootstrap 95% CI."""
    y = np.asarray(y_true, dtype=int)
    s = np.asarray(scores, dtype=float)
    mask = np.isfinite(s) & np.isin(y, [0, 1])
    y, s = y[mask], s[mask]
    n1, n0 = int(np.sum(y == 1)), int(np.sum(y == 0))
    if n1 < 3 or n0 < 3:
        return {"n1": n1, "n0": n0, "auroc": None, "ci_lo": None, "ci_hi": None, "auprc": None, "p": None}

    def calc_auc(yt, sc):
        pos = sc[yt == 1]
        neg = sc[yt == 0]
        u, _ = stats.mannwhitneyu(pos, neg, alternative="two-sided")
        return float(u / (len(pos) * len(neg)))

    def calc_auprc(yt, sc):
        order = np.argsort(-sc)
        yt_s = yt[order]
        tp = np.cumsum(yt_s)
        prec = tp / np.arange(1, len(yt_s) + 1)
        return float(np.sum(prec * yt_s) / max(np.sum(yt_s), 1))

    auc = calc_auc(y, s)
    auprc = calc_auprc(y, s)
    _, p_mwu = stats.mannwhitneyu(s[y == 1], s[y == 0], alternative="two-sided")

    rng = np.random.default_rng(seed)
    idx1 = np.where(y == 1)[0]
    idx0 = np.where(y == 0)[0]
    boots = []
    for _ in range(n_boot):
        b1 = rng.choice(idx1, size=n1, replace=True)
        b0 = rng.choice(idx0, size=n0, replace=True)
        idx = np.concatenate([b1, b0])
        boots.append(calc_auc(y[idx], s[idx]))
    ci_lo, ci_hi = float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))
    return {"n1": n1, "n0": n0, "auroc": auc, "ci_lo": ci_lo, "ci_hi": ci_hi, "auprc": auprc, "p": float(p_mwu)}


def effective_rank_svd(M: np.ndarray) -> Optional[float]:
    """Effective rank r_eff = exp(-sum p_i log p_i) on complete-case standardized matrix (no missing-as-zero!)."""
    M = np.asarray(M, dtype=float)
    if M.ndim != 2 or M.shape[0] < 2 or M.shape[1] < 2 or not np.all(np.isfinite(M)):
        return None
    # Standardize columns
    sd = np.std(M, axis=0, ddof=1)
    keep = sd > 1e-12
    if np.sum(keep) < 2:
        return None
    Z = (M[:, keep] - np.mean(M[:, keep], axis=0)) / sd[keep]
    s = np.linalg.svd(Z, compute_uv=False)
    s = s[s > 1e-12]
    if len(s) == 0:
        return None
    p = s / np.sum(s)
    return float(math.exp(-np.sum(p * np.log(p))))


def parse_geo_series_matrix_meta(gz_path: Path) -> pd.DataFrame:
    """Parse GEO series_matrix.txt.gz sample metadata into a clean DataFrame indexed by GSM accession."""
    titles, gsms, sources = [], [], []
    char_rows: List[List[str]] = []
    desc_rows: List[List[str]] = []
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
            if parts[0] == "!Sample_title":
                titles = parts[1:]
            elif parts[0] == "!Sample_geo_accession":
                gsms = parts[1:]
            elif parts[0] == "!Sample_source_name_ch1":
                sources = parts[1:]
            elif parts[0] == "!Sample_characteristics_ch1":
                char_rows.append(parts[1:])
            elif parts[0] == "!Sample_description":
                desc_rows.append(parts[1:])
    n = len(gsms)
    rows = []
    for i in range(n):
        rec: Dict[str, Any] = {
            "gsm": gsms[i],
            "title": titles[i] if i < len(titles) else "",
            "source": sources[i] if i < len(sources) else "",
        }
        for ci, crow in enumerate(char_rows):
            if i < len(crow) and crow[i]:
                val = crow[i]
                if ":" in val:
                    k, v = val.split(":", 1)
                    k_clean = re.sub(r"[^a-z0-9_]+", "_", k.strip().lower()).strip("_")
                    if k_clean in rec:
                        k_clean = f"{k_clean}_{ci}"
                    rec[k_clean] = v.strip()
                else:
                    rec[f"char_{ci}"] = val
        for di, drow in enumerate(desc_rows):
            if i < len(drow) and drow[i]:
                rec[f"desc_{di}"] = drow[i]
        rows.append(rec)
    return pd.DataFrame(rows).set_index("gsm") if rows else pd.DataFrame()


def load_gpl570_map() -> Dict[str, str]:
    """Load GPL570 probe -> canonical gene symbol map from cached GPL570.annot.gz."""
    p = RAW_DIR / "GEO" / "GPL570" / "GPL570.annot.gz"
    mp: Dict[str, str] = {}
    if not p.exists():
        return mp
    in_table = False
    id_col, sym_col = 0, 2
    with gzip.open(p, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_table = True
                hdr = f.readline().rstrip("\n").split("\t")
                for idx, h in enumerate(hdr):
                    if h == "ID":
                        id_col = idx
                    elif h == "Gene symbol":
                        sym_col = idx
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_table:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > max(id_col, sym_col):
                    sym = canonical_gene(parts[sym_col])
                    if sym:
                        mp[parts[id_col].strip()] = sym
    return mp


def load_geo_microarray_expr(gz_path: Path, probe_map: Dict[str, str]) -> pd.DataFrame:
    """Parse GEO series_matrix expression table, map probes to canonical genes (max-mean probe per gene), log2 if needed."""
    lines = []
    in_tbl = False
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tbl:
                lines.append(line)
    if len(lines) < 2:
        return pd.DataFrame()
    hdr = [x.strip().strip('"') for x in lines[0].rstrip("\n").split("\t")]
    cols = hdr[1:]
    # Group by canonical gene, keeping probe with highest mean expression
    best_row: Dict[str, Tuple[float, np.ndarray]] = {}
    for ln in lines[1:]:
        parts = ln.rstrip("\n").split("\t")
        if len(parts) < len(hdr):
            continue
        pid = parts[0].strip().strip('"')
        sym = probe_map.get(pid)
        if not sym:
            continue
        try:
            vals = np.array([float(x) if x not in ("", "null", "NA", "NaN") else np.nan for x in parts[1:len(hdr)]], dtype=float)
        except ValueError:
            continue
        mu = float(np.nanmean(vals)) if np.any(np.isfinite(vals)) else -1e9
        if sym not in best_row or mu > best_row[sym][0]:
            best_row[sym] = (mu, vals)
    df = pd.DataFrame({g: v[1] for g, v in best_row.items()}, index=cols).T
    # Log2 transform if values look linear (99th percentile > 50)
    q99 = float(np.nanpercentile(df.values[np.isfinite(df.values)], 99))
    if q99 > 50.0:
        df = np.log2(np.maximum(df, 0.0) + 1.0)
    return df


def compute_evidence_score(D: float, R: float, Q: float, C: float, S: float) -> float:
    """Suite 111A 5-dimension evidence score: E = 25*(0.30*D + 0.25*R + 0.15*Q + 0.15*C + 0.15*S)."""
    return round(25.0 * (0.30 * D + 0.25 * R + 0.15 * Q + 0.15 * C + 0.15 * S), 2)
