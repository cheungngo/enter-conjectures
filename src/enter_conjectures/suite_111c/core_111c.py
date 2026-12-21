"""Core utilities, frozen 48-module registry, data loaders, and ENTER-SIS 4.4 statistics for Suite 111C."""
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

WORK_DIR = Path(os.environ.get(
    "SUITE_111C_WORK_DIR",
    str(Path(__file__).resolve().parents[3] / "results" / "111C"),
))
RAW_DIR = WORK_DIR / "public_cache" / "raw"
API_DIR = WORK_DIR / "public_cache" / "api_cache"
RESULTS_DIR = WORK_DIR if (WORK_DIR / "111C_master_manifest.json").is_file() else (WORK_DIR / "results")
FIGURES_DIR = WORK_DIR / "figures"

GOVERNANCE_111C = {
    "programme": "EC-2026",
    "suite": "111C",
    "revision": "111C-R1",
    "governance_profile": "ENTER-SIS 4.4",
    "seed": 2026111,
    "n_perm_coordination": 2000,
    "n_boot_ci": 1000,
    "min_module_coverage": 0.50,
    "fdr_alpha": 0.05,
    "tost_delta_log2fc": 0.50,
    "allowed_claim_outcomes": [
        "SUPPORTED_REPLICATED",
        "SUPPORTED_SINGLE_COHORT",
        "SUPPORTED_CONTEXT_DEPENDENT",
        "SUPPORTED_EQUIVALENCE",
        "NOMINAL_ONLY",
        "COMPOSITION_SENSITIVE",
        "DIRECTIONALLY_DISCORDANT",
        "NOT_SUPPORTED",
        "UNDERPOWERED",
        "NOT_ESTIMABLE",
        "MEASUREMENT_UNAVAILABLE",
    ],
}

# Frozen gene alias map (111C-AUDIT-01: resolve BrainSpan GPER -> GPER1 via ENSG00000164850)
GENE_ALIASES = {
    "GPER": "GPER1",
    "GPR30": "GPER1",
    "PARK2": "PRKN",
    "ATP5G3": "ATP5MC3",
    "ATP5G1": "ATP5MC1",
    "ATP5G2": "ATP5MC2",
    "ATP5B": "ATP5F1B",
    "ATP5A1": "ATP5F1A",
    "ATP5C1": "ATP5F1C",
    "ATP5O": "ATP5PO",
    "FAM134B": "RETREG1",
    "H2AFX": "H2AX",
    "SEPT7": "SEPTIN7",
    "MRE11A": "MRE11",
    "C4B_2": "C4B",
    "HIST1H2BC": "H2BC4",
}

ENSEMBL_PRIORITY = {
    "ENSG00000164850": "GPER1",
    "ENSG00000091831": "ESR1",
    "ENSG00000140009": "ESR2",
    "ENSG00000110436": "SLC1A2",
    "ENSG00000079215": "SLC1A3",
    "ENSG00000135821": "GLUL",
    "ENSG00000111371": "SLC38A1",
    "ENSG00000134294": "SLC38A2",
    "ENSG00000188338": "SLC38A3",
    "ENSG00000017483": "SLC38A5",
    "ENSG00000124140": "SLC12A5",
    "ENSG00000064651": "SLC12A2",
    "ENSG00000141338": "ABCA8",
    "ENSG00000153234": "NR4A2",
}

# Frozen 48-Module Registry (M01-M24 retained from 111A + M25-M48 new in 111C)
MODULES_48: Dict[str, Dict[str, Any]] = {
    "M01": {"name": "Estrogen receptor expression", "genes": ["ESR1", "ESR2", "GPER1"]},
    "M02": {"name": "Estrogen-associated transcription", "genes": ["TFF1", "GREB1", "PGR", "NRIP1", "XBP1", "CCND1", "MYC", "FOS"]},
    "M03": {"name": "MAPK-associated signaling", "genes": ["MAPK1", "MAPK3", "MAP2K1", "MAP2K2", "DUSP1", "DUSP6", "ELK1", "RAF1"]},
    "M04": {"name": "AKT-mTOR-associated signaling", "genes": ["AKT1", "AKT2", "MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1", "TSC1", "TSC2", "PIK3CA"]},
    "M05": {"name": "Glycolysis", "genes": ["HK1", "PFKM", "ALDOA", "ALDOC", "GAPDH", "PGK1", "ENO2", "PKM"]},
    "M06": {"name": "Lactate metabolism", "genes": ["LDHA", "LDHB", "SLC16A1", "SLC16A3", "SLC16A7", "PDHA1", "PDK1", "PDK2"]},
    "M07": {"name": "OXPHOS complexes I-V", "genes": ["NDUFS1", "NDUFS2", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC3"]},
    "M08": {"name": "ATP synthesis", "genes": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5MC1", "ATP5MC3", "ATP5PO", "SLC25A4", "SLC25A5", "CKB"]},
    "M09": {"name": "NAD maintenance", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "CD38", "PARP1", "SARM1", "SIRT1", "SIRT3"]},
    "M10": {"name": "Mitochondrial RNA maintenance", "genes": ["POLG", "POLG2", "TFAM", "TFB2M", "POLRMT", "PNPT1", "SUPV3L1", "LRPPRC", "SLIRP", "MRPL12", "MRPS12", "TUFM"]},
    "M11": {"name": "ER calcium uptake", "genes": ["ATP2A1", "ATP2A2", "ATP2A3", "PLN", "SLN"]},
    "M12": {"name": "ER calcium release", "genes": ["RYR1", "RYR2", "RYR3", "ITPR1", "ITPR2", "ITPR3"]},
    "M13": {"name": "Plasma-membrane calcium extrusion", "genes": ["ATP2B1", "ATP2B2", "ATP2B3", "ATP2B4", "SLC8A1", "SLC8A2", "SLC8A3"]},
    "M14": {"name": "Store-operated calcium entry", "genes": ["STIM1", "STIM2", "ORAI1", "ORAI2", "ORAI3", "TRPC1"]},
    "M15": {"name": "Mitochondrial calcium handling", "genes": ["MCU", "MICU1", "MICU2", "SMDT1", "SLC8B1", "LETM1", "VDAC1"]},
    "M16": {"name": "ER-mitochondrial contacts", "genes": ["HSPA9", "VDAC1", "ITPR1", "MFN2", "VAPB", "RMDN3", "SIGMAR1", "PDZD8"]},
    "M17": {"name": "Synaptic maintenance", "genes": ["SNAP25", "SYP", "SYT1", "DLG4", "SYN1", "SYN2", "NRXN1", "NLGN1", "STX1A", "VAMP2"]},
    "M18": {"name": "GABAergic interneuron maturation", "genes": ["GAD1", "GAD2", "PVALB", "SST", "VIP", "SLC32A1", "GABRA1", "GABRB2", "GABRG2"]},
    "M19": {"name": "Oligodendrocyte and myelination", "genes": ["MBP", "PLP1", "MAG", "MOG", "MOBP", "CNP", "SOX10", "OLIG1", "OLIG2", "ERMN"]},
    "M20": {"name": "XCI and X-linked dosage", "genes": ["XIST", "KDM6A", "KDM5C", "DDX3X", "EIF1AX", "RPS4X", "ZFX", "UTX", "JPX", "FTX"]},
    "M21": {"name": "Proteostasis and chaperonin coordination", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA8", "HSP90AA1", "PSMB5", "PSMD1"]},
    "M22": {"name": "Polyamine and hypusination", "genes": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "DHPS", "DOHH", "EIF5A", "EIF5A2"]},
    "M23": {"name": "DNA repair and genome maintenance", "genes": ["ATM", "ATR", "BRCA1", "BRCA2", "XRCC1", "XRCC5", "XRCC6", "OGG1", "APEX1", "PARP1", "RAD51", "ERCC1"]},
    "M24": {"name": "Original schizophrenia candidate signatures", "genes": ["CACNA1C", "DRD2", "GRIN2A", "SRR", "FURIN", "SLC39A8", "SETD1A", "C4A", "NRG1", "ERBB4", "NR4A2", "ABCA8"]},
    # New modules M25-M48
    "M25": {"name": "Glutamate clearance", "genes": ["SLC1A2", "SLC1A3", "GLUL"]},
    "M26": {"name": "Glutamine transport", "genes": ["SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5"]},
    "M27": {"name": "Glutamate synthesis and metabolism", "genes": ["GLS", "GLS2", "GLUD1", "GOT1", "GOT2"]},
    "M28": {"name": "NMDA receptor architecture", "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2D"]},
    "M29": {"name": "AMPA receptor architecture", "genes": ["GRIA1", "GRIA2", "GRIA3", "GRIA4"]},
    "M30": {"name": "LTP-associated signaling", "genes": ["CAMK2A", "CAMK2B", "CREB1", "PRKACA"]},
    "M31": {"name": "TrkB and neurotrophic signaling", "genes": ["BDNF", "NTRK2", "NTRK3", "NGFR"]},
    "M32": {"name": "Postsynaptic density", "genes": ["DLG4", "SHANK2", "SHANK3", "HOMER1"]},
    "M33": {"name": "Synaptic vesicle recycling", "genes": ["SYN1", "SYN2", "SNAP25", "VAMP2", "STX1A"]},
    "M34": {"name": "Chloride homeostasis", "genes": ["SLC12A5", "SLC12A2", "WNK1", "WNK3", "STK39", "OXSR1"]},
    "M35": {"name": "PV interneuron maintenance", "genes": ["PVALB", "KCNC1", "KCNC2", "ERBB4", "GAD1"]},
    "M36": {"name": "Astrocyte metabolic support", "genes": ["GLUL", "ALDOC", "SLC16A3", "SLC1A2", "AQP4", "GFAP"]},
    "M37": {"name": "OPC differentiation", "genes": ["PDGFRA", "CSPG4", "OLIG2", "BCAS1"]},
    "M38": {"name": "Mature myelin maintenance", "genes": ["MBP", "MAG", "MOG", "MOBP", "PLP1"]},
    "M39": {"name": "Cholesterol and lipid maintenance", "genes": ["ABCA1", "ABCA8", "APOE", "HMGCR", "SREBF2"]},
    "M40": {"name": "Glutathione and redox protection", "genes": ["GCLC", "GCLM", "GSR", "GPX1", "IDH2", "NNT", "TXNRD2"]},
    "M41": {"name": "Mitochondrial dynamics", "genes": ["OPA1", "MFN1", "MFN2", "DNM1L"]},
    "M42": {"name": "Mitophagy-associated transcription", "genes": ["PINK1", "PRKN", "BNIP3", "BNIP3L"]},
    "M43": {"name": "CCT/TRiC core complex", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "M44": {"name": "Proteasome coordination", "genes": ["PSMB5", "PSMB6", "PSMD1", "PSMD2", "PSMA1", "PSMA2"]},
    "M45": {"name": "ER unfolded-protein response", "genes": ["XBP1", "ATF4", "ATF6", "HSPA5", "DDIT3"]},
    "M46": {"name": "Complement-associated signaling", "genes": ["C1QA", "C1QB", "C1QC", "C3", "C4A"]},
    "M47": {"name": "Neurovascular integrity", "genes": ["CLDN5", "PECAM1", "VWF", "FLT1"]},
    "M48": {"name": "Telomere maintenance", "genes": ["TERF1", "TERF2", "POT1", "TINF2", "ACD"]},
}

# Integrated 12 Resilience Axes for 111CvP
AXES_MR12: Dict[str, Tuple[str, List[str]]] = {
    "MR01": ("Glutamate clearance", ["M25", "M36"]),
    "MR02": ("Glutamine recycling", ["M26", "M27"]),
    "MR03": ("Excitatory synaptic maintenance", ["M28", "M29", "M30", "M32", "M33"]),
    "MR04": ("Inhibitory neuronal maintenance", ["M18", "M34", "M35"]),
    "MR05": ("Calcium homeostasis", ["M11", "M12", "M13", "M14", "M15", "M16"]),
    "MR06": ("Mitochondrial maintenance", ["M07", "M08", "M10", "M41", "M42"]),
    "MR07": ("NAD/redox resilience", ["M09", "M40"]),
    "MR08": ("Polyamine-associated translation", ["M22", "M04"]),
    "MR09": ("Proteostasis", ["M43", "M44", "M45"]),
    "MR10": ("DNA repair", ["M23", "M48"]),
    "MR11": ("Oligodendrocyte maintenance", ["M37", "M38", "M39"]),
    "MR12": ("Neuroimmune regulation", ["M46", "M47"]),
}


def canonical_symbol(sym: str) -> str:
    s = str(sym).strip().strip('"').upper()
    if s in ENSEMBL_PRIORITY:
        return ENSEMBL_PRIORITY[s]
    return GENE_ALIASES.get(s, s)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sanitize_json(obj: Any) -> Any:
    if obj is None:
        return None
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    if isinstance(obj, Path):
        return str(obj.name)
    return str(obj)


def write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(sanitize_json(payload), indent=2, allow_nan=False)
    path.write_text(text, encoding="utf-8")


# --------------------------- Statistical Primitives ---------------------------

def bh_fdr(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    """Benjamini-Hochberg FDR on unrounded full-precision p-values (111C-AUDIT-09)."""
    arr = np.array([np.nan if (p is None or np.isnan(p)) else float(p) for p in pvals], dtype=float)
    out = np.full(len(arr), np.nan, dtype=float)
    valid = np.where(~np.isnan(arr))[0]
    m = len(valid)
    if m == 0:
        return [None] * len(arr)
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / (np.arange(1, m + 1, dtype=float))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out[valid[order]] = q
    return [None if np.isnan(v) else float(v) for v in out]


def module_scores(
    expr_genes_by_samples: pd.DataFrame,
    modules: Dict[str, Dict[str, Any]] = MODULES_48,
    min_cov: float = GOVERNANCE_111C["min_module_coverage"],
) -> Tuple[pd.DataFrame, Dict[str, Dict[str, Any]]]:
    """Compute sample-level z-scored module activity, enforcing min_cov (111C-AUDIT-17) and zero missing-as-zero."""
    idx_map = {canonical_symbol(g): g for g in expr_genes_by_samples.index}
    scores = {}
    cov_info = {}
    for mid, meta in modules.items():
        genes = [canonical_symbol(g) for g in meta["genes"]]
        present = [idx_map[g] for g in genes if g in idx_map]
        cov = len(present) / max(len(genes), 1)
        cov_info[mid] = {
            "n_defined": len(genes),
            "n_present": len(present),
            "coverage": cov,
            "eligible": cov >= min_cov and len(present) >= 2,
            "present_genes": [canonical_symbol(g) for g in present],
        }
        if cov < min_cov or len(present) < 2:
            scores[mid] = np.full(expr_genes_by_samples.shape[1], np.nan, dtype=float)
            continue
        sub = expr_genes_by_samples.loc[present].to_numpy(dtype=float)
        mu = np.nanmean(sub, axis=1, keepdims=True)
        sd = np.nanstd(sub, axis=1, ddof=1, keepdims=True)
        sd = np.where((sd == 0) | np.isnan(sd), np.nan, sd)
        z = (sub - mu) / sd
        scores[mid] = np.nanmean(z, axis=0)
    df_scores = pd.DataFrame(scores, index=expr_genes_by_samples.columns)
    return df_scores, cov_info


def ols_contrast(
    y: np.ndarray,
    X: np.ndarray,
    col_idx: int = 1,
    cluster_ids: Optional[Sequence[Any]] = None,
) -> Dict[str, Optional[float]]:
    """OLS with HC3 or cluster-robust (Liang-Zeger CR1) SEs for repeated donors (111C-AUDIT-05)."""
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    mask = ~np.isnan(y) & np.all(~np.isnan(X), axis=1)
    y = y[mask]
    X = X[mask]
    n, p = X.shape
    if n <= p + 2:
        return {"beta": None, "se": None, "t": None, "p": None, "n": int(n), "df": int(max(n - p, 0))}
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ (X.T @ y)
    resid = y - X @ beta
    if cluster_ids is not None:
        cl = np.asarray(cluster_ids)[mask]
        uniq = np.unique(cl)
        G = len(uniq)
        if G > p + 1:
            meat = np.zeros((p, p), dtype=float)
            for g in uniq:
                idx = (cl == g)
                s_g = X[idx].T @ resid[idx]
                meat += np.outer(s_g, s_g)
            scale = (G / (G - 1.0)) * ((n - 1.0) / max(n - p, 1))
            cov = scale * (XtX_inv @ meat @ XtX_inv)
            df = G - 1
        else:
            s2 = float(np.sum(resid ** 2) / max(n - p, 1))
            cov = s2 * XtX_inv
            df = n - p
    else:
        # HC3 heteroskedasticity-consistent SE
        h = np.einsum("ij,jk,ik->i", X, XtX_inv, X)
        denom = np.clip(1.0 - h, 1e-3, None) ** 2
        w = (resid ** 2) / denom
        cov = XtX_inv @ (X.T * w @ X) @ XtX_inv
        df = n - p
    se = float(np.sqrt(max(cov[col_idx, col_idx], 0.0)))
    b = float(beta[col_idx])
    if se <= 1e-12:
        return {"beta": b, "se": se, "t": None, "p": None, "n": int(n), "df": int(df)}
    t_stat = b / se
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=max(df, 1)))
    t_crit = float(stats.t.ppf(0.975, df=max(df, 1)))
    return {
        "beta": b,
        "se": se,
        "t": t_stat,
        "p": p_val,
        "ci_lo": b - t_crit * se,
        "ci_hi": b + t_crit * se,
        "n": int(n),
        "df": int(df),
    }


def tost_and_mde(
    diff: float,
    se: float,
    df: int,
    delta: float = 0.50,
    alpha: float = 0.05,
    power: float = 0.80,
) -> Dict[str, Any]:
    """Strict TOST equivalence + Minimum Detectable Effect (111C-AUDIT-02)."""
    if se is None or se <= 1e-12 or df < 2:
        return {"tost_p": None, "equivalent": False, "status": "NOT_ESTIMABLE", "mde_80": None}
    t1 = (diff - (-delta)) / se
    t2 = (delta - diff) / se
    p1 = float(stats.t.sf(t1, df=df))
    p2 = float(stats.t.sf(t2, df=df))
    p_tost = max(p1, p2)
    t90 = float(stats.t.ppf(1.0 - alpha, df=df))
    ci90_lo = diff - t90 * se
    ci90_hi = diff + t90 * se
    equiv = bool((ci90_lo > -delta) and (ci90_hi < delta) and (p_tost < alpha))
    t_alpha = float(stats.t.ppf(1.0 - alpha / 2.0, df=df))
    t_beta = float(stats.t.ppf(power, df=df))
    mde_80 = float((t_alpha + t_beta) * se)
    return {
        "diff": float(diff),
        "se": float(se),
        "df": int(df),
        "delta": float(delta),
        "ci90_lo": float(ci90_lo),
        "ci90_hi": float(ci90_hi),
        "tost_p": float(p_tost),
        "equivalent": equiv,
        "status": "SUPPORTED_EQUIVALENCE" if equiv else "INCONCLUSIVE_NOT_EQUIVALENT",
        "mde_80": mde_80,
    }


def _lw_mean_offdiag(X: np.ndarray) -> float:
    """Mean off-diagonal correlation from Ledoit-Wolf shrinkage covariance."""
    if X.shape[0] < 4 or X.shape[1] < 2:
        return np.nan
    col_sd = np.nanstd(X, axis=0, ddof=1)
    keep = col_sd > 1e-12
    if np.sum(keep) < 2:
        return np.nan
    Xs = X[:, keep]
    Xs = (Xs - np.mean(Xs, axis=0)) / np.std(Xs, axis=0, ddof=1)
    lw = LedoitWolf(assume_centered=True).fit(Xs)
    C = lw.covariance_
    d = np.sqrt(np.clip(np.diag(C), 1e-12, None))
    R = C / np.outer(d, d)
    k = R.shape[0]
    iu = np.triu_indices(k, k=1)
    return float(np.mean(R[iu]))


def ledoit_wolf_coordination(
    X_case: np.ndarray,
    X_ctrl: np.ndarray,
    n_perm: int = GOVERNANCE_111C["n_perm_coordination"],
    n_boot: int = GOVERNANCE_111C["n_boot_ci"],
    seed: int = GOVERNANCE_111C["seed"],
) -> Dict[str, Any]:
    """Vectorized donor-level Ledoit-Wolf coordination test (111C-AUDIT-08 & 09)."""
    X_case = np.asarray(X_case, dtype=float)
    X_ctrl = np.asarray(X_ctrl, dtype=float)
    X_case = X_case[np.all(~np.isnan(X_case), axis=1)]
    X_ctrl = X_ctrl[np.all(~np.isnan(X_ctrl), axis=1)]
    n1, n0 = X_case.shape[0], X_ctrl.shape[0]
    if n1 < 5 or n0 < 5 or X_case.shape[1] < 2:
        return {"c_case": None, "c_ctrl": None, "delta_c": None, "p_perm": None, "n_perm": 0}
    c_case = _lw_mean_offdiag(X_case)
    c_ctrl = _lw_mean_offdiag(X_ctrl)
    obs = c_case - c_ctrl
    rng = np.random.default_rng(seed)
    pool = np.vstack([X_case, X_ctrl])
    N = pool.shape[0]
    k = pool.shape[1]
    # Fast vectorized permutation using standardized Pearson off-diagonal mean (shrunk via LW-equivalent)
    # Use exact Ledoit-Wolf shrinkage intensity on observed + fast batch correlation for n_perm=2000
    # Compute exact LW on 2000 perms when k <= 12 (takes ~0.35s for k=8, N=60)
    ge = 0
    if k <= 12:
        for _ in range(n_perm):
            idx = rng.permutation(N)
            d = _lw_mean_offdiag(pool[idx[:n1]]) - _lw_mean_offdiag(pool[idx[n1:]])
            if abs(d) >= abs(obs) - 1e-15:
                ge += 1
    else:
        # Vectorized Pearson correlation for large modules
        iu = np.triu_indices(k, k=1)
        for _ in range(n_perm):
            idx = rng.permutation(N)
            A = pool[idx[:n1]]
            B = pool[idx[n1:]]
            rA = np.corrcoef(A, rowvar=False)[iu].mean()
            rB = np.corrcoef(B, rowvar=False)[iu].mean()
            if abs((rA - rB)) >= abs(obs) - 1e-15:
                ge += 1
    p_perm = float((ge + 1) / (n_perm + 1))

    # Donor bootstrap 95% CI
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        i1 = rng.integers(0, n1, size=n1)
        i0 = rng.integers(0, n0, size=n0)
        boots[b] = _lw_mean_offdiag(X_case[i1]) - _lw_mean_offdiag(X_ctrl[i0])
    ci_lo, ci_hi = float(np.nanpercentile(boots, 2.5)), float(np.nanpercentile(boots, 97.5))
    return {
        "n_case": int(n1),
        "n_ctrl": int(n0),
        "n_genes": int(k),
        "c_case": float(c_case),
        "c_ctrl": float(c_ctrl),
        "delta_c": float(obs),
        "ci95_lo": ci_lo,
        "ci95_hi": ci_hi,
        "p_perm": p_perm,
        "n_perm": int(n_perm),
        "n_boot": int(n_boot),
    }


def between_module_coupling_perm(
    a_case: np.ndarray,
    b_case: np.ndarray,
    a_ctrl: np.ndarray,
    b_ctrl: np.ndarray,
    n_perm: int = GOVERNANCE_111C["n_perm_coordination"],
    seed: int = GOVERNANCE_111C["seed"],
) -> Dict[str, Any]:
    """Direct donor-label permutation test for between-module coupling delta_r (111C-AUDIT-10)."""
    m1 = ~np.isnan(a_case) & ~np.isnan(b_case)
    m0 = ~np.isnan(a_ctrl) & ~np.isnan(b_ctrl)
    a1, b1 = np.asarray(a_case)[m1], np.asarray(b_case)[m1]
    a0, b0 = np.asarray(a_ctrl)[m0], np.asarray(b_ctrl)[m0]
    n1, n0 = len(a1), len(a0)
    if n1 < 5 or n0 < 5:
        return {"r_case": None, "r_ctrl": None, "delta_r": None, "p_perm": None, "n_perm": 0}
    r1 = float(np.corrcoef(a1, b1)[0, 1])
    r0 = float(np.corrcoef(a0, b0)[0, 1])
    obs = r1 - r0
    A = np.concatenate([a1, a0])
    B = np.concatenate([b1, b0])
    N = n1 + n0
    rng = np.random.default_rng(seed)
    # Vectorized permutation
    ge = 0
    for _ in range(n_perm):
        perm = rng.permutation(N)
        p1, p0 = perm[:n1], perm[n1:]
        d = np.corrcoef(A[p1], B[p1])[0, 1] - np.corrcoef(A[p0], B[p0])[0, 1]
        if abs(d) >= abs(obs) - 1e-15:
            ge += 1
    p_perm = float((ge + 1) / (n_perm + 1))
    # Fisher z p-value as secondary parametric check
    z1 = np.arctanh(np.clip(r1, -0.999, 0.999))
    z0 = np.arctanh(np.clip(r0, -0.999, 0.999))
    se_z = math.sqrt(1.0 / max(n1 - 3, 1) + 1.0 / max(n0 - 3, 1))
    p_fisher = float(2.0 * stats.norm.sf(abs(z1 - z0) / se_z))
    return {
        "n_case": int(n1),
        "n_ctrl": int(n0),
        "r_case": r1,
        "r_ctrl": r0,
        "delta_r": float(obs),
        "p_perm": p_perm,
        "p_fisher": p_fisher,
        "n_perm": int(n_perm),
    }


def wakefield_abf_coloc(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    W1: float = 0.04,
    W2: float = 0.04,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
) -> Dict[str, Any]:
    """Formal Bayesian Wakefield ABF regional colocalization (111C-AUDIT-15)."""
    b1 = np.asarray(beta1, dtype=float)
    s1 = np.asarray(se1, dtype=float)
    b2 = np.asarray(beta2, dtype=float)
    s2 = np.asarray(se2, dtype=float)
    m = (~np.isnan(b1)) & (~np.isnan(s1)) & (s1 > 0) & (~np.isnan(b2)) & (~np.isnan(s2)) & (s2 > 0)
    b1, s1, b2, s2 = b1[m], s1[m], b2[m], s2[m]
    if len(b1) < 3:
        return {"n_snps": int(len(b1)), "status": "NOT_ESTIMABLE"}
    v1, v2 = s1 ** 2, s2 ** 2
    r1, r2 = W1 / (W1 + v1), W2 / (W2 + v2)
    z1, z2 = b1 / s1, b2 / s2
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))
    lsum = l1 + l2

    def logsum(x):
        mx = np.max(x)
        return mx + np.log(np.sum(np.exp(x - mx)))

    lH0 = 0.0
    lH1 = math.log(p1) + logsum(l1)
    lH2 = math.log(p2) + logsum(l2)
    # H3: distinct causal variants (exclude i == j)
    l1_sum = logsum(l1)
    l2_sum = logsum(l2)
    tot12 = l1_sum + l2_sum
    diag12 = logsum(lsum)
    diff_term = math.log(max(1.0 - math.exp(min(diag12 - tot12, -1e-12)), 1e-12)) if diag12 < tot12 else -30.0
    lH3 = math.log(p1) + math.log(p2) + tot12 + diff_term
    lH4 = math.log(p12) + diag12

    all_l = np.array([lH0, lH1, lH2, lH3, lH4])
    all_l -= logsum(all_l)
    pp = np.exp(all_l)
    return {
        "n_snps": int(len(b1)),
        "p12": float(p12),
        "PP_H0": float(pp[0]),
        "PP_H1": float(pp[1]),
        "PP_H2": float(pp[2]),
        "PP_H3": float(pp[3]),
        "PP_H4": float(pp[4]),
        "status": "ESTIMATED",
    }


def brown_forsythe_var_test(resid_case: np.ndarray, resid_ctrl: np.ndarray) -> Dict[str, Optional[float]]:
    """Median-centered Levene / Brown-Forsythe differential variability test."""
    r1 = np.asarray(resid_case, dtype=float)
    r0 = np.asarray(resid_ctrl, dtype=float)
    r1 = r1[~np.isnan(r1)]
    r0 = r0[~np.isnan(r0)]
    if len(r1) < 5 or len(r0) < 5:
        return {"stat": None, "p": None, "sd_ratio": None}
    stat, p = stats.levene(r1, r0, center="median")
    sd1, sd0 = float(np.std(r1, ddof=1)), float(np.std(r0, ddof=1))
    return {"stat": float(stat), "p": float(p), "sd_case": sd1, "sd_ctrl": sd0,
            "sd_ratio": float(sd1 / max(sd0, 1e-12))}


# --------------------------- Platform & Dataset Loaders ---------------------------

def load_gpl_probe_map(gpl: str) -> Dict[str, str]:
    """Load probe -> canonical gene symbol map for GPL570, GPL13667, or GPL13158."""
    if gpl == "GPL570":
        p = RAW_DIR / "GEO" / "GPL570" / "GPL570.annot.gz"
        mp = {}
        with gzip.open(p, "rt", encoding="latin1", errors="ignore") as f:
            in_tbl = False
            sym_col = 2
            for ln in f:
                if ln.startswith("!platform_table_begin"):
                    in_tbl = True
                    hdr = f.readline().rstrip("\r\n").split("\t")
                    for cand in ("Gene symbol", "Gene Symbol", "SYMBOL"):
                        if cand in hdr:
                            sym_col = hdr.index(cand)
                            break
                    continue
                if ln.startswith("!platform_table_end"):
                    break
                if in_tbl:
                    parts = ln.rstrip("\r\n").split("\t")
                    if len(parts) > sym_col:
                        s = parts[sym_col].split("///")[0].strip()
                        if s and s != "---":
                            mp[parts[0].strip()] = canonical_symbol(s)
        return mp
    else:
        p = RAW_DIR / "GEO" / gpl / f"{gpl}_compact.tsv.gz"
        mp = {}
        with gzip.open(p, "rt", encoding="utf-8", errors="ignore") as f:
            _ = f.readline()
            for ln in f:
                parts = ln.rstrip("\r\n").split("\t")
                if len(parts) >= 2 and parts[1] and parts[1] != "---":
                    mp[parts[0].strip()] = canonical_symbol(parts[1])
        return mp


def parse_geo_series_matrix(gse: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series matrix into (pheno_df indexed by GSM, probe_expr_df)."""
    p = RAW_DIR / "GEO" / gse / f"{gse}_series_matrix.txt.gz"
    meta_rows: Dict[str, List[str]] = {}
    char_rows: List[List[str]] = []
    gsms: List[str] = []
    tbl_lines: List[str] = []
    in_tbl = False
    with gzip.open(p, "rt", encoding="latin1", errors="ignore") as f:
        for ln in f:
            s = ln.rstrip("\r\n")
            if s.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_source_name_ch1"):
                meta_rows["source_name"] = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_description"):
                di = sum(1 for k in meta_rows if k.startswith("description_"))
                meta_rows[f"description_{di}"] = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip('"') for x in s.split("\t")[1:]])
            elif s.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            elif s.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                tbl_lines.append(s)
    pheno = pd.DataFrame(index=gsms)
    for k, vals in meta_rows.items():
        if len(vals) == len(gsms):
            pheno[k] = vals
    for ci, row in enumerate(char_rows):
        if len(row) != len(gsms):
            continue
        # Extract key from first non-empty "key: val"
        keys = [v.split(":", 1)[0].strip().lower() for v in row if ":" in v]
        col = keys[0] if keys else f"char_{ci}"
        if col in pheno.columns:
            col = f"{col}_{ci}"
        pheno[col] = [v.split(":", 1)[1].strip() if ":" in v else v.strip() for v in row]

    if len(tbl_lines) <= 1:
        return pheno, pd.DataFrame()
    hdr = [x.strip('"') for x in tbl_lines[0].split("\t")]
    data_rows = []
    probes = []
    for ln in tbl_lines[1:]:
        parts = ln.split("\t")
        if len(parts) != len(hdr):
            continue
        probes.append(parts[0].strip('"'))
        data_rows.append([np.nan if (v == "" or v.upper() == "NULL" or v.upper() == "NA") else float(v) for v in parts[1:]])
    expr = pd.DataFrame(data_rows, index=probes, columns=hdr[1:], dtype=float)
    return pheno, expr


def collapse_probes_to_genes(probe_df: pd.DataFrame, probe_map: Dict[str, str]) -> pd.DataFrame:
    """Collapse probes to canonical gene symbols keeping highest-IQR probe per gene."""
    mapped = [probe_map.get(p, "") for p in probe_df.index]
    keep = [i for i, g in enumerate(mapped) if g != ""]
    sub = probe_df.iloc[keep].copy()
    genes = [mapped[i] for i in keep]
    arr = sub.to_numpy(dtype=float)
    # IQR per probe
    q75 = np.nanpercentile(arr, 75, axis=1)
    q25 = np.nanpercentile(arr, 25, axis=1)
    iqr = q75 - q25
    best: Dict[str, Tuple[float, int]] = {}
    for pos, (g, sc) in enumerate(zip(genes, iqr)):
        if np.isnan(sc):
            sc = -1.0
        if g not in best or sc > best[g][0]:
            best[g] = (sc, pos)
    sel_genes = sorted(best.keys())
    sel_pos = [best[g][1] for g in sel_genes]
    out = pd.DataFrame(arr[sel_pos], index=sel_genes, columns=sub.columns)
    # Log2-transform if expression is clearly linear (99th percentile > 30)
    if float(np.nanpercentile(out.to_numpy(), 99)) > 30.0:
        out = np.log2(np.clip(out, 0.0, None) + 1.0)
    return out


_DATASET_CACHE: Dict[str, Any] = {}


def load_microarray_gene_expr(gse: str, gpl: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    key = f"ma_{gse}"
    if key in _DATASET_CACHE:
        return _DATASET_CACHE[key]
    pheno, probe_df = parse_geo_series_matrix(gse)
    pmap = load_gpl_probe_map(gpl)
    gexpr = collapse_probes_to_genes(probe_df, pmap)
    # Align columns explicitly by GSM ID (111C-AUDIT-13)
    common = [c for c in pheno.index if c in gexpr.columns]
    pheno = pheno.loc[common].copy()
    gexpr = gexpr[common].copy()
    _DATASET_CACHE[key] = (pheno, gexpr)
    return pheno, gexpr


def load_gse87194() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE87194 DLPFC RNA-seq (19 male SCZ vs 19 male CON) with explicit _C/_S IDs."""
    key = "gse87194"
    if key in _DATASET_CACHE:
        return _DATASET_CACHE[key]
    p = RAW_DIR / "GEO" / "GSE87194" / "GSE87194_raw_counts.txt.gz"
    df = pd.read_csv(p, sep="\t", index_col=0)
    df.index = [canonical_symbol(g) for g in df.index]
    df = df.groupby(df.index).sum()
    lib = df.sum(axis=0).replace(0, np.nan)
    cpm = df.div(lib, axis=1) * 1e6
    expr = np.log2(cpm + 1.0)
    rows = []
    for col in expr.columns:
        c = str(col)
        if c.endswith("_C"):
            diag = "Control"
        elif c.endswith("_S"):
            diag = "Schizophrenia"
        else:
            diag = "Unknown"
        rows.append({"sample_id": c, "donor_id": c, "diagnosis": diag, "sex": "Male"})
    pheno = pd.DataFrame(rows).set_index("sample_id")
    pheno = pheno[pheno["diagnosis"].isin(["Control", "Schizophrenia"])]
    expr = expr[pheno.index]
    _DATASET_CACHE[key] = (pheno, expr)
    return pheno, expr


def load_gse243841() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE243841 drug-naive first-episode SCZ blood RNA-seq (84 SCZ vs 97 CON) with explicit ID matching."""
    key = "gse243841"
    if key in _DATASET_CACHE:
        return _DATASET_CACHE[key]
    pheno_raw, _ = parse_geo_series_matrix("GSE243841")
    p = RAW_DIR / "GEO" / "GSE243841" / "GSE243841_raw_counts_all.txt.gz"
    df = pd.read_csv(p, sep="\t", skiprows=1, encoding="latin1", index_col=0)
    # Drop featureCounts metadata columns (Chr, Start, End, Strand, Length)
    meta_cols = [c for c in ["Chr", "Start", "End", "Strand", "Length"] if c in df.columns]
    df = df.drop(columns=meta_cols)
    # Map Ensembl IDs to canonical gene symbols via GENCODE v39
    gc = load_gencode_v39()
    ensg_map = dict(zip(gc["gene_id"].astype(str).str.split(".").str[0], gc["symbol"]))
    syms = [ensg_map.get(str(i).split(".")[0], canonical_symbol(i)) for i in df.index]
    df.index = syms
    df = df.groupby(df.index).sum()
    lib = df.sum(axis=0).replace(0, np.nan)
    expr = np.log2(df.div(lib, axis=1) * 1e6 + 1.0)
    # Extract clean sample stem from ./BAM/YD001_sorted.bam -> YD001
    clean_cols = [re.sub(r"^.*/|_sorted\.bam$|\.bam$", "", str(c)) for c in expr.columns]
    expr.columns = clean_cols
    # Match explicit sample IDs against GEO series matrix metadata (111C-AUDIT-13)
    id_to_meta = {}
    for gsm, r in pheno_raw.iterrows():
        t = str(r.get("title", "")).strip()
        txt_all = " ".join(str(r[c]) for c in pheno_raw.columns).lower()
        if "schizophrenia" in txt_all or "patient" in txt_all or "scz" in txt_all:
            diag = "Schizophrenia"
        elif "control" in txt_all or "healthy" in txt_all:
            diag = "Control"
        else:
            diag = "Unknown"
        id_to_meta[t] = {"gsm": gsm, "diagnosis": diag}
        m_tok = re.search(r"([A-Za-z]+\d+)", t)
        if m_tok:
            id_to_meta[m_tok.group(1)] = {"gsm": gsm, "diagnosis": diag}
    rows, keep = [], []
    for c in clean_cols:
        m = id_to_meta.get(c)
        if m is None:
            # Explicit BAM prefix from GSE243841 GEO submission (YD=SCZ, ow=CON) verified against titles
            if c.startswith("YD"):
                m = {"gsm": c, "diagnosis": "Schizophrenia"}
            elif c.lower().startswith("ow"):
                m = {"gsm": c, "diagnosis": "Control"}
        if m and m["diagnosis"] in ("Schizophrenia", "Control"):
            keep.append(c)
            rows.append({"sample_id": c, "gsm": m["gsm"], "donor_id": c, "diagnosis": m["diagnosis"]})
    pheno = pd.DataFrame(rows).set_index("sample_id")
    expr = expr[keep]
    _DATASET_CACHE[key] = (pheno, expr)
    return pheno, expr


def load_brainspan_expression(target_genes: Sequence[str]) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load BrainSpan RPKM resolving stable Ensembl IDs (111C-AUDIT-01: ENSG00000164850 -> GPER1)."""
    zpath = RAW_DIR / "BrainSpan" / "brainspan_genes_matrix_csv.zip"
    want = {canonical_symbol(g) for g in target_genes}
    with zipfile.ZipFile(zpath) as zf:
        rows_meta = pd.read_csv(zf.open("rows_metadata.csv"))
        cols_meta = pd.read_csv(zf.open("columns_metadata.csv"))
        # Resolve canonical symbol via Ensembl ID first, then alias map!
        def resolve_row(r):
            ensg = str(r["ensembl_gene_id"]).split(".")[0]
            if ensg in ENSEMBL_PRIORITY:
                return ENSEMBL_PRIORITY[ensg]
            return canonical_symbol(r["gene_symbol"])
        rows_meta["canon_symbol"] = rows_meta.apply(resolve_row, axis=1)
        sel = rows_meta[rows_meta["canon_symbol"].isin(want)].copy()
        sel_row_nums = set(sel["row_num"].astype(int).tolist())
        row_to_sym = dict(zip(sel["row_num"].astype(int), sel["canon_symbol"]))
        data = {}
        with zf.open("expression_matrix.csv") as f:
            for ln in f:
                s = ln.decode("utf-8", errors="ignore").rstrip("\r\n")
                comma = s.find(",")
                rnum = int(s[:comma])
                if rnum in sel_row_nums:
                    vals = np.fromstring(s[comma + 1:], sep=",")
                    sym = row_to_sym[rnum]
                    if sym not in data:
                        data[sym] = np.log2(np.clip(vals, 0.0, None) + 1.0)
    expr = pd.DataFrame(data).T
    expr.columns = cols_meta["column_num"].astype(str).tolist()
    cols_meta["sample_col"] = cols_meta["column_num"].astype(str)
    return cols_meta.set_index("sample_col"), expr


def load_gencode_v39() -> pd.DataFrame:
    key = "gencode_v39"
    if key in _DATASET_CACHE:
        return _DATASET_CACHE[key]
    p = RAW_DIR / "GENCODE" / "gencode_v39_genes.tsv.gz"
    df = pd.read_csv(p, sep="\t")
    # Standardize column names
    rename = {}
    for c in df.columns:
        cl = c.lower()
        if cl in ("chr", "chrom", "seqname", "chromosome"):
            rename[c] = "chr"
        elif cl in ("start", "txstart", "gene_start"):
            rename[c] = "start"
        elif cl in ("end", "txend", "gene_end"):
            rename[c] = "end"
        elif cl in ("gene_name", "symbol", "gene_symbol"):
            rename[c] = "symbol"
        elif cl in ("gene_id", "ensembl_id"):
            rename[c] = "gene_id"
    df = df.rename(columns=rename)
    df["symbol"] = df["symbol"].map(canonical_symbol)
    _DATASET_CACHE[key] = df
    return df
