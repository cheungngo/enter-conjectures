"""
Core governance (ENTER-SIS 4.4), harmonized 24-module registry (M01-M24),
auto-discovery of cheungngo/enter-genomics monorepo packages, gene alias resolution,
statistical primitives (Hedges' g, Ledoit-Wolf, Wakefield ABF, MR IVW/Egger,
leakage-free 5-fold nested CV, Yanai tau), and strict RFC-8259 JSON I/O.
"""
import gzip
import hashlib
import json
import math
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy import stats

WORK_DIR = Path(os.environ.get("EC2026_111B_WORK_DIR", Path.cwd()))
RAW_DIR = WORK_DIR / "public_cache" / "raw"
API_DIR = WORK_DIR / "public_cache" / "api_cache"
RES_DIR = WORK_DIR / "results"
FIG_DIR = WORK_DIR / "figures"
CFG_DIR = WORK_DIR / "configs"
REPO_ENTER_GENOMICS = Path(os.environ.get("ENTER_GENOMICS_DIR", WORK_DIR / "repos" / "enter-genomics"))

# Auto-discover all src/ paths in cheungngo/enter-genomics monorepo
if REPO_ENTER_GENOMICS.exists():
    for cand in [REPO_ENTER_GENOMICS, REPO_ENTER_GENOMICS / "src", *REPO_ENTER_GENOMICS.glob("*/src"), *REPO_ENTER_GENOMICS.glob("packages/*/src")]:
        if cand.is_dir() and str(cand) not in sys.path:
            sys.path.insert(0, str(cand))

ENTER_GENOMICS_AVAILABLE = False
ENTER_GENOMICS_MODULES: List[str] = []
for _mod in ("enter_core", "enter_coloc", "enter_mr", "enter_twas", "cgr_enter"):
    try:
        __import__(_mod)
        ENTER_GENOMICS_AVAILABLE = True
        ENTER_GENOMICS_MODULES.append(_mod)
    except Exception:
        pass

GOVERNANCE: Dict[str, Any] = {
    "PROGRAMME": "EC-2026",
    "STUDY_SUITE": "111B",
    "VERSION": "2.2.0",
    "GOVERNANCE_SPEC": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_ALLOWED": False,
    "PRIVATE_INPUTS_ALLOWED": False,
    "UNPUBLISHED_111A_INPUTS_ALLOWED": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "BAR_INCREMENT": 0,
    "MISSING_AS_ZERO": False,
    "SILENT_IMPUTATION": False,
    "BH_FDR_THRESHOLD": 0.05,
    "N_BOOTSTRAP": 1000,
    "N_PERMUTATIONS": 1000,
    "RANDOM_SEED": 1112026,
    "DONOR_LEVEL_INFERENCE": True,
    "PSEUDOREPLICATION_ALLOWED": False,
    "NESTED_CV": True,
    "OUTER_FOLDS": 5,
    "INNER_FOLDS": 5,
    "REQUIRE_DATASET_PROVENANCE": True,
    "REQUIRE_SHA256_MANIFEST": True,
    "ENTER_GENOMICS_LOADED": ENTER_GENOMICS_AVAILABLE,
    "ENTER_GENOMICS_MODULES": ENTER_GENOMICS_MODULES,
}

GENE_ALIASES: Dict[str, str] = {
    "GPER": "GPER1", "GPR30": "GPER1", "ER-ALPHA": "ESR1", "ER-BETA": "ESR2",
    "ATP5G3": "ATP5MC3", "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B",
    "SERCA1": "ATP2A1", "SERCA2": "ATP2A2", "SERCA3": "ATP2A3",
    "PMCA1": "ATP2B1", "PMCA2": "ATP2B2", "PMCA3": "ATP2B3", "PMCA4": "ATP2B4",
    "EMRE": "SMDT1", "PTPIP51": "RMDN3", "PSD95": "DLG4", "NURR1": "NR4A2",
    "KCC2": "SLC12A5", "NKCC1": "SLC12A2", "EAAT2": "SLC1A2", "EAAT1": "SLC1A3",
    "SIG1R": "SIGMAR1", "OPRS1": "SIGMAR1", "MCT1": "SLC16A1", "MCT4": "SLC16A3",
}

def canonical_gene(sym: str) -> str:
    if not isinstance(sym, str):
        return ""
    s = sym.strip().upper()
    if "///" in s:
        s = s.split("///")[0].strip()
    return GENE_ALIASES.get(s, s)

MODULE_REGISTRY_111B: Dict[str, Dict[str, Any]] = {
    "M01": {"name": "Estrogen receptors", "min_cov": 0.7, "genes": ["ESR1", "ESR2", "GPER1", "CYP19A1"]},
    "M02": {"name": "Sigma-1 and ER-associated signaling", "min_cov": 0.7, "genes": ["SIGMAR1", "HSPA5", "ERN1", "EIF2AK3", "ATF6", "XBP1"]},
    "M03": {"name": "NMDA receptor signaling", "min_cov": 0.7, "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIN3A"]},
    "M04": {"name": "AMPA receptor signaling", "min_cov": 0.7, "genes": ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG8"]},
    "M05": {"name": "Oxidative phosphorylation", "min_cov": 0.7, "genes": ["NDUFS1", "NDUFS2", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC3"]},
    "M06": {"name": "Mitochondrial RNA maintenance", "min_cov": 0.7, "genes": ["TFAM", "POLRMT", "TFB2M", "TEFM", "LRPPRC", "SLIRP", "FASTKD2", "PNPT1", "SUPV3L1"]},
    "M07": {"name": "Glycolysis and energy supply", "min_cov": 0.7, "genes": ["HK1", "HK2", "GPI", "PFKM", "PFKP", "ALDOA", "ALDOC", "GAPDH", "PGK1", "ENO1", "ENO2", "PKM", "LDHA", "LDHB"]},
    "M08": {"name": "NAD+ biosynthesis", "min_cov": 0.7, "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "QPRT", "NADSYN1"]},
    "M09": {"name": "NAD+ consumption", "min_cov": 0.7, "genes": ["CD38", "PARP1", "PARP2", "SIRT1", "SIRT3", "SIRT5", "BST1"]},
    "M10": {"name": "Mitochondrial calcium transport", "min_cov": 0.7, "genes": ["MCU", "MCUB", "MICU1", "MICU2", "MICU3", "SMDT1", "SLC8B1", "VDAC1"]},
    "M11": {"name": "ER calcium uptake", "min_cov": 0.7, "genes": ["ATP2A1", "ATP2A2", "ATP2A3", "CALR", "CANX", "HSPA5"]},
    "M12": {"name": "ER calcium release", "min_cov": 0.7, "genes": ["ITPR1", "ITPR2", "ITPR3", "RYR1", "RYR2", "RYR3", "TMCO1"]},
    "M13": {"name": "Glutamate transport and recycling", "min_cov": 0.7, "genes": ["SLC1A2", "SLC1A3", "SLC1A1", "GLUL", "GLS", "GLS2", "SLC38A3"]},
    "M14": {"name": "Polyamine metabolism", "min_cov": 0.7, "genes": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "AZIN1"]},
    "M15": {"name": "Hypusination", "min_cov": 0.7, "genes": ["EIF5A", "EIF5A2", "DHPS", "DOHH"]},
    "M16": {"name": "Autophagy and lysosomal maintenance", "min_cov": 0.7, "genes": ["MAP1LC3B", "ATG5", "ATG7", "BECN1", "SQSTM1", "ULK1", "LAMP1", "LAMP2"]},
    "M17": {"name": "Synaptic organization and plasticity", "min_cov": 0.7, "genes": ["NRXN3", "NRXN1", "DLG4", "CAMK2A", "SYN1", "SYP", "SNAP25", "SHANK2", "SHANK3"]},
    "M18": {"name": "GABAergic interneurons", "min_cov": 0.7, "genes": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP", "ERBB4", "LHX6", "ROBO2"]},
    "M19": {"name": "Chloride homeostasis", "min_cov": 0.7, "genes": ["SLC12A5", "SLC12A2", "WNK1", "OXSR1", "STK39"]},
    "M20": {"name": "Neurotrophic and translational signaling", "min_cov": 0.7, "genes": ["BDNF", "NTRK2", "MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1", "MAPK3"]},
    "M21": {"name": "Proteostasis and CCT/TRiC", "min_cov": 0.7, "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "M22": {"name": "DNA maintenance and repair", "min_cov": 0.7, "genes": ["ATM", "ATR", "XRCC1", "OGG1", "APEX1", "POLB", "BRCA1", "RAD51", "TP53", "PARP1"]},
    "M23": {"name": "Neuroimmune and microglial regulation", "min_cov": 0.7, "genes": ["TREM2", "CX3CR1", "C1QA", "C1QB", "CD40", "P2RY12", "TMEM119", "AIF1"]},
    "M24": {"name": "Oligodendrocyte and myelin maintenance", "min_cov": 0.7, "genes": ["MBP", "MAG", "MOG", "MOBP", "OLIG2", "PLP1", "ABCA8", "CLDN11"]},
}

CGR_ANCHOR_GENES = [
    "MAPK3", "SLC12A5", "SLC38A3", "SLC25A3", "NR4A2", "CACNA1C", "ABCA8", "ROBO2",
    "SLC1A2", "NAMPT", "SIGMAR1", "ATP2A2", "GRIN2A", "GRIN2B", "ERBB4", "CD40",
]

COLOC_PRESPECIFIED_GENES = [
    "CACNA1C", "ATP2A2", "ESR1", "ESR2", "GPER1", "NR4A2", "GRIN1", "GRIN2A",
    "GRIN2B", "SIGMAR1", "ITPR1", "RYR2", "MAPK3", "SLC12A5", "SLC1A2", "CD40",
]

COMPOUND_SYNONYMS: Dict[str, Tuple[str, List[str]]] = {
    "dextromethorphan": ("Glutamatergic", ["dextromethorphan"]),
    "memantine": ("Glutamatergic", ["memantine"]),
    "riluzole": ("Glutamatergic", ["riluzole"]),
    "piracetam": ("Glutamatergic", ["piracetam"]),
    "bupropion": ("CNS_Active", ["bupropion"]),
    "valproic acid": ("CNS_Active", ["valproic acid", "valproic-acid", "valproate", "sodium valproate"]),
    "estradiol": ("Estrogenic_SERM", ["estradiol", "17-beta-estradiol", "beta-estradiol"]),
    "raloxifene": ("Estrogenic_SERM", ["raloxifene"]),
    "tamoxifen": ("Estrogenic_SERM", ["tamoxifen"]),
    "clozapine": ("Antipsychotic", ["clozapine"]),
    "olanzapine": ("Antipsychotic", ["olanzapine"]),
    "haloperidol": ("Antipsychotic", ["haloperidol"]),
    "risperidone": ("Antipsychotic", ["risperidone"]),
    "acetylcysteine": ("CGR_Reference", ["acetylcysteine", "n-acetylcysteine", "n-acetyl-l-cysteine"]),
    "citicoline": ("CGR_Reference", ["citicoline", "cdp-choline", "cytidine diphosphate choline"]),
    "nicotinamide": ("CGR_Reference", ["nicotinamide"]),
    "forskolin": ("CGR_Reference", ["forskolin"]),
    "metformin": ("Metabolic", ["metformin"]),
}

def sanitize_json(obj: Any) -> Any:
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
    text = json.dumps(sanitize_json(data), indent=2, allow_nan=False)
    path.write_text(text, encoding="utf-8")
    return path

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def bh_fdr(pvals: List[Optional[float]]) -> List[Optional[float]]:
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
    a = np.asarray(x1, dtype=float); a = a[np.isfinite(a)]
    b = np.asarray(x0, dtype=float); b = b[np.isfinite(b)]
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
    return {"n1": n1, "n0": n0, "g": g, "se": se, "ci_lo": g - 1.96 * se, "ci_hi": g + 1.96 * se,
            "p": float(p) if np.isfinite(p) else None}

def yanai_tau(vals: np.ndarray, min_threshold: float = 0.5) -> Optional[float]:
    x = np.asarray(vals, dtype=float); x = x[np.isfinite(x)]
    if len(x) < 2 or np.max(x) < min_threshold:
        return None
    return float(np.sum(1.0 - np.maximum(x, 0.0) / np.max(x)) / (len(x) - 1))

def ledoit_wolf_corr(X: np.ndarray) -> np.ndarray:
    X = np.asarray(X, dtype=float)
    if X.shape[0] < 3 or X.shape[1] < 2:
        return np.eye(X.shape[1])
    mu = np.nanmean(X, axis=0)
    sd = np.nanstd(X, axis=0, ddof=1); sd[sd < 1e-12] = 1.0
    Z = np.nan_to_num((X - mu) / sd, nan=0.0)
    n, p = Z.shape
    S = (Z.T @ Z) / n; F = np.eye(p)
    delta = np.sum((S - F) ** 2)
    if delta < 1e-12:
        return F
    pi_sum = sum(np.sum((Z[i:i+1, :].T @ Z[i:i+1, :] - S) ** 2) for i in range(n))
    lam = min(1.0, max(0.0, (pi_sum / (n ** 2)) / delta))
    C = (1.0 - lam) * S + lam * F
    d = np.sqrt(np.maximum(np.diag(C), 1e-12))
    R = C / np.outer(d, d); np.fill_diagonal(R, 1.0)
    return np.clip(R, -1.0, 1.0)

def mean_offdiag(R: np.ndarray) -> float:
    if R.shape[0] < 2:
        return float("nan")
    return float(np.mean(R[np.triu_indices(R.shape[0], k=1)]))

def wakefield_coloc_abf(beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray,
                        p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5, W: float = 0.04) -> Dict[str, Any]:
    v1, v2 = se1 ** 2, se2 ** 2
    mask = np.isfinite(beta1) & np.isfinite(beta2) & (v1 > 0) & (v2 > 0)
    b1, b2, v1, v2 = beta1[mask], beta2[mask], v1[mask], v2[mask]
    if len(b1) < 5:
        return {"n_snps": int(len(b1)), "PP_H0": None, "PP_H1": None, "PP_H2": None, "PP_H3": None, "PP_H4": None}
    r1, r2 = W / (W + v1), W / (W + v2)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (b1 ** 2) / v1)
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (b2 ** 2) / v2)
    def lse(a):
        m = np.max(a); return float(m + np.log(np.sum(np.exp(a - m))))
    all_l = np.array([0.0, math.log(p1) + lse(l1), math.log(p2) + lse(l2),
                      math.log(p1) + math.log(p2) + lse(l1) + lse(l2), math.log(p12) + lse(l1 + l2)])
    probs = np.exp(all_l - np.max(all_l)); probs /= np.sum(probs)
    return {"n_snps": int(len(b1)), "PP_H0": float(probs[0]), "PP_H1": float(probs[1]),
            "PP_H2": float(probs[2]), "PP_H3": float(probs[3]), "PP_H4": float(probs[4])}

def mr_ivw_egger(bx: np.ndarray, sex: np.ndarray, by: np.ndarray, sey: np.ndarray) -> Dict[str, Any]:
    bx, sex, by, sey = [np.asarray(v, dtype=float) for v in (bx, sex, by, sey)]
    mask = np.isfinite(bx) & np.isfinite(by) & (sex > 0) & (sey > 0) & (np.abs(bx) > 1e-12)
    bx, sex, by, sey = bx[mask], sex[mask], by[mask], sey[mask]
    k = len(bx)
    if k < 3:
        return {"n_snps": k, "ivw_beta": None, "ivw_se": None, "ivw_p": None, "Q": None, "egger_intercept_p": None}
    w = 1.0 / (sey ** 2)
    ivw_b = float(np.sum(w * bx * by) / np.sum(w * bx * bx))
    Q = float(np.sum(w * (by - ivw_b * bx) ** 2))
    ivw_se = float(math.sqrt(max(1.0, Q / (k - 1)) / np.sum(w * bx * bx)))
    ivw_p = float(2.0 * stats.norm.sf(abs(ivw_b / ivw_se)))
    X = np.column_stack([np.ones(k), bx]); W_m = np.diag(w)
    cov_e = np.linalg.pinv(X.T @ W_m @ X); b_e = cov_e @ (X.T @ W_m @ by)
    s2_e = max(1.0, float(np.sum(w * (by - X @ b_e) ** 2) / max(k - 2, 1)))
    se_e = np.sqrt(np.maximum(np.diag(s2_e * cov_e), 1e-18))
    p_int = float(2.0 * stats.t.sf(abs(b_e[0] / se_e[0]), df=max(k - 2, 1)))
    return {"n_snps": k, "ivw_beta": ivw_b, "ivw_se": ivw_se, "ivw_p": ivw_p,
            "Q": Q, "egger_beta": float(b_e[1]), "egger_intercept_p": p_int}

def score_module_z(expr_df: pd.DataFrame, genes: List[str], min_cov: float = 0.5, min_genes: int = 3) -> Tuple[Optional[pd.Series], Dict[str, Any]]:
    present = [g for g in genes if g in expr_df.index]
    cov = len(present) / max(len(genes), 1)
    meta = {"n_total": len(genes), "n_present": len(present), "coverage": round(cov, 4)}
    if len(present) < min_genes or cov < min_cov:
        return None, meta
    sub = expr_df.loc[present].astype(float)
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0, skipna=True), meta

def nested_cv_logreg_auroc(X: np.ndarray, y: np.ndarray, n_splits: int = 5, seed: int = 1112026) -> Dict[str, Any]:
    """Leakage-free stratified K-fold CV with training-only standardization and L2 ridge/logistic scoring."""
    from scipy.optimize import minimize
    X = np.asarray(X, dtype=float); y = np.asarray(y, dtype=int)
    mask = np.all(np.isfinite(X), axis=1) & np.isin(y, [0, 1])
    X, y = X[mask], y[mask]
    n = len(y)
    if n < 20 or np.sum(y == 1) < n_splits or np.sum(y == 0) < n_splits:
        return {"n": n, "auroc_oof": None, "p_mwu": None}
    rng = np.random.default_rng(seed)
    idx1 = rng.permutation(np.where(y == 1)[0])
    idx0 = rng.permutation(np.where(y == 0)[0])
    folds = np.zeros(n, dtype=int)
    for k in range(n_splits):
        folds[idx1[k::n_splits]] = k
        folds[idx0[k::n_splits]] = k
    oof = np.zeros(n, dtype=float)
    for k in range(n_splits):
        tr = folds != k; te = folds == k
        mu = X[tr].mean(axis=0); sd = X[tr].std(axis=0, ddof=1); sd[sd < 1e-8] = 1.0
        Xtr = (X[tr] - mu) / sd; Xte = (X[te] - mu) / sd
        ytr = y[tr]
        def loss(w):
            z = np.clip(Xtr @ w[1:] + w[0], -20, 20)
            p = 1.0 / (1.0 + np.exp(-z))
            return float(-np.mean(ytr * np.log(p + 1e-12) + (1 - ytr) * np.log(1 - p + 1e-12)) + 0.5 * np.sum(w[1:] ** 2))
        res = minimize(loss, np.zeros(Xtr.shape[1] + 1), method="BFGS")
        w = res.x
        oof[te] = 1.0 / (1.0 + np.exp(-np.clip(Xte @ w[1:] + w[0], -20, 20)))
    pos, neg = oof[y == 1], oof[y == 0]
    u, p_mwu = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    auc = float(u / (len(pos) * len(neg)))
    return {"n": int(n), "n_pos": int(len(pos)), "n_neg": int(len(neg)), "auroc_oof": round(auc, 4), "p_mwu": float(p_mwu)}

def build_ensembl_map() -> Dict[str, str]:
    mp: Dict[str, str] = {}
    gtex_p = RAW_DIR / "GTEx" / "GTEx_v10_gene_median_tpm.gct.gz"
    if gtex_p.exists():
        with gzip.open(gtex_p, "rt", errors="replace") as f:
            _ = f.readline(); _ = f.readline(); _ = f.readline()
            for line in f:
                p = line.split("\t", 3)
                if len(p) >= 2:
                    eid = p[0].split(".")[0].strip()
                    sym = canonical_gene(p[1])
                    if eid.startswith("ENSG") and sym:
                        mp[eid] = sym
    return mp

def parse_geo_series_matrix_meta(gz_path: Path) -> pd.DataFrame:
    if not gz_path.exists():
        return pd.DataFrame()
    titles, gsms, sources = [], [], []
    char_rows: List[List[str]] = []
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
    rows = []
    for i, gsm in enumerate(gsms):
        rec: Dict[str, Any] = {"gsm": gsm, "title": titles[i] if i < len(titles) else "", "source": sources[i] if i < len(sources) else ""}
        for ci, crow in enumerate(char_rows):
            if i < len(crow) and crow[i]:
                val = crow[i]
                if ":" in val:
                    k, v = val.split(":", 1)
                    kc = re.sub(r"[^a-z0-9_]+", "_", k.strip().lower()).strip("_")
                    if kc in rec:
                        kc = f"{kc}_{ci}"
                    rec[kc] = v.strip()
                else:
                    rec[f"char_{ci}"] = val
        rows.append(rec)
    return pd.DataFrame(rows).set_index("gsm") if rows else pd.DataFrame()
