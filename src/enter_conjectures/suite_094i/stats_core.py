"""Core ENTER-SIS 4.4 statistical engine: BH-FDR, ACAT, Paule-Mandel, Wakefield ABF, Ledoit-Wolf, Reversal, CV."""
from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.covariance import LedoitWolf
from sklearn.linear_model import LogisticRegression, RidgeClassifier
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

from .governance import bot_miss


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR with NaN preservation (never zero-imputing missing p-values)."""
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    m = int(valid.sum())
    if m == 0:
        return out
    pv = np.clip(p[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = q
    out[valid] = res
    return out


def acat_combine(pvals: Sequence[float], weights: Optional[Sequence[float]] = None) -> float:
    """Aggregated Cauchy Association Test (Liu & Xie 2020), robust to arbitrary cross-tissue correlation."""
    p = np.asarray([x for x in pvals if x is not None and np.isfinite(x)], dtype=np.float64)
    if len(p) == 0:
        return float("nan")
    p = np.clip(p, 1e-300, 1.0 - 1e-15)
    w = np.ones_like(p) / len(p) if weights is None else np.asarray(weights, dtype=np.float64)
    w = w / w.sum()
    t_stat = float(np.sum(w * np.tan((0.5 - p) * np.pi)))
    return float(0.5 - np.arctan(t_stat) / np.pi)


def paule_mandel_meta(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    """Random-effects Paule-Mandel meta-analysis with Cochran Q and I^2."""
    y = np.asarray(effects, dtype=np.float64)
    s = np.asarray(ses, dtype=np.float64)
    valid = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[valid], s[valid]
    k = len(y)
    if k == 0:
        return {"k": 0, "beta": None, "se": None, "z": None, "p": None, "tau2": None, "Q": None, "I2": None}
    if k == 1:
        z = float(y[0] / s[0])
        return {"k": 1, "beta": float(y[0]), "se": float(s[0]), "z": z, "p": float(2 * stats.norm.sf(abs(z))), "tau2": 0.0, "Q": 0.0, "I2": 0.0}

    v = s ** 2
    w_fe = 1.0 / v
    mu_fe = float(np.sum(w_fe * y) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (y - mu_fe) ** 2))
    I2 = max(0.0, (Q - (k - 1)) / Q) * 100.0 if Q > 0 else 0.0

    # Solve Q(tau2) = k - 1 via bisection
    def q_tau(t2: float) -> float:
        w = 1.0 / (v + t2)
        mu = np.sum(w * y) / np.sum(w)
        return float(np.sum(w * (y - mu) ** 2))

    if q_tau(0.0) <= k - 1:
        tau2 = 0.0
    else:
        lo, hi = 0.0, max(1.0, float(np.var(y) * 10.0))
        while q_tau(hi) > k - 1 and hi < 1e6:
            hi *= 2.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if q_tau(mid) > k - 1:
                lo = mid
            else:
                hi = mid
        tau2 = 0.5 * (lo + hi)

    w_re = 1.0 / (v + tau2)
    beta = float(np.sum(w_re * y) / np.sum(w_re))
    se = float(math.sqrt(1.0 / np.sum(w_re)))
    z = beta / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {"k": k, "beta": beta, "se": se, "z": z, "p": p, "tau2": tau2, "Q": Q, "I2": I2}


def wakefield_log_abf(beta: np.ndarray, se: np.ndarray, W: float = 0.04) -> np.ndarray:
    """Wakefield Approximate Bayes Factor log(ABF) for each SNP."""
    V = np.maximum(se ** 2, 1e-12)
    z2 = (beta ** 2) / V
    r = W / (W + V)
    return 0.5 * (np.log(1.0 - r) + r * z2)


def coloc_abf_summary(
    lbf1: np.ndarray,
    lbf2: np.ndarray,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
) -> Dict[str, float]:
    """Exact Wakefield coloc.abf posterior probabilities (PP.H0..PP.H4) in log-sum-exp space."""
    def lse(x: np.ndarray) -> float:
        m = float(np.max(x))
        return m + math.log(float(np.sum(np.exp(x - m))))

    s1 = lse(lbf1)
    s2 = lse(lbf2)
    s12 = lse(lbf1 + lbf2)
    # H3 excludes i == j
    # log(sum_{i!=j} exp(lbf1_i + lbf2_j)) = log(exp(s1+s2) - exp(s12))
    diff = math.exp(s12 - (s1 + s2))
    s_h3 = (s1 + s2) + math.log(max(1.0 - diff, 1e-300))

    lh0 = 0.0
    lh1 = math.log(p1) + s1
    lh2 = math.log(p2) + s2
    lh3 = math.log(p1) + math.log(p2) + s_h3
    lh4 = math.log(p12) + s12
    all_lh = np.array([lh0, lh1, lh2, lh3, lh4], dtype=np.float64)
    denom = lse(all_lh)
    pps = np.exp(all_lh - denom)
    return {
        "PP.H0": float(pps[0]),
        "PP.H1": float(pps[1]),
        "PP.H2": float(pps[2]),
        "PP.H3": float(pps[3]),
        "PP.H4": float(pps[4]),
    }


def score_modules_z(expr: pd.DataFrame, modules: Dict[str, List[str]], min_genes: int = 3) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Compute within-gene Z-scored sample-level module activity scores (never zero-imputing missing genes)."""
    gene_std = expr.std(axis=1).replace(0, np.nan)
    zmat = expr.sub(expr.mean(axis=1), axis=0).div(gene_std, axis=0)
    scores = {}
    cov = {}
    for mod, genes in modules.items():
        present = [g for g in genes if g in zmat.index]
        cov[mod] = len(present)
        if len(present) >= min_genes:
            scores[mod] = zmat.loc[present].mean(axis=0)
    return pd.DataFrame(scores, index=expr.columns).T, cov


def signed_reversal_score(d_vec: Sequence[float], t_vec: Sequence[float], weights: Optional[Sequence[float]] = None) -> Any:
    """Formal signed reversal score R_m = -sum(w*d*t) / (||d||_w * ||t||_w). Zero denominator -> bot_MISS."""
    d = np.asarray(d_vec, dtype=np.float64)
    t = np.asarray(t_vec, dtype=np.float64)
    valid = np.isfinite(d) & np.isfinite(t)
    d, t = d[valid], t[valid]
    if len(d) == 0:
        return bot_miss("ZERO_DENOMINATOR")
    w = np.ones_like(d) if weights is None else np.asarray(weights, dtype=np.float64)[valid]
    nd = math.sqrt(float(np.sum(w * d * d)))
    nt = math.sqrt(float(np.sum(w * t * t)))
    if nd == 0.0 or nt == 0.0:
        return bot_miss("ZERO_DENOMINATOR")
    return float(-np.sum(w * d * t) / (nd * nt))


def ledoit_wolf_coordination(expr_subset: pd.DataFrame) -> float:
    """Mean off-diagonal Ledoit-Wolf shrinkage correlation for multi-complex coordination."""
    X = expr_subset.T.dropna(axis=1, how="any").to_numpy(dtype=np.float64)
    if X.shape[0] < 5 or X.shape[1] < 3:
        return float("nan")
    X = (X - X.mean(axis=0)) / np.maximum(X.std(axis=0), 1e-8)
    cov = LedoitWolf().fit(X).covariance_
    sd = np.sqrt(np.maximum(np.diag(cov), 1e-12))
    corr = cov / np.outer(sd, sd)
    iu = np.triu_indices(corr.shape[0], k=1)
    return float(np.mean(corr[iu]))


def effective_rank(matrix: np.ndarray) -> float:
    """Complete-case spectral effective rank r_eff = (sum lambda)^2 / sum(lambda^2)."""
    X = np.asarray(matrix, dtype=np.float64)
    valid_rows = np.all(np.isfinite(X), axis=1)
    X = X[valid_rows]
    if X.shape[0] < 3 or X.shape[1] < 2:
        return float("nan")
    X = (X - X.mean(axis=0)) / np.maximum(X.std(axis=0), 1e-8)
    corr = np.corrcoef(X, rowvar=False)
    eig = np.linalg.eigvalsh(corr)
    eig = np.maximum(eig, 0.0)
    s2 = float(np.sum(eig ** 2))
    return float((np.sum(eig) ** 2) / s2) if s2 > 0 else float("nan")


def leakage_free_cv_and_transport(
    X_train: pd.DataFrame,
    y_train: np.ndarray,
    groups_train: Optional[np.ndarray],
    X_ext: pd.DataFrame,
    y_ext: np.ndarray,
    seed: int = 94094,
) -> Dict[str, Any]:
    """Strict train-only scaling + donor-grouped 5-fold CV + frozen external transport."""
    common_feats = [c for c in X_train.columns if c in X_ext.columns]
    if len(common_feats) < 3 or len(np.unique(y_train)) < 2 or len(np.unique(y_ext)) < 2:
        return {"status": bot_miss("EXTERNAL_VALIDATION_UNAVAILABLE")}

    Xt = X_train[common_feats].to_numpy(dtype=np.float64)
    Xe = X_ext[common_feats].to_numpy(dtype=np.float64)
    yt = np.asarray(y_train, dtype=int)
    ye = np.asarray(y_ext, dtype=int)

    # Donor-grouped CV if groups provided
    if groups_train is not None and len(np.unique(groups_train)) >= 5:
        cv = StratifiedGroupKFold(n_splits=5)
        splits = list(cv.split(Xt, yt, groups=groups_train))
    else:
        cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=seed)
        splits = list(cv.split(Xt, yt))

    oof_probs = np.full(len(yt), np.nan)
    for tr, va in splits:
        sc = StandardScaler().fit(Xt[tr])
        clf = LogisticRegression(C=0.5, max_iter=1000, random_state=seed)
        clf.fit(sc.transform(Xt[tr]), yt[tr])
        oof_probs[va] = clf.predict_proba(sc.transform(Xt[va]))[:, 1]

    cv_auroc = float(roc_auc_score(yt, oof_probs))
    cv_auprc = float(average_precision_score(yt, oof_probs))
    cv_brier = float(brier_score_loss(yt, oof_probs))

    # Frozen full-train model -> external cohort
    sc_full = StandardScaler().fit(Xt)
    clf_full = LogisticRegression(C=0.5, max_iter=1000, random_state=seed).fit(sc_full.transform(Xt), yt)
    ext_probs = clf_full.predict_proba(sc_full.transform(Xe))[:, 1]
    ext_auroc = float(roc_auc_score(ye, ext_probs))
    ext_auprc = float(average_precision_score(ye, ext_probs))
    ext_brier = float(brier_score_loss(ye, ext_probs))

    # Calibration intercept & slope via logistic recalibration
    logits = np.log(np.clip(ext_probs, 1e-6, 1 - 1e-6) / (1.0 - np.clip(ext_probs, 1e-6, 1 - 1e-6)))
    cal = LogisticRegression(C=1e6, max_iter=500).fit(logits.reshape(-1, 1), ye)
    cal_slope = float(cal.coef_[0][0])
    cal_intercept = float(cal.intercept_[0])

    return {
        "n_features": len(common_feats),
        "n_train": int(len(yt)),
        "n_ext": int(len(ye)),
        "cv_auroc": round(cv_auroc, 4),
        "cv_auprc": round(cv_auprc, 4),
        "cv_brier": round(cv_brier, 4),
        "ext_auroc": round(ext_auroc, 4),
        "ext_auprc": round(ext_auprc, 4),
        "ext_brier": round(ext_brier, 4),
        "ext_cal_slope": round(cal_slope, 4),
        "ext_cal_intercept": round(cal_intercept, 4),
    }


def grade_two_axis(execution_grade: str, evidence_grade: str, rationale: str) -> Dict[str, str]:
    """Two-axis ENTER-SIS 4.4 grading separating methodological rigor from empirical support."""
    valid_exec = {"S1_GOLD", "S2_STRONG", "S3_LIMITED", "S4_EXPLORATORY", "S5_STAGED_ONLY", "S6_BLOCKED"}
    valid_ev = {"A", "B", "C", "D", "N", "X", "M"}
    if execution_grade not in valid_exec:
        raise ValueError(f"Invalid execution_grade: {execution_grade}")
    if evidence_grade not in valid_ev:
        raise ValueError(f"Invalid evidence_grade: {evidence_grade}")
    return {
        "execution_grade": execution_grade,
        "evidence_grade": evidence_grade,
        "composite": f"{execution_grade} / {evidence_grade}",
        "rationale": rationale,
    }
