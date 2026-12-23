"""Statistical methods wired to cheungngo/enter-genomics for Suite 110G-R1."""
from __future__ import annotations

import math
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

import enter_cell
import enter_core
import enter_magma


def _pv_adjust(pvals: list[float] | np.ndarray, method: str) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    if arr.size == 0:
        return np.array([], dtype=float)
    valid = np.isfinite(arr)
    out = np.full_like(arr, np.nan, dtype=float)
    if np.any(valid):
        m_enum = enter_core.AdjustMethod.BH if method.lower() == "bh" else enter_core.AdjustMethod.HOLM
        pv_list = [enter_core.PValue.from_p(float(np.clip(p, 1e-300, 1.0))) for p in arr[valid]]
        res = enter_core.adjust_pvalues(pv_list, method=m_enum)
        out[valid] = np.array([math.exp(pv.logp) for pv in res.value.adjusted], dtype=float)
    return out


def bh_fdr(pvals: list[float] | np.ndarray) -> np.ndarray:
    return _pv_adjust(pvals, "bh")


def holm_fwer(pvals: list[float] | np.ndarray) -> np.ndarray:
    return _pv_adjust(pvals, "holm")


def acat_combine(pvals: list[float] | np.ndarray) -> float:
    arr = np.asarray(pvals, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return float("nan")
    arr = np.clip(arr, 1e-300, 1.0 - 1e-15)
    return float(enter_magma.acat_array(arr))


def welch_diff_with_ci(x_case: np.ndarray, x_ctrl: np.ndarray) -> dict[str, Any]:
    x1 = np.asarray(x_case, dtype=float)
    x0 = np.asarray(x_ctrl, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    if x1.size < 2 or x0.size < 2:
        return {"diff": None, "se": None, "ci_lower": None, "ci_upper": None, "t_stat": None, "p_value": None, "n_case": int(x1.size), "n_ctrl": int(x0.size)}
    diff = float(np.mean(x1) - np.mean(x0))
    v1 = float(np.var(x1, ddof=1))
    v0 = float(np.var(x0, ddof=1))
    se = math.sqrt(v1 / x1.size + v0 / x0.size)
    if se <= 0:
        return {"diff": diff, "se": 0.0, "ci_lower": diff, "ci_upper": diff, "t_stat": 0.0, "p_value": 1.0, "n_case": int(x1.size), "n_ctrl": int(x0.size)}
    t_stat, p_val = stats.ttest_ind(x1, x0, equal_var=False)
    df_num = (v1 / x1.size + v0 / x0.size) ** 2
    df_den = ((v1 / x1.size) ** 2) / (x1.size - 1) + ((v0 / x0.size) ** 2) / (x0.size - 1)
    df = max(1.0, df_num / df_den) if df_den > 0 else float(x1.size + x0.size - 2)
    t_crit = float(stats.t.ppf(0.975, df))
    return {
        "diff": diff,
        "se": se,
        "ci_lower": diff - t_crit * se,
        "ci_upper": diff + t_crit * se,
        "t_stat": float(t_stat),
        "p_value": float(p_val),
        "n_case": int(x1.size),
        "n_ctrl": int(x0.size),
    }


def donor_clustered_effect(y: np.ndarray, x: np.ndarray, donor_ids: np.ndarray, covariates: np.ndarray | None = None) -> dict[str, Any]:
    """Donor-clustered CR2 OLS via enter_cell.donor_clustered_ols."""
    y_arr = np.asarray(y, dtype=float)
    x_arr = np.asarray(x, dtype=float).reshape(-1, 1)
    design = np.column_stack([np.ones(len(y_arr)), x_arr]) if covariates is None else np.column_stack([np.ones(len(y_arr)), x_arr, covariates])
    valid = np.isfinite(y_arr) & np.all(np.isfinite(design), axis=1)
    if np.sum(valid) < 5 or len(np.unique(donor_ids[valid])) < 3:
        return {"beta": None, "se": None, "p_value": None, "n_obs": int(np.sum(valid)), "n_donors": int(len(np.unique(donor_ids[valid])))}
    try:
        res = enter_cell.donor_clustered_ols(y_arr[valid], design[valid], donor_ids[valid], se_type="CR2")
        beta = float(res["coef"][1])
        se = float(res["se"][1])
        pval = float(res["pvalues"][1])
        return {
            "beta": beta,
            "se": se,
            "ci_lower": beta - 1.96 * se,
            "ci_upper": beta + 1.96 * se,
            "p_value": pval,
            "n_obs": int(np.sum(valid)),
            "n_donors": int(len(np.unique(donor_ids[valid]))),
        }
    except Exception:
        # Fallback to ordinary Welch if degenerate CR2 design
        return welch_diff_with_ci(y_arr[valid & (x.ravel() > 0.5)], y_arr[valid & (x.ravel() <= 0.5)])


def brown_forsythe_var_test(x_case: np.ndarray, x_ctrl: np.ndarray) -> dict[str, Any]:
    x1 = np.asarray(x_case, dtype=float)
    x0 = np.asarray(x_ctrl, dtype=float)
    x1 = x1[np.isfinite(x1)]
    x0 = x0[np.isfinite(x0)]
    if x1.size < 3 or x0.size < 3:
        return {"var_ratio": None, "log2_var_ratio": None, "bf_stat": None, "p_value": None}
    v1 = float(np.var(x1, ddof=1))
    v0 = float(np.var(x0, ddof=1))
    stat, pval = stats.levene(x1, x0, center="median")
    vr = (v1 + 1e-12) / (v0 + 1e-12)
    return {
        "var_case": v1,
        "var_ctrl": v0,
        "var_ratio": vr,
        "log2_var_ratio": math.log2(vr),
        "bf_stat": float(stat),
        "p_value": float(pval),
    }


def ror_2x2(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Reporting Odds Ratio with 95% CI (Haldane-Anscombe +0.5 correction if any zero cell)."""
    sparse = min(a, b, c, d) == 0
    aa, bb, cc, dd = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if sparse else (float(a), float(b), float(c), float(d))
    ror = (aa * dd) / (bb * cc)
    se_log = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.96 * se_log)
    ci_hi = math.exp(math.log(ror) + 1.96 * se_log)
    _, p_fisher = stats.fisher_exact([[a, b], [c, d]])
    return {
        "a": int(a), "b": int(b), "c": int(c), "d": int(d),
        "ror": round(ror, 4),
        "ci_lower": round(ci_lo, 4),
        "ci_upper": round(ci_hi, 4),
        "p_fisher": float(p_fisher),
        "sparse_corrected": sparse,
    }


def wakefield_abf(beta: np.ndarray, se: np.ndarray, W: float = 0.04) -> np.ndarray:
    v = np.square(se)
    z2 = np.square(beta / se)
    r = W / (W + v)
    return 0.5 * (np.log(1.0 - r) + r * z2)


def coloc_abf_summary(
    beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
) -> dict[str, float]:
    l1 = wakefield_abf(beta1, se1)
    l2 = wakefield_abf(beta2, se2)
    lsum = l1 + l2
    def _logsum(x: np.ndarray) -> float:
        m = float(np.max(x))
        return m + math.log(float(np.sum(np.exp(x - m))))
    log_h0 = 0.0
    log_h1 = math.log(p1) + _logsum(l1)
    log_h2 = math.log(p2) + _logsum(l2)
    # H3: sum_{i != j} exp(l1_i + l2_j) = exp(logsum(l1) + logsum(l2)) - exp(logsum(l1+l2))
    s12_all = _logsum(l1) + _logsum(l2)
    s12_diag = _logsum(lsum)
    diff_exp = max(1e-300, 1.0 - math.exp(min(0.0, s12_diag - s12_all)))
    log_h3 = math.log(p1) + math.log(p2) + s12_all + math.log(diff_exp)
    log_h4 = math.log(p12) + s12_diag
    all_h = np.array([log_h0, log_h1, log_h2, log_h3, log_h4])
    denom = _logsum(all_h)
    pp = np.exp(all_h - denom)
    return {f"PP.H{i}": round(float(pp[i]), 5) for i in range(5)}


def spatial_cross_moran(W: np.ndarray, x: np.ndarray, y: np.ndarray, n_perm: int = 1000, seed: int = 1102026) -> dict[str, Any]:
    """Cross-neighborhood Moran's I_XY with spatial permutation null."""
    zx = x - np.mean(x)
    zy = y - np.mean(y)
    denom = math.sqrt(float(np.sum(zx ** 2) * np.sum(zy ** 2)))
    s0 = float(np.sum(W))
    if denom <= 0 or s0 <= 0:
        return {"I_xy": None, "p_perm": None, "null_mean": None, "null_sd": None}
    n = len(x)
    obs = float((n / s0) * (zx @ (W @ zy)) / denom)
    rng = np.random.default_rng(seed)
    nulls = np.empty(n_perm, dtype=float)
    w_zx = W.T @ zx
    for k in range(n_perm):
        perm = rng.permutation(zy)
        nulls[k] = float((n / s0) * (w_zx @ perm) / denom)
    p_perm = float((np.sum(np.abs(nulls) >= abs(obs)) + 1) / (n_perm + 1))
    return {
        "I_xy": round(obs, 5),
        "p_perm": round(p_perm, 5),
        "null_mean": round(float(np.mean(nulls)), 5),
        "null_sd": round(float(np.std(nulls, ddof=1)), 5),
        "z_perm": round(float((obs - np.mean(nulls)) / (np.std(nulls, ddof=1) + 1e-12)), 4),
    }
