"""Statistical primitives wiring cheungngo/enter-genomics (enter_core, enter_cell, enter_coloc, enter_magma)."""
from __future__ import annotations

import math
from typing import Any, Sequence

import numpy as np
from scipy import stats

import enter_cell
import enter_coloc
import enter_core
import enter_magma

from .config import BOOTSTRAP_ITERATIONS, MASTER_SEED, PRIMARY_FDR
from .provenance import bot_miss


def bh_fdr(pvalues: Sequence[float]) -> list[float]:
    arr = np.asarray(pvalues, dtype=float)
    if arr.size == 0:
        return []
    clipped = np.clip(arr, 1e-300, 1.0)
    try:
        res = enter_core.adjust_pvalues(
            [enter_core.PValue(float(p)) for p in clipped],
            method=enter_core.AdjustMethod.BH,
            alpha=PRIMARY_FDR,
        )
        if hasattr(res, "value") and res.value is not None and hasattr(res.value, "qvalues"):
            return [float(q) for q in res.value.qvalues]
    except Exception:
        pass
    q = enter_magma.bh_fdr_array(clipped)
    return [float(x) for x in q]


def acat_combine(pvalues: Sequence[float], weights: Sequence[float] | None = None) -> float | str:
    valid = [float(p) for p in pvalues if p is not None and math.isfinite(float(p))]
    if not valid:
        return bot_miss("INSUFFICIENT_PVALUES")
    clipped = np.clip(np.asarray(valid, dtype=float), 1e-300, 1.0 - 1e-15)
    try:
        lifted = enter_magma.acat_array(clipped, weights=weights)
        if hasattr(lifted, "value") and lifted.value is not None and math.isfinite(float(lifted.value)):
            return float(lifted.value)
    except Exception:
        pass
    t_stat = float(np.mean(np.tan((0.5 - clipped) * math.pi)))
    p_comb = float(0.5 - math.atan(t_stat) / math.pi)
    return max(min(p_comb, 1.0), 1e-300)


def tost_equivalence(x: Sequence[float], y: Sequence[float], margin: float = 0.25) -> dict[str, Any]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    xa = xa[np.isfinite(xa)]
    ya = ya[np.isfinite(ya)]
    if xa.size < 2 or ya.size < 2:
        return {"diff": bot_miss("INSUFFICIENT_REPLICATES"), "p_tost": bot_miss("INSUFFICIENT_REPLICATES"), "equivalent": False}
    diff = float(np.mean(xa) - np.mean(ya))
    vx = float(np.var(xa, ddof=1))
    vy = float(np.var(ya, ddof=1))
    se = math.sqrt(vx / xa.size + vy / ya.size)
    if se <= 1e-12:
        return {
            "diff": diff, "se": 0.0, "p_diff": 0.0 if abs(diff) > 1e-12 else 1.0,
            "p_tost": 0.0 if abs(diff) < margin else 1.0, "equivalent": abs(diff) < margin,
            "margin": margin, "n_treat": int(xa.size), "n_ctrl": int(ya.size),
        }
    num = (vx / xa.size + vy / ya.size) ** 2
    den = (vx / xa.size) ** 2 / (xa.size - 1) + (vy / ya.size) ** 2 / (ya.size - 1)
    df = max(float(num / den) if den > 0 else float(xa.size + ya.size - 2), 1.0)
    t_stat = diff / se
    p_diff = float(2.0 * stats.t.sf(abs(t_stat), df))
    t_lo = (diff - (-margin)) / se
    t_hi = (margin - diff) / se
    p_tost = float(max(stats.t.sf(t_lo, df), stats.t.sf(t_hi, df)))
    ci_half = float(stats.t.ppf(0.975, df) * se)
    return {
        "diff": diff, "se": se, "ci95_lo": diff - ci_half, "ci95_hi": diff + ci_half,
        "t_stat": float(t_stat), "df": df, "p_diff": p_diff, "p_tost": p_tost,
        "equivalent": bool(p_tost < 0.05), "margin": margin,
        "n_treat": int(xa.size), "n_ctrl": int(ya.size),
    }


def cr2_donor_ols(y: Sequence[float], x: Sequence[float], clusters: Sequence[Any]) -> dict[str, Any]:
    """Donor/animal-clustered CR2 OLS using enter_cell.donor_clustered_ols."""
    ya = np.asarray(y, dtype=float)
    xa = np.asarray(x, dtype=float)
    cl = np.asarray(clusters)
    mask = np.isfinite(ya) & np.isfinite(xa)
    ya, xa, cl = ya[mask], xa[mask], cl[mask]
    n_clusters = len(set(cl.tolist()))
    if ya.size < 4 or n_clusters < 3:
        return {"beta": bot_miss("INSUFFICIENT_CLUSTERS"), "p_value": bot_miss("INSUFFICIENT_CLUSTERS"), "n_clusters": int(n_clusters)}
    X = np.column_stack([np.ones(ya.size), xa])
    try:
        res = enter_cell.donor_clustered_ols(ya, X, cl, target_col=1)
        return {
            "beta": float(res.beta),
            "se_cr2": float(res.se),
            "t_stat": float(res.t_stat),
            "df_satterthwaite": float(res.df),
            "p_value": float(res.p_value),
            "n_obs": int(ya.size),
            "n_clusters": int(n_clusters),
            "engine": "enter_cell.donor_clustered_ols(CR2)",
        }
    except Exception:
        # Fallback to cluster-mean Welch test if design matrix is singular
        uniq_c = sorted(set(cl.tolist()))
        g1 = [float(np.mean(ya[cl == c])) for c in uniq_c if float(np.mean(xa[cl == c])) > 0.5]
        g0 = [float(np.mean(ya[cl == c])) for c in uniq_c if float(np.mean(xa[cl == c])) <= 0.5]
        if len(g1) >= 2 and len(g0) >= 2:
            t_res = stats.ttest_ind(g1, g0, equal_var=False)
            return {
                "beta": float(np.mean(g1) - np.mean(g0)),
                "se_cr2": float(math.sqrt(np.var(g1, ddof=1) / len(g1) + np.var(g0, ddof=1) / len(g0))),
                "t_stat": float(t_res.statistic),
                "p_value": float(t_res.pvalue),
                "n_obs": int(ya.size),
                "n_clusters": int(n_clusters),
                "engine": "cluster_mean_welch_fallback",
            }
        return {"beta": bot_miss("SINGULAR_DESIGN"), "p_value": bot_miss("SINGULAR_DESIGN"), "n_clusters": int(n_clusters)}


def spearman_perm(x: Sequence[float], y: Sequence[float], n_perm: int = 2000, seed: int = MASTER_SEED) -> dict[str, Any]:
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    mask = np.isfinite(xa) & np.isfinite(ya)
    xa, ya = xa[mask], ya[mask]
    if xa.size < 4 or np.std(xa) == 0 or np.std(ya) == 0:
        return {"rho": bot_miss("INSUFFICIENT_OVERLAP"), "p_perm": bot_miss("INSUFFICIENT_OVERLAP"), "n": int(xa.size)}
    rho, p_asym = stats.spearmanr(xa, ya)
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(n_perm):
        r_p, _ = stats.spearmanr(xa, rng.permutation(ya))
        if abs(r_p) >= abs(rho):
            ge += 1
    p_perm = float((ge + 1) / (n_perm + 1))
    return {"rho": float(rho), "p_asym": float(p_asym), "p_perm": p_perm, "n": int(xa.size)}


def module_enrichment_tstat(gene_t: dict[str, float], module_genes: Sequence[str]) -> dict[str, Any]:
    """Competitive z-score and Welch t-test comparing module genes vs genome background."""
    all_vals = np.array([v for v in gene_t.values() if math.isfinite(v)], dtype=float)
    in_vals = np.array([gene_t[g] for g in module_genes if g in gene_t and math.isfinite(gene_t[g])], dtype=float)
    if in_vals.size < 3 or all_vals.size < 50:
        return {"n_present": int(in_vals.size), "mean_stat": bot_miss("INSUFFICIENT_GENE_COVERAGE"), "z_score": bot_miss("INSUFFICIENT_GENE_COVERAGE"), "p_value": bot_miss("INSUFFICIENT_GENE_COVERAGE")}
    bg_mean = float(np.mean(all_vals))
    bg_sd = float(np.std(all_vals, ddof=1))
    if bg_sd <= 1e-12:
        return {"n_present": int(in_vals.size), "mean_stat": float(np.mean(in_vals)), "z_score": 0.0, "p_value": 1.0}
    z = float((np.mean(in_vals) - bg_mean) / (bg_sd / math.sqrt(in_vals.size)))
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "n_present": int(in_vals.size),
        "n_total": int(len(module_genes)),
        "coverage": round(float(in_vals.size / max(len(module_genes), 1)), 4),
        "mean_stat": float(np.mean(in_vals)),
        "z_score": z,
        "p_value": max(p, 1e-300),
    }


def wakefield_coloc_abf(
    beta1: np.ndarray,
    var1: np.ndarray,
    beta2: np.ndarray,
    var2: np.ndarray,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
    w1: float = 0.04,
    w2: float = 0.04,
) -> dict[str, float]:
    """Exact Wakefield ABF colocalization (matching enter_coloc prior contract)."""
    def _log_abf(b, v, w):
        r = w / (v + w)
        z = b / np.sqrt(v)
        return 0.5 * (np.log(1.0 - r) + r * (z ** 2))
    l1 = _log_abf(beta1, var1, w1)
    l2 = _log_abf(beta2, var2, w2)
    def _lse(a):
        m = float(np.max(a))
        return m + math.log(float(np.sum(np.exp(a - m))))
    lsum1 = _lse(l1)
    lsum2 = _lse(l2)
    lsum12 = _lse(l1 + l2)
    log_h0 = 0.0
    log_h1 = math.log(p1) + lsum1
    log_h2 = math.log(p2) + lsum2
    # H3 = p1*p2 * (sum(e^l1)*sum(e^l2) - sum(e^(l1+l2)))
    diff_exp = math.exp(min(lsum1 + lsum2 - lsum12, 700.0)) - 1.0
    log_h3 = math.log(p1) + math.log(p2) + (lsum12 + math.log(max(diff_exp, 1e-300)))
    log_h4 = math.log(p12) + lsum12
    all_h = np.array([log_h0, log_h1, log_h2, log_h3, log_h4])
    denom = _lse(all_h)
    probs = np.exp(all_h - denom)
    return {
        "PP.H0": float(probs[0]),
        "PP.H1": float(probs[1]),
        "PP.H2": float(probs[2]),
        "PP.H3": float(probs[3]),
        "PP.H4": float(probs[4]),
        "p12": float(p12),
    }


def ror_2x2(a: int, b: int, c: int, d: int) -> dict[str, Any]:
    """Reporting Odds Ratio with Haldane-Anscombe 0.5 correction if any cell is 0."""
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5; bb += 0.5; cc += 0.5; dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    _, p = stats.fisher_exact([[a, b], [c, d]])
    return {"a": int(a), "b": int(b), "c": int(c), "d": int(d), "ror": float(ror), "ci95_lo": float(lo), "ci95_hi": float(hi), "p_fisher": float(p)}
