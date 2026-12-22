"""Statistical primitives wiring cheungngo/enter-genomics (enter_core, enter_coloc, enter_cell, enter_magma)."""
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
    """Compute Benjamini-Hochberg FDR via enter_core.adjust_pvalues (with enter_magma fallback)."""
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
    """Cauchy combination test via enter_magma.acat_array / enter_core.acat."""
    valid = [float(p) for p in pvalues if p is not None and not math.isnan(float(p))]
    if not valid:
        return bot_miss("INSUFFICIENT_PVALUES")
    clipped = np.clip(np.asarray(valid, dtype=float), 1e-300, 1.0 - 1e-15)
    try:
        lifted = enter_magma.acat_array(clipped, weights=weights)
        if hasattr(lifted, "value") and lifted.value is not None:
            v = float(lifted.value)
            if math.isfinite(v):
                return v
    except Exception:
        pass
    t_stat = float(np.mean(np.tan((0.5 - clipped) * math.pi)))
    p_comb = float(0.5 - math.atan(t_stat) / math.pi)
    return max(min(p_comb, 1.0), 1e-300)


def tost_equivalence(
    x: Sequence[float],
    y: Sequence[float],
    margin: float = 0.25,
) -> dict[str, Any]:
    """Two One-Sided Tests (TOST) for practical equivalence on log2FC scale."""
    xa = np.asarray(x, dtype=float)
    ya = np.asarray(y, dtype=float)
    xa = xa[np.isfinite(xa)]
    ya = ya[np.isfinite(ya)]
    if xa.size < 2 or ya.size < 2:
        return {
            "diff": bot_miss("INSUFFICIENT_REPLICATES"),
            "se": bot_miss("INSUFFICIENT_REPLICATES"),
            "p_tost": bot_miss("INSUFFICIENT_REPLICATES"),
            "equivalent": False,
        }
    diff = float(np.mean(xa) - np.mean(ya))
    vx = float(np.var(xa, ddof=1))
    vy = float(np.var(ya, ddof=1))
    se = math.sqrt(vx / xa.size + vy / ya.size)
    if se <= 1e-12:
        return {
            "diff": diff,
            "se": 0.0,
            "ci95_lo": diff,
            "ci95_hi": diff,
            "p_diff": 0.0 if abs(diff) > 1e-12 else 1.0,
            "p_tost": 0.0 if abs(diff) < margin else 1.0,
            "equivalent": abs(diff) < margin,
            "margin": margin,
            "n_treat": int(xa.size),
            "n_ctrl": int(ya.size),
        }
    # Welch-Satterthwaite df
    num = (vx / xa.size + vy / ya.size) ** 2
    den = (vx / xa.size) ** 2 / (xa.size - 1) + (vy / ya.size) ** 2 / (ya.size - 1)
    df = max(float(num / den) if den > 0 else float(xa.size + ya.size - 2), 1.0)
    t_stat = diff / se
    p_diff = float(2.0 * stats.t.sf(abs(t_stat), df))
    t_lo = (diff - (-margin)) / se
    t_hi = (margin - diff) / se
    p_lo = float(stats.t.sf(t_lo, df))
    p_hi = float(stats.t.sf(t_hi, df))
    p_tost = max(p_lo, p_hi)
    t_crit = float(stats.t.ppf(0.975, df))
    return {
        "diff": diff,
        "se": se,
        "df": df,
        "t_stat": t_stat,
        "ci95_lo": diff - t_crit * se,
        "ci95_hi": diff + t_crit * se,
        "p_diff": p_diff,
        "p_tost": p_tost,
        "equivalent": bool(p_tost < 0.05),
        "margin": margin,
        "n_treat": int(xa.size),
        "n_ctrl": int(ya.size),
    }


def donor_clustered_test(
    X: np.ndarray,
    y: np.ndarray,
    donor_ids: Sequence[Any],
) -> dict[str, Any]:
    """Run enter_cell.donor_clustered_ols with CR2 small-sample variance adjustment."""
    try:
        res = enter_cell.donor_clustered_ols(
            np.asarray(X, dtype=float),
            np.asarray(y, dtype=float),
            list(donor_ids),
            variance_kind=enter_cell.ClusterVarianceKind.CR2,
        )
        beta = [float(b) for b in np.atleast_1d(res.beta)]
        se = [float(s) for s in np.atleast_1d(res.se)]
        pvals = [float(p) for p in np.atleast_1d(res.pvalues)] if hasattr(res, "pvalues") else []
        tvals = [float(t) for t in np.atleast_1d(res.t_stats)] if hasattr(res, "t_stats") else []
        return {
            "ok": True,
            "method": "enter_cell.donor_clustered_ols(CR2)",
            "n_clusters": int(len(set(donor_ids))),
            "n_obs": int(len(y)),
            "beta": beta,
            "se": se,
            "t_stats": tvals,
            "pvalues": pvals,
        }
    except Exception as exc:
        return {
            "ok": False,
            "method": "enter_cell.donor_clustered_ols(CR2)",
            "sentinel": bot_miss("CR2_ESTIMATION_UNAVAILABLE"),
            "detail": str(exc)[:180],
        }


def wakefield_coloc_pair(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    *,
    p12_grid: Sequence[float] = (1e-5, 1e-6),
) -> dict[str, Any]:
    """Exact cancellation-free Wakefield ABF colocalization via enter_coloc."""
    w1 = enter_coloc.wakefield_log_abf(beta=beta1, se=se1, prior_var_w=0.04)
    w2 = enter_coloc.wakefield_log_abf(beta=beta2, se=se2, prior_var_w=0.04)
    lbf1 = np.asarray(w1.log_abf, dtype=float)
    lbf2 = np.asarray(w2.log_abf, dtype=float)
    out = {}
    for p12 in p12_grid:
        priors = enter_coloc.ColocPriors(p1=1e-4, p2=1e-4, p12=float(p12))
        res = enter_coloc.compute_exact_coloc_abf_cancellation_free(lbf1, lbf2, priors=priors)
        out[f"p12_{p12:.0e}"] = {
            "pp_h0": float(res.pp_h0),
            "pp_h1": float(res.pp_h1),
            "pp_h2": float(res.pp_h2),
            "pp_h3": float(res.pp_h3),
            "pp_h4": float(res.pp_h4),
        }
    return out


def compute_tau_specificity(values: Sequence[float]) -> float | str:
    """Yanai et al. (2005) tissue-specificity index tau in [0, 1]."""
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size < 2:
        return bot_miss("INSUFFICIENT_TISSUES")
    arr = np.log2(np.maximum(arr, 0.0) + 1.0)
    mx = float(np.max(arr))
    if mx <= 1e-12:
        return 0.0
    return float(np.sum(1.0 - arr / mx) / (arr.size - 1))


def bootstrap_ci_mean(
    values: Sequence[float],
    *,
    n_boot: int = BOOTSTRAP_ITERATIONS,
    seed: int = MASTER_SEED,
) -> dict[str, Any]:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return {"mean": bot_miss("EMPTY_VECTOR"), "ci95_lo": bot_miss("EMPTY_VECTOR"), "ci95_hi": bot_miss("EMPTY_VECTOR")}
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, arr.size, size=(n_boot, arr.size))
    means = np.mean(arr[idx], axis=1)
    return {
        "mean": float(np.mean(arr)),
        "ci95_lo": float(np.percentile(means, 2.5)),
        "ci95_hi": float(np.percentile(means, 97.5)),
        "n": int(arr.size),
    }


def leave_one_gene_out(genes: Sequence[str], z_a: Sequence[float], z_b: Sequence[float] | None = None) -> dict[str, Any]:
    """Leave-one-gene-out jackknife via enter_core.leave_one_gene_out_jackknife."""
    try:
        out = enter_core.leave_one_gene_out_jackknife(
            list(genes), [float(x) for x in z_a],
            [float(x) for x in z_b] if z_b is not None else None,
        )
        return {
            "ok": True,
            "method": "enter_core.leave_one_gene_out_jackknife",
            "full_stat": float(getattr(out, "full_stat", getattr(out, "full_r", 0.0))),
            "min_loo": float(getattr(out, "min_loo", getattr(out, "min_r", 0.0))),
            "max_loo": float(getattr(out, "max_loo", getattr(out, "max_r", 0.0))),
            "driver_gene": str(getattr(out, "top_driver", getattr(out, "driver_gene", ""))),
            "driver_dependent": bool(getattr(out, "driver_dependent", False)),
        }
    except Exception:
        arr = np.asarray(z_a, dtype=float)
        if arr.size < 3:
            return {"ok": False, "sentinel": bot_miss("INSUFFICIENT_GENES_FOR_LOGO")}
        full_mean = float(np.mean(arr))
        loos = [float(np.mean(np.delete(arr, i))) for i in range(arr.size)]
        diffs = [abs(full_mean - m) for m in loos]
        top_idx = int(np.argmax(diffs))
        return {
            "ok": True,
            "method": "jackknife_mean_fallback",
            "full_stat": full_mean,
            "min_loo": float(min(loos)),
            "max_loo": float(max(loos)),
            "driver_gene": str(genes[top_idx]),
            "driver_dependent": bool(full_mean != 0 and (min(loos) * full_mean <= 0)),
        }


def score_frozen_modules_from_logfc(
    gene_logfc: dict[str, float],
    modules: dict[str, dict[str, Any]],
) -> dict[str, dict[str, Any]]:
    """Score the frozen 24 modules on a gene->logFC dictionary (case-insensitive uppercase match)."""
    upper_map = {k.upper(): float(v) for k, v in gene_logfc.items() if math.isfinite(float(v))}
    bg_vals = np.asarray(list(upper_map.values()), dtype=float)
    out: dict[str, dict[str, Any]] = {}
    pvals = []
    mod_ids = list(modules.keys())
    for mid in mod_ids:
        genes = [g.upper() for g in modules[mid]["genes"]]
        present = [g for g in genes if g in upper_map]
        cov = len(present) / max(len(genes), 1)
        if len(present) < 3 or bg_vals.size < 20:
            out[mid] = {
                "family": modules[mid]["family"],
                "name": modules[mid]["name"],
                "n_genes_total": len(genes),
                "n_genes_present": len(present),
                "coverage": round(cov, 4),
                "mean_logfc": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
                "median_logfc": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
                "z_score": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
                "p_value": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
                "q_value": bot_miss("INSUFFICIENT_GENE_COVERAGE"),
            }
            pvals.append(1.0)
            continue
        vals = np.asarray([upper_map[g] for g in present], dtype=float)
        # Mann-Whitney U against transcriptome background (competitive test)
        stat, pval = stats.mannwhitneyu(vals, bg_vals, alternative="two-sided")
        bg_sd = float(np.std(bg_vals, ddof=1)) or 1.0
        z = float((np.mean(vals) - np.mean(bg_vals)) / (bg_sd / math.sqrt(vals.size)))
        out[mid] = {
            "family": modules[mid]["family"],
            "name": modules[mid]["name"],
            "n_genes_total": len(genes),
            "n_genes_present": len(present),
            "coverage": round(cov, 4),
            "mean_logfc": float(np.mean(vals)),
            "median_logfc": float(np.median(vals)),
            "z_score": z,
            "p_value": float(max(pval, 1e-300)),
            "q_value": 1.0,
        }
        pvals.append(float(max(pval, 1e-300)))
    qvals = bh_fdr(pvals)
    for mid, q in zip(mod_ids, qvals):
        if not isinstance(out[mid]["p_value"], str):
            out[mid]["q_value"] = float(q)
    return out
