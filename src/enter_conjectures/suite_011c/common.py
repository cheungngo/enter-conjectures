"""Suite 011C v2.0 — Shared Statistics & enter-genomics Bridge."""
from __future__ import annotations

import os
import sys
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats


def _wire_enter_genomics() -> dict[str, str]:
    """Ensure cheungngo/enter-genomics packages are importable and report versions."""
    repo_env = os.environ.get("ENTER_GENOMICS_REPO", "")
    candidates = []
    if repo_env:
        candidates.append(Path(repo_env) / "packages")
    here = Path(__file__).resolve()
    for parent in list(here.parents)[:6]:
        p = parent / "repos" / "enter-genomics" / "packages"
        if p.exists():
            candidates.append(p)
        p2 = parent / "work_011c" / "repos" / "enter-genomics" / "packages"
        if p2.exists():
            candidates.append(p2)
    for root in candidates:
        if root.exists():
            for pkg in sorted(root.iterdir()):
                for sp in (pkg / "src", pkg):
                    if sp.exists() and str(sp) not in sys.path:
                        sys.path.insert(0, str(sp))
    versions: dict[str, str] = {}
    for mod in ("enter_core", "enter_coloc", "enter_twas", "enter_ldsc", "enter_mr", "enter_cell", "enter_spatial", "enter_magma", "cgr_enter"):
        try:
            m = __import__(mod)
            versions[mod] = str(getattr(m, "__version__", "loaded"))
        except Exception:
            versions[mod] = "UNAVAILABLE"
    return versions


ENTER_GENOMICS_VERSIONS = _wire_enter_genomics()


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    """Compute BH-FDR via enter_core.adjust_pvalues (with exact fallback)."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan, dtype=float)
    valid = np.isfinite(arr)
    if not np.any(valid):
        return out
    try:
        import enter_core
        adj = enter_core.adjust_pvalues(arr[valid].tolist(), method=enter_core.AdjustMethod.BH)
        out[valid] = np.asarray(adj, dtype=float)
    except Exception:
        pv = arr[valid]
        m = len(pv)
        order = np.argsort(pv)
        ranked = pv[order] * m / np.arange(1, m + 1)
        ranked = np.minimum.accumulate(ranked[::-1])[::-1]
        ranked = np.clip(ranked, 0.0, 1.0)
        res = np.empty(m, dtype=float)
        res[order] = ranked
        out[valid] = res
    return out


def acat_combine(pvals: Sequence[float]) -> float:
    """Cauchy combination test via enter_core.acat."""
    arr = np.asarray([p for p in pvals if p is not None and np.isfinite(p) and 0.0 <= p <= 1.0], dtype=float)
    if len(arr) == 0:
        return float("nan")
    arr = np.clip(arr, 1e-300, 1.0 - 1e-15)
    try:
        import enter_core
        return float(enter_core.acat(arr.tolist()))
    except Exception:
        t_stat = float(np.mean(np.tan((0.5 - arr) * np.pi)))
        return float(0.5 - np.arctan(t_stat) / np.pi)


def run_enter_coloc_abf(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
) -> dict[str, Any]:
    """Run Wakefield ABF colocalization using enter_coloc.compute_coloc_abf."""
    import enter_coloc
    mask = (
        np.isfinite(beta1) & np.isfinite(se1) & (se1 > 0)
        & np.isfinite(beta2) & np.isfinite(se2) & (se2 > 0)
    )
    n = int(np.sum(mask))
    if n < 5:
        return {"n_snps": n, "PP.H0": None, "PP.H1": None, "PP.H2": None, "PP.H3": None, "PP.H4": None, "status": "INSUFFICIENT_VARIANT_COVERAGE"}
    b1, s1 = beta1[mask], se1[mask]
    b2, s2 = beta2[mask], se2[mask]
    try:
        lbf1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1, prior_var_w=0.04).log_abf
        lbf2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2, prior_var_w=0.04).log_abf
        res = enter_coloc.compute_coloc_abf_from_log_bf(lbf1, lbf2, p1=p1, p2=p2, p12=p12)
        pp = res.posteriors if hasattr(res, "posteriors") else res
        if isinstance(pp, dict):
            return {
                "n_snps": n,
                "PP.H0": float(pp.get("H0", pp.get("PP.H0", np.nan))),
                "PP.H1": float(pp.get("H1", pp.get("PP.H1", np.nan))),
                "PP.H2": float(pp.get("H2", pp.get("PP.H2", np.nan))),
                "PP.H3": float(pp.get("H3", pp.get("PP.H3", np.nan))),
                "PP.H4": float(pp.get("H4", pp.get("PP.H4", np.nan))),
                "status": "OK",
                "backend": "enter_coloc.compute_coloc_abf_from_log_bf",
            }
        return {
            "n_snps": n,
            "PP.H0": float(getattr(pp, "pp_h0", getattr(pp, "H0", np.nan))),
            "PP.H1": float(getattr(pp, "pp_h1", getattr(pp, "H1", np.nan))),
            "PP.H2": float(getattr(pp, "pp_h2", getattr(pp, "H2", np.nan))),
            "PP.H3": float(getattr(pp, "pp_h3", getattr(pp, "H3", np.nan))),
            "PP.H4": float(getattr(pp, "pp_h4", getattr(pp, "H4", np.nan))),
            "status": "OK",
            "backend": "enter_coloc.compute_coloc_abf_from_log_bf",
        }
    except Exception:
        # Exact log-sum-exp Wakefield ABF fallback (matches Giambartolomei 2014)
        w = 0.04
        r1 = w / (w + s1**2)
        r2 = w / (w + s2**2)
        z1 = b1 / s1
        z2 = b2 / s2
        l1 = 0.5 * (np.log(1.0 - r1) + r1 * z1**2)
        l2 = 0.5 * (np.log(1.0 - r2) + r2 * z2**2)

        def lse(x: np.ndarray) -> float:
            m = float(np.max(x))
            return m + float(np.log(np.sum(np.exp(x - m))))

        lh0 = 0.0
        lh1 = math.log(p1) + lse(l1)
        lh2 = math.log(p2) + lse(l2)
        lsum = lse(l1 + l2)
        # H3: sum_{i != j} exp(l1_i + l2_j) = exp(lse(l1)+lse(l2)) - exp(lsum)
        tot12 = lse(l1) + lse(l2)
        diff = np.exp(min(0.0, lsum - tot12))
        lh3 = math.log(p1) + math.log(p2) + tot12 + math.log(max(1e-300, 1.0 - diff))
        lh4 = math.log(p12) + lsum
        all_l = np.array([lh0, lh1, lh2, lh3, lh4])
        denom = lse(all_l)
        pp = np.exp(all_l - denom)
        return {
            "n_snps": n,
            "PP.H0": float(pp[0]), "PP.H1": float(pp[1]), "PP.H2": float(pp[2]),
            "PP.H3": float(pp[3]), "PP.H4": float(pp[4]),
            "status": "OK", "backend": "wakefield_log_abf_exact",
        }


def run_donor_clustered_ols(X: np.ndarray, y: np.ndarray, donor_ids: Sequence[Any]) -> dict[str, Any]:
    """Run CR2 donor-clustered OLS via enter_cell.donor_clustered_ols."""
    import enter_cell
    res = enter_cell.donor_clustered_ols(np.asarray(X, dtype=float), np.asarray(y, dtype=float), list(donor_ids))
    return {
        "beta": [float(v) for v in np.atleast_1d(res.beta)],
        "se": [float(v) for v in np.atleast_1d(res.se)],
        "t_stat": [float(v) for v in np.atleast_1d(res.t_stat)],
        "p_value": [float(v) for v in np.atleast_1d(res.p_value)],
        "n_obs": int(res.n_observations),
        "n_donors": int(res.n_independent_donors),
        "variance_kind": str(res.variance_kind),
    }


def score_modules_z(expr_df: pd.DataFrame, modules: dict[str, list[str]], min_genes: int = 3) -> tuple[pd.DataFrame, dict[str, dict[str, Any]]]:
    """Compute frozen within-cohort gene-standardized module scores (genes x samples)."""
    gene_index = {g.upper(): g for g in expr_df.index}
    scores = {}
    cov = {}
    for mid, genes in modules.items():
        present = [gene_index[g.upper()] for g in genes if g.upper() in gene_index]
        present = list(dict.fromkeys(present))
        cov[mid] = {"n_total": len(genes), "n_present": len(present), "coverage": len(present) / max(1, len(genes))}
        if len(present) < min_genes:
            continue
        sub = expr_df.loc[present].astype(float)
        mu = sub.mean(axis=1)
        sd = sub.std(axis=1).replace(0.0, np.nan)
        z = sub.sub(mu, axis=0).div(sd, axis=0)
        scores[mid] = z.mean(axis=0, skipna=True)
    return pd.DataFrame(scores, index=expr_df.columns), cov


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float]) -> dict[str, Any]:
    """DerSimonian-Laird random-effects meta-analysis."""
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    mask = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[mask], s[mask]
    k = len(y)
    if k == 0:
        return {"k": 0, "beta": None, "se": None, "z": None, "p": None, "Q": None, "I2": None, "tau2": None}
    if k == 1:
        z = float(y[0] / s[0])
        p = float(2.0 * stats.norm.sf(abs(z)))
        return {"k": 1, "beta": float(y[0]), "se": float(s[0]), "z": z, "p": p, "Q": 0.0, "I2": 0.0, "tau2": 0.0}
    w = 1.0 / (s**2)
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    c = float(np.sum(w) - np.sum(w**2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / c) if c > 0 else 0.0
    w_re = 1.0 / (s**2 + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = float(np.sqrt(1.0 / np.sum(w_re)))
    z = mu_re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    i2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    return {"k": k, "beta": mu_re, "se": se_re, "z": z, "p": p, "Q": Q, "I2": i2, "tau2": tau2}


import math  # noqa: E402
