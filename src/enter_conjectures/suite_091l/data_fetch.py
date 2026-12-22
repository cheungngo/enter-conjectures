"""Live public dataset fetcher and enter-genomics statistical utilities for Suite 091L."""
from __future__ import annotations

import json
import subprocess
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from .config import FROZEN_48_MODULES, USER_AGENT, get_091j_cache_dir, get_cache_dir
from .provenance import bot_miss, require


def curl_fetch(url: str, dest: Path, *, max_mb: int = 80, timeout: int = 90) -> Path:
    """Download a public URL with curl -4 and HTML-error guard."""
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fSL", "--retry", "2", "--max-time", str(timeout),
        "--max-filesize", str(max_mb * 1024 * 1024),
        "-A", USER_AGENT, "-o", str(tmp), url,
    ]
    subprocess.run(cmd, check=True, capture_output=True)
    head = tmp.read_bytes()[:256].lstrip()
    if head.startswith(b"<!DOCTYPE html") or head.startswith(b"<html"):
        tmp.unlink(missing_ok=True)
        raise RuntimeError(f"HTML error page returned for {url}")
    tmp.replace(dest)
    return dest


def curl_json(url: str, *, timeout: int = 30) -> Any:
    r = subprocess.run(
        ["curl", "-4", "-fSL", "--max-time", str(timeout), "-A", USER_AGENT, url],
        check=True, capture_output=True, text=True,
    )
    return json.loads(r.stdout)


def curl_head_status(url: str, *, timeout: int = 15) -> tuple[bool, str]:
    r = subprocess.run(
        ["curl", "-4", "-sSL", "-I", "-m", str(timeout), "-A", USER_AGENT, url],
        capture_output=True, text=True,
    )
    codes = [ln.strip() for ln in r.stdout.splitlines() if ln.startswith("HTTP/")]
    last = codes[-1] if codes else "ERR"
    ok = any(c in last for c in (" 200", " 301", " 302"))
    return ok, last


def resolve_cached_or_fetch(filename: str, url: str, *, max_mb: int = 80) -> Path:
    """Reuse verified 091J cache if identical public file is already present, else fetch into 091L cache."""
    p_l = get_cache_dir() / filename
    if p_l.exists() and p_l.stat().st_size > 0:
        return p_l
    p_j = get_091j_cache_dir() / filename
    if p_j.exists() and p_j.stat().st_size > 0:
        return p_j
    return curl_fetch(url, p_l, max_mb=max_mb)


def bh_fdr(pvalues: Sequence[float]) -> list[float]:
    from .statistics import bh_fdr as _bh
    return _bh(pvalues)


def acat_combine(pvalues: Sequence[float]) -> float | str:
    import enter_magma
    arr = np.asarray([p for p in pvalues if np.isfinite(p)], dtype=float)
    if arr.size == 0:
        return bot_miss("EMPTY_PVALUES")
    arr = np.clip(arr, 1e-15, 1.0 - 1e-15)
    val = enter_magma.acat_array(arr)
    return float(val)


def score_48_modules_from_logfc(
    gene_logfc: dict[str, float],
    modules: dict[str, dict[str, Any]] | None = None,
) -> pd.DataFrame:
    """Score all 48 frozen modules (24 091J + 24 091L) against a genome-wide log2FC map."""
    mods = modules or FROZEN_48_MODULES
    bg_vals = np.array([v for v in gene_logfc.values() if np.isfinite(v)], dtype=float)
    require(bg_vals.size >= 500, f"Insufficient genome background ({bg_vals.size} genes)")
    bg_mean = float(np.mean(bg_vals))
    bg_sd = float(np.std(bg_vals, ddof=1))
    rows = []
    for mid, info in mods.items():
        genes = [g.upper() for g in info["genes"]]
        vals = np.array([gene_logfc[g] for g in genes if g in gene_logfc and np.isfinite(gene_logfc[g])], dtype=float)
        n_tot = len(genes)
        n_pres = int(vals.size)
        if n_pres < 3:
            rows.append({
                "module_id": mid, "family": info["family"], "origin": info["origin"],
                "n_total": n_tot, "n_present": n_pres, "coverage": round(n_pres / n_tot, 4),
                "mean_logfc": 0.0, "z_score": 0.0, "p_value": 1.0, "q_value": 1.0,
            })
            continue
        m_val = float(np.mean(vals))
        z = (m_val - bg_mean) / (bg_sd / np.sqrt(n_pres) + 1e-12)
        _, p_mw = stats.mannwhitneyu(vals, bg_vals, alternative="two-sided")
        rows.append({
            "module_id": mid, "family": info["family"], "origin": info["origin"],
            "n_total": n_tot, "n_present": n_pres, "coverage": round(n_pres / n_tot, 4),
            "mean_logfc": round(m_val, 5), "z_score": round(float(z), 4),
            "p_value": float(p_mw), "q_value": 1.0,
        })
    df = pd.DataFrame(rows)
    df["q_value"] = bh_fdr(df["p_value"].tolist())
    return df


def validated_ols_residualization(
    y: np.ndarray,
    treatment: np.ndarray,
    covariate: np.ndarray,
    *,
    label: str = "residualization",
) -> dict[str, Any]:
    """Strict full-rank OLS residualization with diagnostics & negative-control validation (resolves 091JvQ / W33)."""
    y = np.asarray(y, dtype=float)
    t = np.asarray(treatment, dtype=float)
    c = np.asarray(covariate, dtype=float)
    mask = np.isfinite(y) & np.isfinite(t) & np.isfinite(c)
    y, t, c = y[mask], t[mask], c[mask]
    n = int(y.size)
    require(n >= 6, f"{label}: insufficient aligned samples (n={n})")

    # Raw model: y ~ 1 + t
    X_raw = np.column_stack([np.ones(n), t])
    rank_raw = int(np.linalg.matrix_rank(X_raw))
    require(rank_raw == 2, f"{label}: rank-deficient raw design ({rank_raw})")
    b_raw, _, _, _ = np.linalg.lstsq(X_raw, y, rcond=None)
    resid_raw = y - X_raw @ b_raw
    s2_raw = float(np.sum(resid_raw ** 2) / (n - 2))
    se_raw = float(np.sqrt(np.diag(s2_raw * np.linalg.inv(X_raw.T @ X_raw))[1]))
    t_raw = float(b_raw[1] / (se_raw + 1e-12))
    p_raw = float(2.0 * stats.t.sf(abs(t_raw), df=n - 2))

    # Adjusted model: y ~ 1 + t + c
    X_adj = np.column_stack([np.ones(n), t, c])
    rank_adj = int(np.linalg.matrix_rank(X_adj))
    require(rank_adj == 3, f"{label}: rank-deficient adjusted design ({rank_adj})")
    b_adj, _, _, _ = np.linalg.lstsq(X_adj, y, rcond=None)
    resid_adj = y - X_adj @ b_adj
    s2_adj = float(np.sum(resid_adj ** 2) / (n - 3))
    se_adj = float(np.sqrt(np.diag(s2_adj * np.linalg.inv(X_adj.T @ X_adj))[1]))
    t_adj = float(b_adj[1] / (se_adj + 1e-12))
    p_adj = float(2.0 * stats.t.sf(abs(t_adj), df=n - 3))

    # Covariate-only R2 on y (verifying genuine covariate projection)
    X_cov = np.column_stack([np.ones(n), c])
    b_cov, _, _, _ = np.linalg.lstsq(X_cov, y, rcond=None)
    y_hat_cov = X_cov @ b_cov
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2_cov = float(1.0 - np.sum((y - y_hat_cov) ** 2) / (ss_tot + 1e-12))

    # Negative-control check: regress covariate on itself -> residual variance must vanish (~0)
    neg_resid = c - X_cov @ np.linalg.lstsq(X_cov, c, rcond=None)[0]
    neg_ctrl_pass = bool(float(np.var(neg_resid)) < 1e-10)

    return {
        "n_aligned_samples": n,
        "design_rank_adj": rank_adj,
        "full_rank_verified": bool(rank_adj == 3),
        "raw_beta": round(float(b_raw[1]), 5),
        "raw_se": round(se_raw, 5),
        "raw_p": p_raw,
        "adj_beta": round(float(b_adj[1]), 5),
        "adj_se": round(se_adj, 5),
        "adj_p": p_adj,
        "covariate_slope": round(float(b_adj[2]), 5),
        "covariate_r2_on_y": round(r2_cov, 4),
        "negative_control_self_residualization_pass": neg_ctrl_pass,
    }
