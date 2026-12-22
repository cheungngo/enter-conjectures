"""ENTER-SIS 4.4 governance primitives, strict RFC 8259 JSON, and shared statistical kernels."""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats

GOVERNANCE: Dict[str, Any] = {
    "framework": "ENTER-SIS 4.4",
    "study_suite": "Study 102C vNext (102CvD v5.0, 102CvE v7.0, 102CvG v6.0)",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "SILENT_IMPUTATION": False,
    "BAR_INCREMENT": 0,
    "BOT_MISS_ZERO_FORBIDDEN": True,
    "RFC_8259_STRICT_JSON": True,
    "SEED": 102026,
}


def bot_miss(tag: str, reason: str, scope: str = "external_multi_gb") -> Dict[str, Any]:
    """Explicitly encode an unavailable or unhydrated external resource without fabricating 0.0."""
    return {
        "status": f"bot_MISS[{tag}]",
        "value": None,
        "reason": reason,
        "scope": scope,
    }


def _sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return val
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, pathlib.Path):
        return str(obj)
    return obj


def write_strict_json(path: pathlib.Path, payload: Any) -> pathlib.Path:
    """Write RFC 8259 compliant JSON with allow_nan=False."""
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    """Benjamini-Hochberg FDR q-values handling NaNs cleanly."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan, dtype=float)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    pv = np.clip(p[ok], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=float)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m, dtype=float)
    out[order] = adj
    q[ok] = out
    return q


def by_fdr(pvals: Sequence[float]) -> np.ndarray:
    """Benjamini-Yekutieli FDR q-values under arbitrary dependence."""
    p = np.asarray(pvals, dtype=float)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return np.full_like(p, np.nan, dtype=float)
    c_m = float(np.sum(1.0 / np.arange(1, m + 1, dtype=float)))
    q_bh = bh_fdr(p)
    return np.clip(q_bh * c_m, 0.0, 1.0)


def camera_vif_test(
    t_all: np.ndarray,
    resid_all: np.ndarray,
    idxs: np.ndarray,
    df_resid: int,
) -> Dict[str, Any]:
    """Wu & Smyth (2012) CAMERA competitive gene-set test with inter-gene correlation VIF."""
    n_all = len(t_all)
    m = len(idxs)
    if m < 3 or n_all - m < 10 or df_resid <= 2:
        return {
            "n_genes": int(m),
            "mean_t_in": None,
            "mean_t_out": None,
            "delta_t": None,
            "mean_rho": None,
            "vif": None,
            "t_camera": None,
            "p_camera": None,
        }
    mask = np.zeros(n_all, dtype=bool)
    mask[idxs] = True
    t_in = t_all[mask]
    t_out = t_all[~mask]
    m2 = len(t_out)

    # Inter-gene correlation from residual matrix (rows = genes, cols = samples)
    R = resid_all[idxs, :]
    R = R - R.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(R, axis=1, keepdims=True)
    valid = norms[:, 0] > 1e-12
    if valid.sum() >= 2:
        U = R[valid] / norms[valid]
        # Efficient mean off-diagonal correlation without forming huge m x m matrix
        sum_vec = U.sum(axis=0)
        k = U.shape[0]
        sum_corr = float(np.dot(sum_vec, sum_vec) - k)
        mean_rho = sum_corr / (k * (k - 1))
        mean_rho = float(np.clip(mean_rho, -1.0 / max(k - 1, 1), 0.999))
    else:
        mean_rho = 0.0

    vif = max(1.0, 1.0 + (m - 1) * mean_rho)
    mean_in = float(np.mean(t_in))
    mean_out = float(np.mean(t_out))
    delta = mean_in - mean_out

    # Pooled within-group variance of t-statistics
    ss = float(np.sum((t_in - mean_in) ** 2) + np.sum((t_out - mean_out) ** 2))
    sp2 = ss / max(n_all - 2, 1)
    se = math.sqrt(max(sp2 * (vif / m + 1.0 / m2), 1e-18))
    t_cam = delta / se
    df_cam = max(df_resid - 1, 2)
    p_cam = float(2.0 * stats.t.sf(abs(t_cam), df=df_cam))
    return {
        "n_genes": int(m),
        "mean_t_in": round(mean_in, 5),
        "mean_t_out": round(mean_out, 5),
        "delta_t": round(delta, 5),
        "mean_rho": round(mean_rho, 5),
        "vif": round(vif, 5),
        "t_camera": round(float(t_cam), 5),
        "p_camera": float(p_cam),
    }


def dersimonian_laird(betas: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    """Fixed-effect IVW and DerSimonian-Laird random-effects meta-analysis."""
    b = np.asarray(betas, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(b) & np.isfinite(s) & (s > 0)
    b, s = b[ok], s[ok]
    k = len(b)
    if k == 0:
        return {"k": 0, "beta_fe": None, "se_fe": None, "z_fe": None, "p_fe": None,
                "beta_re": None, "se_re": None, "z_re": None, "p_re": None,
                "Q": None, "I2": None, "tau2": None}
    w = 1.0 / (s ** 2)
    sw = float(np.sum(w))
    beta_fe = float(np.sum(w * b) / sw)
    se_fe = math.sqrt(1.0 / sw)
    z_fe = beta_fe / se_fe
    p_fe = float(2.0 * stats.norm.sf(abs(z_fe)))
    if k == 1:
        return {"k": 1, "beta_fe": beta_fe, "se_fe": se_fe, "z_fe": z_fe, "p_fe": p_fe,
                "beta_re": beta_fe, "se_re": se_fe, "z_re": z_fe, "p_re": p_fe,
                "Q": 0.0, "I2": 0.0, "tau2": 0.0}
    Q = float(np.sum(w * (b - beta_fe) ** 2))
    df = k - 1
    C = sw - float(np.sum(w ** 2)) / sw
    tau2 = max(0.0, (Q - df) / max(C, 1e-18))
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    sw_re = float(np.sum(w_re))
    beta_re = float(np.sum(w_re * b) / sw_re)
    se_re = math.sqrt(1.0 / sw_re)
    z_re = beta_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))
    return {
        "k": int(k),
        "beta_fe": beta_fe,
        "se_fe": se_fe,
        "z_fe": z_fe,
        "p_fe": p_fe,
        "beta_re": beta_re,
        "se_re": se_re,
        "z_re": z_re,
        "p_re": p_re,
        "Q": Q,
        "I2": I2,
        "tau2": tau2,
    }


def compute_lambda_gc(pvals: Sequence[float]) -> Optional[float]:
    """Genomic inflation factor lambda_GC = median(chi2_1) / 0.4549364."""
    p = np.asarray(pvals, dtype=float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    if len(p) < 10:
        return None
    chi2 = stats.chi2.isf(np.clip(p, 1e-300, 1.0), df=1)
    return float(np.median(chi2) / 0.454936423119572)


def load_gmt(path: pathlib.Path) -> Dict[str, List[str]]:
    """Parse an Enrichr GMT file into {term: [GENES]}."""
    out: Dict[str, List[str]] = {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 3:
                continue
            term = parts[0].strip()
            genes = [g.split(",")[0].strip().upper() for g in parts[2:] if g.strip()]
            if term and genes:
                out[term] = sorted(set(genes))
    return out
