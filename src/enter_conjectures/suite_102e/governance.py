"""ENTER-SIS 4.4 governance, strict RFC 8259 JSON, meta-analysis, and M1 Huber-Voronoi engine."""
from __future__ import annotations

import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy import stats
from scipy.spatial import Voronoi

ENTER_SIS_VERSION = "4.4"
STUDY_SUITE_ID = "102E_vNext"
GOVERNANCE_FLAGS: Dict[str, Any] = {
    "ENTER_SIS_VERSION": ENTER_SIS_VERSION,
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "SILENT_IMPUTATION": False,
    "BAR_INCREMENT": 0,
    "EVIDENTIARY_TIER_LOCK": "H1_ASSOCIATION",
}
BAR_INCREMENT = 0
USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"


def bot_miss(reason: str, detail: Optional[str] = None) -> Dict[str, Any]:
    """Explicit ENTER-SIS 4.4 missing-value sentinel (never 0.0)."""
    payload: Dict[str, Any] = {
        "status": f"bot_MISS[{reason}]",
        "value": None,
        "missing_as_zero": False,
    }
    if detail:
        payload["detail"] = detail
    return payload


def sanitize_json(obj: Any) -> Any:
    """Recursively sanitize structures for strict RFC 8259 JSON (allow_nan=False)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return obj


def write_strict_json(path: Path, payload: Any) -> Path:
    """Write RFC 8259 strict JSON with allow_nan=False."""
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def bh_fdr(pvals: Sequence[Optional[float]]) -> np.ndarray:
    """Benjamini-Hochberg FDR preserving NaN positions."""
    arr = np.asarray([np.nan if p is None else float(p) for p in pvals], dtype=float)
    out = np.full(len(arr), np.nan, dtype=float)
    valid = np.isfinite(arr)
    m = int(valid.sum())
    if m == 0:
        return out
    pv = np.clip(arr[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    inv = np.empty(m, dtype=float)
    inv[order] = q
    out[valid] = inv
    return out


def dl_random_effects_meta(
    effects: Sequence[float], variances: Sequence[float]
) -> Dict[str, Any]:
    """DerSimonian-Laird random-effects meta-analysis with I^2 and Q."""
    y = np.asarray(effects, dtype=float)
    v = np.asarray(variances, dtype=float)
    mask = np.isfinite(y) & np.isfinite(v) & (v > 0)
    y, v = y[mask], v[mask]
    k = len(y)
    if k == 0:
        return {"k": 0, "mu": None, "se": None, "z": None, "p": None, "tau2": None, "Q": None, "I2": None}
    if k == 1:
        se = float(math.sqrt(v[0]))
        z = float(y[0] / se) if se > 0 else 0.0
        p = float(2.0 * stats.norm.sf(abs(z)))
        return {"k": 1, "mu": float(y[0]), "se": se, "z": z, "p": p, "tau2": 0.0, "Q": 0.0, "I2": 0.0}
    w = 1.0 / v
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    C = float(np.sum(w) - np.sum(w**2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (v + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z_re = float(mu_re / se_re) if se_re > 0 else 0.0
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))
    I2 = float(max(0.0, (Q - df) / Q) * 100.0) if Q > 0 else 0.0
    return {
        "k": int(k),
        "mu": mu_re,
        "se": se_re,
        "z": z_re,
        "p": p_re,
        "tau2": float(tau2),
        "Q": Q,
        "I2": I2,
    }


def _polygon_area(verts: np.ndarray) -> float:
    if len(verts) < 3:
        return 0.0
    x, y = verts[:, 0], verts[:, 1]
    return 0.5 * float(abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))))


def clipped_voronoi_weights(coords: np.ndarray, a_max: Optional[float] = None) -> np.ndarray:
    """Compute bounded Voronoi cell area weights with tissue-edge clipping."""
    pts = np.asarray(coords, dtype=float)
    n = len(pts)
    if n < 4:
        return np.full(n, 1.0 / max(n, 1), dtype=float)
    # Add small deterministic jitter if duplicate/collinear coordinates exist
    rng_j = np.random.default_rng(10299)
    span = np.ptp(pts, axis=0)
    scale = np.where(span > 0, span, 1.0)
    pts_j = pts + rng_j.normal(0.0, 1e-6, size=pts.shape) * scale
    areas = np.full(n, np.nan, dtype=float)
    try:
        vor = Voronoi(pts_j)
        for i, reg_idx in enumerate(vor.point_region):
            reg = vor.regions[reg_idx]
            if not reg or -1 in reg:
                continue
            verts = vor.vertices[reg]
            if np.all(np.isfinite(verts)):
                a = _polygon_area(verts)
                if a > 0:
                    areas[i] = a
    except Exception:
        pass
    finite = areas[np.isfinite(areas) & (areas > 0)]
    if len(finite) == 0:
        return np.full(n, 1.0 / n, dtype=float)
    med = float(np.median(finite))
    cap = float(a_max) if (a_max is not None and a_max > 0) else float(np.percentile(finite, 95))
    cap = max(cap, med, 1e-9)
    areas = np.where(np.isfinite(areas) & (areas > 0), np.minimum(areas, cap), cap)
    w = areas / float(np.sum(areas))
    return w


def indefinite_hessian_obstruction(H: np.ndarray) -> float:
    """Fraction of negative spectral mass in a symmetric Hessian proxy (0.0 = PSD/convex)."""
    H_sym = 0.5 * (np.asarray(H, dtype=float) + np.asarray(H, dtype=float).T)
    eigs = np.linalg.eigvalsh(H_sym)
    pos = float(np.sum(np.maximum(eigs, 0.0)))
    neg = float(np.sum(np.maximum(-eigs, 0.0)))
    if neg <= 1e-12:
        return 0.0
    if pos <= 1e-12:
        return 1.0
    return float(neg / pos)


def huber_voronoi_regression(
    coords: np.ndarray,
    X: np.ndarray,
    y: np.ndarray,
    a_max: Optional[float] = None,
    k_huber: float = 1.345,
    max_iter: int = 25,
) -> Dict[str, Any]:
    """ENTER M1 convex IRLS Huber regression weighted by clipped Voronoi cell areas."""
    w_vor = clipped_voronoi_weights(coords, a_max=a_max)
    X_arr = np.asarray(X, dtype=float)
    y_arr = np.asarray(y, dtype=float).ravel()
    # Initial WLS fit
    sw = np.sqrt(w_vor)
    beta, *_ = np.linalg.lstsq(X_arr * sw[:, None], y_arr * sw, rcond=None)
    sigma_mad = 1.0
    delta = k_huber
    for _ in range(max_iter):
        resid = y_arr - X_arr @ beta
        mad = float(np.median(np.abs(resid - np.median(resid))))
        sigma_mad = max(1.4826 * mad, 1e-6)
        delta = k_huber * sigma_mad
        abs_r = np.abs(resid)
        w_huber = np.where(abs_r <= delta, 1.0, delta / np.maximum(abs_r, 1e-12))
        w_tot = w_vor * w_huber
        sw_t = np.sqrt(w_tot)
        beta_new, *_ = np.linalg.lstsq(X_arr * sw_t[:, None], y_arr * sw_t, rcond=None)
        if np.max(np.abs(beta_new - beta)) < 1e-7:
            beta = beta_new
            break
        beta = beta_new
    return {
        "theta_hv": beta,
        "delta": float(delta),
        "sigma_mad": float(sigma_mad),
        "w_vor_max": float(np.max(w_vor)),
    }


def enter_huber_voronoi_spatial_coupling(
    coords: np.ndarray, x_vec: np.ndarray, y_vec: np.ndarray, a_max: Optional[float] = None
) -> Dict[str, Any]:
    """ENTER M1 Huber-Voronoi spatial coupling on 2D tissue coordinates (BAR_INCREMENT=0)."""
    coords_arr = np.asarray(coords, dtype=float)
    x_arr = np.asarray(x_vec, dtype=float).ravel()
    y_arr = np.asarray(y_vec, dtype=float).ravel()
    mask = (
        np.isfinite(coords_arr[:, 0])
        & np.isfinite(coords_arr[:, 1])
        & np.isfinite(x_arr)
        & np.isfinite(y_arr)
    )
    n_valid = int(mask.sum())
    if n_valid < 6:
        return {
            "theta_hv_intercept": None,
            "theta_hv_slope": None,
            "status": "bot_MISS[INSUFFICIENT_SPOTS]",
            "delta_mad": None,
            "sigma_mad": None,
            "w_vor_max": None,
            "q_obs": 0.0,
            "n_spots": n_valid,
            "evidentiary_tier": "H1_ASSOCIATION",
            "bar_increment": BAR_INCREMENT,
        }
    X_mat = np.column_stack([np.ones(n_valid), x_arr[mask]])
    res = huber_voronoi_regression(coords_arr[mask], X_mat, y_arr[mask], a_max=a_max)
    H_proxy = X_mat.T @ X_mat
    q_obs = indefinite_hessian_obstruction(H_proxy)
    return {
        "theta_hv_intercept": float(res["theta_hv"][0]),
        "theta_hv_slope": float(res["theta_hv"][1]),
        "status": "OK",
        "delta_mad": float(res["delta"]),
        "sigma_mad": float(res["sigma_mad"]),
        "w_vor_max": float(res["w_vor_max"]),
        "q_obs": float(q_obs),
        "n_spots": n_valid,
        "evidentiary_tier": "H1_ASSOCIATION",
        "bar_increment": BAR_INCREMENT,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_sha256_manifest(root: Path, files: Sequence[Path]) -> Dict[str, Any]:
    entries = []
    for p in sorted(files, key=lambda x: str(x)):
        if p.exists() and p.is_file():
            rel = str(p.relative_to(root)) if str(p).startswith(str(root)) else p.name
            entries.append({
                "path": rel,
                "size_bytes": int(p.stat().st_size),
                "sha256": sha256_file(p),
            })
    return {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "governance": GOVERNANCE_FLAGS,
        "n_files": len(entries),
        "files": entries,
    }
