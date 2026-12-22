"""ENTER-SIS 4.4 governance primitives, strict RFC 8259 JSON, and shared statistical kernels for Study 102D."""
from __future__ import annotations

import hashlib
import json
import math
import pathlib
from typing import Any, Dict, List, Optional, Sequence

import numpy as np
from scipy import stats

GOVERNANCE: Dict[str, Any] = {
    "framework": "ENTER-SIS 4.4",
    "study_suite": "Study 102D vNext (102DvC v7.0, 102DvD v7.0)",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "SILENT_IMPUTATION": False,
    "BAR_INCREMENT": 0,
    "BOT_MISS_ZERO_FORBIDDEN": True,
    "RFC_8259_STRICT_JSON": True,
    "SEED": 10260,
}


def bot_miss(tag: str, reason: str, scope: str = "external_dataset") -> Dict[str, Any]:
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
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, pathlib.Path):
        return str(obj)
    return obj


def write_strict_json(path: pathlib.Path, payload: Any) -> pathlib.Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    text = json.dumps(_sanitize_json(payload), indent=2, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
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


def camera_vif_test(
    t_all: np.ndarray,
    resid_all: np.ndarray,
    idxs: np.ndarray,
    df_resid: int,
) -> Dict[str, Any]:
    n_all = len(t_all)
    m = len(idxs)
    if m < 3 or n_all - m < 10 or df_resid <= 2:
        return {
            "n_genes": int(m),
            "mean_t_in": None,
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

    R = resid_all[idxs, :]
    R = R - R.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(R, axis=1, keepdims=True)
    valid = norms[:, 0] > 1e-12
    if valid.sum() >= 2:
        U = R[valid] / norms[valid]
        s = U.sum(axis=0)
        k = U.shape[0]
        mean_rho = float(np.clip((float(np.dot(s, s)) - k) / (k * (k - 1)), -1.0 / max(k - 1, 1), 0.999))
    else:
        mean_rho = 0.0

    vif = max(1.0, 1.0 + (m - 1) * mean_rho)
    mean_in = float(np.mean(t_in))
    mean_out = float(np.mean(t_out))
    delta = mean_in - mean_out
    ss = float(np.sum((t_in - mean_in) ** 2) + np.sum((t_out - mean_out) ** 2))
    sp2 = ss / max(n_all - 2, 1)
    se = math.sqrt(max(sp2 * (vif / m + 1.0 / m2), 1e-18))
    t_cam = delta / se
    p_cam = float(2.0 * stats.t.sf(abs(t_cam), df=max(df_resid - 1, 2)))
    return {
        "n_genes": int(m),
        "mean_t_in": round(mean_in, 5),
        "delta_t": round(delta, 5),
        "mean_rho": round(mean_rho, 5),
        "vif": round(vif, 5),
        "t_camera": round(float(t_cam), 5),
        "p_camera": float(p_cam),
    }


def dersimonian_laird(betas: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    b = np.asarray(betas, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(b) & np.isfinite(s) & (s > 0)
    b, s = b[ok], s[ok]
    k = len(b)
    if k == 0:
        return {"k": 0, "beta_fe": None, "se_fe": None, "p_fe": None, "beta_re": None, "se_re": None, "p_re": None, "I2": None}
    w = 1.0 / (s ** 2)
    sw = float(np.sum(w))
    b_fe = float(np.sum(w * b) / sw)
    se_fe = math.sqrt(1.0 / sw)
    p_fe = float(2.0 * stats.norm.sf(abs(b_fe / se_fe)))
    if k == 1:
        return {"k": 1, "beta_fe": b_fe, "se_fe": se_fe, "p_fe": p_fe, "beta_re": b_fe, "se_re": se_fe, "p_re": p_fe, "I2": 0.0}
    Q = float(np.sum(w * (b - b_fe) ** 2))
    df = k - 1
    C = sw - float(np.sum(w ** 2)) / sw
    tau2 = max(0.0, (Q - df) / max(C, 1e-18))
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    sw_re = float(np.sum(w_re))
    b_re = float(np.sum(w_re * b) / sw_re)
    se_re = math.sqrt(1.0 / sw_re)
    p_re = float(2.0 * stats.norm.sf(abs(b_re / se_re)))
    return {
        "k": int(k), "beta_fe": b_fe, "se_fe": se_fe, "p_fe": p_fe,
        "beta_re": b_re, "se_re": se_re, "p_re": p_re, "I2": I2,
    }


def load_gmt(path: pathlib.Path) -> Dict[str, List[str]]:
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
