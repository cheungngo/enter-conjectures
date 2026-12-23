"""Live public data fetching, HTML guard, enter-genomics statistics, and 36-module scoring for Suite 110H."""
from __future__ import annotations

import gzip
import json
import re
import subprocess
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats

from enter_core import PValue, adjust_pvalues

from .config import FROZEN_36_MODULES, USER_AGENT, get_cache_dir
from .provenance import InvariantViolation, require


def curl_fetch(url: str, filename: str, *, max_mb: int = 350, timeout: int = 90) -> Path:
    """Download public file via curl -4 with HTML interstitial guard and local caching."""
    cache_dir = get_cache_dir()
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / filename
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fSL", "--retry", "2", "--max-time", str(timeout),
        "--max-filesize", str(max_mb * 1024 * 1024),
        "-A", USER_AGENT, "-o", str(part), url,
    ]
    subprocess.run(cmd, check=True, capture_output=True)
    # HTML guard for non-HTML targets
    if not filename.lower().endswith((".html", ".htm")):
        head = part.read_bytes()[:256].lstrip().lower()
        if head.startswith(b"<!doctype html") or head.startswith(b"<html"):
            part.unlink(missing_ok=True)
            raise InvariantViolation(f"HTML interstitial received for {filename} from {url}")
    part.replace(dest)
    return dest


def curl_json(url: str, *, timeout: int = 30) -> Any:
    cmd = ["curl", "-4", "-fSL", "--retry", "2", "--max-time", str(timeout), "-A", USER_AGENT, url]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return json.loads(res.stdout)


def curl_post_json(url: str, payload: dict[str, Any], *, timeout: int = 30) -> Any:
    cmd = [
        "curl", "-4", "-fSL", "--retry", "2", "--max-time", str(timeout),
        "-H", "Content-Type: application/json",
        "-A", USER_AGENT, "-d", json.dumps(payload), url,
    ]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return json.loads(res.stdout)


def curl_head_status(url: str, *, timeout: int = 12) -> tuple[bool, str]:
    cmd = [
        "curl", "-4", "-sI", "-L", "--max-time", str(timeout),
        "-A", USER_AGENT, "-o", "/dev/null", "-w", "%{http_code}", url,
    ]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 5)
        code = res.stdout.strip()
        return code in {"200", "206", "301", "302"}, code or "ERR"
    except Exception:
        return False, "TIMEOUT"


def bh_fdr(pvalues: Sequence[float]) -> list[float]:
    """Benjamini-Hochberg FDR via cheungngo/enter-genomics enter_core."""
    arr = [float(np.clip(p if np.isfinite(p) else 1.0, 1e-300, 1.0)) for p in pvalues]
    if not arr:
        return []
    pobjs = [PValue(float(np.log(p))) for p in arr]
    adj = adjust_pvalues(pobjs).value.adjusted
    return [float(float(np.exp(x.logp)) if hasattr(x, "logp") else float(x)) for x in adj]


def tost_equivalence(diff: float, se: float, df: float, margin: float) -> float:
    """Two One-Sided Tests (TOST) p-value for |diff| < margin."""
    if not (np.isfinite(diff) and np.isfinite(se) and se > 1e-12 and df > 0):
        return 1.0
    t_lo = (diff + margin) / se
    t_hi = (margin - diff) / se
    p_lo = float(stats.t.sf(t_lo, df))
    p_hi = float(stats.t.sf(t_hi, df))
    return float(np.clip(max(p_lo, p_hi), 1e-300, 1.0))


def welch_contrast(x: np.ndarray, y: np.ndarray, *, tost_margin: float = 0.25) -> dict[str, Any]:
    """Donor/replicate-level Welch t-test with 95% CI, Hedge's g, and TOST equivalence."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    nx, ny = len(x), len(y)
    if nx < 2 or ny < 2:
        return {
            "n_treat": nx, "n_ctrl": ny, "diff": None, "se": None,
            "ci95_lo": None, "ci95_hi": None, "hedges_g": None,
            "t_stat": None, "p_value": None, "p_tost": None,
        }
    mx, my = float(np.mean(x)), float(np.mean(y))
    vx, vy = float(np.var(x, ddof=1)), float(np.var(y, ddof=1))
    diff = mx - my
    se = float(np.sqrt(vx / nx + vy / ny))
    if se < 1e-12:
        return {
            "n_treat": nx, "n_ctrl": ny, "diff": round(diff, 5), "se": 0.0,
            "ci95_lo": round(diff, 5), "ci95_hi": round(diff, 5), "hedges_g": 0.0,
            "t_stat": 0.0, "p_value": 1.0, "p_tost": 0.0 if abs(diff) < tost_margin else 1.0,
        }
    num = (vx / nx + vy / ny) ** 2
    den = (vx / nx) ** 2 / max(nx - 1, 1) + (vy / ny) ** 2 / max(ny - 1, 1)
    df = max(float(num / den) if den > 1e-18 else float(nx + ny - 2), 1.0)
    t_stat = diff / se
    p_val = float(np.clip(2.0 * stats.t.sf(abs(t_stat), df), 1e-300, 1.0))
    t_crit = float(stats.t.ppf(0.975, df))
    sp = float(np.sqrt(((nx - 1) * vx + (ny - 1) * vy) / max(nx + ny - 2, 1)))
    j = 1.0 - 3.0 / max(4.0 * (nx + ny) - 9.0, 1.0)
    g = float((diff / sp) * j) if sp > 1e-12 else 0.0
    p_tost = tost_equivalence(diff, se, df, tost_margin)
    return {
        "n_treat": nx, "n_ctrl": ny,
        "mean_treat": round(mx, 5), "mean_ctrl": round(my, 5),
        "diff": round(diff, 5), "se": round(se, 5),
        "ci95_lo": round(diff - t_crit * se, 5), "ci95_hi": round(diff + t_crit * se, 5),
        "hedges_g": round(g, 4), "t_stat": round(t_stat, 4),
        "p_value": p_val, "p_tost": p_tost,
    }


def score_36_modules_from_effects(gene_effects: dict[str, float]) -> pd.DataFrame:
    """Score all 36 frozen modules (ALS01-ALS20 + H01-H16) against genome-wide background."""
    bg = np.array([v for v in gene_effects.values() if np.isfinite(v)], dtype=float)
    bg_mu = float(np.mean(bg)) if len(bg) else 0.0
    bg_sd = float(np.std(bg, ddof=1)) if len(bg) > 1 else 1.0
    rows = []
    pvals = []
    for mid, meta in FROZEN_36_MODULES.items():
        vals = [gene_effects[g.upper()] for g in meta["genes"] if g.upper() in gene_effects and np.isfinite(gene_effects[g.upper()])]
        n_hit = len(vals)
        if n_hit >= 2 and bg_sd > 1e-12:
            m_mean = float(np.mean(vals))
            z = float((m_mean - bg_mu) / (bg_sd / np.sqrt(n_hit)))
            p = float(np.clip(2.0 * stats.norm.sf(abs(z)), 1e-300, 1.0))
        else:
            m_mean = float(np.mean(vals)) if n_hit == 1 else 0.0
            z = 0.0
            p = 1.0
        rows.append({
            "module_id": mid, "name": meta["name"], "source": meta["source"],
            "n_genes_total": len(meta["genes"]), "n_genes_detected": n_hit,
            "mean_effect": round(m_mean, 5), "z_score": round(z, 4), "p_value": p,
        })
        pvals.append(p)
    qvals = bh_fdr(pvals)
    for r, q in zip(rows, qvals):
        r["q_value"] = q
    return pd.DataFrame(rows)


def parse_geo_soft_gz(path: Path) -> dict[str, Any]:
    """Lightweight GEO SOFT.gz parser returning series metadata and per-sample characteristics."""
    samples: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    series_title = ""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("!Series_title = "):
                series_title = line.split(" = ", 1)[1]
            elif line.startswith("^SAMPLE = "):
                if cur is not None:
                    samples.append(cur)
                cur = {"gsm": line.split(" = ", 1)[1].strip(), "title": "", "characteristics": {}, "suppl": []}
            elif cur is not None:
                if line.startswith("!Sample_title = "):
                    cur["title"] = line.split(" = ", 1)[1].strip()
                elif line.startswith("!Sample_characteristics_ch1 = "):
                    kv = line.split(" = ", 1)[1]
                    if ":" in kv:
                        k, v = kv.split(":", 1)
                        cur["characteristics"][k.strip().lower()] = v.strip()
                    else:
                        cur["characteristics"][f"raw_{len(cur['characteristics'])}"] = kv.strip()
                elif line.startswith("!Sample_supplementary_file"):
                    cur["suppl"].append(line.split(" = ", 1)[1].strip())
    if cur is not None:
        samples.append(cur)
    return {"series_title": series_title, "n_samples": len(samples), "samples": samples}
