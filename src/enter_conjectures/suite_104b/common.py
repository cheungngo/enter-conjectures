"""Shared HTTP, hashing, strict JSON, ENTER-SIS 4.4 witness, bot_MISS ledger, and statistical utilities."""
from __future__ import annotations

import datetime
import gzip
import hashlib
import json
import math
import platform
import time
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

from . import config


def ensure_dirs() -> None:
    for d in (config.CACHE_DIR, config.RESULTS_DIR, config.FIGURES_DIR):
        d.mkdir(parents=True, exist_ok=True)


def utc_now_iso() -> str:
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _clean_for_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _clean_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean_for_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return val
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    """Write RFC-8259 strict JSON (allow_nan=False) and return SHA-256."""
    path.parent.mkdir(parents=True, exist_ok=True)
    cleaned = _clean_for_json(payload)
    text = json.dumps(cleaned, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return sha256_file(path)


def emit_witness(study_id: str, output_dir: Path, inputs: Sequence[str], outputs: Sequence[Path], status: str = "COMPLETED", notes: str = "") -> Path:
    witness = {
        "schema": config.WITNESS_SCHEMA,
        "programme": config.PROGRAMME,
        "suite": config.SUITE_ID,
        "suite_version": config.SUITE_VERSION,
        "governance": config.GOVERNANCE,
        "study_id": study_id,
        "timestamp_utc": utc_now_iso(),
        "status": status,
        "locks": {
            "PUBLIC_DATA_ONLY": config.PUBLIC_DATA_ONLY,
            "MISSING_AS_ZERO": config.MISSING_AS_ZERO,
            "BAR_INCREMENT": config.BAR_INCREMENT,
            "DONOR_LEVEL_INFERENCE": config.DONOR_LEVEL_INFERENCE,
            "COMPARTMENT_QUARANTINE": config.COMPARTMENT_QUARANTINE,
            "STRICT_RFC8259_JSON": config.STRICT_RFC8259_JSON,
        },
        "runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "inputs": list(inputs),
        "outputs": [
            {"file": p.name, "bytes": p.stat().st_size, "sha256": sha256_file(p)}
            for p in outputs
            if p.exists()
        ],
        "notes": notes,
    }
    wpath = output_dir / f"{study_id}_EXECUTION_WITNESS.json"
    write_strict_json(wpath, witness)
    return wpath


def http_session() -> requests.Session:
    s = requests.Session()
    s.headers.update({"User-Agent": config.USER_AGENT})
    return s


def fetch_json(url: str, params: Optional[Dict[str, Any]] = None, timeout: int = 30, retries: int = 2) -> Tuple[Optional[Any], int, str]:
    sess = http_session()
    last_err = ""
    for attempt in range(retries + 1):
        try:
            r = sess.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r.json(), 200, r.url
            last_err = f"HTTP_{r.status_code}"
        except Exception as exc:
            last_err = str(exc)[:180]
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None, 0, last_err


def post_json(url: str, payload: Dict[str, Any], timeout: int = 30, retries: int = 2) -> Tuple[Optional[Any], int, str]:
    sess = http_session()
    last_err = ""
    for attempt in range(retries + 1):
        try:
            r = sess.post(url, json=payload, timeout=timeout)
            if r.status_code == 200:
                return r.json(), 200, r.url
            last_err = f"HTTP_{r.status_code}"
        except Exception as exc:
            last_err = str(exc)[:180]
        if attempt < retries:
            time.sleep(0.8 * (attempt + 1))
    return None, 0, last_err


def download_file(url: str, dest: Path, timeout: int = 60, max_bytes: int = 80 * 1024 * 1024) -> Dict[str, Any]:
    """Download public file with HTML-error rejection and SHA-256 verification."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 128:
        return {
            "ok": True,
            "cached": True,
            "http_status": 200,
            "resolved_url": url,
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "sentinel": None,
        }
    sess = http_session()
    try:
        with sess.get(url, stream=True, timeout=timeout, allow_redirects=True) as r:
            status = r.status_code
            resolved = r.url
            if status != 200:
                return {
                    "ok": False,
                    "cached": False,
                    "http_status": status,
                    "resolved_url": resolved,
                    "bytes": 0,
                    "sha256": None,
                    "sentinel": "bot_MISS[HTTP_ERROR]",
                }
            ctype = (r.headers.get("Content-Type") or "").lower()
            total = 0
            first_chunk = b""
            tmp = dest.with_suffix(dest.suffix + ".part")
            with tmp.open("wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 16):
                    if not chunk:
                        continue
                    if not first_chunk:
                        first_chunk = chunk[:512]
                    total += len(chunk)
                    if total > max_bytes:
                        tmp.unlink(missing_ok=True)
                        return {
                            "ok": False,
                            "cached": False,
                            "http_status": status,
                            "resolved_url": resolved,
                            "bytes": total,
                            "sha256": None,
                            "sentinel": "bot_MISS[EXCEEDS_LOCAL_CACHE_BUDGET]",
                        }
                    f.write(chunk)
            # Reject HTML error pages disguised as 200 OK
            low_head = first_chunk.lstrip()[:64].lower()
            if (b"<!doctype html" in low_head or b"<html" in low_head) and not dest.name.endswith(".html"):
                tmp.unlink(missing_ok=True)
                return {
                    "ok": False,
                    "cached": False,
                    "http_status": status,
                    "resolved_url": resolved,
                    "bytes": 0,
                    "sha256": None,
                    "sentinel": "bot_MISS[HTML_ERROR_DOCUMENT]",
                }
            tmp.replace(dest)
            return {
                "ok": True,
                "cached": False,
                "http_status": status,
                "resolved_url": resolved,
                "bytes": dest.stat().st_size,
                "sha256": sha256_file(dest),
                "content_type": ctype,
                "sentinel": None,
            }
    except requests.Timeout:
        return {
            "ok": False,
            "cached": False,
            "http_status": 0,
            "resolved_url": url,
            "bytes": 0,
            "sha256": None,
            "sentinel": "bot_MISS[TIMEOUT]",
        }
    except Exception:
        return {
            "ok": False,
            "cached": False,
            "http_status": 0,
            "resolved_url": url,
            "bytes": 0,
            "sha256": None,
            "sentinel": "bot_MISS[HTTP_ERROR]",
        }


def head_or_probe_url(url: str, timeout: int = 20) -> Dict[str, Any]:
    sess = http_session()
    try:
        r = sess.head(url, timeout=timeout, allow_redirects=True)
        if r.status_code >= 400:
            r = sess.get(url, timeout=timeout, stream=True, allow_redirects=True)
            r.close()
        return {
            "http_status": r.status_code,
            "resolved_url": r.url,
            "content_length": int(r.headers.get("Content-Length", "0") or 0),
            "content_type": r.headers.get("Content-Type", ""),
        }
    except requests.Timeout:
        return {"http_status": 0, "resolved_url": url, "content_length": 0, "content_type": "timeout"}
    except Exception as exc:
        return {"http_status": 0, "resolved_url": url, "content_length": 0, "content_type": str(exc)[:80]}


class BotMissLedger:
    """Append-only ledger of typed bot_MISS[...] sentinels."""

    def __init__(self, path: Optional[Path] = None) -> None:
        self.path = path or (config.RESULTS_DIR / "104B_BOT_MISS_LEDGER.csv")
        self.rows: List[Dict[str, Any]] = []
        if self.path.exists():
            try:
                df = pd.read_csv(self.path)
                self.rows = df.to_dict(orient="records")
            except Exception:
                self.rows = []

    def record(self, study_id: str, resource: str, sentinel: str, compartment: str, reason: str) -> None:
        key = (study_id, resource, sentinel)
        for existing in self.rows:
            if (existing.get("study_id"), existing.get("resource"), existing.get("sentinel")) == key:
                return
        self.rows.append({
            "study_id": study_id,
            "resource": resource,
            "sentinel": sentinel,
            "compartment": compartment,
            "reason": reason,
            "recorded_utc": utc_now_iso(),
        })

    def save(self) -> Path:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        df = pd.DataFrame(
            self.rows,
            columns=["study_id", "resource", "sentinel", "compartment", "reason", "recorded_utc"],
        )
        df.to_csv(self.path, index=False)
        return self.path


# ---------------------------------------------------------------------------
# Donor-level statistical primitives
# ---------------------------------------------------------------------------

def bh_fdr(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    arr = np.array([np.nan if p is None else float(p) for p in pvals], dtype=float)
    valid = np.isfinite(arr)
    out = np.full(len(arr), np.nan, dtype=float)
    n = int(valid.sum())
    if n == 0:
        return [None] * len(pvals)
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * n / np.arange(1, n + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    inv = np.empty_like(q)
    inv[order] = q
    out[valid] = inv
    return [None if not np.isfinite(x) else float(x) for x in out]


def hedges_g_welch(case: np.ndarray, ctrl: np.ndarray) -> Dict[str, Any]:
    """Unpaired donor-level Hedges' g with Welch t-test and 95% CI."""
    x = np.asarray(case, dtype=float)
    y = np.asarray(ctrl, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    n1, n2 = len(x), len(y)
    if n1 < 3 or n2 < 3:
        return {"n_case": n1, "n_ctrl": n2, "g": None, "se": None, "ci_lo": None, "ci_hi": None, "t": None, "p": None}
    m1, m2 = float(np.mean(x)), float(np.mean(y))
    v1, v2 = float(np.var(x, ddof=1)), float(np.var(y, ddof=1))
    sp = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / max(n1 + n2 - 2, 1))
    if sp <= 1e-12:
        return {"n_case": n1, "n_ctrl": n2, "g": 0.0, "se": None, "ci_lo": None, "ci_hi": None, "t": 0.0, "p": 1.0}
    d = (m1 - m2) / sp
    j = 1.0 - 3.0 / max(4 * (n1 + n2 - 2) - 1, 1)
    g = d * j
    se = math.sqrt((n1 + n2) / (n1 * n2) + (g * g) / (2.0 * (n1 + n2)))
    t_res = stats.ttest_ind(x, y, equal_var=False)
    return {
        "n_case": n1,
        "n_ctrl": n2,
        "mean_case": m1,
        "mean_ctrl": m2,
        "g": float(g),
        "se": float(se),
        "ci_lo": float(g - 1.96 * se),
        "ci_hi": float(g + 1.96 * se),
        "t": float(t_res.statistic),
        "p": float(t_res.pvalue),
    }


def paired_effect_tost(post: np.ndarray, pre: np.ndarray, eq_margin_dz: float = 0.35) -> Dict[str, Any]:
    """Paired donor-level Cohen's dz, paired t-test, Wilcoxon, and TOST equivalence."""
    a = np.asarray(post, dtype=float)
    b = np.asarray(pre, dtype=float)
    mask = np.isfinite(a) & np.isfinite(b)
    diff = a[mask] - b[mask]
    n = len(diff)
    if n < 4:
        return {"n_pairs": n, "dz": None, "se": None, "ci_lo": None, "ci_hi": None, "p_paired": None, "p_tost": None, "equivalent": False}
    md = float(np.mean(diff))
    sd = float(np.std(diff, ddof=1))
    if sd <= 1e-12:
        return {"n_pairs": n, "dz": 0.0, "se": 0.0, "ci_lo": 0.0, "ci_hi": 0.0, "p_paired": 1.0, "p_tost": 0.0, "equivalent": True}
    dz = md / sd
    se = math.sqrt(1.0 / n + (dz * dz) / (2.0 * n))
    t_stat, p_val = stats.ttest_1samp(diff, 0.0)
    # TOST on standardized margin +/- eq_margin_dz * sd
    margin_raw = eq_margin_dz * sd
    se_mean = sd / math.sqrt(n)
    t_lo = (md - (-margin_raw)) / se_mean
    t_hi = (md - margin_raw) / se_mean
    p_lo = float(1.0 - stats.t.cdf(t_lo, df=n - 1))
    p_hi = float(stats.t.cdf(t_hi, df=n - 1))
    p_tost = max(p_lo, p_hi)
    try:
        _, p_wilcox = stats.wilcoxon(diff)
        p_wilcox = float(p_wilcox)
    except Exception:
        p_wilcox = None
    return {
        "n_pairs": n,
        "mean_diff": md,
        "sd_diff": sd,
        "dz": float(dz),
        "se": float(se),
        "ci_lo": float(dz - 1.96 * se),
        "ci_hi": float(dz + 1.96 * se),
        "t": float(t_stat),
        "p_paired": float(p_val),
        "p_wilcoxon": p_wilcox,
        "eq_margin_dz": eq_margin_dz,
        "p_tost": float(p_tost),
        "equivalent": bool(p_tost < 0.05),
    }


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[ok], s[ok]
    k = len(y)
    if k == 0:
        return {"k": 0, "re_effect": None, "re_se": None, "ci_lo": None, "ci_hi": None, "p": None, "Q": None, "I2": None, "tau2": None}
    if k == 1:
        z = y[0] / s[0]
        return {"k": 1, "re_effect": float(y[0]), "re_se": float(s[0]), "ci_lo": float(y[0] - 1.96 * s[0]), "ci_hi": float(y[0] + 1.96 * s[0]), "p": float(2 * stats.norm.sf(abs(z))), "Q": 0.0, "I2": 0.0, "tau2": 0.0}
    w = 1.0 / (s * s)
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    C = float(np.sum(w) - np.sum(w * w) / np.sum(w))
    tau2 = max(0.0, (Q - df) / max(C, 1e-12))
    w_re = 1.0 / (s * s + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z = mu_re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    return {
        "k": k,
        "re_effect": mu_re,
        "re_se": se_re,
        "ci_lo": float(mu_re - 1.96 * se_re),
        "ci_hi": float(mu_re + 1.96 * se_re),
        "z": float(z),
        "p": p,
        "Q": Q,
        "I2": float(I2),
        "tau2": float(tau2),
    }


def spearman_with_ci(x: np.ndarray, y: np.ndarray) -> Dict[str, Any]:
    a = np.asarray(x, dtype=float)
    b = np.asarray(y, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    n = len(a)
    if n < 5 or np.std(a) <= 1e-12 or np.std(b) <= 1e-12:
        return {"n": n, "rho": None, "p": None, "ci_lo": None, "ci_hi": None}
    rho, p = stats.spearmanr(a, b)
    rho = float(rho)
    r_clip = max(min(rho, 0.9999), -0.9999)
    z = math.atanh(r_clip)
    se = 1.0 / math.sqrt(max(n - 3, 1))
    return {
        "n": n,
        "rho": rho,
        "p": float(p),
        "ci_lo": float(math.tanh(z - 1.96 * se)),
        "ci_hi": float(math.tanh(z + 1.96 * se)),
    }


def partial_ols_effect(y: np.ndarray, x_binary_or_cont: np.ndarray, covariates: Optional[np.ndarray] = None) -> Dict[str, Any]:
    """OLS effect of x on y adjusting for covariates (handles standardized continuous or binary x)."""
    y = np.asarray(y, dtype=float)
    x = np.asarray(x_binary_or_cont, dtype=float)
    if covariates is None:
        X = np.column_stack([np.ones(len(y)), x])
    else:
        C = np.asarray(covariates, dtype=float)
        if C.ndim == 1:
            C = C[:, None]
        X = np.column_stack([np.ones(len(y)), x, C])
    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y_c, X_c = y[ok], X[ok]
    n, p_dim = X_c.shape
    if n <= p_dim + 2 or np.std(X_c[:, 1]) <= 1e-12:
        return {"n": n, "beta": None, "se": None, "t": None, "p": None}
    beta, _, _, _ = np.linalg.lstsq(X_c, y_c, rcond=None)
    resid = y_c - X_c @ beta
    s2 = float(np.sum(resid ** 2) / max(n - p_dim, 1))
    cov = s2 * np.linalg.pinv(X_c.T @ X_c)
    se = math.sqrt(max(float(cov[1, 1]), 1e-18))
    t_stat = float(beta[1] / se)
    p_val = float(2.0 * stats.t.sf(abs(t_stat), df=max(n - p_dim, 1)))
    return {"n": n, "beta": float(beta[1]), "se": se, "t": t_stat, "p": p_val}


def module_score_z(expr_df: pd.DataFrame, genes: Sequence[str], ref_mask: Optional[np.ndarray] = None) -> Tuple[pd.Series, List[str]]:
    """Compute frozen gene-set z-score across samples (genes x samples DataFrame).

    If ref_mask is provided, z-standardize each gene using only reference/control samples
    to avoid leakage in frozen scoring.
    """
    present = [g for g in genes if g in expr_df.index]
    if not present:
        return pd.Series(np.nan, index=expr_df.columns), []
    sub = expr_df.loc[present].astype(float)
    if ref_mask is not None and int(np.sum(ref_mask)) >= 3:
        mu = sub.loc[:, ref_mask].mean(axis=1)
        sd = sub.loc[:, ref_mask].std(axis=1, ddof=1).replace(0, np.nan)
    else:
        mu = sub.mean(axis=1)
        sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0, skipna=True), present


def bootstrap_auroc(y_true: np.ndarray, scores: np.ndarray, n_boot: int = 1000, seed: int = 104) -> Dict[str, Any]:
    from sklearn.metrics import average_precision_score, roc_auc_score

    yt = np.asarray(y_true, dtype=int)
    sc = np.asarray(scores, dtype=float)
    ok = np.isfinite(sc)
    yt, sc = yt[ok], sc[ok]
    if len(yt) < 6 or len(np.unique(yt)) < 2:
        return {"n": len(yt), "auroc": None, "ci_lo": None, "ci_hi": None, "pr_auc": None}
    auc = float(roc_auc_score(yt, sc))
    pr = float(average_precision_score(yt, sc))
    rng = np.random.default_rng(seed)
    boots = []
    n = len(yt)
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(yt[idx])) < 2:
            continue
        boots.append(float(roc_auc_score(yt[idx], sc[idx])))
    if len(boots) < 20:
        return {"n": len(yt), "auroc": auc, "ci_lo": None, "ci_hi": None, "pr_auc": pr}
    return {
        "n": len(yt),
        "auroc": auc,
        "ci_lo": float(np.percentile(boots, 2.5)),
        "ci_hi": float(np.percentile(boots, 97.5)),
        "pr_auc": pr,
    }
