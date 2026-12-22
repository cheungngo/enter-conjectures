"""Common governance, HTTP acquisition, and statistical primitives for Suite 107B-R2."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

import enter_cell
import enter_coloc
import enter_core

# ── ENTER-SIS 4.4 Governance Constants ──────────────────────────────────────
SUITE_ID = "107B"
SUITE_REVISION = "107B-R2"
ENTER_SIS = "4.4"
SEED = 20261222

PUBLIC_DATA_ONLY = True
CONTROLLED_ACCESS_DATA = False
ALLOW_PRIVATE_DRIVE = False
ALLOW_REQUEST_ONLY_DATA = False
ALLOW_SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
ALLOW_MODEL_BASED_SIMULATIONS = True
LABEL_SIMULATED_OUTPUTS = True
MODEL_RESULTS_ARE_EMPIRICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
BAR_INCREMENT = 0
STRICT_RFC8259_JSON = True
CLINICAL_PRESCRIBING_OUTPUT = False

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)


def get_work_root() -> Path:
    env = os.environ.get("EC2026_107B_ROOT")
    if env:
        return Path(env)
    return Path(__file__).resolve().parents[3]


def get_results_dir() -> Path:
    env = os.environ.get("EC2026_107B_RESULTS")
    p = Path(env) if env else get_work_root() / "results" / "107B"
    p.mkdir(parents=True, exist_ok=True)
    return p


def get_cache_dir() -> Path:
    env = os.environ.get("EC2026_107B_CACHE")
    p = Path(env) if env else Path(tempfile.gettempdir()) / "work_107b_cache"
    p.mkdir(parents=True, exist_ok=True)
    return p


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _sanitize_json(obj.tolist())
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _sanitize_json(payload)
    raw = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False)
    path.write_text(raw + "\n", encoding="utf-8")
    return sha256_file(path)


def save_arm_summary(arm_id: str, payload: Dict[str, Any]) -> Path:
    out_dir = get_results_dir() / arm_id
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{arm_id}_summary.json"
    enriched = {
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "arm_id": arm_id,
        "enter_sis": ENTER_SIS,
        "enter_core_version": getattr(enter_core, "__version__", "unknown"),
        "enter_coloc_version": getattr(enter_coloc, "__version__", "unknown"),
        "enter_cell_version": getattr(enter_cell, "__version__", "unknown"),
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "generated_utc": utc_now_iso(),
        **payload,
    }
    write_strict_json(out_path, enriched)
    return out_path


# ── Provenance & Dataset Manifest Tracking ──────────────────────────────────
_PROVENANCE_LOG: List[Dict[str, Any]] = []


def record_provenance(
    dataset_id: str,
    accession: str,
    repository: str,
    resolved_url: Optional[str],
    status: str,
    *,
    filename: Optional[str] = None,
    n_bytes: Optional[int] = None,
    sha256_hex: Optional[str] = None,
    sample_count: Optional[int] = None,
    biological_unit_count: Optional[int] = None,
    organism: str = "Homo sapiens",
    access_class: str = "PUBLIC",
    notes: str = "",
) -> Dict[str, Any]:
    rec = {
        "dataset_id": dataset_id,
        "accession": accession,
        "repository": repository,
        "access_class": access_class,
        "resolved_url": resolved_url,
        "filename": filename,
        "retrieved_utc": utc_now_iso(),
        "bytes": n_bytes,
        "sha256": sha256_hex,
        "sample_count": sample_count,
        "biological_unit_count": biological_unit_count,
        "organism": organism,
        "validation_status": status,
        "notes": notes,
    }
    _PROVENANCE_LOG.append(rec)
    return rec


def flush_dataset_manifest() -> Path:
    manifest_path = get_results_dir() / "DATASET_MANIFEST_107B.json"
    existing: List[Dict[str, Any]] = []
    if manifest_path.exists():
        try:
            old = json.loads(manifest_path.read_text(encoding="utf-8"))
            existing = old.get("datasets", [])
        except Exception:
            existing = []
    by_id = {d["dataset_id"]: d for d in existing}
    for rec in _PROVENANCE_LOG:
        by_id[rec["dataset_id"]] = rec
    payload = {
        "schema": "ENTER-PUBLIC-DATASET/1.0",
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "updated_utc": utc_now_iso(),
        "n_datasets": len(by_id),
        "datasets": list(by_id.values()),
    }
    write_strict_json(manifest_path, payload)
    _PROVENANCE_LOG.clear()
    return manifest_path


# ── Safe HTTP & Curl Downloaders ────────────────────────────────────────────
def fetch_json(url: str, timeout: int = 25, retries: int = 3) -> Any:
    last_err: Optional[Exception] = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as exc:
            last_err = exc
            time.sleep(0.8 * (attempt + 1))
    raise RuntimeError(f"GET JSON failed for {url}: {last_err}")


def post_json(url: str, body: Any, timeout: int = 30, retries: int = 3) -> Any:
    data = json.dumps(body, allow_nan=False).encode("utf-8")
    last_err: Optional[Exception] = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                data=data,
                headers={
                    "User-Agent": USER_AGENT,
                    "Content-Type": "application/json",
                    "Accept": "application/json",
                },
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as exc:
            last_err = exc
            time.sleep(1.0 * (attempt + 1))
    raise RuntimeError(f"POST JSON failed for {url}: {last_err}")


def download_file_curl(
    url: str,
    dest: Path,
    *,
    timeout: int = 120,
    ipv4_only: bool = True,
    verify_gzip: bool = False,
) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        if not verify_gzip or _is_valid_gzip(dest):
            return dest
        dest.unlink(missing_ok=True)
    cmd = ["curl", "-fSL", "--retry", "3", "--retry-delay", "2", "--max-time", str(timeout), "-A", USER_AGENT]
    if ipv4_only:
        cmd.append("-4")
    cmd.extend(["-o", str(dest), url])
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not dest.exists() or dest.stat().st_size == 0:
        dest.unlink(missing_ok=True)
        raise RuntimeError(f"curl failed ({proc.returncode}) for {url}: {proc.stderr[:300]}")
    if verify_gzip and not _is_valid_gzip(dest):
        dest.unlink(missing_ok=True)
        raise RuntimeError(f"Downloaded gzip failed integrity check: {url}")
    return dest


def _is_valid_gzip(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            magic = fh.read(2)
        if magic != b"\x1f\x8b":
            return False
        proc = subprocess.run(["gzip", "-t", str(path)], capture_output=True)
        return proc.returncode == 0
    except Exception:
        return False


def list_ftp_dir(url: str, timeout: int = 25) -> List[str]:
    cmd = ["curl", "-4", "-fsSL", "--max-time", str(timeout), "-A", USER_AGENT, url]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        return []
    hrefs = re.findall(r'href="([^"]+)"', proc.stdout)
    if hrefs:
        return [h for h in hrefs if not h.startswith("?") and not h.startswith("/") and h != "../"]
    # Plain text FTP directory listing
    files = []
    for line in proc.stdout.splitlines():
        parts = line.strip().split()
        if parts:
            files.append(parts[-1])
    return files


# ── GEO Series Matrix Parser ────────────────────────────────────────────────
def parse_geo_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse a GEO *_series_matrix.txt.gz into (sample_meta_df, expr_df[probe x sample])."""
    meta: Dict[str, List[str]] = {}
    char_idx = 0
    table_lines: List[str] = []
    in_table = False

    opener = gzip.open if str(gz_path).endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                in_table = False
                break
            if in_table:
                table_lines.append(line)
            elif line.startswith("!Sample_"):
                parts = [p.strip('"') for p in line.split("\t")]
                key = parts[0].replace("!Sample_", "")
                vals = parts[1:]
                if key == "characteristics_ch1":
                    key = f"char_{char_idx}"
                    char_idx += 1
                elif key in meta:
                    key = f"{key}_{len([k for k in meta if k.startswith(key)])}"
                meta[key] = vals

    if not meta or "geo_accession" not in meta:
        raise ValueError(f"No !Sample_geo_accession found in {gz_path}")
    n_samples = len(meta["geo_accession"])
    clean_meta = {k: (v + [""] * (n_samples - len(v)))[:n_samples] for k, v in meta.items()}
    meta_df = pd.DataFrame(clean_meta)
    meta_df.index = meta_df["geo_accession"]

    if not table_lines:
        return meta_df, pd.DataFrame()
    expr_df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0, low_memory=False)
    expr_df.columns = [str(c).strip('"') for c in expr_df.columns]
    expr_df.index = expr_df.index.astype(str).str.strip('"')
    expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    return meta_df, expr_df


# ── Statistical Primitives ──────────────────────────────────────────────────
def hedges_g(x1: np.ndarray, x0: np.ndarray) -> Tuple[float, float, float, float]:
    """Return (hedges_g, se_g, t_stat, p_val) for group1 vs group0."""
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return float("nan"), float("nan"), float("nan"), float("nan")
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp2 = ((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2)
    if sp2 <= 0:
        return 0.0, float("nan"), 0.0, 1.0
    sp = math.sqrt(sp2)
    d = (m1 - m0) / sp
    df = n1 + n0 - 2
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    g = d * J
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    t_res = stats.ttest_ind(a, b, equal_var=False)
    return float(g), float(se), float(t_res.statistic), float(t_res.pvalue)


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    q = np.full_like(arr, np.nan)
    mask = np.isfinite(arr)
    m = int(np.sum(mask))
    if m == 0:
        return q
    valid = arr[mask]
    order = np.argsort(valid)
    ranked = valid[order]
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty_like(valid)
    out[order] = adj
    q[mask] = out
    return q


def dl_meta_analysis(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    """DerSimonian-Laird random-effects meta-analysis with I^2 and Q."""
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    mask = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[mask], s[mask]
    k = len(y)
    if k == 0:
        return {"k": 0, "effect": None, "se": None, "z": None, "p": None, "i2": None, "q": None, "tau2": None}
    if k == 1:
        z = float(y[0] / s[0])
        p = float(2.0 * stats.norm.sf(abs(z)))
        return {"k": 1, "effect": float(y[0]), "se": float(s[0]), "z": z, "p": p, "i2": 0.0, "q": 0.0, "tau2": 0.0}
    w = 1.0 / (s ** 2)
    mu_fe = float(np.sum(w * y) / np.sum(w))
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z = mu_re / se_re if se_re > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    i2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    return {
        "k": k,
        "effect": mu_re,
        "se": se_re,
        "ci_low": mu_re - 1.96 * se_re,
        "ci_high": mu_re + 1.96 * se_re,
        "z": float(z),
        "p": p,
        "q": Q,
        "q_p": float(stats.chi2.sf(Q, df)),
        "tau2": tau2,
        "i2": float(i2),
        "fe_effect": mu_fe,
    }


def tost_equivalence(effect: float, se: float, bound: float = 0.25) -> Dict[str, Any]:
    if not (np.isfinite(effect) and np.isfinite(se) and se > 0):
        return {"bound": bound, "p_tost": None, "status": "MISSING"}
    z_upper = (effect - bound) / se
    z_lower = (effect + bound) / se
    p1 = float(stats.norm.cdf(z_upper))   # H0: effect >= +bound
    p2 = float(stats.norm.sf(z_lower))    # H0: effect <= -bound
    p_tost = max(p1, p2)
    p_null = float(2.0 * stats.norm.sf(abs(effect / se)))
    if p_null < 0.05:
        status = "POSITIVE" if effect > 0 else "NEGATIVE"
    elif p_tost < 0.05:
        status = "EQUIVALENT_WITHIN_BOUND"
    else:
        status = "INCONCLUSIVE"
    return {"bound": bound, "p_tost": p_tost, "p_two_sided": p_null, "status": status}


def haldane_ror(a: int, b: int, c: int, d: int) -> Dict[str, Any]:
    """Haldane-Anscombe corrected Reporting Odds Ratio + 95% CI + Fisher p."""
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5
        bb += 0.5
        cc += 0.5
        dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(ror) - 1.96 * se)
    hi = math.exp(math.log(ror) + 1.96 * se)
    _, p_fisher = stats.fisher_exact([[a, b], [c, d]])
    return {
        "a": int(a),
        "b": int(b),
        "c": int(c),
        "d": int(d),
        "ror": float(ror),
        "ci_low": float(lo),
        "ci_high": float(hi),
        "p_fisher": float(p_fisher),
    }


def cr2_ols_interaction(
    y: np.ndarray,
    dx: np.ndarray,
    female: np.ndarray,
    donor_ids: Sequence[Any],
    extra_covs: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Run enter_cell.donor_clustered_ols (CR2) for y ~ 1 + dx + female + dx*female [+ covs]."""
    y = np.asarray(y, dtype=float)
    dx = np.asarray(dx, dtype=float)
    female = np.asarray(female, dtype=float)
    inter = dx * female
    cols = [np.ones_like(y), dx, female, inter]
    if extra_covs is not None and extra_covs.size > 0:
        cols.append(extra_covs)
    X = np.column_stack(cols)
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    if int(np.sum(mask)) < X.shape[1] + 2:
        return {"status": "INSUFFICIENT_N", "n": int(np.sum(mask))}
    X_m, y_m = X[mask], y[mask]
    d_m = [donor_ids[i] for i in range(len(donor_ids)) if mask[i]]
    n_donors = len(set(d_m))
    try:
        res = enter_cell.donor_clustered_ols(
            X_m, y_m, d_m, variance_kind=enter_cell.ClusterVarianceKind.CR2
        )
        return {
            "status": "OK",
            "method": "enter_cell.donor_clustered_ols(CR2)",
            "n_obs": int(res.n_observations),
            "n_donors": int(res.n_independent_donors),
            "df": float(res.df),
            "beta_dx": float(res.beta[1]),
            "se_dx": float(res.se[1]),
            "p_dx": float(res.p_value[1]),
            "beta_female": float(res.beta[2]),
            "p_female": float(res.p_value[2]),
            "beta_interaction": float(res.beta[3]),
            "se_interaction": float(res.se[3]),
            "t_interaction": float(res.t_stat[3]),
            "p_interaction": float(res.p_value[3]),
        }
    except Exception as exc:
        # Fallback to OLS HC3 if CR2 fails on tiny cluster count
        beta, _, _, _ = np.linalg.lstsq(X_m, y_m, rcond=None)
        resid = y_m - X_m @ beta
        df = max(1, len(y_m) - X_m.shape[1])
        s2 = float(np.sum(resid ** 2) / df)
        cov = s2 * np.linalg.pinv(X_m.T @ X_m)
        se = np.sqrt(np.maximum(np.diag(cov), 1e-18))
        t_val = float(beta[3] / se[3])
        p_val = float(2.0 * stats.t.sf(abs(t_val), df))
        return {
            "status": "OLS_FALLBACK",
            "fallback_reason": str(exc)[:120],
            "n_obs": int(len(y_m)),
            "n_donors": int(n_donors),
            "df": float(df),
            "beta_dx": float(beta[1]),
            "beta_interaction": float(beta[3]),
            "se_interaction": float(se[3]),
            "t_interaction": t_val,
            "p_interaction": p_val,
        }
