"""Core ENTER-SIS 4.4 utilities, HTTP/GEO helpers, statistics, and provenance for Suite 110F-R1."""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import tempfile
import re
import subprocess
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

import enter_cell
import enter_coloc
import enter_core

SUITE_ID = "110F"
SUITE_REVISION = "110F-R1"
ENTER_SIS_VERSION = "4.4"
BAR_INCREMENT = 0
RANDOM_SEED = 1106
USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

_PROVENANCE_RECORDS: Dict[str, Dict[str, Any]] = {}


def get_work_root() -> Path:
    return Path(os.environ.get("SUITE_110F_ROOT", str(Path(__file__).resolve().parents[3])))


def get_results_dir() -> Path:
    d = get_work_root() / "results" / "110F"
    d.mkdir(parents=True, exist_ok=True)
    return d


def get_config_dir() -> Path:
    d = get_work_root() / "configs" / "110F"
    d.mkdir(parents=True, exist_ok=True)
    return d


def get_cache_dir() -> Path:
    d = Path(os.environ.get("SUITE_110F_CACHE", str(Path(tempfile.gettempdir()) / "work_110f_cache")))
    d.mkdir(parents=True, exist_ok=True)
    return d


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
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
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = _sanitize_json(payload)
    txt = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(txt + "\n", encoding="utf-8")
    return sha256_file(path)


def save_arm_summary(arm_id: str, payload: Dict[str, Any]) -> Path:
    out_dir = get_results_dir() / arm_id
    out_dir.mkdir(parents=True, exist_ok=True)
    full = {
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "arm_id": arm_id,
        "enter_sis": ENTER_SIS_VERSION,
        "enter_core_version": enter_core.__version__,
        "enter_coloc_version": enter_coloc.__version__,
        "enter_cell_version": enter_cell.__version__,
        "bar_increment": BAR_INCREMENT,
        "public_data_only": True,
        "synthetic_biological_observations": False,
        "generated_utc": utc_now_iso(),
    }
    full.update(payload)
    p = out_dir / f"{arm_id}_summary.json"
    write_strict_json(p, full)
    return p


def record_provenance(
    dataset_key: str,
    accession: str,
    source: str,
    url: str,
    status: str,
    *,
    filename: str = "",
    n_bytes: int = 0,
    sha256_hex: str = "",
    sample_count: Optional[int] = None,
    donor_count: Optional[int] = None,
    notes: str = "",
) -> None:
    _PROVENANCE_RECORDS[dataset_key] = {
        "dataset_key": dataset_key,
        "accession": accession,
        "source": source,
        "url": url,
        "status": status,
        "filename": filename,
        "bytes": int(n_bytes),
        "sha256": sha256_hex,
        "sample_count": sample_count,
        "donor_count": donor_count,
        "notes": notes,
        "retrieved_utc": utc_now_iso(),
    }


def flush_dataset_manifest() -> Path:
    p = get_results_dir() / "PUBLIC_DATA_MANIFEST_110F.json"
    existing = {}
    if p.exists():
        try:
            old = json.loads(p.read_text(encoding="utf-8"))
            for r in old.get("datasets", []):
                existing[r["dataset_key"]] = r
        except Exception:
            pass
    existing.update(_PROVENANCE_RECORDS)
    payload = {
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "enter_sis": ENTER_SIS_VERSION,
        "public_data_only": True,
        "n_datasets": len(existing),
        "generated_utc": utc_now_iso(),
        "datasets": list(existing.values()),
    }
    write_strict_json(p, payload)
    return p


def fetch_text(url: str, timeout: int = 30, retries: int = 3) -> str:
    last_err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            last_err = e
            time.sleep(1.0 * (i + 1))
    raise RuntimeError(f"fetch_text failed for {url}: {last_err}")


def fetch_json(url: str, timeout: int = 30, retries: int = 3) -> Any:
    return json.loads(fetch_text(url, timeout=timeout, retries=retries))


def curl_post_json(url: str, body: Any, timeout: int = 45) -> Any:
    raw = subprocess.check_output(
        [
            "curl", "-sS", "-4", "-L", "--max-time", str(timeout),
            "-X", "POST", "-H", "Content-Type: application/json",
            "-A", USER_AGENT, "-d", json.dumps(body), url,
        ],
        text=True,
    )
    return json.loads(raw)


def _is_valid_gzip(path: Path) -> bool:
    try:
        with path.open("rb") as f:
            magic = f.read(2)
        if magic != b"\x1f\x8b":
            return False
        with gzip.open(path, "rb") as gz:
            gz.read(64)
        return True
    except Exception:
        return False


def download_file_curl(
    url: str,
    dest: Path,
    timeout: int = 120,
    verify_gzip: bool = False,
    min_bytes: int = 100,
) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        if not verify_gzip or _is_valid_gzip(dest):
            return dest
    for attempt in range(3):
        cmd = [
            "curl", "-sS", "-4", "-L", "-f",
            "--max-time", str(timeout),
            "-A", USER_AGENT,
            "-o", str(dest),
            url,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode == 0 and dest.exists() and dest.stat().st_size >= min_bytes:
            # Reject HTML masquerading as data
            with dest.open("rb") as f:
                head = f.read(64).lower()
            if b"<html" in head or b"<!doctype html" in head:
                dest.unlink(missing_ok=True)
                raise RuntimeError(f"HTML error page returned for {url}")
            if not verify_gzip or _is_valid_gzip(dest):
                return dest
        dest.unlink(missing_ok=True)
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"download_file_curl failed for {url}")


def parse_geo_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series_matrix.txt.gz into (sample_metadata_df, expression_df)."""
    meta_rows: Dict[str, List[str]] = {}
    char_idx = 0
    expr_lines: List[str] = []
    in_table = False
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            s = line.rstrip("\r\n")
            if s == "!series_matrix_table_begin":
                in_table = True
                continue
            if s == "!series_matrix_table_end":
                in_table = False
                continue
            if in_table:
                expr_lines.append(s)
            elif s.startswith("!Sample_"):
                parts = [p.strip('"') for p in s.split("\t")]
                key = parts[0].replace("!Sample_", "")
                if key == "characteristics_ch1":
                    key = f"char_{char_idx}"
                    char_idx += 1
                if key not in meta_rows:
                    meta_rows[key] = parts[1:]
    n_samples = max((len(v) for v in meta_rows.values()), default=0)
    meta_clean = {k: (v + [""] * (n_samples - len(v)))[:n_samples] for k, v in meta_rows.items()}
    meta_df = pd.DataFrame(meta_clean)
    if "geo_accession" in meta_df.columns:
        meta_df["gsm"] = meta_df["geo_accession"]
    if len(expr_lines) >= 2:
        hdr = [c.strip('"') for c in expr_lines[0].split("\t")]
        rows = [[c.strip('"') for c in ln.split("\t")] for ln in expr_lines[1:] if ln.strip()]
        expr_df = pd.DataFrame(rows, columns=hdr).set_index(hdr[0])
        expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    else:
        expr_df = pd.DataFrame()
    return meta_df, expr_df


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> Tuple[float, float, float, float]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return (float("nan"), float("nan"), float("nan"), float("nan"))
    s1, s0 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(max(((n1 - 1) * s1 + (n0 - 1) * s0) / (n1 + n0 - 2), 1e-12))
    d = (np.mean(a) - np.mean(b)) / sp
    j = 1.0 - 3.0 / (4.0 * (n1 + n0 - 2) - 1.0)
    g = d * j
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
    return (float(g), float(se), float(t_stat), float(p_val))


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    ranked = p[order]
    q = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        q[i] = val
        prev = val
    out = np.empty(n, dtype=float)
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def dl_meta_analysis(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[ok], s[ok]
    k = len(y)
    if k == 0:
        return {"k": 0, "pooled_effect": None, "se": None, "ci_low": None, "ci_high": None, "p_value": None, "I2": None}
    if k == 1:
        z = y[0] / s[0]
        return {"k": 1, "pooled_effect": float(y[0]), "se": float(s[0]), "ci_low": float(y[0] - 1.96 * s[0]), "ci_high": float(y[0] + 1.96 * s[0]), "p_value": float(2 * stats.norm.sf(abs(z))), "I2": 0.0}
    w = 1.0 / (s * s)
    mu_fe = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    C = float(np.sum(w) - np.sum(w * w) / np.sum(w))
    tau2 = max(0.0, (Q - (k - 1)) / C) if C > 0 else 0.0
    w_re = 1.0 / (s * s + tau2)
    mu = float(np.sum(w_re * y) / np.sum(w_re))
    se = float(math.sqrt(1.0 / np.sum(w_re)))
    z = mu / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    i2 = max(0.0, 100.0 * (Q - (k - 1)) / Q) if Q > 0 else 0.0
    return {
        "k": k, "pooled_effect": mu, "se": se,
        "ci_low": mu - 1.96 * se, "ci_high": mu + 1.96 * se,
        "p_value": p, "Q": Q, "tau2": tau2, "I2": i2,
    }


def haldane_ror(a: int, b: int, c: int, d: int) -> Dict[str, Any]:
    aa, bb, cc, dd = float(a), float(b), float(c), float(d)
    if min(aa, bb, cc, dd) == 0:
        aa += 0.5; bb += 0.5; cc += 0.5; dd += 0.5
    ror = (aa * dd) / (bb * cc)
    se_log = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    ci_lo = math.exp(math.log(ror) - 1.96 * se_log)
    ci_hi = math.exp(math.log(ror) + 1.96 * se_log)
    _, p_f = stats.fisher_exact([[a, b], [c, d]])
    return {"a": int(a), "b": int(b), "c": int(c), "d": int(d), "ror": float(ror), "ci_low": float(ci_lo), "ci_high": float(ci_hi), "p_fisher": float(p_f)}


def score_modules_z(expr_df: pd.DataFrame, modules: Dict[str, List[str]], min_genes: int = 3) -> pd.DataFrame:
    """Compute sample-level standardized mean z-score for each module (rows=genes uppercase, cols=samples)."""
    z_df = expr_df.sub(expr_df.mean(axis=1), axis=0).div(expr_df.std(axis=1).replace(0, np.nan), axis=0)
    idx_set = set(z_df.index)
    scores = {}
    for mname, mgenes in modules.items():
        present = [g for g in mgenes if g in idx_set]
        if len(present) >= min_genes:
            scores[mname] = z_df.loc[present].mean(axis=0)
    return pd.DataFrame(scores)


CACHE_DIR = get_cache_dir()
CONFIG_DIR = get_config_dir()
RESULTS_DIR = get_results_dir()
GOVERNANCE = f"ENTER-SIS {ENTER_SIS_VERSION}"


def download_and_record(
    url: str,
    dest: Path,
    dataset_key: str,
    accession: str = "",
    source: str = "PUBLIC",
    timeout: int = 180,
    verify_gzip: bool = False,
    min_bytes: int = 100,
    notes: str = "",
) -> Path:
    p = download_file_curl(url, dest, timeout=timeout, verify_gzip=verify_gzip, min_bytes=min_bytes)
    record_provenance(
        dataset_key=dataset_key,
        accession=accession or dataset_key,
        source=source,
        url=url,
        status="DOWNLOADED",
        filename=p.name,
        n_bytes=p.stat().st_size,
        sha256_hex=sha256_file(p),
        notes=notes,
    )
    return p


def hedges_g_dict(x1: np.ndarray, x0: np.ndarray) -> Dict[str, Any]:
    g, se, t_stat, p_val = hedges_g(x1, x0)
    return {
        "hedges_g": None if math.isnan(g) else g,
        "se": None if math.isnan(se) else se,
        "ci_low": None if (math.isnan(g) or math.isnan(se)) else g - 1.96 * se,
        "ci_high": None if (math.isnan(g) or math.isnan(se)) else g + 1.96 * se,
        "t_stat": None if math.isnan(t_stat) else t_stat,
        "p_value": None if math.isnan(p_val) else p_val,
    }
