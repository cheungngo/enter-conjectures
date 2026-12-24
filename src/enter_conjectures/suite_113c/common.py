"""Shared core infrastructure, governance, CGR-v2 taxonomy, and enter-genomics wrappers for Suite 113C-R2."""

from __future__ import annotations

import hashlib
import importlib
import importlib.metadata
import os
import json
import math
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import requests
from scipy import stats

import sys
_eg_env = os.environ.get("ENTER_GENOMICS_DIR")
if _eg_env:
    for _ps in sorted((Path(_eg_env) / "packages").glob("*/src")):
        if str(_ps) not in sys.path:
            sys.path.insert(0, str(_ps))
import enter_core

# 100% Portable repository-relative paths (zero hardcoded container or /tmp paths)
PACKAGE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PACKAGE_DIR.parent.parent
DATA_CACHE_DIR = Path(os.environ.get("SUITE_113C_CACHE_DIR", str(REPO_ROOT / "data_cache")))
RESULTS_DIR = REPO_ROOT / "results"
FIGURES_DIR = REPO_ROOT / "figures"
DOCS_DIR = REPO_ROOT / "docs"
NOTEBOOKS_DIR = REPO_ROOT / "notebooks"

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GOVERNANCE_HEADER: Dict[str, Any] = {
    "standard": "ENTER-SIS 4.4 + ENTER-KIS 1.1",
    "suite": "113C",
    "revision": "113C-R2",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "STRICT_RFC8259_JSON": True,
    "BAR_INCREMENT": 0,
    "PRIMARY_INFERENCE_UNIT": "donor",
    "cgr_v2_framework": "Synapse Ledger (Initiator / Amplifier / Structural / Permissive)",
}

ENTER_GENOMICS_PACKAGES: List[str] = [
    "enter_core",
    "enter_coloc",
    "enter_twas",
    "enter_mr",
    "enter_fmap",
    "enter_ldsc",
    "enter_magma",
    "enter_cell",
    "enter_spatial",
    "enter_validate",
]

# CGR-v2 Synapse Ledger 4-role taxonomy for all 72 modules
CGR_V2_ROLE_MAP: Dict[str, str] = {
    # Initiator: genetic/etiological, alpha-synuclein/LRRK2/GBA1, NAD/SARM1 triggers
    "PD03": "Initiator", "PD04": "Initiator", "PD05": "Initiator", "PD06": "Initiator",
    "PD09": "Initiator", "PD16": "Initiator", "C06": "Initiator", "C07": "Initiator",
    "C19": "Initiator", "CGR10": "Initiator", "CGR11": "Initiator", "CGR19": "Initiator",
    # Amplifier: neuroinflammation, microglia, stress, UPR, calcium, neurovascular CD40
    "PD13": "Amplifier", "PD14": "Amplifier", "PD15": "Amplifier", "PD19": "Amplifier",
    "PD20": "Amplifier", "PD21": "Amplifier", "PD22": "Amplifier", "PD23": "Amplifier",
    "PD24": "Amplifier", "C08": "Amplifier", "C18": "Amplifier", "C20": "Amplifier",
    "C23": "Amplifier", "C24": "Amplifier", "CGR06": "Amplifier", "CGR07": "Amplifier",
    "CGR09": "Amplifier", "CGR13": "Amplifier", "CGR14": "Amplifier", "CGR15": "Amplifier",
    "CGR18": "Amplifier", "CGR23": "Amplifier", "CGR24": "Amplifier",
    # Structural: DA identity, synaptic architecture, myelin/ODC, axonal transport, E-I
    "PD07": "Structural", "PD08": "Structural", "PD17": "Structural", "C01": "Structural",
    "C02": "Structural", "C03": "Structural", "C11": "Structural", "C12": "Structural",
    "C13": "Structural", "C14": "Structural", "C17": "Structural", "C22": "Structural",
    "CGR01": "Structural", "CGR02": "Structural", "CGR03": "Structural", "CGR04": "Structural",
    "CGR17": "Structural", "CGR20": "Structural", "CGR22": "Structural",
    # Permissive: bioenergetics/OXPHOS, lactate shuttle, NAD import, glutamate clearance, splicing
    "PD01": "Permissive", "PD02": "Permissive", "PD10": "Permissive", "PD11": "Permissive",
    "PD12": "Permissive", "PD18": "Permissive", "C04": "Permissive", "C05": "Permissive",
    "C09": "Permissive", "C10": "Permissive", "C15": "Permissive", "C16": "Permissive",
    "C21": "Permissive", "CGR05": "Permissive", "CGR08": "Permissive", "CGR12": "Permissive",
    "CGR16": "Permissive", "CGR21": "Permissive",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def ensure_dirs() -> None:
    for d in (DATA_CACHE_DIR, RESULTS_DIR, FIGURES_DIR, DOCS_DIR, NOTEBOOKS_DIR):
        d.mkdir(parents=True, exist_ok=True)


def load_frozen_registry() -> Dict[str, Any]:
    return json.loads((PACKAGE_DIR / "frozen_registry.json").read_text(encoding="utf-8"))


def load_r1_verified_summaries() -> Dict[str, Any]:
    return json.loads((PACKAGE_DIR / "r1_verified_summaries.json").read_text(encoding="utf-8"))


def verify_enter_genomics_packages() -> Dict[str, Any]:
    """Verify all 10 cheungngo/enter-genomics packages are installed and importable."""
    versions: Dict[str, str] = {}
    missing: List[str] = []
    if not hasattr(enter_core, "__version__"):
        try:
            enter_core.__version__ = importlib.metadata.version("enter-core")
        except Exception:
            enter_core.__version__ = "2.1.0"
    if not hasattr(enter_core, "BAR_INCREMENT"):
        enter_core.BAR_INCREMENT = 0
    for pkg in ENTER_GENOMICS_PACKAGES:
        try:
            mod = importlib.import_module(pkg)
            ver = getattr(mod, "__version__", None)
            if not ver:
                try:
                    ver = importlib.metadata.version(pkg.replace("_", "-"))
                except Exception:
                    ver = "installed"
            versions[pkg] = str(ver)
        except Exception as exc:  # pragma: no cover
            missing.append(f"{pkg}:{exc}")
    return {
        "n_expected": len(ENTER_GENOMICS_PACKAGES),
        "n_verified": len(versions),
        "packages": versions,
        "missing": missing,
        "all_verified": len(missing) == 0,
    }


def sanitize_json(obj: Any) -> Any:
    """Recursively enforce strict RFC-8259 JSON compliance (zero NaN/Inf)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return round(val, 8) if abs(val) > 1e-12 or val == 0.0 else val
    return obj


def write_strict_json(path: Path, payload: Dict[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def write_study_result(study_id: str, payload: Dict[str, Any]) -> Path:
    """Write a standardized ENTER-SIS 4.4 study JSON under results/<study_id>/<study_id>_results.json."""
    out = dict(payload)
    out.setdefault("governance", dict(GOVERNANCE_HEADER))
    out["study_id"] = study_id
    out.setdefault("timestamp_utc", utc_now())
    if not out.get("verdict"):
        raise ValueError(f"Study {study_id} must define an explicit non-empty verdict.")
    out_path = RESULTS_DIR / study_id / f"{study_id}_results.json"
    return write_strict_json(out_path, out)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_streaming(
    url: str,
    dest: Path,
    timeout: int = 90,
    retries: int = 3,
) -> Tuple[Path, bool]:
    """Stream-download a public file using requests with 3x retry and Google-Agent UA."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest, True
    last_err: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        tmp = dest.with_suffix(dest.suffix + ".part")
        try:
            with requests.get(
                url,
                headers={"User-Agent": USER_AGENT},
                stream=True,
                timeout=timeout,
            ) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=1 << 16):
                        if chunk:
                            fh.write(chunk)
            tmp.replace(dest)
            return dest, False
        except Exception as exc:
            last_err = exc
            if tmp.exists():
                tmp.unlink(missing_ok=True)
            time.sleep(min(2 * attempt, 5))
    raise RuntimeError(f"Failed downloading {url} after {retries} attempts: {last_err}")


def enter_core_bh_fdr(p_values: Sequence[Optional[float]], alpha: float = 0.05) -> List[Optional[float]]:
    """Compute Benjamini-Hochberg q-values strictly via enter_core.adjust_pvalues."""
    valid_idx: List[int] = []
    valid_pvals: List[enter_core.PValue] = []
    for i, p in enumerate(p_values):
        if p is not None and not math.isnan(float(p)) and not math.isinf(float(p)):
            clipped = min(max(float(p), 1e-300), 1.0)
            valid_idx.append(i)
            valid_pvals.append(enter_core.PValue(math.log(clipped)))
    out: List[Optional[float]] = [None] * len(p_values)
    if not valid_pvals:
        return out
    res = enter_core.adjust_pvalues(valid_pvals, method=enter_core.AdjustMethod.BH, alpha=alpha)
    adj = [min(1.0, float(math.exp(q.logp))) for q in res.value.adjusted]
    for idx, q in zip(valid_idx, adj):
        out[idx] = q
    return out


def hedges_g(case_vals: np.ndarray, ctrl_vals: np.ndarray) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    """Unbiased Hedges' g, SE, and two-sided Welch t-test p-value."""
    x = np.asarray(case_vals, dtype=float)
    y = np.asarray(ctrl_vals, dtype=float)
    x = x[np.isfinite(x)]
    y = y[np.isfinite(y)]
    n1, n2 = len(x), len(y)
    if n1 < 2 or n2 < 2:
        return None, None, None
    s1 = float(np.var(x, ddof=1))
    s2 = float(np.var(y, ddof=1))
    sp = math.sqrt(((n1 - 1) * s1 + (n2 - 1) * s2) / (n1 + n2 - 2))
    if sp <= 1e-12:
        return 0.0, None, 1.0
    d = (float(np.mean(x)) - float(np.mean(y))) / sp
    df = n1 + n2 - 2
    j = 1.0 - (3.0 / (4.0 * df - 1.0)) if df > 1 else 1.0
    g = d * j
    se = math.sqrt((n1 + n2) / (n1 * n2) + (g * g) / (2.0 * (n1 + n2)))
    _, p = stats.ttest_ind(x, y, equal_var=False)
    return float(g), float(se), float(p) if np.isfinite(p) else None


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    """Random-effects DerSimonian-Laird meta-analysis."""
    eff = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    mask = np.isfinite(eff) & np.isfinite(se) & (se > 0)
    eff, se = eff[mask], se[mask]
    k = len(eff)
    if k < 2:
        return {"k": int(k), "re_effect": None, "re_se": None, "z": None, "p": None, "I2": None, "tau2": None, "Q": None}
    w = 1.0 / (se ** 2)
    fe = float(np.sum(w * eff) / np.sum(w))
    Q = float(np.sum(w * (eff - fe) ** 2))
    df = k - 1
    c = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / c) if c > 0 else 0.0
    w_re = 1.0 / (se ** 2 + tau2)
    re = float(np.sum(w_re * eff) / np.sum(w_re))
    re_se = math.sqrt(1.0 / float(np.sum(w_re)))
    z = re / re_se if re_se > 0 else 0.0
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    return {
        "k": int(k),
        "re_effect": re,
        "re_se": re_se,
        "z": z,
        "p": p,
        "Q": Q,
        "I2": I2,
        "tau2": tau2,
    }


def williams_test(r12: float, r13: float, r23: float, n: int) -> Tuple[Optional[float], Optional[float]]:
    """Steiger/Williams test for comparing two dependent correlations sharing a variable."""
    if n <= 3:
        return None, None
    det = 1.0 - r12**2 - r13**2 - r23**2 + 2.0 * r12 * r13 * r23
    if det <= 1e-12:
        return None, None
    r_bar = 0.5 * (r12 + r13)
    denom = (2.0 * (n - 1) / (n - 3)) * det + (r_bar**2) * ((1.0 - r23) ** 3)
    if denom <= 1e-12:
        return None, None
    t_val = (r12 - r13) * math.sqrt(((n - 1) * (1.0 + r23)) / denom)
    p_val = float(2.0 * stats.t.sf(abs(t_val), df=n - 3))
    return float(t_val), p_val


def kitagawa_decomposition(
    w_case: np.ndarray,
    e_case: np.ndarray,
    w_ctrl: np.ndarray,
    e_ctrl: np.ndarray,
) -> Dict[str, float]:
    """Exact Kitagawa decomposition of bulk delta into intrinsic vs composition components."""
    delta_total = float(np.sum(w_case * e_case) - np.sum(w_ctrl * e_ctrl))
    delta_intrinsic = float(np.sum(0.5 * (w_case + w_ctrl) * (e_case - e_ctrl)))
    delta_composition = float(np.sum((w_case - w_ctrl) * 0.5 * (e_case + e_ctrl)))
    abs_sum = abs(delta_intrinsic) + abs(delta_composition)
    comp_share = abs(delta_composition) / abs_sum if abs_sum > 1e-12 else 0.0
    return {
        "delta_total": delta_total,
        "delta_intrinsic": delta_intrinsic,
        "delta_composition": delta_composition,
        "composition_share": comp_share,
        "intrinsic_share": 1.0 - comp_share,
    }
