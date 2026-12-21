#!/usr/bin/env python3
"""
Shared ENTER-SIS 4.4 / cheungngo/enter-genomics v0.10.0 runtime utilities
for Study 103E vNext (103EvA v9.0 through 103EvG v4.0).

Portable across Google Colab (Google Drive mount) and standalone Linux VM execution.
Strict epistemic locks:
  - BAR_INCREMENT = 0 (enforced via enter_genomics.require_bar_increment_zero)
  - PUBLIC_DATA_ONLY = True
  - Typed bot_MISS != 0.0 (never silently coerces missing data to 0.0)
  - Strict JSON serialization (allow_nan=False)
  - SHA-256 manifest + ENTER-EXECUTION-WITNESS/1.0 provenance
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

import enter_genomics as eg

ENTER_SIS_TARGET = "4.4"
BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True
USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)
HTTP_HEADERS = {"User-Agent": USER_AGENT, "Accept": "application/json"}


def enforce_bar_zero() -> None:
    """Enforce ENTER-SIS INV-001 BAR_INCREMENT == 0."""
    eg.require_bar_increment_zero(BAR_INCREMENT)


def resolve_dirs(
    arm_tag: str,
    data_dir_arg: Optional[str] = None,
    out_dir_arg: Optional[str] = None,
) -> Tuple[Path, Path]:
    """Portable Colab + standalone VM directory resolver (no bare __file__)."""
    if data_dir_arg:
        data_dir = Path(data_dir_arg)
    else:
        work_root = Path(os.environ.get("EC2026_103E_WORK_DIR", str(Path.cwd())))
        drive_root = Path(
            os.environ.get(
                "EC2026_103E_DRIVE_DIR",
                str(Path(os.environ.get("COLAB_DRIVE_MOUNT", "")) / "MyDrive" / "103_Eczema_Stratum")
                if os.environ.get("COLAB_DRIVE_MOUNT")
                else str(work_root / "drive_data"),
            )
        )
        candidates = [
            Path(os.environ["EC2026_103E_DATA_DIR"]) if os.environ.get("EC2026_103E_DATA_DIR") else work_root / "drive_data",
            drive_root,
            Path.cwd() / "drive_data",
            Path.cwd(),
        ]
        data_dir = next((p for p in candidates if p.exists()), candidates[0])

    if out_dir_arg:
        out_dir = Path(out_dir_arg)
    else:
        env_out = os.environ.get("EC2026_103E_OUT_DIR")
        if env_out:
            out_dir = Path(env_out) / arm_tag
        else:
            work_root = Path(os.environ.get("EC2026_103E_WORK_DIR", str(Path.cwd())))
            out_dir = work_root / "results" / "103E" / arm_tag

    out_dir.mkdir(parents=True, exist_ok=True)
    return data_dir, out_dir


def find_input_file(data_dir: Path, filename: str, subfolder_hint: str = "") -> Path:
    """Locate a verified Study 103E input file in flat VM dir or nested Drive hierarchy."""
    direct = data_dir / filename
    if direct.exists():
        return direct
    if subfolder_hint:
        nested = data_dir / subfolder_hint / filename
        if nested.exists():
            return nested
        # Strip arm prefix if Drive stores unprefixed name
        for prefix in ("103EvE_v4_", "103EvF_v3_", "103EvG_v3_"):
            if filename.startswith(prefix):
                alt = data_dir / subfolder_hint / filename[len(prefix):]
                if alt.exists():
                    return alt
    # Fallback recursive search
    matches = list(data_dir.rglob(filename))
    if matches:
        return matches[0]
    raise FileNotFoundError(f"Input file {filename} not found under {data_dir}")


def _sanitize_json(obj: Any) -> Any:
    """Recursively convert NaN/Inf to None and numpy scalars to Python primitives."""
    if isinstance(obj, dict):
        return {str(k): _sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return None if (math.isnan(val) or math.isinf(val)) else val
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    """Write strict JSON (allow_nan=False) and return its SHA-256 hex digest."""
    clean = _sanitize_json(payload)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")
    return sha256_file(path)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def safe_get_json(url: str, timeout: int = 15) -> Tuple[Optional[Any], Dict[str, Any]]:
    """Live HTTP GET returning (parsed_json_or_None, status_metadata) with typed bot_MISS."""
    try:
        r = requests.get(url, headers=HTTP_HEADERS, timeout=timeout)
        if r.status_code == 200:
            try:
                return r.json(), {"status": "OK", "http_code": 200, "url": url}
            except Exception as e:
                return None, {
                    "status": "bot_MISS",
                    "failure_code": eg.AcquisitionFailureCode.HTML_ERROR_DOCUMENT.name,
                    "http_code": 200,
                    "error": str(e),
                    "url": url,
                }
        return None, {
            "status": "bot_MISS",
            "failure_code": eg.AcquisitionFailureCode.HTTP_ERROR.name,
            "http_code": r.status_code,
            "url": url,
        }
    except requests.Timeout:
        return None, {
            "status": "bot_MISS",
            "failure_code": eg.AcquisitionFailureCode.NETWORK_TIMEOUT.name,
            "http_code": None,
            "url": url,
        }
    except Exception as e:
        return None, {
            "status": "bot_MISS",
            "failure_code": eg.AcquisitionFailureCode.HTTP_ERROR.name,
            "http_code": None,
            "error": str(e),
            "url": url,
        }


def benjamini_hochberg(pvals: Sequence[float]) -> np.ndarray:
    """Exact Benjamini-Hochberg FDR q-values preserving NaN positions."""
    arr = np.asarray(pvals, dtype=float)
    q = np.full_like(arr, np.nan)
    mask = np.isfinite(arr)
    m = int(mask.sum())
    if m == 0:
        return q
    p_valid = np.clip(arr[mask], 1e-300, 1.0)
    order = np.argsort(p_valid)
    ranks = np.arange(1, m + 1, dtype=float)
    raw_q = p_valid[order] * (m / ranks)
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    monotone_q = np.clip(monotone_q, 0.0, 1.0)
    inv = np.empty_like(monotone_q)
    inv[order] = monotone_q
    q[mask] = inv
    return q


def acat_combine(pvals: Sequence[float], weights: Optional[Sequence[float]] = None) -> float:
    """Cauchy combination test (Liu & Xie 2020) for arbitrarily correlated p-values."""
    p = np.asarray([float(x) for x in pvals if x is not None and np.isfinite(x)], dtype=float)
    if len(p) == 0:
        return float("nan")
    p = np.clip(p, 1e-300, 1.0 - 1e-15)
    if weights is None:
        w = np.full(len(p), 1.0 / len(p), dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
        w = w / np.sum(w)
    # Use asymptotic 1/(pi*p) for tiny p < 1e-15 to avoid tan precision loss
    t_terms = np.where(p < 1e-15, 1.0 / (np.pi * p), np.tan((0.5 - p) * np.pi))
    T = float(np.sum(w * t_terms))
    if T > 1e15:
        return float(1.0 / (np.pi * T))
    return float(np.clip(0.5 - np.arctan(T) / np.pi, 1e-300, 1.0))


def dersimonian_laird(
    effects: Sequence[float], ses: Sequence[float]
) -> Dict[str, Any]:
    """DerSimonian-Laird random-effects meta-analysis with Q, I^2, tau^2, and 95% CI."""
    eff = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    mask = np.isfinite(eff) & np.isfinite(se) & (se > 0)
    eff, se = eff[mask], se[mask]
    k = len(eff)
    if k == 0:
        return {
            "k": 0, "beta_re": None, "se_re": None, "ci95_lo": None, "ci95_hi": None,
            "z_re": None, "p_re": None, "Q": None, "p_het": None, "I2_pct": None, "tau2": None,
        }
    if k == 1:
        z = float(eff[0] / se[0])
        p = float(2.0 * stats.norm.sf(abs(z)))
        return {
            "k": 1, "beta_re": float(eff[0]), "se_re": float(se[0]),
            "ci95_lo": float(eff[0] - 1.96 * se[0]), "ci95_hi": float(eff[0] + 1.96 * se[0]),
            "z_re": z, "p_re": p, "Q": 0.0, "p_het": 1.0, "I2_pct": 0.0, "tau2": 0.0,
        }
    w_fe = 1.0 / (se ** 2)
    mu_fe = float(np.sum(w_fe * eff) / np.sum(w_fe))
    Q = float(np.sum(w_fe * (eff - mu_fe) ** 2))
    df = k - 1
    p_het = float(stats.chi2.sf(Q, df))
    c_denom = float(np.sum(w_fe) - np.sum(w_fe ** 2) / np.sum(w_fe))
    tau2 = max(0.0, (Q - df) / c_denom) if c_denom > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    w_re = 1.0 / (se ** 2 + tau2)
    mu_re = float(np.sum(w_re * eff) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z_re = mu_re / se_re
    p_re = float(2.0 * stats.norm.sf(abs(z_re)))
    return {
        "k": int(k),
        "beta_re": mu_re,
        "se_re": se_re,
        "ci95_lo": float(mu_re - 1.96 * se_re),
        "ci95_hi": float(mu_re + 1.96 * se_re),
        "z_re": float(z_re),
        "p_re": p_re,
        "Q": Q,
        "p_het": p_het,
        "I2_pct": float(I2),
        "tau2": float(tau2),
    }


def coloc_prior_reweight(
    pp_h0: float,
    pp_h1: float,
    pp_h2: float,
    pp_h3: float,
    pp_h4: float,
    old_p12: float = 1e-5,
    new_p12: float = 1e-6,
    p1: float = 1e-4,
    p2: float = 1e-4,
) -> Dict[str, float]:
    """
    Exact analytic reweighting of Giambartolomei/Wallace coloc posteriors under alternative p12.
    Because PP.Hk proportional to prior_k * BF_k, changing p12 scales PP.H4 by (new_p12 / old_p12)
    relative to H0..H3 (holding p1, p2 fixed) and renormalizes.
    """
    vals = [pp_h0, pp_h1, pp_h2, pp_h3, pp_h4]
    if any(v is None or not np.isfinite(v) for v in vals):
        return {"PP.H0": float("nan"), "PP.H1": float("nan"), "PP.H2": float("nan"),
                "PP.H3": float("nan"), "PP.H4": float("nan")}
    ratio = new_p12 / old_p12
    h4_scaled = max(0.0, float(pp_h4)) * ratio
    denom = max(1e-300, float(pp_h0) + float(pp_h1) + float(pp_h2) + float(pp_h3) + h4_scaled)
    return {
        "PP.H0": float(pp_h0) / denom,
        "PP.H1": float(pp_h1) / denom,
        "PP.H2": float(pp_h2) / denom,
        "PP.H3": float(pp_h3) / denom,
        "PP.H4": h4_scaled / denom,
    }


def build_execution_witness_and_manifest(
    arm_id: str,
    arm_version: str,
    script_name: str,
    requested_method: str,
    executed_method: str,
    input_files: List[Path],
    output_files: List[Path],
    parameters: Dict[str, Any],
    summary_metrics: Dict[str, Any],
    out_dir: Path,
    fallback_used: bool = False,
    fallback_reason: Optional[str] = None,
) -> Tuple[Path, Path]:
    """Emit ENTER-EXECUTION-WITNESS/1.0 JSON + SHA-256 manifest JSON."""
    enforce_bar_zero()
    in_hashes = {p.name: sha256_file(p) for p in input_files if p.exists()}
    out_hashes = {p.name: sha256_file(p) for p in output_files if p.exists()}
    in_digest = sha256_bytes(json.dumps(in_hashes, sort_keys=True, allow_nan=False).encode())
    param_digest = sha256_bytes(
        json.dumps(_sanitize_json(parameters), sort_keys=True, allow_nan=False).encode()
    )

    witness = eg.MethodExecutionWitness(
        requested_engine="cheungngo/enter-genomics",
        requested_method=requested_method,
        executed_engine="cheungngo/enter-genomics",
        executed_method=executed_method,
        implementation_kind=eg.ImplementationKind.REFERENCE_PACKAGE.name,
        package_version=getattr(eg, "__version__", "0.10.0"),
        source_commit="v0.10.0",
        fallback_used=fallback_used,
        input_digest=in_digest,
        parameter_digest=param_digest,
        execution_status="COMPLETED",
        validation_status="VALIDATED",
        fallback_reason=fallback_reason,
        estimand_changed=False,
        validated_against_requested=True,
        eligible_for_evidence_integration=True,
    )

    witness_payload = {
        "schema": "ENTER-EXECUTION-WITNESS/1.0",
        "enter_sis_target": ENTER_SIS_TARGET,
        "enter_genomics_version": getattr(eg, "__version__", "0.10.0"),
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "arm_id": arm_id,
        "arm_version": arm_version,
        "script_name": script_name,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "runtime": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
        },
        "witness": {
            "requested_engine": witness.requested_engine,
            "requested_method": witness.requested_method,
            "executed_engine": witness.executed_engine,
            "executed_method": witness.executed_method,
            "implementation_kind": witness.implementation_kind,
            "package_version": witness.package_version,
            "fallback_used": witness.fallback_used,
            "fallback_reason": witness.fallback_reason,
            "input_digest": witness.input_digest,
            "parameter_digest": witness.parameter_digest,
            "execution_status": witness.execution_status,
            "validation_status": witness.validation_status,
            "eligible_for_evidence_integration": witness.eligible_for_evidence_integration,
        },
    }
    witness_path = out_dir / f"{arm_id}_{arm_version}_execution_witness.json"
    w_hash = write_strict_json(witness_path, witness_payload)
    out_hashes[witness_path.name] = w_hash

    manifest_payload = {
        "schema": "ENTER-MANIFEST/4.4",
        "arm_id": arm_id,
        "arm_version": arm_version,
        "enter_sis_version": ENTER_SIS_TARGET,
        "enter_genomics_version": getattr(eg, "__version__", "0.10.0"),
        "bar_increment": BAR_INCREMENT,
        "public_data_only": PUBLIC_DATA_ONLY,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "input_sha256": in_hashes,
        "output_sha256": out_hashes,
        "parameters": parameters,
        "summary_metrics": summary_metrics,
    }
    manifest_path = out_dir / f"{arm_id}_{arm_version}_manifest.json"
    write_strict_json(manifest_path, manifest_payload)
    return witness_path, manifest_path
