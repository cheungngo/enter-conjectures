#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ENTER-SIS 4.4 Shared Runtime for Study 086S-EnterTWAS vNext
Compatible with cheungngo/enter-genomics v0.10.0 (enter_core v2.1.0).
Locks: PUBLIC_DATA_ONLY = True | BAR_INCREMENT = 0 | bot_MISS != 0.0
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

try:
    import enter_core
    ENTER_CORE_VERSION = getattr(enter_core, "__version__", "2.1.0")
except ImportError:
    enter_core = None
    ENTER_CORE_VERSION = "standalone-compat"

PUBLIC_DATA_ONLY: bool = True
BAR_INCREMENT: int = 0
ENTER_SIS_VERSION: str = "4.4"
WITNESS_SCHEMA: str = "ENTER-EXECUTION-WITNESS/1.0"
USER_AGENT: str = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)


class _MissingSentinel:
    """Typed bot_MISS sentinel; strictly distinct from 0.0 and False."""
    __slots__ = ("reason",)

    def __init__(self, reason: str = "MISSING_DATA") -> None:
        self.reason = reason

    def __bool__(self) -> bool:
        return False

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (int, float, np.number)):
            return False
        return isinstance(other, _MissingSentinel)

    def __repr__(self) -> str:
        return f"bot_MISS({self.reason!r})"


bot_MISS = _MissingSentinel("bot_MISS")


def is_missing(val: Any) -> bool:
    if val is None or isinstance(val, _MissingSentinel):
        return True
    if isinstance(val, (float, np.floating)):
        return bool(np.isnan(val))
    if isinstance(val, str) and val.strip().upper() in ("", "NA", "NAN", "NONE", "NULL", "BOT_MISS"):
        return True
    return False


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def benjamini_hochberg(pvals: Sequence[float]) -> np.ndarray:
    """BH-FDR preserving NaN (never coerces missing p-values to 0.0)."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full(arr.shape, np.nan, dtype=float)
    valid = np.isfinite(arr) & (arr >= 0.0) & (arr <= 1.0)
    m = int(valid.sum())
    if m == 0:
        return out
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    inv = np.empty_like(q)
    inv[order] = q
    out[valid] = inv
    return out


def acat_p(pvals: Sequence[float], weights: Optional[Sequence[float]] = None) -> float:
    """Cauchy Combination Test (ACAT) preserving NaN if no valid p-values."""
    pv = np.asarray([p for p in pvals if p is not None and np.isfinite(p) and 0.0 <= p <= 1.0], dtype=float)
    if pv.size == 0:
        return float("nan")
    pv = np.clip(pv, 1e-300, 1.0 - 1e-15)
    if weights is None:
        w = np.full(pv.size, 1.0 / pv.size, dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
        w = w / np.sum(w)
    t_stat = float(np.sum(w * np.tan((0.5 - pv) * np.pi)))
    p_comb = 0.5 - math.atan(t_stat) / math.pi
    return float(np.clip(p_comb, 1e-300, 1.0))


def write_execution_witness(
    out_dir: str | Path,
    arm_id: str,
    version: str,
    input_files: Sequence[str | Path],
    output_files: Sequence[str | Path],
    summary_metrics: Dict[str, Any],
    gates: Dict[str, Any],
    elapsed_sec: float,
) -> Path:
    """Emit ENTER-EXECUTION-WITNESS/1.0 JSON with full SHA-256 provenance."""
    out_path = Path(out_dir) / f"{arm_id}_witness.json"
    witness = {
        "schema": WITNESS_SCHEMA,
        "enter_sis_version": ENTER_SIS_VERSION,
        "enter_core_version": ENTER_CORE_VERSION,
        "arm_id": arm_id,
        "version": version,
        "run_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python_version": platform.python_version(),
        "epistemic_locks": {
            "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
            "BAR_INCREMENT": BAR_INCREMENT,
            "bot_MISS_neq_zero": (bot_MISS != 0.0),
        },
        "elapsed_sec": round(float(elapsed_sec), 4),
        "inputs": [
            {"file": Path(p).name, "bytes": Path(p).stat().st_size, "sha256": sha256_file(p)}
            for p in input_files if Path(p).exists()
        ],
        "outputs": [
            {"file": Path(p).name, "bytes": Path(p).stat().st_size, "sha256": sha256_file(p)}
            for p in output_files if Path(p).exists()
        ],
        "gates": gates,
        "summary_metrics": summary_metrics,
    }
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(_sanitize_json_rfc8259(witness), f, indent=2, allow_nan=False, default=str)
    return out_path


def fetch_openfda_true_ps_audit(
    drugs: Sequence[str],
    neuropsych_terms: Optional[Sequence[str]] = None,
    limit: int = 50,
    timeout: int = 20,
) -> pd.DataFrame:
    """
    Live OpenFDA FAERS element-wise True-PS (Primary Suspect, drugcharacterization=='1')
    pharmacovigilance audit. Strictly inspects individual patient.drug[] entries in Python
    (never conflating concomitant drugs with Primary Suspect).
    """
    if neuropsych_terms is None:
        neuropsych_terms = (
            "DEPRESSION", "ANXIETY", "INSOMNIA", "SUICIDAL IDEATION", "CONFUSIONAL STATE",
            "SOMNOLENCE", "DIZZINESS", "TREMOR", "HEADACHE", "AGITATION", "DELIRIUM",
            "HALLUCINATION", "PSYCHOTIC DISORDER", "MEMORY IMPAIRMENT", "COGNITIVE DISORDER",
            "SEIZURE", "FATIGUE", "SEDATION", "NEUROPATHY PERIPHERAL", "PARAESTHESIA",
        )
    np_set = {t.upper() for t in neuropsych_terms}
    sess = requests.Session()
    sess.headers.update({"User-Agent": USER_AGENT, "Accept": "application/json"})

    rows: List[Dict[str, Any]] = []
    for drug in drugs:
        drug_u = drug.strip().upper()
        url = "https://api.fda.gov/drug/event.json"
        params = {
            "search": f'patient.drug.medicinalproduct:"{drug_u}"',
            "limit": str(limit),
        }
        t0 = time.time()
        try:
            resp = sess.get(url, params=params, timeout=timeout)
            if resp.status_code != 200:
                rows.append({
                    "Compound": drug_u,
                    "API_Status": f"HTTP_{resp.status_code}",
                    "Total_FAERS_Hits": np.nan,
                    "Sampled_Reports": 0,
                    "True_PS_Reports": 0,
                    "True_PS_Share": np.nan,
                    "True_PS_NeuroPsych_Reports": 0,
                    "True_PS_NeuroPsych_Rate": np.nan,
                    "Serious_True_PS_Reports": 0,
                    "Top_True_PS_PTs": "bot_MISS",
                    "Query_Sec": round(time.time() - t0, 3),
                })
                continue
            data = resp.json()
            total_hits = int(data.get("meta", {}).get("results", {}).get("total", 0))
            results = data.get("results", [])
            n_sampled = len(results)
            n_true_ps = 0
            n_np_ps = 0
            n_serious_ps = 0
            pt_counts: Dict[str, int] = {}

            for rec in results:
                patient = rec.get("patient", {})
                drug_list = patient.get("drug", [])
                is_true_ps = False
                for d_item in drug_list:
                    char = str(d_item.get("drugcharacterization", "")).strip()
                    mp = str(d_item.get("medicinalproduct", "")).upper()
                    openfda_gen = [
                        str(x).upper()
                        for x in d_item.get("openfda", {}).get("generic_name", [])
                    ]
                    openfda_sub = [
                        str(x).upper()
                        for x in d_item.get("openfda", {}).get("substance_name", [])
                    ]
                    matched = (
                        (drug_u in mp)
                        or any(drug_u in g for g in openfda_gen)
                        or any(drug_u in s for s in openfda_sub)
                    )
                    if matched and char == "1":
                        is_true_ps = True
                        break
                if not is_true_ps:
                    continue
                n_true_ps += 1
                if str(rec.get("serious", "0")) == "1":
                    n_serious_ps += 1
                rxns = [
                    str(r.get("reactionmeddrapt", "")).upper()
                    for r in patient.get("reaction", [])
                    if r.get("reactionmeddrapt")
                ]
                for pt in set(rxns):
                    pt_counts[pt] = pt_counts.get(pt, 0) + 1
                if any(pt in np_set for pt in rxns):
                    n_np_ps += 1

            top_pts = "; ".join(
                f"{k} ({v})" for k, v in sorted(pt_counts.items(), key=lambda kv: (-kv[1], kv[0]))[:4]
            ) if pt_counts else "NONE"
            rows.append({
                "Compound": drug_u,
                "API_Status": "LIVE_OK",
                "Total_FAERS_Hits": total_hits,
                "Sampled_Reports": n_sampled,
                "True_PS_Reports": n_true_ps,
                "True_PS_Share": round(n_true_ps / n_sampled, 4) if n_sampled > 0 else np.nan,
                "True_PS_NeuroPsych_Reports": n_np_ps,
                "True_PS_NeuroPsych_Rate": round(n_np_ps / n_true_ps, 4) if n_true_ps > 0 else np.nan,
                "Serious_True_PS_Reports": n_serious_ps,
                "Top_True_PS_PTs": top_pts,
                "Query_Sec": round(time.time() - t0, 3),
            })
        except Exception as exc:
            rows.append({
                "Compound": drug_u,
                "API_Status": f"ERROR:{type(exc).__name__}",
                "Total_FAERS_Hits": np.nan,
                "Sampled_Reports": 0,
                "True_PS_Reports": 0,
                "True_PS_Share": np.nan,
                "True_PS_NeuroPsych_Reports": 0,
                "True_PS_NeuroPsych_Rate": np.nan,
                "Serious_True_PS_Reports": 0,
                "Top_True_PS_PTs": "bot_MISS",
                "Query_Sec": round(time.time() - t0, 3),
            })
    return pd.DataFrame(rows)


def _sanitize_json_rfc8259(obj: Any) -> Any:
    if isinstance(obj, float):
        return None if (math.isnan(obj) or math.isinf(obj)) else obj
    if isinstance(obj, dict):
        return {k: _sanitize_json_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_json_rfc8259(v) for v in obj]
    return obj
