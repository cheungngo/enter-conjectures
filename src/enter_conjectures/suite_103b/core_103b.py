"""
Shared core for Programme EC-2026 Suite 103B (v5.0, ENTER-SIS 4.4):
  - Unified Google Drive cache ($EC2026_103B_CACHE_DIR (or Google Drive cache))
    eliminating redundant downloads of GPL570, GSE130588, GSE133477, GSE121212,
    GSE157194, and E-MTAB-8142 across all 7 studies.
  - Auto-discovery of cheungngo/enter-genomics monorepo packages.
  - Strict RFC-8259 JSON serialization (ALLOW_NAN=False) & SHA-256 sealing.
  - Fixed resolve_true_patient_donor_col() excluding FACS/Enrichment columns.
"""
import hashlib
import json
import math
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

WORK_DIR = Path(os.environ.get("EC2026_103B_WORK_DIR", Path.cwd()))
CACHE_DIR = WORK_DIR / "shared_public_cache"
RES_DIR = WORK_DIR / "results"
CFG_DIR = WORK_DIR / "configs"
REPO_ENTER_GENOMICS = Path(os.environ.get("ENTER_GENOMICS_DIR", WORK_DIR / "repos" / "enter-genomics"))

if REPO_ENTER_GENOMICS.exists():
    for cand in [REPO_ENTER_GENOMICS, REPO_ENTER_GENOMICS / "src", *REPO_ENTER_GENOMICS.glob("*/src"), *REPO_ENTER_GENOMICS.glob("packages/*/src")]:
        if cand.is_dir() and str(cand) not in sys.path:
            sys.path.insert(0, str(cand))

ENTER_GENOMICS_MODULES: List[str] = []
for _m in ("enter_core", "enter_coloc", "enter_mr", "enter_twas", "cgr_enter"):
    try:
        __import__(_m)
        ENTER_GENOMICS_MODULES.append(_m)
    except Exception:
        pass

GOVERNANCE_103B: Dict[str, Any] = {
    "PROGRAMME": "EC-2026",
    "STUDY_SUITE": "103B",
    "VERSION": "5.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "DONOR_LEVEL_INFERENCE": True,
    "HARDCODED_API_KEYS_REMOVED": True,
    "SHARED_DRIVE_CACHE_ENABLED": True,
    "ENTER_GENOMICS_LOADED": len(ENTER_GENOMICS_MODULES) > 0,
    "ENTER_GENOMICS_MODULES": ENTER_GENOMICS_MODULES,
}

# Fixed v3.2 patient-column resolver for 103BvF (excludes FACS/Enrichment/Sorting columns!)
NON_PATIENT_OBS_COLS = {
    "cell_type_std", "condition_std", "compartment_std", "dataset_std",
    "status", "site", "full_clustering", "final_clustering",
    "sex", "age", "location", "tissue", "enrichment", "facs", "sorting",
    "sort", "gate", "library", "chemistry", "batch", "assay", "organ",
}

def resolve_true_patient_donor_col_v32(obs_df: pd.DataFrame) -> Tuple[str, List[str]]:
    """
    Bugfix for 103BvF v3.1: Previously matched 'Enrichment' (FACS enrichment label, 3 values)
    as the patient column. Now explicitly excludes NON_PATIENT_OBS_COLS and prioritizes
    columns containing 'donor' or 'patient' with maximal AD_LS ∩ AD_NL overlap.
    """
    ad_ls = obs_df[obs_df["condition_std"] == "AD_Lesional"]
    ad_nl = obs_df[obs_df["condition_std"] == "AD_NonLesional"]
    candidates = []
    for col in obs_df.columns:
        cl = col.lower().strip()
        if cl in NON_PATIENT_OBS_COLS or cl.startswith(("gate_", "score_")):
            continue
        if pd.api.types.is_float_dtype(obs_df[col]):
            continue
        n_uniq = int(obs_df[col].nunique())
        if n_uniq < 4 or n_uniq > 200:
            continue
        s_ls = set(ad_ls[col].astype(str).dropna().unique())
        s_nl = set(ad_nl[col].astype(str).dropna().unique())
        ov = sorted(s_ls.intersection(s_nl))
        prio = 2 if ("donor" in cl or "patient" in cl) else (1 if "subject" in cl or "sample" in cl else 0)
        candidates.append((prio, len(ov), col, ov))
    if not candidates:
        return "donor_std", []
    candidates.sort(key=lambda x: (x[0], x[1]), reverse=True)
    _, best_ov, best_col, best_ids = candidates[0]
    if best_ov < 2:
        return "donor_std", []
    return best_col, best_ids

def sanitize_json(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return [sanitize_json(x) for x in obj.tolist()]
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(x) for x in obj]
    return str(obj)

def write_strict_json(path: Path, data: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(sanitize_json(data), indent=2, allow_nan=False), encoding="utf-8")
    return path

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()
