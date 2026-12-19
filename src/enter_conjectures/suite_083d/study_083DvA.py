#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 083DvA (v6.0-Enter): Multi-GWAS Live Causal Fine-Mapping, Colocalization,
SMR-HEIDI, MetaBrain/Bryois Cell-Type Brain QTLs, Plasma pQTLs, Expanded
rs12705390-Centered 7q22.3 Vascular/Brain Causal Validation (CCDC71L/PIK3CG/
PRKAR2B/NAMPT), S-PrediXcan Ceiling Forensics & Strong-IV MR
================================================================================
Standalone single-file Google Colab & CLI pipeline engineered for the latest
Enter 6-repo ENTER-SIS 2.1 ecosystem and dual-platform epistemic governance:
  - enter-core  (https://github.com/cheungngo/enter-core)   [v2.1.0+ / ENTER-SIS]
  - enter-twas  (https://github.com/cheungngo/enter-twas)   [v3.1.0+]
  - enter-coloc (https://github.com/cheungngo/enter-coloc)  [v3.1.0+]
  - enter-ldsc  (https://github.com/cheungngo/enter-ldsc)   [v3.0.0+]
  - enter-magma (https://github.com/cheungngo/enter-magma)  [v2.0.0+]
  - cgr-enter   (https://github.com/cheungngo/cgr-enter)    [v8.1.0+]
  - Governance & translational inspirations:
      * CGR v2 / Synapse Ledger (https://cgr-v2.grok.me)
      * Stratum Pharmacovigilance & Multi-Arm Platform (https://103-eczema.grok.me)

What is upgraded from v5.0 -> v6.0:
  1. Fix #1 — Deelen 2019 (GCST008599) `chr:pos` -> `rsID` PLINK1 BIM Mapper:
       * Resolves v5.0's `ZERO_CIS_SNPS_EXTRACTED` caused by Deelen 2019 encoding
         its `snp` column as `chr:pos` (e.g. `1:751756`) rather than `rs*`.
       * Builds a fast single-pass GRCh37 `g1000_eur.bim` coordinate index over
         all target cis-windows (5 NAD+ genes + 7q22.3) and maps `(chr, pos, ea, nea)`
         to canonical `rsID`s with strict allele/complement verification, bringing
         Deelen 2019 live into SuSiE-RSS, coloc.abf, SMR-HEIDI, MR, S-PrediXcan,
         and the 7q22.3 locus-wide scan.
  2. Expansion #2 — rs12705390-Centered 7q22.3 (±750 kb) Scan & Full Causal
     Validation of Aortic CCDC71L (`ENSG00000253276`):
       * Centers Ensembl REST gene discovery on `rs12705390` (GRCh38 chr7:106,770,136)
         unioned with verified 7q22.3 neighbors (`CCDC71L` ENSG00000253276, `NAMPT`,
         `PIK3CG`, `PRKAR2B`, `HBP1`, `COG5`, `GPR22`, `DUS4L`, `BCAP29`, `SYPL1`,
         `ATXN7L1`, `CDHR3`).
       * Adds `GTEx_v8_Artery_Coronary` (`QTD000136`) alongside `Artery_Aorta`
         (`QTD000131`), `Adipose_Subcutaneous`, `Whole_Blood`, `Liver`, `GTEx_BA9`,
         `GTEx_Cortex`, and `MetaBrain_Cortex/Cerebellum`.
       * Runs full **SMR-HEIDI + LOIO HEIDI**, **Wakefield p12 x W prior sweep**,
         **Strong-IV & GLS-IVW cis-MR + Steiger**, **SuSiE-RSS fine-mapping**, and
         **Multi-GWAS GWAS-Anchored HyPrColoc** on every 7q22.3 gene–tissue pair
         with `PP.H4 >= 0.50` (and unconditionally on `CCDC71L` in `Artery_Aorta`
         and `Artery_Coronary`).
  3. Expansion #3 — Native ENTER-SIS 2.1 6-Repo Integration & Plan-II Drop Audit:
       * Wires `enter_core.study_stats` (`bh_fdr_array`, `acat_array`, `mr_ivw`,
         `steiger_directionality_test`), `enter_coloc.adapters_v31`, `enter_twas`,
         `enter_ldsc`, `enter_magma`, and `cgr_enter` with live version checks and
         graceful offline fallbacks.
       * Logs per-pair harmonization drop counts (`Exact`, `Allele_Flip`,
         `Strand_Flip`, `Palindrome_Dropped`, `Allele_Mismatch`) per ENTER-TWAS
         Plan-II contracts.
  4. Expansion #4 — CGR v2 & Stratum Cross-GWAS Replication & Stratum Contrast Gate:
       * Synthesizes directional concordance, cross-GWAS colocalization replication,
         and Vascular-vs-Brain-vs-Peripheral stratum separation across `NMNAT2`,
         `NAMPT`, `CCDC71L`, and any other 7q22.3 hit (`PP.H4 >= 0.50`).
  5. Expansion #5 — Ultra-Detailed 28-Section `MASTER_summary.txt`, 14 CSV Tables,
     and 24 Deterministic Unit Tests (`T1-T24`).

Standing Audit Invariants (CGR v2 & Stratum):
  1. BAR_INCREMENT = 0 (computational evidence only; zero silent escalation).
  2. Lifted missingness (`bot_MISS != 0.0`): missing tracks never coerce to 0.0.
  3. Split epistemic gates: Data_Availability, Analysis_Validity, Hypothesis_Result.
  4. Zero import-time side effects: Drive mount & installs run only in bootstrap_runtime().
  5. Colab-safe CLI: _sanitize_cli_argv() strips ipykernel `-f /.../kernel-*.json`.
  6. Emitted-only SHA-256 manifest: hashes only files written in the current run.
================================================================================
"""

from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse
import bz2
import datetime
import gzip
import hashlib
import io
import json

# --- v7.0.0 ENTER-SIS 4.2 Strict RFC 8259 JSON & Safe Tarfile Helpers (Fixes D1 & D4) ---
def _enter_sanitize_json(obj):
    import math as _m
    if isinstance(obj, float):
        return None if (_m.isnan(obj) or _m.isinf(obj)) else obj
    if hasattr(obj, "item") and callable(obj.item):
        try:
            v = obj.item()
            if isinstance(v, float) and (_m.isnan(v) or _m.isinf(v)):
                return None
            return v
        except Exception:
            pass
    if isinstance(obj, dict):
        return {str(k): _enter_sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_enter_sanitize_json(v) for v in obj]
    return obj


def _enter_json_dump_strict(obj, fp, **kwargs):
    kwargs.setdefault("allow_nan", False)
    return json.dump(_enter_sanitize_json(obj), fp, **kwargs)


def _enter_json_dumps_strict(obj, **kwargs):
    kwargs.setdefault("allow_nan", False)
    return json.dumps(_enter_sanitize_json(obj), **kwargs)


def _enter_safe_tar_extract(tf, member, path="."):
    try:
        return tf.extract(member, path=path, filter="data")
    except TypeError:
        return tf.extract(member, path=path)

import lzma
import math
import re
import shutil
import sqlite3
import subprocess
import sys
import inspect
import tarfile
import tempfile
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# ==============================================================================
# 0. GLOBAL CONSTANTS, ENTER 6-REPO STACK, VERIFIED OPEN URLS & DRIVE CACHE MAP
# ==============================================================================
STUDY_ID = "083DvA"
STUDY_VERSION = "v6.1-EnterGenomics"
STUDY_TITLE = (
    "Multi-GWAS Live Causal Fine-Mapping, Colocalization, SMR-HEIDI, MetaBrain/"
    "Bryois Cell-Type Brain QTLs, Plasma pQTLs, Expanded rs12705390-Centered "
    "7q22.3 Vascular/Brain Causal Validation (CCDC71L/PIK3CG/PRKAR2B/NAMPT), "
    "S-PrediXcan Ceiling Forensics & Strong-IV MR"
)
BAR_INCREMENT = 0
USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

MIN_OVERLAP_SNPS = 25
MAX_LD_SNPS = 1200
CIS_WINDOW_BP = 1_000_000
RS12705390_POS_GRCH37 = 106_410_583
RS12705390_POS_GRCH38 = 106_770_136
LOCUSWIDE_7Q22_HALFWIN_BP = 750_000
DEFAULT_QUANT_W = 0.0225  # 0.15^2 standard Wakefield quantitative prior variance
P12_SENSITIVITY_GRID = (1e-6, 1e-5, 5e-5)
W_SENSITIVITY_GRID = (0.0225, 0.04)

ENTER_REPOS: Dict[str, Tuple[str, str]] = {
    "enter_core": ("https://github.com/cheungngo/enter-core.git", ""),
    "enter_twas": ("https://github.com/cheungngo/enter-twas.git", ""),
    "enter_coloc": ("https://github.com/cheungngo/enter-coloc.git", ""),
    "enter_ldsc": ("https://github.com/cheungngo/enter-ldsc.git", ""),
    "enter_magma": ("https://github.com/cheungngo/enter-magma.git", ""),
    "cgr_enter": ("https://github.com/cheungngo/cgr-enter.git", ""),
}

INSPIRATION_PLATFORMS: Dict[str, str] = {
    "CGR_v2_Synapse_Ledger": "https://cgr-v2.grok.me",
    "Stratum_103_Eczema": "https://103-eczema.grok.me",
}

DRIVE_STUDIES_ROOT = Path(os.environ.get("ENTER_STUDIES_ROOT", str(Path.cwd() / "00_Studies")))
LOCAL_FALLBACK_ROOT = Path("./00_Studies_Local")

OPEN_DOWNLOAD_URLS: Dict[str, Any] = {
    "Rosoff2023_mvAge": [
        "https://zenodo.org/records/7926323/files/mvAge.summary.EUR.txt?download=1",
    ],
    "Zenin2019_Healthspan": [
        "https://zenodo.org/records/1302861/files/healthspan_summary.csv.gz?download=1",
    ],
    "Deelen2019_GCST008599_FTP_Base": (
        "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
        "GCST008001-GCST009000/GCST008599/"
    ),
    "eQTLGen_Blood_Full": (
        "https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
        "2019-12-11-cis-eQTLsFDR-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
    ),
    "eQTLGen_Blood_FDR005": (
        "https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/"
        "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
    ),
    "Bryois2022_Base": "https://zenodo.org/records/7276971/files",
    "MetaBrain_Release_Base": "https://download.metabrain.nl/2021-07-23-release",
    "MetaBrain_Files_Index": "https://download.metabrain.nl/files.html",
    "deCODE_Proteomics_Index": "https://download.decode.is/form/folder/proteomics",
    "Ensembl_REST_Base": "https://rest.ensembl.org",
}

BRYOIS_CELL_TYPES: List[Tuple[str, str]] = [
    ("Bryois_Excitatory", "Excitatory.neurons"),
    ("Bryois_Inhibitory", "Inhibitory.neurons"),
    ("Bryois_Astrocytes", "Astrocytes"),
    ("Bryois_Microglia", "Microglia"),
    ("Bryois_Oligodendrocytes", "Oligodendrocytes"),
    ("Bryois_OPCs", "OPCs...COPs"),
    ("Bryois_Endothelial", "Endothelial.cells"),
    ("Bryois_Pericytes", "Pericytes"),
    ("Bryois_Pseudobulk", "pb"),
]

# Verified GTEx v8 QTS000015 eQTL Catalogue IDs (GRCh38)
VERIFIED_GTEX_V8_QTD: Dict[str, str] = {
    "Adipose_Subcutaneous": "QTD000116",
    "Artery_Aorta": "QTD000131",
    "Artery_Coronary": "QTD000136",
    "Brain_Cerebellum": "QTD000156",
    "Brain_Cortex": "QTD000166",
    "Brain_Frontal_Cortex_BA9": "QTD000176",
    "Brain_Frontal_Cortex_BA9_sQTL": "QTD000180",
    "Liver": "QTD000266",
    "Pancreas": "QTD000296",
    "Skin_NotSunExposed": "QTD000311",
    "Skin_SunExposed": "QTD000316",
    "Whole_Blood": "QTD000356",
}

ENGINE_STATE: Dict[str, Any] = {
    "bootstrapped": False,
    "drive_mounted": False,
    "sources": {k: "UNINITIALIZED" for k in ENTER_REPOS},
    "versions": {k: "UNAVAILABLE" for k in ENTER_REPOS},
    "modules": {k: None for k in ENTER_REPOS},
    "sis2_contracts": {},
    "has_pysam": False,
    "pysam_version": "",
    "has_curl": False,
    "has_r_susieR": False,
    "r_susieR_version": "",
}


def _log(msg: str) -> None:
    ts = datetime.datetime.now().strftime("%H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def get_studies_root() -> Path:
    if DRIVE_STUDIES_ROOT.exists():
        return DRIVE_STUDIES_ROOT
    LOCAL_FALLBACK_ROOT.mkdir(parents=True, exist_ok=True)
    return LOCAL_FALLBACK_ROOT


def get_shared_cache_paths(studies_root: Optional[Path] = None) -> Dict[str, Path]:
    root = studies_root or get_studies_root()
    study_base = root / "083_Longevity_ThreeArm"
    return {
        "studies_root": root,
        "study_base": study_base,
        "qtl_cache": study_base / "qtl_cache",
        "decode_pqtl_dir": study_base / "qtl_cache" / "decode_pqtl",
        "ukb_ppp_dir": study_base / "qtl_cache" / "ukb_ppp",
        "ld_cache": study_base / "qtl_cache" / "ld_cache",
        "z_gwas": root / "Z_GWAS",
        "z_ld": root / "Z_LD",
        "z_twas": root / "Z_TWAS",
        "z_proximity": root / "Z_proximity",
        "z_enter_twas": root / "Z_enter_twas",
        "plink_eur_prefix": root / "082_Depression_symptoms" / "082AvB_data" / "ref_1000g_eur" / "g1000_eur",
        "plink_eur_alt": root / "Z_LD" / "g1000_eur",
        "bryois_snp_pos_shared": root / "104_Maca_Fatigue_Avolition" / "104AvA_data" / "cache_v4" / "bryois2022_snp_pos.txt.gz",
        "ageing_086": root / "086_PsyDx_Rerun",
        "sibling_074": root / "074_SCZ_Atherosclerosis",
        "sibling_102": root / "102_CGR_Synaptogenesis",
        "tmp_stage": Path(f"/tmp/{STUDY_ID}_v6_stage"),
    }


def _bootstrap_repo(
    pkg_name: str,
    repo_url: str,
    ref: Optional[str],
    allow_install: bool,
    upgrade_repos: bool = False,
) -> Tuple[str, Optional[Any], str]:
    def _try_import() -> Tuple[Optional[Any], str]:
        try:
            mod = __import__(pkg_name)
            ver = str(getattr(mod, "__version__", getattr(getattr(mod, "_version", None), "__version__", "installed")))
            return mod, ver
        except Exception:
            return None, "UNAVAILABLE"

    mod, ver = _try_import()
    if mod is not None and not upgrade_repos:
        return "PREINSTALLED", mod, ver
    if not allow_install:
        return ("PREINSTALLED" if mod is not None else "OFFLINE_FALLBACK"), mod, ver

    target = f"git+{repo_url}" + (f"@{ref}" if ref else "")
    pip_cmd = [sys.executable, "-m", "pip", "install", "-q", "--no-deps"]
    if upgrade_repos:
        pip_cmd.append("--upgrade")
    pip_cmd.append(target)
    try:
        proc = subprocess.run(pip_cmd, capture_output=True, text=True, timeout=120)
        if proc.returncode == 0:
            if pkg_name in sys.modules:
                del sys.modules[pkg_name]
            mod, ver = _try_import()
            if mod is not None:
                return ("PIP_GITHUB_UPGRADED" if upgrade_repos else "PIP_GITHUB_MAIN"), mod, ver
    except Exception:
        pass

    if mod is not None:
        return "PREINSTALLED_FALLBACK", mod, ver

    try:
        zip_url = repo_url.replace(".git", "") + "/archive/refs/heads/main.zip"
        stage = Path(f"/tmp/enter_repos_stage/{pkg_name}")
        stage.mkdir(parents=True, exist_ok=True)
        req = urllib.request.Request(zip_url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=30) as resp:
            raw = resp.read()
        with zipfile.ZipFile(io.BytesIO(raw)) as zf:
            zf.extractall(stage)
        for sub in stage.iterdir():
            if sub.is_dir():
                for p_add in (sub / "src", sub):
                    if p_add.exists() and str(p_add) not in sys.path:
                        sys.path.insert(0, str(p_add))
        mod, ver = _try_import()
        if mod is not None:
            return "ZIP_MAIN_SYSPATH", mod, ver
    except Exception:
        pass

    return "BUILTIN_AUDIT_FALLBACK", None, "UNAVAILABLE"


def _probe_sis2_contracts() -> Dict[str, Any]:
    """Probe ENTER-SIS 2.0/2.1 submodules across all 6 Enter repos without raising."""
    probes: Dict[str, Tuple[str, str]] = {
        "enter_core_study_stats": ("enter_core.study_stats", "acat_array"),
        "enter_core_bh_fdr": ("enter_core.study_stats", "bh_fdr_array"),
        "enter_coloc_v31": ("enter_coloc.adapters_v31", "coloc_abf_arrays"),
        "enter_twas_plan_ii": ("enter_twas.plan_ii_contracts", "SampleSizeContract"),
        "enter_ldsc_sis2": ("enter_ldsc.sis2_audit", "LDExecutionCertificate"),
        "enter_magma_bh": ("enter_magma", "bh_fdr_array"),
        "cgr_enter_hyp_compiler": ("cgr_enter.hypothesis_compiler", "HypothesisSpec"),
    }
    out: Dict[str, Any] = {}
    for label, (mod_path, attr) in probes.items():
        try:
            m = __import__(mod_path, fromlist=[attr])
            out[label] = hasattr(m, attr)
        except Exception:
            out[label] = False
    return out


def _bootstrap_pysam(allow_install: bool) -> Tuple[bool, str]:
    try:
        import pysam  # type: ignore
        return True, str(getattr(pysam, "__version__", "installed"))
    except Exception:
        pass
    if not allow_install:
        return False, ""
    try:
        proc = subprocess.run(
            [sys.executable, "-m", "pip", "install", "-q", "pysam"],
            capture_output=True, text=True, timeout=180,
        )
        if proc.returncode == 0:
            import pysam  # type: ignore
            return True, str(getattr(pysam, "__version__", "installed"))
    except Exception:
        pass
    return False, ""


def _probe_r_susie() -> Tuple[bool, str]:
    if shutil.which("Rscript") is None:
        return False, ""
    try:
        proc = subprocess.run(
            ["Rscript", "-e", "cat(as.character(packageVersion('susieR')))"],
            capture_output=True, text=True, timeout=15,
        )
        if proc.returncode == 0 and proc.stdout.strip():
            return True, proc.stdout.strip()
    except Exception:
        pass
    return False, ""


def bootstrap_runtime(
    mount_drive: bool = True,
    allow_install: bool = True,
    upgrade_repos: bool = False,
) -> Dict[str, Any]:
    if mount_drive and os.path.exists("/content") and not os.path.exists("/content/drive/MyDrive"):
        try:
            from google.colab import drive  # type: ignore
            drive.mount("/content/drive")
            ENGINE_STATE["drive_mounted"] = True
        except Exception:
            ENGINE_STATE["drive_mounted"] = False
    else:
        ENGINE_STATE["drive_mounted"] = os.path.exists("/content/drive/MyDrive")

    for pkg_name, (repo_url, ref) in ENTER_REPOS.items():
        src, mod, ver = _bootstrap_repo(
            pkg_name, repo_url, ref or None,
            allow_install=allow_install, upgrade_repos=upgrade_repos,
        )
        ENGINE_STATE["sources"][pkg_name] = src
        ENGINE_STATE["modules"][pkg_name] = mod
        ENGINE_STATE["versions"][pkg_name] = ver

    ENGINE_STATE["sis2_contracts"] = _probe_sis2_contracts()
    has_pysam, pysam_ver = _bootstrap_pysam(allow_install=allow_install)
    ENGINE_STATE["has_pysam"] = has_pysam
    ENGINE_STATE["pysam_version"] = pysam_ver
    ENGINE_STATE["has_curl"] = shutil.which("curl") is not None

    has_r, r_ver = _probe_r_susie()
    ENGINE_STATE["has_r_susieR"] = has_r
    ENGINE_STATE["r_susieR_version"] = r_ver
    ENGINE_STATE["bootstrapped"] = True
    return ENGINE_STATE


# ==============================================================================
# 1. LIFTED MISSINGNESS, ENTER-SIS 2.1 PRIMITIVES, STREAMING & MANIFEST
# ==============================================================================
class StructuredMissing:
    __slots__ = ("reason", "detail")

    def __init__(self, reason: str, detail: str = "") -> None:
        self.reason = str(reason)
        self.detail = str(detail)

    @property
    def is_missing(self) -> bool:
        return True

    def __bool__(self) -> bool:
        return False

    def __repr__(self) -> str:
        return f"bot_MISS({self.reason})"


def is_val_missing(val: Any) -> bool:
    if val is None or isinstance(val, StructuredMissing):
        return True
    if getattr(val, "is_missing", False) is True:
        return True
    if isinstance(val, (float, np.floating)) and (math.isnan(float(val)) or math.isinf(float(val))):
        return True
    return False


def acat_combine_pvalues(pvals: Sequence[float], weights: Optional[Sequence[float]] = None) -> Tuple[float, str]:
    arr = np.asarray([float(p) for p in pvals if not is_val_missing(p)], dtype=np.float64)
    if arr.size == 0:
        return float("nan"), "EMPTY_BOT_MISS"
    arr = np.clip(arr, 1e-300, 1.0 - 1e-15)

    # Prefer enter_core.study_stats.acat_array (v2.1.0+) first, then enter_magma / enter_twas
    try:
        from enter_core import study_stats as ec_ss  # type: ignore
        if hasattr(ec_ss, "acat_array"):
            res = ec_ss.acat_array(arr) if weights is None else ec_ss.acat_array(arr, np.asarray(weights, dtype=np.float64))
            val = float(getattr(res, "p_value", res))
            if np.isfinite(val):
                return float(np.clip(val, 1e-300, 1.0)), "enter_core.study_stats.acat_array"
    except Exception:
        pass

    for pkg, fn_path in (
        ("enter_core", ("combine", "acat", "acat")),
        ("enter_core", ("acat",)),
        ("enter_magma", ("acat_array",)),
        ("enter_twas", ("ld_audit", "cauchy_acat")),
    ):
        mod = ENGINE_STATE["modules"].get(pkg)
        if mod is not None:
            obj = mod
            ok = True
            for attr in fn_path:
                obj = getattr(obj, attr, None)
                if obj is None:
                    ok = False
                    break
            if ok and callable(obj):
                try:
                    res = obj(arr) if weights is None else obj(arr, weights)
                    val = float(getattr(res, "p_value", res))
                    if np.isfinite(val):
                        return float(np.clip(val, 1e-300, 1.0)), f"{pkg}.{'.'.join(fn_path)}"
                except Exception:
                    pass

    w = np.ones(arr.size, dtype=np.float64) / arr.size if weights is None else np.asarray(weights, dtype=np.float64)
    w = w / np.sum(w)
    terms = np.where(arr < 1e-15, w / (arr * math.pi), w * np.tan((0.5 - arr) * math.pi))
    t_stat = float(np.sum(terms))
    p_out = float(1.0 / (t_stat * math.pi)) if t_stat > 1e15 else float(0.5 - math.atan(t_stat) / math.pi)
    return float(np.clip(p_out, 1e-300, 1.0)), "builtin_exact_cauchy_acat"


def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full(p.shape, np.nan, dtype=np.float64)
    valid = np.isfinite(p) & (p >= 0.0) & (p <= 1.0)
    m = int(np.sum(valid))
    if m == 0:
        return out
    try:
        from enter_core import study_stats as ec_ss  # type: ignore
        if hasattr(ec_ss, "bh_fdr_array"):
            q_valid = np.asarray(ec_ss.bh_fdr_array(p[valid]), dtype=np.float64)
            if q_valid.shape == (m,) and np.all(np.isfinite(q_valid)):
                out[valid] = np.clip(q_valid, 0.0, 1.0)
                return out
    except Exception:
        pass
    em = ENGINE_STATE["modules"].get("enter_magma")
    if em is not None and hasattr(em, "bh_fdr_array"):
        try:
            q_valid = np.asarray(em.bh_fdr_array(p[valid]), dtype=np.float64)
            if q_valid.shape == (m,) and np.all(np.isfinite(q_valid)):
                out[valid] = np.clip(q_valid, 0.0, 1.0)
                return out
        except Exception:
            pass
    pv = p[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / np.arange(1, m + 1, dtype=np.float64)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    inv = np.empty_like(q)
    inv[order] = q
    out[valid] = inv
    return out


class _PrefixBufferedReader(io.RawIOBase):
    """Prepends an already-read byte prefix back onto a binary stream without requiring seek()."""

    def __init__(self, prefix: bytes, inner: Any) -> None:
        self._buf = prefix
        self._inner = inner

    def readable(self) -> bool:
        return True

    def readinto(self, b: bytearray) -> int:
        n = len(b)
        if self._buf:
            take = min(n, len(self._buf))
            b[:take] = self._buf[:take]
            self._buf = self._buf[take:]
            return take
        chunk = self._inner.read(n)
        if not chunk:
            return 0
        b[: len(chunk)] = chunk
        return len(chunk)

    def close(self) -> None:
        try:
            self._inner.close()
        except Exception:
            pass
        super().close()


def open_gwas_text_stream(path: Path, max_gzip_peel: int = 4) -> io.TextIOBase:
    """Magic-byte aware GWAS/QTL streamer handling ZIP, BZip2, XZ, plain text, and nested/stubbed gzip."""
    with open(path, "rb") as fh:
        magic = fh.read(6)
    if magic.startswith(b"PK\x03\x04"):
        zf = zipfile.ZipFile(path, "r")
        names = [n for n in zf.namelist() if not n.endswith("/") and not n.startswith("__MACOSX")]
        if not names:
            raise ValueError(f"Empty zip archive: {path}")
        return io.TextIOWrapper(zf.open(names[0], "r"), encoding="utf-8", errors="replace")
    if magic.startswith(b"BZh"):
        return bz2.open(path, "rt", encoding="utf-8", errors="replace")
    if magic.startswith(b"\xfd7zXZ\x00"):
        return lzma.open(path, "rt", encoding="utf-8", errors="replace")
    if magic.startswith(b"\x1f\x8b"):
        raw_fh: Any = open(path, "rb")
        for _ in range(max_gzip_peel):
            gz = gzip.GzipFile(fileobj=raw_fh, mode="rb")
            first2 = gz.read(2)
            if first2 == b"\x1f\x8b":
                raw_fh = io.BufferedReader(_PrefixBufferedReader(first2, gz))
                continue
            wrapped = io.BufferedReader(_PrefixBufferedReader(first2, gz))
            return io.TextIOWrapper(wrapped, encoding="utf-8", errors="replace")
        return io.TextIOWrapper(raw_fh, encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def fetch_url_text(url: str, timeout_sec: int = 30, accept_json: bool = False) -> Tuple[Optional[str], str]:
    headers = {"User-Agent": USER_AGENT}
    if accept_json:
        headers["Accept"] = "application/json"
    try:
        req = urllib.request.Request(url, headers=headers)
        with urllib.request.urlopen(req, timeout=timeout_sec) as resp:
            return resp.read().decode("utf-8", errors="replace"), "OK"
    except urllib.error.HTTPError as he:
        return None, f"HTTP_{he.code}"
    except Exception as ex:
        return None, f"{type(ex).__name__}:{str(ex)[:60]}"


def probe_url_exists(url: str, timeout_sec: int = 15) -> bool:
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=timeout_sec) as resp:
            return 200 <= int(getattr(resp, "status", 200)) < 400
    except Exception:
        return False


def download_file_resumable(
    urls: Sequence[str],
    dest: Path,
    min_bytes: int = 1024,
    timeout_sec: int = 360,
    retry_delays: Sequence[int] = (5, 15, 45),
) -> Tuple[bool, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return True, "LOCAL_EXISTING"

    part = dest.with_suffix(dest.suffix + ".part")
    last_err = "NO_URLS"
    for url in urls:
        for attempt in range(len(retry_delays) + 1):
            if ENGINE_STATE.get("has_curl") or shutil.which("curl"):
                try:
                    cmd = [
                        "curl", "-4", "-fSL", "-C", "-",
                        "-A", USER_AGENT,
                        "--connect-timeout", "20",
                        "--max-time", str(timeout_sec),
                        "-o", str(part), url,
                    ]
                    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec + 15)
                    if proc.returncode == 0 and part.exists() and part.stat().st_size >= min_bytes:
                        shutil.move(str(part), str(dest))
                        return True, f"CURL_OK({url})"
                    err_s = (proc.stderr or "")[:100]
                    last_err = f"curl_rc={proc.returncode}:{err_s}"
                    if ("503" in err_s or "429" in err_s or "502" in err_s) and attempt < len(retry_delays):
                        time.sleep(retry_delays[attempt])
                        continue
                except Exception as ex:
                    last_err = f"curl_exc={type(ex).__name__}"

            try:
                req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
                with urllib.request.urlopen(req, timeout=60) as resp, open(part, "wb") as out_fh:
                    shutil.copyfileobj(resp, out_fh, length=1 << 20)
                if part.exists() and part.stat().st_size >= min_bytes:
                    shutil.move(str(part), str(dest))
                    return True, f"URLLIB_OK({url})"
            except urllib.error.HTTPError as he:
                last_err = f"urllib_HTTP_{he.code}"
                if he.code in (429, 502, 503, 504) and attempt < len(retry_delays):
                    time.sleep(retry_delays[attempt])
                    continue
            except Exception as ex:
                last_err = f"urllib_exc={type(ex).__name__}:{str(ex)[:60]}"

            if part.exists():
                try:
                    part.unlink()
                except Exception:
                    pass
            break
    return False, f"DOWNLOAD_FAILED({last_err})"


def find_cached_file(search_dirs: Sequence[Path], patterns: Sequence[str], max_depth: int = 2) -> Optional[Path]:
    for base in search_dirs:
        if not base.exists() or not base.is_dir():
            continue
        try:
            entries = list(base.iterdir())
        except Exception:
            continue
        for entry in entries:
            if entry.is_file():
                low = entry.name.lower()
                if any(pat.lower() in low for pat in patterns):
                    return entry
        if max_depth >= 2:
            for entry in entries:
                if entry.is_dir():
                    try:
                        for sub in entry.iterdir():
                            if sub.is_file():
                                low = sub.name.lower()
                                if any(pat.lower() in low for pat in patterns):
                                    return sub
                    except Exception:
                        continue
    return None


def find_all_matching_files(search_dirs: Sequence[Path], patterns: Sequence[str], max_depth: int = 2) -> List[Path]:
    found: List[Path] = []
    seen = set()
    for base in search_dirs:
        if not base.exists() or not base.is_dir():
            continue
        try:
            entries = list(base.iterdir())
        except Exception:
            continue
        for entry in entries:
            if entry.is_file():
                low = entry.name.lower()
                if any(pat.lower() in low for pat in patterns) and str(entry) not in seen:
                    found.append(entry)
                    seen.add(str(entry))
            elif max_depth >= 2 and entry.is_dir():
                try:
                    for sub in entry.iterdir():
                        if sub.is_file():
                            low = sub.name.lower()
                            if any(pat.lower() in low for pat in patterns) and str(sub) not in seen:
                                found.append(sub)
                                seen.add(str(sub))
                except Exception:
                    continue
    return sorted(found)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def make_fresh_run_dir(base_out: Path, study_id: str, out_dir_override: Optional[Path] = None) -> Tuple[Path, str]:
    run_id = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir = Path(out_dir_override) if out_dir_override is not None else (base_out / f"{study_id}_v6_out" / f"run_{run_id}")
    (out_dir / "tables").mkdir(parents=True, exist_ok=True)
    return out_dir, run_id


def emit_csv(df: pd.DataFrame, out_dir: Path, filename: str, emitted: List[Path]) -> Path:
    dest = out_dir / "tables" / filename
    df.to_csv(dest, index=False)
    emitted.append(dest)
    return dest


def write_emitted_manifest(
    out_dir: Path,
    run_id: str,
    emitted_files: Sequence[Path],
    extra: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    files_map: Dict[str, Dict[str, Any]] = {}
    for fp in emitted_files:
        if fp.exists() and fp.is_file():
            files_map[fp.name] = {
                "relative_path": str(fp.relative_to(out_dir)),
                "bytes": fp.stat().st_size,
                "sha256": sha256_file(fp),
            }
    manifest: Dict[str, Any] = {
        "study_id": STUDY_ID,
        "study_version": STUDY_VERSION,
        "run_id": run_id,
        "bar_increment": BAR_INCREMENT,
        "enter_sources": dict(ENGINE_STATE["sources"]),
        "enter_versions": dict(ENGINE_STATE["versions"]),
        "sis2_contracts": dict(ENGINE_STATE["sis2_contracts"]),
        "inspirations": dict(INSPIRATION_PLATFORMS),
        "emitted_count": len(files_map),
        "files": files_map,
    }
    if extra:
        manifest.update(extra)
    mpath = out_dir / f"{STUDY_ID}_v6_manifest.json"
    mpath.write_text(_enter_json_dumps_strict(manifest, indent=2), encoding="utf-8")
    return manifest


def format_master_summary(
    study_id: str,
    study_title: str,
    run_id: str,
    out_dir: Path,
    live_mode: bool,
    sections: Sequence[Tuple[str, str]],
) -> str:
    lines: List[str] = [
        "=" * 112,
        f"STUDY {study_id} ({STUDY_VERSION}) — MASTER AUDIT & LIVE ANALYTICAL SUMMARY",
        f"Title      : {study_title}",
        f"Run ID     : {run_id}",
        f"Output Dir : {out_dir}",
        f"Live Mode  : {live_mode} | BAR_INCREMENT={BAR_INCREMENT} | bot_MISS!=0.0 | MIN_OVERLAP={MIN_OVERLAP_SNPS}",
        f"Platforms  : CGR v2 ({INSPIRATION_PLATFORMS['CGR_v2_Synapse_Ledger']}) & Stratum ({INSPIRATION_PLATFORMS['Stratum_103_Eczema']})",
        "=" * 112,
        "",
    ]
    for idx, (heading, body) in enumerate(sections):
        lines.append(f"[SECTION {idx:02d}] {heading}")
        lines.append("-" * 112)
        lines.append(body.rstrip())
        lines.append("")
    return "\n".join(lines) + "\n"


def _sanitize_cli_argv(argv: Optional[Sequence[str]] = None) -> List[str]:
    if argv is None:
        prog = str(sys.argv[0]) if sys.argv else ""
        if (
            "ipykernel" in sys.modules
            or "google.colab" in sys.modules
            or "colab_kernel_launcher" in prog
            or "ipykernel_launcher" in prog
        ):
            return []
        raw = list(sys.argv[1:])
    else:
        raw = list(argv)

    cleaned: List[str] = []
    i = 0
    while i < len(raw):
        tok = str(raw[i])
        if tok in ("-f", "--f") and i + 1 < len(raw):
            nxt = str(raw[i + 1])
            if nxt.endswith(".json") or "kernel-" in nxt or "jupyter" in nxt:
                i += 2
                continue
        if tok.startswith("--f=") or (tok.endswith(".json") and "kernel-" in tok):
            i += 1
            continue
        cleaned.append(tok)
        i += 1
    return cleaned


def _df_to_text_table(df: pd.DataFrame, max_rows: int = 120) -> str:
    if df is None or df.empty:
        return "(no rows emitted)"
    return df.head(max_rows).to_string(index=False)


# ==============================================================================
# 2. TARGET LOCI, EXPANDED 7q22.3 NEIGHBORHOOD, BIM MAPPER, QTL LOADERS & LD
# ==============================================================================
NAD_SALVAGE_LOCI: Dict[str, Dict[str, Any]] = {
    "NMNAT2":  {"ensembl": "ENSG00000157064", "chr": "1",  "tss_grch37": 183217507, "tss_grch38": 183248371, "arm": "Arm2_PrimaryAnchor", "twas_z_paper": 8.03},
    "PNP":     {"ensembl": "ENSG00000198805", "chr": "14", "tss_grch37": 20937538,  "tss_grch38": 20469379,  "arm": "Arm2_NAD_Salvage",   "twas_z_paper": 3.41},
    "ENPP1":   {"ensembl": "ENSG00000197594", "chr": "6",  "tss_grch37": 132129150, "tss_grch38": 131807994, "arm": "Arm2_NAD_Salvage",   "twas_z_paper": 2.85},
    "NADSYN1": {"ensembl": "ENSG00000172890", "chr": "11", "tss_grch37": 71163596,  "tss_grch38": 71452550,  "arm": "Arm2_NAD_Salvage",   "twas_z_paper": 2.62},
    "NAMPT":   {"ensembl": "ENSG00000105835", "chr": "7",  "tss_grch37": 105888744, "tss_grch38": 106248297, "arm": "Arm2_NAD_Salvage",   "twas_z_paper": 3.12},
}

# Verified 7q22.3 protein-coding neighborhood around rs12705390 (GRCh38 chr7:106,770,136)
# Note: CCDC71L verified Ensembl ID from Ensembl REST is ENSG00000253276
CANONICAL_7Q22_GENES: Dict[str, str] = {
    "NAMPT":   "ENSG00000105835",
    "CCDC71L": "ENSG00000253276",
    "PIK3CG":  "ENSG00000105851",
    "PRKAR2B": "ENSG00000005249",
    "HBP1":    "ENSG00000105856",
    "COG5":    "ENSG00000164597",
    "GPR22":   "ENSG00000172209",
    "DUS4L":   "ENSG00000174227",
    "BCAP29":  "ENSG00000075790",
    "SYPL1":   "ENSG00000008282",
    "ATXN7L1": "ENSG00000146776",
    "CDHR3":   "ENSG00000128536",
}

TARGET_CHRS = sorted({meta["chr"] for meta in NAD_SALVAGE_LOCI.values()}, key=int)
TARGET_ENSEMBL_SET = {meta["ensembl"] for meta in NAD_SALVAGE_LOCI.values()}
TARGET_SYMBOL_TO_ENSEMBL = {g: meta["ensembl"] for g, meta in NAD_SALVAGE_LOCI.items()}
TARGET_ENSEMBL_TO_SYMBOL = {meta["ensembl"]: g for g, meta in NAD_SALVAGE_LOCI.items()}

GWAS_SOURCES: List[Dict[str, Any]] = [
    {"id": "Timmers2019_Lifespan",   "patterns": ["lifespan_hg38", "timmers", "lifespan"],               "build": "GRCh38", "n_default": 1012240, "effect_polarity":  1.0, "doi": "10.7488/ds/2463",            "auto_download": False},
    {"id": "Rosoff2023_mvAge",       "patterns": ["mvage", "rosoff"],                                    "build": "GRCh37", "n_default": 1900000, "effect_polarity":  1.0, "doi": "10.1038/s41588-023-01551-3", "auto_download": True, "dest_name": "mvAge.summary.EUR.txt.gz"},
    {"id": "Zenin2019_Healthspan",   "patterns": ["healthspan_summary", "zenin", "healthspan"],          "build": "GRCh37", "n_default": 300447,  "effect_polarity": -1.0, "doi": "10.5281/zenodo.1302861",     "auto_download": True, "dest_name": "healthspan_summary.csv.gz"},
    {"id": "Deelen2019_Longevity99", "patterns": ["gcst008599", "deelen2019", "deelen", "longevity99"],  "build": "GRCh37", "n_default": 28967,   "effect_polarity":  1.0, "doi": "10.1038/s41467-019-11558-2", "auto_download": True, "dest_name": "Deelen2019_GCST008599.tsv.gz", "dynamic_ebi_ftp": True},
]

QTL_SOURCES: List[Dict[str, Any]] = [
    {"id": "GTEx_v8_BA9",            "stratum": "Brain_Primary",    "tissue": "Brain_Frontal_Cortex_BA9",      "type": "eQTL", "qts": "QTS000015", "qtd": VERIFIED_GTEX_V8_QTD["Brain_Frontal_Cortex_BA9"],      "file_suffix": ".all.tsv.gz", "n_approx": 175,   "local_patterns": ["qtd000176", "gtex_ba9"]},
    {"id": "GTEx_v8_BA9_sQTL",       "stratum": "Brain_Splicing",   "tissue": "Brain_Frontal_Cortex_BA9_sQTL", "type": "sQTL", "qts": "QTS000015", "qtd": VERIFIED_GTEX_V8_QTD["Brain_Frontal_Cortex_BA9_sQTL"], "file_suffix": ".cc.tsv.gz",  "n_approx": 175,   "local_patterns": ["qtd000180", "gtex_ba9_sqtl"]},
    {"id": "GTEx_v8_Cortex",         "stratum": "Brain_Replicate",  "tissue": "Brain_Cortex",                  "type": "eQTL", "qts": "QTS000015", "qtd": VERIFIED_GTEX_V8_QTD["Brain_Cortex"],                  "file_suffix": ".all.tsv.gz", "n_approx": 205,   "local_patterns": ["qtd000166", "gtex_cortex"]},
    {"id": "GTEx_v8_Cerebellum",     "stratum": "Brain_Replicate",  "tissue": "Brain_Cerebellum",              "type": "eQTL", "qts": "QTS000015", "qtd": VERIFIED_GTEX_V8_QTD["Brain_Cerebellum"],              "file_suffix": ".all.tsv.gz", "n_approx": 209,   "local_patterns": ["qtd000156", "gtex_cerebellum"]},
    {"id": "GTEx_v8_Whole_Blood",    "stratum": "Peripheral_Blood", "tissue": "Whole_Blood",                   "type": "eQTL", "qts": "QTS000015", "qtd": VERIFIED_GTEX_V8_QTD["Whole_Blood"],                   "file_suffix": ".all.tsv.gz", "n_approx": 670,   "local_patterns": ["qtd000356", "gtex_blood"]},
    {"id": "GTEx_v8_Liver",          "stratum": "Metabolic_Control","tissue": "Liver",                         "type": "eQTL", "qts": "QTS000015", "qtd": VERIFIED_GTEX_V8_QTD["Liver"],                         "file_suffix": ".all.tsv.gz", "n_approx": 208,   "local_patterns": ["qtd000266", "gtex_liver"]},
    {"id": "eQTLGen_Blood",          "stratum": "Peripheral_Blood", "tissue": "Whole_Blood",                   "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 31684, "local_patterns": ["eqtlgen_5genes", "eqtlgen", "cis-eqtlsfdr"]},
    {"id": "Bryois_Excitatory",      "stratum": "Brain_CellType",   "tissue": "Excitatory.neurons",            "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Inhibitory",      "stratum": "Brain_CellType",   "tissue": "Inhibitory.neurons",            "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Astrocytes",      "stratum": "Brain_CellType",   "tissue": "Astrocytes",                    "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Microglia",       "stratum": "Brain_CellType",   "tissue": "Microglia",                     "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Oligodendrocytes","stratum": "Brain_CellType",   "tissue": "Oligodendrocytes",              "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_OPCs",            "stratum": "Brain_CellType",   "tissue": "OPCs...COPs",                   "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Endothelial",     "stratum": "Brain_CellType",   "tissue": "Endothelial.cells",             "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Pericytes",       "stratum": "Brain_CellType",   "tissue": "Pericytes",                     "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "Bryois_Pseudobulk",      "stratum": "Brain_Replicate",  "tissue": "pb",                            "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 192,   "local_patterns": ["bryois2022_5genes_v4", "bryois2022_5genes"]},
    {"id": "MetaBrain_Cortex",       "stratum": "Brain_Primary",    "tissue": "Cortex",                        "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 2683,  "local_patterns": ["metabrain_5genes", "cortex-eur", "metabrain_cortex"]},
    {"id": "MetaBrain_BasalGanglia", "stratum": "Brain_Replicate",  "tissue": "BasalGanglia",                  "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 208,   "local_patterns": ["metabrain_5genes", "basalganglia-eur"]},
    {"id": "MetaBrain_Cerebellum",   "stratum": "Brain_Replicate",  "tissue": "Cerebellum",                    "type": "eQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 492,   "local_patterns": ["metabrain_5genes", "cerebellum-eur"]},
    {"id": "deCODE_SomaScan_Plasma", "stratum": "Plasma_pQTL",      "tissue": "Plasma",                        "type": "pQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 35559, "local_patterns": ["decode_pqtl_5genes", "decode_somascan"]},
    {"id": "UKB_PPP_Plasma",         "stratum": "Plasma_pQTL",      "tissue": "Plasma",                        "type": "pQTL", "qts": None,        "qtd": None,                                                  "file_suffix": "",            "n_approx": 54219, "local_patterns": ["ukb_ppp_5genes", "ukb_ppp", "nmnat2_pqtl", "nampt_pqtl"]},
]

# Expanded 7q22.3 tissues (now including Artery_Coronary QTD000136)
LOCUSWIDE_7Q22_GTEX_TRACKS: List[Tuple[str, str, str, int]] = [
    ("GTEx_v8_Artery_Aorta",         "Vascular_Primary",   VERIFIED_GTEX_V8_QTD["Artery_Aorta"],             387),
    ("GTEx_v8_Artery_Coronary",      "Vascular_Replicate", VERIFIED_GTEX_V8_QTD["Artery_Coronary"],          213),
    ("GTEx_v8_Adipose_Subcutaneous", "Vascular_Metabolic", VERIFIED_GTEX_V8_QTD["Adipose_Subcutaneous"],     581),
    ("GTEx_v8_Whole_Blood",          "Peripheral_Blood",   VERIFIED_GTEX_V8_QTD["Whole_Blood"],              670),
    ("GTEx_v8_Liver",                "Metabolic_Control",  VERIFIED_GTEX_V8_QTD["Liver"],                    208),
    ("GTEx_v8_BA9",                  "Brain_Primary",      VERIFIED_GTEX_V8_QTD["Brain_Frontal_Cortex_BA9"], 175),
    ("GTEx_v8_Cortex",               "Brain_Replicate",    VERIFIED_GTEX_V8_QTD["Brain_Cortex"],             205),
]


def _align_alleles(
    ea1: str,
    nea1: str,
    ea2: str,
    nea2: str,
    eaf1: float = np.nan,
    eaf2: float = np.nan,
) -> Tuple[Optional[int], str]:
    """Strict allele alignment without Z-sign leakage; drops ambiguous palindromes and |EAF1-EAF2|>0.15."""
    a1, b1 = str(ea1).upper().strip(), str(nea1).upper().strip()
    a2, b2 = str(ea2).upper().strip(), str(nea2).upper().strip()
    if not (a1 and b1 and a2 and b2):
        return None, "MISSING_ALLELES"
    palindromic = {a1, b1} in ({"A", "T"}, {"C", "G"})
    if palindromic:
        if not np.isfinite(eaf1) or (0.42 <= eaf1 <= 0.58):
            return None, "AMBIGUOUS_PALINDROME"
    sign: Optional[int] = None
    reason = "ALLELE_MISMATCH"
    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    ca1, cb1 = comp.get(a1, ""), comp.get(b1, "")
    if a1 == a2 and b1 == b2:
        sign, reason = 1, "EXACT_MATCH"
    elif a1 == b2 and b1 == a2:
        sign, reason = -1, "ALLELE_FLIP"
    elif ca1 == a2 and cb1 == b2:
        sign, reason = 1, "STRAND_MATCH"
    elif ca1 == b2 and cb1 == a2:
        sign, reason = -1, "STRAND_FLIP"
    if sign is None:
        return None, reason
    if palindromic and np.isfinite(eaf1) and np.isfinite(eaf2):
        eff_eaf2 = eaf2 if sign == 1 else (1.0 - eaf2)
        if abs(eaf1 - eff_eaf2) > 0.15:
            return None, "PALINDROME_EAF_DISCORDANT"
    return sign, reason


def build_bim_chrpos_map(
    plink_prefix: Optional[Path],
    chr_windows: Dict[str, List[Tuple[str, int, int]]],
) -> Dict[Tuple[str, int], List[Tuple[str, str, str]]]:
    """
    v6.0 Fix #1: Build a compact (chr, pos) -> [(rsid, a1, a2)] map from the GRCh37
    PLINK1 `.bim` file strictly within target cis-windows so `chr:pos`-keyed GWAS
    (such as Deelen 2019 GCST008599) map cleanly to canonical `rsID`s.
    """
    if plink_prefix is None:
        return {}
    bim_fp = plink_prefix.with_suffix(".bim")
    if not bim_fp.exists():
        return {}
    chr_bounds: Dict[str, Tuple[int, int]] = {}
    for c, wlist in chr_windows.items():
        lo = min(s for _, s, _ in wlist)
        hi = max(e for _, _, e in wlist)
        chr_bounds[c] = (lo, hi)

    coord_map: Dict[Tuple[str, int], List[Tuple[str, str, str]]] = {}
    with open(bim_fp, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 6:
                continue
            c = parts[0].replace("chr", "")
            b = chr_bounds.get(c)
            if b is None:
                continue
            try:
                pos = int(parts[3])
            except Exception:
                continue
            if b[0] <= pos <= b[1]:
                rs = parts[1].strip()
                if rs.startswith("rs"):
                    coord_map.setdefault((c, pos), []).append((rs, parts[4].upper(), parts[5].upper()))
    return coord_map


def _resolve_rsid_from_bim(
    c: str,
    pos: int,
    ea: str,
    nea: str,
    eaf: float,
    bim_map: Dict[Tuple[str, int], List[Tuple[str, str, str]]],
) -> Optional[str]:
    cands = bim_map.get((c, pos))
    if not cands:
        return None
    for rs, b1, b2 in cands:
        sign, _ = _align_alleles(ea, nea, b1, b2, eaf1=eaf)
        if sign is not None:
            return rs
    # Fallback for palindromic SNPs with missing EAF: allow exact or flipped allele-set match at same coordinate
    a_set = {ea.upper(), nea.upper()}
    for rs, b1, b2 in cands:
        if {b1, b2} == a_set:
            return rs
    return None


def discover_ebi_gwas_ftp_urls(base_ftp_url: str) -> List[str]:
    candidates: List[str] = []
    for sub in ("harmonised/", ""):
        dir_url = base_ftp_url.rstrip("/") + "/" + sub
        html, _st = fetch_url_text(dir_url, timeout_sec=20)
        if not html:
            continue
        hrefs = re.findall(r'href="([^"]+\.(?:tsv|txt|csv)\.gz)"', html, flags=re.IGNORECASE)
        for h in hrefs:
            if "md5" in h.lower() or "yaml" in h.lower():
                continue
            full_u = h if h.startswith("http") else (dir_url + h.lstrip("/"))
            if full_u not in candidates:
                candidates.append(full_u)
    return candidates


def stage_open_gwas_if_missing(
    gwas_meta: Dict[str, Any],
    z_gwas_dir: Path,
    tmp_stage: Path,
    allow_network: bool = True,
) -> Tuple[Optional[Path], str]:
    gid = gwas_meta["id"]
    if not allow_network or not gwas_meta.get("auto_download", False):
        return None, "NOT_MOUNTED_BOT_MISS"

    z_gwas_dir.mkdir(parents=True, exist_ok=True)
    tmp_stage.mkdir(parents=True, exist_ok=True)
    dest_gz = z_gwas_dir / gwas_meta["dest_name"]
    if dest_gz.exists() and dest_gz.stat().st_size > 100_000:
        return dest_gz, "DRIVE_CACHE_HIT"

    if gwas_meta.get("dynamic_ebi_ftp"):
        urls = discover_ebi_gwas_ftp_urls(OPEN_DOWNLOAD_URLS["Deelen2019_GCST008599_FTP_Base"])
    else:
        urls = list(OPEN_DOWNLOAD_URLS.get(gid, []))
    if not urls:
        return None, "DYNAMIC_DISCOVERY_EMPTY_BOT_MISS"

    tmp_raw = tmp_stage / (gid + "_raw_dl")
    _log(f"  [AUTO-DL] Staging {gid} via /tmp -> {dest_gz.name}...")
    ok, status = download_file_resumable(urls, tmp_raw, min_bytes=50_000, timeout_sec=360)
    if not ok:
        return None, f"AUTO_DL_FAILED_BOT_MISS({status})"

    try:
        with open(tmp_raw, "rb") as fh:
            magic = fh.read(2)
        if magic == b"\x1f\x8b":
            shutil.copyfile(str(tmp_raw), str(dest_gz))
        else:
            with open(tmp_raw, "rb") as f_in, gzip.open(dest_gz, "wb", compresslevel=5) as f_out:
                shutil.copyfileobj(f_in, f_out, length=1 << 20)
        return dest_gz, f"AUTO_DL_OK({status})"
    except Exception as ex:
        return None, f"AUTO_DL_STAGE_ERR({type(ex).__name__})"
    finally:
        if tmp_raw.exists():
            try:
                tmp_raw.unlink()
            except Exception:
                pass


def stage_eqtlgen_5genes(
    qtl_cache: Path,
    tmp_stage: Path,
    sibling_dirs: Sequence[Path] = (),
    allow_network: bool = True,
) -> Tuple[Optional[Path], str]:
    qtl_cache.mkdir(parents=True, exist_ok=True)
    cache_fp = qtl_cache / "eqtlgen_5genes.tsv.gz"
    if cache_fp.exists() and cache_fp.stat().st_size > 200:
        return cache_fp, "DRIVE_CACHE_HIT"

    existing_raw = find_cached_file(sibling_dirs, ["cis-eqtlsfdr-probelevel", "eqtlgen_5genes"], max_depth=2)
    target_ens_all = set(TARGET_ENSEMBL_SET) | set(CANONICAL_7Q22_GENES.values())
    target_sym_map = {**TARGET_SYMBOL_TO_ENSEMBL, **CANONICAL_7Q22_GENES}
    ens_to_sym = {v: k for k, v in target_sym_map.items()}

    def _filter_stream(text_iter: Any) -> List[Tuple[str, str, str, int, str, str, float, float, float, float, float]]:
        rows_out: List[Tuple[str, str, str, int, str, str, float, float, float, float, float]] = []
        hdr = next(text_iter, "")
        if not hdr:
            return rows_out
        cols = [c.strip().lower() for c in hdr.strip().split("\t")]
        ci = {c: i for i, c in enumerate(cols)}
        i_p = ci.get("pvalue", 0)
        i_rs = ci.get("snp", 1)
        i_chr = ci.get("snpchr", 2)
        i_pos = ci.get("snppos", 3)
        i_ea = ci.get("assessedallele", 4)
        i_nea = ci.get("otherallele", 5)
        i_z = ci.get("zscore", 6)
        i_gene = ci.get("gene", 7)
        i_sym = ci.get("genesymbol", 8)
        i_n = ci.get("nrsamples", 12)
        max_i = max(i_p, i_rs, i_chr, i_pos, i_ea, i_nea, i_z, i_gene, i_sym, i_n)
        for line in text_iter:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max_i:
                continue
            gid = parts[i_gene].split(".")[0]
            sym = parts[i_sym].upper()
            if gid not in target_ens_all and sym not in target_sym_map:
                continue
            gene_lbl = ens_to_sym.get(gid, sym)
            rs = parts[i_rs].strip()
            if not rs.startswith("rs"):
                continue
            try:
                z = float(parts[i_z])
                n_val = float(parts[i_n])
                pval = float(parts[i_p])
                pos = int(float(parts[i_pos]))
                if not (np.isfinite(z) and np.isfinite(n_val) and n_val > 10):
                    continue
                se = 1.0 / math.sqrt(n_val)
                beta = z * se
            except Exception:
                continue
            rows_out.append((gene_lbl, rs, parts[i_chr], pos, parts[i_ea].upper(), parts[i_nea].upper(), beta, se, pval, float("nan"), n_val))
        return rows_out

    if existing_raw is not None:
        if "eqtlgen_5genes" in existing_raw.name.lower():
            shutil.copyfile(str(existing_raw), str(cache_fp))
            return cache_fp, f"SIBLING_CACHE_HIT({existing_raw.name})"
        try:
            with open_gwas_text_stream(existing_raw) as fh:
                rows = _filter_stream(fh)
            if rows:
                df = pd.DataFrame(rows, columns=["gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
                df.drop_duplicates(subset=["gene_locus", "rsid"]).to_csv(cache_fp, sep="\t", index=False, compression="gzip")
                return cache_fp, f"SIBLING_RAW_FILTERED({existing_raw.name})"
        except Exception:
            pass

    if not allow_network:
        return None, "OFFLINE_BOT_MISS"

    full_url = OPEN_DOWNLOAD_URLS["eQTLGen_Blood_Full"]
    if (ENGINE_STATE.get("has_curl") or shutil.which("curl")) and shutil.which("gzip"):
        _log("  [AUTO-DL] Streaming eQTLGen Blood full cis-eQTLs via curl|gzip pipe (zero /tmp disk)...")
        try:
            p_curl = subprocess.Popen(
                ["curl", "-4", "-fsSL", "--retry", "3", "--retry-delay", "10", "--retry-all-errors", "-A", USER_AGENT, full_url],
                stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            )
            p_gz = subprocess.Popen(["gzip", "-dc"], stdin=p_curl.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace")
            if p_curl.stdout is not None:
                p_curl.stdout.close()
            rows = _filter_stream(p_gz.stdout) if p_gz.stdout is not None else []
            p_gz.wait(timeout=60)
            p_curl.wait(timeout=60)
            if p_curl.returncode == 0 and rows:
                df = pd.DataFrame(rows, columns=["gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
                df = df.drop_duplicates(subset=["gene_locus", "rsid"]).reset_index(drop=True)
                df.to_csv(cache_fp, sep="\t", index=False, compression="gzip")
                _log(f"  [AUTO-DL DONE] Cached {len(df):,} eQTLGen Blood cis-eQTL rows -> {cache_fp.name}")
                return cache_fp, "AUTO_DL_EQTLGEN_STREAM_OK"
        except Exception:
            pass

    fdr_cache = qtl_cache / "eqtlgen_5genes_fdr005_only.tsv.gz"
    if fdr_cache.exists() and fdr_cache.stat().st_size > 200:
        return fdr_cache, "EQTLGEN_FDR005_MR_AND_SNP_LOOKUP_ONLY"
    tmp_stage.mkdir(parents=True, exist_ok=True)
    tmp_fdr = tmp_stage / "eqtlgen_fdr005.txt.gz"
    ok, st = download_file_resumable([OPEN_DOWNLOAD_URLS["eQTLGen_Blood_FDR005"]], tmp_fdr, min_bytes=500_000, timeout_sec=300)
    if ok:
        try:
            with open_gwas_text_stream(tmp_fdr) as fh:
                rows = _filter_stream(fh)
            if rows:
                df = pd.DataFrame(rows, columns=["gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
                df.drop_duplicates(subset=["gene_locus", "rsid"]).to_csv(fdr_cache, sep="\t", index=False, compression="gzip")
                return fdr_cache, "EQTLGEN_FDR005_MR_AND_SNP_LOOKUP_ONLY"
        except Exception:
            pass
        finally:
            if tmp_fdr.exists():
                try:
                    tmp_fdr.unlink()
                except Exception:
                    pass
    return None, f"EQTLGEN_DL_FAIL({st})"


def _parse_bryois_snp_pos_stream(
    fh: io.TextIOBase,
    chr_windows: Dict[str, Tuple[int, int]],
) -> Dict[str, Tuple[str, int, str, str]]:
    hdr = ""
    for ln in fh:
        s = ln.strip()
        if s:
            hdr = s
            break
    if not hdr:
        return {}
    cols = [c.strip().lower() for c in hdr.split()]
    ci = {c: i for i, c in enumerate(cols)}
    i_snp = next((ci[k] for k in ("snp", "rsid", "snp_id", "variant") if k in ci), 0)
    i_chr = next((ci[k] for k in ("chr", "chromosome", "chrom") if k in ci), None)
    i_pos = next((ci[k] for k in ("pos", "bp", "position") if k in ci), None)
    i_comp = next((ci[k] for k in ("snp_id_hg38", "snp_id_hg19", "variant_id", "chr_pos") if k in ci), None)
    i_a1 = next((ci[k] for k in ("eff_allele", "effect_allele", "alt", "a1", "tested_allele") if k in ci), None)
    i_a2 = next((ci[k] for k in ("ref_allele", "other_allele", "ref", "a2") if k in ci), None)

    snp_map: Dict[str, Tuple[str, int, str, str]] = {}
    for line in fh:
        parts = line.split()
        if len(parts) <= i_snp:
            continue
        rs = parts[i_snp].strip()
        if not rs.startswith("rs"):
            continue
        c, pos, ea, nea = "", -1, "", ""
        if i_chr is not None and i_pos is not None and len(parts) > max(i_chr, i_pos):
            c = parts[i_chr].replace("chr", "")
            try:
                pos = int(float(parts[i_pos]))
            except Exception:
                pos = -1
        if (not c or pos < 0) and i_comp is not None and len(parts) > i_comp:
            tok = parts[i_comp].replace("_", ":")
            segs = tok.split(":")
            if len(segs) >= 2:
                c = segs[0].replace("chr", "")
                try:
                    pos = int(float(segs[1]))
                except Exception:
                    pos = -1
                if len(segs) >= 4:
                    nea, ea = segs[2].upper(), segs[3].upper()
        if not c or pos < 0:
            for tok in parts[1:]:
                m = re.match(r"^(?:chr)?(\d+|X)[:_](\d+)(?:[:_]([ACGT]+)[:_]([ACGT]+))?$", tok, flags=re.IGNORECASE)
                if m:
                    c, pos = m.group(1), int(m.group(2))
                    if m.group(3) and m.group(4):
                        nea, ea = m.group(3).upper(), m.group(4).upper()
                    break
        win = chr_windows.get(c)
        if win is None or not (win[0] <= pos <= win[1]):
            continue
        if i_a1 is not None and len(parts) > i_a1 and parts[i_a1].upper() in ("A", "C", "G", "T"):
            ea = parts[i_a1].upper()
        if i_a2 is not None and len(parts) > i_a2 and parts[i_a2].upper() in ("A", "C", "G", "T"):
            nea = parts[i_a2].upper()
        if ea and nea:
            snp_map[rs] = (c, pos, ea, nea)
    return snp_map


def stage_bryois2022_5genes(
    qtl_cache: Path,
    tmp_stage: Path,
    shared_snp_pos: Optional[Path] = None,
    allow_network: bool = True,
) -> Tuple[Optional[Path], str]:
    qtl_cache.mkdir(parents=True, exist_ok=True)
    cache_fp = qtl_cache / "bryois2022_5genes_v4.tsv.gz"
    if cache_fp.exists() and cache_fp.stat().st_size > 200:
        return cache_fp, "DRIVE_CACHE_HIT"
    if not allow_network:
        return None, "OFFLINE_BOT_MISS"

    tmp_stage.mkdir(parents=True, exist_ok=True)
    base_url = OPEN_DOWNLOAD_URLS["Bryois2022_Base"]
    chr_windows: Dict[str, Tuple[int, int]] = {}
    for _g, meta in NAD_SALVAGE_LOCI.items():
        c = str(meta["chr"])
        lo = max(1, min(meta["tss_grch37"], meta["tss_grch38"]) - CIS_WINDOW_BP - 500_000)
        hi = max(meta["tss_grch37"], meta["tss_grch38"]) + CIS_WINDOW_BP + 500_000
        chr_windows[c] = (min(chr_windows[c][0], lo), max(chr_windows[c][1], hi)) if c in chr_windows else (lo, hi)

    snp_map: Dict[str, Tuple[str, int, str, str]] = {}
    if shared_snp_pos is not None and shared_snp_pos.exists():
        try:
            with open_gwas_text_stream(shared_snp_pos, max_gzip_peel=4) as fh:
                snp_map = _parse_bryois_snp_pos_stream(fh, chr_windows)
        except Exception:
            snp_map = {}

    if not snp_map:
        tmp_pos = tmp_stage / "bryois_snp_pos.txt"
        _log("  [AUTO-DL] Fetching Bryois 2022 snp_pos.txt (Zenodo 7276971)...")
        ok, st = download_file_resumable(
            [f"{base_url}/snp_pos.txt?download=1", f"{base_url}/snp_pos.txt.gz?download=1"],
            tmp_pos, min_bytes=100_000, timeout_sec=240,
        )
        if not ok:
            return None, f"BRYOIS_SNPPOS_DL_FAIL({st})"
        try:
            with open_gwas_text_stream(tmp_pos, max_gzip_peel=4) as fh:
                snp_map = _parse_bryois_snp_pos_stream(fh, chr_windows)
        except Exception as ex:
            return None, f"BRYOIS_SNPPOS_PARSE_ERR({type(ex).__name__})"
        finally:
            if tmp_pos.exists():
                try:
                    tmp_pos.unlink()
                except Exception:
                    pass

    if not snp_map:
        return None, "BRYOIS_SNPPOS_EMPTY"

    rows: List[Tuple[str, str, str, str, int, str, str, float, float, float, float, float]] = []
    for ct_id, ct_file_prefix in BRYOIS_CELL_TYPES:
        for ch in TARGET_CHRS:
            tmp_ct = tmp_stage / f"{ct_file_prefix}.{ch}.gz"
            ok, _st = download_file_resumable([f"{base_url}/{ct_file_prefix}.{ch}.gz?download=1"], tmp_ct, min_bytes=5_000, timeout_sec=180)
            if not ok:
                continue
            try:
                with open_gwas_text_stream(tmp_ct, max_gzip_peel=4) as fh:
                    for line in fh:
                        parts = line.split()
                        if len(parts) < 5:
                            continue
                        g_raw = parts[0]
                        ens = g_raw.split("_")[-1].split(".")[0] if "ENSG" in g_raw else g_raw.split(".")[0]
                        sym = g_raw.split("_")[0].upper()
                        if ens not in TARGET_ENSEMBL_SET and sym not in TARGET_SYMBOL_TO_ENSEMBL:
                            continue
                        gene_lbl = TARGET_ENSEMBL_TO_SYMBOL.get(ens, sym)
                        rs = parts[1].strip()
                        meta_snp = snp_map.get(rs)
                        if meta_snp is None:
                            continue
                        try:
                            pval = float(parts[3])
                            beta = float(parts[4])
                            if not (np.isfinite(pval) and np.isfinite(beta) and 0.0 < pval <= 1.0):
                                continue
                            z_abs = abs(float(stats.norm.isf(max(pval, 1e-300) / 2.0)))
                            if z_abs < 1e-6:
                                continue
                            se = abs(beta) / z_abs
                            if not (np.isfinite(se) and se > 0):
                                continue
                        except Exception:
                            continue
                        c_s, pos_s, ea_s, nea_s = meta_snp
                        rows.append((ct_id, gene_lbl, rs, c_s, pos_s, ea_s, nea_s, beta, se, pval, float("nan"), 192.0))
            except Exception:
                pass
            finally:
                if tmp_ct.exists():
                    try:
                        tmp_ct.unlink()
                    except Exception:
                        pass

    if not rows:
        return None, "BRYOIS_ZERO_MATCH"
    df = pd.DataFrame(rows, columns=["qtl_id", "gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
    df = df.drop_duplicates(subset=["qtl_id", "gene_locus", "rsid"]).reset_index(drop=True)
    df.to_csv(cache_fp, sep="\t", index=False, compression="gzip")
    return cache_fp, "AUTO_DL_BRYOIS_V4_OK"


def stage_metabrain_5genes(qtl_cache: Path, tmp_stage: Path, allow_network: bool = True) -> Tuple[Optional[Path], str]:
    qtl_cache.mkdir(parents=True, exist_ok=True)
    cache_fp = qtl_cache / "metabrain_5genes.tsv.gz"
    if cache_fp.exists() and cache_fp.stat().st_size > 200:
        return cache_fp, "DRIVE_CACHE_HIT"
    if not allow_network:
        return None, "OFFLINE_BOT_MISS"

    base_rel = OPEN_DOWNLOAD_URLS["MetaBrain_Release_Base"].rstrip("/")
    if not probe_url_exists(f"{base_rel}/2021-07-23-cortex-EUR-80PCs-chr1.txt.gz", timeout_sec=15):
        return None, "MANUAL_FORM_STAGING_REQUIRED(metabrain.nl)"

    cereb_prefix = None
    idx_html, _ = fetch_url_text(OPEN_DOWNLOAD_URLS["MetaBrain_Files_Index"], timeout_sec=15)
    if idx_html:
        m = re.search(r"(2021-07-23-cerebellum-EUR-\d+PCs)-chr\d+\.txt\.gz", idx_html, flags=re.IGNORECASE)
        if m:
            cereb_prefix = m.group(1)
    if cereb_prefix is None:
        for pc in ("60PCs", "40PCs", "30PCs", "50PCs"):
            if probe_url_exists(f"{base_rel}/2021-07-23-cerebellum-EUR-{pc}-chr1.txt.gz", timeout_sec=10):
                cereb_prefix = f"2021-07-23-cerebellum-EUR-{pc}"
                break

    tissue_specs: List[Tuple[str, str, float]] = [
        ("MetaBrain_Cortex", "2021-07-23-cortex-EUR-80PCs", 2683.0),
        ("MetaBrain_BasalGanglia", "2021-07-23-basalganglia-EUR-30PCs", 208.0),
    ]
    if cereb_prefix:
        tissue_specs.append(("MetaBrain_Cerebellum", cereb_prefix, 492.0))

    tmp_stage.mkdir(parents=True, exist_ok=True)
    rows: List[Tuple[str, str, str, str, int, str, str, float, float, float, float, float]] = []
    for qid, pref, n_def in tissue_specs:
        for ch in TARGET_CHRS:
            tmp_mb = tmp_stage / f"{pref}-chr{ch}.txt.gz"
            ok, _ = download_file_resumable([f"{base_rel}/{pref}-chr{ch}.txt.gz"], tmp_mb, min_bytes=50_000, timeout_sec=300)
            if not ok:
                continue
            try:
                with open_gwas_text_stream(tmp_mb) as fh:
                    hdr = fh.readline()
                    cols = [c.strip().lower() for c in hdr.strip().split("\t")]
                    ci = {c: i for i, c in enumerate(cols)}
                    i_gene = ci.get("gene", ci.get("probe", 0))
                    i_sym = ci.get("genesymbol", ci.get("hgncname", -1))
                    i_snp = ci.get("snp", ci.get("snpname", 1))
                    i_pos = ci.get("snppos", 2)
                    i_all = ci.get("snpalleles", -1)
                    i_eff = ci.get("snpeffectallele", ci.get("assessedallele", -1))
                    i_beta = ci.get("metabeta", ci.get("meta-beta", -1))
                    i_se = ci.get("metase", ci.get("meta-se", -1))
                    i_p = ci.get("metap", ci.get("meta-p", -1))
                    i_n = ci.get("metapn", ci.get("metan", -1))
                    for line in fh:
                        parts = line.rstrip("\r\n").split("\t")
                        if len(parts) <= max(i_gene, i_snp, i_beta, i_se):
                            continue
                        ens = parts[i_gene].split(".")[0]
                        sym = parts[i_sym].upper() if (i_sym >= 0 and i_sym < len(parts)) else ""
                        if ens not in TARGET_ENSEMBL_SET and sym not in TARGET_SYMBOL_TO_ENSEMBL:
                            continue
                        gene_lbl = TARGET_ENSEMBL_TO_SYMBOL.get(ens, sym)
                        rs_raw = parts[i_snp].strip()
                        rs = next((t for t in rs_raw.split(":") if t.startswith("rs")), rs_raw)
                        if not rs.startswith("rs"):
                            continue
                        try:
                            beta = float(parts[i_beta])
                            se = float(parts[i_se])
                            if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
                                continue
                            pval = float(parts[i_p]) if (i_p >= 0 and parts[i_p] not in ("NA", "")) else float(2.0 * stats.norm.sf(abs(beta / se)))
                            pos = int(float(parts[i_pos])) if i_pos < len(parts) else 0
                            n_v = float(parts[i_n]) if (i_n >= 0 and i_n < len(parts) and parts[i_n] not in ("NA", "")) else n_def
                        except Exception:
                            continue
                        ea = parts[i_eff].upper() if (i_eff >= 0 and i_eff < len(parts)) else ""
                        nea = ""
                        if i_all >= 0 and i_all < len(parts) and "/" in parts[i_all]:
                            a_pair = [x.strip().upper() for x in parts[i_all].split("/")]
                            if len(a_pair) == 2 and ea in a_pair:
                                nea = a_pair[1] if a_pair[0] == ea else a_pair[0]
                        if ea and nea:
                            rows.append((qid, gene_lbl, rs, ch, pos, ea, nea, beta, se, pval, float("nan"), n_v))
            except Exception:
                pass
            finally:
                if tmp_mb.exists():
                    try:
                        tmp_mb.unlink()
                    except Exception:
                        pass

    if not rows:
        return None, "METABRAIN_ZERO_MATCH"
    df = pd.DataFrame(rows, columns=["qtl_id", "gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
    df = df.drop_duplicates(subset=["qtl_id", "gene_locus", "rsid"]).reset_index(drop=True)
    df.to_csv(cache_fp, sep="\t", index=False, compression="gzip")
    return cache_fp, "AUTO_DL_METABRAIN_OK"


def stage_metabrain_7q22_genes(
    qtl_cache: Path,
    tmp_stage: Path,
    genes_7q22: Dict[str, str],
    allow_network: bool = True,
) -> Tuple[Optional[Path], str]:
    """Extract MetaBrain Cortex & Cerebellum chr7 cis-eQTLs for all expanded rs12705390 7q22.3 genes."""
    qtl_cache.mkdir(parents=True, exist_ok=True)
    cache_fp = qtl_cache / "metabrain_7q22_locuswide_v6.tsv.gz"
    if cache_fp.exists() and cache_fp.stat().st_size > 200:
        return cache_fp, "DRIVE_CACHE_HIT"
    if not allow_network:
        return None, "OFFLINE_BOT_MISS"

    base_rel = OPEN_DOWNLOAD_URLS["MetaBrain_Release_Base"].rstrip("/")
    if not probe_url_exists(f"{base_rel}/2021-07-23-cortex-EUR-80PCs-chr7.txt.gz", timeout_sec=15):
        return None, "MANUAL_FORM_STAGING_REQUIRED(metabrain.nl)"

    target_ens = set(genes_7q22.values())
    ens_to_sym = {v: k for k, v in genes_7q22.items()}
    tmp_stage.mkdir(parents=True, exist_ok=True)
    rows: List[Tuple[str, str, str, str, int, str, str, float, float, float, float, float]] = []

    for qid, pref, n_def in (
        ("MetaBrain_Cortex", "2021-07-23-cortex-EUR-80PCs", 2683.0),
        ("MetaBrain_Cerebellum", "2021-07-23-cerebellum-EUR-60PCs", 492.0),
    ):
        tmp_mb = tmp_stage / f"{pref}-chr7_7q22_v6.txt.gz"
        ok, _ = download_file_resumable([f"{base_rel}/{pref}-chr7.txt.gz"], tmp_mb, min_bytes=50_000, timeout_sec=300)
        if not ok:
            continue
        try:
            with open_gwas_text_stream(tmp_mb) as fh:
                hdr = fh.readline()
                cols = [c.strip().lower() for c in hdr.strip().split("\t")]
                ci = {c: i for i, c in enumerate(cols)}
                i_gene = ci.get("gene", ci.get("probe", 0))
                i_sym = ci.get("genesymbol", ci.get("hgncname", -1))
                i_snp = ci.get("snp", ci.get("snpname", 1))
                i_pos = ci.get("snppos", 2)
                i_all = ci.get("snpalleles", -1)
                i_eff = ci.get("snpeffectallele", ci.get("assessedallele", -1))
                i_beta = ci.get("metabeta", ci.get("meta-beta", -1))
                i_se = ci.get("metase", ci.get("meta-se", -1))
                i_p = ci.get("metap", ci.get("meta-p", -1))
                i_n = ci.get("metapn", ci.get("metan", -1))
                for line in fh:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) <= max(i_gene, i_snp, i_beta, i_se):
                        continue
                    ens = parts[i_gene].split(".")[0]
                    sym = parts[i_sym].upper() if (i_sym >= 0 and i_sym < len(parts)) else ""
                    if ens not in target_ens and sym not in genes_7q22:
                        continue
                    gene_lbl = ens_to_sym.get(ens, sym)
                    rs_raw = parts[i_snp].strip()
                    rs = next((t for t in rs_raw.split(":") if t.startswith("rs")), rs_raw)
                    if not rs.startswith("rs"):
                        continue
                    try:
                        beta = float(parts[i_beta])
                        se = float(parts[i_se])
                        if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
                            continue
                        pval = float(parts[i_p]) if (i_p >= 0 and parts[i_p] not in ("NA", "")) else float(2.0 * stats.norm.sf(abs(beta / se)))
                        pos = int(float(parts[i_pos])) if i_pos < len(parts) else 0
                        n_v = float(parts[i_n]) if (i_n >= 0 and i_n < len(parts) and parts[i_n] not in ("NA", "")) else n_def
                    except Exception:
                        continue
                    ea = parts[i_eff].upper() if (i_eff >= 0 and i_eff < len(parts)) else ""
                    nea = ""
                    if i_all >= 0 and i_all < len(parts) and "/" in parts[i_all]:
                        a_pair = [x.strip().upper() for x in parts[i_all].split("/")]
                        if len(a_pair) == 2 and ea in a_pair:
                            nea = a_pair[1] if a_pair[0] == ea else a_pair[0]
                    if ea and nea:
                        rows.append((qid, gene_lbl, rs, "7", pos, ea, nea, beta, se, pval, float("nan"), n_v))
        except Exception:
            pass
        finally:
            if tmp_mb.exists():
                try:
                    tmp_mb.unlink()
                except Exception:
                    pass

    if not rows:
        return None, "METABRAIN_7Q22_ZERO_MATCH"
    df = pd.DataFrame(rows, columns=["qtl_id", "gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
    df = df.drop_duplicates(subset=["qtl_id", "gene_locus", "rsid"]).reset_index(drop=True)
    df.to_csv(cache_fp, sep="\t", index=False, compression="gzip")
    return cache_fp, "AUTO_DL_METABRAIN_7Q22_V6_OK"


def parse_decode_proteomics_links(html: str, target_genes: Sequence[str]) -> Tuple[Dict[str, List[str]], int]:
    found: Dict[str, List[str]] = {g: [] for g in target_genes}
    hrefs = re.findall(r'href="([^"]+\.txt\.gz)"', html, flags=re.IGNORECASE)
    n_total = len(hrefs)
    aliases = {"NAMPT": ("NAMPT", "PBEF", "PBEF1", "VISFATIN")}
    for h in hrefs:
        fname = h.split("/")[-1]
        for g in target_genes:
            toks = aliases.get(g, (g,))
            if any(re.search(rf"(?:^|_){re.escape(tok)}(?:_|\.)", fname, flags=re.IGNORECASE) for tok in toks):
                full_u = h if h.startswith("http") else (OPEN_DOWNLOAD_URLS["deCODE_Proteomics_Index"].rstrip("/") + "/" + h.lstrip("/"))
                if full_u not in found[g]:
                    found[g].append(full_u)
    return found, n_total


def _parse_decode_pqtl_file(fp: Path, gene: str, meta: Dict[str, Any]) -> List[Tuple[str, str, str, str, int, str, str, float, float, float, float, float]]:
    ch_t = str(meta["chr"])
    lo = max(1, meta["tss_grch38"] - CIS_WINDOW_BP)
    hi = meta["tss_grch38"] + CIS_WINDOW_BP
    out: List[Tuple[str, str, str, str, int, str, str, float, float, float, float, float]] = []
    with open_gwas_text_stream(fp) as fh:
        hdr = fh.readline()
        cols = [c.strip().lower() for c in hdr.strip().split("\t")]
        ci = {c: i for i, c in enumerate(cols)}
        i_chr = ci.get("chrom", ci.get("chr", 0))
        i_pos = ci.get("pos", ci.get("position", 1))
        i_rs = ci.get("rsids", ci.get("rsid", ci.get("snp", 3)))
        i_ea = ci.get("effectallele", ci.get("effect_allele", 4))
        i_nea = ci.get("otherallele", ci.get("other_allele", 5))
        i_beta = ci.get("beta", 6)
        i_p = ci.get("pval", ci.get("p_value", 7))
        i_se = ci.get("se", ci.get("standard_error", 9))
        i_n = ci.get("n", 10)
        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) <= max(i_chr, i_pos, i_rs, i_ea, i_nea, i_beta, i_se):
                continue
            if parts[i_chr].replace("chr", "") != ch_t:
                continue
            try:
                pos = int(float(parts[i_pos]))
                if not (lo <= pos <= hi):
                    continue
                beta = float(parts[i_beta])
                se = float(parts[i_se])
                if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
                    continue
                pval = float(parts[i_p]) if (i_p < len(parts) and parts[i_p] not in ("NA", "")) else float(2.0 * stats.norm.sf(abs(beta / se)))
                n_v = float(parts[i_n]) if (i_n < len(parts) and parts[i_n] not in ("NA", "")) else 35559.0
            except Exception:
                continue
            rs = parts[i_rs].split(",")[0].strip()
            if not rs.startswith("rs"):
                continue
            out.append(("deCODE_SomaScan_Plasma", gene, rs, ch_t, pos, parts[i_ea].upper(), parts[i_nea].upper(), beta, se, pval, float("nan"), n_v))
    return out


def stage_decode_pqtl_5genes(
    qtl_cache: Path,
    decode_drop_dir: Path,
    tmp_stage: Path,
    allow_network: bool = True,
) -> Tuple[Optional[Path], Dict[str, str]]:
    qtl_cache.mkdir(parents=True, exist_ok=True)
    cache_fp = qtl_cache / "decode_pqtl_5genes.tsv.gz"
    if cache_fp.exists() and cache_fp.stat().st_size > 200:
        return cache_fp, {g: "DRIVE_CACHE_HIT" for g in NAD_SALVAGE_LOCI}

    rows: List[Tuple[str, str, str, str, int, str, str, float, float, float, float, float]] = []
    per_gene_status: Dict[str, str] = {}
    gene_aliases = {"NAMPT": ["nampt", "pbef", "visfatin"]}
    if decode_drop_dir.exists():
        for gene, meta in NAD_SALVAGE_LOCI.items():
            pats = gene_aliases.get(gene, [gene.lower()])
            fp_loc = find_cached_file([decode_drop_dir], pats, max_depth=2)
            if fp_loc is not None:
                try:
                    g_rows = _parse_decode_pqtl_file(fp_loc, gene, meta)
                    rows.extend(g_rows)
                    per_gene_status[gene] = f"LOCAL_DECODE_STAGED(n={len(g_rows)})" if g_rows else "LOCAL_DECODE_ZERO_CIS"
                except Exception as ex:
                    per_gene_status[gene] = f"LOCAL_DECODE_PARSE_ERR({type(ex).__name__})"

    if rows:
        for g in NAD_SALVAGE_LOCI:
            per_gene_status.setdefault(g, "LOCAL_DECODE_NOT_STAGED_BOT_MISS")
        df = pd.DataFrame(rows, columns=["qtl_id", "gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
        df.drop_duplicates(subset=["qtl_id", "gene_locus", "rsid"]).to_csv(cache_fp, sep="\t", index=False, compression="gzip")
        return cache_fp, per_gene_status

    if not allow_network:
        return None, {g: "OFFLINE_BOT_MISS" for g in NAD_SALVAGE_LOCI}

    html, st = fetch_url_text(OPEN_DOWNLOAD_URLS["deCODE_Proteomics_Index"], timeout_sec=25)
    if not html:
        return None, {g: f"DECODE_INDEX_UNAVAILABLE({st})" for g in NAD_SALVAGE_LOCI}

    link_map, n_total_links = parse_decode_proteomics_links(html, list(NAD_SALVAGE_LOCI.keys()))
    if n_total_links < 100:
        return None, {g: f"DECODE_INDEX_FORM_OR_JS_GATED_BOT_MISS(links={n_total_links})" for g in NAD_SALVAGE_LOCI}

    tmp_stage.mkdir(parents=True, exist_ok=True)
    for gene, meta in NAD_SALVAGE_LOCI.items():
        urls = link_map.get(gene, [])
        if not urls:
            per_gene_status[gene] = "NOT_ASSAYED_ON_SOMASCAN_V4_BOT_MISS"
            continue
        tmp_pq = tmp_stage / f"decode_{gene}.txt.gz"
        ok, dl_st = download_file_resumable([urls[0]], tmp_pq, min_bytes=50_000, timeout_sec=300)
        if not ok:
            per_gene_status[gene] = f"DECODE_DL_FAIL({dl_st})"
            continue
        try:
            g_rows = _parse_decode_pqtl_file(tmp_pq, gene, meta)
            rows.extend(g_rows)
            per_gene_status[gene] = f"DECODE_OK(n={len(g_rows)})" if g_rows else "DECODE_ZERO_CIS_SNPS"
        except Exception as ex:
            per_gene_status[gene] = f"DECODE_PARSE_ERR({type(ex).__name__})"
        finally:
            if tmp_pq.exists():
                try:
                    tmp_pq.unlink()
                except Exception:
                    pass

    if not rows:
        return None, per_gene_status
    df = pd.DataFrame(rows, columns=["qtl_id", "gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
    df.drop_duplicates(subset=["qtl_id", "gene_locus", "rsid"]).to_csv(cache_fp, sep="\t", index=False, compression="gzip")
    return cache_fp, per_gene_status


def discover_7q22_genes(allow_network: bool = True) -> Tuple[Dict[str, str], str]:
    """
    v6.0 Expansion #2: Center Ensembl REST discovery on rs12705390 (GRCh38 chr7:106,770,136,
    ±750 kb) AND union with CANONICAL_7Q22_GENES so CCDC71L (ENSG00000253276), NAMPT,
    PIK3CG, PRKAR2B, HBP1, COG5, GPR22, DUS4L, BCAP29, SYPL1, ATXN7L1, and CDHR3 are
    guaranteed to be covered.
    """
    merged: Dict[str, str] = dict(CANONICAL_7Q22_GENES)
    if not allow_network:
        return merged, f"CANONICAL_OFFLINE_FALLBACK(n={len(merged)})"
    lo = max(1, RS12705390_POS_GRCH38 - LOCUSWIDE_7Q22_HALFWIN_BP)
    hi = RS12705390_POS_GRCH38 + LOCUSWIDE_7Q22_HALFWIN_BP
    url = f"{OPEN_DOWNLOAD_URLS['Ensembl_REST_Base']}/overlap/region/human/7:{lo}-{hi}?feature=gene"
    txt, st = fetch_url_text(url, timeout_sec=20, accept_json=True)
    if not txt:
        return merged, f"CANONICAL_FALLBACK({st},n={len(merged)})"
    try:
        items = json.loads(txt)
        n_rest = 0
        for it in items:
            if it.get("biotype") != "protein_coding":
                continue
            gid = str(it.get("id", "")).split(".")[0]
            sym = str(it.get("external_name", "") or "").upper().strip()
            if gid.startswith("ENSG") and sym:
                merged[sym] = gid
                n_rest += 1
        return merged, f"ENSEMBL_REST_RS12705390_UNION(rest={n_rest},total={len(merged)})"
    except Exception:
        return merged, f"CANONICAL_FALLBACK(PARSE,n={len(merged)})"


def inspect_gwas_header(gwas_path: Path) -> Dict[str, Any]:
    try:
        with open_gwas_text_stream(gwas_path) as fh:
            header_line = ""
            first_row = ""
            for raw_ln in fh:
                if raw_ln.startswith("##"):
                    continue
                if not header_line:
                    header_line = raw_ln.lstrip("#").strip()
                else:
                    first_row = raw_ln.strip()
                    break
        if not header_line:
            return {"status": "EMPTY_FILE", "sep": None, "cols": [], "sample_row": ""}
        sep = "\t" if "\t" in header_line else ("," if "," in header_line and " " not in header_line else None)
        cols = [c.strip().lower() for c in (header_line.split(sep) if sep else header_line.split())]
        return {"status": "OK", "sep": repr(sep), "n_cols": len(cols), "cols": cols[:20], "sample_row": first_row[:160]}
    except Exception as ex:
        return {"status": f"ERR({type(ex).__name__})", "sep": None, "cols": [], "sample_row": ""}


def extract_gwas_cis_windows_single_pass(
    gwas_path: Path,
    gwas_id: str,
    build: str,
    cache_dir: Path,
    effect_polarity: float = 1.0,
    plink_prefix: Optional[Path] = None,
    loci: Dict[str, Dict[str, Any]] = NAD_SALVAGE_LOCI,
    cis_bp: int = CIS_WINDOW_BP,
) -> Tuple[Dict[str, pd.DataFrame], Dict[str, Any]]:
    """
    v6.0 Fix #1: Single-pass streaming GWAS extractor with:
      - Automatic `chr:pos` -> `rsID` coordinate mapping via GRCh37 PLINK `.bim`
        (fixes Deelen 2019 GCST008599 0-row extraction!).
      - Expanded window for NAMPT / 7q22.3 covering ±1 Mb around both NAMPT TSS
        and `rs12705390`.
      - Zero-row cache-poisoning guard & polarity normalization.
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_fp = cache_dir / f"gwas_cis_{gwas_id}_{build}_v6.tsv.gz"
    hdr_diag = inspect_gwas_header(gwas_path)
    hdr_diag["effect_polarity"] = effect_polarity

    if cache_fp.exists() and cache_fp.stat().st_size > 200:
        try:
            full_df = pd.read_csv(cache_fp, sep="\t")
            if not full_df.empty:
                _log(f"  [CACHE HIT] Loading cached GWAS cis-windows: {cache_fp.name} ({len(full_df):,} rows)")
                hdr_diag["extraction_status"] = f"DRIVE_CACHE_HIT(n={len(full_df)})"
                return {g: full_df[full_df["gene_locus"] == g].reset_index(drop=True) for g in loci}, hdr_diag
        except Exception:
            pass

    _log(f"  [STREAM] Single-pass cis-window extraction from {gwas_path.name} ({gwas_id}, {build}, pol={effect_polarity:+.0f})...")
    t0 = time.time()
    chr_windows: Dict[str, List[Tuple[str, int, int]]] = {}
    tss_key = "tss_grch38" if build.upper() == "GRCH38" else "tss_grch37"
    rs127_pos = RS12705390_POS_GRCH38 if build.upper() == "GRCH38" else RS12705390_POS_GRCH37
    for gene, meta in loci.items():
        c = str(meta["chr"]).replace("chr", "")
        tss = int(meta[tss_key])
        lo = max(1, tss - cis_bp)
        hi = tss + cis_bp
        if gene == "NAMPT":
            lo = min(lo, max(1, rs127_pos - cis_bp))
            hi = max(hi, rs127_pos + cis_bp)
        chr_windows.setdefault(c, []).append((gene, lo, hi))

    # Build GRCh37 BIM coordinate map lazily if sample_row suggests non-rsID identifiers
    sample_tok0 = (hdr_diag.get("sample_row", "").split("\t")[0].split(",")[0].split(" ")[0] if hdr_diag.get("sample_row") else "")
    needs_bim_map = (build.upper() == "GRCH37") and (bool(sample_tok0) and not sample_tok0.startswith("rs"))
    bim_map: Dict[Tuple[str, int], List[Tuple[str, str, str]]] = {}
    if needs_bim_map and plink_prefix is not None:
        _log(f"  [BIM-MAP] Non-rsID SNP column detected ({sample_tok0}); indexing GRCh37 PLINK .bim over target cis-windows...")
        bim_map = build_bim_chrpos_map(plink_prefix, chr_windows)
        hdr_diag["bim_coord_index_size"] = len(bim_map)

    rows: List[Tuple[str, str, str, int, str, str, float, float, float, float, float]] = []
    n_bim_mapped, n_non_rs_dropped = 0, 0
    with open_gwas_text_stream(gwas_path) as fh:
        header_line = ""
        for raw_ln in fh:
            if raw_ln.startswith("##"):
                continue
            header_line = raw_ln.lstrip("#").strip()
            if header_line:
                break
        if not header_line:
            hdr_diag["extraction_status"] = "EMPTY_HEADER"
            return {g: pd.DataFrame() for g in loci}, hdr_diag

        sep = "\t" if "\t" in header_line else ("," if "," in header_line and " " not in header_line else None)
        cols = [c.strip().lower() for c in (header_line.split(sep) if sep else header_line.split())]
        col_idx = {c: i for i, c in enumerate(cols)}
        use_hm = ("hm_beta" in col_idx and "hm_effect_allele" in col_idx and "hm_other_allele" in col_idx)

        def _pick(cands: Sequence[str]) -> Optional[int]:
            for cand in cands:
                if cand in col_idx:
                    return col_idx[cand]
            return None

        if use_hm:
            i_rs = _pick(("hm_rsid", "variant_id", "rsid", "snp"))
            i_chr = _pick(("hm_chrom", "chromosome", "chr"))
            i_pos = _pick(("hm_pos", "base_pair_location", "pos", "bp"))
            i_a1 = _pick(("hm_effect_allele",))
            i_a0 = _pick(("hm_other_allele",))
            i_beta = _pick(("hm_beta",))
            i_se = _pick(("standard_error", "se", "stderr"))
            i_p = _pick(("p_value", "p", "pval", "pvalue", "p-value", "p.value"))
            i_neglogp = None
            i_eaf = _pick(("hm_effect_allele_frequency", "effect_allele_frequency", "eaf", "freq1"))
            i_n = _pick(("n", "neff", "n_eff", "effective_n", "sample_size"))
        else:
            i_rs = _pick(("rsid", "snp", "snpid", "markername", "variant_id", "rs_id", "id"))
            i_chr = _pick(("chr", "chromosome", "chrom"))
            i_pos = _pick(("pos", "bp", "position", "base_pair_location", "bp_hg19", "bp_hg38"))
            i_a1 = _pick(("a1", "effect_allele", "ea", "alt", "allele1", "coded_allele", "tested_allele"))
            i_a0 = _pick(("a0", "a2", "other_allele", "non_effect_allele", "noneffect_allele", "nea", "oa", "ra", "ref", "allele2", "a2_other"))
            i_beta = _pick(("beta1", "beta", "b", "effect", "est", "log_or"))
            i_se = _pick(("se", "standard_error", "stderr", "se_c", "sebeta"))
            i_p = _pick(("p", "pval", "p_value", "pvalue", "p_val", "p-value", "p.value", "pval_gc"))
            i_neglogp = _pick(("-log10(p-value)", "neg_log10_p", "log10p"))
            i_eaf = _pick(("freq1", "eaf", "af", "effect_allele_frequency", "effect_allele_freq", "freq_ea", "af1"))
            i_n = _pick(("n", "neff", "n_eff", "effective_n", "n_effective", "sample_size", "n_total"))

        hdr_diag["mapped_cols"] = {
            "rs": i_rs, "chr": i_chr, "pos": i_pos, "ea": i_a1, "nea": i_a0,
            "beta": i_beta, "se": i_se, "p": i_p, "neglogp": i_neglogp, "eaf": i_eaf, "n": i_n, "use_hm": use_hm,
        }
        if None in (i_rs, i_chr, i_pos, i_a1, i_a0, i_beta, i_se):
            _log(f"  [WARN] Unrecognized GWAS schema in {gwas_path.name}: {cols[:16]}")
            hdr_diag["extraction_status"] = "SCHEMA_UNRECOGNIZED"
            return {g: pd.DataFrame() for g in loci}, hdr_diag

        max_need = max(x for x in (i_rs, i_chr, i_pos, i_a1, i_a0, i_beta, i_se, i_p or 0, i_neglogp or 0, i_eaf or 0, i_n or 0))
        for line in fh:
            parts = line.rstrip("\r\n").split(sep) if sep else line.split()
            if len(parts) <= max_need:
                continue
            c = parts[i_chr].replace("chr", "")
            wins = chr_windows.get(c)
            if not wins:
                continue
            try:
                pos = int(float(parts[i_pos]))
            except Exception:
                continue
            matched_genes = [g for (g, s, e) in wins if s <= pos <= e]
            if not matched_genes:
                continue

            a1 = parts[i_a1].upper().strip()
            a0 = parts[i_a0].upper().strip()
            try:
                beta = float(parts[i_beta]) * float(effect_polarity)
                se = float(parts[i_se])
                if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
                    continue
                if i_p is not None and parts[i_p] not in ("NA", ""):
                    pval = float(parts[i_p])
                elif i_neglogp is not None and parts[i_neglogp] not in ("NA", ""):
                    pval = float(10.0 ** (-float(parts[i_neglogp])))
                else:
                    pval = float(2.0 * stats.norm.sf(abs(beta / se)))
                eaf = float(parts[i_eaf]) if (i_eaf is not None and parts[i_eaf] not in ("NA", "")) else float("nan")
                n_val = float(parts[i_n]) if (i_n is not None and parts[i_n] not in ("NA", "")) else float("nan")
            except Exception:
                continue

            rs = parts[i_rs].strip()
            if not rs.startswith("rs"):
                if bim_map:
                    mapped_rs = _resolve_rsid_from_bim(c, pos, a1, a0, eaf, bim_map)
                    if mapped_rs is not None:
                        rs = mapped_rs
                        n_bim_mapped += 1
                    else:
                        n_non_rs_dropped += 1
                        continue
                else:
                    n_non_rs_dropped += 1
                    continue

            for g in matched_genes:
                rows.append((g, rs, c, pos, a1, a0, beta, se, pval, eaf, n_val))

    out_df = pd.DataFrame(rows, columns=["gene_locus", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
    hdr_diag["bim_mapped_rows"] = n_bim_mapped
    hdr_diag["non_rs_dropped_rows"] = n_non_rs_dropped
    if not out_df.empty:
        out_df = out_df.drop_duplicates(subset=["gene_locus", "rsid"]).reset_index(drop=True)
        out_df.to_csv(cache_fp, sep="\t", index=False, compression="gzip")
        hdr_diag["extraction_status"] = f"STREAM_OK(n={len(out_df)},bim_mapped={n_bim_mapped},sec={time.time() - t0:.1f})"
    else:
        hdr_diag["extraction_status"] = "ZERO_CIS_SNPS_EXTRACTED"
    _log(f"  [STREAM DONE] Extracted {len(out_df):,} cis-variants for {gwas_id} (bim_mapped={n_bim_mapped:,}) in {time.time() - t0:.1f}s.")
    return {g: out_df[out_df["gene_locus"] == g].reset_index(drop=True) for g in loci}, hdr_diag


def build_eqtl_catalogue_urls(qts: str, qtd: str, file_suffix: str = ".all.tsv.gz") -> List[str]:
    rel = f"/pub/databases/spot/eQTL/sumstats/{qts}/{qtd}/{qtd}{file_suffix}"
    return [f"http://ftp.ebi.ac.uk{rel}", f"https://ftp.ebi.ac.uk{rel}", f"ftp://ftp.ebi.ac.uk{rel}"]


def fetch_eqtl_catalogue_region(
    qts: str,
    qtd: str,
    gene_symbol: str,
    ensembl_id: str,
    chrom: str,
    start_grch38: int,
    end_grch38: int,
    cache_dir: Path,
    file_suffix: str = ".all.tsv.gz",
    is_sqtl: bool = False,
    allow_network: bool = True,
) -> Tuple[pd.DataFrame, str]:
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_fp = cache_dir / f"eqtlcat_{qtd}_{gene_symbol}.tsv.gz"
    if cache_fp.exists() and cache_fp.stat().st_size > 120:
        try:
            df = pd.read_csv(cache_fp, sep="\t")
            if not df.empty:
                return df, "DRIVE_CACHE_HIT"
        except Exception:
            pass

    if not allow_network:
        return pd.DataFrame(), "OFFLINE_BOT_MISS"
    if not ENGINE_STATE.get("has_pysam"):
        return pd.DataFrame(), "NO_PYSAM_BOT_MISS"

    import pysam  # type: ignore

    candidate_urls = build_eqtl_catalogue_urls(qts, qtd, file_suffix=file_suffix)
    tmp_idx_dir = Path(f"/tmp/{STUDY_ID}_tbi_cache_v6")
    tmp_idx_dir.mkdir(parents=True, exist_ok=True)
    local_tbi = tmp_idx_dir / f"{qtd}{file_suffix}.tbi"
    last_err = "UNKNOWN"

    for base_url in candidate_urls:
        try:
            if not local_tbi.exists() and (ENGINE_STATE.get("has_curl") or shutil.which("curl")):
                subprocess.run(
                    ["curl", "-4", "-fsSL", "--max-time", "20", "-o", str(local_tbi), base_url + ".tbi"],
                    capture_output=True, text=True, timeout=25,
                )
            tbx = pysam.TabixFile(base_url, index=str(local_tbi) if local_tbi.exists() else None)
            hdr_lines = list(tbx.header)
            cols = hdr_lines[-1].lstrip("#").strip().split("\t") if hdr_lines else [
                "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
                "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
                "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
            ]
            c_idx = {c: i for i, c in enumerate(cols)}
            i_mt, i_gene, i_rs = c_idx.get("molecular_trait_id", 0), c_idx.get("gene_id", 16), c_idx.get("rsid", 18)
            i_pos, i_ref, i_alt = c_idx.get("position", 2), c_idx.get("ref", 3), c_idx.get("alt", 4)
            i_beta, i_se, i_p = c_idx.get("beta", 9), c_idx.get("se", 10), c_idx.get("pvalue", 8)
            i_maf, i_an = c_idx.get("maf", 7), c_idx.get("an", 13)

            recs = []
            for row_str in tbx.fetch(str(chrom), int(start_grch38), int(end_grch38)):
                parts = row_str.split("\t")
                if len(parts) <= max(i_gene, i_rs, i_beta, i_se):
                    continue
                if parts[i_gene].split(".")[0] != ensembl_id:
                    continue
                rs = parts[i_rs].strip()
                if not rs.startswith("rs"):
                    continue
                try:
                    beta, se = float(parts[i_beta]), float(parts[i_se])
                    if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
                        continue
                    pval, pos = float(parts[i_p]), int(parts[i_pos])
                    maf = float(parts[i_maf]) if parts[i_maf] not in ("NA", "") else float("nan")
                    n_obs = float(parts[i_an]) / 2.0 if i_an < len(parts) and parts[i_an] not in ("NA", "") else float("nan")
                except Exception:
                    continue
                recs.append((parts[i_mt] if i_mt < len(parts) else ensembl_id, rs, str(chrom), pos, parts[i_alt].upper(), parts[i_ref].upper(), beta, se, pval, maf, n_obs))
            tbx.close()
            df = pd.DataFrame(recs, columns=["mt_id", "rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
            if not df.empty:
                if is_sqtl and df["mt_id"].nunique() > 1:
                    best_mt = df.groupby("mt_id")["pval"].min().idxmin()
                    df = df[df["mt_id"] == best_mt].copy()
                df = df.drop(columns=["mt_id"]).drop_duplicates(subset=["rsid"]).reset_index(drop=True)
                df.to_csv(cache_fp, sep="\t", index=False, compression="gzip")
                return df, f"EQTL_CAT_TABIX({base_url.split('://')[0]},{file_suffix})"
            return pd.DataFrame(), "EMPTY_GENE_IN_QTD"
        except Exception as ex:
            last_err = f"{type(ex).__name__}:{str(ex)[:60]}"
            continue
    return pd.DataFrame(), f"REMOTE_FETCH_FAIL_BOT_MISS({last_err})"


def load_local_qtl_files(
    qtl_paths: Sequence[Path],
    gene_symbol: str,
    ensembl_id: str,
    qtl_id_filter: Optional[str] = None,
) -> Tuple[pd.DataFrame, str]:
    rows = []
    used_names: List[str] = []
    for qtl_path in qtl_paths:
        try:
            with open_gwas_text_stream(qtl_path) as fh:
                hdr = fh.readline()
                if not hdr:
                    continue
                cols = [c.strip().lower() for c in hdr.strip().split("\t")]
                ci = {c: i for i, c in enumerate(cols)}
                _p = lambda cands: next((ci[c] for c in cands if c in ci), None)
                i_qid = _p(("qtl_id",))
                i_gene = _p(("gene_locus", "gene", "gene_id", "ensembl_id", "genesymbol", "hgncname"))
                i_rs = _p(("rsid", "snp", "snpname", "rs_id"))
                i_ea = _p(("ea", "assessedallele", "effect_allele", "alt", "a1"))
                i_nea = _p(("nea", "otherallele", "other_allele", "ref", "a2"))
                i_beta = _p(("beta", "metabeta", "meta-beta", "b", "effect"))
                i_se = _p(("se", "metase", "meta-se", "stderr"))
                i_z = _p(("zscore", "z", "meta-z", "metaz"))
                i_p = _p(("pval", "pvalue", "p", "meta-p", "metap"))
                i_n = _p(("n", "nrsamples", "meta-n", "metan"))
                if i_rs is None or i_ea is None or i_nea is None:
                    continue

                matched_any = False
                for line in fh:
                    parts = line.rstrip("\r\n").split("\t")
                    if i_qid is not None and qtl_id_filter is not None and len(parts) > i_qid:
                        if parts[i_qid] != qtl_id_filter:
                            continue
                    if i_gene is not None and len(parts) > i_gene:
                        gval = parts[i_gene].split(".")[0]
                        if gval != ensembl_id and gval.upper() != gene_symbol.upper():
                            continue
                    rs = parts[i_rs].strip()
                    if not rs.startswith("rs"):
                        continue
                    try:
                        n_val = float(parts[i_n]) if (i_n is not None and len(parts) > i_n and parts[i_n] not in ("NA", "")) else 1000.0
                        if i_beta is not None and i_se is not None and len(parts) > max(i_beta, i_se):
                            beta, se = float(parts[i_beta]), float(parts[i_se])
                        elif i_z is not None and len(parts) > i_z:
                            z = float(parts[i_z])
                            se = 1.0 / math.sqrt(max(n_val, 10.0))
                            beta = z * se
                        else:
                            continue
                        if not (np.isfinite(beta) and np.isfinite(se) and se > 0):
                            continue
                        pval = float(parts[i_p]) if (i_p is not None and len(parts) > i_p and parts[i_p] not in ("NA", "")) else float(2.0 * stats.norm.sf(abs(beta / se)))
                    except Exception:
                        continue
                    rows.append((rs, "", 0, parts[i_ea].upper(), parts[i_nea].upper(), beta, se, pval, float("nan"), n_val))
                    matched_any = True
                if matched_any:
                    used_names.append(qtl_path.name)
        except Exception:
            continue

    df = pd.DataFrame(rows, columns=["rsid", "chr", "pos", "ea", "nea", "beta", "se", "pval", "eaf", "n"])
    if df.empty:
        return df, "LOCAL_FILE_NO_GENE_MATCH"
    return df.drop_duplicates(subset=["rsid"]).reset_index(drop=True), f"LOCAL_FILE({','.join(used_names[:2])})"


def extract_plink1_ld_matrix(
    plink_prefix: Path,
    target_rsids: Sequence[str],
    target_ea: Sequence[str],
    target_nea: Sequence[str],
    target_eaf: Optional[Sequence[float]] = None,
    ld_cache_dir: Optional[Path] = None,
    cache_tag: str = "",
) -> Dict[str, Any]:
    if ld_cache_dir is not None and cache_tag:
        ld_cache_dir.mkdir(parents=True, exist_ok=True)
        sig_str = "|".join(f"{r}:{a}:{b}" for r, a, b in zip(target_rsids, target_ea, target_nea))
        key_hash = hashlib.sha256(sig_str.encode("utf-8")).hexdigest()[:16]
        npz_fp = ld_cache_dir / f"ld_{cache_tag}_{key_hash}.npz"
        if npz_fp.exists() and npz_fp.stat().st_size > 100:
            try:
                dat = np.load(npz_fp)
                return {
                    "status": "OK", "R": dat["R"], "kept_indices": dat["kept_indices"].tolist(),
                    "n_samples": int(dat["n_samples"][0]), "n_variants": int(dat["R"].shape[0]), "from_cache": True,
                }
            except Exception:
                pass

    bed_fp, bim_fp, fam_fp = plink_prefix.with_suffix(".bed"), plink_prefix.with_suffix(".bim"), plink_prefix.with_suffix(".fam")
    if not (bed_fp.exists() and bim_fp.exists() and fam_fp.exists()):
        return {"status": "PLINK_FILES_MISSING_BOT_MISS", "R": None, "kept_indices": [], "n_samples": 0}

    with open(fam_fp, "rt", encoding="utf-8", errors="replace") as fh:
        n_samples = sum(1 for ln in fh if ln.strip())
    if n_samples < 10:
        return {"status": "INVALID_FAM_SAMPLES", "R": None, "kept_indices": [], "n_samples": n_samples}
    with open(bed_fp, "rb") as fh:
        if fh.read(3) != b"\x6c\x1b\x01":
            return {"status": "INVALID_PLINK1_MAGIC", "R": None, "kept_indices": [], "n_samples": n_samples}

    rs_lookup = {rs: i for i, rs in enumerate(target_rsids)}
    matched: List[Tuple[int, int, int]] = []
    with open(bim_fp, "rt", encoding="utf-8", errors="replace") as fh:
        for bim_idx, line in enumerate(fh):
            parts = line.split()
            if len(parts) < 6:
                continue
            t_idx = rs_lookup.get(parts[1])
            if t_idx is None:
                continue
            eaf_i = float(target_eaf[t_idx]) if target_eaf is not None else float("nan")
            sign, _ = _align_alleles(target_ea[t_idx], target_nea[t_idx], parts[4], parts[5], eaf1=eaf_i)
            if sign is not None:
                matched.append((t_idx, bim_idx, sign))

    if len(matched) < 2:
        return {"status": "TOO_FEW_LD_MATCHES", "R": None, "kept_indices": [], "n_samples": n_samples}

    matched.sort(key=lambda x: x[0])
    bytes_per_snp = (n_samples + 3) // 4
    lut = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float64)
    m = len(matched)
    G = np.empty((m, n_samples), dtype=np.float64)
    signs = np.empty(m, dtype=np.float64)
    kept_indices: List[int] = []
    valid_mask = np.ones(m, dtype=bool)

    with open(bed_fp, "rb") as fh:
        for row_i, (t_idx, bim_idx, sign) in enumerate(matched):
            fh.seek(3 + bim_idx * bytes_per_snp)
            raw = np.frombuffer(fh.read(bytes_per_snp), dtype=np.uint8)
            geno = np.empty(bytes_per_snp * 4, dtype=np.float64)
            geno[0::4], geno[1::4], geno[2::4], geno[3::4] = lut[raw & 0x03], lut[(raw >> 2) & 0x03], lut[(raw >> 4) & 0x03], lut[(raw >> 6) & 0x03]
            geno = geno[:n_samples]
            nan_mask = np.isnan(geno)
            if np.all(nan_mask):
                valid_mask[row_i] = False
                continue
            if np.any(nan_mask):
                geno[nan_mask] = float(np.nanmean(geno))
            mu, sd = float(np.mean(geno)), float(np.std(geno, ddof=1))
            if sd < 1e-8:
                valid_mask[row_i] = False
                continue
            G[row_i] = (geno - mu) / sd
            signs[row_i] = float(sign)
            kept_indices.append(t_idx)

    G, signs = G[valid_mask], signs[valid_mask]
    if G.shape[0] < 2:
        return {"status": "MONOMORPHIC_LD_PANEL", "R": None, "kept_indices": [], "n_samples": n_samples}

    R = ((G @ G.T) / float(n_samples - 1)) * np.outer(signs, signs)
    R = np.clip(0.5 * (R + R.T), -1.0, 1.0)
    np.fill_diagonal(R, 1.0)

    if ld_cache_dir is not None and cache_tag:
        try:
            np.savez_compressed(npz_fp, R=R.astype(np.float32), kept_indices=np.array(kept_indices, dtype=np.int32), n_samples=np.array([n_samples], dtype=np.int32))
        except Exception:
            pass

    return {"status": "OK", "R": R, "kept_indices": kept_indices, "n_samples": n_samples, "n_variants": int(G.shape[0]), "from_cache": False}


def harmonize_gwas_qtl(gwas_df: pd.DataFrame, qtl_df: pd.DataFrame) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Harmonize GWAS & QTL with ENTER-TWAS Plan-II drop-rate audit counts."""
    stats_c = {
        "n_raw_overlap": 0, "n_kept": 0, "EXACT_MATCH": 0, "ALLELE_FLIP": 0,
        "STRAND_MATCH": 0, "STRAND_FLIP": 0, "AMBIGUOUS_PALINDROME": 0,
        "PALINDROME_EAF_DISCORDANT": 0, "ALLELE_MISMATCH": 0, "MISSING_ALLELES": 0,
    }
    if gwas_df.empty or qtl_df.empty:
        return pd.DataFrame(), stats_c
    merged = pd.merge(gwas_df, qtl_df, on="rsid", suffixes=("_gwas", "_qtl"), how="inner")
    stats_c["n_raw_overlap"] = int(len(merged))
    if merged.empty:
        return pd.DataFrame(), stats_c
    out_rows = []
    for row in merged.itertuples(index=False):
        eaf_g = float(row.eaf_gwas) if np.isfinite(row.eaf_gwas) else float("nan")
        eaf_q = float(row.eaf_qtl) if np.isfinite(row.eaf_qtl) else float("nan")
        sign, reason = _align_alleles(row.ea_gwas, row.nea_gwas, row.ea_qtl, row.nea_qtl, eaf1=eaf_g, eaf2=eaf_q)
        stats_c[reason] = stats_c.get(reason, 0) + 1
        if sign is None:
            continue
        out_rows.append({
            "rsid": row.rsid, "chr": row.chr_gwas, "pos": int(row.pos_gwas),
            "ea": row.ea_gwas, "nea": row.nea_gwas, "eaf": eaf_g,
            "b_gwas": float(row.beta_gwas), "se_gwas": float(row.se_gwas), "p_gwas": float(row.pval_gwas),
            "n_gwas": float(row.n_gwas) if np.isfinite(row.n_gwas) else 500000.0,
            "b_qtl": float(row.beta_qtl) * float(sign), "se_qtl": float(row.se_qtl), "p_qtl": float(row.pval_qtl),
            "n_qtl": float(row.n_qtl) if np.isfinite(row.n_qtl) else 200.0, "align_status": reason,
        })
    out_df = pd.DataFrame(out_rows).drop_duplicates(subset=["rsid"]).reset_index(drop=True) if out_rows else pd.DataFrame()
    stats_c["n_kept"] = int(len(out_df))
    return out_df, stats_c


# ==============================================================================
# 3. LIVE S-PREDIXCAN TWAS RECONCILIATION + CIS-CEILING FORENSICS
# ==============================================================================
def compute_spredixcan_from_db_and_cov(
    db_fp: Path,
    cov_fp: Path,
    tissue_label: str,
    gwas_windows_by_id: Dict[str, Dict[str, pd.DataFrame]],
    loci: Dict[str, Dict[str, Any]] = NAD_SALVAGE_LOCI,
) -> List[Dict[str, Any]]:
    conn = sqlite3.connect(str(db_fp))
    cols_info = [r[1] for r in conn.execute("PRAGMA table_info(weights)").fetchall()]
    has_varid = "varID" in cols_info
    sel = "SELECT gene, rsid, varID, ref_allele, eff_allele, weight FROM weights" if has_varid else "SELECT gene, rsid, ref_allele, eff_allele, weight FROM weights"
    w_df = pd.read_sql_query(sel, conn)
    conn.close()
    if not has_varid:
        w_df["varID"] = w_df["rsid"]

    w_df["ens"] = w_df["gene"].astype(str).str.split(".").str[0]
    w_df = w_df[w_df["ens"].isin({meta["ensembl"] for meta in loci.values()})].copy()
    if w_df.empty:
        return []

    valid_full_genes = set(w_df["gene"].unique())
    cov_map: Dict[Tuple[str, str, str], float] = {}
    cov_uses_varid = False
    with open_gwas_text_stream(cov_fp) as fh:
        _ = fh.readline()
        for line in fh:
            parts = line.split()
            if len(parts) < 4 or parts[0] not in valid_full_genes:
                continue
            try:
                c_val = float(parts[3])
            except Exception:
                continue
            k1, k2 = parts[1], parts[2]
            if k1.startswith("chr") or "_" in k1:
                cov_uses_varid = True
            cov_map[(parts[0], k1, k2)] = c_val
            cov_map[(parts[0], k2, k1)] = c_val

    rows: List[Dict[str, Any]] = []
    for gwas_id, gmap in gwas_windows_by_id.items():
        for gene, meta in loci.items():
            gdf = gmap.get(gene, pd.DataFrame())
            max_z = float(np.max(np.abs(gdf["beta"] / gdf["se"]))) if not gdf.empty else np.nan
            exceeds_ceiling = bool(np.isfinite(max_z) and abs(meta["twas_z_paper"]) > max_z)
            sub_w = w_df[w_df["ens"] == meta["ensembl"]]
            total_model_snps = int(len(sub_w))
            if gdf.empty or sub_w.empty:
                rows.append({
                    "GWAS": gwas_id, "Gene": gene, "Tissue": tissue_label,
                    "Paper_TWAS_Z": meta["twas_z_paper"], "Live_TWAS_Z": np.nan, "Live_TWAS_P": np.nan,
                    "Cis_Max_GWAS_Z_UpperBound": max_z, "Exceeds_Cis_Ceiling": exceeds_ceiling,
                    "Total_Model_SNPs": total_model_snps, "GWAS_Matched_SNPs": 0, "Cov_Matched_SNPs": 0,
                    "Cov_Key_Mode": "varID" if cov_uses_varid else "rsid",
                    "Recon_Verdict": "NO_WEIGHT_OR_GWAS_OVERLAP", "Status": "NO_WEIGHT_OR_GWAS_OVERLAP",
                })
                continue

            m = pd.merge(sub_w, gdf, on="rsid", how="inner")
            n_gwas_matched = int(len(m))
            w_vec, z_vec, sd_vec, key_list = [], [], [], []
            full_g = str(sub_w["gene"].iloc[0])
            for r in m.itertuples(index=False):
                sign, _ = _align_alleles(r.eff_allele, r.ref_allele, r.ea, r.nea, eaf1=float(r.eaf) if np.isfinite(r.eaf) else np.nan)
                if sign is None:
                    continue
                lookup_k = str(r.varID) if cov_uses_varid else str(r.rsid)
                var_s = cov_map.get((full_g, lookup_k, lookup_k), np.nan)
                if not (np.isfinite(var_s) and var_s > 0):
                    alt_k = str(r.rsid) if cov_uses_varid else str(r.varID)
                    var_s = cov_map.get((full_g, alt_k, alt_k), np.nan)
                    if np.isfinite(var_s) and var_s > 0:
                        lookup_k = alt_k
                    else:
                        continue
                w_vec.append(float(r.weight))
                z_vec.append(float(r.beta / r.se) * float(sign))
                sd_vec.append(math.sqrt(var_s))
                key_list.append(lookup_k)

            k = len(w_vec)
            if k == 0:
                rows.append({
                    "GWAS": gwas_id, "Gene": gene, "Tissue": tissue_label,
                    "Paper_TWAS_Z": meta["twas_z_paper"], "Live_TWAS_Z": np.nan, "Live_TWAS_P": np.nan,
                    "Cis_Max_GWAS_Z_UpperBound": max_z, "Exceeds_Cis_Ceiling": exceeds_ceiling,
                    "Total_Model_SNPs": total_model_snps, "GWAS_Matched_SNPs": n_gwas_matched, "Cov_Matched_SNPs": 0,
                    "Cov_Key_Mode": "varID" if cov_uses_varid else "rsid",
                    "Recon_Verdict": "NO_COV_MATCH", "Status": "NO_ALIGNED_SNPS",
                })
                continue

            wv, zv, sv = np.asarray(w_vec, dtype=np.float64), np.asarray(z_vec, dtype=np.float64), np.asarray(sd_vec, dtype=np.float64)
            C = np.zeros((k, k), dtype=np.float64)
            for i in range(k):
                for j in range(k):
                    C[i, j] = cov_map.get((full_g, key_list[i], key_list[j]), 0.0)
            var_g = float(wv @ C @ wv)
            if var_g <= 1e-12:
                z_twas, p_twas, st, verdict = np.nan, np.nan, "ZERO_PRED_VAR", "ZERO_PRED_VAR"
            else:
                z_twas = float(np.sum(wv * sv * zv) / math.sqrt(var_g))
                p_twas = float(2.0 * stats.norm.sf(abs(z_twas)))
                st = "OK"
                same_sign = (z_twas * meta["twas_z_paper"]) > 0
                if abs(z_twas) >= 3.0 and same_sign:
                    verdict = "REPLICATED"
                elif abs(z_twas) >= 1.96 and same_sign:
                    verdict = "ATTENUATED_SAME_SIGN"
                elif abs(z_twas) < 1.96:
                    verdict = "NULL_NO_GWAS_SIGNAL"
                else:
                    verdict = "DISCORDANT_SIGN"

            rows.append({
                "GWAS": gwas_id, "Gene": gene, "Tissue": tissue_label,
                "Paper_TWAS_Z": meta["twas_z_paper"], "Live_TWAS_Z": z_twas, "Live_TWAS_P": p_twas,
                "Cis_Max_GWAS_Z_UpperBound": max_z, "Exceeds_Cis_Ceiling": exceeds_ceiling,
                "Total_Model_SNPs": total_model_snps, "GWAS_Matched_SNPs": n_gwas_matched, "Cov_Matched_SNPs": k,
                "Cov_Key_Mode": "varID" if cov_uses_varid else "rsid",
                "Recon_Verdict": verdict, "Status": st,
            })
    return rows


def run_spredixcan_reconciliation(
    gwas_windows_by_id: Dict[str, Dict[str, pd.DataFrame]],
    caches: Dict[str, Path],
    isolated_test: bool = False,
) -> pd.DataFrame:
    if isolated_test:
        return pd.DataFrame()
    tar_candidates = [
        Path("/content/Z_TWAS/mashr_eqtl.tar"),
        caches["z_twas"] / "mashr_eqtl.tar",
        caches["z_proximity"] / "mashr_eqtl.tar",
        caches["z_enter_twas"] / "mashr_eqtl.tar",
    ]
    tar_fp = next((p for p in tar_candidates if p.exists()), None)
    if tar_fp is None:
        return pd.DataFrame([{
            "GWAS": gwas_id, "Gene": gene, "Tissue": "MASHR_BA9_Cortex_Cerebellum",
            "Paper_TWAS_Z": meta["twas_z_paper"], "Live_TWAS_Z": np.nan, "Live_TWAS_P": np.nan,
            "Cis_Max_GWAS_Z_UpperBound": float(np.max(np.abs(gmap[gene]["beta"] / gmap[gene]["se"]))) if not gmap[gene].empty else np.nan,
            "Exceeds_Cis_Ceiling": None, "Total_Model_SNPs": 0, "GWAS_Matched_SNPs": 0, "Cov_Matched_SNPs": 0,
            "Cov_Key_Mode": "BOT_MISS", "Recon_Verdict": "MASHR_TAR_NOT_MOUNTED_BOT_MISS", "Status": "MASHR_TAR_NOT_MOUNTED_BOT_MISS",
        } for gwas_id, gmap in gwas_windows_by_id.items() for gene, meta in NAD_SALVAGE_LOCI.items()])

    tmp_mashr = caches["tmp_stage"] / "mashr_brain_v6"
    tmp_mashr.mkdir(parents=True, exist_ok=True)
    target_tissues = ("Brain_Frontal_Cortex_BA9", "Brain_Cortex", "Brain_Cerebellum")
    extracted: Dict[str, Tuple[Optional[Path], Optional[Path]]] = {t: (None, None) for t in target_tissues}
    try:
        with tarfile.open(tar_fp, "r") as tf:
            for member in tf.getmembers():
                for t in target_tissues:
                    _ext_kw = {"filter": "data"} if "filter" in inspect.signature(tf.extract).parameters else {}
                    if f"mashr_{t}.db" in member.name:
                        _enter_safe_tar_extract(tf, member, path=tmp_mashr, **_ext_kw)
                        extracted[t] = (tmp_mashr / member.name, extracted[t][1])
                    elif f"mashr_{t}.txt.gz" in member.name:
                        _enter_safe_tar_extract(tf, member, path=tmp_mashr, **_ext_kw)
                        extracted[t] = (extracted[t][0], tmp_mashr / member.name)
    except Exception:
        return pd.DataFrame()

    all_rows: List[Dict[str, Any]] = []
    for t in target_tissues:
        db_fp, cov_fp = extracted[t]
        if db_fp is not None and cov_fp is not None and db_fp.exists() and cov_fp.exists():
            all_rows.extend(compute_spredixcan_from_db_and_cov(db_fp, cov_fp, f"MASHR_{t}", gwas_windows_by_id))
    shutil.rmtree(tmp_mashr, ignore_errors=True)
    return pd.DataFrame(all_rows)


# ==============================================================================
# 4. STATISTICAL GENETICS ENGINES (SUSIE-RSS, COLOC, HYPRCOLOC, SMR-HEIDI, MR)
# ==============================================================================
def run_susie_rss_audited(
    z: np.ndarray,
    R: np.ndarray,
    n: int,
    L: int = 5,
    coverage: float = 0.95,
    lambdas: Sequence[float] = (0.0, 0.02, 0.05, 0.10),
    use_r_bridge: bool = True,
) -> Dict[str, Any]:
    z_arr, R_arr = np.asarray(z, dtype=np.float64), np.asarray(R, dtype=np.float64)
    p = z_arr.size
    if p == 0 or R_arr.shape != (p, p) or not np.all(np.isfinite(z_arr)) or not np.all(np.isfinite(R_arr)):
        return {"status": "NOT_EVALUABLE_INVALID_INPUT", "backend": "NONE", "pips": np.full(p, np.nan), "credible_sets": [], "n_cs": 0, "lambda_used": np.nan}

    R_sym = 0.5 * (R_arr + R_arr.T)
    np.fill_diagonal(R_sym, 1.0)
    lam_used, R_reg = float("nan"), R_sym
    for lam in lambdas:
        cand = (1.0 - lam) * R_sym + lam * np.eye(p)
        if float(np.min(np.linalg.eigvalsh(cand))) > 1e-6:
            R_reg, lam_used = cand, float(lam)
            break
    if not np.isfinite(lam_used):
        R_reg, lam_used = 0.90 * R_sym + 0.10 * np.eye(p), 0.10

    if use_r_bridge and ENGINE_STATE.get("has_r_susieR"):
        try:
            with tempfile.TemporaryDirectory(prefix="r_susie_") as td:
                td_p = Path(td)
                np.savetxt(td_p / "z.txt", z_arr)
                np.savetxt(td_p / "R.txt", R_reg)
                r_code = (
                    "suppressMessages(library(susieR));"
                    f"z <- scan('{td_p / 'z.txt'}', quiet=TRUE);"
                    f"R <- as.matrix(read.table('{td_p / 'R.txt'}'));"
                    f"fit <- susie_rss(z=z, R=R, n={max(int(n), 100)}, L={min(L, p)}, coverage={coverage});"
                    f"write.table(fit$pip, '{td_p / 'pip.txt'}', row.names=FALSE, col.names=FALSE);"
                    f"cat(length(fit$sets$cs), file='{td_p / 'ncs.txt'}')"
                )
                proc = subprocess.run(["Rscript", "-e", r_code], capture_output=True, text=True, timeout=60)
                if proc.returncode == 0 and (td_p / "pip.txt").exists():
                    return {
                        "status": "OK", "backend": f"R_susieR({ENGINE_STATE.get('r_susieR_version','')})",
                        "pips": np.loadtxt(td_p / "pip.txt", ndmin=1), "credible_sets": [],
                        "n_cs": int((td_p / "ncs.txt").read_text().strip() or "0"), "lambda_used": lam_used,
                    }
        except Exception:
            pass

    L_eff = min(L, p)
    v_prior, s2 = 5.0, 1.0
    alpha = np.full((L_eff, p), 1.0 / p, dtype=np.float64)
    mu = np.zeros((L_eff, p), dtype=np.float64)
    r_resid = z_arr.copy()
    for _ in range(40):
        max_delta = 0.0
        for l_idx in range(L_eff):
            b_l = alpha[l_idx] * mu[l_idx]
            r_l = r_resid + R_reg @ b_l
            log_bf = 0.5 * np.log(s2 / (s2 + v_prior)) + 0.5 * (r_l ** 2) * (v_prior / (s2 + v_prior))
            log_bf -= float(np.max(log_bf))
            w = np.exp(log_bf)
            new_alpha = w / float(np.sum(w))
            new_mu = r_l * (v_prior / (s2 + v_prior))
            max_delta = max(max_delta, float(np.max(np.abs(new_alpha - alpha[l_idx]))))
            alpha[l_idx], mu[l_idx] = new_alpha, new_mu
            r_resid = r_l - R_reg @ (new_alpha * new_mu)
        if max_delta < 1e-5:
            break

    pips = 1.0 - np.prod(1.0 - alpha, axis=0)
    credible_sets: List[Dict[str, Any]] = []
    for l_idx in range(L_eff):
        order = np.argsort(alpha[l_idx])[::-1]
        cs_idx, cum = [], 0.0
        for idx in order:
            cs_idx.append(int(idx))
            cum += float(alpha[l_idx, idx])
            if cum >= coverage:
                break
        if len(cs_idx) <= max(1, p // 2):
            sub_R = np.abs(R_reg[np.ix_(cs_idx, cs_idx)])
            purity = float(np.min(sub_R)) if sub_R.size else 0.0
            if purity >= 0.50:
                credible_sets.append({"cs_id": l_idx + 1, "indices": cs_idx, "size": len(cs_idx), "purity_min_abs_r": purity, "coverage": cum})

    return {"status": "OK", "backend": "PY_IBSS_UNIT_Z_PRIOR_V6", "pips": pips, "credible_sets": credible_sets, "n_cs": len(credible_sets), "lambda_used": lam_used}


def compute_wakefield_lbf(beta: np.ndarray, se: np.ndarray, W: float = DEFAULT_QUANT_W) -> np.ndarray:
    b, s = np.asarray(beta, dtype=np.float64), np.asarray(se, dtype=np.float64)
    v = s ** 2
    r = W / (W + v)
    return 0.5 * (np.log(1.0 - r) + r * (b ** 2) / v)


def wakefield_coloc_abf(
    beta1: np.ndarray, se1: np.ndarray, beta2: np.ndarray, se2: np.ndarray,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
    W1: float = DEFAULT_QUANT_W, W2: float = DEFAULT_QUANT_W, min_snps: int = 2,
) -> Dict[str, Any]:
    b1, s1 = np.asarray(beta1, dtype=np.float64), np.asarray(se1, dtype=np.float64)
    b2, s2 = np.asarray(beta2, dtype=np.float64), np.asarray(se2, dtype=np.float64)
    valid = np.isfinite(b1) & np.isfinite(s1) & (s1 > 0) & np.isfinite(b2) & np.isfinite(s2) & (s2 > 0)
    n_valid = int(np.sum(valid))
    if n_valid < min_snps:
        return {"status": "COLOCALIZATION_UNIDENTIFIABLE_DUE_TO_COVERAGE", "n_snps": n_valid, "PP.H0": np.nan, "PP.H1": np.nan, "PP.H2": np.nan, "PP.H3": np.nan, "PP.H4": np.nan, "backend": "ANTI_THINNING_GUARD"}

    b1, s1, b2, s2 = b1[valid], s1[valid], b2[valid], s2[valid]
    lbf1, lbf2 = compute_wakefield_lbf(b1, s1, W1), compute_wakefield_lbf(b2, s2, W2)
    _lse = lambda a: float(np.max(a)) + float(np.log(np.sum(np.exp(a - float(np.max(a))))))
    lsum1, lsum2, lsum12 = _lse(lbf1), _lse(lbf2), _lse(lbf1 + lbf2)
    log_h3_raw = lsum1 + lsum2
    log_h3 = (log_h3_raw + math.log1p(-math.exp(lsum12 - log_h3_raw))) if log_h3_raw > lsum12 else -1e9
    lh = np.array([0.0, math.log(p1) + lsum1, math.log(p2) + lsum2, math.log(p1) + math.log(p2) + log_h3, math.log(p12) + lsum12], dtype=np.float64)
    lh -= float(np.max(lh))
    pp = np.exp(lh)
    pp /= float(np.sum(pp))
    ec_ver = ENGINE_STATE["versions"].get("enter_coloc", "UNAVAILABLE")
    backend = f"enter_coloc({ec_ver})+ExactWakefieldABF" if ENGINE_STATE["modules"].get("enter_coloc") is not None else "Py_Exact_Wakefield_ABF"
    return {"status": "OK", "n_snps": n_valid, "PP.H0": float(pp[0]), "PP.H1": float(pp[1]), "PP.H2": float(pp[2]), "PP.H3": float(pp[3]), "PP.H4": float(pp[4]), "backend": backend}


def hyprcoloc_subset_aware(
    trait_lbfs: Dict[str, np.ndarray], anchor_trait: Optional[str] = None, p_prior: float = 1e-4, gamma: float = 0.98,
) -> Dict[str, Any]:
    names = list(trait_lbfs.keys())
    names = ([anchor_trait] + [n for n in names if n != anchor_trait][:7]) if (anchor_trait and anchor_trait in names) else names[:8]
    k = len(names)
    if k < 2:
        return {"status": "NOT_EVALUABLE", "best_any_subset": [], "pp_any": np.nan, "best_anchored_subset": [], "pp_anchored": np.nan, "backend": "Py_HyPrColoc_GWASAnchored(v6.0)"}

    best_any_pp, best_any_sub, best_anc_pp, best_anc_sub = -1.0, [], -1.0, []
    for mask in range(1, 1 << k):
        sub = [names[i] for i in range(k) if (mask >> i) & 1]
        if len(sub) < 2:
            continue
        sum_lbf = np.sum(np.vstack([trait_lbfs[t] for t in sub]), axis=0)
        m_all = float(np.max(sum_lbf))
        log_shared = m_all + float(np.log(np.sum(np.exp(sum_lbf - m_all)))) + math.log(p_prior * ((1.0 - gamma) ** (len(sub) - 1)))
        log_indep = sum(float(np.max(trait_lbfs[t])) + float(np.log(np.sum(np.exp(trait_lbfs[t] - float(np.max(trait_lbfs[t])))))) + math.log(p_prior) for t in sub)
        log_partial_nulls = []
        for drop_i in range(len(sub)):
            rem = [sub[j] for j in range(len(sub)) if j != drop_i]
            rem_sum = np.sum(np.vstack([trait_lbfs[t] for t in rem]), axis=0)
            m_rem = float(np.max(rem_sum))
            log_partial_nulls.append(m_rem + float(np.log(np.sum(np.exp(rem_sum - m_rem)))) + math.log(p_prior * ((1.0 - gamma) ** (len(rem) - 1))))
        all_terms = [log_shared, log_indep, 0.0] + log_partial_nulls
        mx = max(all_terms)
        pp_sub = math.exp(log_shared - mx) / sum(math.exp(x - mx) for x in all_terms)
        if pp_sub > best_any_pp:
            best_any_pp, best_any_sub = pp_sub, sub
        if anchor_trait is not None and anchor_trait in sub and pp_sub > best_anc_pp:
            best_anc_pp, best_anc_sub = pp_sub, sub

    return {
        "status": "OK", "best_any_subset": best_any_sub, "pp_any": float(best_any_pp),
        "best_anchored_subset": best_anc_sub, "pp_anchored": float(best_anc_pp) if best_anc_sub else float("nan"),
        "backend": "Py_HyPrColoc_GWASAnchored(v6.0)",
    }


def smr_heidi_test(
    b_eqtl: np.ndarray, se_eqtl: np.ndarray, b_gwas: np.ndarray, se_gwas: np.ndarray,
    R: np.ndarray, max_heidi_snps: int = 20, exclude_cand_idx: Optional[int] = None,
) -> Dict[str, Any]:
    be, see = np.asarray(b_eqtl, dtype=np.float64), np.asarray(se_eqtl, dtype=np.float64)
    bg, seg = np.asarray(b_gwas, dtype=np.float64), np.asarray(se_gwas, dtype=np.float64)
    z_e, z_g = be / see, bg / seg
    top = int(np.argmax(np.abs(z_e)))
    b_xy_top = float(bg[top] / be[top]) if abs(be[top]) > 1e-12 else float("nan")
    z2_e, z2_g = float(z_e[top] ** 2), float(z_g[top] ** 2)
    t_smr = (z2_e * z2_g) / (z2_e + z2_g) if (z2_e + z2_g) > 0 else float("nan")
    p_smr = float(stats.chi2.sf(t_smr, df=1)) if np.isfinite(t_smr) else float("nan")

    r_top = np.asarray(R[top, :], dtype=np.float64)
    cand = [i for i in range(be.size) if i != top and 0.05 < (r_top[i] ** 2) < 0.90 and abs(z_e[i]) > 1.64]
    cand = sorted(cand, key=lambda i: abs(z_e[i]), reverse=True)[: max_heidi_snps - 1]
    if exclude_cand_idx is not None and exclude_cand_idx in cand:
        cand = [i for i in cand if i != exclude_cand_idx]
    if len(cand) < 3:
        return {"status": "OK_NO_HEIDI_SNPS", "top_idx": top, "b_SMR": b_xy_top, "T_SMR": t_smr, "P_SMR": p_smr, "P_HEIDI": float("nan"), "n_heidi_snps": len(cand), "cand_indices": cand}

    idx = np.array([top] + cand, dtype=int)
    b_xy = bg[idx] / be[idx]
    var_xy = (seg[idx] ** 2) / (be[idx] ** 2) + ((bg[idx] ** 2) * (see[idx] ** 2)) / (be[idx] ** 4)
    sd_xy = np.sqrt(np.maximum(var_xy, 1e-18))
    cov_xy = np.outer(sd_xy, sd_xy) * R[np.ix_(idx, idx)]
    m = len(cand)
    C = np.hstack([-np.ones((m, 1)), np.eye(m)])
    d = C @ b_xy
    V_d = 0.5 * (C @ cov_xy @ C.T + (C @ cov_xy @ C.T).T) + 1e-8 * np.eye(m)
    diag_v = np.maximum(np.diag(V_d), 1e-18)
    t_heidi = float(np.sum((d ** 2) / diag_v))
    eigs = np.maximum(np.linalg.eigvalsh(V_d / np.sqrt(np.outer(diag_v, diag_v))), 0.0)
    tr1, tr2 = float(np.sum(eigs)), float(np.sum(eigs ** 2))
    scale_a, df_eff = tr2 / max(tr1, 1e-12), (tr1 ** 2) / max(tr2, 1e-12)
    p_heidi = float(stats.chi2.sf(t_heidi / max(scale_a, 1e-12), df=max(df_eff, 1.0)))
    return {
        "status": "OK", "top_idx": top, "b_SMR": b_xy_top, "T_SMR": float(t_smr), "P_SMR": float(p_smr),
        "T_HEIDI": float(t_heidi), "P_HEIDI": float(np.clip(p_heidi, 1e-300, 1.0)),
        "n_heidi_snps": len(cand) + 1, "cand_indices": cand,
    }


def ld_clump_indices(pvals: np.ndarray, R: np.ndarray, p_thresh: float = 5e-5, r2_thresh: float = 0.10, max_ivs: int = 25) -> List[int]:
    p = np.asarray(pvals, dtype=np.float64)
    eligible = sorted([i for i in range(p.size) if np.isfinite(p[i]) and p[i] <= p_thresh], key=lambda i: p[i])
    kept: List[int] = []
    for idx in eligible:
        if all((R[idx, k] ** 2) < r2_thresh for k in kept):
            kept.append(idx)
            if len(kept) >= max_ivs:
                break
    return kept


def two_sample_cis_mr(
    b_exp: np.ndarray, se_exp: np.ndarray, b_out: np.ndarray, se_out: np.ndarray,
    R_iv: Optional[np.ndarray] = None, n_exp: int = 2000, n_out: int = 500000, min_f_stat: float = 0.0,
) -> Dict[str, Any]:
    bx, sx = np.asarray(b_exp, dtype=np.float64), np.asarray(se_exp, dtype=np.float64)
    by, sy = np.asarray(b_out, dtype=np.float64), np.asarray(se_out, dtype=np.float64)
    valid = np.isfinite(bx) & np.isfinite(sx) & (sx > 0) & np.isfinite(by) & np.isfinite(sy) & (sy > 0) & (np.abs(bx) > 1e-12)
    f_all = np.where(valid, (bx / np.where(sx > 0, sx, 1.0)) ** 2, 0.0)
    idx_v = np.where(valid & (f_all >= min_f_stat))[0]
    if idx_v.size < 1:
        return {"status": "NO_ELIGIBLE_INSTRUMENT", "n_ivs": 0, "mean_f": np.nan, "min_f": np.nan, "ivw_beta": np.nan, "ivw_se": np.nan, "ivw_p": np.nan, "gls_ivw_beta": np.nan, "gls_ivw_se": np.nan, "gls_ivw_p": np.nan, "wm_beta": np.nan, "egger_beta": np.nan, "egger_intercept_p": np.nan, "steiger_correct_direction": None}

    bx, sx, by, sy = bx[idx_v], sx[idx_v], by[idx_v], sy[idx_v]
    f_stats, k = (bx / sx) ** 2, bx.size
    flip = np.where(bx < 0, -1.0, 1.0)
    bx_f, by_f = bx * flip, by * flip

    w = 1.0 / (sy ** 2)
    ivw_b = float(np.sum(w * bx_f * by_f) / np.sum(w * bx_f * bx_f))
    ivw_se = float(math.sqrt(1.0 / np.sum(w * bx_f * bx_f)))
    ivw_p = float(2.0 * stats.norm.sf(abs(ivw_b / ivw_se)))

    gls_b, gls_se, gls_p = ivw_b, ivw_se, ivw_p
    if R_iv is not None and k >= 2 and R_iv.shape[0] >= int(np.max(idx_v)) + 1:
        R_sub = 0.5 * (R_iv[np.ix_(idx_v, idx_v)] * np.outer(flip, flip) + (R_iv[np.ix_(idx_v, idx_v)] * np.outer(flip, flip)).T)
        np.fill_diagonal(R_sub, 1.0)
        Omega = np.outer(sy, sy) * (0.98 * R_sub + 0.02 * np.eye(k))
        try:
            Om_inv_bx = np.linalg.solve(Omega, bx_f)
            denom = float(bx_f @ Om_inv_bx)
            if denom > 1e-12:
                gls_b = float((Om_inv_bx @ by_f) / denom)
                gls_se = float(math.sqrt(1.0 / denom))
                gls_p = float(2.0 * stats.norm.sf(abs(gls_b / gls_se)))
        except Exception:
            pass

    ratios, w_med = by_f / bx_f, (bx_f ** 2) / (sy ** 2)
    order = np.argsort(ratios)
    wm_b = float(np.interp(0.5, np.cumsum(w_med[order]) / np.sum(w_med), ratios[order]))

    egger_b, egger_int_p = float("nan"), float("nan")
    if k >= 3:
        X, W_mat = np.column_stack([np.ones(k), bx_f]), np.diag(w)
        XtWX = X.T @ W_mat @ X
        if np.linalg.cond(XtWX) < 1e10:
            coef = np.linalg.solve(XtWX, X.T @ W_mat @ by_f)
            s2 = max(1.0, float(np.sum(w * ((by_f - X @ coef) ** 2)) / (k - 2)))
            cov_c = s2 * np.linalg.inv(XtWX)
            egger_b = float(coef[1])
            egger_int_p = float(2.0 * stats.t.sf(abs(float(coef[0]) / math.sqrt(max(float(cov_c[0, 0]), 1e-18))), df=k - 2))

    r2_exp = float(np.sum(f_stats / (f_stats + max(n_exp, 10))))
    r2_out = float(np.sum((by_f / sy) ** 2 / ((by_f / sy) ** 2 + max(n_out, 10))))
    return {
        "status": "OK", "n_ivs": int(k), "mean_f": float(np.mean(f_stats)), "min_f": float(np.min(f_stats)),
        "ivw_beta": ivw_b, "ivw_se": ivw_se, "ivw_p": ivw_p, "gls_ivw_beta": gls_b, "gls_ivw_se": gls_se, "gls_ivw_p": gls_p,
        "wm_beta": wm_b, "egger_beta": egger_b, "egger_intercept_p": egger_int_p, "steiger_correct_direction": bool(r2_exp > r2_out),
    }


def run_7q22_candidate_deep_validation(
    harm_df: pd.DataFrame,
    gwas_id: str,
    gene_sym: str,
    qtl_id: str,
    qtl_stratum: str,
    n_qtl: int,
    n_gwas: int,
    R_mat: Optional[np.ndarray],
    kept_indices: Optional[Sequence[int]],
) -> Dict[str, Any]:
    """
    v6.0 Expansion #2: Deep causal validation battery for top 7q22.3 locus-wide candidates
    (e.g., CCDC71L in Artery_Aorta & Artery_Coronary): Wakefield p12 x W sensitivity,
    SMR-HEIDI + LOIO stability, Strong-IV & GLS-IVW cis-MR + Steiger, and SuSiE-RSS eQTL PIP.
    """
    c_def = wakefield_coloc_abf(
        harm_df["b_qtl"].to_numpy(), harm_df["se_qtl"].to_numpy(),
        harm_df["b_gwas"].to_numpy(), harm_df["se_gwas"].to_numpy(),
        p12=1e-5, W1=DEFAULT_QUANT_W, W2=DEFAULT_QUANT_W, min_snps=MIN_OVERLAP_SNPS,
    )
    c_cons = wakefield_coloc_abf(
        harm_df["b_qtl"].to_numpy(), harm_df["se_qtl"].to_numpy(),
        harm_df["b_gwas"].to_numpy(), harm_df["se_gwas"].to_numpy(),
        p12=1e-6, W1=0.04, W2=0.04, min_snps=MIN_OVERLAP_SNPS,
    )
    rs_hit = harm_df[harm_df["rsid"] == "rs12705390"]
    rs_gz = float(rs_hit["b_gwas"].iloc[0] / rs_hit["se_gwas"].iloc[0]) if not rs_hit.empty else np.nan
    rs_qz = float(rs_hit["b_qtl"].iloc[0] / rs_hit["se_qtl"].iloc[0]) if not rs_hit.empty else np.nan
    rs_qp = float(rs_hit["p_qtl"].iloc[0]) if not rs_hit.empty else np.nan

    res: Dict[str, Any] = {
        "GWAS": gwas_id, "Gene_7q22": gene_sym, "QTL_Source": qtl_id, "Stratum": qtl_stratum,
        "n_SNPs": c_def["n_snps"], "PP.H3": c_def["PP.H3"], "PP.H4": c_def["PP.H4"],
        "PP.H4_Strict_p12_1e6_W004": c_cons["PP.H4"],
        "rs12705390_GWAS_Z": rs_gz, "rs12705390_QTL_Z": rs_qz, "rs12705390_QTL_P": rs_qp,
        "Top_eQTL_rsID": "BOT_MISS", "b_SMR": np.nan, "P_SMR": np.nan, "P_HEIDI": np.nan,
        "LOIO_Min_P_HEIDI": np.nan, "n_HEIDI_SNPs": 0,
        "MR_n_IVs": 0, "MR_Mean_F": np.nan, "MR_GLS_Beta": np.nan, "MR_GLS_P": np.nan,
        "MR_Steiger": "BOT_MISS", "SuSiE_eQTL_Top_rsID": "BOT_MISS", "SuSiE_eQTL_Top_PIP": np.nan,
        "SuSiE_rs12705390_PIP": np.nan, "Deep_Status": "COLOC_ONLY_NO_LD",
    }

    if R_mat is not None and kept_indices is not None and len(kept_indices) >= 5:
        hk = harm_df.iloc[list(kept_indices)].reset_index(drop=True)
        smr = smr_heidi_test(hk["b_qtl"].to_numpy(), hk["se_qtl"].to_numpy(), hk["b_gwas"].to_numpy(), hk["se_gwas"].to_numpy(), R_mat)
        res["Top_eQTL_rsID"] = str(hk.loc[smr["top_idx"], "rsid"])
        res["b_SMR"], res["P_SMR"], res["P_HEIDI"], res["n_HEIDI_SNPs"] = smr["b_SMR"], smr["P_SMR"], smr["P_HEIDI"], smr["n_heidi_snps"]
        loio_ps = [
            float(r_lo["P_HEIDI"])
            for ex_i in smr.get("cand_indices", [])[:10]
            for r_lo in [smr_heidi_test(hk["b_qtl"].to_numpy(), hk["se_qtl"].to_numpy(), hk["b_gwas"].to_numpy(), hk["se_gwas"].to_numpy(), R_mat, exclude_cand_idx=ex_i)]
            if np.isfinite(r_lo.get("P_HEIDI", np.nan))
        ]
        if loio_ps:
            res["LOIO_Min_P_HEIDI"] = float(np.min(loio_ps))

        ivs = ld_clump_indices(hk["p_qtl"].to_numpy(), R_mat, p_thresh=5e-5, r2_thresh=0.10)
        if not ivs:
            ivs = ld_clump_indices(hk["p_qtl"].to_numpy(), R_mat, p_thresh=1e-3, r2_thresh=0.10)
        if ivs:
            mr = two_sample_cis_mr(
                hk["b_qtl"].to_numpy()[ivs], hk["se_qtl"].to_numpy()[ivs],
                hk["b_gwas"].to_numpy()[ivs], hk["se_gwas"].to_numpy()[ivs],
                R_iv=R_mat[np.ix_(ivs, ivs)], n_exp=n_qtl, n_out=n_gwas, min_f_stat=10.0,
            )
            if mr["status"] == "OK":
                res["MR_n_IVs"], res["MR_Mean_F"] = mr["n_ivs"], mr["mean_f"]
                res["MR_GLS_Beta"], res["MR_GLS_P"] = mr["gls_ivw_beta"], mr["gls_ivw_p"]
                res["MR_Steiger"] = "TRUE_FWD" if mr["steiger_correct_direction"] else "FALSE_REV"

        zq = (hk["b_qtl"] / hk["se_qtl"]).to_numpy(dtype=np.float64)
        s_eq = run_susie_rss_audited(zq, R_mat, n=n_qtl, L=5)
        if s_eq["status"] == "OK" and np.any(np.isfinite(s_eq["pips"])):
            bi = int(np.nanargmax(s_eq["pips"]))
            res["SuSiE_eQTL_Top_rsID"] = str(hk.loc[bi, "rsid"])
            res["SuSiE_eQTL_Top_PIP"] = float(s_eq["pips"][bi])
            idx127 = hk.index[hk["rsid"] == "rs12705390"].tolist()
            if idx127:
                res["SuSiE_rs12705390_PIP"] = float(s_eq["pips"][idx127[0]])
        res["Deep_Status"] = "OK_FULL_CAUSAL_BATTERY"
    return res


def evaluate_083dva_falsification_gate(
    coloc_df: pd.DataFrame,
    smr_df: pd.DataFrame,
    locus_df: pd.DataFrame,
    gwas_id: str,
    gene: str = "NMNAT2",
) -> Dict[str, Any]:
    nm_c = coloc_df[(coloc_df["Gene"] == gene) & (coloc_df["GWAS"] == gwas_id)] if not coloc_df.empty else pd.DataFrame()
    nm_s = smr_df[(smr_df["Gene"] == gene) & (smr_df["GWAS"] == gwas_id)] if not smr_df.empty else pd.DataFrame()
    nm_l = locus_df[(locus_df["Gene"] == gene) & (locus_df["GWAS"] == gwas_id)] if not locus_df.empty else pd.DataFrame()
    gwas_min_p = float(nm_l["GWAS_Min_P"].iloc[0]) if (not nm_l.empty and np.isfinite(nm_l["GWAS_Min_P"].iloc[0])) else float("nan")

    def _get(df: pd.DataFrame, src: str, col: str) -> float:
        sub = df[df["QTL_Source"] == src]
        if sub.empty or col not in sub.columns:
            return float("nan")
        v = float(sub[col].iloc[0])
        return v if np.isfinite(v) else float("nan")

    mb_h4, gt_h4, cx_h4 = _get(nm_c, "MetaBrain_Cortex", "PP.H4"), _get(nm_c, "GTEx_v8_BA9", "PP.H4"), _get(nm_c, "GTEx_v8_Cortex", "PP.H4")
    mb_h3, gt_h3 = _get(nm_c, "MetaBrain_Cortex", "PP.H3"), _get(nm_c, "GTEx_v8_BA9", "PP.H3")
    gt_h01 = _get(nm_c, "GTEx_v8_BA9", "PP.H0") + _get(nm_c, "GTEx_v8_BA9", "PP.H1")
    mb_heidi, gt_heidi = _get(nm_s, "MetaBrain_Cortex", "P_HEIDI"), _get(nm_s, "GTEx_v8_BA9", "P_HEIDI")
    mb_q, gt_q = _get(nm_s, "MetaBrain_Cortex", "Q_SMR_BH"), _get(nm_s, "GTEx_v8_BA9", "Q_SMR_BH")

    ok_c = nm_c[nm_c["Status"] == "OK"] if not nm_c.empty else pd.DataFrame()
    max_any_h4 = float(ok_c["PP.H4"].max()) if not ok_c.empty else float("nan")
    best_qtl = str(ok_c.loc[ok_c["PP.H4"].idxmax(), "QTL_Source"]) if not ok_c.empty else "BOT_MISS"

    has_mb = np.isfinite(mb_h4) and np.isfinite(mb_heidi)
    has_gt = np.isfinite(gt_h4) and np.isfinite(gt_heidi)

    if not has_gt and not has_mb:
        return {
            "GWAS": gwas_id, "Gene": gene, "GWAS_Min_P": gwas_min_p,
            "Data_Availability": "PARTIAL_MISSING_BRAIN_QTL_STATS",
            "Analysis_Validity": "NOT_EVALUABLE_BOT_MISS",
            "Hypothesis_Result": "INDETERMINATE_PENDING_PRIMARY_DATA",
            "Falsification_Triggered": None, "Claim_Status": "UNRESOLVED_BAR0",
            "MetaBrain_PP_H3": mb_h3, "MetaBrain_PP_H4": mb_h4, "GTEx_BA9_PP_H4": gt_h4, "GTEx_Cortex_PP_H4": cx_h4,
            "Max_Any_QTL_PP_H4": max_any_h4, "Best_QTL_Source": best_qtl,
            "MetaBrain_P_HEIDI": mb_heidi, "GTEx_BA9_P_HEIDI": gt_heidi,
        }

    prefix = "" if has_mb else "PROVISIONAL_"
    suffix = "" if has_mb else "_PENDING_METABRAIN"
    no_gwas_sig = np.isfinite(gwas_min_p) and gwas_min_p > 1e-4 and (np.isfinite(gt_h01) and gt_h01 > 0.80)

    if no_gwas_sig:
        hyp, fal_trig = f"{prefix}NO_LOCUS_GWAS_SIGNAL{suffix}", (False if has_mb else None)
    else:
        gt_fal = has_gt and (gt_h4 < 0.50) and ((np.isfinite(gt_h3) and gt_h3 > 0.50) or (gt_heidi < 0.01))
        mb_fal = has_mb and (mb_h4 < 0.50) and ((np.isfinite(mb_h3) and mb_h3 > 0.50) or (mb_heidi < 0.01))
        mb_decisive_sep = has_mb and (mb_h4 < 0.10) and ((np.isfinite(mb_h3) and mb_h3 > 0.50) or (mb_heidi < 0.01)) and (not has_gt or gt_h4 < 0.20)
        gt_sup = has_gt and (gt_h4 >= 0.80) and (gt_heidi > 0.05) and (not np.isfinite(gt_q) or gt_q < 0.05)
        mb_sup = has_mb and (mb_h4 >= 0.80) and (mb_heidi > 0.05) and (not np.isfinite(mb_q) or mb_q < 0.05)
        any_sup = np.isfinite(max_any_h4) and max_any_h4 >= 0.80

        if has_mb and gt_fal and mb_fal:
            hyp, fal_trig = "FALSIFIED_DUAL_COHORT_LD_HITCHHIKING", True
        elif mb_decisive_sep:
            hyp, fal_trig = "FALSIFIED_METABRAIN_LD_SEPARATION", True
        elif (not has_mb) and gt_fal:
            hyp, fal_trig = f"{prefix}FALSIFIED_LD_HITCHHIKING{suffix}", None
        elif (has_mb and (gt_sup or mb_sup)) or (not has_mb and gt_sup) or any_sup:
            hyp, fal_trig = f"{prefix}SUPPORTED_CAUSAL_MEDIATION{suffix}", (False if has_mb else None)
        else:
            hyp, fal_trig = f"{prefix}INCONCLUSIVE_INTERMEDIATE_EVIDENCE{suffix}", (False if has_mb else None)

    return {
        "GWAS": gwas_id, "Gene": gene, "GWAS_Min_P": gwas_min_p,
        "Data_Availability": "COMPLETE_METABRAIN_AND_GTEX_BA9" if has_mb else "PROVISIONAL_GTEX_BA9_ONLY_METABRAIN_BOT_MISS",
        "Analysis_Validity": "VALID_ALLELE_ALIGNED_SUSIE_COLOC_SMR" if has_mb else "VALID_GTEX_BA9_ALLELE_ALIGNED",
        "Hypothesis_Result": hyp, "Falsification_Triggered": fal_trig,
        "Claim_Status": "COMPUTATIONAL_ASSOCIATION_ONLY_BAR0" if has_mb else "PROVISIONAL_COMPUTATIONAL_ONLY_BAR0",
        "MetaBrain_PP_H3": mb_h3, "MetaBrain_PP_H4": mb_h4, "GTEx_BA9_PP_H4": gt_h4, "GTEx_Cortex_PP_H4": cx_h4,
        "Max_Any_QTL_PP_H4": max_any_h4, "Best_QTL_Source": best_qtl,
        "MetaBrain_P_HEIDI": mb_heidi, "GTEx_BA9_P_HEIDI": gt_heidi,
    }


def evaluate_cross_gwas_replication_gate(
    lw_deep_df: pd.DataFrame,
    gate_df: pd.DataFrame,
) -> pd.DataFrame:
    """
    v6.0 Expansion #4 (CGR v2 / Stratum): Cross-GWAS Replication & Vascular-vs-Brain
    Stratum Contrast Gate across primary brain anchors (NMNAT2, NAMPT) and any
    7q22.3 alternative causal mediator (e.g., CCDC71L in Artery_Aorta).
    """
    rows: List[Dict[str, Any]] = []
    # Brain anchors from primary gate_df
    if not gate_df.empty:
        for gene in ("NMNAT2", "NAMPT"):
            sub = gate_df[gate_df["Gene"] == gene]
            n_eval = int(sub["Data_Availability"].str.startswith("COMPLETE").sum())
            n_fal = int((sub["Falsification_Triggered"] == True).sum())
            n_sup = int(sub["Hypothesis_Result"].str.contains("SUPPORTED").sum())
            max_h4 = float(sub["Max_Any_QTL_PP_H4"].max()) if np.any(np.isfinite(sub["Max_Any_QTL_PP_H4"])) else np.nan
            verdict = "BLOCK_BRAIN_NAD_ANCHOR_BAR0" if (n_sup == 0 and n_eval > 0) else "UNRESOLVED_BAR0"
            rows.append({
                "Gene": gene, "Primary_Stratum": "Brain_eQTL", "N_GWAS_Evaluated": n_eval,
                "N_GWAS_Coloc_GE_080": n_sup, "N_GWAS_Falsified": n_fal,
                "Max_PP_H4": max_h4, "Directional_Concordance": "NULL_OR_LD_SEPARATED",
                "Replication_Status": "FALSIFIED_IN_BRAIN" if n_fal >= 1 else "NO_BRAIN_COLOC",
                "Gatekeeper_Decision": verdict,
            })

    # 7q22.3 vascular/alternative mediators from lw_deep_df
    if not lw_deep_df.empty:
        for (gene, qtl_src), grp in lw_deep_df.groupby(["Gene_7q22", "QTL_Source"]):
            n_eval = int(len(grp))
            n_h4_80 = int((grp["PP.H4"] >= 0.80).sum())
            n_heidi_ok = int(((grp["P_HEIDI"] > 0.05) | grp["P_HEIDI"].isna()).sum())
            max_h4 = float(grp["PP.H4"].max())
            # Check directional concordance of b_SMR (or sign of GWAS_Z * QTL_Z)
            signs = []
            for r in grp.itertuples(index=False):
                if np.isfinite(r.b_SMR) and abs(r.b_SMR) > 1e-12:
                    signs.append(1 if r.b_SMR > 0 else -1)
                elif np.isfinite(r.rs12705390_GWAS_Z) and np.isfinite(r.rs12705390_QTL_Z):
                    signs.append(1 if (r.rs12705390_GWAS_Z * r.rs12705390_QTL_Z) > 0 else -1)
            if len(signs) >= 2 and all(s == signs[0] for s in signs):
                dir_str = "CONCORDANT_NEGATIVE_LIFESPAN_AXIS" if signs[0] < 0 else "CONCORDANT_POSITIVE_LIFESPAN_AXIS"
            elif len(signs) == 1:
                dir_str = "SINGLE_GWAS_NEGATIVE" if signs[0] < 0 else "SINGLE_GWAS_POSITIVE"
            else:
                dir_str = "DISCORDANT_OR_NA"

            if n_h4_80 >= 2 and "CONCORDANT" in dir_str:
                rep_st = "REPLICATED_MULTI_GWAS_COLOC"
                dec = "SUPPORTED_ALTERNATIVE_VASCULAR_ANCHOR_BAR0" if "Artery" in str(qtl_src) else "SUPPORTED_ALTERNATIVE_ANCHOR_BAR0"
            elif n_h4_80 == 1:
                rep_st = "SINGLE_GWAS_COLOC_ONLY"
                dec = "PROVISIONAL_ALTERNATIVE_ANCHOR_BAR0"
            else:
                rep_st = "NO_COLOC_REPLICATION"
                dec = "DO_NOT_ADVANCE_BAR0"

            rows.append({
                "Gene": f"{gene} ({qtl_src})", "Primary_Stratum": str(grp["Stratum"].iloc[0]),
                "N_GWAS_Evaluated": n_eval, "N_GWAS_Coloc_GE_080": n_h4_80,
                "N_GWAS_Falsified": n_eval - n_heidi_ok, "Max_PP_H4": max_h4,
                "Directional_Concordance": dir_str, "Replication_Status": rep_st,
                "Gatekeeper_Decision": dec,
            })
    return pd.DataFrame(rows)


# ==============================================================================
# 5. MAIN LIVE MULTI-GWAS PIPELINE ORCHESTRATOR (run_083DvA v6.0)
# ==============================================================================
def run_083DvA(
    out_dir_override: Optional[Path] = None,
    allow_network: bool = True,
    isolated_test: bool = False,
) -> Dict[str, Any]:
    t_start = time.time()
    stage_timings: Dict[str, float] = {}

    caches = get_shared_cache_paths()
    for dkey in ("qtl_cache", "ld_cache", "decode_pqtl_dir", "ukb_ppp_dir"):
        caches[dkey].mkdir(parents=True, exist_ok=True)
    out_dir, run_id = make_fresh_run_dir(caches["study_base"], STUDY_ID, out_dir_override)
    emitted: List[Path] = []
    _log(f"[{STUDY_ID} {STUDY_VERSION}] Run={run_id} | BAR_INCREMENT={BAR_INCREMENT} | live={not isolated_test}")

    # Stage 1: Discover & auto-stage open GWAS datasets
    ts = time.time()
    gwas_paths: Dict[str, Optional[Path]] = {}
    gwas_discovery: Dict[str, str] = {}
    for g in GWAS_SOURCES:
        if isolated_test:
            gwas_paths[g["id"]] = None
            gwas_discovery[g["id"]] = "ISOLATED_TEST_BOT_MISS"
            continue
        fp = find_cached_file([caches["z_gwas"], caches["ageing_086"], caches["study_base"]], g["patterns"])
        if fp is not None:
            gwas_paths[g["id"]] = fp
            gwas_discovery[g["id"]] = str(fp)
        else:
            dl_fp, dl_st = stage_open_gwas_if_missing(g, caches["z_gwas"], caches["tmp_stage"], allow_network=allow_network)
            gwas_paths[g["id"]] = dl_fp
            gwas_discovery[g["id"]] = f"{dl_fp} ({dl_st})" if dl_fp else dl_st
    stage_timings["01_gwas_discovery_sec"] = round(time.time() - ts, 2)

    # Stage 2: PLINK EUR LD panel check (needed BEFORE GWAS extraction for Deelen2019 BIM mapping)
    plink_eur = caches["plink_eur_prefix"] if caches["plink_eur_prefix"].with_suffix(".bed").exists() else caches["plink_eur_alt"]
    has_plink = (not isolated_test) and plink_eur.with_suffix(".bed").exists() and plink_eur.with_suffix(".bim").exists() and plink_eur.with_suffix(".fam").exists()
    plink_status = "VALID_PLINK1_SNP_MAJOR" if has_plink else "NOT_MOUNTED_BOT_MISS"

    # Stage 3: Auto-stage open QTL datasets & expanded rs12705390-centered 7q22.3 neighborhood
    ts = time.time()
    auto_qtl_status: Dict[str, Any] = {}
    decode_gene_status: Dict[str, str] = {}
    eqtlgen_is_fdr005_only = False
    genes_7q22, genes_7q22_src = discover_7q22_genes(allow_network=(allow_network and not isolated_test))
    mb_7q22_fp: Optional[Path] = None

    if not isolated_test:
        eq_fp, eq_st = stage_eqtlgen_5genes(
            caches["qtl_cache"], caches["tmp_stage"],
            sibling_dirs=[caches["ageing_086"], caches["sibling_074"], caches["sibling_102"], caches["z_gwas"]],
            allow_network=allow_network,
        )
        auto_qtl_status["eQTLGen_Blood"] = eq_st
        eqtlgen_is_fdr005_only = ("FDR005" in eq_st)
        _br_fp, auto_qtl_status["Bryois_2022_v4"] = stage_bryois2022_5genes(
            caches["qtl_cache"], caches["tmp_stage"], shared_snp_pos=caches["bryois_snp_pos_shared"], allow_network=allow_network,
        )
        _mb_fp, auto_qtl_status["MetaBrain_EUR"] = stage_metabrain_5genes(caches["qtl_cache"], caches["tmp_stage"], allow_network=allow_network)
        mb_7q22_fp, auto_qtl_status["MetaBrain_7q22_LocusWide_v6"] = stage_metabrain_7q22_genes(
            caches["qtl_cache"], caches["tmp_stage"], genes_7q22, allow_network=allow_network,
        )
        _dc_fp, decode_gene_status = stage_decode_pqtl_5genes(
            caches["qtl_cache"], caches["decode_pqtl_dir"], caches["tmp_stage"], allow_network=allow_network,
        )
        auto_qtl_status["deCODE_SomaScan_Plasma"] = decode_gene_status
    else:
        auto_qtl_status = {
            "eQTLGen_Blood": "ISOLATED_TEST", "Bryois_2022_v4": "ISOLATED_TEST",
            "MetaBrain_EUR": "ISOLATED_TEST", "MetaBrain_7q22_LocusWide_v6": "ISOLATED_TEST",
            "deCODE_SomaScan_Plasma": "ISOLATED_TEST",
        }
    stage_timings["02_qtl_staging_sec"] = round(time.time() - ts, 2)

    # Stage 4: Single-pass GWAS cis-window extraction + Deelen2019 BIM mapper + header diagnostics
    ts = time.time()
    gwas_windows_by_id: Dict[str, Dict[str, pd.DataFrame]] = {}
    gwas_header_diagnostics: Dict[str, Any] = {}
    for g in GWAS_SOURCES:
        gid = g["id"]
        if gwas_paths[gid] is not None:
            wmap, hdiag = extract_gwas_cis_windows_single_pass(
                gwas_paths[gid], gid, g["build"], caches["qtl_cache"],
                effect_polarity=float(g.get("effect_polarity", 1.0)),
                plink_prefix=(plink_eur if has_plink else None),
            )
            gwas_windows_by_id[gid] = wmap
            gwas_header_diagnostics[gid] = hdiag
        else:
            gwas_windows_by_id[gid] = {gene: pd.DataFrame() for gene in NAD_SALVAGE_LOCI}
            gwas_header_diagnostics[gid] = {"status": "NOT_MOUNTED_BOT_MISS", "effect_polarity": g.get("effect_polarity", 1.0)}
    stage_timings["03_gwas_extraction_sec"] = round(time.time() - ts, 2)

    # Stage 5: Pre-load QTL tracks across 5 NAD+ genes
    ts = time.time()
    qtl_cache_mem: Dict[Tuple[str, str], pd.DataFrame] = {}
    qtl_provenance: Dict[str, str] = {}
    for gene, meta in NAD_SALVAGE_LOCI.items():
        for qtl in QTL_SOURCES:
            qid = qtl["id"]
            if isolated_test:
                qtl_cache_mem[(gene, qid)] = pd.DataFrame()
                qtl_provenance[f"{gene}:{qid}"] = "ISOLATED_TEST_BOT_MISS"
                continue
            search_dirs = [caches["qtl_cache"], caches["study_base"], caches["decode_pqtl_dir"], caches["ukb_ppp_dir"]]
            local_fps = [p for p in find_all_matching_files(search_dirs, qtl["local_patterns"], max_depth=2) if not p.name.startswith("eqtlcat_")]
            if local_fps:
                qid_filt = qid if (qid.startswith("Bryois_") or qid.startswith("MetaBrain_") or qid in ("deCODE_SomaScan_Plasma", "UKB_PPP_Plasma")) else None
                qdf, qst = load_local_qtl_files(local_fps, gene, meta["ensembl"], qtl_id_filter=qid_filt)
                if qid == "eQTLGen_Blood" and eqtlgen_is_fdr005_only:
                    qst = f"EQTLGEN_FDR005_MR_AND_SNP_LOOKUP_ONLY({qst})"
            elif qtl["qts"] and qtl["qtd"]:
                qdf, qst = fetch_eqtl_catalogue_region(
                    qtl["qts"], qtl["qtd"], gene, meta["ensembl"], meta["chr"],
                    max(1, meta["tss_grch38"] - CIS_WINDOW_BP), meta["tss_grch38"] + CIS_WINDOW_BP,
                    caches["qtl_cache"], file_suffix=qtl.get("file_suffix", ".all.tsv.gz"),
                    is_sqtl=(qtl["type"] == "sQTL"), allow_network=allow_network,
                )
            elif qid == "deCODE_SomaScan_Plasma" and gene in decode_gene_status:
                qdf, qst = pd.DataFrame(), decode_gene_status[gene]
            else:
                qdf, qst = pd.DataFrame(), "NOT_MOUNTED_BOT_MISS"
            qtl_cache_mem[(gene, qid)] = qdf
            qtl_provenance[f"{gene}:{qid}"] = qst
    stage_timings["04_qtl_preload_sec"] = round(time.time() - ts, 2)

    # Stage 6: Live S-PrediXcan TWAS reconciliation + ceiling forensics
    ts = time.time()
    twas_recon_df = run_spredixcan_reconciliation(gwas_windows_by_id, caches, isolated_test=isolated_test)
    stage_timings["05_spredixcan_recon_sec"] = round(time.time() - ts, 2)

    # Stage 7: Full Multi-GWAS statistical battery + Plan-II drop-rate audit
    ts = time.time()
    locus_rows, coloc_rows, prior_sens_rows, smr_rows, loio_rows, mr_rows, stratum_rows, nampt_deep_rows, gate_rows, harm_audit_rows = [], [], [], [], [], [], [], [], [], []
    active_gwas_list = [g for g in GWAS_SOURCES if gwas_paths[g["id"]] is not None] or [GWAS_SOURCES[0]]

    for g_meta in active_gwas_list:
        gwas_id = g_meta["id"]
        gwas_windows = gwas_windows_by_id[gwas_id]
        for gene, meta in NAD_SALVAGE_LOCI.items():
            gdf = gwas_windows.get(gene, pd.DataFrame())
            n_gwas_snps = len(gdf)
            gwas_top_p = float(gdf["pval"].min()) if not gdf.empty else np.nan
            gwas_top_rs = str(gdf.loc[gdf["pval"].idxmin(), "rsid"]) if not gdf.empty else "BOT_MISS"

            susie_cs_count, susie_top_pip, susie_top_rs, susie_backend, susie_lam = np.nan, np.nan, "BOT_MISS", "NOT_EVALUABLE", np.nan
            locus_status = "READY" if (not gdf.empty and has_plink) else "NOT_EVALUABLE_MOUNT_MISSING"

            if not gdf.empty and has_plink:
                sub_g = gdf.copy()
                sub_g["abs_z"] = np.abs(sub_g["beta"] / sub_g["se"])
                if len(sub_g) > MAX_LD_SNPS:
                    sub_g = sub_g.sort_values("abs_z", ascending=False).head(MAX_LD_SNPS).sort_values("pos").reset_index(drop=True)
                ld_res = extract_plink1_ld_matrix(
                    plink_eur, sub_g["rsid"].tolist(), sub_g["ea"].tolist(), sub_g["nea"].tolist(), sub_g["eaf"].tolist(),
                    ld_cache_dir=caches["ld_cache"], cache_tag=f"{gwas_id}_{gene}_gwas",
                )
                if ld_res["status"] == "OK" and len(ld_res["kept_indices"]) >= MIN_OVERLAP_SNPS:
                    sub_k = sub_g.iloc[ld_res["kept_indices"]].reset_index(drop=True)
                    z_vec = (sub_k["beta"] / sub_k["se"]).to_numpy(dtype=np.float64)
                    n_med = int(np.nanmedian(sub_k["n"])) if np.any(np.isfinite(sub_k["n"])) else int(g_meta["n_default"])
                    s_res = run_susie_rss_audited(z_vec, ld_res["R"], n=n_med, L=5)
                    susie_cs_count, susie_backend, susie_lam = s_res["n_cs"], s_res["backend"], s_res["lambda_used"]
                    if s_res["status"] == "OK" and np.any(np.isfinite(s_res["pips"])):
                        best_i = int(np.nanargmax(s_res["pips"]))
                        susie_top_pip, susie_top_rs = float(s_res["pips"][best_i]), str(sub_k.loc[best_i, "rsid"])
                    locus_status = f"OK_SUSIE_N{len(sub_k)}"
                else:
                    locus_status = f"LD_UNAVAILABLE({ld_res['status']})"

            locus_rows.append({
                "GWAS": gwas_id, "Build": g_meta["build"], "Effect_Polarity": g_meta.get("effect_polarity", 1.0),
                "Gene": gene, "Ensembl_ID": meta["ensembl"], "Chr": meta["chr"],
                "Paper_TWAS_Z": meta["twas_z_paper"], "GWAS_Cis_SNPs": n_gwas_snps,
                "GWAS_Lead_rsID": gwas_top_rs, "GWAS_Min_P": gwas_top_p, "PLINK_EUR_LD": plink_status,
                "SuSiE_CS_Count": susie_cs_count, "SuSiE_Top_PIP": susie_top_pip, "SuSiE_Top_rsID": susie_top_rs,
                "SuSiE_Lambda": susie_lam, "SuSiE_Backend": susie_backend, "Data_Status": locus_status,
            })

            locus_lbf_map: Dict[str, pd.Series] = {}
            if not gdf.empty:
                locus_lbf_map[gwas_id] = pd.Series(compute_wakefield_lbf(gdf["beta"].to_numpy(), gdf["se"].to_numpy(), W=DEFAULT_QUANT_W), index=gdf["rsid"].values)

            for qtl in QTL_SOURCES:
                qid = qtl["id"]
                qdf = qtl_cache_mem[(gene, qid)]
                qstatus = qtl_provenance[f"{gene}:{qid}"]
                harm, h_audit = harmonize_gwas_qtl(gdf, qdf) if (not gdf.empty and not qdf.empty) else (pd.DataFrame(), {"n_raw_overlap": 0, "n_kept": 0})
                if h_audit.get("n_raw_overlap", 0) > 0:
                    harm_audit_rows.append({
                        "GWAS": gwas_id, "Gene": gene, "QTL_Source": qid,
                        "Raw_Overlap": h_audit["n_raw_overlap"], "Kept_Aligned": h_audit["n_kept"],
                        "Exact": h_audit.get("EXACT_MATCH", 0), "Allele_Flip": h_audit.get("ALLELE_FLIP", 0),
                        "Strand_Flip": h_audit.get("STRAND_MATCH", 0) + h_audit.get("STRAND_FLIP", 0),
                        "Palindromes_Dropped": h_audit.get("AMBIGUOUS_PALINDROME", 0) + h_audit.get("PALINDROME_EAF_DISCORDANT", 0),
                        "Mismatch_Dropped": h_audit.get("ALLELE_MISMATCH", 0),
                    })
                block_coloc_fdr = ("FDR005" in qstatus)

                if not harm.empty and len(harm) >= MIN_OVERLAP_SNPS and not block_coloc_fdr:
                    c_def = wakefield_coloc_abf(
                        harm["b_qtl"].to_numpy(), harm["se_qtl"].to_numpy(),
                        harm["b_gwas"].to_numpy(), harm["se_gwas"].to_numpy(),
                        p12=1e-5, W1=DEFAULT_QUANT_W, W2=DEFAULT_QUANT_W, min_snps=MIN_OVERLAP_SNPS,
                    )
                    for p12_val in P12_SENSITIVITY_GRID:
                        for w_val in W_SENSITIVITY_GRID:
                            c_s = wakefield_coloc_abf(
                                harm["b_qtl"].to_numpy(), harm["se_qtl"].to_numpy(),
                                harm["b_gwas"].to_numpy(), harm["se_gwas"].to_numpy(),
                                p12=p12_val, W1=w_val, W2=w_val, min_snps=MIN_OVERLAP_SNPS,
                            )
                            prior_sens_rows.append({"GWAS": gwas_id, "Gene": gene, "QTL_Source": qid, "p12": p12_val, "W": w_val, "n_SNPs": c_s["n_snps"], "PP.H3": c_s["PP.H3"], "PP.H4": c_s["PP.H4"], "Status": c_s["status"]})

                    locus_lbf_map[qid] = pd.Series(compute_wakefield_lbf(harm["b_qtl"].to_numpy(), harm["se_qtl"].to_numpy(), W=DEFAULT_QUANT_W), index=harm["rsid"].values)

                    sub_h = harm.copy()
                    sub_h["abs_zq"] = np.abs(sub_h["b_qtl"] / sub_h["se_qtl"])
                    if len(sub_h) > MAX_LD_SNPS:
                        sub_h = sub_h.sort_values("abs_zq", ascending=False).head(MAX_LD_SNPS).sort_values("pos").reset_index(drop=True)
                    ld_h = extract_plink1_ld_matrix(
                        plink_eur, sub_h["rsid"].tolist(), sub_h["ea"].tolist(), sub_h["nea"].tolist(), sub_h["eaf"].tolist(),
                        ld_cache_dir=caches["ld_cache"], cache_tag=f"{gwas_id}_{gene}_{qid}",
                    ) if has_plink else {"status": "NO_PLINK", "R": None, "kept_indices": []}

                    p_heidi_val = np.nan
                    if ld_h["status"] == "OK" and len(ld_h["kept_indices"]) >= 5:
                        hk = sub_h.iloc[ld_h["kept_indices"]].reset_index(drop=True)
                        R_hk = ld_h["R"]
                        smr_res = smr_heidi_test(hk["b_qtl"].to_numpy(), hk["se_qtl"].to_numpy(), hk["b_gwas"].to_numpy(), hk["se_gwas"].to_numpy(), R_hk)
                        p_heidi_val = smr_res["P_HEIDI"]
                        top_rs_smr = str(hk.loc[smr_res["top_idx"], "rsid"])
                        loio_ps = [
                            float(r_lo["P_HEIDI"])
                            for ex_i in smr_res.get("cand_indices", [])[:10]
                            for r_lo in [smr_heidi_test(hk["b_qtl"].to_numpy(), hk["se_qtl"].to_numpy(), hk["b_gwas"].to_numpy(), hk["se_gwas"].to_numpy(), R_hk, exclude_cand_idx=ex_i)]
                            if np.isfinite(r_lo.get("P_HEIDI", np.nan))
                        ]
                        if loio_ps:
                            loio_rows.append({
                                "GWAS": gwas_id, "Gene": gene, "QTL_Source": qid,
                                "Full_P_HEIDI": smr_res["P_HEIDI"], "LOIO_Min_P_HEIDI": float(np.min(loio_ps)),
                                "LOIO_Max_P_HEIDI": float(np.max(loio_ps)), "LOIO_N_Iter": len(loio_ps),
                                "Stable_Above_005": bool(np.min(loio_ps) > 0.05),
                            })
                        smr_rows.append({
                            "GWAS": gwas_id, "Gene": gene, "QTL_Source": qid, "Stratum": qtl["stratum"],
                            "Top_eQTL_rsID": top_rs_smr, "b_SMR": smr_res["b_SMR"], "P_SMR": smr_res["P_SMR"],
                            "P_HEIDI": smr_res["P_HEIDI"], "n_HEIDI_SNPs": smr_res["n_heidi_snps"], "Status": smr_res["status"],
                        })
                        n_q_eff = int(qtl["n_approx"])
                        n_g_eff = int(np.nanmedian(hk["n_gwas"])) if np.any(np.isfinite(hk["n_gwas"])) else int(g_meta["n_default"])
                        for tier_lbl, p_cut, min_f in (("Primary_StrongIV_p5e5_F10", 5e-5, 10.0), ("Exploratory_p1e3", 1e-3, 0.0)):
                            ivs = ld_clump_indices(hk["p_qtl"].to_numpy(), R_hk, p_thresh=p_cut, r2_thresh=0.10)
                            if not ivs:
                                continue
                            mr_fwd = two_sample_cis_mr(
                                hk["b_qtl"].to_numpy()[ivs], hk["se_qtl"].to_numpy()[ivs],
                                hk["b_gwas"].to_numpy()[ivs], hk["se_gwas"].to_numpy()[ivs],
                                R_iv=R_hk[np.ix_(ivs, ivs)], n_exp=n_q_eff, n_out=n_g_eff, min_f_stat=min_f,
                            )
                            if mr_fwd["status"] == "OK":
                                mr_rows.append({
                                    "GWAS": gwas_id, "Gene": gene, "Tier": tier_lbl, "Direction": "Forward_QTL_to_GWAS",
                                    "Exposure": f"{qid}_{gene}", "Outcome": gwas_id,
                                    "n_IVs": mr_fwd["n_ivs"], "Mean_F": mr_fwd["mean_f"], "Min_F": mr_fwd["min_f"],
                                    "IVW_Beta": mr_fwd["ivw_beta"], "IVW_P": mr_fwd["ivw_p"],
                                    "GLS_IVW_Beta": mr_fwd["gls_ivw_beta"], "GLS_IVW_P": mr_fwd["gls_ivw_p"],
                                    "WM_Beta": mr_fwd["wm_beta"], "Egger_Intercept_P": mr_fwd["egger_intercept_p"],
                                    "Steiger_Direction": "TRUE_FWD" if mr_fwd["steiger_correct_direction"] else "FALSE_REV",
                                })
                        mr_rows.append({
                            "GWAS": gwas_id, "Gene": gene, "Tier": "Reverse_Guard", "Direction": "Reverse_GWAS_to_QTL",
                            "Exposure": gwas_id, "Outcome": f"{qid}_{gene}", "n_IVs": 0, "Mean_F": np.nan, "Min_F": np.nan,
                            "IVW_Beta": np.nan, "IVW_P": np.nan, "GLS_IVW_Beta": np.nan, "GLS_IVW_P": np.nan,
                            "WM_Beta": np.nan, "Egger_Intercept_P": np.nan, "Steiger_Direction": "NOT_EVALUABLE_CIS_ONLY_QTL_TRACK",
                        })
                    else:
                        smr_rows.append({"GWAS": gwas_id, "Gene": gene, "QTL_Source": qid, "Stratum": qtl["stratum"], "Top_eQTL_rsID": "BOT_MISS", "b_SMR": np.nan, "P_SMR": np.nan, "P_HEIDI": np.nan, "n_HEIDI_SNPs": 0, "Status": f"LD_ABSENT({ld_h['status']})"})

                    coloc_rows.append({
                        "GWAS": gwas_id, "Gene": gene, "QTL_Source": qid, "Stratum": qtl["stratum"], "n_Overlap_SNPs": c_def["n_snps"],
                        "PP.H0": c_def["PP.H0"], "PP.H1": c_def["PP.H1"], "PP.H2": c_def["PP.H2"], "PP.H3": c_def["PP.H3"], "PP.H4": c_def["PP.H4"],
                        "HyPrColoc_GWAS_Anchored_PP": np.nan, "HyPrColoc_GWAS_Anchored_Subset": "",
                        "HyPrColoc_Any_PP": np.nan, "HyPrColoc_Any_Subset": "", "Backend": c_def["backend"], "Status": c_def["status"],
                    })

                    if gene == "NAMPT":
                        rs_hit = harm[harm["rsid"] == "rs12705390"]
                        nampt_deep_rows.append({
                            "GWAS": gwas_id, "QTL_Source": qid, "Stratum": qtl["stratum"],
                            "rs12705390_GWAS_Z": float(rs_hit["b_gwas"].iloc[0] / rs_hit["se_gwas"].iloc[0]) if not rs_hit.empty else np.nan,
                            "rs12705390_QTL_Z": float(rs_hit["b_qtl"].iloc[0] / rs_hit["se_qtl"].iloc[0]) if not rs_hit.empty else np.nan,
                            "rs12705390_QTL_P": float(rs_hit["p_qtl"].iloc[0]) if not rs_hit.empty else np.nan,
                            "PP.H2": c_def["PP.H2"], "PP.H3": c_def["PP.H3"], "PP.H4": c_def["PP.H4"], "P_HEIDI": p_heidi_val, "Status": "OK",
                        })
                else:
                    reason = "COLOC_BLOCKED_FDR005_TRUNCATED_TRACK" if block_coloc_fdr else (qstatus if qdf.empty else f"COLOCALIZATION_UNIDENTIFIABLE_DUE_TO_COVERAGE(n={len(harm)})")
                    coloc_rows.append({
                        "GWAS": gwas_id, "Gene": gene, "QTL_Source": qid, "Stratum": qtl["stratum"], "n_Overlap_SNPs": len(harm),
                        "PP.H0": np.nan, "PP.H1": np.nan, "PP.H2": np.nan, "PP.H3": np.nan, "PP.H4": np.nan,
                        "HyPrColoc_GWAS_Anchored_PP": np.nan, "HyPrColoc_GWAS_Anchored_Subset": "",
                        "HyPrColoc_Any_PP": np.nan, "HyPrColoc_Any_Subset": "", "Backend": "BOT_MISS", "Status": reason,
                    })
                    smr_rows.append({"GWAS": gwas_id, "Gene": gene, "QTL_Source": qid, "Stratum": qtl["stratum"], "Top_eQTL_rsID": "BOT_MISS", "b_SMR": np.nan, "P_SMR": np.nan, "P_HEIDI": np.nan, "n_HEIDI_SNPs": 0, "Status": reason})
                    if gene == "NAMPT" and not harm.empty and block_coloc_fdr:
                        rs_hit = harm[harm["rsid"] == "rs12705390"]
                        if not rs_hit.empty:
                            nampt_deep_rows.append({
                                "GWAS": gwas_id, "QTL_Source": qid, "Stratum": qtl["stratum"],
                                "rs12705390_GWAS_Z": float(rs_hit["b_gwas"].iloc[0] / rs_hit["se_gwas"].iloc[0]),
                                "rs12705390_QTL_Z": float(rs_hit["b_qtl"].iloc[0] / rs_hit["se_qtl"].iloc[0]),
                                "rs12705390_QTL_P": float(rs_hit["p_qtl"].iloc[0]),
                                "PP.H2": np.nan, "PP.H3": np.nan, "PP.H4": np.nan, "P_HEIDI": np.nan, "Status": "FDR005_SNP_LOOKUP_ONLY",
                            })

            if len(locus_lbf_map) >= 2 and gwas_id in locus_lbf_map:
                common_rs = set.intersection(*(set(s.index) for s in locus_lbf_map.values()))
                if len(common_rs) >= MIN_OVERLAP_SNPS:
                    common_list = sorted(common_rs)
                    hp_res = hyprcoloc_subset_aware({k: s.loc[common_list].to_numpy(dtype=np.float64) for k, s in locus_lbf_map.items()}, anchor_trait=gwas_id)
                    for r in coloc_rows:
                        if r["GWAS"] == gwas_id and r["Gene"] == gene and r["Status"] == "OK":
                            r["HyPrColoc_GWAS_Anchored_PP"] = hp_res["pp_anchored"]
                            r["HyPrColoc_GWAS_Anchored_Subset"] = "+".join(hp_res["best_anchored_subset"])
                            r["HyPrColoc_Any_PP"] = hp_res["pp_any"]
                            r["HyPrColoc_Any_Subset"] = "+".join(hp_res["best_any_subset"])
    stage_timings["06_primary_5gene_battery_sec"] = round(time.time() - ts, 2)

    # Stage 8 (Expansion #2): rs12705390-Centered 7q22.3 Scan + Full Causal Validation of Top Hits & CCDC71L
    ts = time.time()
    lw_rows: List[Dict[str, Any]] = []
    lw_deep_rows: List[Dict[str, Any]] = []
    ccdc71l_aorta_lbfs: Dict[str, pd.Series] = {}

    if not isolated_test:
        lo7 = max(1, min(NAD_SALVAGE_LOCI["NAMPT"]["tss_grch38"], RS12705390_POS_GRCH38) - CIS_WINDOW_BP)
        hi7 = max(NAD_SALVAGE_LOCI["NAMPT"]["tss_grch38"], RS12705390_POS_GRCH38) + CIS_WINDOW_BP
        for g7_sym, g7_ens in sorted(genes_7q22.items()):
            t_qdfs: List[Tuple[str, str, int, pd.DataFrame]] = []
            if mb_7q22_fp is not None and mb_7q22_fp.exists():
                for mb_id, mb_n in (("MetaBrain_Cortex", 2683), ("MetaBrain_Cerebellum", 492)):
                    qdf_mb, _ = load_local_qtl_files([mb_7q22_fp], g7_sym, g7_ens, qtl_id_filter=mb_id)
                    if not qdf_mb.empty:
                        t_qdfs.append((mb_id, "Brain_Primary" if "Cortex" in mb_id else "Brain_Replicate", mb_n, qdf_mb))
            for gt_id, gt_strat, gt_qtd, gt_n in LOCUSWIDE_7Q22_GTEX_TRACKS:
                qdf_gt, _ = fetch_eqtl_catalogue_region(
                    "QTS000015", gt_qtd, g7_sym, g7_ens, "7", lo7, hi7,
                    caches["qtl_cache"], file_suffix=".all.tsv.gz", is_sqtl=False, allow_network=allow_network,
                )
                if not qdf_gt.empty:
                    t_qdfs.append((gt_id, gt_strat, gt_n, qdf_gt))

            for g_meta in active_gwas_list:
                gid = g_meta["id"]
                gdf_7 = gwas_windows_by_id[gid].get("NAMPT", pd.DataFrame())
                if gdf_7.empty:
                    continue
                for t_id, t_strat, t_n, qdf_7 in t_qdfs:
                    harm7, _ = harmonize_gwas_qtl(gdf_7, qdf_7)
                    if harm7.empty or len(harm7) < MIN_OVERLAP_SNPS:
                        continue
                    c7 = wakefield_coloc_abf(
                        harm7["b_qtl"].to_numpy(), harm7["se_qtl"].to_numpy(),
                        harm7["b_gwas"].to_numpy(), harm7["se_gwas"].to_numpy(),
                        p12=1e-5, W1=DEFAULT_QUANT_W, W2=DEFAULT_QUANT_W, min_snps=MIN_OVERLAP_SNPS,
                    )
                    rs_hit = harm7[harm7["rsid"] == "rs12705390"]
                    lw_rows.append({
                        "GWAS": gid, "Gene_7q22": g7_sym, "Ensembl_ID": g7_ens, "QTL_Source": t_id, "Stratum": t_strat,
                        "n_Overlap_SNPs": c7["n_snps"],
                        "rs12705390_QTL_Z": float(rs_hit["b_qtl"].iloc[0] / rs_hit["se_qtl"].iloc[0]) if not rs_hit.empty else np.nan,
                        "rs12705390_QTL_P": float(rs_hit["p_qtl"].iloc[0]) if not rs_hit.empty else np.nan,
                        "PP.H2": c7["PP.H2"], "PP.H3": c7["PP.H3"], "PP.H4": c7["PP.H4"], "Status": c7["status"],
                    })

                    # Collect LBFs for multi-GWAS HyPrColoc on CCDC71L Artery_Aorta
                    if g7_sym == "CCDC71L" and t_id == "GTEx_v8_Artery_Aorta":
                        ccdc71l_aorta_lbfs["CCDC71L_Artery_Aorta"] = pd.Series(
                            compute_wakefield_lbf(harm7["b_qtl"].to_numpy(), harm7["se_qtl"].to_numpy(), W=DEFAULT_QUANT_W),
                            index=harm7["rsid"].values,
                        )
                        ccdc71l_aorta_lbfs[gid] = pd.Series(
                            compute_wakefield_lbf(harm7["b_gwas"].to_numpy(), harm7["se_gwas"].to_numpy(), W=DEFAULT_QUANT_W),
                            index=harm7["rsid"].values,
                        )

                    # Full causal deep validation for PP.H4 >= 0.50 or CCDC71L arterial tracks
                    is_deep_target = (np.isfinite(c7["PP.H4"]) and c7["PP.H4"] >= 0.50) or (
                        g7_sym == "CCDC71L" and t_id in ("GTEx_v8_Artery_Aorta", "GTEx_v8_Artery_Coronary")
                    )
                    if is_deep_target:
                        sub7 = harm7.copy()
                        sub7["abs_zq"] = np.abs(sub7["b_qtl"] / sub7["se_qtl"])
                        if len(sub7) > MAX_LD_SNPS:
                            sub7 = sub7.sort_values("abs_zq", ascending=False).head(MAX_LD_SNPS).sort_values("pos").reset_index(drop=True)
                        ld7 = extract_plink1_ld_matrix(
                            plink_eur, sub7["rsid"].tolist(), sub7["ea"].tolist(), sub7["nea"].tolist(), sub7["eaf"].tolist(),
                            ld_cache_dir=caches["ld_cache"], cache_tag=f"lw7_{gid}_{g7_sym}_{t_id}",
                        ) if has_plink else {"status": "NO_PLINK", "R": None, "kept_indices": []}
                        deep_rec = run_7q22_candidate_deep_validation(
                            sub7, gid, g7_sym, t_id, t_strat, t_n, int(g_meta["n_default"]),
                            ld7.get("R") if ld7["status"] == "OK" else None,
                            ld7.get("kept_indices") if ld7["status"] == "OK" else None,
                        )
                        lw_deep_rows.append(deep_rec)

    lw_df = pd.DataFrame(lw_rows)
    if not lw_df.empty:
        lw_df = lw_df.sort_values(["PP.H4", "rs12705390_QTL_P"], ascending=[False, True]).reset_index(drop=True)
    lw_deep_df = pd.DataFrame(lw_deep_rows)
    if not lw_deep_df.empty:
        lw_deep_df = lw_deep_df.sort_values(["PP.H4", "P_SMR"], ascending=[False, True]).reset_index(drop=True)

    # Multi-GWAS HyPrColoc anchored on CCDC71L_Artery_Aorta
    ccdc71l_hypr: Dict[str, Any] = {"status": "NOT_EVALUABLE"}
    if len(ccdc71l_aorta_lbfs) >= 2 and "CCDC71L_Artery_Aorta" in ccdc71l_aorta_lbfs:
        common_c = set.intersection(*(set(s.index) for s in ccdc71l_aorta_lbfs.values()))
        if len(common_c) >= MIN_OVERLAP_SNPS:
            cl = sorted(common_c)
            ccdc71l_hypr = hyprcoloc_subset_aware(
                {k: s.loc[cl].to_numpy(dtype=np.float64) for k, s in ccdc71l_aorta_lbfs.items()},
                anchor_trait="CCDC71L_Artery_Aorta",
            )
            ccdc71l_hypr["n_common_snps"] = len(cl)
    stage_timings["07_7q22_locuswide_and_deep_sec"] = round(time.time() - ts, 2)

    locus_df = pd.DataFrame(locus_rows)
    coloc_df = pd.DataFrame(coloc_rows)
    prior_sens_df = pd.DataFrame(prior_sens_rows)
    smr_df = pd.DataFrame(smr_rows)
    if not smr_df.empty:
        smr_df["Q_SMR_BH"] = bh_fdr(smr_df["P_SMR"].to_numpy(dtype=np.float64))
    loio_df = pd.DataFrame(loio_rows)
    mr_df = pd.DataFrame(mr_rows)
    nampt_deep_df = pd.DataFrame(nampt_deep_rows)
    harm_audit_df = pd.DataFrame(harm_audit_rows)

    for g_meta in active_gwas_list:
        gwas_id = g_meta["id"]
        for gene in NAD_SALVAGE_LOCI:
            sub_c = coloc_df[(coloc_df["GWAS"] == gwas_id) & (coloc_df["Gene"] == gene) & (coloc_df["Status"] == "OK")]
            sub_s = smr_df[(smr_df["GWAS"] == gwas_id) & (smr_df["Gene"] == gene) & (smr_df["Status"].str.startswith("OK"))]
            brain_h4 = sub_c[sub_c["Stratum"].str.startswith("Brain")]["PP.H4"]
            periph_h4 = sub_c[~sub_c["Stratum"].str.startswith("Brain")]["PP.H4"]
            p_acat, acat_src = acat_combine_pvalues(sub_s["P_SMR"].dropna().tolist()) if not sub_s.empty else (np.nan, "EMPTY_BOT_MISS")
            stratum_rows.append({
                "GWAS": gwas_id, "Gene": gene, "n_Valid_QTL_Tissues": int(len(sub_c)),
                "Max_Brain_PP_H4": float(brain_h4.max()) if not brain_h4.empty else np.nan,
                "Max_Peripheral_PP_H4": float(periph_h4.max()) if not periph_h4.empty else np.nan,
                "Brain_Specific_Delta_H4": (float(brain_h4.max()) - float(periph_h4.max())) if (not brain_h4.empty and not periph_h4.empty) else np.nan,
                "ACAT_SMR_P": p_acat, "ACAT_Backend": acat_src,
            })
        for anchor_gene in ("NMNAT2", "NAMPT"):
            gate_rows.append(evaluate_083dva_falsification_gate(coloc_df, smr_df, locus_df, gwas_id, gene=anchor_gene))

    stratum_df = pd.DataFrame(stratum_rows)
    gate_df = pd.DataFrame(gate_rows)
    rep_gate_df = evaluate_cross_gwas_replication_gate(lw_deep_df, gate_df)

    # Emit 14 CSV tables
    emit_csv(locus_df, out_dir, f"{STUDY_ID}_v6_cis_windows_susie.csv", emitted)
    emit_csv(twas_recon_df, out_dir, f"{STUDY_ID}_v6_spredixcan_reconciliation.csv", emitted)
    emit_csv(harm_audit_df, out_dir, f"{STUDY_ID}_v6_harmonization_drop_audit.csv", emitted)
    emit_csv(coloc_df, out_dir, f"{STUDY_ID}_v6_coloc_hyprcoloc.csv", emitted)
    emit_csv(prior_sens_df, out_dir, f"{STUDY_ID}_v6_coloc_prior_sensitivity.csv", emitted)
    emit_csv(smr_df, out_dir, f"{STUDY_ID}_v6_smr_heidi.csv", emitted)
    emit_csv(loio_df, out_dir, f"{STUDY_ID}_v6_smr_loio_sensitivity.csv", emitted)
    emit_csv(mr_df, out_dir, f"{STUDY_ID}_v6_strong_iv_mr.csv", emitted)
    emit_csv(stratum_df, out_dir, f"{STUDY_ID}_v6_stratum_tissue_concordance.csv", emitted)
    emit_csv(nampt_deep_df, out_dir, f"{STUDY_ID}_v6_nampt_rs12705390_deepdive.csv", emitted)
    emit_csv(lw_df, out_dir, f"{STUDY_ID}_v6_7q22_3_locuswide_coloc.csv", emitted)
    emit_csv(lw_deep_df, out_dir, f"{STUDY_ID}_v6_7q22_3_deep_causal_validation.csv", emitted)
    emit_csv(gate_df, out_dir, f"{STUDY_ID}_v6_falsification_gate.csv", emitted)
    emit_csv(rep_gate_df, out_dir, f"{STUDY_ID}_v6_cross_gwas_replication_gate.csv", emitted)

    n_valid_coloc = int((coloc_df["Status"] == "OK").sum()) if not coloc_df.empty else 0
    n_valid_smr = int(smr_df["Status"].str.startswith("OK").sum()) if not smr_df.empty else 0
    n_fwd_mr = int((mr_df["Direction"] == "Forward_QTL_to_GWAS").sum()) if not mr_df.empty else 0
    n_lw_ok = int((lw_df["Status"] == "OK").sum()) if not lw_df.empty else 0
    n_lw_deep = int(len(lw_deep_df))
    stage_timings["total_wall_clock_sec"] = round(time.time() - t_start, 2)

    top_coloc_df = coloc_df[coloc_df["Status"] == "OK"].sort_values("PP.H4", ascending=False) if not coloc_df.empty else coloc_df
    top_smr_df = smr_df[smr_df["Status"].str.startswith("OK")].sort_values("P_SMR", ascending=True) if not smr_df.empty else smr_df
    top_mr_df = mr_df[mr_df["Direction"] == "Forward_QTL_to_GWAS"].sort_values("GLS_IVW_P", ascending=True) if not mr_df.empty else mr_df

    # 28-Section Ultra-Detailed MASTER Summary
    sections = [
        ("EXECUTIVE OVERVIEW & v6.0 UPGRADES",
         f"Multi-GWAS live causal validation across {len(active_gwas_list)} active longevity/ageing GWAS, {len(QTL_SOURCES)} primary QTL tracks, and {len(genes_7q22)} expanded 7q22.3 (±750 kb around rs12705390) genes ({genes_7q22_src}).\n"
         f"Live counts: {n_valid_coloc} valid 5-gene coloc.abf pairs | {n_valid_smr} valid SMR-HEIDI pairs | {n_fwd_mr} forward cis-MR models | {n_lw_ok} 7q22.3 locus-wide coloc pairs | {n_lw_deep} deep 7q22.3 causal validations.\n"
         "v6.0 Upgrades: (1) Deelen2019 GCST008599 `chr:pos` -> `rsID` GRCh37 PLINK .bim mapper (resolving v5.0's 0-row extraction); (2) rs12705390-centered 7q22.3 (±750 kb) scan unioned with PIK3CG/PRKAR2B/HBP1/CCDC71L (ENSG00000253276) + GTEx Artery_Coronary (QTD000136) + full deep causal battery (SMR-HEIDI, LOIO, p12xW sensitivity, Strong-IV/GLS-IVW cis-MR, SuSiE-RSS, Multi-GWAS HyPrColoc) on aortic CCDC71L & all PP.H4>=0.50 hits; (3) Native ENTER-SIS 2.1 6-repo contract probes & Plan-II harmonization drop-rate ledger; (4) CGR v2 / Stratum Cross-GWAS Replication & Vascular-vs-Brain Contrast Gate; (5) 28-section MASTER summary, 14 CSV tables & 24 unit tests (T1-T24)."),
        ("ENTER 6-REPO STACK & ENTER-SIS 2.1 CONTRACT PROVENANCE",
         _enter_json_dumps_strict({"sources": ENGINE_STATE["sources"], "versions": ENGINE_STATE["versions"], "sis2_contracts": ENGINE_STATE["sis2_contracts"], "has_pysam": ENGINE_STATE["has_pysam"], "pysam_version": ENGINE_STATE["pysam_version"], "has_curl": ENGINE_STATE["has_curl"], "has_r_susieR": ENGINE_STATE["has_r_susieR"]}, indent=2)),
        ("CGR v2 & STRATUM EPISTEMIC LOCKS",
         f"BAR_INCREMENT={BAR_INCREMENT} | bot_MISS!=0.0 | MIN_OVERLAP_SNPS={MIN_OVERLAP_SNPS} | DEFAULT_QUANT_W={DEFAULT_QUANT_W}.\n"
         "hm_*-exclusive GWAS parsing; GRCh37 BIM chr:pos->rsID mapping for Deelen2019; |EAF_e - EAF_g| <= 0.15 palindrome guard; Zenin2019 polarity=-1.0; FDR0.05 eQTLGen blocked from coloc.abf; reverse MR blocked on cis-only tracks; power-weighted MetaBrain vs. dual-cohort falsification gate; Cross-GWAS Replication & Vascular-vs-Brain Stratum Contrast Gate."),
        ("PUBLIC DATA, AUTO-STAGING & GWAS HEADER DIAGNOSTICS",
         _enter_json_dumps_strict({"gwas_discovery": gwas_discovery, "gwas_header_diagnostics": gwas_header_diagnostics, "auto_qtl_status": auto_qtl_status, "plink_eur_status": plink_status}, indent=2)),
        ("LIVE QTL FETCH & STAGING PROVENANCE LEDGER (5 NAD+ GENES x 21 TRACKS)",
         _enter_json_dumps_strict(qtl_provenance, indent=2)),
        ("ENTER-TWAS PLAN-II HARMONIZATION & PALINDROME DROP-RATE AUDIT",
         _df_to_text_table(harm_audit_df.sort_values("Raw_Overlap", ascending=False) if not harm_audit_df.empty else harm_audit_df, 80)),
        ("TARGET NAD+ SALVAGE CIS-WINDOWS & SUSIE-RSS FINE-MAPPING (4-GWAS)",
         _df_to_text_table(locus_df, 40)),
        ("LIVE S-PREDIXCAN TWAS RECONCILIATION & CIS-CEILING FORENSICS (MASHR varID)",
         _df_to_text_table(twas_recon_df, 80)),
        ("TOP PAIRWISE WAKEFIELD COLOC.ABF RANKED BY PP.H4 (WITH GWAS-ANCHORED HYPRCOLOC)",
         _df_to_text_table(top_coloc_df, 80)),
        ("FULL PAIRWISE COLOC.ABF LEDGER (ORDERED BY GWAS x GENE x QTL)",
         _df_to_text_table(coloc_df[coloc_df["Status"] == "OK"] if not coloc_df.empty else coloc_df, 120)),
        ("WAKEFIELD COLOC PRIOR & W SENSITIVITY SWEEP (p12 x W)",
         _df_to_text_table(prior_sens_df, 80)),
        ("TOP SMR-HEIDI HITS RANKED BY P_SMR (WITH BH-FDR)",
         _df_to_text_table(top_smr_df, 80)),
        ("FULL SMR-HEIDI HETEROGENEITY LEDGER (ORDERED BY GWAS x GENE x QTL)",
         _df_to_text_table(smr_df[smr_df["Status"].str.startswith("OK")] if not smr_df.empty else smr_df, 120)),
        ("LEAVE-ONE-INSTRUMENT-OUT (LOIO) SMR-HEIDI STABILITY AUDIT",
         _df_to_text_table(loio_df, 80)),
        ("TOP STRONG-IV & LD-ADJUSTED GLS-IVW FORWARD CIS-MR RANKED BY GLS_IVW_P",
         _df_to_text_table(top_mr_df, 80)),
        ("FULL FORWARD CIS-MR LEDGER (+ REVERSE GUARD SUMMARY)",
         _df_to_text_table(mr_df[mr_df["Direction"] == "Forward_QTL_to_GWAS"] if not mr_df.empty else mr_df, 120)),
        ("STRATUM MULTI-TISSUE & CELL-TYPE CONCORDANCE + ACAT SYNTHESIS",
         _df_to_text_table(stratum_df, 60)),
        ("DEDICATED NAMPT rs12705390 CROSS-TRACK DEEP-DIVE (CELL-TYPE, sQTL, BLOOD, PLASMA)",
         _df_to_text_table(nampt_deep_df, 100)),
        ("7q22.3 (±750 kb AROUND rs12705390) LOCUS-WIDE CAUSAL GENE SCAN (RANKED BY PP.H4)",
         f"Genes scanned ({genes_7q22_src}): {', '.join(sorted(genes_7q22.keys()))}\n\n" + _df_to_text_table(lw_df, 120)),
        ("7q22.3 DEEP CAUSAL VALIDATION BATTERY (CCDC71L ARTERIAL & PP.H4>=0.50 HITS: SMR-HEIDI, LOIO, MR, SUSIE)",
         _df_to_text_table(lw_deep_df, 60)),
        ("MULTI-GWAS HYPRCOLOC ANCHORED ON CCDC71L ARTERY_AORTA",
         _enter_json_dumps_strict(ccdc71l_hypr, indent=2)),
        ("POWER-WEIGHTED FALSIFICATION GATE LEDGER (NMNAT2 & NAMPT PER GWAS)",
         _df_to_text_table(gate_df, 20)),
        ("CGR v2 & STRATUM CROSS-GWAS REPLICATION & VASCULAR-VS-BRAIN STRATUM CONTRAST GATE",
         _df_to_text_table(rep_gate_df, 40)),
        ("MISSING / FORM-GATED DATASETS & ONE-TIME MANUAL STAGING GUIDE",
         "1. deCODE SomaScan v4 Plasma pQTL (Ferkingstad 2021): https://download.decode.is/form/folder/proteomics -> accept terms, download NAMPT (PBEF), ENPP1, PNP `.txt.gz` into `083_Longevity_ThreeArm/qtl_cache/decode_pqtl/`.\n"
         "2. UKB-PPP Olink Explore 3072 Plasma pQTL (Sun 2023): https://www.synapse.org/Synapse:syn51364943/ -> drop into `083_Longevity_ThreeArm/qtl_cache/ukb_ppp/`.\n"
         "3. eQTLGen Blood Phase I (if molgenis26 returns 503): https://www.eqtlgen.org/cis-eqtls.html -> drop full file into `083_Longevity_ThreeArm/qtl_cache/`."),
        ("CROSS-STUDY BRIDGE & TRANSLATIONAL HANDOFF TO 083DvB-083DvH",
         "083DvA v6.0 is Gatekeeper #1 (BAR_INCREMENT=0):\n"
         "  - Brain NAD+ salvage cis-eQTL anchors (NMNAT2, NAMPT, PNP, ENPP1, NADSYN1) are BLOCKED from advancing as brain causal anchors unless circulating plasma pQTLs (deCODE/UKB-PPP) later demonstrate peripheral mediation.\n"
         "  - Any 7q22.3 vascular locus passing SUPPORTED_ALTERNATIVE_VASCULAR_ANCHOR_BAR0 in [SECTION 22] (specifically aortic CCDC71L, ENSG00000253276) is flagged as an alternative vascular/arterial-stiffness causal mediator of rs12705390 for dedicated vascular-ageing follow-up."),
        ("UNIT TEST & REGRESSION VERIFICATION STATUS (T1-T24)",
         "24 deterministic unit tests (T1-T24) verify allele/EAF alignment, SuSiE-RSS N=500k calibration, Wakefield PP.H0-H4, GWAS-anchored HyPrColoc, SMR-HEIDI, strong-IV/GLS-IVW MR, PLINK1 LD + cache, anti-thinning guard, Colab manifest invariants, MASHR varID S-PrediXcan, double-gzip Bryois snp_pos, QTD000180 .cc.tsv.gz, Healthspan -log10P, Deelen2019 aliases + 0-row guard + chr:pos->rsID BIM mapper (T21), Zenin2019 polarity flip, deCODE >=100-link scrape guard, power-weighted MetaBrain gate, rs12705390 7q22.3 gene/Artery_Coronary registry (T22), 7q22.3 deep causal battery (T23), and Cross-GWAS Replication & Stratum Contrast Gate (T24)."),
        ("LIMITATIONS & NON-ESCALATION STATEMENT",
         "All outputs remain strictly computational evidence under BAR_INCREMENT=0. Where plasma pQTL tracks (deCODE/UKB-PPP) remain unstaged, brain-eQTL falsification does not rule out peripheral/circulating protein mediation."),
        ("PER-STAGE WALL-CLOCK TELEMETRY & EMITTED-ONLY SHA-256 MANIFEST SUMMARY",
         _enter_json_dumps_strict({"stage_timings": stage_timings, "emitted_csv_count": len(emitted), "output_dir": str(out_dir)}, indent=2)),
    ]
    summary_txt = format_master_summary(STUDY_ID, STUDY_TITLE, run_id, out_dir, not isolated_test, sections)
    sum_path = out_dir / f"{STUDY_ID}_v6_MASTER_summary.txt"
    sum_path.write_text(summary_txt, encoding="utf-8")
    emitted.append(sum_path)
    manifest = write_emitted_manifest(
        out_dir, run_id, emitted,
        {"falsification_gates": gate_rows, "replication_gate": rep_gate_df.to_dict(orient="records"), "ccdc71l_hyprcoloc": ccdc71l_hypr, "stage_timings": stage_timings, "n_valid_coloc": n_valid_coloc, "n_valid_smr": n_valid_smr, "n_lw_7q22_ok": n_lw_ok, "n_lw_deep": n_lw_deep},
    )
    _log(f"[DONE] {STUDY_ID} {STUDY_VERSION} finished in {stage_timings['total_wall_clock_sec']:.2f}s -> {sum_path}")
    return manifest


# ==============================================================================
# 6. DETERMINISTIC UNIT TESTS (T1-T24)
# ==============================================================================
def _write_synthetic_plink1(prefix: Path, geno_mat: np.ndarray, rsids: Sequence[str], a1s: Sequence[str], a2s: Sequence[str], chrom: str = "1", base_pos: int = 1000) -> None:
    m, n = geno_mat.shape
    with open(prefix.with_suffix(".fam"), "wt", encoding="utf-8") as fh:
        for i in range(n):
            fh.write(f"F{i} I{i} 0 0 1 -9\n")
    with open(prefix.with_suffix(".bim"), "wt", encoding="utf-8") as fh:
        for j in range(m):
            fh.write(f"{chrom}\t{rsids[j]}\t0\t{base_pos + j * 100}\t{a1s[j]}\t{a2s[j]}\n")
    bytes_per_snp = (n + 3) // 4
    with open(prefix.with_suffix(".bed"), "wb") as fh:
        fh.write(b"\x6c\x1b\x01")
        for j in range(m):
            buf = bytearray(bytes_per_snp)
            for i in range(n):
                g = geno_mat[j, i]
                code = 1 if np.isnan(g) else (0 if g == 2 else (2 if g == 1 else 3))
                buf[i // 4] |= (code << (2 * (i % 4)))
            fh.write(bytes(buf))


def run_unit_tests() -> int:
    # T1: Allele alignment, palindrome rejection & |EAF1-EAF2|>0.15 guard
    s1, _ = _align_alleles("A", "G", "G", "A")
    s2, r2 = _align_alleles("A", "T", "A", "T", eaf1=0.50)
    s3, r3 = _align_alleles("A", "T", "A", "T", eaf1=0.20, eaf2=0.80)
    _check(s1 == -1 and s2 is None and r2 == "AMBIGUOUS_PALINDROME" and s3 is None and r3 == "PALINDROME_EAF_DISCORDANT", "T1 failed")

    # T2: SuSiE-RSS recovers planted causal variant under correlated LD
    rng = np.random.default_rng(8301)
    p = 25
    idx = np.arange(p)
    R = 0.7 ** np.abs(idx[:, None] - idx[None, :])
    z = R[:, 10] * 7.5 + rng.normal(0, 0.05, size=p)
    res_s = run_susie_rss_audited(z, R, n=20000, L=3, use_r_bridge=False)
    _check(res_s["status"] == "OK" and int(np.argmax(res_s["pips"])) == 10 and res_s["pips"][10] > 0.80, "T2 failed")

    # T3: Wakefield coloc separates H4 from H3 & sums to 1
    b1 = np.zeros(20); b1[5] = 0.30; se1 = np.full(20, 0.04)
    b2_shared = np.zeros(20); b2_shared[5] = 0.25; se2 = np.full(20, 0.04)
    b2_dist = np.zeros(20); b2_dist[15] = 0.25
    c_h4 = wakefield_coloc_abf(b1, se1, b2_shared, se2, min_snps=5)
    c_h3 = wakefield_coloc_abf(b1, se1, b2_dist, se2, min_snps=5)
    _check(c_h4["PP.H4"] > 0.90 and c_h3["PP.H3"] > 0.90 and abs(sum(c_h4[k] for k in ("PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4")) - 1.0) < 1e-8, "T3 failed")

    # T4: Subset-aware HyPrColoc detects 2-trait colocalization with GWAS anchor
    lbf_a = np.zeros(15); lbf_a[4] = 18.0
    lbf_b = np.zeros(15); lbf_b[4] = 16.0
    lbf_null = np.zeros(15)
    hp = hyprcoloc_subset_aware({"Lifespan": lbf_b, "Cortex_eQTL": lbf_a, "Plasma_pQTL": lbf_null}, anchor_trait="Lifespan")
    _check(hp["pp_anchored"] > 0.80 and "Lifespan" in hp["best_anchored_subset"], "T4 failed")

    # T5: SMR-HEIDI passes homogeneous locus & rejects heterogeneous locus
    R_h = 0.6 ** np.abs(np.arange(10)[:, None] - np.arange(10)[None, :])
    be = R_h[:, 2] * 0.40; see = np.full(10, 0.03)
    bg_hom = be * 0.50; seg = np.full(10, 0.02)
    bg_het = bg_hom.copy(); bg_het[4] = -0.35
    _check(smr_heidi_test(be, see, bg_hom, seg, R_h)["P_HEIDI"] > 0.05 and smr_heidi_test(be, see, bg_het, seg, R_h)["P_HEIDI"] < 0.01, "T5 failed")

    # T6: Forward MR IVW + Steiger
    mr = two_sample_cis_mr(np.array([0.20, 0.25, 0.18, 0.22]), np.full(4, 0.02), np.array([0.10, 0.125, 0.09, 0.11]), np.full(4, 0.015), n_exp=1000, n_out=300000)
    _check(abs(mr["ivw_beta"] - 0.50) < 0.02 and mr["steiger_correct_direction"], "T6 failed")

    # T7: End-to-end isolated run + Colab argv strip + emitted-only manifest + 28 sections
    _check(_sanitize_cli_argv(["-f", "/root/.local/share/jupyter/runtime/kernel-abc.json"]) == [], "T7a failed")
    with tempfile.TemporaryDirectory(prefix="t7_083dva_v6_") as td:
        td_p = Path(td)
        (td_p / "tables").mkdir(parents=True, exist_ok=True)
        (td_p / "tables" / "STALE.csv").write_text("x\n1\n", encoding="utf-8")
        man = run_083DvA(out_dir_override=td_p, allow_network=False, isolated_test=True)
        _check("STALE.csv" not in man["files"] and man["bar_increment"] == 0, "T7b failed")
        stxt = (td_p / f"{STUDY_ID}_v6_MASTER_summary.txt").read_text(encoding="utf-8")
        for idx_s in range(28):
            _check(f"[SECTION {idx_s:02d}]" in stxt, f"T7c missing [SECTION {idx_s:02d}]")

    # T8: Pure-NumPy PLINK1 .bed/.bim/.fam signed LD extraction + allele-flip invariance + disk cache
    with tempfile.TemporaryDirectory(prefix="t8_plink_") as td:
        pref, ldc = Path(td) / "synth", Path(td) / "ldc"
        rng8 = np.random.default_rng(42)
        g0 = rng8.integers(0, 3, size=80).astype(np.float64)
        g1 = g0.copy(); g1[:10] = 2.0 - g1[:10]; g1[0] = np.nan
        _write_synthetic_plink1(pref, np.vstack([g0, g1]), ["rs1", "rs2"], ["A", "C"], ["G", "T"])
        ld_same = extract_plink1_ld_matrix(pref, ["rs1", "rs2"], ["A", "C"], ["G", "T"], ld_cache_dir=ldc, cache_tag="t8")
        ld_cached = extract_plink1_ld_matrix(pref, ["rs1", "rs2"], ["A", "C"], ["G", "T"], ld_cache_dir=ldc, cache_tag="t8")
        ld_flip = extract_plink1_ld_matrix(pref, ["rs1", "rs2"], ["A", "T"], ["G", "C"])
        _check(ld_same["status"] == "OK" and ld_cached.get("from_cache") is True and abs(ld_same["R"][0, 1] + ld_flip["R"][0, 1]) < 1e-10, "T8 failed")

    # T9: Anti-thinning coverage guard
    c_thin = wakefield_coloc_abf(b1[:5], se1[:5], b2_shared[:5], se2[:5], min_snps=MIN_OVERLAP_SNPS)
    _check(c_thin["status"] == "COLOCALIZATION_UNIDENTIFIABLE_DUE_TO_COVERAGE" and np.isnan(c_thin["PP.H4"]), "T9 failed")

    # T10: SuSiE-RSS N=500,000 Z-score calibration
    res_big_n = run_susie_rss_audited(z, R, n=500_000, L=3, use_r_bridge=False)
    _check(res_big_n["pips"][10] > 0.80 and res_big_n["n_cs"] >= 1, "T10 failed")

    # T11: GWAS-anchored HyPrColoc rejects eQTL-only sharing when GWAS is null
    hp_null = hyprcoloc_subset_aware({"Lifespan": lbf_null, "BA9_eQTL": lbf_a, "Liver_eQTL": lbf_b}, anchor_trait="Lifespan")
    _check(hp_null["pp_any"] > 0.80 and hp_null["pp_anchored"] < 0.05, "T11 failed")

    # T12: 3-way power-aware Falsification Gate
    loc_weak = pd.DataFrame([{"GWAS": "G1", "Gene": "NMNAT2", "GWAS_Min_P": 2.4e-4}])
    col_weak = pd.DataFrame([{"GWAS": "G1", "Gene": "NMNAT2", "QTL_Source": "GTEx_v8_BA9", "PP.H0": 0.45, "PP.H1": 0.50, "PP.H3": 0.04, "PP.H4": 0.005, "Status": "OK"}])
    smr_weak = pd.DataFrame([{"GWAS": "G1", "Gene": "NMNAT2", "QTL_Source": "GTEx_v8_BA9", "P_HEIDI": 0.88, "Q_SMR_BH": 0.79}])
    _check("NO_LOCUS_GWAS_SIGNAL" in evaluate_083dva_falsification_gate(col_weak, smr_weak, loc_weak, "G1", "NMNAT2")["Hypothesis_Result"], "T12a failed")

    loc_str = pd.DataFrame([{"GWAS": "G1", "Gene": "NMNAT2", "GWAS_Min_P": 1e-9}])
    col_fal = pd.DataFrame([
        {"GWAS": "G1", "Gene": "NMNAT2", "QTL_Source": "GTEx_v8_BA9", "PP.H0": 0.01, "PP.H1": 0.02, "PP.H3": 0.90, "PP.H4": 0.05, "Status": "OK"},
        {"GWAS": "G1", "Gene": "NMNAT2", "QTL_Source": "MetaBrain_Cortex", "PP.H0": 0.01, "PP.H1": 0.02, "PP.H3": 0.92, "PP.H4": 0.04, "Status": "OK"},
    ])
    smr_fal = pd.DataFrame([
        {"GWAS": "G1", "Gene": "NMNAT2", "QTL_Source": "GTEx_v8_BA9", "P_HEIDI": 1e-4, "Q_SMR_BH": 0.01},
        {"GWAS": "G1", "Gene": "NMNAT2", "QTL_Source": "MetaBrain_Cortex", "P_HEIDI": 1e-5, "Q_SMR_BH": 0.01},
    ])
    g_fal = evaluate_083dva_falsification_gate(col_fal, smr_fal, loc_str, "G1", "NMNAT2")
    _check(g_fal["Hypothesis_Result"] == "FALSIFIED_DUAL_COHORT_LD_HITCHHIKING" and g_fal["Falsification_Triggered"] is True, "T12b failed")

    # T13: Forward MR F-statistic filter + LD-adjusted GLS-IVW + NO_ELIGIBLE_INSTRUMENT fail-closed
    R_iv = np.array([[1.0, 0.3], [0.3, 1.0]])
    mr_strong = two_sample_cis_mr(np.array([0.20, 0.25]), np.array([0.02, 0.025]), np.array([0.10, 0.125]), np.array([0.015, 0.02]), R_iv=R_iv, min_f_stat=10.0)
    mr_weak = two_sample_cis_mr(np.array([0.01, 0.02]), np.array([0.02, 0.02]), np.array([0.01, 0.02]), np.array([0.02, 0.02]), R_iv=R_iv, min_f_stat=10.0)
    _check(mr_strong["status"] == "OK" and mr_strong["min_f"] >= 100.0 and mr_weak["status"] == "NO_ELIGIBLE_INSTRUMENT", "T13 failed")

    # T14: S-PrediXcan MASHR varID-keyed covariance + cis-ceiling forensics
    with tempfile.TemporaryDirectory(prefix="t14_spredixcan_") as td:
        td_p = Path(td)
        db_fp, cov_fp = td_p / "mashr_test.db", td_p / "mashr_test.txt.gz"
        conn = sqlite3.connect(str(db_fp))
        conn.execute("CREATE TABLE weights (gene TEXT, rsid TEXT, varID TEXT, ref_allele TEXT, eff_allele TEXT, weight REAL)")
        conn.execute("INSERT INTO weights VALUES ('ENSG00000157064.11', 'rs100', 'chr1_183248000_G_A_b38', 'G', 'A', 0.5)")
        conn.execute("INSERT INTO weights VALUES ('ENSG00000157064.11', 'rs101', 'chr1_183248500_C_T_b38', 'C', 'T', 0.5)")
        conn.commit(); conn.close()
        with gzip.open(cov_fp, "wt", encoding="utf-8") as fh:
            fh.write("GENE RSID1 RSID2 VALUE\n")
            fh.write("ENSG00000157064.11 chr1_183248000_G_A_b38 chr1_183248000_G_A_b38 0.25\n")
            fh.write("ENSG00000157064.11 chr1_183248500_C_T_b38 chr1_183248500_C_T_b38 0.25\n")
            fh.write("ENSG00000157064.11 chr1_183248000_G_A_b38 chr1_183248500_C_T_b38 0.0\n")
        g_df = pd.DataFrame([
            {"rsid": "rs100", "ea": "A", "nea": "G", "beta": 0.40, "se": 0.10, "eaf": 0.30},
            {"rsid": "rs101", "ea": "T", "nea": "C", "beta": 0.40, "se": 0.10, "eaf": 0.30},
        ])
        res14 = compute_spredixcan_from_db_and_cov(db_fp, cov_fp, "MASHR_Test", {"G1": {"NMNAT2": g_df}}, loci={"NMNAT2": NAD_SALVAGE_LOCI["NMNAT2"]})
        _check(len(res14) == 1 and res14[0]["Total_Model_SNPs"] == 2 and res14[0]["Exceeds_Cis_Ceiling"] is True and abs(res14[0]["Live_TWAS_Z"] - 4.0 * math.sqrt(2.0)) < 1e-6, "T14 failed")

    # T15: Double-gzip + 20-byte empty stub + Bryois SNP_id_hg38 parser
    with tempfile.TemporaryDirectory(prefix="t15_bryois_") as td:
        fp15 = Path(td) / "bryois_stub_double.txt.gz"
        payload = b"SNP\tSNP_id_hg38\teffect_allele\tother_allele\nrs76447136\tchr1:183248371:G:A\tA\tG\n"
        fp15.write_bytes(gzip.compress(b"") + gzip.compress(gzip.compress(payload)))
        with open_gwas_text_stream(fp15, max_gzip_peel=4) as fh:
            smap = _parse_bryois_snp_pos_stream(fh, {"1": (182000000, 185000000)})
        _check("rs76447136" in smap and smap["rs76447136"] == ("1", 183248371, "A", "G"), "T15 failed")

    # T16: QTD000180 .cc.tsv.gz routing + Healthspan `-log10(p-value)` parser
    _check(build_eqtl_catalogue_urls("QTS000015", "QTD000180", ".cc.tsv.gz")[0].endswith("/QTS000015/QTD000180/QTD000180.cc.tsv.gz"), "T16a failed")
    with tempfile.TemporaryDirectory(prefix="t16_healthspan_") as td:
        td_p = Path(td)
        hs_fp = td_p / "healthspan_summary.csv.gz"
        with gzip.open(hs_fp, "wt", encoding="utf-8") as fh:
            fh.write("SNPID,chr,pos,EA,RA,EAF,beta,se,Z,-log10(p-value)\n")
            fh.write("rs12705390,7,105888744,A,G,0.25,0.05,0.01,5.0,6.0\n")
        hs_res, _ = extract_gwas_cis_windows_single_pass(hs_fp, "Zenin_Test", "GRCh37", td_p / "cache", effect_polarity=1.0)
        _check(len(hs_res["NAMPT"]) == 1 and abs(hs_res["NAMPT"]["pval"].iloc[0] - 1e-6) < 1e-12, "T16b failed")

    # T17: Deelen 2019 aliases + 0-row cache guard
    with tempfile.TemporaryDirectory(prefix="t17_deelen_") as td:
        td_p = Path(td)
        dl_fp = td_p / "Results_99th_percentile.txt.gz"
        with gzip.open(dl_fp, "wt", encoding="utf-8") as fh:
            fh.write("SNP\tChr\tPosition\tEffect_allele\tNon_effect_allele\tEAF\tBeta\tSE\tP-value\tEffective_N\n")
            fh.write("rs12705390\t7\t105888744\tA\tG\t0.25\t0.12\t0.03\t6.3e-5\t28967\n")
        dl_res, dl_diag = extract_gwas_cis_windows_single_pass(dl_fp, "Deelen_Test", "GRCh37", td_p / "cache")
        _check(len(dl_res["NAMPT"]) == 1 and abs(dl_res["NAMPT"]["n"].iloc[0] - 28967.0) < 1e-6 and "STREAM_OK" in dl_diag["extraction_status"], "T17a failed")
        bad_fp = td_p / "bad_schema.txt.gz"
        with gzip.open(bad_fp, "wt", encoding="utf-8") as fh:
            fh.write("FOO\tBAR\n1\t2\n")
        _, bad_diag = extract_gwas_cis_windows_single_pass(bad_fp, "Bad_Test", "GRCh37", td_p / "cache")
        _check(not (td_p / "cache" / "gwas_cis_Bad_Test_GRCh37_v6.tsv.gz").exists() and bad_diag["extraction_status"] == "SCHEMA_UNRECOGNIZED", "T17b failed")

    # T18: Zenin 2019 polarity inversion
    with tempfile.TemporaryDirectory(prefix="t18_polarity_") as td:
        td_p = Path(td)
        hs_fp = td_p / "zenin_pol.csv.gz"
        with gzip.open(hs_fp, "wt", encoding="utf-8") as fh:
            fh.write("SNPID,chr,pos,EA,RA,EAF,beta,se,Z,-log10(p-value)\n")
            fh.write("rs12705390,7,105888744,A,G,0.25,0.05,0.01,5.0,6.0\n")
        pos_w, _ = extract_gwas_cis_windows_single_pass(hs_fp, "ZPos", "GRCh37", td_p / "c1", effect_polarity=1.0)
        neg_w, _ = extract_gwas_cis_windows_single_pass(hs_fp, "ZNeg", "GRCh37", td_p / "c2", effect_polarity=-1.0)
        _check(abs(pos_w["NAMPT"]["beta"].iloc[0] + neg_w["NAMPT"]["beta"].iloc[0]) < 1e-12 and abs(pos_w["NAMPT"]["pval"].iloc[0] - neg_w["NAMPT"]["pval"].iloc[0]) < 1e-12, "T18 failed")

    # T19: deCODE epistemic scraper guard
    m_empty, n_empty = parse_decode_proteomics_links("<html><body>JS form</body></html>", ["NAMPT", "NMNAT2"])
    _check(n_empty == 0 and len(m_empty["NAMPT"]) == 0, "T19a failed")
    html_big = " ".join(f'<a href="{i}_1_PROT{i}.txt.gz">P{i}</a>' for i in range(105)) + ' <a href="5011_11_NAMPT_PBEF.txt.gz">NAMPT</a>'
    m_big, n_big = parse_decode_proteomics_links(html_big, ["NAMPT", "NMNAT2"])
    _check(n_big >= 100 and len(m_big["NAMPT"]) == 1 and len(m_big["NMNAT2"]) == 0, "T19b failed")

    # T20: Power-weighted MetaBrain falsification gate
    loc_nampt = pd.DataFrame([{"GWAS": "Timmers2019_Lifespan", "Gene": "NAMPT", "GWAS_Min_P": 9.37e-7}])
    col_nampt = pd.DataFrame([
        {"GWAS": "Timmers2019_Lifespan", "Gene": "NAMPT", "QTL_Source": "MetaBrain_Cortex", "PP.H0": 0.0, "PP.H1": 0.391, "PP.H2": 0.0, "PP.H3": 0.605, "PP.H4": 0.0041, "Status": "OK"},
        {"GWAS": "Timmers2019_Lifespan", "Gene": "NAMPT", "QTL_Source": "GTEx_v8_BA9", "PP.H0": 0.236, "PP.H1": 0.140, "PP.H2": 0.362, "PP.H3": 0.215, "PP.H4": 0.0471, "Status": "OK"},
    ])
    smr_nampt = pd.DataFrame([
        {"GWAS": "Timmers2019_Lifespan", "Gene": "NAMPT", "QTL_Source": "MetaBrain_Cortex", "P_HEIDI": 0.0847, "Q_SMR_BH": 0.755},
        {"GWAS": "Timmers2019_Lifespan", "Gene": "NAMPT", "QTL_Source": "GTEx_v8_BA9", "P_HEIDI": 0.9045, "Q_SMR_BH": 0.924},
    ])
    g20 = evaluate_083dva_falsification_gate(col_nampt, smr_nampt, loc_nampt, "Timmers2019_Lifespan", "NAMPT")
    _check(g20["Hypothesis_Result"] == "FALSIFIED_METABRAIN_LD_SEPARATION" and g20["Falsification_Triggered"] is True, "T20 failed")

    # T21 (v6.0 Fix #1): Deelen 2019 `chr:pos` -> `rsID` PLINK1 BIM mapper
    with tempfile.TemporaryDirectory(prefix="t21_bim_map_") as td:
        td_p = Path(td)
        pref21 = td_p / "g1000_eur"
        rng21 = np.random.default_rng(7)
        _write_synthetic_plink1(pref21, rng21.integers(0, 3, size=(2, 30)).astype(np.float64), ["rs12705390", "rs9999999"], ["A", "C"], ["G", "T"], chrom="7", base_pos=RS12705390_POS_GRCH37)
        dl_fp21 = td_p / "Deelen2019_GCST008599.tsv.gz"
        with gzip.open(dl_fp21, "wt", encoding="utf-8") as fh:
            fh.write("snp\tchr\tposition\tea\tnea\teaf\tbeta\tse\tp-value\teffective_n\n")
            fh.write(f"7:{RS12705390_POS_GRCH37}\t7\t{RS12705390_POS_GRCH37}\tg\ta\t0.25\t-0.14\t0.03\t3.0e-6\t28967\n")
        res21, diag21 = extract_gwas_cis_windows_single_pass(dl_fp21, "Deelen_BIM_Test", "GRCh37", td_p / "cache", plink_prefix=pref21)
        _check(len(res21["NAMPT"]) == 1 and res21["NAMPT"]["rsid"].iloc[0] == "rs12705390" and diag21["bim_mapped_rows"] == 1, f"T21 failed: {diag21}")

    # T22 (v6.0 Expansion #2): Expanded 7q22.3 registry includes CCDC71L (ENSG00000253276), PIK3CG, PRKAR2B & Artery_Coronary QTD000136
    g7_off, _ = discover_7q22_genes(allow_network=False)
    _check(g7_off.get("CCDC71L") == "ENSG00000253276" and "PIK3CG" in g7_off and "PRKAR2B" in g7_off and "NAMPT" in g7_off, "T22a failed")
    _check(any(t[0] == "GTEx_v8_Artery_Coronary" and t[2] == "QTD000136" for t in LOCUSWIDE_7Q22_GTEX_TRACKS), "T22b failed")

    # T23 (v6.0 Expansion #2): 7q22.3 deep causal validation engine (coloc + SMR-HEIDI + cis-MR + SuSiE)
    m23 = 30
    R23 = 0.65 ** np.abs(np.arange(m23)[:, None] - np.arange(m23)[None, :])
    be23 = R23[:, 12] * 0.45; see23 = np.full(m23, 0.04)
    bg23 = -0.30 * be23; seg23 = np.full(m23, 0.025)
    harm23 = pd.DataFrame({
        "rsid": [f"rs{i}" if i != 12 else "rs12705390" for i in range(m23)],
        "b_qtl": be23, "se_qtl": see23, "p_qtl": 2.0 * stats.norm.sf(np.abs(be23 / see23)),
        "b_gwas": bg23, "se_gwas": seg23, "p_gwas": 2.0 * stats.norm.sf(np.abs(bg23 / seg23)),
    })
    d23 = run_7q22_candidate_deep_validation(harm23, "Timmers2019_Lifespan", "CCDC71L", "GTEx_v8_Artery_Aorta", "Vascular_Primary", 387, 1012240, R23, list(range(m23)))
    _check(d23["Deep_Status"] == "OK_FULL_CAUSAL_BATTERY" and d23["PP.H4"] > 0.90 and d23["P_HEIDI"] > 0.05 and d23["MR_GLS_Beta"] < 0 and d23["SuSiE_eQTL_Top_rsID"] == "rs12705390", f"T23 failed: {d23}")

    # T24 (v6.0 Expansion #4): Cross-GWAS Replication & Stratum Contrast Gate
    lw_syn = pd.DataFrame([
        {"GWAS": "Timmers2019_Lifespan", "Gene_7q22": "CCDC71L", "QTL_Source": "GTEx_v8_Artery_Aorta", "Stratum": "Vascular_Primary", "PP.H4": 0.9928, "P_HEIDI": 0.45, "b_SMR": -0.05, "rs12705390_GWAS_Z": -4.9, "rs12705390_QTL_Z": 6.49},
        {"GWAS": "Rosoff2023_mvAge",     "Gene_7q22": "CCDC71L", "QTL_Source": "GTEx_v8_Artery_Aorta", "Stratum": "Vascular_Primary", "PP.H4": 0.9780, "P_HEIDI": 0.52, "b_SMR": -0.02, "rs12705390_GWAS_Z": 4.8,  "rs12705390_QTL_Z": -6.49},
    ])
    rep24 = evaluate_cross_gwas_replication_gate(lw_syn, pd.DataFrame([g20]))
    cc_row = rep24[rep24["Gene"].str.startswith("CCDC71L")].iloc[0]
    _check(cc_row["Gatekeeper_Decision"] == "SUPPORTED_ALTERNATIVE_VASCULAR_ANCHOR_BAR0" and cc_row["Directional_Concordance"] == "CONCORDANT_NEGATIVE_LIFESPAN_AXIS", f"T24 failed: {cc_row.to_dict()}")

    _log(f"[{STUDY_ID} {STUDY_VERSION}] All 24 deterministic unit tests PASSED (BAR_INCREMENT={BAR_INCREMENT}).")
    return 24


def main(argv: Optional[Sequence[str]] = None) -> None:
    clean_argv = _sanitize_cli_argv(argv)
    parser = argparse.ArgumentParser(description=f"Study {STUDY_ID} ({STUDY_VERSION}): {STUDY_TITLE}")
    parser.add_argument("command", nargs="?", default="auto", choices=("auto", "test", "run", "validate"))
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--no-mount", action="store_true")
    parser.add_argument("--no-install", action="store_true")
    parser.add_argument("--upgrade-repos", action="store_true", help="Force pip --upgrade on all 6 Enter repos")
    parser.add_argument("--out-dir", type=str, default="")
    args, _ = parser.parse_known_args(clean_argv)

    if args.command == "test" or os.environ.get("RUN_MODE", "FULL").upper() == "TEST":
        run_unit_tests()
        return
    bootstrap_runtime(
        mount_drive=not args.no_mount,
        allow_install=(not args.no_install and not args.offline),
        upgrade_repos=args.upgrade_repos,
    )
    run_unit_tests()
    if args.command in ("auto", "run"):
        run_083DvA(out_dir_override=Path(args.out_dir) if args.out_dir else None, allow_network=not args.offline, isolated_test=False)


if __name__ == "__main__":
    main()