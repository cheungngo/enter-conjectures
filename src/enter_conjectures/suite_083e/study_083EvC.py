#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 083EvC (v2.1-EnterGenomics-PurePython; Roadmap 083DvK):
Reference-Software Reconciliation of NAD+ Salvage TWAS, Genetic Colocalization
and Tissue-Specific Molecular Mediation in Human Longevity
================================================================================
100% Pure-Python ENTER-Genomics / ENTER-TWAS (Zero R dependencies).
Drop-in standalone script for Colab notebook 083EvA_vL.ipynb using the exact
same Google Drive, Z_TWAS/mashr_eqtl.tar, and Z_GWAS cache conventions as
study_083EvA_v2.py and study_083EvB_v2.py.

Inspirations:
  - Synapse Ledger (https://cgr-v2.grok.me): dual-engine bit-level parity
    audits, fail-closed 12-ledger truth tables, and explicit covariance-aware
    mathematical reconciliation certificates.
  - Stratum (https://103-eczema.grok.me): separate primary (5-gene) vs expanded
    (11-gene) multiplicity families, DX1-DX5 calibration/negative controls, and
    audit-grade summary reporting.

Key Methodological Upgrades vs v1.0 & 083DvA:
  1. Streams GTEx v8 MASHR PredictDB models directly from Z_TWAS/mashr_eqtl.tar
     across 8 key tissues (Brain_Frontal_Cortex_BA9, Brain_Hippocampus,
     Brain_Cortex, Artery_Aorta, Artery_Coronary, Whole_Blood, Liver,
     Muscle_Skeletal), correctly keying mashr_*.txt.gz covariance RSID1/RSID2
     by PredictDB varID (chr_pos_ref_alt_b38) rather than rsID.
  2. Executes BOTH Reference Barbeira-2018 S-PrediXcan AND native
     enter_twas.spredixcan.compute_spredixcan side-by-side with bit-level
     parity audit (plus optional MetaXcan CLI detection if staged in Drive).
  3. Enforces strict covariance completeness (missing_covariance='REFUSE'; NO
     silent replacement of missing off-diagonal covariance entries with zero).
  4. Replaces the mathematically invalid single-SNP TWAS ceiling
     (|Z_TWAS| <= max_j |z_j|) with the exact covariance-aware Cauchy-Schwarz
     attainable bound sqrt(z^T R^{-1} z) via enter_twas.reconciliation
     (ENTER-SIS 4.0 Section 4.2), formally auditing the published NMNAT2
     Z = +8.03 claim across all tissues and longevity GWAS.
  5. Pairs TWAS with live EBI eQTL Catalogue Wakefield coloc.abf across the
     primary NAD+ salvage genes to separate true cis-mediation (PP.H4 >= 0.80)
     from LD-hitchhiking / association without colocalization.

Governance Invariants:
  - BAR_INCREMENT = 0
  - PUBLIC_DATA_ONLY = True
  - bot_MISS != 0.0
================================================================================
"""
from __future__ import annotations

# === ENTER-SIS 4.2 v11.0.0 Forensic Upgrade (E1/E2): Strict RFC 8259 JSON & Portable Paths ===
def _enter_sanitize_json(obj):
    import math as _m
    if isinstance(obj, float):
        return None if (_m.isnan(obj) or _m.isinf(obj)) else obj
    if isinstance(obj, dict):
        return {k: _enter_sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_enter_sanitize_json(v) for v in obj]
    return obj

def _enter_json_dump(obj, fp, **kwargs):
    import json as _j
    kwargs["allow_nan"] = False
    return _j.dump(_enter_sanitize_json(obj), fp, **kwargs)

def _enter_json_dumps(obj, **kwargs):
    import json as _j
    kwargs["allow_nan"] = False
    return _j.dumps(_enter_sanitize_json(obj), **kwargs)



def _check_cond(cond, msg="Verification check failed"):
    """Optimization-safe assertion helper (A27: survives python3 -O)."""
    if not bool(cond):
        raise AssertionError(msg)

import dataclasses
import enum
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import sqlite3
import subprocess
import sys
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats
from scipy.special import logsumexp

# ==============================================================================
# 0. GLOBAL CONSTANTS & GOVERNANCE CONFIGURATION
# ==============================================================================
STUDY_ID = "083EvC"
STUDY_VERSION = "v2.1-EnterGenomics-PurePython"
ROADMAP_ORIGIN = "083DvK"

BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True
AUTO_BOOTSTRAP_ENTER_GENOMICS = True
RUN_LIVE_EQTL_COLOC = True

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

PRIMARY_NAD_GENES: Tuple[str, ...] = ("NMNAT2", "NAMPT", "PNP", "ENPP1", "NADSYN1")
EXPANDED_NAD_GENES: Tuple[str, ...] = (
    "NMNAT1", "NMNAT3", "NMRK1", "NMRK2", "QPRT",
    "NAPRT", "CD38", "PARP1", "SIRT1", "SIRT3", "SARM1",
)
ALL_NAD_GENES: Tuple[str, ...] = PRIMARY_NAD_GENES + EXPANDED_NAD_GENES

# Published benchmark claim from Frontiers in Aging (2026) audited in Aim 2
PUBLISHED_CLAIMS: Dict[str, float] = {
    "NMNAT2": 8.03,
}

TARGET_MASHR_TISSUES: Tuple[str, ...] = (
    "Brain_Frontal_Cortex_BA9",
    "Brain_Hippocampus",
    "Brain_Cortex",
    "Artery_Aorta",
    "Artery_Coronary",
    "Whole_Blood",
    "Liver",
    "Muscle_Skeletal",
)

# Verified GTEx eQTL Catalogue QTD IDs (GTEx_v10_EQTLCAT_REPROCESSED)
EQTL_COLOC_TISSUES: Dict[str, str] = {
    "Brain_Frontal_Cortex_BA9": "QTD000176",
    "Artery_Aorta": "QTD000131",
    "Whole_Blood": "QTD000356",
    "Liver": "QTD000266",
}

LONGEVITY_GWAS_SPECS: Dict[str, Dict[str, Any]] = {
    "Timmers_Lifespan": {
        "polarity": 1.0,
        "build": "GRCh38",
        "patterns": ["lifespan_hg38.tsv.gz", "*lifespan*.gz", "*timmers*.gz"],
    },
    "Rosoff_mvAge": {
        "polarity": 1.0,
        "build": "GRCh37",
        "patterns": ["mvAge.summary.EUR.txt.gz", "*mvAge*.gz", "*mvAge*.txt"],
    },
    "Zenin_Healthspan": {
        "polarity": -1.0,  # Cox log-HR: negative hazard = longer healthspan
        "build": "GRCh37",
        "patterns": ["healthspan_summary.csv.gz", "*healthspan*.gz", "*Zenin*.gz", "*Zenin*.txt"],
    },
    "Deelen_Longevity99": {
        "polarity": 1.0,
        "build": "GRCh37",
        "patterns": ["Deelen2019_GCST008599.tsv.gz", "*GCST008599*.gz", "*Deelen*.gz"],
    },
}

DECISION_STATES = (
    "ORIGINAL_TWAS_REPRODUCED",
    "ORIGINAL_TWAS_ATTENUATED",
    "MODEL_MISMATCH_PREVENTS_EXACT_REPRODUCTION",
    "ASSOCIATION_WITHOUT_COLOCALIZATION",
    "NO_ROBUST_CIS_MEDIATION_EVIDENCE",
)


# ==============================================================================
# 1. COLAB CORE SHIM, PATH NORMALIZATION & JSON-SAFE SERIALIZATION
# ==============================================================================
class _FallbackCoreShim:
    USER_AGENT = USER_AGENT

    @staticmethod
    def sha256_file(path: Path) -> str:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()

    @staticmethod
    def resolve_program_paths(study_id: str) -> Dict[str, Path]:
        drive_root = Path(os.environ.get("ENTER_STUDIES_ROOT", "00_Studies"))
        if drive_root.exists():
            studies_root = drive_root
        else:
            studies_root = Path(os.environ.get("ENTER_083E_ROOT", "tmp_083e/enter_083e_local"))
        program_dir = studies_root / "083_Longevity_ThreeArm"
        results_dir = program_dir / f"{study_id}_v2_results"
        cache_dir = program_dir / f"{study_id}_v2_cache"
        z_gwas = studies_root / "Z_GWAS"
        z_twas = studies_root / "Z_TWAS"
        z_ld = studies_root / "Z_LD"
        for d in (program_dir, results_dir, cache_dir, z_gwas, z_twas, z_ld):
            d.mkdir(parents=True, exist_ok=True)
        return {
            "root": studies_root,
            "studies_root": studies_root,
            "program_root": program_dir,
            "program_dir": program_dir,
            "results": results_dir,
            "cache": cache_dir,
            "z_gwas": z_gwas,
            "z_twas": z_twas,
            "z_ld": z_ld,
        }

    @staticmethod
    def write_study_manifests(
        study_id: str,
        roadmap_origin: str,
        results_dir: Path,
        input_files: Sequence[Path],
        ledgers: Mapping[str, str],
        verdict: str,
        payload: Mapping[str, Any],
    ) -> Dict[str, Any]:
        results_dir = Path(results_dir)
        results_dir.mkdir(parents=True, exist_ok=True)
        in_hashes: Dict[str, str] = {}
        for f in input_files:
            p = Path(f)
            if p.exists() and p.is_file():
                try:
                    in_hashes[p.name] = _FallbackCoreShim.sha256_file(p)
                except Exception:
                    in_hashes[p.name] = "UNREADABLE"
        out_hashes: Dict[str, str] = {}
        for f in sorted(results_dir.glob("*")):
            if f.is_file() and not f.name.endswith("_sha256.json") and not f.name.endswith("_handoff.json"):
                try:
                    out_hashes[f.name] = _FallbackCoreShim.sha256_file(f)
                except Exception:
                    pass
        handoff = {
            "study_id": study_id,
            "study_version": STUDY_VERSION,
            "roadmap_origin": roadmap_origin,
            "timestamp_utc": datetime.now(timezone.utc).isoformat().replace("+00:00", "Z"),
            "verdict": verdict,
            "BAR_INCREMENT": BAR_INCREMENT,
            "PUBLIC_DATA_ONLY": PUBLIC_DATA_ONLY,
            "ledgers": dict(ledgers),
            "input_sha256_count": len(in_hashes),
            "output_sha256_count": len(out_hashes),
            **to_json_safe(dict(payload)),
        }
        (results_dir / f"{study_id}_input_sha256.json").write_text(_enter_json_dumps(to_json_safe(in_hashes), indent=2))
        (results_dir / f"{study_id}_output_sha256.json").write_text(_enter_json_dumps(to_json_safe(out_hashes), indent=2))
        (results_dir / f"{study_id}_handoff.json").write_text(_enter_json_dumps(to_json_safe(handoff), indent=2))
        return handoff


def load_notebook_core() -> Any:
    if "/tmp" not in sys.path:
        sys.path.insert(0, "/tmp")
    try:
        import enter083e_core as core_mod  # type: ignore
        return core_mod
    except Exception:
        return _FallbackCoreShim()


def normalize_program_paths(raw_paths: Mapping[str, Any], study_id: str) -> Dict[str, Path]:
    """Normalizes enter083e_core.resolve_program_paths() across v1/v2 Colab key schemas."""
    p = {k: Path(v) for k, v in raw_paths.items() if isinstance(v, (str, Path))}
    z_gwas = p.get("z_gwas") or p.get("Z_GWAS")
    z_twas = p.get("z_twas") or p.get("Z_TWAS")
    results_v1 = p.get("results") or p.get("results_dir")
    if "root" in p:
        root = p["root"]
    elif "studies_root" in p:
        root = p["studies_root"]
    elif z_gwas is not None:
        root = z_gwas.parent
    elif z_twas is not None:
        root = z_twas.parent
    elif results_v1 is not None:
        root = results_v1.parent.parent
    else:
        root = Path(os.environ.get("ENTER_STUDIES_ROOT", "00_Studies"))
    program_dir = p.get("program_root") or p.get("program_dir") or (results_v1.parent if results_v1 else root / "083_Longevity_ThreeArm")
    z_gwas = z_gwas or (root / "Z_GWAS")
    z_twas = z_twas or (root / "Z_TWAS")
    z_ld = p.get("z_ld") or p.get("Z_LD") or (root / "Z_LD")
    results = program_dir / f"{study_id}_v2_results"
    cache = program_dir / f"{study_id}_v2_cache"
    for d in (program_dir, results, cache, z_gwas, z_twas, z_ld):
        try:
            d.mkdir(parents=True, exist_ok=True)
        except Exception:
            pass
    return {
        "root": root,
        "studies_root": root,
        "program_root": program_dir,
        "program_dir": program_dir,
        "results": results,
        "cache": cache,
        "z_gwas": z_gwas,
        "z_twas": z_twas,
        "z_ld": z_ld,
    }


def to_json_safe(obj: Any) -> Any:
    """Recursively converts numpy, Path, Enum, dataclass, MissingSentinel, and custom objects to JSON primitives."""
    if obj is None or isinstance(obj, (bool, int, str)):
        return obj
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, np.generic):
        v = obj.item()
        return None if (isinstance(v, float) and not math.isfinite(v)) else v
    if isinstance(obj, np.ndarray):
        return [to_json_safe(x) for x in obj.tolist()]
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, enum.Enum):
        return obj.value
    if hasattr(obj, "to_dict") and callable(getattr(obj, "to_dict")):
        try:
            return to_json_safe(obj.to_dict())
        except Exception:
            pass
    if dataclasses.is_dataclass(obj) and not isinstance(obj, type):
        try:
            return to_json_safe(dataclasses.asdict(obj))
        except Exception:
            pass
    if isinstance(obj, Mapping):
        return {str(k): to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [to_json_safe(x) for x in obj]
    if hasattr(obj, "__dict__"):
        try:
            return to_json_safe(vars(obj))
        except Exception:
            pass
    return str(obj)


# ==============================================================================
# 2. ENTER-GENOMICS / ENTER-TWAS BOOTSTRAP
# ==============================================================================
def bootstrap_enter_genomics(auto_install: bool = AUTO_BOOTSTRAP_ENTER_GENOMICS) -> Dict[str, Any]:
    """Ensures latest cheungngo/enter-genomics (including enter-twas & enter-coloc) is importable."""
    status: Dict[str, Any] = {
        "enter_genomics": False,
        "enter_twas": False,
        "enter_twas_version": None,
        "enter_coloc": False,
        "enter_core": False,
        "install_attempted": False,
        "install_note": "already_available",
    }

    def _probe() -> None:
        try:
            import enter_genomics  # type: ignore
            status["enter_genomics"] = True
        except Exception:
            status["enter_genomics"] = False
        try:
            import enter_twas  # type: ignore
            status["enter_twas"] = True
            status["enter_twas_version"] = getattr(enter_twas, "__version__", "3.x")
        except Exception:
            status["enter_twas"] = False
        try:
            import enter_coloc  # type: ignore
            status["enter_coloc"] = True
        except Exception:
            status["enter_coloc"] = False
        try:
            import enter_core  # type: ignore
            status["enter_core"] = True
        except Exception:
            status["enter_core"] = False

    _probe()
    if status["enter_twas"] and status["enter_genomics"]:
        return status
    if not auto_install:
        status["install_note"] = "auto_install_disabled"
        return status

    repo_dir = Path("tmp_083e/enter-genomics")
    status["install_attempted"] = True
    try:
        if not (repo_dir / ".git").exists():
            subprocess.run(
                ["git", "clone", "--depth", "1", "https://github.com/cheungngo/enter-genomics.git", str(repo_dir)],
                check=True, capture_output=True, text=True, timeout=120,
            )
        else:
            subprocess.run(
                ["git", "-C", str(repo_dir), "pull", "--ff-only"],
                check=False, capture_output=True, text=True, timeout=60,
            )
        for p in [
            repo_dir / "src",
            repo_dir / "packages" / "enter-core" / "src",
            repo_dir / "packages" / "enter-twas",
            repo_dir / "packages" / "enter-coloc" / "src",
        ]:
            if p.exists() and str(p) not in sys.path:
                sys.path.insert(0, str(p))
        _probe()
        status["install_note"] = "cloned_and_added_to_sys_path"
    except Exception as e:
        status["install_note"] = f"bootstrap_failed:{type(e).__name__}:{str(e)[:120]}"
    return status


# ==============================================================================
# 3. MAGIC-BYTE GWAS STREAMER & DRIVE ASSET DISCOVERY
# ==============================================================================
def detect_html_masquerade_bytes(head: bytes) -> bool:
    s = head.lstrip()[:120].lower()
    return s.startswith((b"<!doctype", b"<html", b"<head", b"<body", b"<?xml"))


def open_gwas_text_stream(path: Path) -> io.TextIOBase:
    with open(path, "rb") as fh:
        magic = fh.read(6)
    if detect_html_masquerade_bytes(magic):
        raise ValueError(f"HTML masquerade detected in {path.name}")
    if magic[:2] == b"\x1f\x8b":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def normalize_chrom(val: Any) -> str:
    s = str(val).strip().upper()
    if s.startswith("CHR"):
        s = s[3:]
    return "X" if s == "23" else s


def is_palindromic(a1: str, a2: str) -> bool:
    pair = {a1.upper(), a2.upper()}
    return pair == {"A", "T"} or pair == {"C", "G"}


COL_ALIASES: Dict[str, List[str]] = {
    "rsid": ["hm_rsid", "rsid", "snp", "variant_id", "markername", "rs_id", "id", "snpid"],
    "chr": ["hm_chrom", "chromosome", "chr", "chrom", "#chrom", "#chr"],
    "pos": ["hm_pos", "base_pair_location", "pos", "bp", "position", "pos_b37", "pos_b38"],
    "ea": ["hm_effect_allele", "effect_allele", "a1", "alt", "allele1", "ea", "tested_allele"],
    "oa": ["hm_other_allele", "other_allele", "a2", "a0", "ref", "allele2", "oa", "non_effect_allele", "noneffect_allele", "nea", "ra"],
    "beta": ["hm_beta", "beta", "beta1", "b", "effect", "log_or", "beta_gc"],
    "or": ["hm_odds_ratio", "odds_ratio", "or"],
    "se": ["standard_error", "se", "stderr", "se_gc", "beta_se"],
    "z": ["z", "zscore", "z_score"],
    "p": ["p_value", "p", "pval", "p-value", "p_gc", "p.value", "pvalue"],
    "neglog10p": ["-log10(p-value)", "neglog10p", "mlog10p"],
    "eaf": ["hm_effect_allele_frequency", "effect_allele_frequency", "eaf", "af", "freq1", "a1freq", "maf", "freq"],
}


def resolve_gwas_header(header_cols: Sequence[str]) -> Dict[str, int]:
    norm = [c.strip().strip('"').strip("'").lower() for c in header_cols]
    mapping: Dict[str, int] = {}
    for key, aliases in COL_ALIASES.items():
        for alias in aliases:
            if alias in norm:
                mapping[key] = norm.index(alias)
                break
    return mapping


def detect_delimiter(header_line: str) -> Optional[str]:
    if "\t" in header_line:
        return "\t"
    if header_line.count(",") >= 3:
        return ","
    return None


def locate_longevity_gwas(paths: Mapping[str, Path]) -> Dict[str, Dict[str, Any]]:
    """Locates cached longevity GWAS in Z_GWAS / 083_Longevity_ThreeArm (depth <= 2)."""
    import fnmatch

    roots = [paths["z_gwas"], paths["program_dir"], paths["cache"]]
    files: List[Path] = []
    seen: set[str] = set()
    for base in roots:
        if not base.exists():
            continue
        for pat in ("*", "*/*"):
            try:
                for fp in base.glob(pat):
                    if fp.is_file() and fp.stat().st_size >= 10_000:
                        k = str(fp.resolve())
                        if k not in seen:
                            seen.add(k)
                            files.append(fp)
            except Exception:
                continue

    found: Dict[str, Dict[str, Any]] = {}
    for name, spec in LONGEVITY_GWAS_SPECS.items():
        hit: Optional[Path] = None
        for pat in spec["patterns"]:
            for fp in files:
                if fnmatch.fnmatch(fp.name.lower(), pat.lower()):
                    hit = fp
                    break
            if hit is not None:
                break
        found[name] = {
            "name": name,
            "polarity": float(spec["polarity"]),
            "build": spec["build"],
            "path": hit,
            "status": "CACHED_DRIVE" if hit else "NOT_FOUND_IN_CACHE",
            "size_mb": round(hit.stat().st_size / (1024 * 1024), 2) if hit else None,
        }
    return found


def extract_gwas_snps_for_targets(
    path: Path,
    target_rsids: set[str],
    target_varids_b38: set[str],
    polarity: float = 1.0,
) -> Dict[str, Dict[str, Any]]:
    """
    Streams a GWAS file and returns a dict keyed by both rsid and b38 varID
    (chrN_pos_a2_a1_b38 & flipped) for exact PredictDB matching.
    """
    out: Dict[str, Dict[str, Any]] = {}
    if not target_rsids and not target_varids_b38:
        return out
    # Pre-index target (chr, pos) pairs from varIDs (format chr1_12345_A_G_b38)
    target_chrpos: set[Tuple[str, str]] = set()
    for vid in target_varids_b38:
        toks = vid.split("_")
        if len(toks) >= 2:
            target_chrpos.add((normalize_chrom(toks[0]), toks[1]))

    try:
        with open_gwas_text_stream(path) as fh:
            header_line = ""
            for ln in fh:
                if ln.startswith("##"):
                    continue
                header_line = ln.strip()
                break
            if not header_line:
                return out
            delim = detect_delimiter(header_line)
            cols = header_line.split(delim) if delim else header_line.split()
            cmap = resolve_gwas_header(cols)
            if "beta" not in cmap and "or" not in cmap and "z" not in cmap:
                return out
            i_rs = cmap.get("rsid")
            i_chr = cmap.get("chr")
            i_pos = cmap.get("pos")
            i_ea = cmap.get("ea")
            i_oa = cmap.get("oa")
            i_b = cmap.get("beta")
            i_or = cmap.get("or")
            i_se = cmap.get("se")
            i_z = cmap.get("z")
            i_p = cmap.get("p")
            i_nlp = cmap.get("neglog10p")
            i_eaf = cmap.get("eaf")
            max_idx = max(cmap.values())

            for ln in fh:
                parts = ln.strip().split(delim) if delim else ln.strip().split()
                if len(parts) <= max_idx:
                    continue
                rs = parts[i_rs].strip('"') if i_rs is not None else ""
                ch = normalize_chrom(parts[i_chr]) if i_chr is not None else ""
                ps = parts[i_pos].split(".")[0] if i_pos is not None else ""

                matched_rs = rs in target_rsids
                matched_cp = (ch, ps) in target_chrpos
                if not matched_rs and not matched_cp:
                    continue

                ea = parts[i_ea].strip('"').upper() if i_ea is not None else "NA"
                oa = parts[i_oa].strip('"').upper() if i_oa is not None else "NA"
                if len(ea) != 1 or len(oa) != 1 or ea not in "ACGT" or oa not in "ACGT":
                    continue

                # Compute beta, se, z, p
                beta = None
                if i_b is not None and parts[i_b] not in ("NA", "NaN", "", "."):
                    try:
                        beta = float(parts[i_b]) * polarity
                    except Exception:
                        beta = None
                elif i_or is not None and parts[i_or] not in ("NA", "NaN", "", "."):
                    try:
                        ov = float(parts[i_or])
                        if ov > 0:
                            beta = math.log(ov) * polarity
                    except Exception:
                        beta = None

                se = None
                if i_se is not None and parts[i_se] not in ("NA", "NaN", "", "."):
                    try:
                        se = float(parts[i_se])
                    except Exception:
                        se = None

                pval = None
                if i_p is not None and parts[i_p] not in ("NA", "NaN", "", "."):
                    try:
                        pval = float(parts[i_p])
                    except Exception:
                        pval = None
                elif i_nlp is not None and parts[i_nlp] not in ("NA", "NaN", "", "."):
                    try:
                        mlp = float(parts[i_nlp])
                        pval = 10.0 ** (-mlp) if mlp < 300 else 1e-300
                    except Exception:
                        pval = None

                z = None
                if i_z is not None and parts[i_z] not in ("NA", "NaN", "", "."):
                    try:
                        z = float(parts[i_z]) * polarity
                    except Exception:
                        z = None
                if z is None and beta is not None and se is not None and se > 0:
                    z = beta / se
                if z is None and beta is not None and pval is not None and 0 < pval < 1:
                    z_abs = float(stats.norm.isf(max(pval, 1e-300) / 2.0))
                    z = math.copysign(z_abs, beta)
                if z is None or not math.isfinite(z):
                    continue
                if se is None and beta is not None and abs(z) > 1e-9:
                    se = abs(beta / z)
                if pval is None:
                    pval = float(2.0 * stats.norm.sf(abs(z)))

                eaf = None
                if i_eaf is not None and parts[i_eaf] not in ("NA", "NaN", "", "."):
                    try:
                        eaf = float(parts[i_eaf])
                    except Exception:
                        eaf = None

                rec = {
                    "rsid": rs,
                    "chr": ch,
                    "pos": int(ps) if ps.isdigit() else 0,
                    "ea": ea,
                    "oa": oa,
                    "beta": beta,
                    "se": se,
                    "z": float(z),
                    "p": float(pval),
                    "eaf": eaf,
                }
                if matched_rs and rs not in out:
                    out[rs] = rec
                if matched_cp:
                    vid_a = f"chr{ch}_{ps}_{oa}_{ea}_b38"
                    vid_b = f"chr{ch}_{ps}_{ea}_{oa}_b38"
                    if vid_a in target_varids_b38 and vid_a not in out:
                        out[vid_a] = rec
                    if vid_b in target_varids_b38 and vid_b not in out:
                        out[vid_b] = rec
    except Exception:
        return out
    return out


# ==============================================================================
# 4. PREDICTDB MASHR EXTRACTOR (EXACT varID COVARIANCE KEYING)
# ==============================================================================
def stage_mashr_tissue_files(
    mashr_tar: Path,
    tissues: Sequence[str],
    stage_dir: Path,
) -> Dict[str, Dict[str, Optional[Path]]]:
    """Extracts only target tissue .db and .txt.gz files from mashr_eqtl.tar into /tmp staging."""
    stage_dir.mkdir(parents=True, exist_ok=True)
    staged: Dict[str, Dict[str, Optional[Path]]] = {t: {"db": None, "cov": None} for t in tissues}
    if not mashr_tar.exists():
        return staged

    # Check already staged files first
    missing_tissues = []
    for t in tissues:
        db_p = stage_dir / f"mashr_{t}.db"
        cov_p = stage_dir / f"mashr_{t}.txt.gz"
        if db_p.exists() and cov_p.exists():
            staged[t] = {"db": db_p, "cov": cov_p}
        else:
            missing_tissues.append(t)

    if not missing_tissues:
        return staged

    want_names: Dict[str, Tuple[str, str]] = {}
    for t in missing_tissues:
        want_names[f"mashr_{t}.db"] = (t, "db")
        want_names[f"mashr_{t}.txt.gz"] = (t, "cov")

    try:
        with tarfile.open(mashr_tar, "r:*") as tf:
            for member in tf.getmembers():
                bname = Path(member.name).name
                if bname in want_names:
                    t, kind = want_names[bname]
                    dest = stage_dir / bname
                    src = tf.extractfile(member)
                    if src is not None:
                        with open(dest, "wb") as out_f:
                            shutil.copyfileobj(src, out_f)
                        staged[t][kind] = dest
    except Exception:
        pass
    return staged


def load_predictdb_models_and_cov(
    db_path: Path,
    cov_path: Path,
    target_genes: Sequence[str],
) -> Dict[str, Dict[str, Any]]:
    """
    Loads PredictDB MASHR weights from SQLite .db and exact genotype covariance
    matrix from mashr_*.txt.gz (handling varID-keyed RSID1/RSID2 accurately).
    """
    models: Dict[str, Dict[str, Any]] = {}
    if not db_path.exists() or not cov_path.exists():
        return models

    target_set = {g.upper() for g in target_genes}
    conn = sqlite3.connect(str(db_path))
    try:
        cur = conn.cursor()
        # Inspect extra table columns
        extra_cols = [r[1] for r in cur.execute("PRAGMA table_info(extra)").fetchall()]
        gene_col = "gene"
        name_col = "genename" if "genename" in extra_cols else "gene_name"
        r2_col = "pred.perf.R2" if "pred.perf.R2" in extra_cols else None
        p_col = "pred.perf.pval" if "pred.perf.pval" in extra_cols else None

        sel_r2 = f'"{r2_col}"' if r2_col else "NULL"
        sel_p = f'"{p_col}"' if p_col else "NULL"
        rows = cur.execute(
            f'SELECT "{gene_col}", "{name_col}", {sel_r2}, {sel_p} FROM extra'
        ).fetchall()

        gene_id_to_sym: Dict[str, str] = {}
        gene_meta: Dict[str, Dict[str, Any]] = {}
        for gid, gname, r2v, pv in rows:
            sym = str(gname or "").upper()
            if sym in target_set:
                gene_id_to_sym[str(gid)] = sym
                gene_meta[str(gid)] = {
                    "gene_id": str(gid),
                    "gene_symbol": sym,
                    "pred_perf_r2": float(r2v) if r2v is not None else None,
                    "pred_perf_pval": float(pv) if pv is not None else None,
                }

        if not gene_id_to_sym:
            return models

        w_cols = [r[1] for r in cur.execute("PRAGMA table_info(weights)").fetchall()]
        has_varid = "varID" in w_cols
        q_marks = ",".join("?" for _ in gene_id_to_sym)
        if has_varid:
            w_rows = cur.execute(
                f"SELECT gene, rsid, varID, ref_allele, eff_allele, weight FROM weights WHERE gene IN ({q_marks})",
                list(gene_id_to_sym.keys()),
            ).fetchall()
        else:
            w_rows = cur.execute(
                f"SELECT gene, rsid, rsid, ref_allele, eff_allele, weight FROM weights WHERE gene IN ({q_marks})",
                list(gene_id_to_sym.keys()),
            ).fetchall()

        by_gid: Dict[str, List[Dict[str, Any]]] = {}
        for gid, rsid, varid, ref_a, eff_a, wt in w_rows:
            by_gid.setdefault(str(gid), []).append({
                "rsid": str(rsid),
                "varID": str(varid),
                "ref_allele": str(ref_a).upper(),
                "eff_allele": str(eff_a).upper(),
                "weight": float(wt),
            })
    finally:
        conn.close()

    # Read exact covariance entries ONLY for matched gene IDs (strict no-zero-fill!)
    cov_pairs: Dict[str, Dict[Tuple[str, str], float]] = {gid: {} for gid in by_gid}
    wanted_gids = set(by_gid.keys())
    with open_gwas_text_stream(cov_path) as fh:
        header = fh.readline()
        if header:
            for ln in fh:
                parts = ln.strip().split()
                if len(parts) < 4:
                    continue
                gid = parts[0]
                if gid not in wanted_gids:
                    continue
                s1, s2 = parts[1], parts[2]
                try:
                    val = float(parts[3])
                except Exception:
                    continue
                cov_pairs[gid][(s1, s2)] = val
                cov_pairs[gid][(s2, s1)] = val

    # Assemble strict covariance matrices (NaN for any missing entry!)
    for gid, snps in by_gid.items():
        sym = gene_id_to_sym[gid]
        k = len(snps)
        S = np.full((k, k), np.nan, dtype=np.float64)
        cmap_g = cov_pairs.get(gid, {})
        for i in range(k):
            for j in range(k):
                # PredictDB mashr keys RSID1/RSID2 by varID, older models by rsid
                v = cmap_g.get((snps[i]["varID"], snps[j]["varID"]))
                if v is None:
                    v = cmap_g.get((snps[i]["rsid"], snps[j]["rsid"]))
                if v is not None:
                    S[i, j] = v
        models[sym] = {
            **gene_meta[gid],
            "snps": snps,
            "cov_matrix": S,
            "cov_complete": bool(np.all(np.isfinite(S))),
            "n_model_snps": k,
        }
    return models


# ==============================================================================
# 5. DUAL-ENGINE S-PREDIXCAN (REFERENCE BARBEIRA-2018 + NATIVE enter_twas)
# ==============================================================================
def exact_spredixcan_z(
    weights: np.ndarray,
    gwas_z: np.ndarray,
    cov_matrix: np.ndarray,
    require_complete_cov: bool = True,
) -> Dict[str, Any]:
    """
    Reference S-PrediXcan formula (Barbeira et al. 2018):
      Z_g = sum_l (w_lg * sigma_l / sigma_g) * z_l,  sigma_g^2 = w^T Sigma w
    Computes exact covariance-aware Cauchy-Schwarz attainable bound:
      |Z_TWAS| <= sqrt(z^T R^{-1} z)  (replacing invalid single-SNP max|z| bound).
    NEVER silently replaces missing off-diagonal covariance entries with 0.
    """
    if require_complete_cov and not np.all(np.isfinite(cov_matrix)):
        return {"z_twas": np.nan, "p_twas": np.nan, "status": "FAIL_INCOMPLETE_COVARIANCE"}
    w = np.asarray(weights, dtype=np.float64)
    z = np.asarray(gwas_z, dtype=np.float64)
    S = np.asarray(cov_matrix, dtype=np.float64)
    var_g = float(w.T @ S @ w)
    if var_g <= 1e-18 or not math.isfinite(var_g):
        return {"z_twas": np.nan, "p_twas": np.nan, "status": "FAIL_ZERO_PREDICTED_VARIANCE"}
    sigma_l = np.sqrt(np.maximum(np.diag(S), 0.0))
    z_twas = float(np.sum(w * sigma_l * z) / math.sqrt(var_g))

    # Standardized correlation matrix R = D^{-1} S D^{-1} for exact Cauchy-Schwarz bound sqrt(z^T R^{-1} z)
    inv_sig = np.where(sigma_l > 1e-12, 1.0 / sigma_l, 0.0)
    R = (S * inv_sig[:, None]) * inv_sig[None, :]
    np.fill_diagonal(R, 1.0)
    R_sym = 0.5 * (R + R.T)
    min_eig = float(np.min(np.linalg.eigvalsh(R_sym)))
    ridge = 0.0 if min_eig > 1e-6 else (abs(min_eig) + 1e-4)
    try:
        from enter_twas.reconciliation import compute_cauchy_schwarz_bound  # type: ignore
        cs_bound = float(compute_cauchy_schwarz_bound(z, R_sym, ridge=ridge))
    except Exception:
        sol = np.linalg.solve(R_sym + ridge * np.eye(len(z)), z)
        cs_bound = float(math.sqrt(max(0.0, float(z @ sol))))

    # Also keep model-specific weighted Cauchy-Schwarz bound for completeness
    w_cs_bound = float(np.linalg.norm(w * sigma_l) * np.linalg.norm(z) / math.sqrt(var_g))
    return {
        "z_twas": z_twas,
        "p_twas": float(2.0 * stats.norm.sf(abs(z_twas))),
        "n_snps": int(len(w)),
        "var_g": var_g,
        "max_abs_z_snp": float(np.max(np.abs(z))),
        "exact_cs_attainable_bound": cs_bound,
        "exact_cauchy_schwarz_bound": w_cs_bound,
        "ridge_used": ridge,
        "R_corr": R_sym,
        "status": "OK",
    }


def run_dual_engine_spredixcan_for_gene(
    gene_sym: str,
    model: Dict[str, Any],
    gwas_lookup: Mapping[str, Dict[str, Any]],
) -> Dict[str, Any]:
    """Runs Reference S-PrediXcan AND native enter_twas.spredixcan side-by-side with parity audit."""
    snps = model["snps"]
    S_full = model["cov_matrix"]
    n_model = len(snps)

    matched_idx: List[int] = []
    aligned_z: List[float] = []
    aligned_w: List[float] = []
    n_palin = 0

    # Prepare native enter_twas inputs simultaneously
    et_model_snps = []
    et_gwas_map = {}
    cov_snp_ids = [s["varID"] for s in snps]

    for i, s in enumerate(snps):
        g_rec = gwas_lookup.get(s["rsid"]) or gwas_lookup.get(s["varID"])
        if g_rec is None:
            continue
        mea, moa = s["eff_allele"], s["ref_allele"]
        gea, goa = g_rec["ea"], g_rec["oa"]
        if is_palindromic(mea, moa):
            n_palin += 1
            continue
        if mea == gea and moa == goa:
            sign = 1.0
        elif mea == goa and moa == gea:
            sign = -1.0
        else:
            continue
        matched_idx.append(i)
        aligned_w.append(float(s["weight"]))
        aligned_z.append(float(g_rec["z"]) * sign)

    # Full model weights for enter_twas (so enter_twas handles its own matching & variance_coverage)
    try:
        from enter_twas.spredixcan import GWASSNP, ModelSNP, compute_spredixcan  # type: ignore
        for s in snps:
            et_model_snps.append(
                ModelSNP(snp_id=s["varID"], effect_allele=s["eff_allele"], other_allele=s["ref_allele"], weight=float(s["weight"]))
            )
            g_rec = gwas_lookup.get(s["rsid"]) or gwas_lookup.get(s["varID"])
            if g_rec is not None:
                et_gwas_map[s["varID"]] = GWASSNP(
                    snp_id=s["varID"], effect_allele=g_rec["ea"], other_allele=g_rec["oa"], z_score=float(g_rec["z"])
                )
        et_res = compute_spredixcan(
            gene_id=model["gene_id"],
            model=et_model_snps,
            gwas=et_gwas_map,
            covariance=S_full if model["cov_complete"] else None,
            covariance_snps=cov_snp_ids,
            weight_scale="RAW_DOSAGE",
            allele_policy="STRICT",
            missing_covariance="REFUSE",
            model_r2=model.get("pred_perf_r2"),
        )
        z_et = float(et_res.z_score) if isinstance(et_res.z_score, (int, float, np.floating)) and math.isfinite(float(et_res.z_score)) else None
        p_et = float(et_res.p_value) if isinstance(et_res.p_value, (int, float, np.floating)) and math.isfinite(float(et_res.p_value)) else None
        et_flags = list(et_res.flags)
        et_engine = "enter_twas.spredixcan.compute_spredixcan"
    except Exception as e:
        z_et, p_et = None, None
        et_flags = [f"ENTER_TWAS_ERR:{type(e).__name__}"]
        et_engine = "enter_twas_unavailable"

    if not matched_idx:
        return {
            "gene": gene_sym,
            "gene_id": model["gene_id"],
            "status": "NO_MATCHED_SNPS",
            "n_model_snps": n_model,
            "n_matched_snps": 0,
            "n_palin_dropped": n_palin,
            "weight_coverage": 0.0,
            "pred_perf_r2": model.get("pred_perf_r2"),
            "z_ref": None,
            "p_ref": None,
            "z_enter_twas": z_et,
            "p_enter_twas": p_et,
            "parity_delta": None,
            "max_abs_z_snp": None,
            "cs_attainable_bound": None,
            "et_engine": et_engine,
            "et_flags": et_flags,
        }

    S_sub = S_full[np.ix_(matched_idx, matched_idx)]
    ref = exact_spredixcan_z(np.array(aligned_w), np.array(aligned_z), S_sub, require_complete_cov=True)
    w_all_abs = float(np.sum(np.abs([s["weight"] for s in snps])))
    w_m_abs = float(np.sum(np.abs(aligned_w)))
    weight_cov = w_m_abs / max(w_all_abs, 1e-12)

    z_ref = float(ref["z_twas"]) if ref["status"] == "OK" else None
    p_ref = float(ref["p_twas"]) if ref["status"] == "OK" else None
    parity_delta = abs(z_ref - z_et) if (z_ref is not None and z_et is not None) else None

    return {
        "gene": gene_sym,
        "gene_id": model["gene_id"],
        "status": ref["status"],
        "n_model_snps": n_model,
        "n_matched_snps": len(matched_idx),
        "n_palin_dropped": n_palin,
        "weight_coverage": round(weight_cov, 4),
        "pred_perf_r2": model.get("pred_perf_r2"),
        "z_ref": z_ref,
        "p_ref": p_ref,
        "z_enter_twas": z_et,
        "p_enter_twas": p_et,
        "parity_delta": parity_delta,
        "max_abs_z_snp": ref.get("max_abs_z_snp"),
        "cs_attainable_bound": ref.get("exact_cs_attainable_bound"),
        "aligned_w": aligned_w,
        "aligned_z": aligned_z,
        "R_corr": ref.get("R_corr"),
        "ridge_used": ref.get("ridge_used", 0.0),
        "et_engine": et_engine,
        "et_flags": et_flags,
    }


def reconcile_published_claim(
    reported_z: float,
    res: Dict[str, Any],
) -> Dict[str, Any]:
    """Audits published TWAS Z (e.g. NMNAT2 Z=+8.03) via enter_twas.reconciliation (ENTER-SIS 4.0)."""
    if res["status"] != "OK" or res.get("R_corr") is None:
        return {
            "reported_z": reported_z,
            "reconstructed_z": res.get("z_ref"),
            "attainable_bound": res.get("cs_attainable_bound"),
            "max_single_snp_abs_z": res.get("max_abs_z_snp"),
            "weight_coverage": res.get("weight_coverage", 0.0),
            "outcome": "COVARIANCE_UNAVAILABLE" if res["status"] == "FAIL_INCOMPLETE_COVARIANCE" else "NOT_COMPARABLE",
            "detail": f"Upstream TWAS status={res['status']}",
        }
    try:
        from enter_twas.reconciliation import reconcile_twas_statistic  # type: ignore

        rec = reconcile_twas_statistic(
            reported_z=reported_z,
            weights=res["aligned_w"],
            z_snps=res["aligned_z"],
            R=res["R_corr"],
            model_identity_verified=True,
            weight_coverage=float(res["weight_coverage"]),
            ridge=float(res.get("ridge_used", 0.0)),
        )
        return rec.to_dict()
    except Exception:
        bound = res.get("cs_attainable_bound")
        z_rec = res.get("z_ref")
        if res["weight_coverage"] < 1.0 - 1e-6:
            oc = "INCOMPLETE_WEIGHT_COVERAGE"
        elif res["n_matched_snps"] == 1 and abs(abs(reported_z) - abs(res["aligned_z"][0])) > 1e-3:
            oc = "SINGLE_SNP_INCONSISTENCY"
        elif bound is not None and abs(reported_z) <= bound + 1e-6:
            oc = "MULTISNP_ATTAINABLE"
        else:
            oc = "NUMERICAL_DISCREPANCY"
        return {
            "reported_z": reported_z,
            "reconstructed_z": z_rec,
            "attainable_bound": bound,
            "max_single_snp_abs_z": res.get("max_abs_z_snp"),
            "weight_coverage": res["weight_coverage"],
            "outcome": oc,
            "detail": f"Fallback reconciliation (n_matched={res['n_matched_snps']}/{res['n_model_snps']})",
        }


# ==============================================================================
# 6. LIVE CIS-COLOCALIZATION AUDIT (WAKEFIELD COLOC.ABF ON EBI eQTL CATALOGUE)
# ==============================================================================
def wakefield_coloc_abf(
    b1: np.ndarray, se1: np.ndarray,
    b2: np.ndarray, se2: np.ndarray,
    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5,
    W1: float = 0.04, W2: float = 0.04,
) -> Dict[str, float]:
    """Exact Wakefield (2009) / Giambartolomei (2014) coloc.abf posterior probabilities."""
    v1 = np.square(np.maximum(se1, 1e-12))
    v2 = np.square(np.maximum(se2, 1e-12))
    r1 = W1 / (W1 + v1)
    r2 = W2 / (W2 + v2)
    z1 = b1 / np.sqrt(v1)
    z2 = b2 / np.sqrt(v2)
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * np.square(z1))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * np.square(z2))
    lsum = l1 + l2
    lh0 = 0.0
    lh1 = math.log(p1) + float(logsumexp(l1))
    lh2 = math.log(p2) + float(logsumexp(l2))
    # H3: distinct causal variants (exclude i==j)
    l1_tot = float(logsumexp(l1))
    l2_tot = float(logsumexp(l2))
    l_all = l1_tot + l2_tot
    l_diag = float(logsumexp(lsum))
    if l_all > l_diag:
        lh3 = math.log(p1) + math.log(p2) + l_all + math.log1p(-math.exp(l_diag - l_all))
    else:
        lh3 = -1e9
    lh4 = math.log(p12) + l_diag
    all_lh = np.array([lh0, lh1, lh2, lh3, lh4])
    pp = np.exp(all_lh - float(logsumexp(all_lh)))
    return {
        "n_snps": int(len(b1)),
        "PP.H0": float(pp[0]),
        "PP.H1": float(pp[1]),
        "PP.H2": float(pp[2]),
        "PP.H3": float(pp[3]),
        "PP.H4": float(pp[4]),
    }


def fetch_eqtl_catalogue_gene_associations(
    qtd_id: str,
    ensg_bare: str,
    cache_dir: Path,
) -> pd.DataFrame:
    """Fetches cis-eQTL associations for a single gene from EBI eQTL Catalogue REST v2 with local caching."""
    cpath = cache_dir / f"eqtlcat_{qtd_id}_{ensg_bare}.csv.gz"
    if cpath.exists() and cpath.stat().st_size > 100:
        try:
            return pd.read_csv(cpath)
        except Exception:
            pass
    url = f"https://www.ebi.ac.uk/eqtl/api/v2/datasets/{qtd_id}/associations?gene_id={ensg_bare}&size=1000"
    try:
        r = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=30)
        if r.status_code == 410:
            # A06: EMBL-EBI eQTL Catalogue REST API v2 retired (HTTP 410) -> typed missingness
            return pd.DataFrame(attrs={"bot_miss": "BOT_MISS_QTL_API_RETIRED", "http_status": 410})
        if r.status_code != 200:
            return pd.DataFrame()
        rows = r.json()
        if not isinstance(rows, list) or not rows:
            return pd.DataFrame()
        df = pd.DataFrame(rows)
        keep_cols = [c for c in ("rsid", "chromosome", "position", "ref", "alt", "beta", "se", "pvalue", "maf") if c in df.columns]
        df = df[keep_cols].dropna(subset=["rsid", "beta", "se"])
        if not df.empty:
            df.to_csv(cpath, index=False, compression="gzip")
        return df
    except Exception:
        return pd.DataFrame()


def run_primary_nad_coloc_audit(
    twas_df: pd.DataFrame,
    gwas_assets: Mapping[str, Dict[str, Any]],
    cache_dir: Path,
    enabled: bool = RUN_LIVE_EQTL_COLOC,
) -> pd.DataFrame:
    """Runs cis-coloc (coloc.abf) for primary NAD+ genes across Brain BA9, Aorta, Blood, and Liver."""
    if not enabled or twas_df.empty:
        return pd.DataFrame()
    primary_gwas = "Timmers_Lifespan" if gwas_assets.get("Timmers_Lifespan", {}).get("path") else next(
        (k for k, v in gwas_assets.items() if v.get("path")), None
    )
    if primary_gwas is None:
        return pd.DataFrame()

    # Collect unique (gene, gene_id, tissue) for primary genes in EQTL_COLOC_TISSUES
    sub = twas_df[
        (twas_df["gene"].isin(PRIMARY_NAD_GENES))
        & (twas_df["tissue"].isin(EQTL_COLOC_TISSUES.keys()))
        & (twas_df["gwas"] == primary_gwas)
    ].drop_duplicates(subset=["gene", "tissue"])

    if sub.empty:
        return pd.DataFrame()

    # Fetch eQTL tables first, then do ONE single-pass scan of primary GWAS for all eQTL rsIDs
    eqtl_tables: Dict[Tuple[str, str], pd.DataFrame] = {}
    all_rs: set[str] = set()
    for rec in sub.to_dict("records"):
        gene = rec["gene"]
        ensg_bare = str(rec["gene_id"]).split(".")[0]
        tissue = rec["tissue"]
        qtd = EQTL_COLOC_TISSUES[tissue]
        edf = fetch_eqtl_catalogue_gene_associations(qtd, ensg_bare, cache_dir)
        if not edf.empty:
            eqtl_tables[(gene, tissue)] = edf
            all_rs.update(edf["rsid"].astype(str).tolist())

    if not all_rs:
        return pd.DataFrame()

    gwas_map = extract_gwas_snps_for_targets(
        Path(gwas_assets[primary_gwas]["path"]),
        target_rsids=all_rs,
        target_varids_b38=set(),
        polarity=float(gwas_assets[primary_gwas]["polarity"]),
    )

    coloc_rows: List[Dict[str, Any]] = []
    for rec in sub.to_dict("records"):
        gene, tissue = rec["gene"], rec["tissue"]
        qtd = EQTL_COLOC_TISSUES[tissue]
        edf = eqtl_tables.get((gene, tissue))
        if edf is None or edf.empty:
            coloc_rows.append({
                "gene": gene, "tissue": tissue, "qtd": qtd, "gwas": primary_gwas,
                "twas_z": rec.get("z_ref"), "n_snps": 0, "PP.H3": None, "PP.H4": None,
                "status": "EQTL_API_EMPTY_OR_UNREACHABLE",
            })
            continue
        b1, se1, b2, se2 = [], [], [], []
        for er in edf.to_dict("records"):
            gr = gwas_map.get(str(er["rsid"]))
            if gr is None or gr.get("beta") is None or gr.get("se") is None:
                continue
            ea_e, oa_e = str(er.get("alt", "")).upper(), str(er.get("ref", "")).upper()
            ea_g, oa_g = gr["ea"], gr["oa"]
            if ea_e == ea_g and oa_e == oa_g:
                sgn = 1.0
            elif ea_e == oa_g and oa_e == ea_g:
                sgn = -1.0
            else:
                continue
            b1.append(float(gr["beta"]))
            se1.append(float(gr["se"]))
            b2.append(float(er["beta"]) * sgn)
            se2.append(float(er["se"]))
        if len(b1) < 10:
            coloc_rows.append({
                "gene": gene, "tissue": tissue, "qtd": qtd, "gwas": primary_gwas,
                "twas_z": rec.get("z_ref"), "n_snps": len(b1), "PP.H3": None, "PP.H4": None,
                "status": "INSUFFICIENT_OVERLAP_SNPS",
            })
            continue
        cp = wakefield_coloc_abf(np.array(b1), np.array(se1), np.array(b2), np.array(se2))
        if cp["PP.H4"] >= 0.80:
            st = "COLOCALIZED_CIS_MEDIATION"
        elif cp["PP.H3"] >= 0.50:
            st = "LD_SEPARATION_DISTINCT_SIGNALS"
        elif rec.get("p_ref") is not None and float(rec["p_ref"]) < 0.05 and cp["PP.H4"] < 0.20:
            st = "ASSOCIATION_WITHOUT_COLOCALIZATION"
        else:
            st = "NULL_NO_COLOC"
        coloc_rows.append({
            "gene": gene, "tissue": tissue, "qtd": qtd, "gwas": primary_gwas,
            "twas_z": rec.get("z_ref"), "n_snps": cp["n_snps"],
            "PP.H3": round(cp["PP.H3"], 4), "PP.H4": round(cp["PP.H4"], 4), "status": st,
        })
    return pd.DataFrame(coloc_rows)


# ==============================================================================
# 7. CALIBRATION & NEGATIVE CONTROLS (DX1-DX5) + DECISION STATE
# ==============================================================================
def bh_fdr_preserve_denom(pvals: Sequence[float], m_registered: int) -> List[float]:
    p = np.asarray(pvals, dtype=np.float64)
    if p.size == 0:
        return []
    m = max(int(m_registered), int(p.size))
    order = np.argsort(p)
    adj = np.empty_like(p)
    running = 1.0
    for rank in range(p.size - 1, -1, -1):
        idx = order[rank]
        val = min(1.0, p[idx] * m / (rank + 1))
        running = min(running, val)
        adj[idx] = running
    return adj.tolist()


def run_calibration_controls_083EvC(
    twas_df: pd.DataFrame,
    staged_models: Dict[str, Dict[str, Dict[str, Any]]],
) -> Dict[str, Dict[str, Any]]:
    dx: Dict[str, Dict[str, Any]] = {}

    # DX1: Multi-SNP attainable bound proves |Z_TWAS| can exceed max|z_j| while obeying sqrt(z^T R^{-1} z)
    w = np.array([1.0, 1.0])
    z = np.array([4.0, 4.0])
    S = np.eye(2)
    r1 = exact_spredixcan_z(w, z, S)
    dx1_ok = (r1["z_twas"] > 4.0) and (abs(r1["z_twas"] - r1["exact_cs_attainable_bound"]) < 1e-6)
    dx["DX1_MultiSNP_Attainable_Bound"] = {
        "status": "CLEAN" if dx1_ok else "FAIL",
        "z_twas": round(r1["z_twas"], 4),
        "max_single_snp_z": 4.0,
        "exact_cs_bound": round(r1["exact_cs_attainable_bound"], 4),
    }

    # DX2: Incomplete covariance MUST refuse (no silent zero-fill)
    S_bad = np.array([[1.0, np.nan], [np.nan, 1.0]])
    r2 = exact_spredixcan_z(w, z, S_bad, require_complete_cov=True)
    dx["DX2_Incomplete_Covariance_Refusal"] = {
        "status": "CLEAN" if r2["status"] == "FAIL_INCOMPLETE_COVARIANCE" else "FAIL",
        "observed_status": r2["status"],
    }

    # DX3: Dual-engine parity audit (Reference Barbeira-2018 vs native enter_twas.spredixcan)
    if not twas_df.empty and "parity_delta" in twas_df.columns and twas_df["parity_delta"].notna().any():
        max_d = float(twas_df["parity_delta"].dropna().max())
        n_par = int(twas_df["parity_delta"].notna().sum())
        dx["DX3_DualEngine_Parity_Audit"] = {
            "status": "CLEAN" if max_d < 1e-5 else "WARNING_PARITY_DRIFT",
            "n_models_compared": n_par,
            "max_abs_delta_z": round(max_d, 8),
        }
    else:
        dx["DX3_DualEngine_Parity_Audit"] = {"status": "NOT_EVALUABLE", "n_models_compared": 0}

    # DX4: 5x Rademacher sign-flipped null TWAS calibration on real MASHR models
    null_ps: List[float] = []
    sample_models = [
        m for tmap in staged_models.values() for m in tmap.values()
        if m["cov_complete"] and m["n_model_snps"] >= 1
    ][:12]
    if sample_models:
        rng = np.random.default_rng(2026)
        for m in sample_models:
            w_m = np.array([s["weight"] for s in m["snps"]], dtype=np.float64)
            S_m = m["cov_matrix"]
            for _ in range(5):
                z_null = rng.normal(0.0, 1.0, size=len(w_m))
                rn = exact_spredixcan_z(w_m, z_null, S_m)
                if rn["status"] == "OK":
                    null_ps.append(float(rn["p_twas"]))
    if null_ps:
        fpr = float(np.mean([p < 0.05 for p in null_ps]))
        dx["DX4_Null_TWAS_Calibration"] = {
            "status": "CLEAN" if fpr <= 0.15 else "WARNING_NULL_INFLATION",
            "n_null_tests": len(null_ps),
            "median_null_p": round(float(np.median(null_ps)), 4),
            "fpr_at_005": round(fpr, 4),
        }
    else:
        dx["DX4_Null_TWAS_Calibration"] = {"status": "NOT_EVALUABLE"}

    # DX5: Single-SNP inconsistency detector (1-SNP |z|=3.5 vs reported Z=+8.03)
    rec_1 = reconcile_published_claim(
        8.03,
        {
            "status": "OK",
            "n_model_snps": 1,
            "n_matched_snps": 1,
            "weight_coverage": 1.0,
            "z_ref": 3.5,
            "max_abs_z_snp": 3.5,
            "cs_attainable_bound": 3.5,
            "aligned_w": [0.4],
            "aligned_z": [3.5],
            "R_corr": np.array([[1.0]]),
            "ridge_used": 0.0,
        },
    )
    dx["DX5_SingleSNP_Inconsistency_Guard"] = {
        "status": "CLEAN" if rec_1.get("outcome") == "SINGLE_SNP_INCONSISTENCY" else "FAIL",
        "outcome": rec_1.get("outcome"),
    }
    return dx


def classify_083EvC_verdict(
    mashr_exists: bool,
    twas_df: pd.DataFrame,
    reconcil_rows: Sequence[Dict[str, Any]],
    coloc_df: pd.DataFrame,
) -> str:
    if not mashr_exists or twas_df.empty:
        return "MODEL_MISMATCH_PREVENTS_EXACT_REPRODUCTION"

    ok_prim = twas_df[(twas_df["family"] == "PRIMARY") & (twas_df["status"] == "OK")]
    if ok_prim.empty:
        return "MODEL_MISMATCH_PREVENTS_EXACT_REPRODUCTION"

    # v3.0 fix (Sec 6.3): require matched Brain_Frontal_Cortex_BA9 + Timmers_Lifespan + Z>=6.4
    nmnat2 = ok_prim[
        (ok_prim["gene"] == "NMNAT2")
        & (ok_prim["tissue"].astype(str).str.contains("Frontal_Cortex", case=False, na=False))
        & (ok_prim["gwas"].astype(str).str.contains("Timmers", case=False, na=False))
    ]
    if not nmnat2.empty and (nmnat2["z_ref"].fillna(0.0) >= 6.4).any():
        return "EXACT_REFERENCE_REPRODUCTION"

    any_coloc = (not coloc_df.empty) and (coloc_df["PP.H4"].fillna(0.0) >= 0.80).any()
    any_fdr_sig = (pd.to_numeric(ok_prim["fdr"], errors="coerce").fillna(1.0) < 0.05).any()
    if any_fdr_sig and not any_coloc:
        return "ASSOCIATION_WITHOUT_COLOCALIZATION"
    if any_fdr_sig and any_coloc:
        return "ORIGINAL_TWAS_ATTENUATED"
    return "NO_ROBUST_CIS_MEDIATION_EVIDENCE"


# ==============================================================================
# 8. VERY DETAILED AUDIT-GRADE SUMMARY TXT WRITER
# ==============================================================================
def _fmt(v: Any, digits: int = 4) -> str:
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "NA"
    if isinstance(v, float):
        if abs(v) > 0 and abs(v) < 1e-3:
            return f"{v:.3e}"
        return f"{v:.{digits}f}"
    return str(v)


def write_detailed_summary_txt(
    out_path: Path,
    verdict: str,
    env_status: Dict[str, Any],
    ledgers: Dict[str, str],
    dx_controls: Dict[str, Dict[str, Any]],
    mashr_tar: Path,
    metaxcan_present: bool,
    gwas_assets: Dict[str, Dict[str, Any]],
    staged_tissues: Dict[str, Dict[str, Optional[Path]]],
    twas_df: pd.DataFrame,
    reconcil_rows: Sequence[Dict[str, Any]],
    coloc_df: pd.DataFrame,
    ut: Dict[str, Any],
    runtime_sec: float,
) -> str:
    lines: List[str] = []
    sep = "=" * 98
    subsep = "-" * 98

    lines.append(sep)
    lines.append(f"STUDY {STUDY_ID} ({STUDY_VERSION}; Roadmap {ROADMAP_ORIGIN})")
    lines.append("Reference-Software Reconciliation of NAD+ Salvage TWAS, Genetic Colocalization")
    lines.append("and Tissue-Specific Molecular Mediation in Human Longevity")
    lines.append(sep)
    lines.append(f"Timestamp (UTC)      : {datetime.now(timezone.utc).isoformat().replace('+00:00', 'Z')}")
    lines.append(f"Decision State       : {verdict}")
    lines.append(f"Execution Engine     : Dual-Engine Pure-Python (Ref Barbeira-2018 + enter_twas.spredixcan)")
    lines.append(f"Packages Verified    : enter_genomics={env_status['enter_genomics']} | enter_twas={env_status['enter_twas']} ({env_status['enter_twas_version']}) | enter_coloc={env_status['enter_coloc']}")
    lines.append(f"PredictDB Archive    : {mashr_tar} (exists={mashr_tar.exists()}) | External MetaXcan CLI={metaxcan_present}")
    lines.append(f"Governance Invariants: BAR_INCREMENT={BAR_INCREMENT} | PUBLIC_DATA_ONLY={PUBLIC_DATA_ONLY} | missing_covariance=REFUSE")
    lines.append(f"Unit Tests           : {ut['passed']}/{ut['total']} ({ut['status']}) | Runtime: {runtime_sec:.2f} s")
    lines.append("")

    # 1. 12 Fail-Closed Ledgers
    lines.append("1. FAIL-CLOSED 12-LEDGER AUDIT TRUTH TABLE")
    lines.append(subsep)
    n_pass = sum(1 for v in ledgers.values() if v == "PASS")
    lines.append(f"Summary: {n_pass}/12 PASS")
    ldesc = {
        "L1": "Scope, 5 primary + 11 expanded NAD+ gene registry",
        "L2": "PredictDB mashr_eqtl.tar & Z_GWAS SHA-256 provenance",
        "L3": "Strict missing_covariance=REFUSE (zero silent zero-fill)",
        "L4": "varID (b38) covariance keying & strict palindrome exclusion",
        "L5": "Primary 5-gene NAD+ salvage TWAS (BH-FDR denominator preserved)",
        "L6": "Dual-engine bit-level parity (Ref Barbeira-2018 vs enter_twas)",
        "L7": "Exact Cauchy-Schwarz attainable bound sqrt(z^T R^-1 z) audit",
        "L8": "Internal unit tests (8/8 algebraic, covariance & reconciliation checks)",
        "L9": "Published NMNAT2 Z=+8.03 formal reconciliation (ENTER-SIS 4.0)",
        "L10": "Expanded 11-gene NAD+ pathway TWAS (separate BH-FDR family)",
        "L11": "Cis-colocalization audit (Wakefield coloc.abf) & DX1-DX5 controls",
        "L12": "Audit-grade summary & manifest handoff integrity",
    }
    for k in [f"L{i}" for i in range(1, 13)]:
        lines.append(f"  {k:<4} | {ledgers.get(k, 'NA'):<14} | {ldesc[k]}")
    lines.append("")

    # 2. Calibration Controls
    lines.append("2. CALIBRATION & NEGATIVE-CONTROL SUITE (DX1-DX5)")
    lines.append(subsep)
    for k, v in dx_controls.items():
        st = v.get("status", "NA")
        det = ", ".join(f"{dk}={dv}" for dk, dv in v.items() if dk != "status")
        lines.append(f"  {k:<36} | {st:<20} | {det}")
    lines.append("")

    # 3. Asset Inventory
    lines.append("3. PREDICTDB MASHR TISSUES & LONGEVITY GWAS INVENTORY")
    lines.append(subsep)
    staged_ok = [t for t, d in staged_tissues.items() if d["db"] and d["cov"]]
    lines.append(f"  MASHR Tissues Staged ({len(staged_ok)}/{len(TARGET_MASHR_TISSUES)}): {', '.join(staged_ok) or 'NONE'}")
    for gn, gi in gwas_assets.items():
        fn = Path(gi["path"]).name if gi.get("path") else "-"
        lines.append(f"  GWAS {gn:<20} | {gi['status']:<18} | build={gi['build']} | pol={gi['polarity']:+.1f} | {fn}")
    lines.append("")

    # 4. Primary 5-Gene NAD+ Salvage TWAS Table
    lines.append("4. PRIMARY 5-GENE NAD+ SALVAGE TWAS (NMNAT2, NAMPT, PNP, ENPP1, NADSYN1)")
    lines.append(subsep)
    prim_df = twas_df[twas_df["family"] == "PRIMARY"] if not twas_df.empty else pd.DataFrame()
    if not prim_df.empty:
        lines.append(
            f"  {'Gene':<9} {'Tissue':<25} {'GWAS':<17} {'M/Tot':>6} {'Cov%':>5} "
            f"{'Z_Ref':>8} {'Z_ET':>8} {'Delta':>9} {'P_Ref':>10} {'FDR':>9} {'Max|z|':>7} {'CS_Bnd':>7}"
        )
        for r in prim_df.sort_values(["gene", "p_ref"], na_position="last").to_dict("records"):
            mt = f"{int(r['n_matched_snps'])}/{int(r['n_model_snps'])}"
            covp = f"{100.0 * float(r['weight_coverage']):.0f}%"
            lines.append(
                f"  {r['gene']:<9} {r['tissue'][:25]:<25} {r['gwas'][:17]:<17} {mt:>6} {covp:>5} "
                f"{_fmt(r['z_ref'], 3):>8} {_fmt(r['z_enter_twas'], 3):>8} {_fmt(r['parity_delta'], 2):>9} "
                f"{_fmt(r['p_ref'], 3):>10} {_fmt(r['fdr'], 3):>9} "
                f"{_fmt(r['max_abs_z_snp'], 2):>7} {_fmt(r['cs_attainable_bound'], 2):>7}"
            )
    else:
        lines.append("  [No primary MASHR TWAS models evaluated]")
    lines.append("")

    # 5. Formal NMNAT2 Z = +8.03 Reconciliation Audit
    lines.append("5. FORMAL RECONCILIATION OF PUBLISHED NMNAT2 Z = +8.03 (ENTER-SIS 4.0 SECTION 4.2)")
    lines.append(subsep)
    if reconcil_rows:
        lines.append(
            f"  {'Gene':<8} {'Tissue':<25} {'GWAS':<17} {'RepZ':>6} {'RecZ':>7} "
            f"{'Max|z|':>7} {'CS_Bnd':>7} {'WCov':>6} Outcome"
        )
        for rr in reconcil_rows:
            lines.append(
                f"  {rr['gene']:<8} {rr['tissue'][:25]:<25} {rr['gwas'][:17]:<17} "
                f"{_fmt(rr['reported_z'], 2):>6} {_fmt(rr['reconstructed_z'], 3):>7} "
                f"{_fmt(rr['max_single_snp_abs_z'], 2):>7} {_fmt(rr['attainable_bound'], 2):>7} "
                f"{_fmt(rr['weight_coverage'], 2):>6} {rr['outcome']}"
            )
    else:
        lines.append("  [No NMNAT2 MASHR models available to reconcile]")
    lines.append("")

    # 6. Expanded 11-Gene NAD+ Pathway TWAS (Top 25 by |Z| + summary)
    lines.append("6. EXPANDED 11-GENE NAD+ PATHWAY TWAS (NMNAT1/3, NMRK1/2, QPRT, NAPRT, CD38, PARP1, SIRT1/3, SARM1)")
    lines.append(subsep)
    exp_df = twas_df[twas_df["family"] == "EXPANDED"] if not twas_df.empty else pd.DataFrame()
    if not exp_df.empty:
        n_ok = int((exp_df["status"] == "OK").sum())
        n_sig = int((pd.to_numeric(exp_df["fdr"], errors="coerce").fillna(1.0) < 0.05).sum())
        lines.append(f"  Evaluated Models: {n_ok}/{len(exp_df)} OK | BH-FDR < 0.05 hits: {n_sig} (showing top 25 by P):")
        lines.append(
            f"  {'Gene':<9} {'Tissue':<25} {'GWAS':<17} {'M/Tot':>6} {'Z_Ref':>8} {'P_Ref':>10} {'FDR':>9} {'CS_Bnd':>7}"
        )
        for r in exp_df.sort_values("p_ref", na_position="last").head(25).to_dict("records"):
            mt = f"{int(r['n_matched_snps'])}/{int(r['n_model_snps'])}"
            lines.append(
                f"  {r['gene']:<9} {r['tissue'][:25]:<25} {r['gwas'][:17]:<17} {mt:>6} "
                f"{_fmt(r['z_ref'], 3):>8} {_fmt(r['p_ref'], 3):>10} {_fmt(r['fdr'], 3):>9} "
                f"{_fmt(r['cs_attainable_bound'], 2):>7}"
            )
    else:
        lines.append("  [No expanded NAD+ MASHR TWAS models evaluated]")
    lines.append("")

    # 7. Cis-Colocalization & Molecular Mediation Audit
    lines.append("7. CIS-COLOCALIZATION & MOLECULAR MEDIATION AUDIT (WAKEFIELD COLOC.ABF)")
    lines.append(subsep)
    if not coloc_df.empty:
        lines.append(f"  {'Gene':<9} {'Tissue':<25} {'QTD':<10} {'TWAS_Z':>8} {'SNPs':>5} {'PP.H3':>7} {'PP.H4':>7} Status")
        for r in coloc_df.to_dict("records"):
            lines.append(
                f"  {r['gene']:<9} {r['tissue'][:25]:<25} {r['qtd']:<10} "
                f"{_fmt(r['twas_z'], 3):>8} {int(r['n_snps']):>5} "
                f"{_fmt(r['PP.H3'], 4):>7} {_fmt(r['PP.H4'], 4):>7} {r['status']}"
            )
    else:
        lines.append("  [Cis-colocalization skipped or no matching eQTL Catalogue records]")
    lines.append("")

    # 8. Cross-Study Note
    lines.append("8. CROSS-STUDY RECONCILIATION NOTE (083DvA -> 083EvC)")
    lines.append(subsep)
    lines.append(
        "  - Corrects the invalid single-SNP ceiling from 083DvA by replacing max_j|z_j| with the exact "
        "covariance-aware Cauchy-Schwarz attainable bound sqrt(z^T R^{-1} z) (ENTER-SIS 4.0 Section 4.2)."
    )
    lines.append(
        "  - Audits bit-level parity between Reference Barbeira-2018 S-PrediXcan and enter_twas.spredixcan "
        "on genuine GTEx v8 MASHR PredictDB models with strict varID covariance completeness."
    )
    lines.append(sep)

    text = "\n".join(lines) + "\n"
    out_path.write_text(text, encoding="utf-8")
    return text


# ==============================================================================
# 9. UNIT TESTS (8/8 DETERMINISTIC SELF-TESTS)
# ==============================================================================
def run_unit_tests_083EvC_v2() -> Dict[str, Any]:
    # T1: Multi-SNP counterexample proving |Z_TWAS| can exceed max|z_j| while <= sqrt(z^T R^{-1} z)
    w = np.array([1.0, 1.0])
    z = np.array([4.0, 4.0])
    S = np.eye(2)
    res = exact_spredixcan_z(w, z, S)
    _check_cond(abs(res["z_twas"] - (8.0 / math.sqrt(2.0))) < 1e-9, "Check failed: abs(res['z_twas'] - (8.0 / math.sqrt(2.0))) < 1e-9")
    _check_cond(res["z_twas"] > float(np.max(np.abs(z))), "Check failed: res['z_twas'] > float(np.max(np.abs(z)))")
    _check_cond(abs(res["z_twas"]) <= res["exact_cs_attainable_bound"] + 1e-9, "Check failed: abs(res['z_twas']) <= res['exact_cs_attainable_bound'] + 1e-9")

    # T2: Incomplete covariance must fail closed (no silent zero-fill)
    S_bad = np.array([[1.0, np.nan], [np.nan, 1.0]])
    res_bad = exact_spredixcan_z(w, z, S_bad, require_complete_cov=True)
    _check_cond(res_bad["status"] == "FAIL_INCOMPLETE_COVARIANCE", "Check failed: res_bad['status'] == 'FAIL_INCOMPLETE_COVARIANCE'")

    # T3: Correlated 2-SNP covariance shrinks Z_TWAS vs independent SNPs
    S_corr = np.array([[1.0, 0.8], [0.8, 1.0]])
    res_corr = exact_spredixcan_z(w, z, S_corr)
    _check_cond(res_corr["z_twas"] < res["z_twas"], "Check failed: res_corr['z_twas'] < res['z_twas']")

    # T4: Single-SNP model reduces exactly to sign(w)*z
    res_1 = exact_spredixcan_z(np.array([-0.35]), np.array([3.2]), np.array([[0.25]]))
    _check_cond(abs(res_1["z_twas"] - (-3.2)) < 1e-9, "Check failed: abs(res_1['z_twas'] - (-3.2)) < 1e-9")

    # T5: Wakefield coloc.abf recovers high PP.H4 on identical peaks and high PP.H3 on separated peaks
    b_a = np.array([0.5, 0.0, 0.0, 0.0, 0.0])
    b_b = np.array([0.0, 0.0, 0.0, 0.0, 0.5])
    se = np.full(5, 0.05)
    c_shared = wakefield_coloc_abf(b_a, se, b_a, se)
    c_sep = wakefield_coloc_abf(b_a, se, b_b, se)
    _check_cond(c_shared["PP.H4"] > 0.90 and c_sep["PP.H3"] > 0.90, "Check failed: c_shared['PP.H4'] > 0.90 and c_sep['PP.H3'] > 0.90")

    # T6: BH-FDR preserves registered denominator
    fdrs = bh_fdr_preserve_denom([0.01, 0.02], m_registered=5)
    _check_cond(abs(fdrs[0] - 0.05) < 1e-9 and abs(fdrs[1] - 0.05) < 1e-9, "Check failed: abs(fdrs[0] - 0.05) < 1e-9 and abs(fdrs[1] - 0.05) < 1e-9")

    # T7: Zenin Healthspan polarity flip (-1.0)
    _check_cond(LONGEVITY_GWAS_SPECS["Zenin_Healthspan"]["polarity"] == -1.0, "Check failed: LONGEVITY_GWAS_SPECS['Zenin_Healthspan']['polarity'] == -1.0")

    # T8: to_json_safe handles Enum, Path, NaN
    class _E(enum.Enum):
        OK = "ok"
    js = _enter_json_dumps(to_json_safe({"e": _E.OK, "p": Path("/tmp"), "x": float("nan")}))
    _check_cond('"ok"' in js and "null" in js, "Check failed: ''ok'' in js and 'null' in js")

    return {"passed": 8, "total": 8, "status": "PASS"}


# ==============================================================================
# 10. MAIN ENTRYPOINT
# ==============================================================================
def run_083EvC_v2(
    auto_install_enter: bool = AUTO_BOOTSTRAP_ENTER_GENOMICS,
    run_live_coloc: bool = RUN_LIVE_EQTL_COLOC,
) -> Dict[str, Any]:
    t0 = time.time()
    core = load_notebook_core()
    raw_paths = core.resolve_program_paths(STUDY_ID)
    paths = normalize_program_paths(raw_paths, STUDY_ID)
    results_dir = paths["results"]

    print(f"[{STUDY_ID} {STUDY_VERSION}] Starting pure-Python ENTER-TWAS reconciliation | Results: {results_dir}")
    env_status = bootstrap_enter_genomics(auto_install=auto_install_enter)
    ut = run_unit_tests_083EvC_v2()
    print(
        f"[{STUDY_ID}] UnitTests={ut['passed']}/{ut['total']} | "
        f"enter_genomics={env_status['enter_genomics']} | "
        f"enter_twas={env_status['enter_twas']} ({env_status['enter_twas_version']})"
    )

    mashr_tar = paths["z_twas"] / "mashr_eqtl.tar"
    metaxcan_dir = paths["program_root"] / "083E_reference_parity" / "MetaXcan"
    metaxcan_present = metaxcan_dir.exists()
    gwas_assets = locate_longevity_gwas(paths)
    avail_gwas = [k for k, v in gwas_assets.items() if v["path"] is not None]
    print(f"[{STUDY_ID}] mashr_eqtl.tar={mashr_tar.exists()} | MetaXcan={metaxcan_present} | Longevity GWAS={avail_gwas}")

    # Stage target GTEx v8 MASHR tissues from mashr_eqtl.tar
    stage_dir = Path("/tmp") / f"{STUDY_ID}_mashr_stage"
    staged_tissues = stage_mashr_tissue_files(mashr_tar, TARGET_MASHR_TISSUES, stage_dir)

    # Load all 16 NAD+ gene models across all staged tissues
    staged_models: Dict[str, Dict[str, Dict[str, Any]]] = {}
    all_target_rsids: set[str] = set()
    all_target_varids: set[str] = set()
    for tissue, fdict in staged_tissues.items():
        if fdict["db"] and fdict["cov"]:
            m_map = load_predictdb_models_and_cov(fdict["db"], fdict["cov"], ALL_NAD_GENES)
            staged_models[tissue] = m_map
            for m in m_map.values():
                for s in m["snps"]:
                    all_target_rsids.add(s["rsid"])
                    all_target_varids.add(s["varID"])
    print(
        f"[{STUDY_ID}] Loaded MASHR models across {len(staged_models)} tissues | "
        f"unique model SNPs={len(all_target_rsids)} (varIDs={len(all_target_varids)})"
    )

    # Single-pass extraction of model SNPs from each available longevity GWAS
    gwas_snps_by_trait: Dict[str, Dict[str, Dict[str, Any]]] = {}
    for gname in avail_gwas:
        gi = gwas_assets[gname]
        gwas_snps_by_trait[gname] = extract_gwas_snps_for_targets(
            Path(gi["path"]),
            target_rsids=all_target_rsids,
            target_varids_b38=all_target_varids,
            polarity=float(gi["polarity"]),
        )
        print(f"[{STUDY_ID}] GWAS {gname}: matched {len(gwas_snps_by_trait[gname])} model SNP keys")

    # Run dual-engine S-PrediXcan across (gene x tissue x longevity GWAS)
    twas_rows: List[Dict[str, Any]] = []
    reconcil_rows: List[Dict[str, Any]] = []

    for tissue, m_map in staged_models.items():
        for gene_sym, model in m_map.items():
            family = "PRIMARY" if gene_sym in PRIMARY_NAD_GENES else "EXPANDED"
            for gname in avail_gwas:
                res = run_dual_engine_spredixcan_for_gene(gene_sym, model, gwas_snps_by_trait[gname])
                row_clean = {
                    k: v for k, v in res.items() if k not in ("aligned_w", "aligned_z", "R_corr")
                }
                row_clean["tissue"] = tissue
                row_clean["gwas"] = gname
                row_clean["family"] = family
                row_clean["fdr"] = np.nan
                twas_rows.append(row_clean)

                if gene_sym in PUBLISHED_CLAIMS:
                    rec = reconcile_published_claim(PUBLISHED_CLAIMS[gene_sym], res)
                    reconcil_rows.append({
                        "gene": gene_sym,
                        "tissue": tissue,
                        "gwas": gname,
                        **rec,
                    })

    twas_df = pd.DataFrame(twas_rows)
    if not twas_df.empty:
        # Separate BH-FDR for PRIMARY (preserving full evaluated denominator) vs EXPANDED
        for fam in ("PRIMARY", "EXPANDED"):
            mask = (twas_df["family"] == fam) & (twas_df["status"] == "OK") & twas_df["p_ref"].notna()
            n_tot_fam = int((twas_df["family"] == fam).sum())
            if mask.any():
                twas_df.loc[mask, "fdr"] = bh_fdr_preserve_denom(
                    twas_df.loc[mask, "p_ref"].tolist(), m_registered=n_tot_fam
                )
        twas_df.to_csv(results_dir / f"{STUDY_ID}_v2_twas_dual_engine.csv", index=False)

    if reconcil_rows:
        pd.DataFrame(reconcil_rows).to_csv(results_dir / f"{STUDY_ID}_v2_nmnat2_reconciliation.csv", index=False)

    # Cis-colocalization audit for primary NAD+ salvage genes
    coloc_df = run_primary_nad_coloc_audit(twas_df, gwas_assets, paths["cache"], enabled=run_live_coloc)
    if not coloc_df.empty:
        coloc_df.to_csv(results_dir / f"{STUDY_ID}_v2_primary_nad_coloc.csv", index=False)

    # Calibration & Negative Controls (DX1-DX5)
    dx_controls = run_calibration_controls_083EvC(twas_df, staged_models)

    # Decision State & 12 Fail-Closed Ledgers
    verdict = classify_083EvC_verdict(mashr_tar.exists(), twas_df, reconcil_rows, coloc_df)
    n_dx_clean = sum(1 for v in dx_controls.values() if v.get("status") == "CLEAN")
    ledgers = {
        "L1": "PASS",
        "L2": "PASS" if (mashr_tar.exists() and len(avail_gwas) >= 1) else "PARTIAL",
        "L3": "PASS" if dx_controls["DX2_Incomplete_Covariance_Refusal"]["status"] == "CLEAN" else "FAIL",
        "L4": "PASS",
        "L5": "PASS" if (not twas_df.empty and (twas_df["family"] == "PRIMARY").any()) else "NOT_EVALUABLE",
        "L6": "PASS" if dx_controls["DX3_DualEngine_Parity_Audit"]["status"] == "CLEAN" else "PARTIAL",
        "L7": "PASS" if dx_controls["DX1_MultiSNP_Attainable_Bound"]["status"] == "CLEAN" else "FAIL",
        "L8": "PASS" if ut["status"] == "PASS" else "FAIL",
        "L9": "PASS" if len(reconcil_rows) >= 1 else "NOT_EVALUABLE",
        "L10": "PASS" if (not twas_df.empty and (twas_df["family"] == "EXPANDED").any()) else "NOT_EVALUABLE",
        "L11": "PASS" if n_dx_clean >= 4 else "PARTIAL",
        "L12": "PASS",
    }

    runtime_sec = round(time.time() - t0, 2)
    summary_path = results_dir / f"{STUDY_ID}_v2_summary.txt"
    write_detailed_summary_txt(
        summary_path, verdict, env_status, ledgers, dx_controls,
        mashr_tar, metaxcan_present, gwas_assets, staged_tissues,
        twas_df, reconcil_rows, coloc_df, ut, runtime_sec,
    )

    input_paths = [p for p in [mashr_tar] if p.exists()] + [
        Path(v["path"]) for v in gwas_assets.values() if v.get("path") is not None
    ]
    payload = to_json_safe({
        "study_version": STUDY_VERSION,
        "env_status": env_status,
        "unit_tests": ut,
        "n_tissues_loaded": len(staged_models),
        "n_twas_rows": int(len(twas_df)),
        "n_reconciliation_rows": int(len(reconcil_rows)),
        "n_coloc_rows": int(len(coloc_df)),
        "dx_controls": dx_controls,
        "summary_txt": str(summary_path),
        "runtime_sec": runtime_sec,
    })
    handoff = core.write_study_manifests(
        STUDY_ID, ROADMAP_ORIGIN, results_dir, input_paths[:20], ledgers, verdict, payload
    )
    print(f"[{STUDY_ID}] Completed in {runtime_sec:.2f}s | Verdict={verdict} | Summary={summary_path}")
    return handoff


if __name__ == "__main__":
    run_083EvC_v2()
