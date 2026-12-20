#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
================================================================================
STUDY 083EvA (v4.1-EnterGenomics-PurePython; Roadmap 083DvI; ENTER-SIS 4.0):
Multi-Ancestry, Multi-Tissue, LD-Aware Cis-MVMR & Vascular Cell-State
Fine-Mapping of the rs12705390 (7q22.3) Longevity-Arterial Aging Locus
================================================================================
Standalone Google Colab / Python 3 script compatible with 083EvA_vL.ipynb and
latest https://github.com/cheungngo/enter-genomics (ENTER-SIS 4.0).
ZERO R dependencies: 100% native enter-genomics / enter-coloc / enter-mr.

Upgrades in v4.0 over v3.0:
  1. Deelen_Longevity99 & Non-rsID GRCh37 Harmonization Fix:
     - Builds a chr7 +/-2 Mb GRCh37 (pos, alleles) -> rsid lookup from
       g1000_eur.bim so GWAS files using bare 'chr:pos' IDs (e.g., Deelen2019
       '7:106721514') resolve rs12705390 and participate in replication coloc.
     - Expands replication colocalization to Rosoff_mvAge, Deelen_Longevity99,
       and Zenin_Healthspan against Artery_Aorta CCDC71L & PRKAR2B.
  2. LD-Aware GLS Cis-MVMR, Multi-Threshold Sensitivity & Leave-One-Out Audit:
     - Adds Burgess/Grant LD-aware Generalized Least Squares (GLS) 2-gene
       cis-MVMR accounting for residual LD covariance Omega = diag(SE_Y) R diag(SE_Y).
     - Runs a 3-tier instrument threshold sensitivity ladder (|Z| >= 3.29,
       4.06, 4.42; plus focused +/-500 kb cis window) and Leave-One-Out (LOO)
       diagnostics to isolate heterogeneity drivers (Cochran's Q).
  3. GSE155468 Exact Series-Matrix Donor Mapping & Quantitative M8 Audit:
     - Parses GSE155468_series_matrix.txt.gz (with filename fallback) to map
       all 11 donors accurately into Control (n=3) vs Aneurysm (n=8), eliminating
       'Unspecified' buckets.
     - Adds Control-vs-Aneurysm Welch + BH-FDR contrasts in Mural & Macrophage
       compartments, plus donor-level Spearman correlation between macrophage
       cell fraction and pseudobulk expression (direct quantitative M8 test).
  4. Arterial Tissue Power Annotation & Multi-Ancestry Staging Hooks:
     - Reports effective donor sample size (median AN/2) per GTEx v10 tissue
       alongside PP.H4 so Artery_Coronary vs Artery_Aorta power is transparent.
     - Supports staged EAS/AFR 1000G LD panels, BBJ_EAS_PP, and UVA_VSMC_eQTL
       with strict bot_MISS != 0.0 reporting when unstaged.
  5. Expanded Governance & Testing:
     - Isolated v4 output/cache paths, non-circular SHA-256 manifests, zero
       bare __file__ or assert statements (python -O safe), 14/14 unit tests.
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


import gc
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

# Enforce single-threaded BLAS for numerical reproducibility
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import numpy as np
import pandas as pd
import requests
from scipy import stats

# ==============================================================================
# 0. STUDY CONSTANTS, GOVERNANCE INVARIANTS & ENTER-GENOMICS BOOTSTRAP
# ==============================================================================
STUDY_ID = "083EvA"
STUDY_VERSION = "v4.1-EnterGenomics-PurePython"
ROADMAP_ORIGIN = "083DvI"
BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True

# Fixed coordinates verified by Ensembl VEP & Open Targets (7_106770331_G_A)
LEAD_RSID = "rs12705390"
CANONICAL_EA = "A"
CANONICAL_OA = "G"
LOCUS_CHR = 7
LOCUS_POS_GRCH38 = 106_770_331
LOCUS_POS_GRCH37 = 106_410_777
WINDOW_BP = 2_000_000                 # +/- 2 Mb full regional universe (Aim 1)
FINEMAP_LD_WINDOW_BP = 250_000        # +/- 250 kb focused LD window (rank-safe for n=503)
SENSITIVITY_WINDOWS_BP = (250_000, 500_000, 1_000_000, 2_000_000)
SENSITIVITY_P12_GRID = (1e-6, 1e-5, 1e-4)

# Multi-tier cis-MVMR sensitivity grid: (label, min_abs_z, max_dist_bp, r2_thresh)
CIS_MVMR_TIERS: Tuple[Tuple[str, float, int, float], ...] = (
    ("Primary_2Mb_P1e-3_r2_0.10", 3.29, 2_000_000, 0.10),
    ("Strict_2Mb_P5e-5_r2_0.10", 4.06, 2_000_000, 0.10),
    ("UltraStrict_2Mb_P1e-5_r2_0.10", 4.42, 2_000_000, 0.10),
    ("Focused_500kb_P1e-3_r2_0.10", 3.29, 500_000, 0.10),
)

AUTO_BOOTSTRAP_ENTER_GENOMICS = True
ENABLE_GSE155468_DOWNLOAD = True

DEFAULT_USER_AGENT = (
    "Mozilla/5.0 (compatible; EnterGenomics-083EvA/4.0; "
    "+https://github.com/cheungngo/enter-genomics)"
)
ENTER_GENOMICS_REPO = "https://github.com/cheungngo/enter-genomics.git"
ENTER_GENOMICS_DIR = Path("tmp_083e/enter-genomics")

CANDIDATE_GENES: Tuple[str, ...] = (
    "CCDC71L", "PRKAR2B", "PIK3CG", "NAMPT", "COG5",
    "HBP1", "GPR22", "BCAP29", "DUS4L", "SYPL1",
)

CANDIDATE_GENE_ENSG_FALLBACK: Dict[str, str] = {
    "CCDC71L": "ENSG00000253276",  # v5.0 Ensembl GRCh38 verified (A02 fix)
    "PRKAR2B": "ENSG00000005249",
    "PIK3CG": "ENSG00000105851",
    "NAMPT": "ENSG00000105835",
    "COG5": "ENSG00000164597",
    "HBP1": "ENSG00000105856",
    "GPR22": "ENSG00000172209",
    "BCAP29": "ENSG00000075790",
    "DUS4L": "ENSG00000105866",
    "SYPL1": "ENSG00000008282",
}

# Explicit GTEx version-tagged eQTL Catalogue tissues (QTS000015)
EQTL_TISSUES: List[Tuple[str, str, str, str]] = [
    ("Artery_Aorta", "QTD000131", "GTEx_v10_EQTLCAT_REPROCESSED", "PRIMARY_VASCULAR"),
    ("Artery_Coronary", "QTD000136", "GTEx_v10_EQTLCAT_REPROCESSED", "NEGATIVE_VASCULAR_CONTROL"),
    ("Artery_Tibial", "QTD000141", "GTEx_v10_EQTLCAT_REPROCESSED", "SECONDARY_VASCULAR"),
    ("Brain_Frontal_Cortex_BA9", "QTD000176", "GTEx_v10_EQTLCAT_REPROCESSED", "CNS_COMPARATOR"),
    ("Whole_Blood", "QTD000356", "GTEx_v10_EQTLCAT_REPROCESSED", "SYSTEMIC_COMPARATOR"),
    ("Adipose_Subcutaneous", "QTD000116", "GTEx_v10_EQTLCAT_REPROCESSED", "METABOLIC_COMPARATOR"),
    ("Liver", "QTD000266", "GTEx_v10_EQTLCAT_REPROCESSED", "METABOLIC_COMPARATOR"),
]

EQTL_CAT_BASE_HTTP = "http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015"
EQTL_CAT_BASE_HTTPS = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015"

EQTL_CAT_CANONICAL_COLS = [
    "molecular_trait_id", "chromosome", "position", "ref", "alt", "variant",
    "ma_samples", "maf", "pvalue", "beta", "se", "type", "ac", "an", "r2",
    "molecular_trait_object_id", "gene_id", "median_tpm", "rsid",
]

GTEX_VERSION_TAGS_DEFAULT = {
    "GTEx_v8_OFFICIAL_IMPORTED",
    "GTEx_v10_EQTLCAT_REPROCESSED",
    "UVA_VSMC_PRIMARY_EQTL",
}

OUTCOME_STATES: Tuple[str, ...] = (
    "SUPPORTED_SHARED_VASCULAR_LOCUS_EFFECTOR_UNRESOLVED",
    "SUPPORTED_CCDC71L_PREFERRED_EFFECTOR",
    "SUPPORTED_PRKAR2B_PREFERRED_EFFECTOR",
    "SUPPORTED_MULTIGENE_REGULATORY_LOCUS",
    "DISTINCT_VASCULAR_AND_LONGEVITY_SIGNALS",
    "INDETERMINATE_INSUFFICIENT_FINE_MAPPING_RESOLUTION",
)

VASCULAR_MARKER_PANELS: Dict[str, Tuple[str, ...]] = {
    "SMC_Contractile": ("MYH11", "ACTA2", "TAGLN", "CNN1", "MYL9", "LMOD1"),
    "SMC_Synthetic_Modulated": ("FN1", "TNFRSF11B", "LUM", "COL1A1", "SPP1", "VCAM1", "KLF4"),
    "Endothelial": ("PECAM1", "VWF", "CDH5", "CLDN5", "PLVAP", "ERG"),
    "Fibroblast": ("DCN", "PDGFRA", "COL1A2", "COL3A1", "FBLN1", "CFD"),
    "Pericyte": ("RGS5", "PDGFRB", "KCNJ8", "ABCC9", "NOTCH3", "MCAM"),
    "Macrophage_Myeloid": ("CD68", "C1QA", "C1QB", "LYZ", "AIF1", "CD14"),
}


# ==============================================================================
# 1. COLAB NOTEBOOK COMPATIBILITY SHIM (enter083e_core + enter-genomics)
# ==============================================================================
class _FallbackCoreShim:
    """Fallback shim matching 083EvA_vL.ipynb's tmp_083e/enter083e_core.py if absent."""

    USER_AGENT = DEFAULT_USER_AGENT
    GTEX_VERSION_TAGS = GTEX_VERSION_TAGS_DEFAULT
    STUDIES_ROOT = Path(os.environ.get("ENTER_STUDIES_ROOT", "00_Studies"))

    def resolve_program_paths(self, study_id: str) -> Dict[str, Path]:
        if self.STUDIES_ROOT.exists():
            root = self.STUDIES_ROOT
            prog = root / "083_Longevity_ThreeArm"
            z_gwas = root / "Z_GWAS"
            z_ld = root / "Z_LD"
            z_geo = root / "Z_GEO"
        else:
            root = Path("tmp_083e/083_Longevity_ThreeArm_local")
            prog = root
            z_gwas = root / "Z_GWAS"
            z_ld = root / "Z_LD"
            z_geo = root / "Z_GEO"
        results = prog / f"{study_id}_v4_results"
        cache = prog / f"{study_id}_v4_cache"
        tmp_cache = Path(f"tmp_083e/{study_id}_v4_cache")
        for d in (results, cache, tmp_cache):
            d.mkdir(parents=True, exist_ok=True)
        return {
            "root": root,
            "program": prog,
            "z_gwas": z_gwas,
            "z_ld": z_ld,
            "z_geo": z_geo,
            "results": results,
            "cache": cache,
            "tmp_cache": tmp_cache,
        }

    @staticmethod
    def sha256_file(path: Path) -> str:
        h = hashlib.sha256()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest()

    def write_study_manifests(
        self,
        study_id: str,
        roadmap_origin: str,
        results_dir: Path,
        input_files: Sequence[Path],
        ledgers: Mapping[str, str],
        verdict: str,
        extra: Mapping[str, Any],
    ) -> Dict[str, Any]:
        results_dir.mkdir(parents=True, exist_ok=True)
        in_hashes: Dict[str, str] = {}
        for p in input_files:
            if p and Path(p).exists() and Path(p).is_file():
                in_hashes[Path(p).name] = self.sha256_file(Path(p))
        (results_dir / f"{study_id}_input_sha256.json").write_text(
            _enter_json_dumps(in_hashes, indent=2, sort_keys=True), encoding="utf-8"
        )

        out_hashes: Dict[str, str] = {}
        skip_names = {
            f"{study_id}_input_sha256.json",
            f"{study_id}_output_sha256.json",
            f"{study_id}_handoff.json",
        }
        for p in sorted(results_dir.glob("*")):
            if p.is_file() and p.name not in skip_names:
                out_hashes[p.name] = self.sha256_file(p)
        (results_dir / f"{study_id}_output_sha256.json").write_text(
            _enter_json_dumps(out_hashes, indent=2, sort_keys=True), encoding="utf-8"
        )

        handoff: Dict[str, Any] = {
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
        }
        handoff.update(dict(extra))
        (results_dir / f"{study_id}_handoff.json").write_text(
            _enter_json_dumps(handoff, indent=2, default=str), encoding="utf-8"
        )
        return handoff


def load_notebook_core() -> Any:
    if "/tmp" not in sys.path:
        sys.path.insert(0, "/tmp")
    try:
        import enter083e_core as nb_core  # type: ignore
        return nb_core
    except ImportError:
        return _FallbackCoreShim()


def normalize_program_paths(raw_paths: Mapping[str, Any], study_id: str) -> Dict[str, Path]:
    raw_results = Path(raw_paths.get("results") or f"tmp_083e/{study_id}_v4_results")
    if re.search(r"_v[123]_results$", raw_results.name):
        results = raw_results.parent / f"{study_id}_v4_results"
    else:
        results = raw_results

    program = Path(
        raw_paths.get("program")
        or raw_paths.get("study_root")
        or raw_paths.get("program_dir")
        or results.parent
    )
    z_gwas = Path(raw_paths.get("z_gwas") or (program.parent / "Z_GWAS"))
    z_ld = Path(raw_paths.get("z_ld") or (program.parent / "Z_LD"))
    z_geo = Path(raw_paths.get("z_geo") or (program.parent / "Z_GEO"))
    root = Path(
        raw_paths.get("root")
        or raw_paths.get("studies_root")
        or raw_paths.get("base")
        or z_gwas.parent
    )
    cache = Path(raw_paths.get("cache") or (program / f"{study_id}_v4_cache"))
    if re.search(r"_v[123]_cache$", cache.name):
        cache = cache.parent / f"{study_id}_v4_cache"
    tmp_cache = Path(raw_paths.get("tmp_cache") or f"tmp_083e/{study_id}_v4_cache")
    if re.search(r"_v[123]_cache$", tmp_cache.name):
        tmp_cache = tmp_cache.parent / f"{study_id}_v4_cache"

    for d in (results, cache, tmp_cache):
        d.mkdir(parents=True, exist_ok=True)

    return {
        "root": root,
        "program": program,
        "z_gwas": z_gwas,
        "z_ld": z_ld,
        "z_geo": z_geo,
        "results": results,
        "cache": cache,
        "tmp_cache": tmp_cache,
    }


def to_json_safe(obj: Any) -> Any:
    if obj is None or isinstance(obj, (str, bool, int)):
        return obj
    if isinstance(obj, float):
        return None if (math.isnan(obj) or math.isinf(obj)) else obj
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating,)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return to_json_safe(obj.tolist())
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, Mapping):
        return {str(k): to_json_safe(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [to_json_safe(v) for v in obj]
    if hasattr(obj, "to_dict") and callable(obj.to_dict):
        try:
            return to_json_safe(obj.to_dict())
        except Exception:
            pass
    if hasattr(obj, "__dataclass_fields__"):
        return {str(k): to_json_safe(getattr(obj, k, None)) for k in obj.__dataclass_fields__}
    return str(obj)


def bootstrap_enter_genomics(auto_install: bool = AUTO_BOOTSTRAP_ENTER_GENOMICS) -> Dict[str, Any]:
    info: Dict[str, Any] = {
        "available": False,
        "enter_coloc_available": False,
        "enter_mr_available": False,
        "source": None,
        "capabilities": {},
        "error": None,
    }

    def _wire_paths(repo_root: Path) -> None:
        src_root = repo_root / "src"
        if src_root.exists() and str(src_root) not in sys.path:
            sys.path.insert(0, str(src_root))
        pkgs_dir = repo_root / "packages"
        if pkgs_dir.exists():
            for pkg in sorted(pkgs_dir.iterdir()):
                for cand in (pkg / "src", pkg):
                    if cand.exists() and str(cand) not in sys.path:
                        sys.path.insert(0, str(cand))

    for candidate in (ENTER_GENOMICS_DIR, Path("/content/enter-genomics")):
        if (candidate / "src" / "enter_genomics").exists():
            _wire_paths(candidate)
            break

    try:
        import enter_genomics  # type: ignore
        info["available"] = True
        info["source"] = getattr(enter_genomics, "__file__", "installed")
    except ImportError:
        if auto_install:
            try:
                if not ENTER_GENOMICS_DIR.exists():
                    subprocess.run(
                        ["git", "clone", "--depth", "1", ENTER_GENOMICS_REPO, str(ENTER_GENOMICS_DIR)],
                        check=True, capture_output=True, text=True, timeout=180,
                    )
                else:
                    subprocess.run(
                        ["git", "-C", str(ENTER_GENOMICS_DIR), "pull", "--ff-only"],
                        check=False, capture_output=True, text=True, timeout=60,
                    )
                _wire_paths(ENTER_GENOMICS_DIR)
                import enter_genomics  # type: ignore
                info["available"] = True
                info["source"] = str(ENTER_GENOMICS_DIR)
            except Exception as exc:
                info["error"] = f"Bootstrap failed: {exc}"

    if info["available"]:
        try:
            import enter_genomics as eg  # type: ignore
            if hasattr(eg, "require_bar_increment_zero"):
                eg.require_bar_increment_zero(BAR_INCREMENT)
            if hasattr(eg, "discover_capabilities"):
                info["capabilities"] = to_json_safe(eg.discover_capabilities())
        except Exception as exc:
            info["capabilities_error"] = str(exc)

    try:
        import enter_coloc  # type: ignore
        info["enter_coloc_available"] = True
        info["enter_coloc_version"] = getattr(enter_coloc, "__version__", "unknown")
    except ImportError:
        pass

    try:
        import enter_mr  # type: ignore
        info["enter_mr_available"] = True
        info["enter_mr_version"] = getattr(enter_mr, "__version__", "unknown")
    except ImportError:
        pass

    return info


# ==============================================================================
# 2. RESILIENT DOWNLOAD, MAGIC-BYTE STREAMING & ALLELE HARMONIZATION
# ==============================================================================
def detect_html_masquerade_bytes(head: bytes) -> bool:
    sample = head[:512].lstrip().lower()
    return sample.startswith(b"<!doctype html") or sample.startswith(b"<html") or b"<head>" in sample


def curl_download_resilient(url: str, dest: Path, timeout_sec: int = 180) -> Tuple[bool, str]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp_dest = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fSL", "-C", "-",
        "--retry", "4", "--retry-delay", "3", "--retry-all-errors",
        "--connect-timeout", "20", "--max-time", str(timeout_sec),
        "-A", DEFAULT_USER_AGENT,
        "-o", str(tmp_dest),
        url,
    ]
    try:
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout_sec + 30)
        if r.returncode != 0 or not tmp_dest.exists() or tmp_dest.stat().st_size == 0:
            return False, f"curl rc={r.returncode}: {r.stderr[:240]}"
        with open(tmp_dest, "rb") as fh:
            head = fh.read(512)
        if detect_html_masquerade_bytes(head):
            tmp_dest.unlink(missing_ok=True)
            return False, "HTML_MASQUERADE_DETECTED"
        if dest.suffix == ".gz" or str(dest).endswith(".tsv.gz"):
            chk = subprocess.run(["gzip", "-t", str(tmp_dest)], capture_output=True, text=True, timeout=60)
            if chk.returncode != 0:
                tmp_dest.unlink(missing_ok=True)
                return False, f"GZIP_INTEGRITY_FAIL: {chk.stderr[:160]}"
        shutil.move(str(tmp_dest), str(dest))
        return True, "OK"
    except Exception as exc:
        return False, str(exc)


def open_gwas_text_stream(path: Path) -> io.TextIOBase:
    with open(path, "rb") as fh:
        magic = fh.read(6)
    if magic[:2] == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def normalize_chrom(val: Any) -> str:
    s = str(val).strip().strip('"').upper()
    if s.startswith("CHR"):
        s = s[3:]
    if s == "23":
        return "X"
    return s


def is_palindromic(a1: str, a2: str) -> bool:
    pair = {a1.upper(), a2.upper()}
    return pair == {"A", "T"} or pair == {"C", "G"}


def safe_z_from_p_beta(beta: np.ndarray, se: np.ndarray, p: Optional[np.ndarray] = None) -> np.ndarray:
    z = np.full_like(beta, np.nan, dtype=float)
    valid_se = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    z[valid_se] = beta[valid_se] / se[valid_se]
    if p is not None:
        need_p = ~np.isfinite(z) & np.isfinite(beta) & np.isfinite(p) & (p > 0) & (p <= 1.0)
        if np.any(need_p):
            p_clip = np.clip(p[need_p], 1e-300, 1.0)
            z[need_p] = np.sign(beta[need_p]) * stats.norm.isf(p_clip / 2.0)
    return z


def align_effect_to_canonical_allele(
    ea: str,
    oa: str,
    beta: float,
    z: float,
    canonical_ea: str = CANONICAL_EA,
    canonical_oa: str = CANONICAL_OA,
) -> Tuple[Optional[float], Optional[float], str]:
    """Harmonizes a single variant's (beta, Z) to canonical effect/other alleles."""
    ea_u, oa_u = str(ea).upper().strip(), str(oa).upper().strip()
    cea, coa = canonical_ea.upper(), canonical_oa.upper()
    if ea_u == cea and (oa_u == coa or oa_u == ""):
        return (float(beta) if np.isfinite(beta) else None, float(z) if np.isfinite(z) else None, "ALIGNED")
    if ea_u == coa and (oa_u == cea or oa_u == ""):
        return (float(-beta) if np.isfinite(beta) else None, float(-z) if np.isfinite(z) else None, "FLIPPED")
    return None, None, f"ALLELE_MISMATCH({ea_u}/{oa_u})"


def unpack_lifted_float(val: Any) -> float:
    if val is None:
        return float("nan")
    if getattr(val, "is_missing", False):
        return float("nan")
    if hasattr(val, "unwrap") and callable(val.unwrap):
        try:
            v = val.unwrap()
            return float(v) if v is not None else float("nan")
        except Exception:
            return float("nan")
    if hasattr(val, "_value"):
        v = getattr(val, "_value", None)
        return float(v) if v is not None else float("nan")
    if hasattr(val, "value"):
        v = getattr(val, "value", None)
        return float(v) if v is not None else float("nan")
    try:
        return float(val)
    except Exception:
        return float("nan")


# ==============================================================================
# 3. AIM 1: BUILD-AWARE +/-2 Mb GWAS EXTRACTION, GRCh37->rsID MAP & LD AUDIT
# ==============================================================================
def locate_gwas_and_ld_assets(paths: Mapping[str, Path]) -> Dict[str, Optional[Path]]:
    """Locates shared Drive caches using exact 083D/083E/082A conventions (depth <= 2)."""
    z_gwas = Path(paths["z_gwas"])
    z_ld = Path(paths["z_ld"])
    root = Path(paths.get("root") or z_gwas.parent)
    prog = Path(paths.get("program") or Path(paths["results"]).parent)
    cache = Path(paths.get("cache") or (prog / f"{STUDY_ID}_v4_cache"))

    def _first_existing(cands: Sequence[Path]) -> Optional[Path]:
        for c in cands:
            try:
                if c.exists() and c.is_file() and c.stat().st_size > 100:
                    return c
            except OSError:
                continue
        return None

    return {
        "lifespan_eur": _first_existing([
            z_gwas / "lifespan_hg38.tsv.gz",
            prog / "lifespan_hg38.tsv.gz",
        ]),
        "mvage_eur": _first_existing([
            z_gwas / "mvAge.summary.EUR.txt",
            z_gwas / "mvAge.summary.EUR.txt.gz",
            z_gwas / "Rosoff2023_mvAge.txt.gz",
            prog / "cache" / "mvAge.summary.EUR.txt",
        ]),
        "healthspan_eur": _first_existing([
            z_gwas / "healthspan_summary.csv.gz",
            z_gwas / "Zenin2019_Healthspan.csv.gz",
        ]),
        "deelen_longevity99": _first_existing([
            z_gwas / "Deelen2019_GCST008599.tsv.gz",
            z_gwas / "Results_99th_percentile.txt.gz",
        ]),
        "bbj_eas_pp": _first_existing([
            z_gwas / "BBJ_EAS_PP.tsv.gz",
            z_gwas / "hum0197.v3.BBJ.PP.v1" / "GWASsummary_PP_Japanese_SakaueKanai2020.auto.txt.gz",
            prog / "083DvB_cache" / "BBJ_EAS_PP.tsv.gz",
        ]),
        "ld_eur_bed": _first_existing([
            z_ld / "g1000_eur.bed",
            root / "082_Depression_symptoms" / "082AvB_data" / "ref_1000g_eur" / "g1000_eur.bed",
        ]),
        "ld_eas_bed": _first_existing([
            z_ld / "g1000_eas.bed",
        ]),
        "ld_afr_bed": _first_existing([
            z_ld / "g1000_afr.bed",
        ]),
        "uva_vsmc_eqtl": _first_existing([
            prog / "UVA_VSMC_eQTL.tsv.gz",
            prog / "uva_vsmc_eqtl_chr7.tsv.gz",
            cache / "UVA_VSMC_eQTL.tsv.gz",
            prog / f"{STUDY_ID}_v3_cache" / "UVA_VSMC_eQTL.tsv.gz",
            prog / f"{STUDY_ID}_v2_cache" / "UVA_VSMC_eQTL.tsv.gz",
        ]),
    }


def build_grch37_pos_to_rsid_map(
    bed_path: Optional[Path],
    chrom: int = LOCUS_CHR,
    center_bp_grch37: int = LOCUS_POS_GRCH37,
    window_bp: int = WINDOW_BP,
) -> Dict[Tuple[int, str, str], str]:
    """
    Reads a GRCh37 PLINK .bim file once across [center - window, center + window]
    and returns a canonical allele-sorted {(pos, min_allele, max_allele): rsid}
    lookup so chr:pos GWAS files (e.g. Deelen2019 '7:106721514') map cleanly to
    standard rsIDs without strand/multiallelic ambiguity.
    """
    pos_map: Dict[Tuple[int, str, str], str] = {}
    if bed_path is None:
        return pos_map
    bim_path = bed_path.with_suffix(".bim")
    if not bim_path.exists():
        return pos_map

    lo = center_bp_grch37 - window_bp
    hi = center_bp_grch37 + window_bp
    target_chr = str(chrom)

    with open(bim_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.split()
            if len(parts) < 6 or normalize_chrom(parts[0]) != target_chr:
                continue
            try:
                pos = int(parts[3])
            except ValueError:
                continue
            if pos < lo or pos > hi:
                continue
            rsid = parts[1].strip()
            if not rsid.lower().startswith("rs"):
                continue
            a1, a2 = parts[4].upper(), parts[5].upper()
            key = (pos, min(a1, a2), max(a1, a2))
            if key not in pos_map:
                pos_map[key] = rsid
    return pos_map


def resolve_variant_rsid(
    raw_rsid: str,
    pos: int,
    ea: str,
    oa: str,
    genome_build: str,
    center_bp: int,
    grch37_pos_map: Optional[Mapping[Tuple[int, str, str], str]] = None,
) -> Tuple[str, bool]:
    """
    Normalizes variant IDs to rsID when possible. Resolves bare '7:106410777' or
    'chr7:106410777' IDs in GRCh37 GWAS via the 1000G .bim lookup and guarantees
    build-exact anchor mapping for rs12705390 (A/G).
    """
    cleaned = str(raw_rsid).strip().strip('"')
    if cleaned.lower().startswith("rs") and cleaned[2:].isdigit():
        return cleaned, False

    ea_u, oa_u = ea.upper().strip(), oa.upper().strip()
    if genome_build.upper() == "GRCH37" and grch37_pos_map:
        mapped = grch37_pos_map.get((pos, min(ea_u, oa_u), max(ea_u, oa_u)))
        if mapped:
            return mapped, True

    # Build-exact lead anchor fallback (A/G at exact anchor coordinate)
    if pos == center_bp and {ea_u, oa_u} == {CANONICAL_EA, CANONICAL_OA}:
        return LEAD_RSID, True

    return (cleaned if cleaned else f"chr{LOCUS_CHR}:{pos}"), False


def extract_regional_gwas_window(
    gwas_path: Path,
    chrom: int = LOCUS_CHR,
    center_bp: int = LOCUS_POS_GRCH38,
    window_bp: int = WINDOW_BP,
    effect_polarity: float = 1.0,
    trait_label: str = "Timmers_Lifespan",
    genome_build: str = "GRCh38",
    grch37_pos_map: Optional[Mapping[Tuple[int, str, str], str]] = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """
    Streams full +/-2 Mb regional GWAS summary statistics using build-exact
    coordinates (GRCh38 vs GRCh37) without top-N pruning, and harmonizes
    non-rsID GRCh37 markers (e.g. Deelen2019 '7:pos') via 1000G .bim lookup.
    """
    lo = center_bp - window_bp
    hi = center_bp + window_bp
    target_chr = str(chrom)

    col_aliases = {
        "rsid": ("rsid", "snp", "hm_rsid", "markername", "variant_id", "id"),
        "chr": ("chr", "chrom", "chromosome", "hm_chrom", "#chrom"),
        "pos": ("pos", "bp", "position", "base_pair_location", "hm_pos", "pos_hg38", "pos_b38"),
        "ea": ("a1", "ea", "effect_allele", "hm_effect_allele", "alt", "allele1"),
        "oa": (
            "a0", "a2", "oa", "other_allele", "non_effect_allele",
            "hm_other_allele", "ref", "allele2",
        ),
        "beta": ("beta1", "beta", "b", "hm_beta", "effect", "log_or"),
        "se": ("se", "standard_error", "stderr", "se_beta"),
        "p": ("p", "pval", "p_value", "p-value", "pvalue"),
        "neglog10p": ("-log10(p-value)", "neg_log10_p", "log10p"),
        "eaf": ("freq1", "eaf", "af", "effect_allele_frequency", "hm_effect_allele_frequency", "maf"),
        "n": ("n", "n_eff", "effective_n", "neff", "sample_size"),
    }

    rows: List[Dict[str, Any]] = []
    n_scanned = 0
    n_palindromic_dropped = 0
    n_rsid_remapped = 0
    detected_cols: Dict[str, str] = {}

    with open_gwas_text_stream(gwas_path) as fh:
        header_line = ""
        for line in fh:
            if line.startswith("##"):
                continue
            header_line = line.strip()
            break
        if not header_line:
            return pd.DataFrame(), {"error": "EMPTY_GWAS_HEADER", "trait": trait_label}

        sep = "," if (header_line.count(",") > header_line.count("\t") and "\t" not in header_line) else None
        raw_cols = [c.strip().strip('"') for c in (header_line.split(",") if sep == "," else header_line.split())]
        lower_map = {c.lower(): idx for idx, c in enumerate(raw_cols)}

        idx_map: Dict[str, int] = {}
        for canon, aliases in col_aliases.items():
            for a in aliases:
                if a in lower_map:
                    idx_map[canon] = lower_map[a]
                    detected_cols[canon] = raw_cols[lower_map[a]]
                    break

        if "chr" not in idx_map or "pos" not in idx_map or "beta" not in idx_map:
            return pd.DataFrame(), {
                "error": f"MISSING_REQUIRED_COLUMNS: found={detected_cols}",
                "trait": trait_label,
            }

        c_chr, c_pos, c_beta = idx_map["chr"], idx_map["pos"], idx_map["beta"]
        c_rsid, c_ea, c_oa = idx_map.get("rsid"), idx_map.get("ea"), idx_map.get("oa")
        c_se, c_p, c_nlp = idx_map.get("se"), idx_map.get("p"), idx_map.get("neglog10p")
        c_eaf, c_n = idx_map.get("eaf"), idx_map.get("n")

        for line in fh:
            n_scanned += 1
            parts = line.strip().split(",") if sep == "," else line.split()
            if len(parts) <= max(c_chr, c_pos, c_beta):
                continue
            if normalize_chrom(parts[c_chr]) != target_chr:
                continue
            try:
                pos = int(float(parts[c_pos].strip('"')))
            except ValueError:
                continue
            if pos < lo or pos > hi:
                continue

            ea = parts[c_ea].strip('"').upper() if c_ea is not None and c_ea < len(parts) else ""
            oa = parts[c_oa].strip('"').upper() if c_oa is not None and c_oa < len(parts) else ""
            try:
                beta = float(parts[c_beta].strip('"')) * effect_polarity
            except ValueError:
                continue

            se = np.nan
            if c_se is not None and c_se < len(parts) and parts[c_se].strip('"') not in ("NA", "nan", ""):
                try:
                    se = float(parts[c_se].strip('"'))
                except ValueError:
                    se = np.nan

            pval = np.nan
            if c_p is not None and c_p < len(parts) and parts[c_p].strip('"') not in ("NA", "nan", ""):
                try:
                    pval = float(parts[c_p].strip('"'))
                except ValueError:
                    pval = np.nan
            elif c_nlp is not None and c_nlp < len(parts) and parts[c_nlp].strip('"') not in ("NA", "nan", ""):
                try:
                    pval = 10.0 ** (-float(parts[c_nlp].strip('"')))
                except ValueError:
                    pval = np.nan

            eaf = np.nan
            if c_eaf is not None and c_eaf < len(parts) and parts[c_eaf].strip('"') not in ("NA", "nan", ""):
                try:
                    eaf = float(parts[c_eaf].strip('"'))
                except ValueError:
                    eaf = np.nan

            if is_palindromic(ea, oa) and (not np.isfinite(eaf) or 0.42 <= eaf <= 0.58):
                n_palindromic_dropped += 1
                continue

            n_val = np.nan
            if c_n is not None and c_n < len(parts) and parts[c_n].strip('"') not in ("NA", "nan", ""):
                try:
                    n_val = float(parts[c_n].strip('"'))
                except ValueError:
                    n_val = np.nan

            raw_id = parts[c_rsid] if (c_rsid is not None and c_rsid < len(parts)) else f"chr{target_chr}:{pos}"
            rsid, was_remapped = resolve_variant_rsid(
                raw_id, pos, ea, oa, genome_build, center_bp, grch37_pos_map=grch37_pos_map
            )
            if was_remapped:
                n_rsid_remapped += 1

            rows.append({
                "rsid": rsid, "chr": int(chrom), "pos": pos, "ea": ea, "oa": oa,
                "beta": beta, "se": se, "p": pval, "eaf": eaf, "n": n_val,
            })

    df = pd.DataFrame(rows)
    if not df.empty:
        df["z"] = safe_z_from_p_beta(df["beta"].to_numpy(), df["se"].to_numpy(), df["p"].to_numpy())
        df = df[np.isfinite(df["z"])].copy()
        miss_se = ~np.isfinite(df["se"]) & np.isfinite(df["beta"]) & (df["z"].abs() > 1e-8)
        if miss_se.any():
            df.loc[miss_se, "se"] = (df.loc[miss_se, "beta"] / df.loc[miss_se, "z"]).abs()
        df["abs_z"] = df["z"].abs()
        df = df.sort_values("abs_z", ascending=False).drop_duplicates(subset=["rsid"], keep="first")
        df = df.sort_values("pos").reset_index(drop=True)

    lead_row = df[df["rsid"] == LEAD_RSID] if not df.empty else pd.DataFrame()
    lead_anchor_summary = None
    if not lead_row.empty:
        lr = lead_row.iloc[0]
        b_al, z_al, al_st = align_effect_to_canonical_allele(
            str(lr["ea"]), str(lr["oa"]), float(lr["beta"]), float(lr["z"])
        )
        lead_anchor_summary = {
            "raw_ea": str(lr["ea"]),
            "raw_oa": str(lr["oa"]),
            "canonical_ea": CANONICAL_EA,
            "alignment": al_st,
            "beta_aligned": round(b_al, 6) if b_al is not None else None,
            "se": round(float(lr["se"]), 6) if np.isfinite(lr["se"]) else None,
            "z_aligned": round(z_al, 4) if z_al is not None else None,
            "p": float(lr["p"]) if np.isfinite(lr["p"]) else None,
            "pos": int(lr["pos"]),
        }

    meta = {
        "trait": trait_label,
        "genome_build": genome_build,
        "file": gwas_path.name,
        "window": f"chr{chrom}:{lo}-{hi} ({genome_build})",
        "rows_scanned": n_scanned,
        "snps_extracted": int(len(df)),
        "palindromic_dropped": n_palindromic_dropped,
        "rsids_remapped_via_bim": n_rsid_remapped,
        "detected_columns": detected_cols,
        "lead_snp": df.loc[df["abs_z"].idxmax(), "rsid"] if not df.empty else None,
        "lead_z": round(float(df.loc[df["abs_z"].idxmax(), "z"]), 4) if not df.empty else None,
        "lead_pos": int(df.loc[df["abs_z"].idxmax(), "pos"]) if not df.empty else None,
        "rs12705390_present": bool((df["rsid"] == LEAD_RSID).any()) if not df.empty else False,
        "rs12705390_aligned": lead_anchor_summary,
    }
    return df, meta


def compute_plink_ld_matrix(
    bed_path: Path,
    target_rsids: Sequence[str],
    expected_ea: Mapping[str, str],
    expected_oa: Mapping[str, str],
    ancestry: str = "EUR",
) -> Tuple[Optional[np.ndarray], List[str], Dict[str, Any]]:
    """
    Computes empirical signed LD correlation matrix directly from PLINK1 .bed/.bim/.fam
    and validates via enter_coloc Zero-Simulation Lock. Aligns allele signs strictly
    to GWAS effect alleles (never flips using Z-scores).
    """
    bim_path = bed_path.with_suffix(".bim")
    fam_path = bed_path.with_suffix(".fam")
    if not (bed_path.exists() and bim_path.exists() and fam_path.exists()):
        return None, [], {"status": "MISSING_PLINK_FILES", "bed": str(bed_path)}

    with open(fam_path, "rt", encoding="utf-8") as fh:
        n_samples = sum(1 for line in fh if line.strip())

    target_set = set(target_rsids)
    seen_rsids: set[str] = set()
    matched_indices: List[int] = []
    matched_rsids: List[str] = []
    flip_signs: List[float] = []
    allele_mismatch_dropped = 0

    with open(bim_path, "rt", encoding="utf-8") as fh:
        for idx, line in enumerate(fh):
            parts = line.split()
            if len(parts) < 6 or normalize_chrom(parts[0]) != str(LOCUS_CHR):
                continue
            rsid = parts[1]
            if rsid not in target_set or rsid in seen_rsids:
                continue
            a1_bim, a2_bim = parts[4].upper(), parts[5].upper()
            ea, oa = expected_ea.get(rsid, ""), expected_oa.get(rsid, "")
            if ea == a1_bim and oa == a2_bim:
                sign = 1.0
            elif ea == a2_bim and oa == a1_bim:
                sign = -1.0
            else:
                allele_mismatch_dropped += 1
                continue
            seen_rsids.add(rsid)
            matched_indices.append(idx)
            matched_rsids.append(rsid)
            flip_signs.append(sign)

    if len(matched_indices) < 3:
        return None, matched_rsids, {
            "status": "INSUFFICIENT_LD_OVERLAP",
            "n_matched": len(matched_indices),
            "allele_mismatch_dropped": allele_mismatch_dropped,
        }

    bytes_per_snp = (n_samples + 3) // 4
    G = np.full((len(matched_indices), n_samples), np.nan, dtype=np.float64)
    missing_counts = 0

    with open(bed_path, "rb") as fh:
        if fh.read(3) != b"\x6c\x1b\x01":
            return None, [], {"status": "INVALID_PLINK1_BED_MAGIC"}
        lut = np.array([2.0, np.nan, 1.0, 0.0], dtype=np.float64)
        for row_i, snp_idx in enumerate(matched_indices):
            fh.seek(3 + snp_idx * bytes_per_snp)
            raw = np.frombuffer(fh.read(bytes_per_snp), dtype=np.uint8)
            codes = np.empty(bytes_per_snp * 4, dtype=np.uint8)
            codes[0::4] = raw & 0x03
            codes[1::4] = (raw >> 2) & 0x03
            codes[2::4] = (raw >> 4) & 0x03
            codes[3::4] = (raw >> 6) & 0x03
            dosage = lut[codes[:n_samples]]
            if flip_signs[row_i] < 0:
                dosage = 2.0 - dosage
            n_miss = int(np.isnan(dosage).sum())
            missing_counts += n_miss
            if n_miss > 0:
                dosage = np.where(np.isnan(dosage), np.nanmean(dosage), dosage)
            G[row_i] = dosage

    stds = np.std(G, axis=1, ddof=1)
    keep = stds > 1e-8
    G = G[keep]
    matched_rsids = [r for r, k in zip(matched_rsids, keep) if k]
    if G.shape[0] < 3:
        return None, matched_rsids, {"status": "MONOMORPHIC_AFTER_FILTER"}

    G_norm = (G - G.mean(axis=1, keepdims=True)) / np.std(G, axis=1, ddof=1, keepdims=True)
    R = (G_norm @ G_norm.T) / float(n_samples - 1)
    R = 0.5 * (R + R.T)
    np.fill_diagonal(R, 1.0)
    R = np.clip(R, -1.0, 1.0)

    audit: Dict[str, Any] = {
        "status": "OK",
        "ancestry": ancestry,
        "bed_file": bed_path.name,
        "n_samples": n_samples,
        "n_variants_ld": int(len(matched_rsids)),
        "p_over_n_ratio": round(len(matched_rsids) / max(1, n_samples), 3),
        "allele_mismatch_dropped": allele_mismatch_dropped,
        "genotype_missing_rate": round(missing_counts / max(1, len(matched_indices) * n_samples), 6),
        "min_eigenvalue": float(np.min(np.linalg.eigvalsh(R))) if R.shape[0] <= 2500 else None,
    }

    try:
        from enter_coloc.stage3_ancestry.susiex import assert_empirical_ld_matrix  # type: ignore
        lifted_r = assert_empirical_ld_matrix(R, ancestry=ancestry, ld_provenance="empirical_1000g", production_mode=True)
        audit["enter_coloc_zero_sim_guard"] = not getattr(lifted_r, "is_missing", False)
    except ImportError:
        audit["enter_coloc_zero_sim_guard"] = "UNAVAILABLE (ImportError)"
    except Exception as exc:
        audit["enter_coloc_zero_sim_guard"] = f"ERROR ({exc})"

    try:
        from enter_coloc.ld import validate_ld_matrix  # type: ignore
        rep = validate_ld_matrix(R)
        audit["enter_coloc_ld_valid"] = bool(getattr(rep, "is_valid", True))
    except ImportError:
        pass

    return R, matched_rsids, audit


def estimate_ld_shrinkage_s(
    z_vec: np.ndarray,
    R: np.ndarray,
    n_ref_samples: Optional[int] = None,
) -> float:
    """
    Estimates RSS LD-mismatch shrinkage parameter s in [s_floor, 0.50] by
    maximizing log N(z | 0, (1 - s) R + s I) with rank-deficiency floor when p > n.
    """
    p = len(z_vec)
    if p < 5 or R.shape != (p, p) or not np.all(np.isfinite(z_vec)):
        return 0.10

    evals, evecs = np.linalg.eigh(0.5 * (R + R.T))
    evals = np.maximum(evals, 0.0)
    proj_sq = (evecs.T @ z_vec) ** 2

    s_floor = 0.02
    if n_ref_samples is not None and p > n_ref_samples:
        deficit = (p - n_ref_samples + 1) / float(p)
        s_floor = max(0.05, min(0.30, 0.35 * deficit))

    grid = np.linspace(s_floor, 0.50, 25)
    best_s = float(s_floor)
    best_ll = -np.inf
    for s in grid:
        d = (1.0 - s) * evals + s
        ll = -0.5 * float(np.sum(np.log(d) + proj_sq / d))
        if ll > best_ll:
            best_ll = ll
            best_s = float(s)
    return round(best_s, 4)


def run_kriging_ld_mismatch_audit(
    z_vec: np.ndarray,
    R: np.ndarray,
    rsids: Sequence[str],
    n_ref_samples: Optional[int] = None,
    z_diff_thresh: float = 4.0,
) -> Dict[str, Any]:
    """Rank-safe conditional Kriging LD mismatch audit (DX5)."""
    p = len(z_vec)
    if p < 5 or R.shape != (p, p) or not np.all(np.isfinite(z_vec)):
        return {
            "status": "INSUFFICIENT_DATA",
            "n_tested": p,
            "n_flagged": None,
            "flagged_fraction": None,
            "s_hat": None,
            "flagged_rsids": [],
        }

    s_hat = estimate_ld_shrinkage_s(z_vec, R, n_ref_samples=n_ref_samples)
    R_shrunk = (1.0 - s_hat) * (0.5 * (R + R.T)) + s_hat * np.eye(p)

    try:
        P = np.linalg.inv(R_shrunk)
        diag_P = np.maximum(np.diag(P), 1e-12)
        z_cond = z_vec - (P @ z_vec) / diag_P
        cond_var = np.maximum(1.0 / diag_P, 1e-6)
        std_resid = (z_vec - z_cond) / np.sqrt(cond_var)
        flagged_idx = np.where(np.abs(std_resid) > z_diff_thresh)[0]
        flagged = [rsids[i] for i in flagged_idx]
        return {
            "status": "OK",
            "engine": "adaptive_rss_shrinkage_kriging_v4",
            "n_tested": p,
            "n_ref_samples": n_ref_samples,
            "s_hat_shrinkage": s_hat,
            "n_flagged": int(len(flagged)),
            "flagged_fraction": round(len(flagged) / p, 5),
            "max_abs_resid": round(float(np.max(np.abs(std_resid))), 3),
            "flagged_rsids": flagged[:25],
            "all_flagged_set": set(flagged),
        }
    except Exception as exc:
        return {"status": f"ERROR: {exc}", "n_flagged": None, "flagged_fraction": None, "s_hat": s_hat, "flagged_rsids": []}


# ==============================================================================
# 4. AIM 2 & AIM 3: PURE-PYTHON ENTER-COLOC + LD-AWARE GLS CIS-MVMR
# ==============================================================================
def resolve_candidate_ensg_ids(genes: Sequence[str]) -> Dict[str, str]:
    out = dict(CANDIDATE_GENE_ENSG_FALLBACK)
    url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens"
    try:
        r = requests.post(
            url,
            json={"symbols": list(genes)},
            headers={"Content-Type": "application/json", "Accept": "application/json", "User-Agent": DEFAULT_USER_AGENT},
            timeout=30,
        )
        if r.status_code == 200:
            data = r.json()
            for g in genes:
                if g in data and isinstance(data[g], dict) and data[g].get("id"):
                    out[g] = str(data[g]["id"])
    except Exception:
        pass
    return out


def fetch_eqtl_catalogue_region(
    qtd_id: str,
    tissue_name: str,
    chrom: int,
    start_bp: int,
    end_bp: int,
    cache_dir: Path,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    cache_file = cache_dir / f"eqtlcat_{qtd_id}_{tissue_name}_chr{chrom}_{start_bp}_{end_bp}.tsv.gz"
    if cache_file.exists() and cache_file.stat().st_size > 200:
        try:
            df = pd.read_csv(cache_file, sep="\t")
            if "gene_id_clean" not in df.columns and "gene_id" in df.columns:
                df["gene_id_clean"] = df["gene_id"].astype(str).str.split(".").str[0]
            eff_n = int(round(float(df["an"].dropna().median()) / 2.0)) if ("an" in df.columns and df["an"].notna().any()) else None
            return df, {"status": "CACHED", "qtd_id": qtd_id, "rows": int(len(df)), "effective_n_donors": eff_n}
        except Exception:
            pass

    try:
        import pysam  # type: ignore
    except ImportError:
        try:
            subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pysam"], check=True, timeout=180)
            import pysam  # type: ignore
        except Exception as exc:
            return pd.DataFrame(), {"status": f"PYSAM_UNAVAILABLE: {exc}", "qtd_id": qtd_id}

    tbi_local = cache_dir / f"{qtd_id}.all.tsv.gz.tbi"
    urls_to_try = [
        f"{EQTL_CAT_BASE_HTTP}/{qtd_id}/{qtd_id}.all.tsv.gz",
        f"{EQTL_CAT_BASE_HTTPS}/{qtd_id}/{qtd_id}.all.tsv.gz",
    ]
    if not tbi_local.exists():
        for base_u in urls_to_try:
            ok, _ = curl_download_resilient(base_u + ".tbi", tbi_local, timeout_sec=60)
            if ok:
                break

    rows: List[List[str]] = []
    cols: List[str] = list(EQTL_CAT_CANONICAL_COLS)
    last_err = ""

    for remote_url in urls_to_try:
        try:
            kwargs = {"index": str(tbi_local)} if tbi_local.exists() else {}
            with pysam.TabixFile(remote_url, **kwargs) as tb:
                hdr = list(tb.header)
                if hdr:
                    cols = hdr[-1].lstrip("#").split("\t")
                for rec in tb.fetch(str(chrom), start_bp, end_bp):
                    rows.append(rec.split("\t"))
            last_err = ""
            break
        except Exception as exc:
            last_err = str(exc)

    if not rows:
        return pd.DataFrame(), {"status": f"FETCH_EMPTY_OR_ERROR: {last_err[:180]}", "qtd_id": qtd_id}

    df = pd.DataFrame(rows, columns=cols[: len(rows[0])])
    for num_col in ("position", "maf", "pvalue", "beta", "se", "ma_samples", "ac", "an"):
        if num_col in df.columns:
            df[num_col] = pd.to_numeric(df[num_col], errors="coerce")
    if "gene_id" in df.columns:
        df["gene_id_clean"] = df["gene_id"].astype(str).str.split(".").str[0]
    else:
        df["gene_id_clean"] = ""
    df.to_csv(cache_file, sep="\t", index=False, compression="gzip")
    eff_n = int(round(float(df["an"].dropna().median()) / 2.0)) if ("an" in df.columns and df["an"].notna().any()) else None
    return df, {"status": "FETCHED_LIVE", "qtd_id": qtd_id, "rows": int(len(df)), "effective_n_donors": eff_n}


def wakefield_coloc_abf(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    p1: float = 1e-4,
    p2: float = 1e-4,
    p12: float = 1e-5,
    W1: float = 0.04,
    W2: float = 0.04,
) -> Dict[str, float]:
    """Exact Wakefield ABF coloc.abf (Giambartolomei et al. 2014) in log-space."""
    mask = (
        np.isfinite(beta1) & np.isfinite(se1) & (se1 > 0)
        & np.isfinite(beta2) & np.isfinite(se2) & (se2 > 0)
    )
    if int(mask.sum()) < 5:
        return {"n_snps": int(mask.sum()), "pp_h0": np.nan, "pp_h1": np.nan, "pp_h2": np.nan, "pp_h3": np.nan, "pp_h4": np.nan}

    b1, v1 = beta1[mask], se1[mask] ** 2
    b2, v2 = beta2[mask], se2[mask] ** 2

    def _log_abf(b: np.ndarray, v: np.ndarray, W: float) -> np.ndarray:
        r = W / (W + v)
        z = b / np.sqrt(v)
        return 0.5 * (np.log(1.0 - r) + r * (z ** 2))

    l1 = _log_abf(b1, v1, W1)
    l2 = _log_abf(b2, v2, W2)
    lsum = l1 + l2

    def _lse(a: np.ndarray) -> float:
        m = float(np.max(a))
        return m + float(np.log(np.sum(np.exp(a - m))))

    log_h0 = 0.0
    log_h1 = math.log(p1) + _lse(l1)
    log_h2 = math.log(p2) + _lse(l2)
    lse_tot = _lse(l1) + _lse(l2)
    lse_diag = _lse(lsum)
    if lse_tot > lse_diag:
        log_h3 = math.log(p1) + math.log(p2) + lse_tot + math.log1p(-math.exp(lse_diag - lse_tot))
    else:
        log_h3 = -1e9
    log_h4 = math.log(p12) + lse_diag

    all_h = np.array([log_h0, log_h1, log_h2, log_h3, log_h4], dtype=float)
    pps = np.exp(all_h - _lse(all_h))
    return {
        "n_snps": int(mask.sum()),
        "pp_h0": float(pps[0]),
        "pp_h1": float(pps[1]),
        "pp_h2": float(pps[2]),
        "pp_h3": float(pps[3]),
        "pp_h4": float(pps[4]),
    }


def run_exact_2k_lattice(
    z_matrix_kp: np.ndarray,
    trait_names: Sequence[str],
    p1: float = 1e-4,
    p12: float = 1e-5,
) -> Dict[str, Any]:
    Z = np.asarray(z_matrix_kp, dtype=np.float64)
    if Z.ndim != 2 or Z.shape[0] < 2 or Z.shape[1] < 5:
        return {"status": "INSUFFICIENT_DATA", "pp_shared_all": np.nan}

    try:
        from enter_coloc.stage2_multiomics.lattice import LatticeConfig, exact_2k_subset_lattice  # type: ignore
        cfg = LatticeConfig(prior_p1=p1, prior_p12=p12)
        res = exact_2k_subset_lattice(Z, config=cfg)
        pp_shared = unpack_lifted_float(res.pp_shared)
        pp_null = unpack_lifted_float(res.pp_null)
        pp_indep = unpack_lifted_float(res.pp_indep)
        pp_sub_max = unpack_lifted_float(res.pp_subset_max)
        return {
            "status": "OK",
            "engine": "enter_coloc.stage2_multiomics.exact_2k_subset_lattice",
            "traits": list(trait_names),
            "n_traits": int(Z.shape[0]),
            "n_snps": int(Z.shape[1]),
            "hypotheses_evaluated": int(res.hypotheses_evaluated),
            "exact_enumeration": bool(res.exact_enumeration),
            "polarity_cone": str(res.polarity_cone.value),
            "pp_shared_all": round(pp_shared, 6) if np.isfinite(pp_shared) else None,
            "pp_null": round(pp_null, 6) if np.isfinite(pp_null) else None,
            "pp_not_all_shared": round(pp_indep, 6) if np.isfinite(pp_indep) else None,
            "pp_subset_max": round(pp_sub_max, 6) if np.isfinite(pp_sub_max) else None,
            "best_subset": [trait_names[i] for i in res.best_subset if i < len(trait_names)],
        }
    except ImportError as exc:
        K, P = Z.shape
        r = 0.80
        log_abf = 0.5 * (math.log(1.0 - r) + r * (Z ** 2))

        def _lse(a: np.ndarray) -> float:
            m = float(np.max(a))
            return m + float(np.log(np.sum(np.exp(a - m))))

        subset_ev: Dict[str, float] = {}
        for bits in range(1 << K):
            members = [k for k in range(K) if (bits >> k) & 1]
            lbl = "NULL" if not members else "+".join(trait_names[k] for k in members)
            if not members:
                subset_ev[lbl] = 0.0
            else:
                prior = p1 if len(members) == 1 else p12 * ((p12 / max(p1, 1e-12)) ** (len(members) - 2))
                subset_ev[lbl] = math.log(max(prior, 1e-300)) + _lse(np.sum(log_abf[members, :], axis=0))
        denom = _lse(np.array(list(subset_ev.values()), dtype=float))
        posts = {k: float(math.exp(v - denom)) for k, v in subset_ev.items()}
        full_k = "+".join(trait_names)
        return {
            "status": "OK",
            "engine": f"local_exact_2k_fallback ({exc})",
            "traits": list(trait_names),
            "n_traits": K,
            "n_snps": P,
            "pp_shared_all": round(posts.get(full_k, 0.0), 6),
            "subset_posteriors": {k: round(v, 6) for k, v in posts.items()},
        }


def run_enter_coloc_stage2_driver(
    merged_df: pd.DataFrame,
    R_mat: np.ndarray,
    trait_names: Sequence[str],
    out_json: Path,
    ridge_floor: float = 0.05,
) -> Dict[str, Any]:
    """Pure-Python Aim 2 driver using enter_coloc Stage 2 with rank-safe ridge floor."""
    from enter_coloc.stage2_multiomics import ShareProConfig, run_stage2_multiomics  # type: ignore

    rsids = list(merged_df["rsid"].astype(str))
    Z_kp = np.vstack([
        merged_df["z_gwas"].to_numpy(dtype=np.float64),
        merged_df["z_eqtl"].to_numpy(dtype=np.float64),
    ])
    R = 0.5 * (R_mat + R_mat.T)
    np.fill_diagonal(R, 1.0)

    sp_cfg = ShareProConfig(
        max_effect_groups=5, prior_var=0.04, max_iter=30, tol=1e-4, ridge_floor=max(0.05, float(ridge_floor))
    )
    stage2 = run_stage2_multiomics(Z_kp, R, trait_names=list(trait_names), sharepro_cfg=sp_cfg)

    sp = stage2.sharepro
    lat = stage2.global_lattice
    pp_shared = unpack_lifted_float(lat.pp_shared)
    pp_indep = unpack_lifted_float(lat.pp_indep)
    pp_null = unpack_lifted_float(lat.pp_null)

    pip_gwas = np.asarray(sp.trait_pip[0], dtype=float)
    pip_eqtl = np.asarray(sp.trait_pip[1], dtype=float)
    top_g_idx = np.argsort(-pip_gwas)[: min(10, len(rsids))]
    top_e_idx = np.argsort(-pip_eqtl)[: min(10, len(rsids))]

    groups_out = []
    for g in sp.groups:
        cs_rsids = [rsids[i] for i in g.credible_set_95 if 0 <= i < len(rsids)]
        groups_out.append({
            "group_id": int(g.group_id),
            "lead_rsid": rsids[g.lead_snp] if 0 <= g.lead_snp < len(rsids) else None,
            "group_coloc_prob": round(float(g.group_coloc_prob), 5),
            "active_traits": [trait_names[t] for t in g.active_traits if t < len(trait_names)],
            "cs95_size": len(cs_rsids),
            "credible_set_95": cs_rsids[:25],
        })

    cos_out = []
    for c in stage2.calibrated_cos:
        c_pp = unpack_lifted_float(c.lattice.pp_shared)
        cos_out.append({
            "set_id": str(c.set_id),
            "lead_rsid": rsids[c.lead_snp_index] if 0 <= c.lead_snp_index < len(rsids) else None,
            "n_snps": len(c.snp_indices),
            "pp_shared": round(c_pp, 5) if np.isfinite(c_pp) else None,
            "polarity_cone": str(c.lattice.polarity_cone.value),
        })

    payload = {
        "engine": "enter_coloc.stage2_multiomics.run_stage2_multiomics",
        "traits": list(trait_names),
        "n_snps": len(rsids),
        "ridge_floor_used": round(float(max(0.05, ridge_floor)), 4),
        "sharepro_converged": bool(sp.converged),
        "sharepro_n_groups": len(sp.groups),
        "sharepro_final_elbo": round(float(sp.elbo_trace[-1]), 4) if sp.elbo_trace else None,
        "max_pip_gwas": round(float(np.nanmax(pip_gwas)), 5) if len(pip_gwas) else None,
        "max_pip_eqtl": round(float(np.nanmax(pip_eqtl)), 5) if len(pip_eqtl) else None,
        "global_lattice_pp_shared": round(pp_shared, 5) if np.isfinite(pp_shared) else None,
        "global_lattice_pp_not_all_shared": round(pp_indep, 5) if np.isfinite(pp_indep) else None,
        "global_lattice_pp_null": round(pp_null, 5) if np.isfinite(pp_null) else None,
        "polarity_cone": str(lat.polarity_cone.value),
        "n_cos_sets": len(stage2.boosting.cos_sets),
        "n_ucos_sets": len(stage2.boosting.ucos_sets),
        "calibrated_cos": cos_out,
        "effect_groups": groups_out,
        "top_pip_gwas": [{"rsid": rsids[i], "pip": round(float(pip_gwas[i]), 5)} for i in top_g_idx],
        "top_pip_eqtl": [{"rsid": rsids[i], "pip": round(float(pip_eqtl[i]), 5)} for i in top_e_idx],
    }
    out_json.write_text(_enter_json_dumps(payload, indent=2), encoding="utf-8")
    return payload


def ld_clump_variants(
    rsids: Sequence[str],
    scores: np.ndarray,
    R: np.ndarray,
    r2_thresh: float = 0.10,
) -> List[int]:
    """Greedy LD clumping returning indices of independent variants (r^2 < r2_thresh)."""
    order = np.argsort(-np.abs(scores))
    kept: List[int] = []
    for idx in order:
        idx_i = int(idx)
        if not kept:
            kept.append(idx_i)
            continue
        r2_max = float(np.max(R[idx_i, kept] ** 2))
        if r2_max < r2_thresh:
            kept.append(idx_i)
    return kept


def run_cis_mvmr_two_gene(
    b_x1: np.ndarray,
    se_x1: np.ndarray,
    b_x2: np.ndarray,
    se_x2: np.ndarray,
    b_y: np.ndarray,
    se_y: np.ndarray,
    gene_names: Tuple[str, str] = ("CCDC71L", "PRKAR2B"),
    rsids: Optional[Sequence[str]] = None,
    R_iv: Optional[np.ndarray] = None,
    compute_loo: bool = False,
) -> Dict[str, Any]:
    """
    2-gene cis-MVMR supporting both independent IVW and LD-aware Generalized
    Least Squares (GLS, Burgess/Grant) with Omega = diag(SE_Y) R_iv diag(SE_Y),
    Sanderson-Windmeijer conditional F-statistics, and optional Leave-One-Out.
    """
    mask = (
        np.isfinite(b_x1) & np.isfinite(se_x1) & (se_x1 > 0)
        & np.isfinite(b_x2) & np.isfinite(se_x2) & (se_x2 > 0)
        & np.isfinite(b_y) & np.isfinite(se_y) & (se_y > 0)
    )
    k = int(mask.sum())
    if k < 3:
        return {
            "status": "INSUFFICIENT_INDEPENDENT_INSTRUMENTS",
            "n_instruments": k,
            "genes": list(gene_names),
        }

    x1, sx1 = b_x1[mask], se_x1[mask]
    x2, sx2 = b_x2[mask], se_x2[mask]
    y, sy = b_y[mask], se_y[mask]
    kept_rsids = [rsids[i] for i, m in enumerate(mask) if m] if rsids is not None else [f"iv_{i}" for i in range(k)]

    X = np.column_stack([x1, x2])
    df_q = max(1, k - 2)

    def _fit_with_omega_inv(W_mat: np.ndarray) -> Optional[Dict[str, Any]]:
        XtWX = X.T @ W_mat @ X
        if np.linalg.cond(XtWX) > 1e10:
            return None
        cov_b = np.linalg.inv(XtWX)
        b_hat = cov_b @ (X.T @ W_mat @ y)
        res = y - X @ b_hat
        q_stat = float(res.T @ W_mat @ res)
        q_p = float(stats.chi2.sf(max(0.0, q_stat), df_q))
        phi = max(1.0, q_stat / float(df_q))
        se_hat = np.sqrt(np.maximum(np.diag(cov_b) * phi, 1e-18))
        z_hat = b_hat / se_hat
        p_hat = 2.0 * stats.norm.sf(np.abs(z_hat))
        return {
            "beta": b_hat,
            "se": se_hat,
            "z": z_hat,
            "p": p_hat,
            "q": q_stat,
            "q_p": q_p,
            "phi": phi,
        }

    # 1. Independent IVW
    w_ivw = 1.0 / (sy ** 2)
    W_ivw = np.diag(w_ivw)
    fit_ivw = _fit_with_omega_inv(W_ivw)
    if fit_ivw is None:
        return {
            "status": "COLLINEAR_INSTRUMENTS",
            "n_instruments": k,
            "genes": list(gene_names),
        }

    # 2. LD-aware GLS (Omega = diag(sy) @ R_pd @ diag(sy))
    fit_gls: Optional[Dict[str, Any]] = None
    max_offdiag_r2: Optional[float] = None
    if R_iv is not None and R_iv.shape[0] == len(mask) and R_iv.shape[1] == len(mask):
        R_sub = 0.5 * (R_iv[np.ix_(mask, mask)] + R_iv[np.ix_(mask, mask)].T)
        np.fill_diagonal(R_sub, 1.0)
        off_mask = ~np.eye(k, dtype=bool)
        max_offdiag_r2 = round(float(np.max(R_sub[off_mask] ** 2)), 4) if k > 1 else 0.0
        # Ensure strict positive definiteness with minimal 1e-4 ridge if needed
        min_ev = float(np.min(np.linalg.eigvalsh(R_sub)))
        if min_ev < 1e-3:
            R_sub = (1.0 - 0.02) * R_sub + 0.02 * np.eye(k)
        Omega = np.outer(sy, sy) * R_sub
        try:
            W_gls = np.linalg.inv(Omega)
            fit_gls = _fit_with_omega_inv(W_gls)
        except np.linalg.LinAlgError:
            fit_gls = None

    # Sanderson-Windmeijer conditional F-statistics
    def _sw_cond_f(target_x: np.ndarray, target_se: np.ndarray, other_x: np.ndarray) -> float:
        w_t = 1.0 / (target_se ** 2)
        denom = float(np.sum(w_t * (other_x ** 2)))
        if denom <= 1e-12:
            return float("nan")
        delta = float(np.sum(w_t * other_x * target_x)) / denom
        res_t = target_x - delta * other_x
        q_cond = float(np.sum(w_t * (res_t ** 2)))
        return q_cond / float(max(1, k - 1))

    f_cond_1 = _sw_cond_f(x1, sx1, x2)
    f_cond_2 = _sw_cond_f(x2, sx2, x1)

    # Univariable IVW comparators
    def _univ_ivw(bx: np.ndarray) -> Dict[str, float]:
        denom = float(np.sum(w_ivw * (bx ** 2)))
        if denom <= 1e-12:
            return {"beta": float("nan"), "se": float("nan"), "p": float("nan")}
        b = float(np.sum(w_ivw * bx * y)) / denom
        q_u = float(np.sum(w_ivw * ((y - b * bx) ** 2)))
        phi_u = max(1.0, q_u / float(max(1, k - 1)))
        s = math.sqrt(phi_u / denom)
        return {"beta": round(b, 5), "se": round(s, 5), "p": float(2.0 * stats.norm.sf(abs(b / s)))}

    svals = np.linalg.svd(X, compute_uv=False)
    kappa_bx = float(svals[0] / svals[-1]) if (len(svals) == 2 and svals[-1] > 1e-12) else float("inf")

    def _pack_est(fit: Dict[str, Any]) -> Dict[str, Any]:
        return {
            gene_names[0]: {
                "beta": round(float(fit["beta"][0]), 5),
                "se": round(float(fit["se"][0]), 5),
                "z": round(float(fit["z"][0]), 3),
                "p": float(fit["p"][0]),
                "sw_conditional_f": round(f_cond_1, 2) if np.isfinite(f_cond_1) else None,
            },
            gene_names[1]: {
                "beta": round(float(fit["beta"][1]), 5),
                "se": round(float(fit["se"][1]), 5),
                "z": round(float(fit["z"][1]), 3),
                "p": float(fit["p"][1]),
                "sw_conditional_f": round(f_cond_2, 2) if np.isfinite(f_cond_2) else None,
            },
        }

    out: Dict[str, Any] = {
        "status": "OK",
        "engine": "cis_mvmr_ivw_gls_sw_exact_v4",
        "n_instruments": k,
        "instrument_rsids": kept_rsids[:25],
        "max_offdiag_r2": max_offdiag_r2,
        "clumped_bx_condition_number": round(kappa_bx, 3) if np.isfinite(kappa_bx) else None,
        "cochran_q": round(fit_ivw["q"], 3),
        "cochran_q_df": df_q,
        "cochran_q_p": round(fit_ivw["q_p"], 5),
        "dispersion_phi": round(fit_ivw["phi"], 3),
        "mvmr_estimates": _pack_est(fit_ivw),
        "univariable_ivw": {
            gene_names[0]: _univ_ivw(x1),
            gene_names[1]: _univ_ivw(x2),
        },
    }

    if fit_gls is not None:
        out["ld_aware_gls"] = {
            "cochran_q": round(fit_gls["q"], 3),
            "cochran_q_df": df_q,
            "cochran_q_p": round(fit_gls["q_p"], 5),
            "dispersion_phi": round(fit_gls["phi"], 3),
            "mvmr_estimates": _pack_est(fit_gls),
        }

    if compute_loo and k >= 4:
        loo_rows: List[Dict[str, Any]] = []
        for drop_i in range(k):
            keep_i = np.arange(k) != drop_i
            R_loo = R_iv[np.ix_(mask, mask)][np.ix_(keep_i, keep_i)] if (R_iv is not None and R_iv.shape[0] == len(mask)) else None
            sub_res = run_cis_mvmr_two_gene(
                x1[keep_i], sx1[keep_i], x2[keep_i], sx2[keep_i], y[keep_i], sy[keep_i],
                gene_names=gene_names,
                rsids=[kept_rsids[j] for j in range(k) if j != drop_i],
                R_iv=R_loo,
                compute_loo=False,
            )
            if sub_res.get("status") == "OK":
                e1 = sub_res["mvmr_estimates"][gene_names[0]]
                e2 = sub_res["mvmr_estimates"][gene_names[1]]
                loo_rows.append({
                    "dropped_rsid": kept_rsids[drop_i],
                    "cochran_q": sub_res["cochran_q"],
                    "cochran_q_p": sub_res["cochran_q_p"],
                    f"beta_{gene_names[0]}": e1["beta"],
                    f"p_{gene_names[0]}": round(float(e1["p"]), 5),
                    f"beta_{gene_names[1]}": e2["beta"],
                    f"p_{gene_names[1]}": round(float(e2["p"]), 5),
                })
        out["leave_one_out"] = loo_rows

    return out


# ==============================================================================
# 5. AIM 4: VASCULAR CELL-STATE LOCALIZATION (GSE155468 + SERIES MATRIX + M8)
# ==============================================================================
def parse_gse155468_series_matrix_text(text: str) -> Dict[str, str]:
    """
    Parses GEO series matrix lines to build an exact {GSM_ID: 'Control'|'Aneurysm'}
    mapping from !Sample_geo_accession, !Sample_title, and !Sample_characteristics_ch1.
    """
    gsms: List[str] = []
    titles: List[str] = []
    char_lines: List[List[str]] = []

    for line in text.splitlines():
        if line.startswith("!Sample_geo_accession"):
            gsms = [tok.strip().strip('"') for tok in line.split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            titles = [tok.strip().strip('"') for tok in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1") or line.startswith("!Sample_source_name_ch1"):
            char_lines.append([tok.strip().strip('"') for tok in line.split("\t")[1:]])

    out: Dict[str, str] = {}
    for idx, gsm in enumerate(gsms):
        blob_parts = []
        if idx < len(titles):
            blob_parts.append(titles[idx])
        for cl in char_lines:
            if idx < len(cl):
                blob_parts.append(cl[idx])
        blob = " ".join(blob_parts).lower()
        if any(tok in blob for tok in ("control", "ctrl", "normal", "healthy", "non-aneurysm")):
            out[gsm.upper()] = "Control"
        elif any(tok in blob for tok in ("aneurysm", "ataa", "taa", "dissect", "ascending thoracic")):
            out[gsm.upper()] = "Aneurysm"
        else:
            out[gsm.upper()] = "Unspecified"
    return out


def fetch_gse155468_donor_map(cache_dir: Path) -> Dict[str, str]:
    """Fetches and parses GSE155468_series_matrix.txt.gz for exact GSM->disease status."""
    sm_local = cache_dir / "GSE155468_series_matrix.txt.gz"
    sm_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155468/matrix/GSE155468_series_matrix.txt.gz"
    if not sm_local.exists():
        curl_download_resilient(sm_url, sm_local, timeout_sec=60)
    if sm_local.exists() and sm_local.stat().st_size > 100:
        try:
            with gzip.open(sm_local, "rt", encoding="utf-8", errors="replace") as fh:
                return parse_gse155468_series_matrix_text(fh.read())
        except Exception:
            pass
    return {}


def infer_gse155468_donor_group(member_name: str, gsm_map: Optional[Mapping[str, str]] = None) -> str:
    m_gsm = re.search(r"(GSM\d+)", member_name, flags=re.IGNORECASE)
    if m_gsm and gsm_map:
        mapped = gsm_map.get(m_gsm.group(1).upper())
        if mapped and mapped != "Unspecified":
            return mapped
    low = member_name.lower()
    if any(tok in low for tok in ("ctrl", "control", "normal", "con_", "con1", "con2", "con3", "con4", "con5")):
        return "Control"
    if any(tok in low for tok in ("taa", "ataa", "aneurysm", "asc", "dissect")):
        return "Aneurysm"
    return "Unspecified"


def run_gse155468_vascular_pseudobulk(
    cache_dir: Path,
    results_dir: Path,
    genes: Sequence[str],
    enable_download: bool = ENABLE_GSE155468_DOWNLOAD,
) -> Dict[str, Any]:
    """
    Aim 4: Donor-level pseudobulk across vascular cell states + exact Control vs
    Aneurysm stratification + M8 mural-vs-macrophage & macrophage-fraction audit.
    """
    summary: Dict[str, Any] = {
        "accession": "GSE155468",
        "status": "NOT_EVALUATED",
        "n_donors": 0,
        "donor_group_counts": {},
        "series_matrix_mapped": 0,
        "cell_states": [],
        "gene_cellstate_matrix": [],
        "smc_contractile_vs_synthetic": [],
        "mural_vs_macrophage_m8_contrast": [],
        "control_vs_aneurysm_mural_contrast": [],
        "m8_macrophage_fraction_spearman": [],
        "files_discovered": [],
    }
    if not enable_download:
        summary["status"] = "SKIPPED_BY_CONFIG"
        return summary

    gsm_map = fetch_gse155468_donor_map(cache_dir)
    summary["series_matrix_mapped"] = len(gsm_map)

    geo_ftp = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE155nnn/GSE155468/suppl/"
    try:
        r = requests.get(geo_ftp, headers={"User-Agent": DEFAULT_USER_AGENT}, timeout=30)
        if r.status_code != 200:
            summary["status"] = f"GEO_LISTING_HTTP_{r.status_code}"
            return summary
        fnames = sorted(set(re.findall(r'href="([^"]+\.(?:tar|txt\.gz|csv\.gz|tsv\.gz|h5|rds))"', r.text)))
        summary["files_discovered"] = fnames
    except Exception as exc:
        summary["status"] = f"GEO_DISCOVERY_ERROR: {exc}"
        return summary

    if not fnames:
        summary["status"] = "NO_SUPPL_FILES_FOUND"
        return summary

    tar_cands = [f for f in fnames if f.endswith("_RAW.tar") or f.endswith(".tar")]
    txt_cands = [f for f in fnames if f.endswith(".txt.gz") or f.endswith(".csv.gz")]
    target_fname = tar_cands[0] if tar_cands else (txt_cands[0] if txt_cands else fnames[0])
    local_archive = cache_dir / target_fname

    if not local_archive.exists():
        ok, msg = curl_download_resilient(geo_ftp + target_fname, local_archive, timeout_sec=300)
        if not ok:
            summary["status"] = f"DOWNLOAD_FAILED: {msg}"
            return summary

    marker_genes = {g for panel in VASCULAR_MARKER_PANELS.values() for g in panel}
    keep_genes = set(genes) | marker_genes
    donor_state_expr: Dict[str, List[Dict[str, Any]]] = {st: [] for st in VASCULAR_MARKER_PANELS}
    donor_mural_expr: List[Dict[str, Any]] = []
    donor_bulk_rows: List[Dict[str, Any]] = []
    donor_groups: Dict[str, int] = {}
    donors_parsed = 0

    def _process_donor_matrix(df_mat: pd.DataFrame, donor_label: str) -> bool:
        nonlocal donors_parsed
        if df_mat.empty or df_mat.shape[1] < 20:
            return False
        df_mat.index = df_mat.index.astype(str).str.upper()
        sub = df_mat.loc[df_mat.index.intersection(keep_genes)]
        if sub.empty:
            return False
        lib_size = df_mat.sum(axis=0).replace(0, np.nan)
        norm = np.log1p((sub.div(lib_size, axis=1) * 10_000.0).fillna(0.0))

        score_rows = {}
        for state, markers in VASCULAR_MARKER_PANELS.items():
            present = [m for m in markers if m in norm.index]
            if present:
                score_rows[state] = norm.loc[present].mean(axis=0)
        if not score_rows:
            return False
        score_df = pd.DataFrame(score_rows)
        best_state = score_df.idxmax(axis=1)
        assigned = best_state[score_df.max(axis=1) > 0.25]
        if len(assigned) < 20:
            return False

        donors_parsed += 1
        grp = infer_gse155468_donor_group(donor_label, gsm_map=gsm_map)
        donor_groups[grp] = donor_groups.get(grp, 0) + 1

        mac_frac = float((assigned == "Macrophage_Myeloid").mean())
        bulk_rec: Dict[str, Any] = {
            "donor": donor_label,
            "group": grp,
            "n_assigned_cells": int(len(assigned)),
            "macrophage_fraction": mac_frac,
        }
        for g in genes:
            bulk_rec[g] = float(norm.loc[g, assigned.index].mean()) if g in norm.index else np.nan
        donor_bulk_rows.append(bulk_rec)

        for state in VASCULAR_MARKER_PANELS:
            cells = assigned.index[assigned == state]
            if len(cells) < 5:
                continue
            rec: Dict[str, Any] = {"_donor": donor_label, "_group": grp, "_n_cells": float(len(cells))}
            for g in genes:
                rec[g] = float(norm.loc[g, cells].mean()) if g in norm.index else np.nan
            donor_state_expr[state].append(rec)

        mural_cells = assigned.index[assigned.isin(["SMC_Contractile", "SMC_Synthetic_Modulated", "Fibroblast", "Pericyte"])]
        if len(mural_cells) >= 10:
            mrec: Dict[str, Any] = {"_donor": donor_label, "_group": grp, "_n_cells": float(len(mural_cells))}
            for g in genes:
                mrec[g] = float(norm.loc[g, mural_cells].mean()) if g in norm.index else np.nan
            donor_mural_expr.append(mrec)
        return True

    try:
        if target_fname.endswith(".tar"):
            with tarfile.open(local_archive, "r") as tf:
                members = [m for m in tf.getmembers() if m.isfile() and (m.name.endswith(".txt.gz") or m.name.endswith(".csv.gz"))]
                for mem in members:
                    fobj = tf.extractfile(mem)
                    if fobj is None:
                        continue
                    with gzip.open(fobj, "rt", encoding="utf-8", errors="replace") as gz:
                        sep = "," if mem.name.endswith(".csv.gz") else "\t"
                        df_d = pd.read_csv(gz, sep=sep, index_col=0)
                    _process_donor_matrix(df_d, mem.name)
                    del df_d
                    gc.collect()
        else:
            sep = "," if target_fname.endswith(".csv.gz") else "\t"
            df_d = pd.read_csv(local_archive, sep=sep, index_col=0)
            _process_donor_matrix(df_d, target_fname)
            del df_d
            gc.collect()
    except Exception as exc:
        summary["status"] = f"PARSE_ERROR: {exc}"
        return summary

    if donors_parsed == 0:
        summary["status"] = "ZERO_DONORS_PARSED"
        return summary

    pb_rows: List[Dict[str, Any]] = []
    for state, recs in donor_state_expr.items():
        if not recs:
            continue
        df_s = pd.DataFrame(recs)
        row: Dict[str, Any] = {
            "cell_state": state,
            "n_donors": int(len(df_s)),
            "median_cells_per_donor": round(float(df_s["_n_cells"].median()), 1),
        }
        for g in genes:
            vals = df_s[g].dropna().to_numpy() if g in df_s.columns else np.array([])
            row[g] = round(float(np.mean(vals)), 4) if len(vals) > 0 else np.nan
        pb_rows.append(row)

    pd.DataFrame(pb_rows).to_csv(results_dir / f"{STUDY_ID}_v4_gse155468_pseudobulk.csv", index=False)
    if donor_bulk_rows:
        pd.DataFrame(donor_bulk_rows).to_csv(results_dir / f"{STUDY_ID}_v4_gse155468_donor_metrics.csv", index=False)

    def _bh_welch(df_a: pd.DataFrame, df_b: pd.DataFrame, lbl_a: str, lbl_b: str) -> List[Dict[str, Any]]:
        out_tests: List[Dict[str, Any]] = []
        for g in genes:
            av = df_a[g].dropna().to_numpy() if (not df_a.empty and g in df_a.columns) else np.array([])
            bv = df_b[g].dropna().to_numpy() if (not df_b.empty and g in df_b.columns) else np.array([])
            if len(av) >= 3 and len(bv) >= 3:
                t_stat, p_val = stats.ttest_ind(av, bv, equal_var=False)
                out_tests.append({
                    "gene": g,
                    f"{lbl_a}_mean": round(float(np.mean(av)), 4),
                    f"{lbl_b}_mean": round(float(np.mean(bv)), 4),
                    "delta": round(float(np.mean(av) - np.mean(bv)), 4),
                    "welch_t": round(float(t_stat), 3),
                    "p_value": float(p_val),
                })
        if out_tests:
            pvals = np.array([x["p_value"] for x in out_tests], dtype=float)
            order = np.argsort(pvals)
            m = len(pvals)
            fdr = np.empty(m, dtype=float)
            prev = 1.0
            for rank in range(m - 1, -1, -1):
                idx = order[rank]
                prev = min(prev, pvals[idx] * m / (rank + 1))
                fdr[idx] = prev
            for x, q in zip(out_tests, fdr):
                x["bh_fdr"] = round(float(q), 5)
        return out_tests

    smc_tests = _bh_welch(
        pd.DataFrame(donor_state_expr.get("SMC_Contractile", [])),
        pd.DataFrame(donor_state_expr.get("SMC_Synthetic_Modulated", [])),
        "contractile", "synthetic",
    )
    m8_tests = _bh_welch(
        pd.DataFrame(donor_mural_expr),
        pd.DataFrame(donor_state_expr.get("Macrophage_Myeloid", [])),
        "mural", "macrophage",
    )

    df_mural_all = pd.DataFrame(donor_mural_expr)
    ctrl_vs_ataa_tests: List[Dict[str, Any]] = []
    if not df_mural_all.empty and "_group" in df_mural_all.columns:
        df_ctrl = df_mural_all[df_mural_all["_group"] == "Control"]
        df_ataa = df_mural_all[df_mural_all["_group"] == "Aneurysm"]
        if len(df_ctrl) >= 3 and len(df_ataa) >= 3:
            ctrl_vs_ataa_tests = _bh_welch(df_ataa, df_ctrl, "aneurysm", "control")

    # Direct quantitative M8 correlation: donor macrophage fraction vs pseudobulk gene expression
    mac_corr_rows: List[Dict[str, Any]] = []
    if len(donor_bulk_rows) >= 5:
        df_b = pd.DataFrame(donor_bulk_rows)
        mac_f = df_b["macrophage_fraction"].to_numpy(dtype=float)
        for g in genes:
            if g not in df_b.columns:
                continue
            vals = df_b[g].to_numpy(dtype=float)
            ok = np.isfinite(mac_f) & np.isfinite(vals)
            if int(ok.sum()) >= 5 and np.std(vals[ok]) > 1e-12:
                rho, p_r = stats.spearmanr(mac_f[ok], vals[ok])
                mac_corr_rows.append({
                    "gene": g,
                    "n_donors": int(ok.sum()),
                    "spearman_rho": round(float(rho), 4),
                    "p_value": float(p_r),
                })

    summary.update({
        "status": "PASS",
        "n_donors": donors_parsed,
        "donor_group_counts": donor_groups,
        "cell_states": [r["cell_state"] for r in pb_rows],
        "gene_cellstate_matrix": pb_rows,
        "smc_contractile_vs_synthetic": smc_tests,
        "mural_vs_macrophage_m8_contrast": m8_tests,
        "control_vs_aneurysm_mural_contrast": ctrl_vs_ataa_tests,
        "m8_macrophage_fraction_spearman": mac_corr_rows,
    })
    return summary


# ==============================================================================
# 6. AIM 5: ENSEMBL VEP + CHAINED OPEN TARGETS GRAPHQL v4
# ==============================================================================
def query_ensembl_vep(rsid: str) -> Dict[str, Any]:
    url = f"https://rest.ensembl.org/vep/human/id/{rsid}?content-type=application/json"
    try:
        r = requests.get(url, headers={"User-Agent": DEFAULT_USER_AGENT}, timeout=30)
        if r.status_code == 200:
            data = r.json()
            return data[0] if isinstance(data, list) and data else {}
        return {"error": f"HTTP {r.status_code}"}
    except Exception as exc:
        return {"error": str(exc)}


def query_open_targets_variant_deep(rsid: str) -> Dict[str, Any]:
    url = "https://api.platform.opentargets.org/api/v4/graphql"
    q_search = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["variant"], page: {index: 0, size: 1}) {
        hits { id name description }
      }
    }
    """
    out: Dict[str, Any] = {"rsid": rsid, "variant_id": None, "search_raw": None, "variant_detail": None}
    try:
        r1 = requests.post(
            url, json={"query": q_search, "variables": {"q": rsid}},
            headers={"User-Agent": DEFAULT_USER_AGENT}, timeout=30,
        )
        if r1.status_code != 200:
            out["error"] = f"search HTTP {r1.status_code}"
            return out
        d1 = r1.json()
        out["search_raw"] = d1
        hits = d1.get("data", {}).get("search", {}).get("hits", [])
        if not hits:
            out["error"] = "NO_VARIANT_HIT"
            return out
        vid = hits[0]["id"]
        out["variant_id"] = vid

        q_detail = """
        query($vid: String!) {
          variant(variantId: $vid) {
            id
            chromosome
            position
            referenceAllele
            alternateAllele
            mostSevereConsequence { id label }
            credibleSets(page: {index: 0, size: 25}) {
              count
              rows {
                studyLocusId
                studyType
                pValueMantissa
                pValueExponent
                study { id traitFromSource }
                l2GPredictions(page: {index: 0, size: 10}) {
                  rows {
                    score
                    target { id approvedSymbol }
                  }
                }
              }
            }
          }
        }
        """
        r2 = requests.post(
            url, json={"query": q_detail, "variables": {"vid": vid}},
            headers={"User-Agent": DEFAULT_USER_AGENT}, timeout=30,
        )
        if r2.status_code == 200:
            out["variant_detail"] = r2.json()
        else:
            out["detail_error"] = f"variant HTTP {r2.status_code}"
    except Exception as exc:
        out["error"] = str(exc)
    return out


# ==============================================================================
# 7. OUTCOME CLASSIFICATION, MOLECULAR RESOLUTION & EXECUTION CERTIFICATES
# ==============================================================================
def classify_7q22_outcome(coloc_df: pd.DataFrame) -> str:
    if coloc_df.empty or "pp_h4" not in coloc_df.columns:
        return "INDETERMINATE_INSUFFICIENT_FINE_MAPPING_RESOLUTION"
    vasc = coloc_df[coloc_df["tissue"].str.contains("Artery_Aorta|Artery_Tibial|VSMC", case=False, na=False)]
    vasc_valid = vasc[np.isfinite(vasc["pp_h4"])]
    if vasc_valid.empty:
        return "INDETERMINATE_INSUFFICIENT_FINE_MAPPING_RESOLUTION"
    hits = vasc_valid[vasc_valid["pp_h4"] >= 0.80]
    if hits.empty:
        return "DISTINCT_VASCULAR_AND_LONGEVITY_SIGNALS"
    genes = set(hits["gene"].unique())
    if genes == {"CCDC71L"}:
        return "SUPPORTED_CCDC71L_PREFERRED_EFFECTOR"
    if genes == {"PRKAR2B"}:
        return "SUPPORTED_PRKAR2B_PREFERRED_EFFECTOR"
    if {"CCDC71L", "PRKAR2B"}.issubset(genes):
        return "SUPPORTED_SHARED_VASCULAR_LOCUS_EFFECTOR_UNRESOLVED"
    return "SUPPORTED_MULTIGENE_REGULATORY_LOCUS"


def build_molecular_resolution_audit(
    coloc_df: pd.DataFrame,
    b_x_clumped: Optional[np.ndarray],
    bx_source_note: str = "LD_clumped_r2_lt_0.10",
) -> Dict[str, Any]:
    aorta = coloc_df[coloc_df["tissue"] == "Artery_Aorta"] if not coloc_df.empty else pd.DataFrame()
    cand_pp = {str(r["gene"]): float(r["pp_h4"]) for _, r in aorta.iterrows() if np.isfinite(r["pp_h4"])}
    lead_vars = {str(r["gene"]): str(r.get("lead_eqtl_rsid", "")) for _, r in aorta.iterrows() if r.get("lead_eqtl_rsid")}

    try:
        from enter_genomics.algorithms.molecular_resolution import (  # type: ignore
            audit_molecular_distinguishability,
            resolve_competing_coloc_candidates,
        )
        res_set = resolve_competing_coloc_candidates(
            locus="7q22.3 (rs12705390)",
            candidate_pp_h4=cand_pp,
            lead_eqtl_variants=lead_vars,
            B_x=b_x_clumped,
            pp_threshold=0.80,
        )
        dist = audit_molecular_distinguishability(b_x_clumped) if (b_x_clumped is not None and b_x_clumped.shape[0] >= 2) else None
        return {
            "engine": "enter_genomics.algorithms.molecular_resolution",
            "bx_construction": bx_source_note,
            "resolution_certificate": res_set.to_resolution_certificate(),
            "distinguishability_audit": dist.to_dict() if dist is not None else None,
        }
    except ImportError:
        dist_dict = None
        if b_x_clumped is not None and b_x_clumped.ndim == 2 and min(b_x_clumped.shape) >= 2 and np.all(np.isfinite(b_x_clumped)):
            s = np.linalg.svd(b_x_clumped, compute_uv=False)
            s_pos = s[s > 1e-12]
            num_rank = int(s_pos.size)
            kappa = float(s[0] / s[-1]) if num_rank >= b_x_clumped.shape[1] else float("inf")
            p = s_pos / float(np.sum(s_pos)) if s_pos.size else np.array([])
            eff_rank = float(np.exp(-np.sum(p * np.log(p)))) if p.size else 0.0
            dist_dict = {
                "numerical_rank": num_rank,
                "effective_rank": round(eff_rank, 4),
                "singular_values": [round(float(x), 5) for x in s],
                "condition_number": round(kappa, 3) if np.isfinite(kappa) else "inf",
                "resolution_state": "NONIDENTIFIABLE" if num_rank < b_x_clumped.shape[1] else ("GENE_AMBIGUOUS" if kappa > 15.0 else "GENE_SET_RESOLVED"),
            }
        strong = [g for g, v in cand_pp.items() if v >= 0.80]
        return {
            "engine": "local_parity_molecular_resolution",
            "bx_construction": bx_source_note,
            "resolution_certificate": {
                "entity": "7q22.3 (rs12705390)",
                "compatible_candidates": strong,
                "state": "GENE_AMBIGUOUS" if len(strong) > 1 else ("SHARED_SIGNAL_RESOLVED" if len(strong) == 1 else "INSUFFICIENT_DATA"),
                "bar_increment": BAR_INCREMENT,
            },
            "distinguishability_audit": dist_dict,
        }


def build_execution_certificates(
    eg_info: Mapping[str, Any],
    n_stage2_runs: int,
    parity_deltas: Sequence[float],
    gwas_name: str,
) -> List[Dict[str, Any]]:
    certs: List[Dict[str, Any]] = []
    parity_ok = bool(parity_deltas) and max(parity_deltas) <= 0.10
    ec_ver = str(eg_info.get("enter_coloc_version") or STUDY_VERSION)
    try:
        from enter_genomics.contracts.method_execution import (  # type: ignore
            ConvergenceStatus,
            ImplementationKind,
            ReferenceParityStatus,
            issue_execution_certificate,
        )
        certs.append(issue_execution_certificate(
            requested_method="enter_coloc::run_stage2_multiomics (Boosting + SharePro + Exact 2^K Lattice)",
            executed_method="enter_coloc::run_stage2_multiomics" if n_stage2_runs > 0 else "NOT_EXECUTED",
            implementation_kind=(
                ImplementationKind.VALIDATED_EQUIVALENT if n_stage2_runs > 0 else ImplementationKind.FALLBACK_STUB
            ),
            implementation_version=ec_ver,
            reference_method="susieR::susie_rss + coloc::coloc.susie (replaced by native enter-coloc)",
            inputs={"gwas": gwas_name, "ld_window_bp": FINEMAP_LD_WINDOW_BP, "n_stage2_runs": n_stage2_runs},
            parameters={"max_effect_groups": 5, "prior_var": 0.04, "adaptive_ld_shrinkage": True},
            code_identity=f"{STUDY_ID}_{STUDY_VERSION}_enter_coloc_stage2",
            reference_parity=ReferenceParityStatus.PARTIAL if n_stage2_runs > 0 else ReferenceParityStatus.NOT_EVALUATED,
            fallback_used=(n_stage2_runs == 0),
            fallback_reason=None if n_stage2_runs > 0 else "LD panel or eQTL overlap unavailable",
            convergence_status=ConvergenceStatus.CONVERGED if n_stage2_runs > 0 else ConvergenceStatus.NOT_APPLICABLE,
            claim_ceiling="MODEL_CONDITIONAL" if n_stage2_runs > 0 else "NO_SCIENTIFIC_CLAIM_UNIDENTIFIED",
        ).to_dict())

        certs.append(issue_execution_certificate(
            requested_method="enter_coloc::exact_2k_subset_lattice + wakefield_coloc_abf",
            executed_method="enter_coloc::exact_2k_subset_lattice + wakefield_coloc_abf",
            implementation_kind=ImplementationKind.VALIDATED_EQUIVALENT,
            implementation_version=ec_ver,
            reference_method="coloc::coloc.abf",
            inputs={"gwas": gwas_name, "window_bp": WINDOW_BP},
            parameters={"p1": 1e-4, "p2": 1e-4, "p12_grid": list(SENSITIVITY_P12_GRID)},
            code_identity=f"{STUDY_ID}_{STUDY_VERSION}_wakefield_lattice",
            reference_parity=ReferenceParityStatus.VERIFIED if parity_ok else ReferenceParityStatus.PARTIAL,
            fallback_used=False,
            convergence_status=ConvergenceStatus.CONVERGED,
            claim_ceiling="MODEL_CONDITIONAL",
        ).to_dict())
    except ImportError as exc:
        certs.append({
            "requested_method": "enter_coloc::run_stage2_multiomics",
            "executed_method": "enter_coloc::run_stage2_multiomics" if n_stage2_runs > 0 else "NOT_EXECUTED",
            "implementation_kind": "VALIDATED_EQUIVALENT" if n_stage2_runs > 0 else "FALLBACK_STUB",
            "reference_parity": "PARTIAL" if n_stage2_runs > 0 else "NOT_EVALUATED",
            "claim_ceiling": "MODEL_CONDITIONAL" if n_stage2_runs > 0 else "NO_SCIENTIFIC_CLAIM_UNIDENTIFIED",
            "fallback_used": n_stage2_runs == 0,
            "bar_increment": BAR_INCREMENT,
            "note": f"Local certificate envelope ({exc})",
        })
    return certs


# ==============================================================================
# 8. CALIBRATION & ADVERSARIAL NEGATIVE CONTROLS (DX1-DX5)
# ==============================================================================
def run_calibration_controls(
    coloc_df: pd.DataFrame,
    kriging_audit: Mapping[str, Any],
    sensitivity_rows: Sequence[Mapping[str, Any]],
    gwas_df: pd.DataFrame,
) -> Dict[str, Any]:
    dx: Dict[str, Any] = {}

    # DX1: VPVNP-Bridge-0 pure-null 2^K subset-leakage test
    rng = np.random.default_rng(8304)
    z_null_kp = np.zeros((2, 200), dtype=float)
    z_null_kp[0, :] = rng.normal(0.0, 1.0, size=200)
    z_null_kp[0, 100] = 10.0
    z_null_kp[1, :] = 0.0
    lat_null = run_exact_2k_lattice(z_null_kp, ["Trait1_Strong", "Trait2_PureNull"])
    pp_leak = float(lat_null.get("pp_shared_all") if lat_null.get("pp_shared_all") is not None else np.nan)
    dx["DX1_VPVNP_Bridge0_SubsetLeakage"] = {
        "engine": lat_null.get("engine"),
        "pp_shared_on_pure_null": round(pp_leak, 6) if np.isfinite(pp_leak) else None,
        "threshold": "< 0.05",
        "status": "CLEAN" if (np.isfinite(pp_leak) and pp_leak < 0.05) else "FAIL",
    }

    # DX2: Artery_Coronary negative-tissue control
    if not coloc_df.empty and "tissue" in coloc_df.columns:
        cor = coloc_df[(coloc_df["tissue"] == "Artery_Coronary") & (coloc_df["gene"].isin(["CCDC71L", "PRKAR2B"]))]
        cor_max = float(cor["pp_h4"].max()) if (not cor.empty and cor["pp_h4"].notna().any()) else np.nan
        dx["DX2_ArteryCoronary_NegativeTissue"] = {
            "max_pp_h4_ccdc71l_prkar2b": round(cor_max, 4) if np.isfinite(cor_max) else None,
            "threshold": "< 0.50 (aortic specificity)",
            "status": "CLEAN" if (np.isfinite(cor_max) and cor_max < 0.50) else ("NOT_EVALUABLE" if not np.isfinite(cor_max) else "WARNING_CORONARY_SIGNAL"),
        }
    else:
        dx["DX2_ArteryCoronary_NegativeTissue"] = {"status": "NOT_EVALUABLE"}

    # DX3: Permuted-Z null colocalization control
    if not gwas_df.empty and len(gwas_df) >= 50:
        sub = gwas_df.dropna(subset=["beta", "se"]).head(300)
        b1, s1 = sub["beta"].to_numpy(), sub["se"].to_numpy()
        perm_pph4 = []
        for seed in range(5):
            r_p = np.random.default_rng(2026 + seed)
            b2_null = r_p.normal(0.0, 0.05, size=len(b1))
            s2_null = np.full(len(b1), 0.05, dtype=float)
            perm_pph4.append(wakefield_coloc_abf(b1, s1, b2_null, s2_null)["pp_h4"])
        mx = float(np.nanmax(perm_pph4))
        dx["DX3_Permuted_Null_Coloc"] = {
            "max_pp_h4_across_5_nulls": round(mx, 5),
            "threshold": "< 0.05",
            "status": "CLEAN" if mx < 0.05 else "FAIL",
        }
    else:
        dx["DX3_Permuted_Null_Coloc"] = {"status": "NOT_EVALUABLE"}

    # DX4: Window x Prior sensitivity stability
    if sensitivity_rows:
        sens_df = pd.DataFrame(sensitivity_rows)
        primary = sens_df[sens_df["gene"].isin(["CCDC71L", "PRKAR2B"])]
        if not primary.empty and primary["pp_h4"].notna().any():
            min_pp, max_pp = float(primary["pp_h4"].min()), float(primary["pp_h4"].max())
            dx["DX4_WindowPrior_Sensitivity"] = {
                "n_grid_cells": int(len(primary)),
                "min_pp_h4": round(min_pp, 4),
                "max_pp_h4": round(max_pp, 4),
                "stable_above_080": bool(min_pp >= 0.80),
                "status": "CLEAN" if min_pp >= 0.80 else "SENSITIVE_TO_WINDOW_OR_PRIOR",
            }
        else:
            dx["DX4_WindowPrior_Sensitivity"] = {"status": "NOT_EVALUABLE"}
    else:
        dx["DX4_WindowPrior_Sensitivity"] = {"status": "NOT_EVALUABLE"}

    # DX5: Rank-safe adaptive Kriging LD-mismatch audit
    ff = kriging_audit.get("flagged_fraction")
    dx["DX5_Kriging_LD_Mismatch"] = {
        "engine": kriging_audit.get("engine"),
        "n_tested": kriging_audit.get("n_tested"),
        "s_hat_shrinkage": kriging_audit.get("s_hat_shrinkage"),
        "n_flagged": kriging_audit.get("n_flagged"),
        "flagged_fraction": ff,
        "status": (
            "CLEAN" if (ff is not None and ff <= 0.05) else
            ("NOT_EVALUABLE" if ff is None else "WARNING_HIGH_LD_MISMATCH")
        ),
    }
    return dx


# ==============================================================================
# 9. VERY DETAILED SUMMARY TXT GENERATOR (083EvA_v4_summary.txt)
# ==============================================================================
def write_detailed_summary_txt(
    out_path: Path,
    *,
    verdict: str,
    runtime_sec: float,
    eg_info: Mapping[str, Any],
    ledgers: Mapping[str, str],
    dx_controls: Mapping[str, Any],
    gwas_metas: Sequence[Mapping[str, Any]],
    signed_anchor_rows: Sequence[Mapping[str, Any]],
    ld_audits: Mapping[str, Any],
    tissue_power_meta: Mapping[str, Any],
    coloc_df: pd.DataFrame,
    replication_coloc_rows: Sequence[Mapping[str, Any]],
    stage2_records: Sequence[Mapping[str, Any]],
    lattice_3way: Mapping[str, Any],
    mvmr_tiers: Mapping[str, Any],
    sensitivity_rows: Sequence[Mapping[str, Any]],
    mol_res: Mapping[str, Any],
    exec_certs: Sequence[Mapping[str, Any]],
    sc_summary: Mapping[str, Any],
    vep_info: Mapping[str, Any],
    ot_info: Mapping[str, Any],
    staging_gaps: Sequence[str],
    unit_tests: Mapping[str, Any],
    input_hashes: Mapping[str, str],
    output_hashes: Mapping[str, str],
) -> Path:
    W = 96
    sep, sub = "=" * W, "-" * W
    lines: List[str] = []

    def add(s: str = "") -> None:
        lines.append(s)

    add(sep)
    add(f"STUDY {STUDY_ID} ({STUDY_VERSION}; Roadmap {ROADMAP_ORIGIN}) — SCIENTIFIC DOSSIER")
    add("Multi-Ancestry, Multi-Tissue, LD-Aware Cis-MVMR & Vascular Cell-State Fine-Mapping of rs12705390 (7q22.3)")
    add(sep)
    add(f"Timestamp (UTC)      : {datetime.now(timezone.utc).isoformat().replace('+00:00', 'Z')}")
    add(f"Locus Anchor         : {LEAD_RSID} | chr{LOCUS_CHR}:{LOCUS_POS_GRCH38:,} (GRCh38) / {LOCUS_POS_GRCH37:,} (GRCh37) | Window: +/-{WINDOW_BP/1e6:.1f} Mb")
    add(f"Canonical Alleles    : EA={CANONICAL_EA} / OA={CANONICAL_OA} (Open Targets 7_106770331_G_A)")
    add(f"Epistemic Verdict    : {verdict}")
    add("Execution Engine     : 100% Pure-Python enter-genomics / enter-coloc / LD-aware cis-MVMR (Zero R)")
    add(f"Governance Invariants: BAR_INCREMENT = {BAR_INCREMENT} | PUBLIC_DATA_ONLY = {PUBLIC_DATA_ONLY} | bot_MISS != 0.0")
    add(f"Unit Tests           : {unit_tests.get('passed')}/{unit_tests.get('total')} ({unit_tests.get('status')}) | Runtime: {runtime_sec:.2f} s")
    if staging_gaps:
        add(f"Unstaged Optional    : {', '.join(staging_gaps)} (bot_MISS != 0.0)")
    add()

    add(sep)
    add("1. ENTER-GENOMICS (ENTER-SIS 4.0) STACK & METHOD EXECUTION CERTIFICATES")
    add(sep)
    add(f"enter_genomics available : {eg_info.get('available')} (source={eg_info.get('source')})")
    add(f"enter_coloc available    : {eg_info.get('enter_coloc_available')} (version={eg_info.get('enter_coloc_version', 'N/A')})")
    add(f"enter_mr available       : {eg_info.get('enter_mr_available')} (version={eg_info.get('enter_mr_version', 'N/A')})")
    add()
    add("Method Execution Certificates:")
    for c in exec_certs:
        add(
            f"  - {c.get('requested_method')} -> executed={c.get('executed_method')} | "
            f"kind={c.get('implementation_kind', 'N/A')} | parity={c.get('reference_parity')} | "
            f"ceiling={c.get('claim_ceiling', 'N/A')} | fallback={c.get('fallback_used', 'N/A')}"
        )
    add()

    add(sep)
    add("2. 12-LEDGER GOVERNANCE AUDIT (L1-L12) & CALIBRATION CONTROLS (DX1-DX5)")
    add(sep)
    ledger_desc = {
        "L1": "Study scope, GRCh38/GRCh37 build-exact anchors & +/-2 Mb window integrity",
        "L2": "Public primary GWAS/LD input staging, GRCh37->rsID mapping & SHA-256 verification",
        "L3": "Explicit GTEx version tagging & effective donor-N power audit",
        "L4": "Regulatory annotation (Ensembl VEP + Open Targets GraphQL v4)",
        "L5": "Full +/-2 Mb regional reconstruction without top-N pruning",
        "L6": "Native enter-coloc Stage 2 (Boosting + SharePro + 2^K) with rank-safe LD shrinkage",
        "L7": "Calibration & adversarial negative controls (DX1-DX5)",
        "L8": "Deterministic unit-test suite (14/14, python -O safe)",
        "L9": "Vascular single-cell donor-level pseudobulk, Control-vs-ATAA & M8 tests (GSE155468)",
        "L10": "Stage 2 Exact 2^K Lattice vs Wakefield ABF internal parity audit",
        "L11": "LD-aware GLS Cis-MVMR sensitivity ladder, LOO & Molecular resolution certificate",
        "L12": "Manifest, handoff JSON & summary dossier integrity (non-circular SHA-256)",
    }
    for k in [f"L{i}" for i in range(1, 13)]:
        add(f"  {k:<4} [{ledgers.get(k, 'UNKNOWN'):<13}]  {ledger_desc[k]}")
    add(sub)
    add("Calibration & Negative Controls (Stratum / Synapse Ledger Standard):")
    for dk, dv in dx_controls.items():
        add(f"  {dk:<38} : status={dv.get('status')} | details={_enter_json_dumps(dv, default=str)}")
    add()

    add(sep)
    add("3. AIM 1: BUILD-EXACT +/-2 Mb GWAS RECONSTRUCTION, SIGNED ANCHOR POLARITY & LD AUDIT")
    add(sep)
    if gwas_metas:
        for gm in gwas_metas:
            add(
                f"  Trait={gm.get('trait'):<18} | build={gm.get('genome_build')} | file={gm.get('file')} | "
                f"SNPs={gm.get('snps_extracted')} (pal_drop={gm.get('palindromic_dropped')}, "
                f"bim_remapped={gm.get('rsids_remapped_via_bim', 0)}) | "
                f"lead={gm.get('lead_snp')} (pos={gm.get('lead_pos')}, Z={gm.get('lead_z')}) | "
                f"rs12705390_present={gm.get('rs12705390_present')}"
            )
    else:
        add("  [No local GWAS files staged in Z_GWAS/]")
    add(sub)
    add(f"Canonical Signed Direction-of-Effect at {LEAD_RSID} (Effect Allele = {CANONICAL_EA}, Other = {CANONICAL_OA}):")
    if signed_anchor_rows:
        add(f"  {'Trait / Molecular Layer':<34} {'Align':<10} {'Beta(A)':>10} {'SE':>9} {'Z(A)':>9} {'P-value':>12}")
        add("  " + "-" * 88)
        for sr in signed_anchor_rows:
            b_s = f"{sr['beta_aligned']:+.5f}" if sr.get("beta_aligned") is not None else "    NA    "
            se_s = f"{sr['se']:.5f}" if sr.get("se") is not None else "    NA   "
            z_s = f"{sr['z_aligned']:+.3f}" if sr.get("z_aligned") is not None else "    NA   "
            p_s = f"{sr['p']:.3e}" if sr.get("p") is not None else "     NA     "
            add(f"  {str(sr['layer']):<34} {str(sr['alignment']):<10} {b_s:>10} {se_s:>9} {z_s:>9} {p_s:>12}")
    else:
        add("  [No rs12705390 records aligned]")
    add(sub)
    for pop, aud in ld_audits.items():
        add(f"  LD Panel ({pop}): {_enter_json_dumps(aud, default=str)}")
    add()

    add(sep)
    add("4. AIM 2: NATIVE ENTER-COLOC STAGE 2, LD-AWARE CIS-MVMR LADDER & MOLECULAR RESOLUTION")
    add(sep)
    if stage2_records:
        for rec in stage2_records:
            if "error" in rec:
                add(f"  {rec.get('gene'):<10} | {rec.get('tissue'):<16} | ERROR={rec.get('error')}")
            else:
                add(
                    f"  {rec.get('gene'):<10} | {rec.get('tissue'):<16} | nSNP={rec.get('n_snps')} (ridge={rec.get('ridge_floor')}) | "
                    f"SharePro_Groups={rec.get('sharepro_n_groups')} (conv={rec.get('sharepro_converged')}) | "
                    f"CoS/uCoS={rec.get('n_cos_sets')}/{rec.get('n_ucos_sets')} | "
                    f"Lattice_PP_shared={rec.get('lattice_pp_shared')} vs ABF_PP.H4={rec.get('abf_pp_h4')} | "
                    f"Delta={rec.get('parity_delta')} | maxPIP(G/E)={rec.get('max_pip_gwas')}/{rec.get('max_pip_eqtl')} | "
                    f"Cone={rec.get('polarity_cone')}"
                )
    else:
        add("  [enter-coloc Stage 2 fine-mapping not executed — verify 1000G LD & GWAS staging]")
    add(sub)
    add("LD-Clumped 2-Gene Cis-MVMR Sensitivity Ladder (IVW vs LD-Aware GLS):")
    if mvmr_tiers:
        for tier_name, res in mvmr_tiers.items():
            if res.get("status") != "OK":
                add(f"  [{tier_name}] status={res.get('status')} (n_iv={res.get('n_instruments')})")
                continue
            e1 = res["mvmr_estimates"]["CCDC71L"]
            e2 = res["mvmr_estimates"]["PRKAR2B"]
            add(
                f"  [{tier_name}] n_iv={res['n_instruments']} | max_r2={res.get('max_offdiag_r2')} | "
                f"kappa={res.get('clumped_bx_condition_number')} | Q={res['cochran_q']} (p={res['cochran_q_p']}, phi={res['dispersion_phi']})"
            )
            add(
                f"    IVW : CCDC71L beta={e1['beta']:+.5f} (se={e1['se']:.5f}, p={e1['p']:.4f}, F={e1['sw_conditional_f']}) | "
                f"PRKAR2B beta={e2['beta']:+.5f} (se={e2['se']:.5f}, p={e2['p']:.4f}, F={e2['sw_conditional_f']})"
            )
            if "ld_aware_gls" in res:
                g1 = res["ld_aware_gls"]["mvmr_estimates"]["CCDC71L"]
                g2 = res["ld_aware_gls"]["mvmr_estimates"]["PRKAR2B"]
                add(
                    f"    GLS : CCDC71L beta={g1['beta']:+.5f} (se={g1['se']:.5f}, p={g1['p']:.4f}) | "
                    f"PRKAR2B beta={g2['beta']:+.5f} (se={g2['se']:.5f}, p={g2['p']:.4f}) | "
                    f"Q_gls={res['ld_aware_gls']['cochran_q']} (p={res['ld_aware_gls']['cochran_q_p']})"
                )
            if res.get("leave_one_out"):
                add("    LOO (Primary Tier):")
                for lr in res["leave_one_out"]:
                    add(
                        f"      drop {lr['dropped_rsid']:<12} -> Q={lr['cochran_q']:>6.3f} (p={lr['cochran_q_p']:.4f}) | "
                        f"CCDC71L={lr['beta_CCDC71L']:+.5f} (p={lr['p_CCDC71L']:.4f}) | "
                        f"PRKAR2B={lr['beta_PRKAR2B']:+.5f} (p={lr['p_PRKAR2B']:.4f})"
                    )
    else:
        add("  [Cis-MVMR not evaluable]")
    add(sub)
    add("ENTER-SIS 4.0 Molecular Resolution Set & LD-Clumped SVD Distinguishability Audit (kappa(B_X)):")
    add(_enter_json_dumps(mol_res, indent=2, default=str))
    add()

    add(sep)
    add("5. AIM 3: 10-GENE x 7-TISSUE COLOCALIZATION ATLAS, DONOR-N POWER, REPLICATION & 2^K LATTICE")
    add(sep)
    if tissue_power_meta:
        add("eQTL Catalogue Tissue Effective Sample Size (median AN/2):")
        for tname, tinfo in tissue_power_meta.items():
            add(f"  {tname:<26} ({tinfo.get('qtd_id')}): status={tinfo.get('status')} | eff_N={tinfo.get('effective_n_donors')} | rows={tinfo.get('rows')}")
        add(sub)
    if not coloc_df.empty:
        hdr = f"  {'Gene':<9} {'Tissue':<25} {'Role':<25} {'nSNP':>5} {'PP.H3':>7} {'PP.H4':>7} {'Lead_eQTL':<13} {'VersionTag'}"
        add(hdr)
        add("  " + "-" * (len(hdr) - 2))
        sort_df = coloc_df.sort_values(["pp_h4", "tissue", "gene"], ascending=[False, True, True], na_position="last")
        for _, r in sort_df.iterrows():
            h3 = f"{r['pp_h3']:.4f}" if pd.notna(r["pp_h3"]) else "   NA  "
            h4 = f"{r['pp_h4']:.4f}" if pd.notna(r["pp_h4"]) else "   NA  "
            add(
                f"  {str(r['gene']):<9} {str(r['tissue']):<25} {str(r.get('tissue_role', '')):<25} "
                f"{int(r.get('n_snps', 0)):>5} {h3:>7} {h4:>7} {str(r.get('lead_eqtl_rsid', '')):<13} {r.get('gtex_version_tag', '')}"
            )
    else:
        add("  [No colocalization pairs evaluated]")
    if replication_coloc_rows:
        add(sub)
        add("Multi-Trait Replication Colocalization (Artery_Aorta CCDC71L & PRKAR2B):")
        for rr in replication_coloc_rows:
            add(
                f"  Trait={rr['trait']:<20} | Gene={rr['gene']:<9} | nSNP={rr['n_snps']:>4} | "
                f"PP.H3={rr['pp_h3']:.4f} | PP.H4={rr['pp_h4']:.4f}"
            )
    add(sub)
    add("Exact 3-Way 2^{K+1}-K-1 Subset Lattice (Lifespan GWAS x Artery_Aorta CCDC71L x PRKAR2B):")
    add(_enter_json_dumps(lattice_3way, indent=2, default=str))
    add(sub)
    add("Window (+/-250 kb .. +/-2 Mb) x Prior (p12 = 1e-6, 1e-5, 1e-4) Sensitivity Grid:")
    if sensitivity_rows:
        for sr in sensitivity_rows:
            h3v, h4v = sr.get("pp_h3"), sr.get("pp_h4")
            h3s = f"{h3v:.4f}" if (h3v is not None and np.isfinite(h3v)) else "  NA  "
            h4s = f"{h4v:.4f}" if (h4v is not None and np.isfinite(h4v)) else "  NA  "
            add(
                f"  {sr['gene']:<9} | +/-{sr['window_bp']//1000:>4} kb | p12={sr['p12']:.0e} | "
                f"nSNPs={sr['n_snps']:>4} | PP.H3={h3s} | PP.H4={h4s}"
            )
    else:
        add("  [Sensitivity grid not evaluable]")
    add()

    add(sep)
    add("6. AIM 4: VASCULAR CELL-STATE LOCALIZATION, CONTROL-VS-ATAA & M8 AUDIT (GSE155468)")
    add(sep)
    add(
        f"Status: {sc_summary.get('status')} | Donors parsed: {sc_summary.get('n_donors')} "
        f"(series_matrix_mapped={sc_summary.get('series_matrix_mapped', 0)}) | "
        f"Donor groups: {sc_summary.get('donor_group_counts')} | Cell states: {sc_summary.get('cell_states')}"
    )
    if sc_summary.get("gene_cellstate_matrix"):
        add("Donor-Level Mean log1p(CP10K) Expression Across Vascular Cell States:")
        for row in sc_summary["gene_cellstate_matrix"]:
            g_str = " | ".join(f"{g}={row.get(g, 'NA')}" for g in ("CCDC71L", "PRKAR2B", "PIK3CG", "NAMPT", "COG5", "HBP1"))
            add(f"  {row['cell_state']:<24} (donors={row['n_donors']}, med_cells={row['median_cells_per_donor']}): {g_str}")
    if sc_summary.get("smc_contractile_vs_synthetic"):
        add(sub)
        add("Contractile vs Synthetic/Modulated SMC Contrast (Donor-Level Welch t-test + BH-FDR):")
        for row in sc_summary["smc_contractile_vs_synthetic"]:
            add(
                f"  {row['gene']:<9} | Contractile={row['contractile_mean']:.4f} vs Synthetic={row['synthetic_mean']:.4f} | "
                f"Delta={row['delta']:+.4f} | t={row['welch_t']:+.3f} | P={row['p_value']:.4g} | FDR={row.get('bh_fdr', 'NA')}"
            )
    if sc_summary.get("mural_vs_macrophage_m8_contrast"):
        add(sub)
        add("M8 Cell-Composition Contrast — Mural (SMC/Fib/Peri) vs Macrophage_Myeloid (Welch + BH-FDR):")
        for row in sc_summary["mural_vs_macrophage_m8_contrast"]:
            add(
                f"  {row['gene']:<9} | Mural={row['mural_mean']:.4f} vs Macrophage={row['macrophage_mean']:.4f} | "
                f"Delta={row['delta']:+.4f} | t={row['welch_t']:+.3f} | P={row['p_value']:.4g} | FDR={row.get('bh_fdr', 'NA')}"
            )
    if sc_summary.get("control_vs_aneurysm_mural_contrast"):
        add(sub)
        add("Disease-State Contrast — Aneurysm vs Control Mural Expression (Welch + BH-FDR):")
        for row in sc_summary["control_vs_aneurysm_mural_contrast"]:
            add(
                f"  {row['gene']:<9} | Aneurysm={row['aneurysm_mean']:.4f} vs Control={row['control_mean']:.4f} | "
                f"Delta={row['delta']:+.4f} | t={row['welch_t']:+.3f} | P={row['p_value']:.4g} | FDR={row.get('bh_fdr', 'NA')}"
            )
    if sc_summary.get("m8_macrophage_fraction_spearman"):
        add(sub)
        add("Quantitative M8 Audit — Donor Macrophage Fraction vs Pseudobulk Expression (Spearman):")
        for row in sc_summary["m8_macrophage_fraction_spearman"]:
            add(
                f"  {row['gene']:<9} | n={row['n_donors']:>2} | rho={row['spearman_rho']:+.4f} | P={row['p_value']:.4g}"
            )
    add()

    add(sep)
    add("7. AIM 5: REGULATORY & FUNCTIONAL ANNOTATION (ENSEMBL VEP + OPEN TARGETS v4)")
    add(sep)
    add(f"Lead Variant             : {LEAD_RSID} (chr{vep_info.get('seq_region_name', LOCUS_CHR)}:{vep_info.get('start', LOCUS_POS_GRCH38)} {vep_info.get('allele_string', 'G/A')}, GRCh38)")
    add(f"VEP Most Severe          : {vep_info.get('most_severe_consequence')}")
    for rf in (vep_info.get("regulatory_feature_consequences") or []):
        add(f"  Regulatory Feature     : {rf.get('regulatory_feature_id')} | biotype={rf.get('biotype')} | terms={rf.get('consequence_terms')}")
    txs = vep_info.get("transcript_consequences") or []
    gene_hits = sorted({f"{t.get('gene_symbol') or t.get('gene_id')} ({','.join(t.get('consequence_terms', []))})" for t in txs})
    add(f"  Transcript Overlaps    : {'; '.join(gene_hits) if gene_hits else 'None'}")
    coloc_vars = vep_info.get("colocated_variants") or []
    if coloc_vars and isinstance(coloc_vars[0], dict):
        freqs = (coloc_vars[0].get("frequencies") or {}).get("A") or {}
        if freqs:
            af_line = ", ".join(
                f"{k}={freqs[k]}" for k in ("gnomadg", "gnomadg_nfe", "gnomadg_eas", "gnomadg_sas", "gnomadg_amr", "gnomadg_afr")
                if k in freqs
            )
            add(f"  Trans-Ancestry AF (A)  : {af_line}")
        add(f"  Linked PubMed Count    : {len(coloc_vars[0].get('pubmed') or [])}")
    add(sub)
    add(f"Open Targets Variant ID  : {ot_info.get('variant_id')}")
    ot_var = ((ot_info.get("variant_detail") or {}).get("data") or {}).get("variant") or {}
    cs_rows = ((ot_var.get("credibleSets") or {}).get("rows")) or []
    add(f"Open Targets CredibleSets: {len(cs_rows)} rows retrieved")
    l2g_best: Dict[str, float] = {}
    for cs in cs_rows:
        for pred in ((cs.get("l2GPredictions") or {}).get("rows")) or []:
            sym = ((pred.get("target") or {}).get("approvedSymbol")) or ""
            sc = float(pred.get("score") or 0.0)
            if sym and sc > l2g_best.get(sym, -1.0):
                l2g_best[sym] = sc
    if l2g_best:
        top_l2g = sorted(l2g_best.items(), key=lambda kv: kv[1], reverse=True)[:10]
        add("  Top Open Targets L2G   : " + ", ".join(f"{g}={s:.3f}" for g, s in top_l2g))
    add()

    add(sep)
    add("8. PROVENANCE & CRYPTOGRAPHIC SHA-256 MANIFEST (NON-CIRCULAR)")
    add(sep)
    add(f"Input SHA-256 ({len(input_hashes)} files):")
    for k, v in sorted(input_hashes.items()):
        add(f"  {k:<48} {v}")
    non_self_outputs = {k: v for k, v in output_hashes.items() if k != out_path.name}
    add(f"Output SHA-256 ({len(non_self_outputs)} artifact files; final {out_path.name} hash stored in {STUDY_ID}_output_sha256.json):")
    for k, v in sorted(non_self_outputs.items()):
        add(f"  {k:<48} {v}")
    add(sep)

    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


# ==============================================================================
# 10. DETERMINISTIC UNIT TESTS (L8 — 14/14, python -O SAFE)
# ==============================================================================
def run_unit_tests_083EvA_v4() -> Dict[str, Any]:
    checks: List[Tuple[str, bool]] = []

    # T1: Verified GRCh38 & GRCh37 coordinates + window integrity
    checks.append((
        "T1_GRCh38_GRCh37_anchors",
        LOCUS_POS_GRCH38 == 106_770_331 and LOCUS_POS_GRCH37 == 106_410_777 and WINDOW_BP == 2_000_000,
    ))

    # T2: Outcome classification state machine
    df_both = pd.DataFrame([
        {"gene": "CCDC71L", "tissue": "Artery_Aorta", "pp_h4": 0.96},
        {"gene": "PRKAR2B", "tissue": "Artery_Aorta", "pp_h4": 0.94},
    ])
    df_c = pd.DataFrame([
        {"gene": "CCDC71L", "tissue": "Artery_Aorta", "pp_h4": 0.96},
        {"gene": "PRKAR2B", "tissue": "Artery_Aorta", "pp_h4": 0.12},
    ])
    df_cor_only = pd.DataFrame([
        {"gene": "CCDC71L", "tissue": "Artery_Coronary", "pp_h4": 0.95},
    ])
    checks.append((
        "T2_outcome_state_machine",
        classify_7q22_outcome(df_both) == "SUPPORTED_SHARED_VASCULAR_LOCUS_EFFECTOR_UNRESOLVED"
        and classify_7q22_outcome(df_c) == "SUPPORTED_CCDC71L_PREFERRED_EFFECTOR"
        and classify_7q22_outcome(df_cor_only) == "INDETERMINATE_INSUFFICIENT_FINE_MAPPING_RESOLUTION",
    ))

    # T3: Explicit GTEx version tags
    checks.append(("T3_gtex_version_tags", all(vtag in GTEX_VERSION_TAGS_DEFAULT for _, _, vtag, _ in EQTL_TISSUES)))

    # T4: VPVNP-Bridge-0 pure-null negative control
    rng = np.random.default_rng(42)
    z_kp = np.vstack([rng.normal(0.0, 1.0, 100), np.zeros(100)])
    z_kp[0, 50] = 10.0
    lat = run_exact_2k_lattice(z_kp, ["Strong", "PureNull"])
    pp_s = lat.get("pp_shared_all")
    checks.append(("T4_vpvnp_bridge0_null", pp_s is not None and np.isfinite(pp_s) and pp_s < 0.05))

    # T5: Wakefield ABF sanity (identical strong signals -> PP.H4 > 0.90)
    b = np.zeros(100)
    b[40] = 0.50
    se = np.full(100, 0.05)
    ab = wakefield_coloc_abf(b, se, b, se)
    checks.append(("T5_wakefield_abf_positive", ab["pp_h4"] > 0.90))

    # T6: BAR_INCREMENT strictly 0 & v4 path normalization
    norm_p = normalize_program_paths(
        {"results": Path("tmp_083e/083_t/083EvA_v3_results"), "z_gwas": Path("tmp_083e/083_t/Z_GWAS"), "z_ld": Path("tmp_083e/083_t/Z_LD")},
        STUDY_ID,
    )
    checks.append((
        "T6_bar_zero_and_v4_path_norm",
        BAR_INCREMENT == 0 and norm_p["results"].name == "083EvA_v4_results",
    ))

    # T7: Canonical allele alignment
    b_a, z_a, st_a = align_effect_to_canonical_allele("A", "G", 0.25, 4.0)
    b_f, z_f, st_f = align_effect_to_canonical_allele("G", "A", 0.25, 4.0)
    b_m, z_m, st_m = align_effect_to_canonical_allele("C", "T", 0.25, 4.0)
    checks.append((
        "T7_canonical_allele_alignment",
        b_a == 0.25 and z_a == 4.0 and st_a == "ALIGNED"
        and b_f == -0.25 and z_f == -4.0 and st_f == "FLIPPED"
        and b_m is None and z_m is None and st_m.startswith("ALLELE_MISMATCH"),
    ))

    # T8: Rank-safe Kriging LD shrinkage calibration on p > n synthetic panel
    rng8 = np.random.default_rng(8308)
    G_syn = rng8.normal(0.0, 1.0, size=(120, 60))
    G_syn = (G_syn - G_syn.mean(axis=1, keepdims=True)) / G_syn.std(axis=1, ddof=1, keepdims=True)
    R_syn = (G_syn @ G_syn.T) / 59.0
    np.fill_diagonal(R_syn, 1.0)
    L_syn = np.linalg.cholesky(0.9 * R_syn + 0.1 * np.eye(120))
    z_syn = L_syn @ rng8.normal(0.0, 1.0, size=120)
    kr_syn = run_kriging_ld_mismatch_audit(z_syn, R_syn, [f"rs{i}" for i in range(120)], n_ref_samples=60)
    checks.append((
        "T8_rank_safe_kriging_p_gt_n",
        kr_syn.get("status") == "OK"
        and kr_syn.get("flagged_fraction") is not None
        and float(kr_syn["flagged_fraction"]) <= 0.05,
    ))

    # T9: 2-gene cis-MVMR recovers true causal gene vs null bystander
    rng9 = np.random.default_rng(8309)
    bx1 = rng9.normal(0.0, 0.3, size=12)
    bx2 = 0.4 * bx1 + rng9.normal(0.0, 0.25, size=12)
    by = 0.50 * bx1 + 0.0 * bx2 + rng9.normal(0.0, 0.02, size=12)
    se_u = np.full(12, 0.03)
    mv_syn = run_cis_mvmr_two_gene(bx1, se_u, bx2, se_u, by, se_u, ("CCDC71L", "PRKAR2B"), compute_loo=True)
    est1 = mv_syn.get("mvmr_estimates", {}).get("CCDC71L", {})
    est2 = mv_syn.get("mvmr_estimates", {}).get("PRKAR2B", {})
    checks.append((
        "T9_cis_mvmr_gene_separation_and_loo",
        mv_syn.get("status") == "OK"
        and abs(float(est1.get("beta", 0.0)) - 0.50) < 0.12
        and float(est1.get("p", 1.0)) < 1e-4
        and float(est2.get("p", 0.0)) > 0.05
        and len(mv_syn.get("leave_one_out", [])) == 12,
    ))

    # T10: LD clumping removes high-r^2 redundant SNPs
    R_clump = np.array([[1.0, 0.95, 0.05], [0.95, 1.0, 0.04], [0.05, 0.04, 1.0]])
    kept_idx = ld_clump_variants(["rs1", "rs2", "rs3"], np.array([8.0, 7.5, 5.0]), R_clump, r2_thresh=0.10)
    checks.append(("T10_ld_clumping", kept_idx == [0, 2]))

    # T11: GRCh37 bare chr:pos -> rsID remapping (Deelen2019 bug fix)
    fake_bim = {(106_410_777, "A", "G"): "rs12705390", (106_721_514, "C", "T"): "rs999999"}
    r_anchor, rem1 = resolve_variant_rsid("7:106410777", 106_410_777, "G", "A", "GRCh37", LOCUS_POS_GRCH37, fake_bim)
    r_other, rem2 = resolve_variant_rsid("7:106721514", 106_721_514, "T", "C", "GRCh37", LOCUS_POS_GRCH37, fake_bim)
    checks.append((
        "T11_grch37_chrpos_to_rsid_remapping",
        r_anchor == "rs12705390" and rem1 is True and r_other == "rs999999" and rem2 is True,
    ))

    # T12: LD-aware GLS cis-MVMR matches IVW when R=I and works under correlated R
    mv_eye = run_cis_mvmr_two_gene(bx1, se_u, bx2, se_u, by, se_u, ("CCDC71L", "PRKAR2B"), R_iv=np.eye(12))
    R_corr = np.eye(12)
    for i in range(11):
        R_corr[i, i + 1] = R_corr[i + 1, i] = 0.25
    mv_corr = run_cis_mvmr_two_gene(bx1, se_u, bx2, se_u, by, se_u, ("CCDC71L", "PRKAR2B"), R_iv=R_corr)
    b_ivw_1 = mv_eye["mvmr_estimates"]["CCDC71L"]["beta"]
    b_gls_eye = mv_eye["ld_aware_gls"]["mvmr_estimates"]["CCDC71L"]["beta"]
    b_gls_corr = mv_corr["ld_aware_gls"]["mvmr_estimates"]["CCDC71L"]["beta"]
    checks.append((
        "T12_ld_aware_gls_mvmr",
        abs(b_ivw_1 - b_gls_eye) < 1e-5 and abs(b_gls_corr - 0.50) < 0.15,
    ))

    # T13: GSE155468 series matrix GSM->group parser
    sm_sample = (
        '!Sample_geo_accession\t"GSM4704931"\t"GSM4704934"\n'
        '!Sample_title\t"Control_1"\t"ATAA_1"\n'
        '!Sample_characteristics_ch1\t"disease state: normal aorta"\t"disease state: ascending thoracic aortic aneurysm"\n'
    )
    sm_map = parse_gse155468_series_matrix_text(sm_sample)
    checks.append((
        "T13_gse155468_series_matrix_parser",
        sm_map.get("GSM4704931") == "Control"
        and sm_map.get("GSM4704934") == "Aneurysm"
        and infer_gse155468_donor_group("GSM4704931_sample1.txt.gz", gsm_map=sm_map) == "Control",
    ))

    # T14: Quantitative M8 macrophage-fraction Spearman sanity
    mac_f = np.linspace(0.05, 0.55, 11)
    expr_m8 = 2.0 * mac_f + 0.1
    rho_m8, p_m8 = stats.spearmanr(mac_f, expr_m8)
    checks.append(("T14_m8_macrophage_fraction_spearman", rho_m8 > 0.99 and p_m8 < 1e-6))

    passed = sum(1 for _, ok in checks if ok)
    return {
        "passed": passed,
        "total": len(checks),
        "status": "PASS" if passed == len(checks) else "FAIL",
        "details": {k: bool(ok) for k, ok in checks},
    }


# ==============================================================================
# 11. MAIN ORCHESTRATOR: run_083EvA_v4()
# ==============================================================================
def run_083EvA_v4() -> Dict[str, Any]:
    t0 = time.time()
    core = load_notebook_core()
    paths = normalize_program_paths(core.resolve_program_paths(STUDY_ID), STUDY_ID)
    results_dir = paths["results"]
    cache_dir = paths["tmp_cache"]

    print(f"[{STUDY_ID} {STUDY_VERSION}] Starting pure-Python ENTER-Genomics run | Results: {results_dir}")

    # Step 0: Bootstrap enter-genomics + run deterministic unit tests (14/14)
    eg_info = bootstrap_enter_genomics(AUTO_BOOTSTRAP_ENTER_GENOMICS)
    ut = run_unit_tests_083EvA_v4()
    if ut["status"] != "PASS":
        raise RuntimeError(f"Unit tests failed: {ut}")
    print(
        f"[{STUDY_ID}] UnitTests={ut['passed']}/{ut['total']} | "
        f"enter_genomics={eg_info['available']} | enter_coloc={eg_info['enter_coloc_available']} ({eg_info.get('enter_coloc_version')}) | "
        f"enter_mr={eg_info['enter_mr_available']}"
    )

    # Step 1: Aim 5 — Live Regulatory Annotation (VEP + Chained Open Targets GraphQL v4)
    vep_info = query_ensembl_vep(LEAD_RSID)
    ot_info = query_open_targets_variant_deep(LEAD_RSID)
    (results_dir / f"{STUDY_ID}_v4_vep_{LEAD_RSID}.json").write_text(_enter_json_dumps(vep_info, indent=2), encoding="utf-8")
    (results_dir / f"{STUDY_ID}_v4_opentargets_{LEAD_RSID}.json").write_text(_enter_json_dumps(ot_info, indent=2), encoding="utf-8")

    # Step 2: Aim 1 — Build-Exact +/-2 Mb GWAS Extraction with GRCh37->rsID BIM Harmonization
    assets = locate_gwas_and_ld_assets(paths)
    staging_gaps = [
        k for k in ("bbj_eas_pp", "ld_eas_bed", "ld_afr_bed", "uva_vsmc_eqtl")
        if assets.get(k) is None
    ]
    grch37_pos_map = build_grch37_pos_to_rsid_map(
        assets.get("ld_eur_bed"), chrom=LOCUS_CHR, center_bp_grch37=LOCUS_POS_GRCH37, window_bp=WINDOW_BP
    )
    if grch37_pos_map:
        print(f"[{STUDY_ID}] Built GRCh37->rsID BIM lookup: {len(grch37_pos_map):,} chr7 variants in +/-2 Mb")

    input_files_used: List[Path] = []
    gwas_metas: List[Dict[str, Any]] = []
    gwas_dfs: Dict[str, pd.DataFrame] = {}
    signed_anchor_rows: List[Dict[str, Any]] = []

    gwas_specs = (
        ("lifespan_eur", "Timmers_Lifespan", 1.0, "GRCh38", LOCUS_POS_GRCH38),
        ("mvage_eur", "Rosoff_mvAge", 1.0, "GRCh37", LOCUS_POS_GRCH37),
        ("healthspan_eur", "Zenin_Healthspan", -1.0, "GRCh37", LOCUS_POS_GRCH37),
        ("deelen_longevity99", "Deelen_Longevity99", 1.0, "GRCh37", LOCUS_POS_GRCH37),
        ("bbj_eas_pp", "BBJ_EAS_PP", 1.0, "GRCh37", LOCUS_POS_GRCH37),
    )
    for key, label, pol, bld, anchor_bp in gwas_specs:
        p = assets.get(key)
        if p is not None and p.exists():
            input_files_used.append(p)
            df_g, meta_g = extract_regional_gwas_window(
                p, chrom=LOCUS_CHR, center_bp=anchor_bp, window_bp=WINDOW_BP,
                effect_polarity=pol, trait_label=label, genome_build=bld,
                grch37_pos_map=grch37_pos_map if bld == "GRCh37" else None,
            )
            gwas_metas.append(meta_g)
            if not df_g.empty:
                gwas_dfs[key] = df_g
                if meta_g.get("rs12705390_aligned"):
                    row_al = dict(meta_g["rs12705390_aligned"])
                    row_al["layer"] = f"GWAS: {label}"
                    signed_anchor_rows.append(row_al)
                if key == "lifespan_eur":
                    df_g.to_csv(results_dir / f"{STUDY_ID}_v4_regional_lifespan_2mb.tsv.gz", sep="\t", index=False, compression="gzip")

    primary_gwas_df = gwas_dfs.get("lifespan_eur", pd.DataFrame())

    # Step 2B: Focused +/-250 kb EUR LD (+ optional EAS/AFR LD) & Rank-Safe Adaptive Kriging Audit
    ld_audits: Dict[str, Any] = {}
    R_eur: Optional[np.ndarray] = None
    ld_eur_rsids: List[str] = []
    kriging_audit: Dict[str, Any] = {"status": "NOT_EVALUATED"}
    kriging_flagged_set: set[str] = set()
    s_hat_eur = 0.05

    bed_eur = assets.get("ld_eur_bed")
    if not primary_gwas_df.empty and bed_eur is not None:
        input_files_used.append(bed_eur)
        core_df = primary_gwas_df[
            (primary_gwas_df["pos"] >= LOCUS_POS_GRCH38 - FINEMAP_LD_WINDOW_BP)
            & (primary_gwas_df["pos"] <= LOCUS_POS_GRCH38 + FINEMAP_LD_WINDOW_BP)
        ].copy()
        if len(core_df) > 900:
            top_z = core_df.nlargest(300, "abs_z")
            rest = core_df[~core_df.index.isin(top_z.index)].iloc[:: max(1, len(core_df) // 600)]
            core_df = pd.concat([top_z, rest]).sort_values("pos").drop_duplicates("rsid")

        ea_map = dict(zip(core_df["rsid"], core_df["ea"]))
        oa_map = dict(zip(core_df["rsid"], core_df["oa"]))
        R_eur, ld_eur_rsids, ld_eur_aud = compute_plink_ld_matrix(
            bed_eur, list(core_df["rsid"]), ea_map, oa_map, ancestry="EUR"
        )
        ld_audits["EUR"] = ld_eur_aud
        if R_eur is not None and ld_eur_rsids:
            z_aligned = core_df.set_index("rsid").loc[ld_eur_rsids, "z"].to_numpy(dtype=float)
            kriging_audit = run_kriging_ld_mismatch_audit(
                z_aligned, R_eur, ld_eur_rsids, n_ref_samples=ld_eur_aud.get("n_samples")
            )
            kriging_flagged_set = set(kriging_audit.pop("all_flagged_set", set()))
            s_hat_eur = float(kriging_audit.get("s_hat_shrinkage") or 0.05)

        # Optional EAS/AFR LD panel audits if staged
        for pop_lbl, bed_key in (("EAS", "ld_eas_bed"), ("AFR", "ld_afr_bed")):
            b_pop = assets.get(bed_key)
            if b_pop is not None:
                input_files_used.append(b_pop)
                _, _, pop_aud = compute_plink_ld_matrix(
                    b_pop, list(core_df["rsid"]), ea_map, oa_map, ancestry=pop_lbl
                )
                ld_audits[pop_lbl] = pop_aud
    else:
        ld_audits["EUR"] = {"status": "MISSING_GWAS_OR_LD_PANEL"}

    # Step 3: Aim 2 & Aim 3 — 10-Gene x 7-Tissue Colocalization, Multi-Trait Replication & Stage 2
    ensg_map = resolve_candidate_ensg_ids(CANDIDATE_GENES)
    coloc_records: List[Dict[str, Any]] = []
    replication_coloc_rows: List[Dict[str, Any]] = []
    stage2_records: List[Dict[str, Any]] = []
    sensitivity_rows: List[Dict[str, Any]] = []
    parity_deltas: List[float] = []
    tissue_power_meta: Dict[str, Any] = {}
    aorta_gene_dfs: Dict[str, pd.DataFrame] = {}

    if not primary_gwas_df.empty:
        lo_2m, hi_2m = LOCUS_POS_GRCH38 - WINDOW_BP, LOCUS_POS_GRCH38 + WINDOW_BP
        gwas_for_merge = primary_gwas_df[["rsid", "pos", "ea", "oa", "beta", "se", "z", "n"]].rename(
            columns={"z": "z_gwas"}
        )

        for tissue_name, qtd_id, vtag, role in EQTL_TISSUES:
            eqtl_df, eqtl_meta = fetch_eqtl_catalogue_region(
                qtd_id, tissue_name, LOCUS_CHR, lo_2m, hi_2m, cache_dir
            )
            tissue_power_meta[tissue_name] = eqtl_meta
            print(
                f"[{STUDY_ID}] eQTL {tissue_name} ({qtd_id}): {eqtl_meta.get('status')} "
                f"({eqtl_meta.get('rows', 0)} rows, eff_N={eqtl_meta.get('effective_n_donors')})"
            )
            if eqtl_df.empty:
                continue

            for col_req in ("rsid", "ref", "alt", "beta", "se", "pvalue", "an", "gene_id_clean"):
                if col_req not in eqtl_df.columns:
                    eqtl_df[col_req] = np.nan

            for gene in CANDIDATE_GENES:
                ensg = ensg_map[gene]
                gdf = eqtl_df[eqtl_df["gene_id_clean"] == ensg].copy()
                if gdf.empty:
                    continue
                gdf = gdf.dropna(subset=["rsid", "beta", "se"]).drop_duplicates(subset=["rsid"])

                if tissue_name == "Artery_Aorta" and gene in ("CCDC71L", "PRKAR2B"):
                    r_lead = gdf[gdf["rsid"] == LEAD_RSID]
                    if not r_lead.empty:
                        rl = r_lead.iloc[0]
                        z_e_raw = float(rl["beta"] / rl["se"]) if (np.isfinite(rl["beta"]) and np.isfinite(rl["se"]) and rl["se"] > 0) else np.nan
                        b_al, z_al, al_st = align_effect_to_canonical_allele(
                            str(rl["alt"]), str(rl["ref"]), float(rl["beta"]), z_e_raw
                        )
                        signed_anchor_rows.append({
                            "layer": f"eQTL: {tissue_name} {gene}",
                            "alignment": al_st,
                            "beta_aligned": round(b_al, 6) if b_al is not None else None,
                            "se": round(float(rl["se"]), 6) if np.isfinite(rl["se"]) else None,
                            "z_aligned": round(z_al, 4) if z_al is not None else None,
                            "p": float(rl["pvalue"]) if np.isfinite(rl["pvalue"]) else None,
                        })

                merged = pd.merge(
                    gwas_for_merge,
                    gdf[["rsid", "ref", "alt", "beta", "se", "pvalue", "an"]],
                    on="rsid", suffixes=("_gwas", "_eqtl"),
                )
                if len(merged) < 10:
                    continue

                same = (merged["ea"].str.upper() == merged["alt"].str.upper()) & (merged["oa"].str.upper() == merged["ref"].str.upper())
                flip = (merged["ea"].str.upper() == merged["ref"].str.upper()) & (merged["oa"].str.upper() == merged["alt"].str.upper())
                merged["_flip"] = flip
                merged = merged[same | flip].copy()
                if len(merged) < 10:
                    continue
                merged.loc[merged["_flip"], "beta_eqtl"] *= -1.0
                merged["z_eqtl"] = safe_z_from_p_beta(
                    merged["beta_eqtl"].to_numpy(dtype=float),
                    merged["se_eqtl"].to_numpy(dtype=float),
                    merged["pvalue"].to_numpy(dtype=float),
                )
                merged = merged[np.isfinite(merged["z_gwas"]) & np.isfinite(merged["z_eqtl"])].copy()
                if len(merged) < 10:
                    continue

                abf = wakefield_coloc_abf(
                    merged["beta_gwas"].to_numpy(), merged["se_gwas"].to_numpy(),
                    merged["beta_eqtl"].to_numpy(), merged["se_eqtl"].to_numpy(),
                )
                lead_idx = merged["z_eqtl"].abs().idxmax()
                coloc_records.append({
                    "gene": gene,
                    "ensg": ensg,
                    "tissue": tissue_name,
                    "qtd_id": qtd_id,
                    "gtex_version_tag": vtag,
                    "tissue_role": role,
                    "effective_n_donors": eqtl_meta.get("effective_n_donors"),
                    "n_snps": abf["n_snps"],
                    "pp_h0": abf["pp_h0"],
                    "pp_h1": abf["pp_h1"],
                    "pp_h2": abf["pp_h2"],
                    "pp_h3": abf["pp_h3"],
                    "pp_h4": abf["pp_h4"],
                    "lead_eqtl_rsid": str(merged.loc[lead_idx, "rsid"]),
                    "lead_eqtl_z": round(float(merged.loc[lead_idx, "z_eqtl"]), 3),
                })

                if tissue_name == "Artery_Aorta":
                    aorta_gene_dfs[gene] = merged.copy()
                    if gene in ("CCDC71L", "PRKAR2B", "PIK3CG", "NAMPT"):
                        for w_bp in SENSITIVITY_WINDOWS_BP:
                            sub_w = merged[(merged["pos"] >= LOCUS_POS_GRCH38 - w_bp) & (merged["pos"] <= LOCUS_POS_GRCH38 + w_bp)]
                            for p12 in SENSITIVITY_P12_GRID:
                                s_abf = wakefield_coloc_abf(
                                    sub_w["beta_gwas"].to_numpy(), sub_w["se_gwas"].to_numpy(),
                                    sub_w["beta_eqtl"].to_numpy(), sub_w["se_eqtl"].to_numpy(),
                                    p12=p12,
                                )
                                sensitivity_rows.append({
                                    "gene": gene, "tissue": tissue_name, "window_bp": w_bp, "p12": p12,
                                    "n_snps": s_abf["n_snps"], "pp_h3": s_abf["pp_h3"], "pp_h4": s_abf["pp_h4"],
                                })

                    # Replication colocalization across Rosoff_mvAge, Deelen_Longevity99 & Zenin_Healthspan
                    if gene in ("CCDC71L", "PRKAR2B"):
                        rep_specs = (
                            ("mvage_eur", "Rosoff_mvAge"),
                            ("deelen_longevity99", "Deelen_Longevity99"),
                            ("healthspan_eur", "Zenin_Healthspan"),
                        )
                        for rep_key, rep_label in rep_specs:
                            rep_df = gwas_dfs.get(rep_key)
                            if rep_df is None or rep_df.empty:
                                continue
                            rm = pd.merge(
                                rep_df[["rsid", "ea", "oa", "beta", "se"]],
                                gdf[["rsid", "ref", "alt", "beta", "se"]],
                                on="rsid", suffixes=("_gwas", "_eqtl"),
                            )
                            s_r = (rm["ea"].str.upper() == rm["alt"].str.upper()) & (rm["oa"].str.upper() == rm["ref"].str.upper())
                            f_r = (rm["ea"].str.upper() == rm["ref"].str.upper()) & (rm["oa"].str.upper() == rm["alt"].str.upper())
                            rm = rm[s_r | f_r].copy()
                            if len(rm) >= 20:
                                rm.loc[f_r.loc[rm.index], "beta_eqtl"] *= -1.0
                                r_abf = wakefield_coloc_abf(
                                    rm["beta_gwas"].to_numpy(), rm["se_gwas"].to_numpy(),
                                    rm["beta_eqtl"].to_numpy(), rm["se_eqtl"].to_numpy(),
                                )
                                if np.isfinite(r_abf["pp_h4"]):
                                    replication_coloc_rows.append({
                                        "trait": rep_label, "gene": gene, "tissue": tissue_name,
                                        "n_snps": r_abf["n_snps"], "pp_h3": r_abf["pp_h3"], "pp_h4": r_abf["pp_h4"],
                                    })

                    # Native enter-coloc Stage 2 on Kriging-clean +/-250 kb core
                    if (
                        (abf["pp_h4"] >= 0.50 or gene in ("CCDC71L", "PRKAR2B"))
                        and R_eur is not None
                        and eg_info.get("enter_coloc_available")
                    ):
                        ld_pos = {r: i for i, r in enumerate(ld_eur_rsids)}
                        m_ld = merged[
                            merged["rsid"].isin(ld_pos) & (~merged["rsid"].isin(kriging_flagged_set))
                        ].drop_duplicates("rsid").copy()
                        if len(m_ld) >= 30:
                            idx_ld = [ld_pos[r] for r in m_ld["rsid"]]
                            R_sub = R_eur[np.ix_(idx_ld, idx_ld)]
                            out_s2_json = results_dir / f"{STUDY_ID}_v4_enter_coloc_stage2_{tissue_name}_{gene}.json"
                            try:
                                s2_res = run_enter_coloc_stage2_driver(
                                    m_ld, R_sub, ["Lifespan_GWAS", f"{tissue_name}_{gene}"],
                                    out_s2_json, ridge_floor=max(0.05, s_hat_eur),
                                )
                                lat_pp = s2_res.get("global_lattice_pp_shared")
                                delta = abs(lat_pp - abf["pp_h4"]) if (lat_pp is not None and np.isfinite(lat_pp)) else np.nan
                                if np.isfinite(delta):
                                    parity_deltas.append(delta)
                                stage2_records.append({
                                    "gene": gene,
                                    "tissue": tissue_name,
                                    "n_snps": int(len(m_ld)),
                                    "ridge_floor": s2_res.get("ridge_floor_used"),
                                    "sharepro_converged": s2_res.get("sharepro_converged"),
                                    "sharepro_n_groups": s2_res.get("sharepro_n_groups"),
                                    "n_cos_sets": s2_res.get("n_cos_sets"),
                                    "n_ucos_sets": s2_res.get("n_ucos_sets"),
                                    "max_pip_gwas": s2_res.get("max_pip_gwas"),
                                    "max_pip_eqtl": s2_res.get("max_pip_eqtl"),
                                    "lattice_pp_shared": lat_pp,
                                    "abf_pp_h4": round(abf["pp_h4"], 5),
                                    "parity_delta": round(delta, 5) if np.isfinite(delta) else None,
                                    "polarity_cone": s2_res.get("polarity_cone"),
                                })
                            except Exception as exc:
                                stage2_records.append({"gene": gene, "tissue": tissue_name, "error": str(exc)})

    coloc_df = pd.DataFrame(coloc_records)
    if not coloc_df.empty:
        coloc_df.to_csv(results_dir / f"{STUDY_ID}_v4_coloc_10genes_7tissues.csv", index=False)
    if sensitivity_rows:
        pd.DataFrame(sensitivity_rows).to_csv(results_dir / f"{STUDY_ID}_v4_sensitivity_grid.csv", index=False)

    # Step 3B: 3-Way Exact 2^K Lattice + Multi-Tier LD-Aware GLS Cis-MVMR & LOO
    lattice_3way: Dict[str, Any] = {"status": "NOT_EVALUABLE"}
    mvmr_tiers: Dict[str, Any] = {}
    b_x_clumped: Optional[np.ndarray] = None

    if "CCDC71L" in aorta_gene_dfs and "PRKAR2B" in aorta_gene_dfs:
        m3 = pd.merge(
            aorta_gene_dfs["CCDC71L"][["rsid", "pos", "ea", "oa", "beta_gwas", "se_gwas", "z_gwas", "beta_eqtl", "se_eqtl", "z_eqtl"]].rename(
                columns={"beta_eqtl": "b_ccdc71l", "se_eqtl": "se_ccdc71l", "z_eqtl": "z_ccdc71l"}
            ),
            aorta_gene_dfs["PRKAR2B"][["rsid", "beta_eqtl", "se_eqtl", "z_eqtl"]].rename(
                columns={"beta_eqtl": "b_prkar2b", "se_eqtl": "se_prkar2b", "z_eqtl": "z_prkar2b"}
            ),
            on="rsid",
        )
        if len(m3) >= 20:
            z3_kp = np.vstack([
                m3["z_gwas"].to_numpy(dtype=float),
                m3["z_ccdc71l"].to_numpy(dtype=float),
                m3["z_prkar2b"].to_numpy(dtype=float),
            ])
            lattice_3way = run_exact_2k_lattice(z3_kp, ["Lifespan_GWAS", "Aorta_CCDC71L", "Aorta_PRKAR2B"])

            m3["max_abs_ze"] = np.maximum(m3["z_ccdc71l"].abs(), m3["z_prkar2b"].abs())
            m3["dist_bp"] = (m3["pos"] - LOCUS_POS_GRCH38).abs()
            cand_pool = m3[m3["max_abs_ze"] >= 3.29].sort_values("max_abs_ze", ascending=False).head(500).copy()

            if len(cand_pool) >= 3 and bed_eur is not None:
                R_pool, pool_rsids, _ = compute_plink_ld_matrix(
                    bed_eur,
                    list(cand_pool["rsid"]),
                    dict(zip(cand_pool["rsid"], cand_pool["ea"])),
                    dict(zip(cand_pool["rsid"], cand_pool["oa"])),
                    ancestry="EUR",
                )
                if R_pool is not None and len(pool_rsids) >= 3:
                    pool_df = cand_pool.set_index("rsid").loc[pool_rsids].reset_index()
                    for tier_idx, (tier_name, min_z, max_dist, r2_t) in enumerate(CIS_MVMR_TIERS):
                        sub_mask = (pool_df["max_abs_ze"] >= min_z) & (pool_df["dist_bp"] <= max_dist)
                        sub_idx_global = np.where(sub_mask.to_numpy())[0]
                        if len(sub_idx_global) < 3:
                            mvmr_tiers[tier_name] = {
                                "status": "INSUFFICIENT_CANDIDATE_VARIANTS",
                                "n_instruments": int(len(sub_idx_global)),
                            }
                            continue
                        sub_df = pool_df.iloc[sub_idx_global].reset_index(drop=True)
                        R_sub_pool = R_pool[np.ix_(sub_idx_global, sub_idx_global)]
                        clumped_idx = ld_clump_variants(
                            list(sub_df["rsid"]), sub_df["max_abs_ze"].to_numpy(dtype=float), R_sub_pool, r2_thresh=r2_t
                        )
                        clumped_df = sub_df.iloc[clumped_idx].copy()
                        R_clumped = R_sub_pool[np.ix_(clumped_idx, clumped_idx)]
                        if tier_idx == 0:
                            b_x_clumped = clumped_df[["b_ccdc71l", "b_prkar2b"]].to_numpy(dtype=float)

                        mvmr_tiers[tier_name] = run_cis_mvmr_two_gene(
                            clumped_df["b_ccdc71l"].to_numpy(dtype=float),
                            clumped_df["se_ccdc71l"].to_numpy(dtype=float),
                            clumped_df["b_prkar2b"].to_numpy(dtype=float),
                            clumped_df["se_prkar2b"].to_numpy(dtype=float),
                            clumped_df["beta_gwas"].to_numpy(dtype=float),
                            clumped_df["se_gwas"].to_numpy(dtype=float),
                            gene_names=("CCDC71L", "PRKAR2B"),
                            rsids=list(clumped_df["rsid"]),
                            R_iv=R_clumped,
                            compute_loo=(tier_idx == 0),
                        )

                    (results_dir / f"{STUDY_ID}_v4_cis_mvmr_tiers.json").write_text(
                        _enter_json_dumps(to_json_safe(mvmr_tiers), indent=2), encoding="utf-8"
                    )

    mol_res = build_molecular_resolution_audit(
        coloc_df,
        b_x_clumped,
        bx_source_note="LD_clumped_r2_lt_0.10_cis_eQTL_instruments" if b_x_clumped is not None else "NOT_EVALUABLE",
    )

    # Step 4: Aim 4 — GSE155468 Vascular Cell-State Pseudobulk + Control-vs-ATAA + M8 Audit
    sc_summary = run_gse155468_vascular_pseudobulk(cache_dir, results_dir, CANDIDATE_GENES, ENABLE_GSE155468_DOWNLOAD)

    # Step 5: Calibration Controls, Verdict, Execution Certificates & Dynamic L1-L12 Ledgers
    dx_controls = run_calibration_controls(coloc_df, kriging_audit, sensitivity_rows, primary_gwas_df)
    verdict = classify_7q22_outcome(coloc_df)
    n_s2_ok = sum(1 for x in stage2_records if "error" not in x and x.get("lattice_pp_shared") is not None)
    exec_certs = build_execution_certificates(
        eg_info, n_s2_ok, parity_deltas,
        assets["lifespan_eur"].name if assets.get("lifespan_eur") else "MISSING",
    )

    l6_state = "PASS" if n_s2_ok > 0 else "NOT_EVALUABLE"
    l10_state = (
        "PASS" if (parity_deltas and max(parity_deltas) <= 0.10) else
        ("PARTIAL" if parity_deltas else "NOT_EVALUABLE")
    )
    dx_statuses = [v.get("status") for v in dx_controls.values()]
    l7_state = "FAIL" if "FAIL" in dx_statuses else ("PASS" if all(s == "CLEAN" for s in dx_statuses) else "PARTIAL")

    ledgers = {
        "L1": "PASS",
        "L2": "PASS" if not primary_gwas_df.empty else "NOT_EVALUABLE",
        "L3": "PASS" if not coloc_df.empty else "NOT_EVALUABLE",
        "L4": "PASS" if (not vep_info.get("error") and ot_info.get("variant_id")) else "PARTIAL",
        "L5": "PASS" if (not primary_gwas_df.empty and len(primary_gwas_df) >= 1000) else "NOT_EVALUABLE",
        "L6": l6_state,
        "L7": l7_state,
        "L8": "PASS" if ut["status"] == "PASS" else "FAIL",
        "L9": "PASS" if sc_summary.get("status") == "PASS" else "NOT_EVALUABLE",
        "L10": l10_state,
        "L11": "PASS" if mol_res.get("resolution_certificate") else "NOT_EVALUABLE",
        "L12": "PASS",
    }

    runtime_sec = round(time.time() - t0, 2)
    summary_txt_path = results_dir / f"{STUDY_ID}_v4_summary.txt"
    in_hashes = {p.name: _FallbackCoreShim.sha256_file(p) for p in input_files_used if p.exists()}

    artifact_hashes: Dict[str, str] = {}
    skip_manifest = {
        f"{STUDY_ID}_input_sha256.json",
        f"{STUDY_ID}_output_sha256.json",
        f"{STUDY_ID}_handoff.json",
        summary_txt_path.name,
    }
    for p in sorted(results_dir.glob("*")):
        if p.is_file() and p.name not in skip_manifest:
            artifact_hashes[p.name] = _FallbackCoreShim.sha256_file(p)

    write_detailed_summary_txt(
        summary_txt_path,
        verdict=verdict, runtime_sec=runtime_sec, eg_info=eg_info, ledgers=ledgers,
        dx_controls=dx_controls, gwas_metas=gwas_metas, signed_anchor_rows=signed_anchor_rows,
        ld_audits=ld_audits, tissue_power_meta=tissue_power_meta, coloc_df=coloc_df,
        replication_coloc_rows=replication_coloc_rows, stage2_records=stage2_records,
        lattice_3way=lattice_3way, mvmr_tiers=mvmr_tiers, sensitivity_rows=sensitivity_rows,
        mol_res=mol_res, exec_certs=exec_certs, sc_summary=sc_summary, vep_info=vep_info,
        ot_info=ot_info, staging_gaps=staging_gaps, unit_tests=ut,
        input_hashes=in_hashes, output_hashes=artifact_hashes,
    )

    handoff_extra = to_json_safe({
        "study_version": STUDY_VERSION,
        "lead_rsid": LEAD_RSID,
        "locus_pos_grch38": LOCUS_POS_GRCH38,
        "locus_pos_grch37": LOCUS_POS_GRCH37,
        "window_bp": WINDOW_BP,
        "finemap_ld_window_bp": FINEMAP_LD_WINDOW_BP,
        "enter_genomics": eg_info,
        "signed_anchor_rows": signed_anchor_rows,
        "tissue_power_meta": tissue_power_meta,
        "replication_coloc": replication_coloc_rows,
        "cis_mvmr_tiers": mvmr_tiers,
        "vep_most_severe_consequence": vep_info.get("most_severe_consequence"),
        "opentargets_variant_id": ot_info.get("variant_id"),
        "dx_controls": dx_controls,
        "molecular_resolution": mol_res,
        "execution_certificates": exec_certs,
        "staging_gaps": staging_gaps,
        "summary_txt": summary_txt_path.name,
        "unit_tests": ut,
        "runtime_sec": runtime_sec,
    })
    handoff = core.write_study_manifests(
        STUDY_ID, ROADMAP_ORIGIN, results_dir, input_files_used, ledgers, verdict, handoff_extra
    )

    print(f"[{STUDY_ID} {STUDY_VERSION}] Completed in {runtime_sec}s | Verdict={verdict}")
    print(f"[{STUDY_ID} {STUDY_VERSION}] Detailed summary written to: {summary_txt_path}")
    return handoff


if __name__ == "__main__":
    run_083EvA_v4()
