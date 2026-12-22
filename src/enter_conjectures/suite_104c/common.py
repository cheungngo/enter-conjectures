"""
Programme EC-2026 — Suite 104C v2.0 Common Infrastructure & ENTER-Genomics Bridge
Governance: ENTER-SIS 4.4 | cheungngo/enter-genomics v0.10.0
Epistemic Locks: PUBLIC_DATA_ONLY=True | MISSING_AS_ZERO=False | BAR_INCREMENT=0
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import os
import tempfile
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# Paths & Environment
# ---------------------------------------------------------------------------
SUITE_ROOT = Path(os.environ.get("SUITE_104C_ROOT", str(Path(__file__).resolve().parents[3])))
RESULTS_DIR = SUITE_ROOT / "results" / "104C"
FIGURES_DIR = RESULTS_DIR / "figures"
CACHE_DIR = Path(tempfile.gettempdir()) / "104c_cache"
DOCS_DIR = SUITE_ROOT / "docs"
TMP_STAGE = Path(tempfile.gettempdir()) / "104c_data"

def ensure_dirs() -> None:
    for _d in (RESULTS_DIR, FIGURES_DIR, CACHE_DIR, DOCS_DIR, TMP_STAGE):
        _d.mkdir(parents=True, exist_ok=True)

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

# ---------------------------------------------------------------------------
# Auto-discover cheungngo/enter-genomics
# ---------------------------------------------------------------------------
ENTER_GENOMICS_LOADED = False
ENTER_GENOMICS_VERSION = "unavailable"
ENTER_GENOMICS_MODULES: List[str] = []

for _cand in (
    Path(tempfile.gettempdir()) / "enter-genomics",
    Path("/content/enter-genomics"),
    SUITE_ROOT / "enter-genomics",
    Path.cwd() / "enter-genomics",
):
    if _cand.is_dir():
        _src = _cand / "src"
        if _src.is_dir() and str(_src) not in sys.path:
            sys.path.insert(0, str(_src))
        _pkgs = _cand / "packages"
        if _pkgs.is_dir():
            for _p in sorted(_pkgs.iterdir()):
                _sp = _p / "src"
                _target = _sp if _sp.is_dir() else _p
                if _target.is_dir() and str(_target) not in sys.path:
                    sys.path.insert(0, str(_target))
        break

try:
    import enter_genomics  # type: ignore
    import enter_core  # type: ignore
    import cgr_enter  # type: ignore
    import enter_coloc  # type: ignore
    import enter_cell  # type: ignore

    ENTER_GENOMICS_LOADED = True
    ENTER_GENOMICS_VERSION = str(getattr(enter_genomics, "__version__", "0.10.0"))
    ENTER_GENOMICS_MODULES = [
        "enter_genomics", "enter_core", "cgr_enter", "enter_coloc", "enter_cell"
    ]
except Exception as _eg_err:
    enter_genomics = None  # type: ignore
    enter_core = None  # type: ignore
    cgr_enter = None  # type: ignore
    enter_coloc = None  # type: ignore
    enter_cell = None  # type: ignore


# ---------------------------------------------------------------------------
# Governance Constants & Bot-Miss Ledger
# ---------------------------------------------------------------------------
GOVERNANCE_CONTRACT: Dict[str, Any] = {
    "programme": "EC-2026",
    "suite": "104C",
    "version": "2.0.0",
    "governance": "ENTER-SIS-4.4",
    "enter_genomics_loaded": ENTER_GENOMICS_LOADED,
    "enter_genomics_version": ENTER_GENOMICS_VERSION,
    "PUBLIC_DATA_ONLY": True,
    "ANONYMOUS_DOWNLOAD_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "COMPARTMENT_QUARANTINE": True,
    "PHENOTYPE_QUARANTINE": True,
    "SPECIES_QUARANTINE": True,
    "PROXY_COMPOUND_QUARANTINE": True,
    "STRICT_RFC8259_JSON": True,
}

BOT_MISS_LOG_PATH = RESULTS_DIR / "104C_BOT_MISS_LEDGER.jsonl"


def record_bot_miss(
    study_id: str,
    code: str,
    resource: str,
    reason: str,
    severity: str = "INFO",
) -> str:
    sentinel = f"bot_MISS[{code}]"
    entry = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "study_id": study_id,
        "sentinel": sentinel,
        "code": code,
        "resource": resource,
        "reason": reason,
        "severity": severity,
    }
    with open(BOT_MISS_LOG_PATH, "a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, allow_nan=False) + "\n")
    return sentinel


# ---------------------------------------------------------------------------
# Frozen 24 Canonical & Disjoint Modules + CGR v2 Panels
# ---------------------------------------------------------------------------
FROZEN_MODULES_CANONICAL: Dict[str, List[str]] = {
    "M01_MitoTransl": [
        "MRPL34", "MRPS27", "MRPL15", "LARS2", "MRPL11", "MRPL12", "MRPL13", "MRPL14",
        "MRPL16", "MRPL17", "MRPL18", "MRPL19", "MRPL20", "MRPL21", "MRPL22", "MRPL23",
        "MRPL24", "MRPL27", "MRPL28", "MRPL3", "MRPL32", "MRPL33", "MRPL35", "MRPL36",
        "MRPL37", "MRPL38", "MRPL39", "MRPL4", "MRPL40", "MRPL41", "MRPL43", "MRPL44",
        "MRPL45", "MRPL46", "MRPL47", "MRPL48", "MRPL49", "MRPL50", "MRPL51", "MRPL52",
        "MRPL53", "MRPL54", "MRPL55", "MRPS10", "MRPS11", "MRPS12", "MRPS14", "MRPS15",
        "MRPS16", "MRPS17", "MRPS18A", "MRPS18B", "MRPS18C", "MRPS2", "MRPS21", "MRPS22",
        "MRPS23", "MRPS24", "MRPS25", "MRPS26", "MRPS28", "MRPS30", "MRPS31", "MRPS33",
        "MRPS34", "MRPS35", "MRPS5", "MRPS6", "MRPS7", "MRPS9", "TUFM", "GFM1", "GFM2",
        "TSFM", "MTIF2", "MTIF3", "MTRF1", "MTRF1L", "CARS2", "DARS2", "EARS2", "FARS2",
        "HARS2", "IARS2", "MARS2", "NARS2", "PARS2", "RARS2", "SARS2", "TARS2", "VARS2",
        "WARS2", "YARS2", "MRRF", "DAP3", "GADD45GIP1", "ICT1", "MALSU1", "PTCD3", "AURKAIP1"
    ],
    "M02_CytoRibosome": [
        "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL7A", "RPL8", "RPL9", "RPL10", "RPL10A",
        "RPL11", "RPL12", "RPL13", "RPL13A", "RPL14", "RPL15", "RPL17", "RPL18", "RPL18A",
        "RPL19", "RPL21", "RPL22", "RPL23", "RPL23A", "RPL24", "RPL26", "RPL27", "RPL27A",
        "RPL28", "RPL29", "RPL30", "RPL31", "RPL32", "RPL34", "RPL35", "RPL35A", "RPL36",
        "RPL37", "RPL37A", "RPL38", "RPL39", "RPS2", "RPS3", "RPS3A", "RPS4X", "RPS5",
        "RPS6", "RPS7", "RPS8", "RPS9", "RPS10", "RPS11", "RPS12", "RPS13", "RPS14",
        "RPS15", "RPS15A", "RPS16", "RPS17", "RPS18", "RPS19", "RPS20", "RPS21", "RPS23",
        "RPS24", "RPS25", "RPS26", "RPS27", "RPS27A", "RPS28", "RPS29", "RPSA"
    ],
    "M03_OXPHOS": [
        "NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFA6", "NDUFA8", "NDUFA9", "NDUFA10",
        "NDUFB3", "NDUFB5", "NDUFB6", "NDUFB8", "NDUFB9", "NDUFB11", "NDUFS1", "NDUFS2",
        "NDUFS3", "NDUFS4", "NDUFS7", "NDUFS8", "NDUFV1", "NDUFV2", "SDHA", "SDHB", "SDHC",
        "SDHD", "UQCRB", "UQCRC1", "UQCRC2", "UQCRFS1", "UQCRH", "UQCRQ", "COX4I1", "COX5A",
        "COX5B", "COX6A1", "COX6B1", "COX6C", "COX7A2", "COX7B", "COX7C", "COX8A", "ATP5F1A",
        "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5PB",
        "ATP5PD", "ATP5PF", "ATP5PO", "ATP5A1", "ATP5B", "ATP5C1", "ATP5O"
    ],
    "M04_MitoRNA": [
        "POLRMT", "TFB2M", "TEFM", "MTERF1", "MTERF2", "MTERF3", "MTERF4", "PNPT1", "SUPV3L1",
        "LRPPRC", "SLIRP", "FASTKD2", "FASTKD5", "GRSF1", "MRPP1", "TRMT10C", "HSD17B10",
        "PRORP", "ELAC2", "MTPAP", "PDE12", "ERAL1", "NOA1", "PTCD1", "PTCD2"
    ],
    "M05_MitoBiogenesis": [
        "PPARGC1A", "PPARGC1B", "PPRC1", "NRF1", "NFE2L2", "TFAM", "TFB1M", "ESRRA", "SIRT1",
        "SIRT3", "PRKAA1", "PRKAA2", "MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "TOMM20",
        "TOMM40", "TIMM23", "TIMM8A", "SLC25A5", "LONP1", "CLPP", "HSPD1", "HSPE1"
    ],
    "M06_Inflammation": [
        "TNF", "IL1B", "IL6", "CXCL8", "CCL2", "TLR2", "TLR4", "MYD88", "NFKB1", "RELA",
        "NLRP3", "CASP1", "PTGS2", "S100A8", "S100A9", "S100A12", "MMP9", "OSM", "TNFAIP3",
        "IL1RN", "CXCL1", "CXCL2", "CCL3", "CCL4", "STAT3", "SOCS3"
    ],
    "M07_Glucocorticoid": [
        "FKBP5", "TSC22D3", "ZBTB16", "PER1", "DDIT4", "SGK1", "DUSP1", "KLF9", "NR3C1",
        "ERRFI1", "NFKBIA", "CEBPD", "IRS2", "BCL2L11", "GLUL", "PDK4", "MT1X", "MT2A"
    ],
    "M08_ISR": [
        "ATF4", "DDIT3", "PPP1R15A", "TRIB3", "ASNS", "CHAC1", "SESN2", "SLC7A11", "EIF2AK1",
        "EIF2AK2", "EIF2AK3", "EIF2AK4", "EIF2S1", "ATF3", "GDF15", "FGF21", "HSPA5", "XBP1"
    ],
    "M09_NAD_Salvage": [
        "NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1", "NMRK2", "QPRT", "NADSYN1",
        "NNMT", "SLC25A51"
    ],
    "M10_NAD_Consumption": [
        "CD38", "BST1", "SARM1", "PARP1", "PARP2", "PARP9", "PARP14", "SIRT2", "SIRT4",
        "SIRT5", "SIRT6", "SIRT7"
    ],
    "M11_Redox": [
        "GPX1", "GPX4", "GCLC", "GCLM", "GSS", "GSR", "SOD1", "SOD2", "CAT", "TXN", "TXN2",
        "TXNRD1", "TXNRD2", "PRDX1", "PRDX2", "PRDX3", "PRDX5", "NQO1", "HMOX1", "GLRX"
    ],
    "M12_GlutClearance": [
        "SLC1A2", "SLC1A3", "SLC1A1", "GLUL", "GLS", "GLS2", "ALDH5A1", "ABAT", "GAD1", "GAD2"
    ],
    "M13_GlutamineSupply": [
        "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5", "SLC38A7", "GOT1", "GOT2", "GLUD1"
    ],
    "M14_SynapticVesicle": [
        "SYN1", "SYN2", "SYN3", "SYP", "SNAP25", "STX1A", "VAMP2", "SYT1", "SV2A", "SLC17A7",
        "SLC17A6", "RAB3A", "UNC13A", "RIMS1", "BSN", "PCLO"
    ],
    "M15_LTP_Polarity": [
        "GRIA1", "GRIA2", "GRIN1", "GRIN2A", "GRIN2B", "CAMK2A", "CAMK2B", "MAPK1", "MAPK3",
        "CREB1", "ARC", "DLG4", "SHANK1", "SHANK3", "HOMER1", "PRKCA", "PPP1CA", "NOS1AP"
    ],
    "M16_BDNF_TrkB": [
        "BDNF", "NTRK2", "AKT1", "AKT2", "PIK3CA", "MTOR", "RPTOR", "RPS6KB1", "EIF4EBP1",
        "GSK3B", "NGFR", "SORT1", "PLCG1", "SHC1"
    ],
    "M17_IonCalcium": [
        "SRL", "RYR1", "RYR2", "ATP2A1", "ATP2A2", "ATP2A3", "SIGMAR1", "STIM1", "ORAI1",
        "SLC12A5", "SLC12A2", "SCN8A", "CACNA1C", "CACNA1G", "ITPR1", "MCU", "MICU1", "SLC8A1"
    ],
    "M18_OligoDiff": [
        "SOX10", "MYRF", "GPR17", "OLIG1", "OLIG2", "MBP", "PLP1", "MOG", "MAG", "CNP",
        "MOBP", "ERMN", "OPALIN", "CSPG4", "PDGFRA", "SLC16A1"
    ],
    "M19_NVU": [
        "CD40", "CLDN5", "TJP1", "OCLN", "PDGFRB", "AQP4", "PECAM1", "CDH5", "VWF", "FLT1",
        "KDR", "MFSD2A", "SLC2A1", "ABCB1", "ABCG2", "NOTCH3"
    ],
    "M20_CCT_TRiC": [
        "TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "PFDN1", "PFDN2",
        "PFDN4", "PFDN5", "PFDN6"
    ],
    "M21_DNARepair": [
        "BRCA1", "BRCA2", "RAD51", "ATM", "ATR", "CHEK1", "CHEK2", "TP53BP1", "XRCC1",
        "XRCC5", "XRCC6", "PRKDC", "OGG1", "APEX1", "POLB", "ERCC1", "XPA", "MLH1", "MSH2"
    ],
    "M22_Polyamine": [
        "ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "SMOX", "DHPS", "DOHH", "EIF5A",
        "EIF5A2", "OAZ1", "AZIN1"
    ],
    "M23_Endocannabinoid": [
        "FAAH", "MGLL", "DAGLA", "DAGLB", "NAPEPLD", "CNR1", "CNR2", "PPARA", "PPARG",
        "EPHX2", "ABHD6", "ABHD12", "TRPV1"
    ],
    "M24_Cholinergic": [
        "ACHE", "BCHE", "CHAT", "SLC5A7", "SLC18A3", "CHRNA4", "CHRNA7", "CHRNB2", "CHRM1",
        "CHRM2", "CHRM3", "CHRM4"
    ],
    "M25_Circadian": [
        "CLOCK", "ARNTL", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP",
        "RORA", "TIMELESS"
    ],
}

CORE4_GENES = ["MRPL34", "MRPS27", "MRPL15", "LARS2"]

# Build strictly disjoint sensitivity modules (first-owner assignment in M01..M25 order)
def build_disjoint_modules(canonical: Mapping[str, Sequence[str]]) -> Dict[str, List[str]]:
    seen = set()
    disjoint: Dict[str, List[str]] = {}
    for k, genes in canonical.items():
        clean = []
        for g in genes:
            if g not in seen:
                seen.add(g)
                clean.append(g)
        disjoint[k] = clean
    return disjoint


FROZEN_MODULES_DISJOINT = build_disjoint_modules(FROZEN_MODULES_CANONICAL)


# ---------------------------------------------------------------------------
# Strict JSON / SHA-256 / Execution Witness Helpers
# ---------------------------------------------------------------------------
def sanitize_for_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_for_json(v) for v in obj]
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, Path):
        return str(obj)
    return obj


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def write_strict_json(path: Path, payload: Mapping[str, Any]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_for_json(payload)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(clean, fh, indent=2, allow_nan=False, sort_keys=False)
    return path


def emit_study_result(
    study_id: str,
    title: str,
    track: str,
    status: str,
    method_grade: str,
    evidence_grade: str,
    datasets: Sequence[Dict[str, Any]],
    primary_results: Dict[str, Any],
    secondary_results: Optional[Dict[str, Any]] = None,
    limitations: Optional[Sequence[str]] = None,
    bot_miss_entries: Optional[Sequence[str]] = None,
    enter_genomics_algos: Optional[Sequence[str]] = None,
) -> Path:
    sdir = RESULTS_DIR / study_id
    sdir.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema": "ENTER-SIS-4.4/STUDY-RESULT/2.0",
        "study_id": study_id,
        "title": title,
        "track": track,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "status": status,
        "method_grade": method_grade,
        "evidence_grade": evidence_grade,
        "governance": GOVERNANCE_CONTRACT,
        "enter_genomics_algorithms_used": list(enter_genomics_algos or []),
        "datasets": list(datasets),
        "primary_results": primary_results,
        "secondary_results": secondary_results or {},
        "limitations": list(limitations or []),
        "bot_miss_sentinels": list(bot_miss_entries or []),
    }
    res_path = write_strict_json(sdir / f"{study_id}_results.json", payload)
    witness = {
        "schema": "ENTER-EXECUTION-WITNESS/1.0",
        "study_id": study_id,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "enter_genomics_loaded": ENTER_GENOMICS_LOADED,
        "enter_genomics_version": ENTER_GENOMICS_VERSION,
        "result_file": res_path.name,
        "result_sha256": sha256_file(res_path),
        "status": status,
        "method_grade": method_grade,
        "evidence_grade": evidence_grade,
        "bar_increment": 0,
        "public_data_only": True,
        "synthetic_observations": False,
    }
    write_strict_json(sdir / f"{study_id}_witness.json", witness)
    return res_path


# ---------------------------------------------------------------------------
# Network / Download Helpers (IPv4 curl + gzip check + cache)
# ---------------------------------------------------------------------------
def download_file(
    url: str,
    dest: Path,
    timeout: int = 45,
    max_mb: float = 180.0,
) -> Tuple[bool, str, Optional[str]]:
    """Download public file with curl -4; verify non-HTML and gzip integrity."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 100:
        return True, "CACHED", sha256_file(dest)

    # Quick HEAD check for size cap
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT}, method="HEAD")
        with urllib.request.urlopen(req, timeout=12) as r:
            cl = r.headers.get("Content-Length")
            if cl and int(cl) > max_mb * 1024 * 1024:
                return False, f"EXCEEDS_DISK_CAP_{int(cl)/(1024*1024):.1f}MB", None
    except Exception:
        pass

    tmp_dest = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fSL", "--connect-timeout", "15", "--max-time", str(timeout),
        "--retry", "3", "--retry-delay", "1",
        "-A", USER_AGENT, "-o", str(tmp_dest), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not tmp_dest.exists() or tmp_dest.stat().st_size == 0:
        if tmp_dest.exists():
            tmp_dest.unlink(missing_ok=True)
        return False, f"CURL_RC_{res.returncode}", None

    # Check for HTML error page disguised as data
    with open(tmp_dest, "rb") as fh:
        head = fh.read(256)
    if (head.lstrip().lower().startswith(b"<!doctype html") or head.lstrip().lower().startswith(b"<html")) and not url.endswith(".html"):
        tmp_dest.unlink(missing_ok=True)
        return False, "HTML_ERROR_DOCUMENT", None

    if dest.suffix == ".gz":
        gchk = subprocess.run(["gzip", "-t", str(tmp_dest)], capture_output=True)
        if gchk.returncode != 0:
            tmp_dest.unlink(missing_ok=True)
            return False, "CORRUPT_GZIP", None

    shutil.move(str(tmp_dest), str(dest))
    return True, "DOWNLOADED", sha256_file(dest)


def fetch_json_url(url: str, timeout: int = 20) -> Tuple[bool, Any]:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return True, json.loads(r.read().decode("utf-8", errors="replace"))
    except Exception as e:
        return False, str(e)


def list_ftp_dir(url: str, timeout: int = 15) -> List[str]:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        with urllib.request.urlopen(req, timeout=timeout) as r:
            html = r.read().decode("utf-8", errors="replace")
        return list(dict.fromkeys(re.findall(r'href="([^"?/][^"]*)"', html)))
    except Exception:
        return []


def geo_prefix(gse: str) -> str:
    num = gse[3:]
    return "GSE" + (num[:-3] if len(num) > 3 else "") + "nnn"


def geo_matrix_url(gse: str) -> Optional[str]:
    base = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{geo_prefix(gse)}/{gse}/matrix/"
    files = list_ftp_dir(base)
    mats = [f for f in files if f.endswith("_series_matrix.txt.gz")]
    if mats:
        return base + mats[0]
    return None


# ---------------------------------------------------------------------------
# GEO Series Matrix & GPL Platform Annotation Parser
# ---------------------------------------------------------------------------
def parse_geo_series_matrix(
    path: Path,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, Any]]:
    """Return (expr_df [probes x samples], pheno_df [samples x metadata], series_info)."""
    meta: Dict[str, List[str]] = {}
    series_info: Dict[str, Any] = {}
    char_rows: List[List[str]] = []
    data_lines: List[str] = []
    in_table = False

    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Series_title"):
                series_info["title"] = line.split("\t", 1)[1].strip().strip('"')
            elif line.startswith("!Series_platform_id"):
                series_info["platform"] = line.split("\t", 1)[1].strip().strip('"')
            elif line.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta["title"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_rows.append([x.strip().strip('"') for x in line.rstrip("\r\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
            elif in_table:
                data_lines.append(line)

    n_samples = len(meta.get("gsm", []))
    pheno_dict: Dict[str, List[str]] = {
        "gsm": meta.get("gsm", []),
        "title": meta.get("title", [""] * n_samples)[:n_samples],
        "source": meta.get("source", [""] * n_samples)[:n_samples],
    }
    for idx, crow in enumerate(char_rows):
        crow = (crow + [""] * n_samples)[:n_samples]
        # Try to extract key name from "key: val"
        keys = [c.split(":", 1)[0].strip().lower() for c in crow if ":" in c]
        col_name = keys[0] if keys else f"char_{idx}"
        if col_name in pheno_dict:
            col_name = f"{col_name}_{idx}"
        vals = [c.split(":", 1)[1].strip() if ":" in c else c for c in crow]
        pheno_dict[col_name] = vals
    pheno_df = pd.DataFrame(pheno_dict)
    if "gsm" in pheno_df.columns and len(pheno_df) > 0:
        pheno_df = pheno_df.set_index("gsm", drop=False)

    if len(data_lines) <= 1:
        return pd.DataFrame(), pheno_df, series_info

    expr_df = pd.read_csv(io.StringIO("".join(data_lines)), sep="\t", index_col=0, low_memory=False)
    expr_df.index = expr_df.index.astype(str).str.strip().str.strip('"')
    expr_df.columns = [str(c).strip().strip('"') for c in expr_df.columns]
    for c in expr_df.columns:
        expr_df[c] = pd.to_numeric(expr_df[c], errors="coerce")
    return expr_df, pheno_df, series_info


def fetch_gpl_symbol_map(gpl: str) -> Dict[str, str]:
    """Download GPL annotation (.annot.gz or family soft) and map probe ID -> HGNC symbol."""
    cache_json = CACHE_DIR / f"{gpl}_probe2sym.json"
    if cache_json.exists():
        with open(cache_json, "r", encoding="utf-8") as fh:
            return json.load(fh)

    gpl_num = gpl[3:]
    gpl_pref = "GPL" + (gpl_num[:-3] if len(gpl_num) > 3 else "") + "nnn"
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{gpl_pref}/{gpl}/annot/{gpl}.annot.gz"
    soft_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{gpl_pref}/{gpl}/soft/{gpl}_family.soft.gz"

    mapping: Dict[str, str] = {}
    tmp_p = TMP_STAGE / f"{gpl}.annot.gz"
    ok, _, _ = download_file(annot_url, tmp_p, timeout=45, max_mb=120)
    if not ok:
        tmp_p = TMP_STAGE / f"{gpl}_family.soft.gz"
        ok, _, _ = download_file(soft_url, tmp_p, timeout=60, max_mb=160)

    if ok and tmp_p.exists():
        try:
            in_tbl = False
            header: List[str] = []
            id_idx = 0
            sym_idx = -1
            with gzip.open(tmp_p, "rt", encoding="utf-8", errors="replace") as fh:
                for line in fh:
                    if line.startswith("!platform_table_begin"):
                        in_tbl = True
                        header = []
                        continue
                    if line.startswith("!platform_table_end"):
                        break
                    if not in_tbl:
                        continue
                    parts = line.rstrip("\r\n").split("\t")
                    if not header:
                        header = [h.strip().lower() for h in parts]
                        for cand in (
                            "gene symbol", "symbol", "gene_symbol", "ilmn_gene", "hgnc_symbol",
                            "gene_assignment", "orf", "gene"
                        ):
                            for i, h in enumerate(header):
                                if h == cand or (cand in h and "id" not in h and "title" not in h):
                                    sym_idx = i
                                    break
                            if sym_idx >= 0:
                                break
                        continue
                    if sym_idx < 0 or len(parts) <= max(id_idx, sym_idx):
                        continue
                    pid = parts[id_idx].strip()
                    raw_sym = parts[sym_idx].strip()
                    if not raw_sym or raw_sym in ("---", "NA", "nan"):
                        continue
                    # Handle "SYM1 /// SYM2" or Affy gene_assignment "NM_... // SYM // desc"
                    if " // " in raw_sym:
                        toks = [t.strip() for t in raw_sym.split(" // ")]
                        sym = toks[1] if len(toks) > 1 else toks[0]
                    else:
                        sym = re.split(r"[\s/,;|]+", raw_sym)[0]
                    sym = sym.upper()
                    if sym and len(sym) <= 25 and re.match(r"^[A-Z0-9][A-Z0-9._-]*$", sym):
                        mapping[pid] = sym
        finally:
            tmp_p.unlink(missing_ok=True)

    if mapping:
        with open(cache_json, "w", encoding="utf-8") as fh:
            json.dump(mapping, fh, allow_nan=False)
    return mapping


def map_expr_to_symbols(expr_df: pd.DataFrame, gpl: Optional[str] = None) -> pd.DataFrame:
    """Map probe/Ensembl/Entrez IDs to HGNC uppercase gene symbols; collapse duplicates by mean."""
    if expr_df.empty:
        return expr_df
    idx_sample = [str(x) for x in expr_df.index[:50]]
    # Check if already HGNC symbols
    known = set(sum(FROZEN_MODULES_CANONICAL.values(), []))
    upper_idx = expr_df.index.astype(str).str.upper()
    overlap_direct = len(set(upper_idx) & known)
    if overlap_direct >= 40:
        df = expr_df.copy()
        df.index = upper_idx
        return df.groupby(level=0).mean()

    # Check if Ensembl IDs
    if any(s.startswith("ENSG") for s in idx_sample):
        ens_map = load_ensembl_to_symbol_map()
        clean_ens = expr_df.index.astype(str).str.split(".").str[0]
        mapped = clean_ens.map(ens_map)
        df = expr_df.loc[mapped.notna()].copy()
        df.index = mapped[mapped.notna()].values
        return df.groupby(level=0).mean()

    # Use GPL probe map
    if gpl:
        pmap = fetch_gpl_symbol_map(gpl)
        if pmap:
            mapped = expr_df.index.astype(str).map(pmap)
            df = expr_df.loc[mapped.notna()].copy()
            df.index = mapped[mapped.notna()].values
            return df.groupby(level=0).mean()

    return expr_df


def load_ensembl_to_symbol_map() -> Dict[str, str]:
    cache_p = CACHE_DIR / "ensembl_to_symbol.json"
    if cache_p.exists():
        with open(cache_p, "r", encoding="utf-8") as fh:
            return json.load(fh)
    # Build from NCBI Homo_sapiens.gene_info.gz if present
    gi_path = CACHE_DIR / "Homo_sapiens.gene_info.gz"
    ens_map: Dict[str, str] = {}
    if gi_path.exists():
        with gzip.open(gi_path, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline()
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 6:
                    continue
                sym = parts[2].strip().upper()
                dbxrefs = parts[5]
                for tok in dbxrefs.split("|"):
                    if tok.startswith("Ensembl:ENSG"):
                        ens_id = tok.split(":", 1)[1].split(".")[0]
                        ens_map[ens_id] = sym
    if ens_map:
        with open(cache_p, "w", encoding="utf-8") as fh:
            json.dump(ens_map, fh, allow_nan=False)
    return ens_map


def ensure_log2_norm(expr_df: pd.DataFrame) -> pd.DataFrame:
    """Apply log2(x+1) if raw counts / linear intensities (99th percentile > 30)."""
    vals = expr_df.to_numpy(dtype=float)
    finite = vals[np.isfinite(vals)]
    if finite.size == 0:
        return expr_df
    p99 = float(np.percentile(finite, 99))
    if p99 > 30.0:
        clipped = np.clip(vals, 0.0, None)
        return pd.DataFrame(np.log2(clipped + 1.0), index=expr_df.index, columns=expr_df.columns)
    return expr_df


# ---------------------------------------------------------------------------
# Module Scoring & Statistical Engines (Powered by cheungngo/enter-genomics)
# ---------------------------------------------------------------------------
def score_modules(
    expr_df: pd.DataFrame,
    modules: Mapping[str, Sequence[str]] = FROZEN_MODULES_CANONICAL,
    min_genes: int = 3,
) -> Tuple[pd.DataFrame, Dict[str, int]]:
    """Row-wise z-score per gene across samples, then mean across module genes."""
    if expr_df.empty:
        return pd.DataFrame(), {}
    df = ensure_log2_norm(expr_df)
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=1).replace(0, np.nan)
    zdf = df.sub(mu, axis=0).div(sd, axis=0)
    scores: Dict[str, pd.Series] = {}
    cov: Dict[str, int] = {}
    idx_set = set(zdf.index)
    for mname, genes in modules.items():
        present = [g for g in genes if g in idx_set]
        cov[mname] = len(present)
        if len(present) >= min_genes:
            scores[mname] = zdf.loc[present].mean(axis=0)
    return pd.DataFrame(scores), cov


def hedges_g(x1: np.ndarray, x0: np.ndarray) -> Dict[str, float]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"g": float("nan"), "se": float("nan"), "t": float("nan"), "p": float("nan"), "n1": n1, "n0": n0}
    s1 = float(np.var(a, ddof=1))
    s0 = float(np.var(b, ddof=1))
    sp = math.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / max(n1 + n0 - 2, 1))
    if sp == 0:
        return {"g": 0.0, "se": float("nan"), "t": 0.0, "p": 1.0, "n1": n1, "n0": n0}
    d = (float(np.mean(a)) - float(np.mean(b))) / sp
    df = n1 + n0 - 2
    J = 1.0 - 3.0 / (4.0 * df - 1.0) if df > 1 else 1.0
    g = d * J
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g * g) / (2.0 * (n1 + n0)))
    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
    return {"g": float(g), "se": float(se), "t": float(t_stat), "p": float(p_val), "n1": n1, "n0": n0}


def eg_adjust_pvalues(pvals: Sequence[float]) -> List[float]:
    arr = [float(p) if (p is not None and np.isfinite(p)) else 1.0 for p in pvals]
    if not arr:
        return []
    if ENTER_GENOMICS_LOADED and enter_core is not None:
        try:
            res = enter_core.adjust_pvalues(arr)
            if hasattr(res, "value") and hasattr(res.value, "adjusted"):
                return [float(x) for x in res.value.adjusted]
            if hasattr(res, "value") and hasattr(res.value, "q_values"):
                return [float(x) for x in res.value.q_values]
        except Exception:
            pass
    # BH fallback
    n = len(arr)
    order = np.argsort(arr)
    ranked = np.asarray(arr)[order]
    q = ranked * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n)
    out[order] = q
    return [float(x) for x in out]


def eg_acat(pvals: Sequence[float]) -> float:
    clean = [max(min(float(p), 0.999), 1e-300) for p in pvals if p is not None and np.isfinite(p)]
    if not clean:
        return float("nan")
    if ENTER_GENOMICS_LOADED and enter_core is not None:
        try:
            res = enter_core.acat(clean)
            if hasattr(res, "value"):
                for attr in ("p_value", "pvalue", "p"):
                    if hasattr(res.value, attr):
                        return float(getattr(res.value, attr))
        except Exception:
            pass
    t_stat = float(np.mean(np.tan((0.5 - np.asarray(clean)) * np.pi)))
    return float(0.5 - math.atan(t_stat) / math.pi)


def eg_tost(diffs: Sequence[float], margin: float = 0.5) -> Dict[str, Any]:
    arr = np.asarray([x for x in diffs if np.isfinite(x)], dtype=float)
    if arr.size < 3:
        return {"n": int(arr.size), "p_tost": None, "equivalent": False, "engine": "insufficient"}
    if ENTER_GENOMICS_LOADED and cgr_enter is not None:
        try:
            r = cgr_enter.tost_equivalence_test(arr, lower_margin=-abs(margin), upper_margin=abs(margin))
            p_tost = max(float(r.p_lower), float(r.p_upper))
            return {
                "n": int(r.n_units),
                "mean_diff": float(r.mean_diff),
                "se_diff": float(r.se_diff),
                "margin": float(abs(margin)),
                "p_tost": p_tost,
                "equivalent": bool(p_tost < 0.05),
                "engine": "cgr_enter.tost_equivalence_test",
            }
        except Exception:
            pass
    m = float(np.mean(arr))
    se = float(np.std(arr, ddof=1) / math.sqrt(arr.size))
    if se == 0:
        return {"n": int(arr.size), "mean_diff": m, "se_diff": 0.0, "margin": abs(margin), "p_tost": 0.0 if abs(m) < abs(margin) else 1.0, "equivalent": abs(m) < abs(margin), "engine": "fallback"}
    p_lo = float(1.0 - stats.t.cdf((m + abs(margin)) / se, df=arr.size - 1))
    p_hi = float(stats.t.cdf((m - abs(margin)) / se, df=arr.size - 1))
    p_tost = max(p_lo, p_hi)
    return {"n": int(arr.size), "mean_diff": m, "se_diff": se, "margin": abs(margin), "p_tost": p_tost, "equivalent": bool(p_tost < 0.05), "engine": "fallback"}


def eg_signflip(diffs: Sequence[float], alternative: str = "two-sided") -> Dict[str, Any]:
    arr = np.asarray([x for x in diffs if np.isfinite(x)], dtype=float)
    if arr.size < 3:
        return {"n": int(arr.size), "mean_diff": None, "p_signflip": None, "engine": "insufficient"}
    if ENTER_GENOMICS_LOADED and cgr_enter is not None:
        try:
            alt = "two-sided" if alternative == "two-sided" else alternative
            r = cgr_enter.exact_donor_signflip_test(arr, alternative=alt)
            p_val = float(getattr(r, "p_value", getattr(r, "signflip_p", np.nan)))
            return {
                "n": int(arr.size),
                "mean_diff": float(np.mean(arr)),
                "dz": float(np.mean(arr) / (np.std(arr, ddof=1) + 1e-12)),
                "p_signflip": p_val,
                "engine": "cgr_enter.exact_donor_signflip_test",
            }
        except Exception:
            pass
    t_stat, p_val = stats.ttest_1samp(arr, 0.0)
    return {
        "n": int(arr.size),
        "mean_diff": float(np.mean(arr)),
        "dz": float(np.mean(arr) / (np.std(arr, ddof=1) + 1e-12)),
        "p_signflip": float(p_val),
        "engine": "fallback_t1samp",
    }


def eg_donor_ols(X: np.ndarray, y: np.ndarray, donor_ids: Sequence[Any]) -> Dict[str, Any]:
    if ENTER_GENOMICS_LOADED and enter_cell is not None:
        try:
            r = enter_cell.donor_clustered_ols(np.asarray(X, dtype=float), np.asarray(y, dtype=float), list(donor_ids))
            return {
                "coef": [float(c) for c in r.coef],
                "se": [float(s) for s in r.se],
                "t_stat": [float(t) for t in r.t_stat],
                "p_value": [float(p) for p in r.p_value],
                "n_donors": int(r.n_donors),
                "engine": "enter_cell.donor_clustered_ols",
            }
        except Exception:
            pass
    import statsmodels.api as sm
    mod = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": np.asarray(donor_ids)})
    return {
        "coef": [float(c) for c in mod.params],
        "se": [float(s) for s in mod.bse],
        "t_stat": [float(t) for t in mod.tvalues],
        "p_value": [float(p) for p in mod.pvalues],
        "n_donors": int(len(set(donor_ids))),
        "engine": "statsmodels_cluster_ols",
    }


def eg_coloc_multiprior(
    beta1: np.ndarray,
    se1: np.ndarray,
    beta2: np.ndarray,
    se2: np.ndarray,
    p12_grid: Sequence[float] = (1e-6, 1e-5, 5e-5),
) -> Dict[str, Any]:
    b1, s1 = np.asarray(beta1, dtype=float), np.asarray(se1, dtype=float)
    b2, s2 = np.asarray(beta2, dtype=float), np.asarray(se2, dtype=float)
    mask = np.isfinite(b1) & np.isfinite(s1) & np.isfinite(b2) & np.isfinite(s2) & (s1 > 0) & (s2 > 0)
    b1, s1, b2, s2 = b1[mask], s1[mask], b2[mask], s2[mask]
    n_snps = int(b1.size)
    if n_snps < 5:
        return {"n_snps": n_snps, "status": "INSUFFICIENT_COVERAGE", "pp_h4_by_p12": {}}

    out_grid: Dict[str, Dict[str, float]] = {}
    engine = "enter_coloc.compute_exact_coloc_abf_cancellation_free"
    if ENTER_GENOMICS_LOADED and enter_coloc is not None:
        try:
            lbf1 = enter_coloc.wakefield_log_abf(beta=b1, se=s1, prior_var_w=0.04).log_abf
            lbf2 = enter_coloc.wakefield_log_abf(beta=b2, se=s2, prior_var_w=0.04).log_abf
            for p12 in p12_grid:
                priors = enter_coloc.ColocPriors(p1=1e-4, p2=1e-4, p12=float(p12))
                res = enter_coloc.compute_exact_coloc_abf_cancellation_free(lbf1, lbf2, priors=priors)
                def _val(x: Any) -> float:
                    return float(x.value) if hasattr(x, "value") else float(x)
                out_grid[f"{p12:.0e}"] = {
                    "PP.H0": _val(res.pp_h0),
                    "PP.H1": _val(res.pp_h1),
                    "PP.H2": _val(res.pp_h2),
                    "PP.H3": _val(res.pp_h3),
                    "PP.H4": _val(res.pp_h4),
                }
        except Exception as e:
            engine = f"fallback_abf({e})"
            out_grid = {}

    if not out_grid:
        W = 0.04
        def _lbf(b: np.ndarray, s: np.ndarray) -> np.ndarray:
            v = s * s
            r = W / (W + v)
            z = b / s
            return 0.5 * (np.log(1.0 - r) + r * z * z)
        l1, l2 = _lbf(b1, s1), _lbf(b2, s2)
        for p12 in p12_grid:
            p1, p2 = 1e-4, 1e-4
            ls0 = 0.0
            ls1 = math.log(p1) + float(np.logaddexp.reduce(l1))
            ls2 = math.log(p2) + float(np.logaddexp.reduce(l2))
            # H3 = sum_{i!=j} exp(l1_i + l2_j)
            log_sum12 = float(np.logaddexp.reduce(l1) + np.logaddexp.reduce(l2))
            log_diag = float(np.logaddexp.reduce(l1 + l2))
            diff = log_sum12 - log_diag
            ls3 = math.log(p1 * p2) + (log_sum12 + math.log1p(-math.exp(-diff)) if diff > 1e-9 else log_diag - 20.0)
            ls4 = math.log(p12) + log_diag
            mx = max(ls0, ls1, ls2, ls3, ls4)
            ex = [math.exp(x - mx) for x in (ls0, ls1, ls2, ls3, ls4)]
            tot = sum(ex)
            out_grid[f"{p12:.0e}"] = {
                "PP.H0": ex[0] / tot, "PP.H1": ex[1] / tot, "PP.H2": ex[2] / tot,
                "PP.H3": ex[3] / tot, "PP.H4": ex[4] / tot,
            }

    h4s = [v["PP.H4"] for v in out_grid.values()]
    h3s = [v["PP.H3"] for v in out_grid.values()]
    if min(h4s) >= 0.80:
        cls = "ROBUST_SHARED_SIGNAL"
    elif max(h4s) >= 0.80 and min(h4s) < 0.80:
        cls = "PRIOR_SENSITIVE"
    elif max(h3s) >= 0.80:
        cls = "DISTINCT_SIGNALS"
    else:
        cls = "NO_DETECTABLE_ASSOCIATION"

    return {
        "n_snps": n_snps,
        "engine": engine,
        "classification": cls,
        "pp_h4_min": float(min(h4s)),
        "pp_h4_max": float(max(h4s)),
        "pp_h4_by_p12": out_grid,
    }


def expression_matched_null_perm(
    expr_df: pd.DataFrame,
    module_genes: Sequence[str],
    case_mask: np.ndarray,
    ctrl_mask: np.ndarray,
    n_perm: int = 1000,
    seed: int = 104,
) -> Dict[str, Any]:
    """Compare observed module Hedges' g against n_perm expression-matched random gene sets."""
    df = ensure_log2_norm(expr_df)
    present = [g for g in module_genes if g in df.index]
    if len(present) < 3:
        return {"n_genes": len(present), "obs_g": None, "p_emp": None}
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=1).replace(0, np.nan)
    zdf = df.sub(mu, axis=0).div(sd, axis=0).dropna(how="all")
    present = [g for g in present if g in zdf.index]
    if len(present) < 3:
        return {"n_genes": len(present), "obs_g": None, "p_emp": None}

    obs_score = zdf.loc[present].mean(axis=0).to_numpy(dtype=float)
    obs_res = hedges_g(obs_score[case_mask], obs_score[ctrl_mask])
    obs_g = obs_res["g"]

    # Decile bins by mean expression
    gene_means = mu.loc[zdf.index]
    bins = pd.qcut(gene_means.rank(method="first"), q=10, labels=False)
    bin_to_genes = {b: bins.index[bins == b].to_numpy() for b in range(10)}
    mod_bins = bins.loc[present].value_counts().to_dict()

    z_mat = zdf.to_numpy(dtype=float)
    g2i = {g: i for i, g in enumerate(zdf.index)}
    bin_to_idx = {b: np.array([g2i[g] for g in gs], dtype=int) for b, gs in bin_to_genes.items()}

    rng = np.random.default_rng(seed)
    null_gs = np.empty(n_perm, dtype=float)
    for k in range(n_perm):
        picked = []
        for b, cnt in mod_bins.items():
            pool = bin_to_idx[b]
            picked.append(rng.choice(pool, size=min(cnt, pool.size), replace=False))
        idx = np.concatenate(picked)
        sc = np.nanmean(z_mat[idx, :], axis=0)
        null_gs[k] = hedges_g(sc[case_mask], sc[ctrl_mask])["g"]

    valid = null_gs[np.isfinite(null_gs)]
    if valid.size == 0 or not np.isfinite(obs_g):
        return {"n_genes": len(present), "obs_g": obs_g, "p_emp": None}
    p_emp = float((np.sum(np.abs(valid) >= abs(obs_g)) + 1.0) / (valid.size + 1.0))
    return {
        "n_genes": len(present),
        "obs_g": float(obs_g),
        "obs_p": float(obs_res["p"]),
        "null_mean_g": float(np.mean(valid)),
        "null_sd_g": float(np.std(valid, ddof=1)),
        "p_emp_two_sided": p_emp,
        "n_perm": int(valid.size),
    }


def compute_frs_scores(mod_df: pd.DataFrame) -> pd.DataFrame:
    """Compute frozen FRS 1.0, FRS 2.0a, and FRS 2.0b without refitting."""
    out = pd.DataFrame(index=mod_df.index)
    if all(c in mod_df.columns for c in ("M01_MitoTransl", "M06_Inflammation", "M07_Glucocorticoid")):
        out["FRS_2_0a"] = mod_df["M01_MitoTransl"] - mod_df["M06_Inflammation"] - mod_df["M07_Glucocorticoid"]
    if all(c in mod_df.columns for c in ("M01_MitoTransl", "M02_CytoRibosome", "M06_Inflammation", "M07_Glucocorticoid")):
        out["FRS_2_0b"] = (mod_df["M01_MitoTransl"] - mod_df["M02_CytoRibosome"]) - mod_df["M06_Inflammation"] - mod_df["M07_Glucocorticoid"]
    if all(c in mod_df.columns for c in ("Core4_MitoTransl", "M06_Inflammation", "M07_Glucocorticoid")):
        out["FRS_1_0"] = mod_df["Core4_MitoTransl"] - mod_df["M06_Inflammation"] - mod_df["M07_Glucocorticoid"]
    return out
