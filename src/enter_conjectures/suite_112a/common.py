"""Common utilities, registries, and ENTER-SIS 4.4 governance for Programme 112A-R2."""
from __future__ import annotations

import glob
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# Wire cheungngo/enter-genomics into sys.path
BASE_DIR = Path(__file__).resolve().parents[3]
EG_ROOT = BASE_DIR.parent / "enter-genomics-main"
if EG_ROOT.exists():
    if str(EG_ROOT / "src") not in sys.path:
        sys.path.insert(0, str(EG_ROOT / "src"))
    for _pkg in sorted(glob.glob(str(EG_ROOT / "packages" / "*"))):
        if os.path.isdir(_pkg):
            if _pkg not in sys.path:
                sys.path.insert(0, _pkg)
            _src = os.path.join(_pkg, "src")
            if os.path.isdir(_src) and _src not in sys.path:
                sys.path.insert(0, _src)

import enter_genomics
import enter_core
import enter_coloc
import enter_cell
import cgr_enter

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
RANDOM_SEED = 1122026
BAR_INCREMENT = 0
PUBLIC_DATA_ONLY = True
SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
UNMEASURED_AS_NEGATIVE = False

SUITE_ROOT = BASE_DIR
RESULTS_DIR = SUITE_ROOT / "results" / "112A"
CONFIGS_DIR = SUITE_ROOT / "configs" / "112A"
DOCS_DIR = SUITE_ROOT / "docs"
RAW_CACHE_DIR = Path(os.environ.get("EC2026_112A_TMP", os.path.join(tempfile.gettempdir(), "112a_raw")))

for _d in [
    RESULTS_DIR / "registry",
    RESULTS_DIR / "genetics",
    RESULTS_DIR / "expression",
    RESULTS_DIR / "pharmacology",
    RESULTS_DIR / "microbiome",
    RESULTS_DIR / "systems",
    RESULTS_DIR / "clinical",
    RESULTS_DIR / "safety",
    RESULTS_DIR / "ledger",
    RESULTS_DIR / "figures",
    RESULTS_DIR / "audit",
    CONFIGS_DIR,
    DOCS_DIR,
    RAW_CACHE_DIR,
]:
    _d.mkdir(parents=True, exist_ok=True)

# 6 compounds (3 primary + 3 secondary)
COMPOUNDS = [
    {"id": "aspartame", "name": "Aspartame", "e_number": "E951", "role": "primary", "pubchem_query": "aspartame", "chembl_query": "aspartame"},
    {"id": "acesulfame_k", "name": "Acesulfame potassium", "e_number": "E950", "role": "primary", "pubchem_query": "acesulfame potassium", "chembl_query": "acesulfame"},
    {"id": "sucralose", "name": "Sucralose", "e_number": "E955", "role": "primary", "pubchem_query": "sucralose", "chembl_query": "sucralose"},
    {"id": "saccharin", "name": "Saccharin", "e_number": "E954", "role": "secondary", "pubchem_query": "saccharin", "chembl_query": "saccharin"},
    {"id": "stevioside", "name": "Stevioside", "e_number": "E960a", "role": "secondary", "pubchem_query": "stevioside", "chembl_query": "stevioside"},
    {"id": "rebaudioside_a", "name": "Rebaudioside A", "e_number": "E960a", "role": "secondary", "pubchem_query": "rebaudioside A", "chembl_query": "rebaudioside A"},
]

# 24 metabolic backbone modules & 48 prespecified target anchors
MODULES_24 = [
    ("M01", "Sweet-taste receptor", "A", ["TAS1R2", "TAS1R3"]),
    ("M02", "Taste GPCR transduction", "A", ["GNAT3", "PLCB2", "ITPR3", "TRPM5"]),
    ("M03", "Alternative chemosensing", "A", ["TAS1R1", "TAS2R14", "TAS2R31", "TRPV1"]),
    ("M04", "Intestinal sodium-glucose transport", "A", ["SLC5A1", "ATP1A1", "ATP1B1"]),
    ("M05", "Facilitative hexose transport", "A", ["SLC2A1", "SLC2A2", "SLC2A5"]),
    ("M06", "Enterocyte differentiation and barrier", "A", ["VIL1", "ALPI", "CDX2", "TJP1"]),
    ("M07", "GLP-1 production and processing", "B", ["GCG", "PCSK1", "DPP4"]),
    ("M08", "GIP signaling", "B", ["GIP", "GIPR"]),
    ("M09", "Incretin receptor signaling", "B", ["GLP1R", "GNAS", "ADCY6", "CREB1"]),
    ("M10", "Beta-cell glucose sensing", "B", ["GCK", "ABCC8", "KCNJ11"]),
    ("M11", "Insulin synthesis and secretion", "B", ["INS", "IAPP", "PDX1", "MAFA"]),
    ("M12", "Insulin signaling", "B", ["INSR", "IRS1", "IRS2", "AKT2"]),
    ("M13", "Renal glucose reabsorption", "C", ["SLC5A2", "LRP2", "AQP1"]),
    ("M14", "Renal organic-anion transport", "C", ["SLC22A6", "SLC22A8", "SLC22A11"]),
    ("M15", "Renal xenobiotic handling", "C", ["ABCC2", "ABCC4", "ABCG2"]),
    ("M16", "Hepatic glucose homeostasis", "C", ["G6PC1", "PCK1", "FOXO1"]),
    ("M17", "Adipogenesis", "C", ["PPARG", "CEBPA", "ADIPOQ"]),
    ("M18", "Lipid and energy sensing", "C", ["PRKAA1", "PRKAA2", "MTOR", "RPTOR"]),
    ("M19", "Mitochondrial oxidative phosphorylation", "D", ["NDUFS1", "SDHB", "UQCRC1", "COX4I1", "ATP5F1A"]),
    ("M20", "TCA cycle and mitochondrial metabolism", "D", ["CS", "IDH3A", "OGDH", "SDHA"]),
    ("M21", "Endoplasmic-reticulum stress", "D", ["XBP1", "ATF4", "DDIT3", "HSPA5"]),
    ("M22", "Redox response", "D", ["NFE2L2", "KEAP1", "SOD2", "GPX1"]),
    ("M23", "SCFA sensing", "D", ["FFAR2", "FFAR3", "HCAR2"]),
    ("M24", "Bile-acid and microbial-metabolite signaling", "D", ["GPBAR1", "NR1H4", "AHR", "FGF19"]),
]

# Exactly 48 prespecified target anchors for the 6 x 48 x 20 = 5,760-cell NNSLedger
TARGETS_48 = [
    ("TAS1R2", "M01", "DIRECT_TARGET"),
    ("TAS1R3", "M01", "DIRECT_TARGET"),
    ("GNAT3", "M02", "DOWNSTREAM_MEDIATOR"),
    ("PLCB2", "M02", "DOWNSTREAM_MEDIATOR"),
    ("ITPR3", "M02", "DOWNSTREAM_MEDIATOR"),
    ("TRPM5", "M02", "DOWNSTREAM_MEDIATOR"),
    ("TAS1R1", "M03", "NEGATIVE_CONTROL"),
    ("TAS2R14", "M03", "DIRECT_TARGET"),
    ("TAS2R31", "M03", "DIRECT_TARGET"),
    ("TRPV1", "M03", "DIRECT_TARGET"),
    ("SLC5A1", "M04", "TRANSPORT_SUBSTRATE"),
    ("ATP1A1", "M04", "DOWNSTREAM_MEDIATOR"),
    ("SLC2A1", "M05", "DISEASE_CONTEXT"),
    ("SLC2A2", "M05", "DOWNSTREAM_MEDIATOR"),
    ("SLC2A5", "M05", "DISEASE_CONTEXT"),
    ("VIL1", "M06", "CELL_MARKER"),
    ("ALPI", "M06", "CELL_MARKER"),
    ("TJP1", "M06", "CELL_MARKER"),
    ("GCG", "M07", "DOWNSTREAM_MEDIATOR"),
    ("PCSK1", "M07", "DOWNSTREAM_MEDIATOR"),
    ("DPP4", "M07", "EXPOSURE_MODIFIER"),
    ("GIP", "M08", "DOWNSTREAM_MEDIATOR"),
    ("GIPR", "M08", "DISEASE_CONTEXT"),
    ("GLP1R", "M09", "DISEASE_CONTEXT"),
    ("GNAS", "M09", "DOWNSTREAM_MEDIATOR"),
    ("GCK", "M10", "DISEASE_CONTEXT"),
    ("ABCC8", "M10", "DISEASE_CONTEXT"),
    ("KCNJ11", "M10", "DISEASE_CONTEXT"),
    ("INS", "M11", "DISEASE_CONTEXT"),
    ("IAPP", "M11", "CELL_MARKER"),
    ("PDX1", "M11", "CELL_MARKER"),
    ("INSR", "M12", "DISEASE_CONTEXT"),
    ("IRS1", "M12", "DISEASE_CONTEXT"),
    ("AKT2", "M12", "DISEASE_CONTEXT"),
    ("SLC5A2", "M13", "NEGATIVE_CONTROL"),
    ("LRP2", "M13", "CELL_MARKER"),
    ("SLC22A6", "M14", "EXPOSURE_MODIFIER"),
    ("SLC22A8", "M14", "EXPOSURE_MODIFIER"),
    ("SLC22A11", "M14", "EXPOSURE_MODIFIER"),
    ("ABCC2", "M15", "EXPOSURE_MODIFIER"),
    ("ABCG2", "M15", "EXPOSURE_MODIFIER"),
    ("PCK1", "M16", "DISEASE_CONTEXT"),
    ("PPARG", "M17", "DISEASE_CONTEXT"),
    ("ADIPOQ", "M17", "CELL_MARKER"),
    ("PRKAA1", "M18", "DISEASE_CONTEXT"),
    ("MTOR", "M18", "DISEASE_CONTEXT"),
    ("FFAR2", "M23", "DOWNSTREAM_MEDIATOR"),
    ("GPBAR1", "M24", "DOWNSTREAM_MEDIATOR"),
]

EVIDENCE_DIMENSIONS_20 = [
    ("E01", "Chemical identity"),
    ("E02", "Experimental structure"),
    ("E03", "Direct binding"),
    ("E04", "Functional activation"),
    ("E05", "Functional inhibition"),
    ("E06", "Transporter substrate evidence"),
    ("E07", "Pharmacokinetic reach"),
    ("E08", "Tissue expression"),
    ("E09", "Single-cell localization"),
    ("E10", "eQTL evidence"),
    ("E11", "sQTL evidence"),
    ("E12", "GWAS colocalization"),
    ("E13", "TWAS"),
    ("E14", "Cis-MR"),
    ("E15", "Pathway convergence"),
    ("E16", "Microbiome association"),
    ("E17", "Human endocrine measurements"),
    ("E18", "Randomized clinical outcomes"),
    ("E19", "Pharmacovigilance"),
    ("E20", "Independent replication"),
]

HYPOTHESES_24 = [
    ("H01", "Genetics", "Sweet-receptor loci share genetic signals with glycemic traits"),
    ("H02", "Genetics", "SGLT loci provide stronger glycemic genetic evidence than receptor loci"),
    ("H03", "Genetics", "Receptor splicing contributes evidence beyond total expression"),
    ("H04", "Genetics", "Genetic associations are tissue-specific"),
    ("H05", "Genetics", "Genetic direction is consistent across adequately powered ancestries"),
    ("H06", "Genetics", "Associations survive neighboring-gene competition"),
    ("H07", "Cellular", "Sweet-receptor subunits are detectable in relevant intestinal endocrine populations"),
    ("H08", "Cellular", "Receptor-SGLT1 coupling survives cell-composition adjustment"),
    ("H09", "Cellular", "SGLT2 is strongly renal-enriched relative to intestinal epithelium"),
    ("H10", "Cellular", "Receptor-related expression varies with islet glycemic state"),
    ("H11", "Cellular", "Islet signals are beta-cell intrinsic"),
    ("H12", "Cellular", "Mitochondrial enrichment survives removal of dominant genes"),
    ("H13", "Pharmacology", "The three primary compounds have distinguishable experimental target profiles"),
    ("H14", "Pharmacology", "Direct SGLT inhibition explains part of NNS activity"),
    ("H15", "Pharmacology", "Ace-K handling is associated with specific renal organic-anion transporters"),
    ("H16", "Pharmacology", "Exposure plausibility differs among the three compounds"),
    ("H17", "Pharmacology", "Shared sweet-receptor engagement does not imply identical downstream activity"),
    ("H18", "Microbiome", "Sucralose produces a distinguishable microbiome-associated signature"),
    ("H19", "Microbiome", "Aspartame and sucralose differ in their microbiome-associated effects"),
    ("H20", "Microbiome", "Individual response heterogeneity exceeds background temporal variation"),
    ("H21", "Microbiome", "Microbiome findings replicate beyond a single study"),
    ("H22", "Clinical", "Carbohydrate co-exposure modifies glycemic responses"),
    ("H23", "Clinical", "Acute and chronic interventions yield different endpoint profiles"),
    ("H24", "Clinical", "Compound-specific human effects show convergence across independent evidence domains"),
]

ALLOWED_VERDICTS = {
    "SUPPORTED",
    "SUPPORTED_WITH_CONSTRAINTS",
    "REFUTED",
    "EQUIVALENCE_SUPPORTED",
    "INCONCLUSIVE",
    "UNDERPOWERED",
    "NOT_IDENTIFIABLE",
    "NO_PUBLIC_DATA",
    "FAILED_QC",
}


def sanitize_rfc8259(obj: Any) -> Any:
    """Recursively replace NaN/Inf with None so JSON strictly conforms to RFC 8259."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_rfc8259(v) for v in obj]
    return obj


def write_strict_json(path: Path, data: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_rfc8259(data)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def http_get_json(url: str, timeout: int = 20, retries: int = 3) -> Any:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            last_err = e
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"GET JSON failed for {url}: {last_err}")


def http_post_json(url: str, payload: dict, timeout: int = 25, retries: int = 3) -> Any:
    last_err = None
    body = json.dumps(payload).encode("utf-8")
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                data=body,
                headers={"User-Agent": UA, "Content-Type": "application/json", "Accept": "application/json"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            last_err = e
            time.sleep(0.5 * (attempt + 1))
    raise RuntimeError(f"POST JSON failed for {url}: {last_err}")


def download_file_curl(url: str, dest: Path, timeout: int = 120) -> Path:
    """Download file safely via curl -4 with resume and User-Agent (no piped gzip)."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-fSL", "-C", "-", "--retry", "4", "--retry-all-errors",
        "--max-time", str(timeout), "-A", UA, "-o", str(tmp), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"curl failed ({res.returncode}) for {url}: {res.stderr[:300]}")
    tmp.replace(dest)
    return dest


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
