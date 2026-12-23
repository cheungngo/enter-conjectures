"""Shared governance, enter-genomics loader, 11-compound & 24-module/120-anchor backbone for Programme 112C-R1."""
from __future__ import annotations

import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

REPO_ROOT = Path(os.environ.get("EC2026_REPO_ROOT", str(Path(__file__).resolve().parents[3])))
BASE_DIR = REPO_ROOT
EG_DIR = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(Path(tempfile.gettempdir()) / "enter-genomics")))
SUITE_112B_DIR = REPO_ROOT / "results" / "112B"
SUITE_112C_DIR = REPO_ROOT
RESULTS_DIR = REPO_ROOT / "results" / "112C"
CONFIG_DIR = REPO_ROOT / "configs" / "112C"
CACHE_DIR = Path(os.environ.get("EC2026_112C_CACHE_DIR", str(Path(tempfile.gettempdir()) / "ec2026_112c_cache")))
CACHE_112B = Path(os.environ.get("EC2026_112B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "ec2026_112b_cache")))
OUTPUT_DIR = Path(os.environ.get("EC2026_112C_OUTPUT_DIR", str(Path(tempfile.gettempdir()) / "ec2026_112c_output")))


def ensure_dirs() -> None:
    """Create working directories on demand rather than at module import time."""
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    CONFIG_DIR.mkdir(parents=True, exist_ok=True)

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
HEADERS = {"User-Agent": USER_AGENT}

for _sub in [
    "packages/enter-core/src",
    "packages/enter-coloc/src",
    "packages/enter-twas",
    "packages/enter-mr/src",
    "packages/enter-fmap/src",
    "packages/enter-ldsc",
    "packages/enter-magma/src",
    "packages/enter-cell/src",
    "packages/cgr-enter",
]:
    _p = str(EG_DIR / _sub)
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)

CONTRACT = {
    "PROGRAMME_ID": "112C-R1",
    "schema": "ENTER-112C/3.0",
    "governance": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "REGISTRATION_REQUIRED_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "STRICT_RFC8259_JSON": True,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "TECHNICAL_REPLICATES_AS_INDEPENDENT": False,
    "CROSS_SPECIES_CAUSAL_TRANSFER": False,
    "UNMEASURED_AS_REFUTED": False,
}

# 11-compound panel (112C-R1 Section 13)
COMPOUNDS_11 = [
    {"compound": "Aspartame", "pubchem_cid": 134601, "role": "Primary_NNS"},
    {"compound": "Acesulfame potassium", "pubchem_cid": 11074431, "role": "Primary_NNS"},
    {"compound": "Sucralose", "pubchem_cid": 71485, "role": "Primary_NNS"},
    {"compound": "Saccharin", "pubchem_cid": 5143, "role": "Comparative_NNS"},
    {"compound": "Rebaudioside A", "pubchem_cid": 6918840, "role": "Steviol_Glycoside"},
    {"compound": "Stevioside", "pubchem_cid": 442089, "role": "Steviol_Glycoside"},
    {"compound": "Sodium cyclamate", "pubchem_cid": 23665706, "role": "Comparative_NNS"},
    {"compound": "Sucralose-6-acetate", "pubchem_cid": 10094747, "role": "Impurity_Metabolite"},
    {"compound": "D-Glucose", "pubchem_cid": 5793, "role": "Nutritive_Sugar"},
    {"compound": "Sucrose", "pubchem_cid": 5988, "role": "Nutritive_Sugar"},
    {"compound": "Maltodextrin", "pubchem_cid": 62698, "role": "Caloric_Carbohydrate"},
]

# 24 frozen modules x 5 anchors = 120 anchors (112C-R1 Section 14)
MODULES_24 = {
    "C01_SweetTasteRec": ["TAS1R1", "TAS1R2", "TAS1R3", "TAS2R38", "TAS2R14"],
    "C02_TasteTransduct": ["GNAT3", "PLCB2", "TRPM5", "ITPR3", "CALHM1"],
    "C03_GutGlucoseTrans": ["SLC5A1", "SLC2A2", "SLC2A5", "SLC2A1", "SI"],
    "C04_RenalGlucoseTrans": ["SLC5A2", "PDZK1IP1", "SLC2A9", "HNF1A", "HNF4A"],
    "C05_RenalOrganicTrans": ["SLC22A6", "SLC22A8", "SLC22A11", "PDZK1", "ABCG2"],
    "C06_IncretinSecretion": ["GCG", "GIP", "PYY", "CCK", "CHGA"],
    "C07_IncretinReceptors": ["GLP1R", "GIPR", "FFAR1", "FFAR4", "FFAR2"],
    "C08_BetaCellIdentity": ["PDX1", "MAFA", "NKX6-1", "NEUROD1", "PAX6"],
    "C09_InsulinProcessing": ["INS", "PCSK1", "PCSK2", "IAPP", "SLC30A8"],
    "C10_InsulinSignalling": ["INSR", "IRS1", "IRS2", "AKT2", "PIK3CA"],
    "C11_AMPK_mTOR": ["PRKAA1", "PRKAA2", "MTOR", "RPTOR", "TSC2"],
    "C12_OXPHOS": ["NDUFA6", "NDUFS1", "SDHA", "COX5A", "ATP5F1A"],
    "C13_MitoTranslation": ["MRPL12", "MRPS22", "TUFM", "TFAM", "POLG"],
    "C14_NADMetabolism": ["NAMPT", "NAPRT", "NMNAT1", "NMNAT3", "SIRT3"],
    "C15_RedoxAntioxidant": ["SOD2", "NNT", "GCLC", "GPX1", "PRDX3"],
    "C16_ERStress": ["XBP1", "ATF4", "HSPA5", "DDIT3", "EIF2AK3"],
    "C17_AutophagyMaint": ["ATG5", "TFEB", "SQSTM1", "BECN1", "MAP1LC3B"],
    "C18_GlutamateReg": ["GLS", "GLUL", "SLC1A2", "GRIN1", "GRIA1"],
    "C19_GABA_Chloride": ["GAD1", "GAD2", "SLC6A1", "SLC12A5", "GABRA1"],
    "C20_SynapticPlasticity": ["BDNF", "NTRK2", "CAMK2A", "SNAP25", "SYP"],
    "C21_HPA_Axis": ["NR3C1", "FKBP5", "CRH", "CRHR1", "MC4R"],
    "C22_ImmuneMetab": ["CD3D", "LAT", "NFATC1", "IFNG", "IL2RA"],
    "C23_IntestinalBarrier": ["TJP1", "OCLN", "CLDN1", "MUC2", "CDH1"],
    "C24_CircadianReg": ["CLOCK", "BMAL1", "PER2", "CRY1", "NR1D1"],
}

ANCHORS_120 = [g for gs in MODULES_24.values() for g in gs]
GENE_TO_MOD24 = {g: m for m, gs in MODULES_24.items() for g in gs}

HYPOTHESES_32 = [
    ("H41", "112CvA", "Aspartame exposure alters amygdala E/I and metabolic modules in mouse RNA-seq"),
    ("H42", "112CvB", "Developmental NMDA antagonism modifies hypothalamic aspartame transcriptomics"),
    ("H43", "112CvC", "Aspartame-associated responses diverge between central hypothalamus and peripheral adrenal"),
    ("H44", "112CvD", "Hepatic and adipose aspartame responses depend on dietary MSG/trans-fat co-exposure"),
    ("H45", "112CvE", "Sucralose and saccharin induce distinct transcriptional programs in primary T cells"),
    ("H46", "112CvF", "Sucralose neuronal profiles overlap conserved fasting/energy-sensing modules (descriptive)"),
    ("H47", "112CvG", "Sweetener CNS profiles selectively perturb CGR-inspired synaptic modules"),
    ("H48", "112CvH", "Energy-sensing pathway responses show cross-species orthology conservation"),
    ("H49", "112CvI", "Beta-cell glucose transporters exceed canonical sweet-taste receptors in 48-donor scRNA-seq"),
    ("H50", "112CvJ", "Sweet-receptor vs glucose-transporter divergence reflects paired RNA-ATAC accessibility"),
    ("H51", "112CvK", "Mitochondrial OXPHOS/translation shift replicates in independent 133-donor islet cohort"),
    ("H52", "112CvL", "Glycemic GWAS variants preferentially overlap islet-accessible glucose-sensing regions"),
    ("H53", "112CvM", "Enriched human enteroendocrine scRNA-seq revisits TAS1R2/3 detection depth vs SLC5A1"),
    ("H54", "112CvN", "Nutrient transport and sweet-receptor genes activate at distinct EEC differentiation stages"),
    ("H55", "112CvO", "Developmental gut-pancreas endocrine modules share glucose-sensing without TAS1R2/3"),
    ("H56", "112CvP", "2026 Ace-K gut simulator shows context-dependent microbial/SCFA/barrier divergence"),
    ("H57", "112CvQ", "GRCh38 coordinate harmonization recovers cross-ancestry overlap at glycemic loci"),
    ("H58", "112CvR", "sQTL/isoform layers rescue regulatory genetics for genes lacking gene-level eQTLs"),
    ("H59", "112CvS", "Shared regional LD explains overlapping signals at neighboring SLC22A6/SLC22A8 loci"),
    ("H60", "112CvT", "Glucose-transport/incretin predicted expression outperforms sweet-taste modules"),
    ("H61", "112CvU", "Glycemic dysfunction shifts selective MitoCarta 3.0 pathways rather than uniform shift"),
    ("H62", "112CvV", "NAD/redox maintenance modules covary with mitochondrial shifts across cohorts"),
    ("H63", "112CvW", "Diabetes alters islet expression dispersion independently of mean expression"),
    ("H64", "112CvX", "Cell-composition adjustment attenuates part of bulk islet mitochondrial signatures"),
    ("H65", "112CvY", "Cryo-EM structural divergence holds after forensic ligand reconstruction of 9NOW"),
    ("H66", "112CvZ", "Tox21/BioAssay activity differences persist when restricted to shared matched AIDs"),
    ("H67", "112CvAA", "Sweetness-calorie mismatch and carb co-exposure modify human sensory/behavioral responses"),
    ("H68", "112CvAB", "Sweetness-energy mismatch maps to regional reward networks (NeuroVault/OpenNeuro)"),
    ("H69", "112CvAC", "Principal modules outperform size- and expression-matched background nulls (10,000 perms)"),
    ("H70", "112CvAD", "Apparent NNS contradictions (PRX-05..PRX-16) resolve by compound/compartment/evidence class"),
    ("H71", "112CvAE", "47,520-slot NNSLedger v3.0 separates direct exposure, genetics, and permissiveness"),
    ("H72", "112CvAF", "Principal conclusions remain stable after removing indirect/shared/single-driver evidence"),
]


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, float):
        return None if (math.isnan(obj) or math.isinf(obj)) else obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if hasattr(obj, "item"):
        return sanitize_json(obj.item())
    return obj


def write_strict_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(sanitize_json(data), indent=2, allow_nan=False) + "\n", encoding="utf-8")


def http_get_json(url: str, data: Optional[bytes] = None, timeout: int = 25, retries: int = 2) -> Any:
    hdrs = dict(HEADERS)
    if data is not None:
        hdrs["Content-Type"] = "application/json"
    last_err = None
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(1.0 * (attempt + 1))
    raise last_err


def download_file(url: str, dest: Path, timeout: int = 75, force: bool = False) -> Dict[str, Any]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return {
            "url": url,
            "local_path": str(dest),
            "status": "PUBLIC_VERIFIED",
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "timestamp": utc_now(),
            "cached": True,
        }
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "-sSL", "--retry", "2", "--retry-delay", "1",
        "--max-time", str(timeout), "--compressed",
        "-A", USER_AGENT, "-w", "%{http_code}", "-o", str(tmp), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    code = int(res.stdout.strip()) if res.stdout.strip().isdigit() else 0
    if res.returncode == 0 and 200 <= code < 300 and tmp.exists() and tmp.stat().st_size > 0:
        tmp.replace(dest)
        return {
            "url": url,
            "local_path": str(dest),
            "status": "PUBLIC_VERIFIED",
            "http_code": code,
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "timestamp": utc_now(),
            "cached": False,
        }
    if tmp.exists():
        tmp.unlink()
    return {"url": url, "status": "DOWNLOAD_FAILED", "http_code": code, "error": (res.stderr or f"HTTP {code}")[:120], "timestamp": utc_now()}


def get_enter_genomics_versions() -> Dict[str, str]:
    out = {}
    for mod in ["enter_core", "enter_coloc", "enter_twas", "enter_mr", "enter_fmap",
                "enter_ldsc", "enter_magma", "enter_cell", "cgr_enter"]:
        try:
            m = __import__(mod)
            out[mod] = str(getattr(m, "__version__", "loaded"))
        except Exception as e:
            out[mod] = f"ERR({type(e).__name__})"
    return out
