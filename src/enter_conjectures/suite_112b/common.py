"""Programme 112B-R3 — Shared Governance, Portable Paths, enter-genomics & CGR-v2 Backbone."""
from __future__ import annotations

import hashlib
import json
import math
import os
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

# 100% portable repo-root resolution (zero hardcoded container paths)
REPO_ROOT = Path(os.environ.get("EC2026_112B_REPO_ROOT", Path(__file__).resolve().parents[3]))
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_112b"
CONFIG_DIR = REPO_ROOT / "configs" / "112B"
RESULTS_DIR = REPO_ROOT / "results" / "112B"
DOCS_DIR = REPO_ROOT / "docs"
CACHE_DIR = Path(
    os.environ.get("EC2026_112B_CACHE_DIR", str(Path(tempfile.gettempdir()) / "ec2026_112b_r3_cache"))
)

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)
HEADERS = {"User-Agent": USER_AGENT}

CONTRACT: Dict[str, Any] = {
    "programme": "112B-R3",
    "schema": "ENTER-112B/3.0",
    "governance": "ENTER-SIS-4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "APPLICATION_REQUIRED_DATA": False,
    "PRIVATE_COHORT_DATA": False,
    "PAID_DATASETS": False,
    "REQUEST_FROM_AUTHORS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "FABRICATED_SAMPLE_METADATA": False,
    "SIMULATED_PATIENTS": False,
    "MISSING_AS_ZERO": False,
    "PROXY_AS_DIRECT_EVIDENCE": False,
    "STRICT_RFC8259_JSON": True,
    "BAR_INCREMENT": 0,
}

# 7 primary compounds (112B-R3)
COMPOUNDS_7: List[Dict[str, Any]] = [
    {"compound": "Aspartame", "pubchem_cid": 134601, "chembl_id": "CHEMBL171679", "role": "Primary NNS", "cgr_role": "Initiator_LumenOnly", "pk_reach": "HYDROLYZED_IN_GUT"},
    {"compound": "Acesulfame potassium", "pubchem_cid": 11074431, "chembl_id": "CHEMBL1351474", "role": "Primary NNS", "cgr_role": "Initiator_SystemicRenal", "pk_reach": "ABSORBED_RENALLY_CLEARED"},
    {"compound": "Sucralose", "pubchem_cid": 71485, "chembl_id": "CHEMBL3185084", "role": "Primary NNS", "cgr_role": "Initiator_LumenRetained", "pk_reach": "PREDOMINANTLY_LUMEN_RETAINED"},
    {"compound": "Saccharin", "pubchem_cid": 5143, "chembl_id": "CHEMBL310671", "role": "Comparative NNS", "cgr_role": "Initiator_SystemicRenal", "pk_reach": "ABSORBED_RENALLY_CLEARED"},
    {"compound": "Rebaudioside A", "pubchem_cid": 6918840, "chembl_id": "CHEMBL430341", "role": "Steviol-glycoside comparator", "cgr_role": "Initiator_ColonicMetabolized", "pk_reach": "COLONIC_STEVIOL_HYDROLYSIS"},
    {"compound": "Sodium cyclamate", "pubchem_cid": 23665706, "chembl_id": "CHEMBL1200997", "role": "Comparative NNS", "cgr_role": "Initiator_PartialMicrobial", "pk_reach": "RENAL_AND_MICROBIAL_CYCLOHEXYLAMINE"},
    {"compound": "Sucralose-6-acetate", "pubchem_cid": 10094747, "chembl_id": None, "role": "Related impurity/metabolite candidate", "cgr_role": "Uncharacterized_HazardCandidate", "pk_reach": "COVERAGE_GAP"},
]

# 60-gene anchor panel across 10 frozen modules (112B-R3)
ANCHOR_MODULES: Dict[str, List[str]] = {
    "M01_SweetTaste": ["TAS1R1", "TAS1R2", "TAS1R3", "GNAT3", "TRPM5", "PLCB2"],
    "M02_GlucoseTransport": ["SLC5A1", "SLC5A2", "SLC2A1", "SLC2A2", "SLC2A4", "PDZK1IP1"],
    "M03_RenalOrganicIon": ["SLC22A6", "SLC22A8", "SLC22A11", "PDZK1", "ABCC2", "ABCG2"],
    "M04_Enteroendocrine": ["GCG", "GIP", "PYY", "FFAR1", "FFAR4", "PCSK1"],
    "M05_IncretinPancreas": ["GLP1R", "GIPR", "INS", "IAPP", "KCNJ11", "ABCC8"],
    "M06_HypothalamicSatiety": ["MC4R", "NPY", "AGRP", "POMC", "LEPR", "CARTPT"],
    "M07_HepaticXenobiotic": ["PAH", "TAT", "HPD", "ADH1B", "ALDH2", "MTHFD1"],
    "M08_MitoBioenergetics": ["SIRT3", "PPARGC1A", "TFAM", "NDUFS1", "CPT1A", "ATP5F1A"],
    "M09_StressCarcinogenesis": ["AHR", "CYP1A1", "TP53", "NFE2L2", "KEAP1", "CDKN1A"],
    "M10_CardioRenalHomeo": ["ACE2", "REN", "AGT", "NOS3", "NPPA", "UMOD"],
}

# CGR-v2.grok.me inspired module role & firewall taxonomy
CGR_V2_MODULE_ROLES: Dict[str, Dict[str, str]] = {
    "M01_SweetTaste": {"cgr_role": "Initiator", "axis": "Chemosensory_GPCR", "firewall": "Polarity_Firewall"},
    "M02_GlucoseTransport": {"cgr_role": "Structural", "axis": "Transmembrane_Transport", "firewall": "Pocket_Divergence_Firewall"},
    "M03_RenalOrganicIon": {"cgr_role": "Permissive", "axis": "Renal_Clearance", "firewall": "Genetic_vs_Transport_Firewall"},
    "M04_Enteroendocrine": {"cgr_role": "Amplifier", "axis": "Gut_Incretin_Signaling", "firewall": "Permissiveness_vs_Secretion_Firewall"},
    "M05_IncretinPancreas": {"cgr_role": "Amplifier", "axis": "Islet_Insulin_Axis", "firewall": "PK_Reach_Firewall"},
    "M06_HypothalamicSatiety": {"cgr_role": "Amplifier", "axis": "Gut_Brain_Reward", "firewall": "Carb_Context_Firewall"},
    "M07_HepaticXenobiotic": {"cgr_role": "Permissive", "axis": "Hepatic_Catabolism", "firewall": "Exposure_Identifiability_Firewall"},
    "M08_MitoBioenergetics": {"cgr_role": "Structural", "axis": "OXPHOS_Bioenergetics", "firewall": "Driver_Removal_Firewall"},
    "M09_StressCarcinogenesis": {"cgr_role": "Permissive", "axis": "Toxicology_Stress", "firewall": "Coverage_Gap_Firewall"},
    "M10_CardioRenalHomeo": {"cgr_role": "Structural", "axis": "CardioRenal_Homeostasis", "firewall": "Tissue_Covariance_Firewall"},
}

ANCHORS_60: List[str] = [g for mod in ANCHOR_MODULES.values() for g in mod]
GENE_TO_MODULE: Dict[str, str] = {g: mod for mod, genes in ANCHOR_MODULES.items() for g in genes}

HYPOTHESES_16 = [
    ("H25", "112BvA", "Glucose-transporter loci exhibit stronger glycemic molecular convergence than taste-receptor loci"),
    ("H26", "112BvB", "Renal-transporter loci show kidney-trait specificity"),
    ("H27", "112BvC", "Selected taste-receptor variants exhibit lipid pleiotropy"),
    ("H28", "112BvD", "Metabolic transport pathways outperform matched genomic backgrounds"),
    ("H29", "112BvE", "Renal transporters are preferentially detected in proximal tubules"),
    ("H30", "112BvF", "SLC5A1 has broader enteroendocrine detection than the sweet-receptor heterodimer"),
    ("H31", "112BvG", "Sweetness-calorie relationships are not adequately explained by caloric load alone"),
    ("H32", "112BvG", "Carbohydrate context modifies measurable sucralose-associated responses"),
    ("H33", "112BvH", "Sex modifies selected metabolic-expression associations"),
    ("H34", "112BvI", "Experimentally observed sweet-receptor pockets differ from SGLT inhibitor-binding environments"),
    ("H35", "112BvJ", "Sweet-receptor evolutionary loss is less constrained than renal glucose-transporter loss"),
    ("H36", "112BvK", "Common taste variants differ in clinical interpretation from pathogenic renal glucosuria variants"),
    ("H37", "112BvL", "Toxicological activity and assay coverage differ materially among compounds"),
    ("H38", "112BvM", "Selected hepatic metabolic pathways are altered in HCC beyond generic liver differentiation effects"),
    ("H39", "112BvN", "Explicit sweetener co-reporting is sufficient for reproducible drug-sweetener signal estimation"),
    ("H40", "112BvO", "Molecular conclusions remain stable after excluding indirect, low-coverage and single-driver evidence"),
]


def ensure_dirs() -> None:
    """Lazily create required directories (never executed at module import time)."""
    for d in [CACHE_DIR, RESULTS_DIR, CONFIG_DIR, DOCS_DIR]:
        d.mkdir(parents=True, exist_ok=True)


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sanitize_json(obj: Any) -> Any:
    """Enforce strict RFC 8259 JSON (no NaN, Infinity, -Infinity)."""
    if isinstance(obj, float):
        if math.isnan(obj) or math.isinf(obj):
            return None
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if hasattr(obj, "item"):
        return sanitize_json(obj.item())
    return obj


def write_strict_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cleaned = sanitize_json(data)
    text = json.dumps(cleaned, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")


def bh_adjust_enter_core(pvalues: List[float]) -> List[float]:
    """Use enter_core.adjust_pvalues (BH) with safe fallback."""
    if not pvalues:
        return []
    try:
        import enter_core
        p_clean = [min(1.0, max(1e-300, float(p))) for p in pvalues]
        res = enter_core.adjust_pvalues(p_clean, method=enter_core.AdjustMethod.BH)
        out = res.value if hasattr(res, "value") else res
        if hasattr(out, "adjusted_pvalues"):
            return [float(x) for x in out.adjusted_pvalues]
        if hasattr(out, "qvalues"):
            return [float(x) for x in out.qvalues]
    except Exception:
        pass
    import numpy as np
    arr = np.asarray(pvalues, dtype=float)
    order = np.argsort(arr)
    q = np.empty(len(arr), dtype=float)
    prev = 1.0
    for r_rev, idx in enumerate(order[::-1]):
        rank = len(arr) - r_rev
        val = min(prev, arr[idx] * len(arr) / rank)
        q[idx] = val
        prev = val
    return [float(x) for x in q]


def http_get_json(url: str, data: Optional[bytes] = None, timeout: int = 25, retries: int = 3) -> Any:
    hdrs = dict(HEADERS)
    if data is not None:
        hdrs["Content-Type"] = "application/json"
    last_err: Optional[Exception] = None
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, data=data, headers=hdrs)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", errors="replace"))
        except Exception as e:
            last_err = e
            if attempt < retries:
                time.sleep(1.0 * (attempt + 1))
    if last_err is not None:
        raise last_err
    raise RuntimeError(f"Failed to fetch {url}")


def download_file(url: str, dest: Path, timeout: int = 90, force: bool = False) -> Dict[str, Any]:
    import subprocess
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0 and not force:
        return {
            "url": url,
            "local_name": dest.name,
            "status": "PUBLIC_VERIFIED",
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "timestamp": utc_now(),
            "cached": True,
        }
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-sSL", "--retry", "3", "--retry-delay", "1",
        "--max-time", str(timeout), "--compressed",
        "-A", USER_AGENT, "-w", "%{http_code}", "-o", str(tmp), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    code = int(res.stdout.strip()) if res.stdout.strip().isdigit() else 0
    if res.returncode == 0 and 200 <= code < 300 and tmp.exists() and tmp.stat().st_size > 0:
        tmp.replace(dest)
        return {
            "url": url,
            "local_name": dest.name,
            "status": "PUBLIC_VERIFIED",
            "http_code": code,
            "bytes": dest.stat().st_size,
            "sha256": sha256_file(dest),
            "timestamp": utc_now(),
            "cached": False,
        }
    if tmp.exists():
        tmp.unlink()
    return {
        "url": url,
        "local_name": dest.name,
        "status": "DOWNLOAD_FAILED",
        "http_code": code,
        "error": (res.stderr or f"HTTP {code}")[:120],
        "timestamp": utc_now(),
    }


def get_enter_genomics_versions() -> Dict[str, str]:
    versions: Dict[str, str] = {}
    for mod in [
        "enter_genomics", "enter_core", "enter_coloc", "enter_twas", "enter_mr",
        "enter_fmap", "enter_ldsc", "enter_magma", "enter_cell", "enter_spatial",
        "enter_validate", "enter_conjectures_grader",
    ]:
        try:
            m = __import__(mod)
            versions[mod] = str(getattr(m, "__version__", "loaded"))
        except Exception as e:
            versions[mod] = f"UNAVAILABLE ({type(e).__name__})"
    return versions
