"""
Programme REV002B (REV002B-R1) — Shared Governance, Provenance & Utilities
Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
"""
import os, sys, glob, json, math, time, hashlib, subprocess, warnings
from pathlib import Path
from datetime import datetime, timezone
import numpy as np

# Wire cheungngo/enter-genomics packages
import tempfile
ROOT = Path(os.environ.get("EC2026_REV002B_ROOT", str(Path(tempfile.gettempdir()) / "REV002B")))
REPO_ROOT = Path(os.environ.get("EC2026_ENTER_GENOMICS_DIR", str(Path(tempfile.gettempdir()) / "enter-genomics")))
DATA_DIR = Path(os.environ.get("EC2026_REV002B_DATA_DIR", str(Path(tempfile.gettempdir()) / "REV002B_data")))
RESULTS_DIR = ROOT / "results"
FIGURES_DIR = ROOT / "figures"
SCRIPTS_DIR = ROOT / "scripts"
TESTS_DIR = ROOT / "tests"
OUTPUT_DIR = Path(os.environ.get("EC2026_REV002B_OUTPUT_DIR", str(ROOT / "output")))

for d in (DATA_DIR, RESULTS_DIR, FIGURES_DIR, SCRIPTS_DIR, TESTS_DIR, OUTPUT_DIR):
    d.mkdir(parents=True, exist_ok=True)

for p in sorted(glob.glob(str(REPO_ROOT / "packages" / "*" / "src"))):
    if p not in sys.path:
        sys.path.insert(0, p)

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

GOVERNANCE = {
    "programme": "REV002B",
    "revision": "REV002B-R1",
    "source_programme": "REV002A-R1",
    "source_manuscript": "JPSYCHIATRRES-D-26-04027",
    "ENTER_SIS": "4.4",
    "ENTER_KIS": "1.1",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "STRICT_RFC8259_JSON": True,
    "ALLOW_NAN": False,
    "MANIFEST_SCHEMA": "ENTER-SHA256-MANIFEST/2.0",
    "ENTER_GENOMICS_COMMIT": "2363c2a8c805a7e60c4ef86a29c6fa6fd503c8c0",
}

def sanitize_json(obj):
    """Strict RFC-8259 sanitizer: bool checked before int; NaN/Inf -> None."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    if isinstance(obj, Path):
        return str(obj)
    return obj

def save_json(path: Path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(data)
    txt = json.dumps(clean, indent=2, allow_nan=False)
    path.write_text(txt, encoding="utf-8")
    return path

def load_json(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download_file(url: str, dest: Path, timeout: int = 90, min_bytes: int = 100) -> dict:
    """Download via curl -4 with required User-Agent; returns provenance dict."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return {"url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": sha256_file(dest), "cached": True, "ok": True}
    cmd = [
        "curl", "-4", "-fsSL", "--retry", "3", "--retry-delay", "2",
        "--max-time", str(timeout), "-A", USER_AGENT, "-o", str(dest), url
    ]
    t0 = time.time()
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode == 0 and dest.exists() and dest.stat().st_size >= min_bytes:
        return {"url": url, "path": str(dest), "bytes": dest.stat().st_size, "sha256": sha256_file(dest), "cached": False, "ok": True, "sec": round(time.time() - t0, 2)}
    if dest.exists() and dest.stat().st_size < min_bytes:
        dest.unlink(missing_ok=True)
    return {"url": url, "path": str(dest), "ok": False, "error": (r.stderr or f"rc={r.returncode}")[:240]}

def fetch_json_url(url: str, timeout: int = 45, method: str = "GET", payload: dict = None) -> dict:
    cmd = ["curl", "-4", "-fsSL", "--retry", "2", "--max-time", str(timeout), "-A", USER_AGENT]
    if method == "POST":
        cmd += ["-X", "POST", "-H", "Content-Type: application/json", "-H", "Accept: application/json", "-d", json.dumps(payload or {})]
    else:
        cmd += ["-H", "Accept: application/json"]
    cmd.append(url)
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        return {"_ok": False, "_error": (r.stderr or f"rc={r.returncode}")[:240]}
    try:
        return {"_ok": True, "data": json.loads(r.stdout)}
    except Exception as e:
        return {"_ok": False, "_error": str(e)[:240]}

def log_bot_miss(study: str, item: str, code: str, detail: str):
    ledger_path = RESULTS_DIR / "REV002B_bot_miss_ledger.json"
    ledger = load_json(ledger_path) if ledger_path.exists() else []
    entry = {
        "study": study,
        "item": item,
        "code": code,
        "detail": detail,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    }
    # deduplicate by (study, item, code)
    ledger = [e for e in ledger if not (e["study"] == study and e["item"] == item and e["code"] == code)]
    ledger.append(entry)
    save_json(ledger_path, ledger)
    return entry

def make_study_result(
    study: str,
    title: str,
    track: str,
    execution_grade: str,
    scientific_verdict: str,
    primary_hypothesis: str,
    metrics: dict,
    bot_miss: list = None,
    datasets_used: list = None,
    enter_packages_used: list = None,
    notes: str = "",
) -> dict:
    res = {
        "study": study,
        "title": title,
        "track": track,
        "execution_grade": execution_grade,
        "scientific_verdict": scientific_verdict,
        "status": "COMPLETED",
        "primary_hypothesis": primary_hypothesis,
        "metrics": metrics,
        "bot_miss": bot_miss or [],
        "datasets_used": datasets_used or [],
        "enter_packages_used": enter_packages_used or [],
        "notes": notes,
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
    }
    save_json(RESULTS_DIR / f"{study}_summary.json", res)
    return res

def bh_fdr(pvals):
    """Benjamini-Hochberg FDR adjustment preserving NaN/None."""
    arr = np.array([np.nan if (p is None or (isinstance(p, float) and math.isnan(p))) else float(p) for p in pvals], dtype=float)
    out = np.full_like(arr, np.nan)
    valid = np.where(~np.isnan(arr))[0]
    m = len(valid)
    if m == 0:
        return [None for _ in pvals]
    order = valid[np.argsort(arr[valid])]
    ranked = arr[order]
    adj = np.empty(m, dtype=float)
    prev = 1.0
    for i in range(m - 1, -1, -1):
        val = min(prev, ranked[i] * m / (i + 1))
        adj[i] = val
        prev = val
    out[order] = np.clip(adj, 0.0, 1.0)
    return [None if math.isnan(x) else float(x) for x in out]

# Panel A (Original REV002A 96-gene backbone) + Panel B (Expanded REV002B hypothesis-generating backbone)
PANEL_A_MODULES = {
    "HIMS_Cytokines_Receptors": ["CRP", "IL6", "IL6R", "IL6ST", "TNF", "TNFRSF1A", "TNFRSF1B", "IL1B", "IL1RN", "CCL2", "CXCL8", "NFKB1"],
    "HIMS_Appetite_Metabolic": ["LEP", "LEPR", "GHRL", "GHSR", "MC4R", "POMC", "AGRP", "NPY", "ADIPOQ", "ADIPOR1", "ADIPOR2", "FTO"],
    "HIMS_Insulin_Glycemic": ["INS", "INSR", "IRS1", "IRS2", "AKT2", "SLC2A4", "PPARG", "PPARGC1A", "PIK3CA", "FOXO1", "GCK", "IGF1R"],
    "CGRv2_01_Activity_LTP": ["BDNF", "NTRK2", "ARC", "FOS", "EGR1", "NPAS4", "CAMK2A", "GRIN2A", "GRIN2B", "GRIA1"],
    "CGRv2_02_TrkB_mTOR": ["MTOR", "RPTOR", "RICTOR", "RPS6KB1", "EIF4EBP1", "EEF2", "EEF2K", "TSC1", "TSC2", "AKT1"],
    "CGRv2_04_Adhesion_PSD": ["DLG4", "SHANK3", "HOMER1", "NRXN1", "NLGN1", "SYNGAP1", "GRIN1", "SHANK2", "DLGAP1", "CASK"],
    "CGRv2_06_Astro_Glu_Redox": ["GLUL", "SLC1A2", "SLC1A3", "AQP4", "GFAP", "ALDH1L1", "NFE2L2", "GCLC", "GCLM", "SOD2"],
    "CONN01_NAD_SARM1": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SARM1", "SIRT1", "SIRT3", "PARP1", "CD38", "NNMT"],
    "Study082A_MDD_Symptom_Anchors": ["LIMD1", "LARS2", "MRPS27", "SLC25A12", "DRD2", "SORCS3", "NEGR1", "VRK2"],
}

PANEL_B_MODULES = {
    "CONN02_Incretin_Calcium": ["GLP1R", "GIPR", "DPP4", "ORAI1", "STIM1", "ATP2A2", "RYR2", "CACNA1C"],
    "CGRv2_Oligo_Myelin": ["MBP", "PLP1", "MAG", "MOG", "MOBP", "OLIG1", "OLIG2", "SOX10", "PDGFRA", "CSPG4"],
    "CGRv2_Kennedy_Phospholipid": ["CHKA", "CHKB", "PCYT1A", "PCYT1B", "CEPT1", "CHPT1", "ETNK1", "PCYT2", "PEMT"],
    "Circadian_Metabolism": ["RORB", "ARNTL", "CLOCK", "PER1", "PER2", "CRY1", "CRY2", "NR1D1", "DBP"],
    "Neurovascular_BBB": ["CLDN5", "PECAM1", "VWF", "PDGFRB", "OCLN", "TJP1", "FLT1", "KDR"],
    "Control_Cytosolic_Ribosome": ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPS3", "RPS6", "RPS8", "RPS18", "RPLP0"],
    "Control_Housekeeping": ["ACTB", "GAPDH", "B2M", "HPRT1", "TBP", "PPIA", "YWHAZ", "UBC", "PGK1", "HMBS"],
}
