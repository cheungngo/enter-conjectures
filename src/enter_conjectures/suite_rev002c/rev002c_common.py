#!/usr/bin/env python3
"""
rev002c_common.py — Shared Governance, 5-Panel Gene Architecture, ENTER-Genomics
Integration, Strict RFC-8259 JSON, Typed Missingness, & SHA-256 Provenance
for Programme REV002C (REV002C-R1).
"""
import os
import tempfile
import sys
import json
import math
import gzip
import time
import hashlib
import subprocess
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import pandas as pd

# Configurable relative paths via environment variables (no hard-coded portability traps)
WORK_ROOT = Path(os.environ.get(
    "REV002C_WORK_ROOT",
    os.path.join(tempfile.gettempdir(), "REV002C")
))
DATA_ROOT = Path(os.environ.get("REV002C_DATA_ROOT", os.path.join(tempfile.gettempdir(), "REV002C_data")))
REV002B_RESULTS = Path(os.environ.get(
    "REV002B_RESULTS_ROOT",
    os.path.join(tempfile.gettempdir(), "REV002B", "results")
))
REV002B_DATA = Path(os.environ.get("REV002B_DATA_ROOT", os.path.join(tempfile.gettempdir(), "REV002B_data")))
ENTER_REPO = Path(os.environ.get(
    "ENTER_GENOMICS_REPO",
    os.environ.get("EC2026_ENTER_GENOMICS_DIR", os.path.join(tempfile.gettempdir(), "enter-genomics"))
))

RESULTS_DIR = WORK_ROOT / "results"
FIGURES_DIR = WORK_ROOT / "figures"
KNOWLEDGE_DIR = WORK_ROOT / "knowledge"
SCRIPTS_DIR = WORK_ROOT / "scripts"
TESTS_DIR = WORK_ROOT / "tests"

for _d in (RESULTS_DIR, FIGURES_DIR, KNOWLEDGE_DIR, SCRIPTS_DIR, TESTS_DIR, DATA_ROOT):
    _d.mkdir(parents=True, exist_ok=True)

# Add all 11 cheungngo/enter-genomics package src directories to sys.path
if (ENTER_REPO / "packages").exists():
    for _pkg in sorted((ENTER_REPO / "packages").iterdir()):
        _src = _pkg / "src"
        if _src.exists() and str(_src) not in sys.path:
            sys.path.insert(0, str(_src))

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
RANDOM_SEED = 20261224
PINNED_ENTER_COMMIT = "2363c2a8c805a7e60c4ef86a29c6fa6fd503c8c0"

GOVERNANCE_CONTRACT = {
    "programme": "REV002C",
    "revision": "REV002C-R1",
    "governance_standards": ["ENTER-SIS 4.4", "ENTER-KIS 1.1"],
    "PUBLIC_DATA_ONLY": True,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "STRICT_RFC8259_JSON": True,
    "ALLOW_NAN": False,
    "HARD_CODED_EMPIRICAL_RESULTS": False,
    "HARD_CODED_SCIENTIFIC_VERDICTS": False,
    "ALLOW_AUTOMATIC_CAUSAL_EDGES": False,
    "ALLOW_AUTOMATIC_CONTRADICTION_RESOLUTION": False,
    "random_seed": RANDOM_SEED,
    "pinned_enter_genomics_commit": PINNED_ENTER_COMMIT,
}

# ============================================================================
# 5-PANEL EXPANDED GENE ARCHITECTURE (Panels A-E, Section 8 of REV002C-R1)
# ============================================================================
PANEL_A_PREDECESSOR = {
    "HIMS_Cytokine": ["IL6", "IL6R", "IL6ST", "TNF", "TNFRSF1A", "IL1B", "IL1R1", "CRP", "NFKB1", "RELA", "STAT3", "CCL2", "CXCL8", "PTGS2", "SOCS3", "NLRP3"],
    "Appetite_Metabolic": ["LEP", "LEPR", "GHRL", "NPY", "AGRP", "POMC", "MC4R", "ADIPOQ", "ADIPOR1", "ADIPOR2", "FTO", "PPARG", "SREBF1", "UCP2"],
    "Insulin_Glycemic": ["INS", "INSR", "IRS1", "IRS2", "PIK3CA", "AKT1", "AKT2", "SLC2A4", "SLC2A1", "GSK3B", "FOXO1", "GCK", "HK1", "PRKAA1", "PRKAA2"],
    "Activity_LTP": ["BDNF", "ARC", "FOS", "EGR1", "NPAS4", "CAMK2A", "CAMK2B", "CREB1", "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "HOMER1"],
    "TrkB_mTOR": ["NTRK2", "MTOR", "RPTOR", "RICTOR", "RPS6KB1", "EIF4EBP1", "EIF4E", "EEF2", "TSC1", "TSC2", "RHEB", "ULK1"],
    "Adhesion_PSD": ["DLG4", "SHANK1", "SHANK2", "SHANK3", "NLGN1", "NRXN1", "SYP", "SYN1", "SNAP25", "STX1A", "SYT1", "NCAM1"],
    "Astrocytic_Glu_Redox": ["SLC1A2", "SLC1A3", "GLUL", "GLS", "SLC38A3", "GCLC", "GCLM", "GSS", "NFE2L2", "KEAP1", "NQO1", "SOD2", "PRDX3", "TXN2", "GPX1", "GPX4"],
    "NAD_SARM1": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SARM1", "PARP1", "CD38", "SIRT1", "SIRT3", "SIRT5", "NAPRT", "NNMT"],
    "Study082A_Anchors": ["LIMD1", "LARS2", "SLC25A12", "SLC25A3", "MRPS27", "MRPL12", "NDUFS1", "NDUFA9", "COX4I1", "ATP5F1A", "ATP5F1B", "SDHA", "UQCRC2"],
    "MitoCarta_OXPHOS_Core": ["NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "CYC1", "COX4I1", "COX5A", "COX6C", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO", "CS", "IDH2", "OGDH"],
}

PANEL_B_CGR_INSPIRED = {
    "CGR_Synaptic_Plasticity": ["BDNF", "NTRK2", "ARC", "CAMK2A", "HOMER1", "SYNGAP1", "MEF2C", "NR4A1"],
    "CGR_Glutamatergic": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRM1", "GRM5", "SLC17A7"],
    "CGR_Synaptic_Translation": ["MTOR", "RPTOR", "EEF2", "EIF4EBP1", "RPS6KB1", "EIF4G1", "EIF2S1", "CPEB1"],
    "CGR_MAPK_Regulation": ["MAPK3", "MAPK1", "DUSP6", "DUSP1", "RAF1", "MAP2K1", "MAP2K2", "ELK1"],
    "CGR_ER_Calcium": ["ATP2A2", "ORAI1", "STIM1", "RYR2", "ITPR1", "CALR", "CANX", "CACNA1C"],
    "CGR_Kennedy_Phospholipid": ["CHKA", "CHKB", "PCYT1A", "PCYT1B", "CEPT1", "CHPT1", "ETNK1", "PCYT2"],
    "CGR_OPC_Maturation": ["PDGFRA", "CSPG4", "OLIG1", "OLIG2", "SOX10", "NKX2-2", "GPR17", "VCAN"],
    "CGR_Myelin_Integrity": ["MBP", "PLP1", "MAG", "MOG", "MOBP", "CNP", "CLDN11", "ERMN"],
    "CGR_Circadian_Metabolism": ["RORB", "CLOCK", "ARNTL", "PER1", "PER2", "CRY1", "CRY2", "NR1D1"],
    "CGR_Neurovascular_Unit": ["CLDN5", "PECAM1", "VWF", "PDGFRB", "CD40", "ICAM1", "VCAM1", "FLT1"],
    "CGR_Purine_Signaling": ["ENTPD1", "NT5E", "ADORA1", "ADORA2A", "P2RX7", "P2RY12", "ADK", "HPRT1"],
}

PANEL_C_ENTER_CONNECTIONS = {
    "EC_NAD_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NMRK1"],
    "EC_Mito_Regulation": ["SIRT3", "SIRT5", "NDUFS1", "PPARGC1A", "TFAM", "POLRMT"],
    "EC_Axonal_Maintenance": ["STMN2", "SARM1", "NEFL", "NEFM", "NEFH", "NMNAT2", "MAPT"],
    "EC_Mito_Translation": ["LARS2", "MRPS27", "MRPL12", "MRPS12", "MRPL11", "VARS2", "MARS2", "TUFM", "GFM1", "TFAM", "POLRMT"],
    "EC_Calcium_Energy": ["ATP2A2", "ORAI1", "CCDC71L", "STIM1", "SRL", "CACNA1C", "NDUFS1", "NAMPT"],
    "EC_Polyamine_Metabolism": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "OAZ1"],
    "EC_Translation_Hypusine": ["EIF5A", "EIF5A2", "DOHH", "DHPS", "EEF2", "EIF4E"],
    "EC_Nuclear_Architecture": ["LMNA", "LMNB1", "LMNB2", "NUP93", "NUP153", "EMD", "SUN1"],
    "EC_ER_Quality_Control": ["FOXRED2", "TXNDC16", "HSPA5", "XBP1", "ERN1", "ATF6", "DDIT3", "HSP90B1"],
}

# Astrocytic 6-submodule decomposition (Study REV002CvP)
ASTRO_SUBMODULES = {
    "Astro_Glutamate_Uptake": ["SLC1A2", "SLC1A3"],
    "Astro_Glu_Gln_Cycling": ["GLUL", "GLS", "SLC38A3"],
    "Astro_Glutathione_Synth": ["GCLC", "GCLM", "GSS"],
    "Astro_Antioxidant_Reg": ["NFE2L2", "KEAP1", "NQO1"],
    "Astro_Mito_Antioxidant": ["SOD2", "PRDX3", "TXN2"],
    "Astro_Identity_Control": ["GFAP", "AQP4", "ALDH1L1"],
    "Astro_Reactive_Markers": ["LCN2", "SERPINA3", "OSMR", "VIM", "CD44", "C3"],
}

# Mitochondrial 8-process firewall (Study REV002CvV)
MITO_FIREWALL_SUBMODULES = {
    "Mito_OXPHOS_I_V": ["NDUFS1", "NDUFS2", "NDUFA9", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B"],
    "Mito_Ribosome": ["MRPS27", "MRPL12", "MRPS12", "MRPL11", "MRPS18B", "MRPL23", "MRPL4", "MRPS7"],
    "Mito_aaRS": ["LARS2", "VARS2", "MARS2", "AARS2", "DARS2", "EARS2", "RARS2", "YARS2"],
    "Mito_RNA_Processing": ["POLRMT", "TFAM", "TFB2M", "PNPT1", "SUPV3L1", "ELAC2", "TRMT10C"],
    "Mito_Protein_Import": ["TOMM20", "TOMM40", "TIMM23", "TIMM44", "HSPA9", "PAM16"],
    "Mito_Dynamics": ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "MFF"],
    "Mito_FAO": ["CPT1A", "CPT2", "ACADM", "ACADL", "HADHA", "HADHB", "ETFA"],
    "Mito_Quality_Control": ["PINK1", "PRKN", "LONP1", "CLPP", "HSPD1", "HSPE1", "YME1L1"],
}

PANEL_E_CONTROLS = {
    "Housekeeping": ["ACTB", "GAPDH", "B2M", "HPRT1", "TBP", "PPIA", "YWHAZ", "UBC", "RPLP0", "EEF1A1"],
    "Cytosolic_Ribosome": ["RPS3", "RPS6", "RPS18", "RPL3", "RPL4", "RPL7", "RPL13A", "RPL19", "RPL27", "RPL32"],
    "Cell_Identity": ["RBFOX3", "SLC17A7", "GAD1", "GFAP", "AQP4", "ALDH1L1", "MBP", "PDGFRA", "CSF1R", "CLDN5"],
}

ALL_PANELS = {
    "Panel_A_Predecessor": PANEL_A_PREDECESSOR,
    "Panel_B_CGR_Inspired": PANEL_B_CGR_INSPIRED,
    "Panel_C_ENTER_Connections": PANEL_C_ENTER_CONNECTIONS,
    "Panel_E_Controls": PANEL_E_CONTROLS,
}

def get_all_locked_genes():
    genes = set()
    for p in ALL_PANELS.values():
        for gl in p.values():
            genes.update(gl)
    for gl in ASTRO_SUBMODULES.values():
        genes.update(gl)
    for gl in MITO_FIREWALL_SUBMODULES.values():
        genes.update(gl)
    # Add 3p21.31 + negative/positive comparators
    genes.update(["LIMD1", "LARS2", "SACM1L", "SLC6A20", "FYCO1", "CXCR6", "XCR1", "CCR9", "LZTFL1",
                  "SLC25A12", "LEPR", "IRS1", "IL6ST", "MRPS27", "SLC25A3", "MAPK3", "RORB", "GLP1R"])
    return sorted(genes)


# ============================================================================
# STRICT RFC-8259 JSON & SHA-256 HELPERS
# ============================================================================
def sanitize_json(obj):
    """Recursively convert numpy/pandas types and NaN/Inf to RFC-8259 compliant JSON."""
    if obj is None:
        return None
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, (str,)):
        return obj
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    if isinstance(obj, pd.Series):
        return sanitize_json(obj.to_dict())
    if isinstance(obj, pd.DataFrame):
        return sanitize_json(obj.to_dict(orient="records"))
    return str(obj)


def write_json(path: Path, data: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(data)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(clean, f, indent=2, allow_nan=False)
    return path


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ============================================================================
# TYPED MISSINGNESS & DYNAMIC VERDICT EVALUATOR
# ============================================================================
VALID_MISSING_CODES = {
    "PUBLIC_FILE_UNAVAILABLE", "PUBLIC_FILE_MOVED", "PUBLIC_API_DEPRECATED",
    "AUTHENTICATION_REQUIRED", "CONTROLLED_ACCESS_EXCLUDED", "NOT_ASSAYED_IN_CYCLE",
    "VARIABLE_IN_DIFFERENT_FILE", "ASSAY_INCOMPATIBLE", "GENOME_BUILD_UNRESOLVED",
    "ALLELE_ALIGNMENT_FAILED", "LD_REFERENCE_UNAVAILABLE", "WEAK_INSTRUMENT",
    "CONDITIONAL_F_INADEQUATE", "DONOR_ID_UNAVAILABLE", "DONOR_OVERLAP_UNRESOLVED",
    "CELL_ANNOTATION_UNVERIFIED", "SPATIAL_COORDINATES_UNAVAILABLE",
    "INSUFFICIENT_GENE_COVERAGE", "INSUFFICIENT_DONORS",
    "INSUFFICIENT_STATISTICAL_POWER", "OUTCOME_NOT_EQUIVALENT", "ENDPOINT_NOT_MEASURED",
}

def log_missing_evidence(study_id: str, item: str, code: str, detail: str, url: str = None):
    if code not in VALID_MISSING_CODES:
        code = "PUBLIC_FILE_UNAVAILABLE"
    entry = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "study_id": study_id,
        "item": item,
        "code": code,
        "detail": detail,
        "url": url,
    }
    ledger_path = RESULTS_DIR / "REV002C_missing_evidence_ledger.jsonl"
    with open(ledger_path, "a", encoding="utf-8") as f:
        f.write(json.dumps(sanitize_json(entry), allow_nan=False) + "\n")
    return entry


def evaluate_directional_verdict(
    effect: float,
    p_value: float,
    expected_sign: int,
    n_eff: int = None,
    min_n_for_support: int = 20,
    alpha: float = 0.05,
    is_replication: bool = False,
) -> str:
    """
    Data-driven verdict evaluator respecting preregistered direction & statistical power.
    expected_sign: +1 (positive), -1 (negative), 0 (two-sided non-directional)
    Never returns FALSIFIED/NOT_SUPPORTED when underpowered (returns INCONCLUSIVE).
    """
    if effect is None or p_value is None or math.isnan(effect) or math.isnan(p_value):
        return "NOT_TESTABLE"
    underpowered = (n_eff is not None and n_eff < min_n_for_support)
    if p_value < alpha:
        if expected_sign == 0:
            return "REPLICATED" if is_replication else "SUPPORTED"
        actual_sign = 1 if effect > 0 else (-1 if effect < 0 else 0)
        if actual_sign == expected_sign:
            return "REPLICATED" if is_replication else "SUPPORTED"
        else:
            return "CONTRADICTED"
    else:
        if underpowered:
            return "INCONCLUSIVE"
        return "NOT_SUPPORTED"


# ============================================================================
# RESILIENT DOWNLOADER & INPUT PROVENANCE
# ============================================================================
def download_file(url: str, dest: Path, timeout: int = 120, min_bytes: int = 100) -> dict:
    """Download public file via curl -4 with Google-Agent UA and log SHA-256."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return {
            "ok": True, "cached": True, "url": url, "path": str(dest),
            "bytes": dest.stat().st_size, "sha256": sha256_file(dest),
        }
    cmd = [
        "curl", "-4", "-sSL", "--fail", "--retry", "2", "--retry-delay", "2",
        "--max-time", str(timeout),
        "-A", USER_AGENT,
        "-o", str(dest),
        url,
    ]
    try:
        res = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout + 15)
        if res.returncode == 0 and dest.exists() and dest.stat().st_size >= min_bytes:
            info = {
                "ok": True, "cached": False, "url": url, "path": str(dest),
                "bytes": dest.stat().st_size, "sha256": sha256_file(dest),
            }
            prov_path = RESULTS_DIR / "REV002C_input_provenance.jsonl"
            with open(prov_path, "a", encoding="utf-8") as f:
                f.write(json.dumps({
                    "timestamp_utc": datetime.now(timezone.utc).isoformat(),
                    "filename": dest.name, "url": url,
                    "bytes": info["bytes"], "sha256": info["sha256"],
                }) + "\n")
            return info
        else:
            if dest.exists():
                dest.unlink(missing_ok=True)
            return {"ok": False, "url": url, "error": res.stderr.strip()[:300]}
    except Exception as e:
        if dest.exists():
            dest.unlink(missing_ok=True)
        return {"ok": False, "url": url, "error": str(e)[:300]}


def parse_geo_series_matrix(gz_path: Path):
    """Parse GEO series_matrix.txt.gz into (pheno_df, expr_df, platform_id)."""
    meta_rows = {}
    platform_id = None
    table_lines = []
    in_table = False
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!Series_platform_id"):
                parts = line.split("\t")
                if len(parts) > 1:
                    platform_id = parts[1].strip('"')
            elif line.startswith("!Sample_"):
                parts = [p.strip('"') for p in line.split("\t")]
                key = parts[0]
                vals = parts[1:]
                if key in meta_rows:
                    idx = 1
                    while f"{key}_{idx}" in meta_rows:
                        idx += 1
                    meta_rows[f"{key}_{idx}"] = vals
                else:
                    meta_rows[key] = vals
            elif line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                in_table = False
                break
            elif in_table:
                table_lines.append(line)

    pheno_df = pd.DataFrame(meta_rows)
    if "!Sample_geo_accession" in pheno_df.columns:
        pheno_df.index = pheno_df["!Sample_geo_accession"]

    if not table_lines:
        return pheno_df, pd.DataFrame(), platform_id

    from io import StringIO
    expr_df = pd.read_csv(StringIO("\n".join(table_lines)), sep="\t", index_col=0, low_memory=False)
    expr_df.columns = [str(c).strip('"') for c in expr_df.columns]
    expr_df.index = [str(i).strip('"') for i in expr_df.index]
    expr_df = expr_df.apply(pd.to_numeric, errors="coerce")
    return pheno_df, expr_df, platform_id


def fetch_gpl_probe_to_symbol(platform_id: str, cache_dir: Path = None) -> dict:
    """Fetch GEO GPL annotation table and map probe ID -> HGNC symbol."""
    if not platform_id:
        return {}
    cache_dir = cache_dir or (DATA_ROOT / "gpl")
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_json = cache_dir / f"{platform_id}_probe2sym.json"
    if cache_json.exists():
        with open(cache_json) as f:
            cached = json.load(f)
        if len(cached) > 500:
            return cached

    # Download GPL annot.gz first, then lightweight acc.cgi platform-only SOFT table (never multi-GB family.soft.gz!)
    prefix = platform_id[:-3] + "nnn" if len(platform_id) > 3 else "GPLnnn"
    urls = [
        f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{platform_id}/annot/{platform_id}.annot.gz",
        f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={platform_id}&targ=self&form=text&view=data",
    ]
    probe2sym = {}
    for url in urls:
        is_gz = url.endswith(".gz")
        dest = cache_dir / (f"{platform_id}.annot.gz" if is_gz else f"{platform_id}_table.soft")
        dl = download_file(url, dest, timeout=180, min_bytes=500)
        if not dl["ok"]:
            continue
        opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", errors="replace")) if is_gz else (lambda p: open(p, "rt", encoding="utf-8", errors="replace"))
        with opener(dest) as f:
            header = None
            id_col = None
            sym_col = None
            in_tbl = False
            for line in f:
                if line.startswith("!platform_table_begin"):
                    in_tbl = True
                    continue
                if line.startswith("!platform_table_end"):
                    break
                if url.endswith(".annot.gz"):
                    if line.startswith("^") or line.startswith("!") or line.startswith("#"):
                        continue
                    in_tbl = True
                if not in_tbl:
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if header is None:
                    header = [h.strip() for h in parts]
                    for i, h in enumerate(header):
                        hl = h.lower()
                        if hl in ("id", "id_ref"):
                            id_col = i
                        if sym_col is None and (
                            hl in ("gene symbol", "symbol", "gene_symbol", "ilmn_gene", "hgnc_symbol", "gene_assignment")
                            or "symbol" in hl
                        ):
                            sym_col = i
                    if id_col is None:
                        id_col = 0
                    continue
                if sym_col is not None and len(parts) > max(id_col, sym_col):
                    pid = parts[id_col].strip()
                    raw = parts[sym_col].strip()
                    if not raw or raw in ("---", "NA", "nan"):
                        continue
                    if "//" in raw:
                        toks = [t.strip() for t in raw.split("//")]
                        sym = toks[1] if len(toks) > 1 and toks[1] != "---" else toks[0]
                    elif "///" in raw:
                        sym = raw.split("///")[0].strip()
                    else:
                        sym = raw.split()[0].strip()
                    if sym and sym != "---":
                        probe2sym[pid] = sym
        dest.unlink(missing_ok=True)
        if len(probe2sym) > 500:
            break

    if len(probe2sym) > 500:
        with open(cache_json, "w") as f:
            json.dump(probe2sym, f)
    return probe2sym


def collapse_probes_to_genes(expr_df: pd.DataFrame, probe2sym: dict) -> pd.DataFrame:
    """Collapse probe-level expression to gene-level by highest mean expression probe."""
    if expr_df.empty or not probe2sym:
        return pd.DataFrame()
    mapped = expr_df.index.map(lambda p: probe2sym.get(str(p), None))
    keep = mapped.notna()
    sub = expr_df.loc[keep].copy()
    sub["_gene"] = mapped[keep]
    sub["_mean"] = sub.drop(columns=["_gene"]).mean(axis=1)
    sub = sub.sort_values("_mean", ascending=False).drop_duplicates("_gene")
    gene_df = sub.set_index("_gene").drop(columns=["_mean"])
    # Log2 transform if raw scale
    vals = gene_df.values
    finite = vals[np.isfinite(vals)]
    if len(finite) > 0 and np.nanpercentile(finite, 99) > 50:
        gene_df = np.log2(np.clip(gene_df, 0, None) + 1.0)
    return gene_df


def score_modules(gene_df: pd.DataFrame, module_dict: dict, min_genes: int = 2) -> pd.DataFrame:
    """Compute standardized z-score module scores (samples x modules)."""
    # gene_df: genes x samples
    z_df = gene_df.sub(gene_df.mean(axis=1), axis=0).div(gene_df.std(axis=1).replace(0, np.nan), axis=0)
    scores = {}
    for mname, glist in module_dict.items():
        present = [g for g in glist if g in z_df.index]
        if len(present) >= min_genes:
            s = z_df.loc[present].mean(axis=0)
            sd = s.std()
            scores[mname] = (s - s.mean()) / sd if sd and sd > 0 else s
    return pd.DataFrame(scores, index=gene_df.columns)


def bh_fdr(pvals):
    """Benjamini-Hochberg FDR adjustment preserving NaNs."""
    arr = np.asarray([np.nan if p is None else float(p) for p in pvals], dtype=float)
    out = np.full_like(arr, np.nan)
    valid = np.where(np.isfinite(arr))[0]
    m = len(valid)
    if m == 0:
        return out.tolist()
    pv = arr[valid]
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * m / (np.arange(1, m + 1))
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out[valid[order]] = q
    return [None if np.isnan(x) else float(x) for x in out]
