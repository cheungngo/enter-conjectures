"""
Programme EC-2026 — Study Suite 104D v1.0
Shared ENTER-SIS 4.4 Governance, enter-genomics Bindings, Gene Modules & I/O Utilities.
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
import tempfile
import re
import time
import urllib.request
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

import enter_core
import enter_coloc
import enter_cell
from enter_core import (
    AdjustMethod,
    BAR_INCREMENT,
    PValue,
    PoolModel,
    TypedEffect,
    adjust_pvalues,
    leave_one_gene_out_jackknife,
    named_rng,
    pool_effects,
    relative_sign_cancellation_audit,
)

# ---------------------------------------------------------------------------
# ENTER-SIS 4.4 Governance Contract
# ---------------------------------------------------------------------------
PROGRAMME = "EC-2026"
SUITE_ID = "104D"
SUITE_VERSION = "1.0.0"
GOVERNANCE = "ENTER-SIS 4.4"
if BAR_INCREMENT != 0:
    raise RuntimeError("ENTER-SIS 4.4 requires BAR_INCREMENT == 0")

EPISTEMIC_LOCKS = {
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": int(BAR_INCREMENT),
    "DONOR_LEVEL_INFERENCE": True,
    "COMPARTMENT_QUARANTINE": True,
    "PHENOTYPE_QUARANTINE": True,
    "DIRECT_COMPOUND_QUARANTINE": True,
    "COHORT_OVERLAP_AUDIT": True,
    "NEGATIVE_CONTROL_REQUIRED": True,
    "EXTERNAL_REPLICATION_TRACKING": True,
    "STRICT_RFC8259_JSON": True,
    "DUAL_MODE_PYTEST": True,
}

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

WORK_DIR = Path(os.environ.get("SUITE_104D_WORK_DIR", str(Path(tempfile.gettempdir()) / "104d_work")))
DATA_DIR = WORK_DIR / "data"
CACHE_DIR = WORK_DIR / "cache"
RESULTS_DIR = WORK_DIR / "results"
FIGURES_DIR = WORK_DIR / "figures"
DL_TMP_DIR = Path(os.environ.get("SUITE_104D_DL_DIR", str(Path(tempfile.gettempdir()) / "104d_dl")))

def ensure_work_dirs() -> None:
    for _d in (DATA_DIR, CACHE_DIR, RESULTS_DIR, FIGURES_DIR, DL_TMP_DIR):
        _d.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Strict RFC-8259 JSON & Provenance Helpers
# ---------------------------------------------------------------------------
def sanitize_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        if math.isnan(val) or math.isinf(val):
            return None
        return val
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> str:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(text + "\n", encoding="utf-8")
    return sha256_file(path)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def make_witness(
    study_id: str,
    title: str,
    status: str,
    datasets_used: List[str],
    primary_metric: Dict[str, Any],
    bot_miss: Optional[List[str]] = None,
    notes: str = "",
) -> Dict[str, Any]:
    return {
        "schema": "ENTER-EXECUTION-WITNESS/1.0",
        "programme": PROGRAMME,
        "suite": SUITE_ID,
        "version": SUITE_VERSION,
        "governance": GOVERNANCE,
        "study_id": study_id,
        "title": title,
        "status": status,
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "enter_genomics_versions": {
            "enter_core": getattr(enter_core, "__version__", "2.1.0"),
            "enter_coloc": getattr(enter_coloc, "__version__", "3.1.0"),
            "enter_cell": getattr(enter_cell, "__version__", "0.1.0"),
        },
        "epistemic_locks": EPISTEMIC_LOCKS,
        "datasets_used": datasets_used,
        "primary_metric": sanitize_json(primary_metric),
        "bot_miss": bot_miss or [],
        "notes": notes,
    }


# ---------------------------------------------------------------------------
# enter-genomics Statistical Wrappers
# ---------------------------------------------------------------------------
def bh_fdr(pvals: Sequence[float]) -> List[float]:
    """Benjamini-Hochberg FDR via enter_core.adjust_pvalues."""
    if not pvals:
        return []
    pv_objs = []
    valid_idx = []
    for i, p in enumerate(pvals):
        if p is not None and not (isinstance(p, float) and (math.isnan(p) or math.isinf(p))):
            p_clamped = min(max(float(p), 1e-300), 1.0)
            pv_objs.append(PValue(math.log(p_clamped)))
            valid_idx.append(i)
    out = [float("nan")] * len(pvals)
    if not pv_objs:
        return out
    adj_raw = adjust_pvalues(pv_objs, method=AdjustMethod.BH)
    adj = adj_raw.value if hasattr(adj_raw, "value") else (adj_raw.adjusted if hasattr(adj_raw, "adjusted") else adj_raw)
    if hasattr(adj, "adjusted"):
        adj = adj.adjusted
    for idx, q in zip(valid_idx, adj):
        if hasattr(q, "p"):
            val = q.p
        elif hasattr(q, "logp"):
            val = math.exp(q.logp)
        else:
            val = float(q)
        out[idx] = float(min(max(val, 0.0), 1.0))
    return out


def hedges_g(x_case: np.ndarray, x_ctrl: np.ndarray) -> Tuple[float, float, float, float]:
    """Hedges' g, SE, Welch t-stat, two-sided Welch p-value."""
    a = np.asarray(x_case, dtype=float)
    b = np.asarray(x_ctrl, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return float("nan"), float("nan"), float("nan"), float("nan")
    m1, m2 = float(np.mean(a)), float(np.mean(b))
    v1, v2 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / max(n1 + n2 - 2, 1))
    if sp <= 1e-12:
        return 0.0, float("nan"), 0.0, 1.0
    d = (m1 - m2) / sp
    df = n1 + n2 - 2
    J = 1.0 - 3.0 / max(4 * df - 1, 1)
    g = J * d
    se = math.sqrt((n1 + n2) / (n1 * n2) + (g ** 2) / (2.0 * (n1 + n2)))
    t_stat, p_val = stats.ttest_ind(a, b, equal_var=False)
    return float(g), float(se), float(t_stat), float(p_val)


def re_pool_effects(effects: List[Tuple[str, float, float]]) -> Dict[str, Any]:
    """Random-effects Paule-Mandel + HKSJ pooling via enter_core.pool_effects."""
    valid = [(lbl, float(es), float(se)) for lbl, es, se in effects if np.isfinite(es) and np.isfinite(se) and se > 0]
    if len(valid) < 2:
        if len(valid) == 1:
            lbl, es, se = valid[0]
            z = es / se
            p = float(2.0 * stats.norm.sf(abs(z)))
            return {"k": 1, "pooled": es, "se": se, "ci_lo": es - 1.96 * se, "ci_hi": es + 1.96 * se, "p": p, "I2": 0.0, "tau2": 0.0}
        return {"k": 0, "pooled": None, "se": None, "ci_lo": None, "ci_hi": None, "p": None, "I2": None, "tau2": None}
    from enter_core.meta.harmonise import Compartment, DomainCone, MolecularLayer, Polarity, Stage
    cone = DomainCone(
        compartment=list(Compartment)[0],
        stage=list(Stage)[0],
        polarity=Polarity.DISEASE_LIABILITY,
        layer=MolecularLayer.EQTL,
    )
    typed = [
        TypedEffect(
            variant_id=f"cohort_{i}",
            gene="MODULE",
            trait=lbl,
            ancestry="EUR",
            genome_build="GRCh38",
            effect_scale="hedges_g",
            effect_allele="A",
            other_allele="G",
            beta=es,
            se=se,
            cone=cone,
        )
        for i, (lbl, es, se) in enumerate(valid)
    ]
    res_raw = pool_effects(typed, model=PoolModel.RE_PM_HKSJ)
    res = res_raw.value if hasattr(res_raw, "value") else res_raw
    pv = getattr(res, "pvalue", getattr(res, "p_value", None))
    if pv is None:
        z_v = float(getattr(res, 'pooled_beta', getattr(res, 'estimate', getattr(res, 'beta', 0.0)))) / max(float(getattr(res, 'pooled_se', getattr(res, 'se', 1.0))), 1e-12)
        p_val = float(2.0 * stats.norm.sf(abs(z_v)))
    elif hasattr(pv, "p"):
        p_val = float(pv.p)
    elif hasattr(pv, "logp"):
        p_val = float(math.exp(pv.logp))
    else:
        p_val = float(pv)
    ci_lo = float(getattr(res, "ci_low", getattr(res, "ci_lower", float(getattr(res, 'pooled_beta', getattr(res, 'estimate', getattr(res, 'beta', 0.0)))) - 1.96 * float(getattr(res, 'pooled_se', getattr(res, 'se', 1.0))))))
    ci_hi = float(getattr(res, "ci_high", getattr(res, "ci_upper", float(getattr(res, 'pooled_beta', getattr(res, 'estimate', getattr(res, 'beta', 0.0)))) + 1.96 * float(getattr(res, 'pooled_se', getattr(res, 'se', 1.0))))))
    return {
        "k": len(valid),
        "pooled": float(getattr(res, 'pooled_beta', getattr(res, 'estimate', getattr(res, 'beta', 0.0)))),
        "se": float(getattr(res, 'pooled_se', getattr(res, 'se', 1.0))),
        "ci_lo": ci_lo,
        "ci_hi": ci_hi,
        "p": p_val,
        "I2": float(getattr(res, "i2", getattr(res, "I2", 0.0))),
        "tau2": float(getattr(res, "tau2", 0.0)),
    }


def score_module(expr_df: pd.DataFrame, genes: Sequence[str], min_genes: int = 2) -> Tuple[pd.Series, int]:
    """Z-score each gene across samples, then average present genes. Never imputes missing as zero."""
    present = [g for g in genes if g in expr_df.index]
    if len(present) < min_genes:
        return pd.Series(np.nan, index=expr_df.columns), len(present)
    sub = expr_df.loc[present].astype(float)
    mu = sub.mean(axis=1)
    sd = sub.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0, skipna=True), len(present)


# ---------------------------------------------------------------------------
# Curated Gene Modules (104D Tracks I–VII)
# ---------------------------------------------------------------------------
GENE_MODULES: Dict[str, List[str]] = {
    "Core4_MitoTransl": ["MRPL34", "MRPS27", "MRPL15", "LARS2"],
    "CytosolicRibosome": [
        "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL7A", "RPL8", "RPL9", "RPL10", "RPL11",
        "RPL12", "RPL13", "RPL13A", "RPL14", "RPL15", "RPL17", "RPL18", "RPL18A", "RPL19", "RPL21",
        "RPL23", "RPL23A", "RPL24", "RPL26", "RPL27", "RPL27A", "RPL30", "RPL31", "RPL32", "RPL35A",
        "RPS2", "RPS3", "RPS3A", "RPS4X", "RPS5", "RPS6", "RPS7", "RPS8", "RPS9", "RPS10",
        "RPS11", "RPS12", "RPS13", "RPS14", "RPS15", "RPS15A", "RPS16", "RPS17", "RPS18", "RPS19",
        "RPS20", "RPS23", "RPS24", "RPS25", "RPS27A", "RPS28", "RPS29",
    ],
    "OXPHOS": [
        "NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFA6", "NDUFA9", "NDUFB3", "NDUFB5", "NDUFB8", "NDUFS1",
        "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2", "SDHA", "SDHB", "SDHC", "SDHD", "UQCRB", "UQCRC1",
        "UQCRC2", "UQCRFS1", "UQCRQ", "COX4I1", "COX5A", "COX5B", "COX6A1", "COX6B1", "COX6C", "COX7A2",
        "COX7C", "COX8A", "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5MC1", "ATP5MC3", "ATP5PB", "ATP5PO",
        "ATP5A1", "ATP5B", "ATP5C1", "ATP5O",
    ],
    "Inflammatory": [
        "TNF", "IL1B", "IL6", "IL1R1", "IL1RN", "TLR2", "TLR4", "NFKB1", "RELA", "STAT3",
        "S100A8", "S100A9", "S100A12", "MMP9", "PTGS2", "CXCL8", "CCL2", "CD14", "FCGR3A", "NLRP3",
        "OSM", "SOCS3", "NAMPT", "CEBPB",
    ],
    "GlucocorticoidStress": [
        "FKBP5", "TSC22D3", "DUSP1", "ZBTB16", "PER1", "SGK1", "KLF9", "ERRFI1", "NFKBIA", "NR3C1",
        "DDIT4", "IRS2", "CEBPD", "BCL2L1", "GLUL",
    ],
    "ISR": ["ATF4", "DDIT3", "ASNS", "TRIB3", "PPP1R15A", "GADD45A", "CHAC1", "SESN2"],
    "ER_Stress": ["HSPA5", "XBP1", "ATF6", "ERN1", "DNAJB9", "HYOU1", "PDIA4", "CALR"],
    "Mito_Stress": ["ATF5", "HSPD1", "HSPE1", "CLPP", "LONP1", "HSPA9", "DNAJA3", "YME1L1"],
    "Transl_Regulation": ["EIF2S1", "EIF2AK3", "EIF2AK4", "EIF4EBP1", "RPTOR", "MTOR", "RPS6KB1", "EIF2B1"],
    "Autophagy": ["BECN1", "SQSTM1", "MAP1LC3B", "ATG5", "ATG7", "ULK1", "GABARAPL1", "LAMP2"],
    "NAD_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3"],
    "NR_Utilization": ["NMRK1", "NMRK2", "NT5E"],
    "NAD_Consumption": ["CD38", "PARP1", "PARP2", "BST1", "SARM1"],
    "Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    "Redox_Maintenance": ["NFE2L2", "GCLC", "GCLM", "GSR", "SOD2", "TXNRD2", "PRDX3", "GPX4", "NQO1", "HMOX1"],
    "Calcium_Handling": ["SRL", "RYR1", "ATP2A1", "ATP2A2", "CASQ1", "CASQ2", "CACNA1S", "TRDN", "ASPH"],
    "Mito_Biogenesis": ["PPARGC1A", "PPARGC1B", "TFAM", "NRF1", "NFE2L2", "ESRRA", "TFB2M"],
    "Mito_Dynamics": ["OPA1", "MFN1", "MFN2", "DNM1L", "FIS1", "MFF"],
    "Proteostasis_Chaperonin": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "HSP70_90": ["HSPA1A", "HSPA1B", "HSPA8", "HSP90AA1", "HSP90AB1", "HSP90B1", "DNAJB1"],
    "Proteasome": [
        "PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7",
        "PSMB1", "PSMB2", "PSMB3", "PSMB4", "PSMB5", "PSMB6", "PSMB7",
        "PSMC1", "PSMC2", "PSMC3", "PSMC4", "PSMD1", "PSMD2", "PSMD4",
    ],
    "Muscle_Maintenance": ["FOXO3", "FBXO32", "TRIM63", "MSTN", "MYOD1", "MYOG", "PAX7"],
    "Fiber_Type1_Slow": ["MYH7", "TNNI1", "TNNT1", "MYL2", "MYL3", "ATP2A2"],
    "Fiber_Type2_Fast": ["MYH1", "MYH2", "TNNI2", "TNNT3", "ACTN3", "ATP2A1"],
    "General_Transcription": ["POLR2A", "POLR2B", "POLR2C", "POLR2D", "POLR2E", "POLR2F", "POLR2G", "POLR2H", "GTF2B", "TBP"],
    "Cell_Proliferation": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "PCNA", "MCM2", "MCM6", "BIRC5", "TYMS"],
    "Astrocyte_Glutamate": ["SLC1A2", "SLC1A3", "GLUL", "SLC38A3", "SLC38A5", "GLUD1", "GOT1", "GOT2", "ATP1A2", "ATP1B2", "SLC16A1", "SLC16A3", "LDHA"],
    "Synaptic_Plasticity": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "CAMK2A", "CREB1", "MAPK3", "BDNF", "NTRK2", "SYN1", "SYN2", "SYP", "DLG4", "SHANK3", "HOMER1"],
    "OPC_Oligo_Myelin": ["PDGFRA", "CSPG4", "OLIG1", "OLIG2", "SOX10", "MYRF", "GPR17", "MBP", "MOG", "PLP1", "MAG", "SLC16A1", "LDHB", "SLC2A1"],
    "Ion_Homeostasis": ["SLC12A5", "SLC12A2", "SCN8A", "SCN2A", "CACNA1G", "CACNA1C", "CACNA1A", "ATP2B1", "ATP2B2", "SLC8A1", "ATP1A1", "ATP1A3", "GAD1", "GAD2", "GABRA1"],
    "DNA_BER": ["OGG1", "APEX1", "XRCC1", "POLB", "PARP1", "LIG3"],
    "DNA_HR": ["BRCA1", "BARD1", "RAD51", "PALB2", "BRCA2", "RAD50"],
    "DNA_Damage_Sig": ["ATM", "ATR", "CHEK1", "CHEK2", "TP53", "H2AX", "MDC1"],
    "Polyamine": ["ODC1", "SRM", "SAT1", "SMOX", "SMS", "AMD1", "EIF5A"],
    "Senescence": ["CDKN1A", "CDKN2A", "GDF15", "GLB1", "SERPINE1", "IGFBP7", "IL6"],
    "Telomere": ["TERF1", "TERF2", "POT1", "TINF2", "ACD", "TERT"],
    "Immune_Checkpoint": ["PDCD1", "CTLA4", "TIGIT", "LAG3", "HAVCR2", "CD274"],
    "Neutrophil_Markers": ["CSF3R", "FCGR3B", "CXCR2", "CEACAM8", "ELANE", "S100A8", "S100A9", "MPO"],
    "Lymphocyte_Markers": ["CD3D", "CD3E", "CD4", "CD8A", "CD79A", "MS4A1", "NKG7", "GNLY"],
    "Monocyte_Markers": ["CD14", "LYZ", "VCAN", "FCGR3A", "CSF1R", "CD68", "MS4A7"],
    "Platelet_Markers": ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1", "TREML1"],
    "Maca_Candidate_Targets": ["EPHX2", "FAAH", "MGLL", "PPARA", "CNR1", "CNR2", "ACHE", "BCHE"],
}

PANEL_24_EQTL = [
    "EPHX2", "FAAH", "MGLL", "PPARA",
    "ACHE", "BCHE", "SYN1", "SYN2",
    "BDNF", "NTRK2", "SLC1A2", "SLC38A3",
    "GLUL", "SLC12A5", "SCN8A", "CACNA1G",
    "NAMPT", "SIRT3", "PPARGC1A", "TFAM",
    "MRPL34", "MRPS27", "MRPL15", "LARS2",
]

# ---------------------------------------------------------------------------
# HTTP Download & GEO Series Matrix Parsing
# ---------------------------------------------------------------------------
def download_file(url: str, dest: Path, timeout: int = 120) -> Dict[str, Any]:
    """Download URL with curl + Google-Agent UA (with retries), verify non-HTML, return SHA-256 and bytes."""
    import subprocess
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "curl", "-fsSL", "--retry", "4", "--retry-delay", "2",
        "--max-time", str(timeout), "-A", UA, "-o", str(dest), url,
    ]
    subprocess.run(cmd, check=True)
    status = 200
    n_bytes = dest.stat().st_size
    with open(dest, "rb") as f:
        first_chunk = f.read(512)
    h = hashlib.sha256()
    with open(dest, "rb") as f:
        for chunk in iter(lambda: f.read(131072), b""):
            h.update(chunk)
    is_html = False
    low = first_chunk.lstrip().lower()
    if low.startswith(b"<!doctype html") or low.startswith(b"<html"):
        is_html = True
    return {
        "url": url,
        "status": int(status),
        "bytes": int(n_bytes),
        "sha256": h.hexdigest(),
        "is_html": is_html,
    }


def fetch_json_api(url: str, timeout: int = 30) -> Any:
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        raw = resp.read()
    return json.loads(raw.decode("utf-8")), sha256_bytes(raw), len(raw)


def parse_geo_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, str]]:
    """
    Parse a GEO series_matrix.txt.gz into:
      - expr_df: DataFrame indexed by ID_REF, columns = GSM IDs
      - meta_df: DataFrame indexed by GSM IDs with title, source, characteristics
      - series_info: dict with platform_id, title, etc.
    """
    sample_ids: List[str] = []
    meta_rows: Dict[str, List[str]] = {}
    series_info: Dict[str, str] = {}
    table_lines: List[str] = []
    in_table = False

    opener = gzip.open if str(gz_path).endswith(".gz") else open
    with opener(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            s = line.rstrip("\r\n")
            if s.startswith("!Series_platform_id"):
                series_info["platform_id"] = s.split("\t")[1].strip('"')
            elif s.startswith("!Series_title"):
                series_info["series_title"] = s.split("\t")[1].strip('"')
            elif s.startswith("!Sample_geo_accession"):
                sample_ids = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_title"):
                meta_rows["title"] = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_source_name_ch1"):
                meta_rows["source_name"] = [x.strip('"') for x in s.split("\t")[1:]]
            elif s.startswith("!Sample_characteristics_ch1"):
                vals = [x.strip('"') for x in s.split("\t")[1:]]
                idx = sum(1 for k in meta_rows if k.startswith("char_"))
                meta_rows[f"char_{idx}"] = vals
            elif s.startswith("!Sample_description"):
                vals = [x.strip('"') for x in s.split("\t")[1:]]
                idx = sum(1 for k in meta_rows if k.startswith("desc_"))
                meta_rows[f"desc_{idx}"] = vals
            elif s == "!series_matrix_table_begin":
                in_table = True
            elif s == "!series_matrix_table_end":
                in_table = False
            elif in_table:
                table_lines.append(s)

    meta_df = pd.DataFrame(index=sample_ids)
    for k, vals in meta_rows.items():
        if len(vals) == len(sample_ids):
            meta_df[k] = vals
    # Parse key: value pairs from char_* columns into structured columns
    for col in [c for c in meta_df.columns if c.startswith("char_")]:
        # detect dominant key
        keys = []
        for v in meta_df[col].dropna():
            if ":" in str(v):
                keys.append(str(v).split(":", 1)[0].strip().lower().replace(" ", "_"))
        if keys:
            dom = max(set(keys), key=keys.count)
            clean_col = dom if dom not in meta_df.columns else f"{dom}_{col}"
            meta_df[clean_col] = [
                str(v).split(":", 1)[1].strip() if ":" in str(v) else str(v)
                for v in meta_df[col]
            ]

    if len(table_lines) > 1:
        expr_df = pd.read_csv(io.StringIO("\n".join(table_lines)), sep="\t", index_col=0, low_memory=False)
        expr_df.index = expr_df.index.astype(str).str.strip('"')
        expr_df.columns = [str(c).strip('"') for c in expr_df.columns]
    else:
        expr_df = pd.DataFrame(index=[], columns=sample_ids)

    return expr_df, meta_df, series_info


def fetch_gpl_mapping(gpl_id: str) -> Dict[str, str]:
    """Download lightweight GPL annotation table and return probe_id -> HGNC gene symbol dict."""
    cache_file = CACHE_DIR / f"{gpl_id}_probe2sym.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))

    # Try GEO annot file first (compact, clean)
    gpl_num = gpl_id.replace("GPL", "")
    prefix = f"GPL{gpl_num[:-3]}nnn" if len(gpl_num) > 3 else "GPLnnn"
    annot_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/annot/{gpl_id}.annot.gz"
    soft_url = f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{prefix}/{gpl_id}/soft/{gpl_id}_family.soft.gz"

    mapping: Dict[str, str] = {}
    tmp_f = DL_TMP_DIR / f"{gpl_id}_annot.gz"
    try:
        download_file(annot_url, tmp_f, timeout=60)
        with gzip.open(tmp_f, "rt", encoding="utf-8", errors="ignore") as f:
            header = None
            sym_idx = None
            for line in f:
                if line.startswith("#") or line.startswith("^") or line.startswith("!"):
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if header is None:
                    header = parts
                    for i, h in enumerate(header):
                        if h.lower() in ("gene symbol", "symbol", "gene_symbol", "ilmn_gene"):
                            sym_idx = i
                            break
                    continue
                if sym_idx is not None and len(parts) > sym_idx:
                    pid = parts[0].strip()
                    sym = parts[sym_idx].strip().split("///")[0].strip().split(" ")[0].strip()
                    if sym and sym not in ("---", "NA", "nan"):
                        mapping[pid] = sym.upper()
    except Exception:
        # Fallback to GEO query API (acc.cgi?acc=GPL...&targ=self&form=text&view=data)
        try:
            url_q = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl_id}&targ=self&form=text&view=data"
            download_file(url_q, tmp_f, timeout=90)
            with open(tmp_f, "rt", encoding="utf-8", errors="ignore") as f:
                in_tbl = False
                header = None
                sym_idx = None
                assign_idx = None
                for line in f:
                    s = line.rstrip("\r\n")
                    if s == "!platform_table_begin":
                        in_tbl = True
                        continue
                    if s == "!platform_table_end":
                        break
                    if not in_tbl:
                        continue
                    parts = s.split("\t")
                    if header is None:
                        header = parts
                        for i, h in enumerate(header):
                            hl = h.lower()
                            if hl in ("symbol", "gene symbol", "gene_symbol", "ilmn_gene", "genesymbol", "hgnc_symbol", "orf"):
                                sym_idx = i
                                break
                            if "gene_assignment" in hl or "mrna_assignment" in hl:
                                assign_idx = i
                        continue
                    pid = parts[0].strip()
                    sym = ""
                    if sym_idx is not None and len(parts) > sym_idx:
                        sym = parts[sym_idx].strip().split("///")[0].strip().split(";")[0].strip()
                    elif assign_idx is not None and len(parts) > assign_idx:
                        segs = parts[assign_idx].split("//")
                        if len(segs) >= 2:
                            sym = segs[1].strip()
                    if sym and sym not in ("---", "NA", "nan", ""):
                        mapping[pid] = sym.upper()
        except Exception:
            pass
    finally:
        if tmp_f.exists():
            tmp_f.unlink()

    if mapping:
        cache_file.write_text(json.dumps(mapping, allow_nan=False), encoding="utf-8")
    return mapping


def collapse_probes_to_genes(expr_df: pd.DataFrame, probe2sym: Dict[str, str], log2_auto: bool = True) -> pd.DataFrame:
    """Map probe IDs to uppercase gene symbols, take highest-mean probe per gene, auto-log2 if linear scale."""
    if expr_df.empty:
        return expr_df
    df = expr_df.apply(pd.to_numeric, errors="coerce")
    if probe2sym:
        syms = df.index.map(lambda x: probe2sym.get(str(x), ""))
    else:
        syms = df.index.astype(str).str.upper()
    mask = syms != ""
    df = df.loc[mask].copy()
    df["__sym__"] = syms[mask]
    df["__mean__"] = df.drop(columns=["__sym__"]).mean(axis=1)
    df = df.sort_values("__mean__", ascending=False).drop_duplicates("__sym__", keep="first")
    df = df.set_index("__sym__").drop(columns=["__mean__"])
    # Auto log2 if max > 50 and min >= 0
    if log2_auto:
        vmax = float(np.nanpercentile(df.values, 99)) if df.size > 0 else 0.0
        vmin = float(np.nanpercentile(df.values, 1)) if df.size > 0 else 0.0
        if vmax > 50.0 and vmin >= -1.0:
            df = np.log2(df.clip(lower=0.0) + 1.0)
    return df
