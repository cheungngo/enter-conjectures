#!/usr/bin/env python3
"""
Core I/O, 11-Package cheungngo/enter-genomics Wiring, Strict RFC-8259 Serialization,
Frozen ENTER-ONC-RES 20-Module Ontology, and IPv4 Public Data Fetchers for Suite rOnc_R1 (rOnc000-rOnc020).
Zero hardcoded container paths and zero bare assert statements.
"""
from __future__ import annotations

import dataclasses
import enum
import gzip
import hashlib
import io
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy import stats

SUITE_ID = "rOnc"
SUITE_REVISION = "rOnc_R1"
PROGRAMME_VERSION = "1.0.0"
GOVERNANCE_SPEC = "ENTER-SIS 4.4 + ENTER-KIS 2.0"

PUBLIC_DATA_ONLY = True
CONTROLLED_ACCESS_DATA = False
SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
BAR_INCREMENT = 0

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

# ---------------------------------------------------------------------------
# Frozen 20-Module Oncology Resilience & Confounder Ontology (ENTER-ONC-RES v1.0)
# ---------------------------------------------------------------------------
ENTER_ONC_MODULES: Dict[str, List[str]] = {
    "ONC_M01_IL7R_STEMNESS": ["IL7R", "TCF7", "LEF1", "CCR7", "SELL", "BCL2", "SLAMF6", "CXCR5"],
    "ONC_M02_PDCD1_EXHAUSTION": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "CTLA4", "ENTPD1", "CD38"],
    "ONC_M03_MHC1_ANTIGEN": ["B2M", "HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2", "TAPBP", "NLRC5", "PSMB8", "PSMB9"],
    "ONC_M04_OAS_RTCB_INNATE": ["OAS1", "OAS2", "OAS3", "OASL", "RTCB", "RNASEL", "ABCE1", "CD40", "CD40LG", "MYD88"],
    "ONC_M05_CCR5_M2_MYELOID": ["CCR5", "CCL5", "CD163", "MRC1", "CSF1R", "TREM2", "SPP1", "ARG1", "TGFB1", "NFKB1"],
    "ONC_M06_IRON_STEMNESS": ["NUPR1", "LCN2", "FTH1", "FTL", "TFRC", "ACO1", "IREB2", "SLC40A1", "HMOX1", "PROM1", "LGR5", "SOX9"],
    "ONC_M07_SLC7A11_FERROPTOSIS": ["SLC7A11", "GPX4", "SLC3A2", "FSP1", "AIFM2", "ACSL4", "LPCAT3", "ALOX15", "NFE2L2", "GCLC", "GCLM"],
    "ONC_M08_OXPHOS_CORE": [
        "NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2",
        "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PB", "VDAC1", "TFAM",
    ],
    "ONC_M09_NAD_SIRT5": ["SIRT5", "SIRT3", "SIRT1", "SIRT6", "NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NNMT", "CD38"],
    "ONC_M10_BRCA_DNA_REPAIR": ["BRCA1", "BARD1", "BRCA2", "PALB2", "RAD51", "PARP1", "PARP2", "POLE", "POLD1", "ATM", "ATR", "CHEK1", "CHEK2"],
    "ONC_M11_POLYAMINE_HYPUSINATION": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "PAOX", "SMOX", "DHPS", "DOHH", "EIF5A", "EIF5A2"],
    "ONC_M12_CCT_TRIC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "ONC_M13_ADC_TARGETS": ["ERBB2", "TACSTD2", "MET", "CD274", "CD276", "ERBB3", "NECTIN4", "FOLR1", "CEACAM5", "EGFR"],
    "ONC_M14_QUIESCENCE": ["CDKN1B", "FOXO1", "FOXO3", "BTG1", "BTG2", "TOB1", "ZFP36L1", "HES1", "GAS1", "RBL2"],
    "ONC_M15_SENESCENCE_SASP": ["CDKN1A", "CDKN2A", "GLB1", "SERPINE1", "IL6", "CXCL8", "CCL2", "MMP3", "IGFBP3", "IGFBP7", "GDF15"],
    "ONC_M16_TPE_OLD_SUBTELO": ["ISG15", "AGRN", "C1QTNF12", "MIB2", "MMP23B", "TERT", "TERC", "DKC1", "TINF2", "TERF1", "TERF2", "POT1"],
    "ONC_M17_NEPC_LAMINA_ERAD": [
        "LMNA", "LMNB1", "BANF1", "EMD", "FOXRED2", "TXNDC16", "SEL1L", "SYVN1", "VCP",
        "SYP", "CHGA", "ASCL1", "INSM1", "EZH2", "RB1", "TP53",
    ],
    "ONC_M18_ER_CALCIUM_SRL": ["ATP2A2", "ATP2A1", "ATP2A3", "ORAI1", "STIM1", "ITPR1", "ITPR2", "RYR2", "PLN", "SRL", "CALR", "CANX"],
    "ONC_M19_SARM1_AXONAL": ["SARM1", "NMNAT2", "NEFL", "NEFM", "NEFH", "STMN2", "TUBB3", "MAPT", "NTRK1", "SCN9A"],
    "ONC_M20_PROLIFERATION_CONF": ["MKI67", "PCNA", "TOP2A", "BIRC5", "UBE2C", "AURKA", "AURKB", "CCNB1", "CCNB2", "CDC20", "CDK1", "TYMS"],
}

AUX_PANELS: Dict[str, List[str]] = {
    "HYPOXIA_GLYCOLYSIS": ["CA9", "VEGFA", "SLC2A1", "LDHA", "HK2", "PGK1", "ENO1", "PKM", "HIF1A"],
    "CAR_T_TARGETS": ["CD19", "MS4A1", "TNFRSF17", "IL3RA", "CD33", "ERBB2", "MSLN", "CEACAM5", "CLDN18", "GD2", "B4GALNT1", "EGFR"],
    "ENDOCRINE_KRAS_DRIVERS": ["ESR1", "PGR", "FOXA1", "GATA3", "CDK4", "CDK6", "CCND1", "CCNE1", "KRAS", "NRAS", "HRAS", "BRAF", "ALK", "PIK3CA", "PTEN", "MYC", "AR"],
    "EPITHELIAL_STROMAL_IMMUNE": ["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1", "VIM", "FN1", "ZEB1", "SNAI1", "COL1A1", "COL1A2", "FAP", "ACTA2", "PTPRC", "CD8A", "CD8B", "GZMB", "PRF1", "IFNG", "CD4", "CD68", "PECAM1", "VWF", "CDH5"],
    "CHRX_ONCOLOGY_XCI": ["KDM6A", "KDM5C", "DDX3X", "EIF1AX", "RPS4X", "ZFX", "ATRX", "FOXP3", "AR", "MSN", "TIMP1", "MAOB", "HTR2C", "XIST"],
    "CHROMOTHRIPSIS_CACHEXIA": ["BUB1", "BUB1B", "MAD2L1", "TTK", "CENPE", "FBXO32", "TRIM63", "MSTN", "FOXO3", "MAT2A", "AHCY", "MTR", "GLP1R", "GIPR", "GCG"],
    "HOUSEKEEPING_CONTROLS": ["ACTB", "GAPDH", "B2M", "RPL13A", "RPS18", "PPIA", "EEF1A1", "HPRT1", "TBP", "YWHAZ"],
}

COMPLEX_V_LEGACY_MAP: Dict[str, str] = {
    "ATP5F1A": "ATP5A1",
    "ATP5F1B": "ATP5B",
    "ATP5F1C": "ATP5C1",
    "ATP5F1D": "ATP5D",
    "ATP5F1E": "ATP5E",
    "ATP5MC1": "ATP5G1",
    "ATP5MC2": "ATP5G2",
    "ATP5MC3": "ATP5G3",
    "ATP5PO": "ATP5O",
    "ATP5PF": "ATP5J",
    "ATP5PB": "ATP5F1",
    "ATP5PD": "ATP5H",
}


def all_core_symbols() -> Set[str]:
    s: Set[str] = set()
    for genes in ENTER_ONC_MODULES.values():
        s.update(g.upper() for g in genes)
    for genes in AUX_PANELS.values():
        s.update(g.upper() for g in genes)
    for k, v in COMPLEX_V_LEGACY_MAP.items():
        s.add(k.upper())
        s.add(v.upper())
    return s


def resolve_paths() -> Dict[str, Path]:
    tmp_root = Path(tempfile.gettempdir())
    eg_root = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(tmp_root / "ronc_stage" / "enter-genomics")))
    ec_root = Path(os.environ.get("ENTER_CONJECTURES_ROOT", str(tmp_root / "ronc_stage" / "enter-conjectures")))
    cache_dir = Path(os.environ.get("RONC_CACHE_DIR", str(tmp_root / "ronc_cache")))
    out_dir = Path(os.environ.get("RONC_OUT_DIR", str(Path.cwd() / "rOnc_R1_Results")))
    return {
        "eg_root": eg_root,
        "ec_root": ec_root,
        "cache_dir": cache_dir,
        "out_dir": out_dir,
    }


def wire_enter_genomics(eg_root: Optional[Path] = None) -> Dict[str, Any]:
    root = eg_root or resolve_paths()["eg_root"]
    if (root / "src").exists() and str(root / "src") not in sys.path:
        sys.path.insert(0, str(root / "src"))
    if (root / "packages").exists():
        for pkg in sorted((root / "packages").iterdir()):
            target = (pkg / "src") if (pkg / "src").exists() else pkg
            if str(target) not in sys.path:
                sys.path.insert(0, str(target))

    import enter_core
    import cgr_enter
    import enter_cell
    import enter_cell.decomposition
    import enter_spatial
    import enter_coloc
    import enter_coloc.pipeline
    import enter_mr
    import enter_mr.classical
    import enter_mr.contracts
    import enter_twas
    import enter_ldsc
    import enter_magma
    import enter_fmap
    import enter_prs

    return {
        "enter_core": enter_core,
        "cgr_enter": cgr_enter,
        "enter_cell": enter_cell,
        "enter_spatial": enter_spatial,
        "enter_coloc": enter_coloc,
        "enter_mr": enter_mr,
        "enter_twas": enter_twas,
        "enter_ldsc": enter_ldsc,
        "enter_magma": enter_magma,
        "enter_fmap": enter_fmap,
        "enter_prs": enter_prs,
    }


def unwrap_val(x: Any) -> Any:
    if x is None:
        return None
    if isinstance(x, bool):
        return bool(x)
    if isinstance(x, (np.bool_,)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        fv = float(x)
        return fv if math.isfinite(fv) else None
    if isinstance(x, str):
        return x
    if isinstance(x, enum.Enum):
        return unwrap_val(x.value)
    if type(x).__name__ == "PValue" and hasattr(x, "p"):
        return unwrap_val(x.p)
    if hasattr(x, "is_missing") and getattr(x, "is_missing") is True:
        reason = getattr(x, "reason", None) or getattr(x, "reasons", None) or "MISSING"
        return f"bot_MISS[{reason}]"
    if hasattr(x, "_value"):
        return unwrap_val(getattr(x, "_value"))
    if type(x).__name__ == "Lifted" and hasattr(x, "value"):
        return unwrap_val(getattr(x, "value"))
    if type(x).__name__ == "MissingSentinel":
        r = getattr(x, "reason", "NOT_EVALUATED")
        r_str = r.value if isinstance(r, enum.Enum) else str(r)
        return f"bot_MISS[{r_str}]"
    if dataclasses.is_dataclass(x) and not isinstance(x, type):
        return {f.name: unwrap_val(getattr(x, f.name)) for f in dataclasses.fields(x)}
    if isinstance(x, Mapping):
        return {str(k): unwrap_val(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, set, frozenset)):
        return [unwrap_val(v) for v in x]
    if isinstance(x, np.ndarray):
        return [unwrap_val(v) for v in x.tolist()]
    return str(x)


def write_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cleaned = unwrap_val(payload)
    txt = json.dumps(cleaned, indent=2, allow_nan=False, sort_keys=False)
    path.write_text(txt + "\n", encoding="utf-8")


def write_clean_csv(path: Path, df: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    out = df.copy()
    for col in out.columns:
        if out[col].dtype == object:
            out[col] = out[col].map(lambda v: unwrap_val(v) if v is not None else "")
        elif pd.api.types.is_float_dtype(out[col]):
            out[col] = out[col].replace([np.inf, -np.inf], np.nan)
    out.to_csv(path, index=False)


def curl4_download(url: str, dest: Path, timeout: int = 180, min_bytes: int = 64) -> bool:
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        "curl", "-4", "-fsSL", "--retry", "3", "--retry-delay", "2",
        "--max-time", str(timeout), "-A", USER_AGENT, "-o", str(dest), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not dest.exists() or dest.stat().st_size < min_bytes:
        if dest.exists():
            dest.unlink()
        return False
    return True


def curl4_json(url: str, method: str = "GET", payload: Optional[Dict[str, Any]] = None, timeout: int = 35) -> Any:
    cmd = [
        "curl", "-4", "-fsSL", "--retry", "2", "--retry-delay", "1",
        "--max-time", str(timeout), "-A", USER_AGENT,
        "-H", "Accept: application/json",
    ]
    if method.upper() == "POST":
        cmd.extend(["-X", "POST", "-H", "Content-Type: application/json"])
        if payload is not None:
            cmd.extend(["-d", json.dumps(payload)])
    cmd.append(url)
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0 or not res.stdout.strip():
        return None
    try:
        return json.loads(res.stdout)
    except Exception:
        return None


def safe_bh_qvalues(pvals: Sequence[float], eg: Dict[str, Any]) -> List[float]:
    ec = eg["enter_core"]
    clean_p = [min(max(float(p) if (p is not None and math.isfinite(float(p))) else 1.0, 1e-300), 1.0) for p in pvals]
    if not clean_p:
        return []
    pv_objs = [ec.PValue.from_p(p) for p in clean_p]
    res = ec.adjust_pvalues(pv_objs, method=ec.AdjustMethod.BH, alpha=0.05)
    return [float(pv.p) for pv in res.value.adjusted]


def safe_acat_p(pvals: Sequence[float], eg: Dict[str, Any]) -> float:
    ec = eg["enter_core"]
    clean_p = [min(max(float(p), 1e-300), 0.999) for p in pvals if p is not None and math.isfinite(float(p)) and float(p) > 0]
    if not clean_p:
        return 1.0
    pv_objs = [ec.PValue.from_p(p) for p in clean_p]
    return float(ec.acat(pv_objs).value.pvalue.p)


def partial_corr(x: np.ndarray, y: np.ndarray, covars: Optional[np.ndarray] = None) -> Tuple[float, float]:
    mask = np.isfinite(x) & np.isfinite(y)
    if covars is not None:
        if covars.ndim == 1:
            covars = covars[:, None]
        mask = mask & np.all(np.isfinite(covars), axis=1)
    xv = x[mask].astype(np.float64)
    yv = y[mask].astype(np.float64)
    n = len(xv)
    if n < 5 or np.std(xv) < 1e-9 or np.std(yv) < 1e-9:
        return 0.0, 1.0
    df_adj = 0
    if covars is not None and covars.shape[1] > 0:
        C = np.column_stack([np.ones(n), covars[mask].astype(np.float64)])
        bx, _, _, _ = np.linalg.lstsq(C, xv, rcond=None)
        by, _, _, _ = np.linalg.lstsq(C, yv, rcond=None)
        xv = xv - C @ bx
        yv = yv - C @ by
        df_adj = covars.shape[1]
    if np.std(xv) < 1e-9 or np.std(yv) < 1e-9 or (n - 2 - df_adj) <= 1:
        return 0.0, 1.0
    r = float(np.corrcoef(xv, yv)[0, 1])
    r = max(min(r, 0.999999), -0.999999)
    dof = n - 2 - df_adj
    t_stat = r * math.sqrt(dof / max(1.0 - r * r, 1e-12))
    pval = float(2.0 * stats.t.sf(abs(t_stat), df=dof))
    return r, pval


def cohens_d(a: np.ndarray, b: np.ndarray) -> Tuple[float, float]:
    av = a[np.isfinite(a)].astype(np.float64)
    bv = b[np.isfinite(b)].astype(np.float64)
    if len(av) < 2 or len(bv) < 2:
        return 0.0, 1.0
    va = np.var(av, ddof=1)
    vb = np.var(bv, ddof=1)
    pooled = math.sqrt(((len(av) - 1) * va + (len(bv) - 1) * vb) / max(len(av) + len(bv) - 2, 1))
    d = float((np.mean(av) - np.mean(bv)) / max(pooled, 1e-9))
    _, p = stats.ttest_ind(av, bv, equal_var=False)
    return d, float(p) if math.isfinite(p) else 1.0


def compute_module_score(expr_df: pd.DataFrame, genes: Iterable[str]) -> Tuple[np.ndarray, int]:
    """Mean Z-scored expression across present genes in expr_df (genes x samples), respecting Complex V legacy aliases."""
    idx_set = set(expr_df.index)
    present: List[str] = []
    for g in genes:
        gu = g.upper()
        if gu in idx_set:
            present.append(gu)
        elif gu in COMPLEX_V_LEGACY_MAP and COMPLEX_V_LEGACY_MAP[gu] in idx_set:
            present.append(COMPLEX_V_LEGACY_MAP[gu])
    present = list(dict.fromkeys(present))
    if not present:
        return np.full(expr_df.shape[1], np.nan), 0
    sub = expr_df.loc[present].values.astype(np.float64)
    means = np.nanmean(sub, axis=1, keepdims=True)
    stds = np.maximum(np.nanstd(sub, axis=1, keepdims=True), 1e-6)
    z = (sub - means) / stds
    return np.nanmean(z, axis=0), len(present)


def parse_geo_series_matrix_meta(gz_path: Path) -> pd.DataFrame:
    meta_lines: Dict[str, List[str]] = {}
    with gzip.open(gz_path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_"):
                toks = [t.strip().strip('"') for t in line.rstrip("\r\n").split("\t")]
                k = toks[0][1:]
                if k in meta_lines:
                    k = f"{k}_{len([x for x in meta_lines if x.startswith(k)])}"
                meta_lines[k] = toks[1:]
            elif line.startswith("!series_matrix_table_begin"):
                break
    gsms = meta_lines.get("Sample_geo_accession", [])
    recs: List[Dict[str, Any]] = []
    for i, gsm in enumerate(gsms):
        rec: Dict[str, Any] = {"gsm": gsm}
        chars: List[str] = []
        for k, vals in meta_lines.items():
            if i < len(vals):
                if "characteristics" in k:
                    chars.append(vals[i])
                    if ":" in vals[i]:
                        ck, cv = vals[i].split(":", 1)
                        ck_clean = ck.strip().lower().replace(" ", "_").replace("/", "_")
                        if ck_clean in rec:
                            ck_clean = f"{ck_clean}_2"
                        rec[ck_clean] = cv.strip()
                elif k in {"Sample_title", "Sample_source_name_ch1", "Sample_description"}:
                    rec[k] = vals[i]
        rec["characteristics"] = " | ".join(chars)
        recs.append(rec)
    return pd.DataFrame(recs)


def auroc_from_scores(scores: np.ndarray, labels_binary: np.ndarray) -> Tuple[float, float]:
    """Exact Mann-Whitney U AUROC and two-sided p-value for binary labels (1=positive, 0=negative)."""
    mask = np.isfinite(scores) & np.isfinite(labels_binary)
    s = scores[mask].astype(np.float64)
    y = labels_binary[mask].astype(np.int64)
    pos = s[y == 1]
    neg = s[y == 0]
    if len(pos) < 2 or len(neg) < 2:
        return 0.5, 1.0
    u_stat, p_val = stats.mannwhitneyu(pos, neg, alternative="two-sided")
    auc = float(u_stat / (len(pos) * len(neg)))
    return auc, float(p_val) if math.isfinite(p_val) else 1.0


def harrell_c_index(risk_scores: np.ndarray, times: np.ndarray, events: np.ndarray) -> Tuple[float, int]:
    """Exact Harrell concordance index (higher risk_score -> shorter survival / earlier event)."""
    mask = np.isfinite(risk_scores) & np.isfinite(times) & np.isfinite(events)
    r = risk_scores[mask].astype(np.float64)
    t = times[mask].astype(np.float64)
    e = events[mask].astype(np.int64)
    n = len(r)
    concordant = 0.0
    permissible = 0
    for i in range(n):
        if e[i] != 1:
            continue
        for j in range(n):
            if i == j:
                continue
            if t[i] < t[j] or (t[i] == t[j] and e[j] == 0):
                permissible += 1
                if r[i] > r[j]:
                    concordant += 1.0
                elif r[i] == r[j]:
                    concordant += 0.5
    if permissible == 0:
        return 0.5, 0
    return float(concordant / permissible), permissible


def residualize_vector(y: np.ndarray, covars: np.ndarray) -> np.ndarray:
    """OLS residual of y against 1D or 2D covars, preserving NaN positions."""
    if covars.ndim == 1:
        covars = covars[:, None]
    out = np.full(len(y), np.nan, dtype=np.float64)
    mask = np.isfinite(y) & np.all(np.isfinite(covars), axis=1)
    if int(np.sum(mask)) < covars.shape[1] + 3:
        return y.astype(np.float64).copy()
    X = np.column_stack([np.ones(int(np.sum(mask))), covars[mask].astype(np.float64)])
    yv = y[mask].astype(np.float64)
    beta, _, _, _ = np.linalg.lstsq(X, yv, rcond=None)
    out[mask] = yv - X @ beta
    return out


class CohortStore:
    """Memoized loader over staged open-access public datasets in cache_dir."""

    def __init__(self, cache_dir: Path) -> None:
        self.cache_dir = cache_dir
        self._mem: Dict[str, Any] = {}

    def load_csv(self, rel_path: str, index_col: Optional[str] = None, sep: str = ",") -> pd.DataFrame:
        key = f"csv::{rel_path}::{index_col}::{sep}"
        if key not in self._mem:
            p = self.cache_dir / rel_path
            if not p.exists():
                raise FileNotFoundError(f"Staged cache file missing: {rel_path}")
            df = pd.read_csv(p, sep=sep, low_memory=False)
            if index_col is not None and index_col in df.columns:
                df[index_col] = df[index_col].astype(str).str.upper()
                df = df[~df[index_col].duplicated(keep="first")].set_index(index_col)
            self._mem[key] = df
        return self._mem[key]

    def load_expr(self, rel_path: str) -> pd.DataFrame:
        df = self.load_csv(rel_path, index_col="gene_symbol")
        num_cols = [c for c in df.columns]
        return df[num_cols].apply(pd.to_numeric, errors="coerce")

    def load_json(self, rel_path: str) -> Any:
        key = f"json::{rel_path}"
        if key not in self._mem:
            p = self.cache_dir / rel_path
            if not p.exists():
                raise FileNotFoundError(f"Staged JSON missing: {rel_path}")
            self._mem[key] = json.loads(p.read_text(encoding="utf-8"))
        return self._mem[key]
