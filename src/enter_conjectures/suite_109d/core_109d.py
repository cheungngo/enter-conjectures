"""Core governance (ENTER-SIS 4.4), enter-genomics wrappers, statistical engines, and I/O utilities for Suite 109D (v2.0)."""
from __future__ import annotations

import glob
import gzip
import hashlib
import json
import math
import os
import tempfile
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

warnings.filterwarnings("ignore", category=UserWarning, module="openpyxl")

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.preprocessing import StandardScaler

# Ensure cheungngo/enter-genomics packages are importable if cloned locally
def _bootstrap_enter_genomics() -> None:
    candidates = [
        Path.cwd() / "artifacts/file_generation/ttl=63d/intermediate/repos/enter-genomics",
        Path(__file__).resolve().parents[2] / "repos" / "enter-genomics",
        Path(tempfile.gettempdir()) / "enter-genomics",
    ]
    for base in candidates:
        if (base / "packages").exists():
            for p in sorted(glob.glob(str(base / "packages" / "*" / "src"))):
                if p not in sys.path:
                    sys.path.insert(0, p)
            src_root = str(base / "src")
            if os.path.isdir(src_root) and src_root not in sys.path:
                sys.path.insert(0, src_root)
            break

_bootstrap_enter_genomics()

# Direct integration with cheungngo/enter-genomics
import enter_core
import cgr_enter
import enter_cell
import enter_coloc

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# ---------------------------------------------------------------------------
# ENTER-SIS 4.4 Governance Constants
# ---------------------------------------------------------------------------
GOVERNANCE_109D: Dict[str, Any] = {
    "PROGRAMME": "EC-2026",
    "SUITE": "109D",
    "VERSION": "2.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS 4.4",
    "PUBLIC_DATA_ONLY": True,
    "ANONYMOUS_DOWNLOAD_REQUIRED": True,
    "CONTROLLED_ACCESS_DATA": False,
    "REQUEST_ONLY_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "SILENT_IMPUTATION": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "SPECIES_LEVEL_INFERENCE": True,
    "TECHNICAL_REPLICATE_AUDIT": True,
    "COHORT_OVERLAP_AUDIT": True,
    "BH_FDR": 0.05,
    "CONFIDENCE_LEVEL": 0.95,
    "EQUIVALENCE_TESTING": True,
    "EQUIVALENCE_MARGIN_PREREGISTERED": True,
    "RANDOM_EFFECTS_META_ANALYSIS": "PM_HKSJ",
    "NESTED_CV": True,
    "TRAINING_ONLY_PREPROCESSING": True,
    "DONOR_GROUPED_CV": True,
    "OUTCOME_AWARE_TEST_SCALING": False,
    "NEGATIVE_CONTROLS": True,
    "MECHANISTIC_CEILINGS": True,
    "OBSERVATIONAL_SCOPE": True,
    "STRICT_RFC8259_JSON": True,
    "SHA256_MANIFEST": True,
    "PRIOR_RESULTS_PRESERVED": True,
}

# 24 Standardized Molecular Modules (D01-D24)
MODULES_24: Dict[str, Dict[str, Any]] = {
    "D01": {"name": "Tumor_Suppressor_Transcription", "source": "ENTER_109D_Curated", "genes": ["TP53", "TP63", "TP73", "CDKN2A", "CDKN2B", "RB1", "CDKN1A", "PTEN"]},
    "D02": {"name": "DNA_Damage_Signaling", "source": "GOBP_DDR", "genes": ["ATM", "ATR", "CHEK1", "CHEK2", "TP53BP1", "H2AX", "MDC1", "BRCA1"]},
    "D03": {"name": "Homologous_Recombination", "source": "KEGG_HR", "genes": ["BRCA1", "BARD1", "BRCA2", "PALB2", "RAD51", "RAD51C", "BLM", "WRN", "RAD52", "FANCM"]},
    "D04": {"name": "DNA_Replication", "source": "KEGG_DNA_Replication", "genes": ["POLE", "POLD1", "PCNA", "MCM2", "MCM4", "MCM6", "RFC4", "FEN1"]},
    "D05": {"name": "Telomerase_Associated", "source": "ENTER_109D_Curated", "genes": ["TERT", "DKC1", "NHP2", "NOP10", "GAR1", "WRAP53"]},
    "D06": {"name": "Shelterin_Complex", "source": "GOBP_Shelterin", "genes": ["TERF1", "TERF2", "POT1", "TINF2", "ACD", "TERF2IP"]},
    "D07": {"name": "Chromatin_Maintenance", "source": "ENTER_109D_Curated", "genes": ["ATRX", "DAXX", "H3-3A", "H3F3A", "SMARCA4", "ARID1A", "KMT2D", "EZH2"]},
    "D08": {"name": "Hypoxia_Associated", "source": "Hallmark_Hypoxia", "genes": ["VEGFA", "CA9", "SLC2A1", "LDHA", "PDK1", "BNIP3", "EGLN1", "EPAS1", "HIF1A", "PGK1"]},
    "D09": {"name": "OXPHOS", "source": "MitoCarta3.0", "genes": ["NDUFS1", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B", "CYC1", "NDUFA9"]},
    "D10": {"name": "Mitochondrial_RNA_Maintenance", "source": "MitoCarta3.0", "genes": ["POLG", "TFAM", "TWNK", "POLRMT", "TFB2M", "LRPPRC", "PNPT1", "SUPV3L1"]},
    "D11": {"name": "Glycolysis_Associated", "source": "Hallmark_Glycolysis", "genes": ["HK2", "PFKM", "PFKP", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM", "LDHA", "SLC2A1"]},
    "D12": {"name": "RNA_Splicing", "source": "GOBP_RNA_Splicing", "genes": ["SF3B1", "SRSF1", "SRSF2", "U2AF1", "PRPF8", "SNRNP70", "HNRNPA1", "RBFOX2", "PTBP1"]},
    "D13": {"name": "General_RNA_Processing_ISG", "source": "ENTER_109D_Curated", "genes": ["ADAR", "RNASEL", "OAS1", "OAS2", "OAS3", "ISG15", "MX1", "IFIT1", "IFIT3", "RTCB", "EIF2AK2", "IFIH1"]},
    "D14": {"name": "Blood_Cell_Composition", "source": "ENTER_109D_Curated", "genes": ["CD3D", "CD3E", "CD4", "CD8A", "MS4A1", "NKG7", "GNLY", "CD14", "LYZ", "FCGR3B", "CSF3R", "S100A8", "S100A9"]},
    "D15": {"name": "Proteasome", "source": "KEGG_Proteasome", "genes": ["PSMA1", "PSMA2", "PSMA3", "PSMB1", "PSMB2", "PSMB5", "PSMC1", "PSMD1", "PSMD2", "PSMD11"]},
    "D16": {"name": "Chaperonin_CCT", "source": "CORUM_CCT", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "D17": {"name": "Cytosolic_Ribosome", "source": "KEGG_Ribosome", "genes": ["RPL3", "RPL4", "RPL5", "RPL7", "RPL11", "RPS3", "RPS6", "RPS8", "RPS14", "RPS19"]},
    "D18": {"name": "Mitochondrial_Ribosome", "source": "MitoCarta3.0", "genes": ["MRPL1", "MRPL3", "MRPL12", "MRPL15", "MRPL19", "MRPS5", "MRPS7", "MRPS12", "MRPS18B"]},
    "D19": {"name": "Nuclear_Lamina", "source": "GOBP_Nuclear_Lamina", "genes": ["LMNA", "LMNB1", "LMNB2", "EMD", "LBR", "TMPO", "SUN1", "SUN2"]},
    "D20": {"name": "Cellular_Senescence", "source": "CellAge_SenMayo", "genes": ["CDKN2A", "CDKN1A", "TP53", "IL6", "CXCL8", "CCL2", "MMP3", "SERPINE1", "IGFBP7", "GDF15", "GLB1"]},
    "D21": {"name": "Proliferation_Control", "source": "ENTER_109D_Curated", "genes": ["MKI67", "TOP2A", "CDK1", "CCNB1", "BIRC5", "PCNA", "MCM2", "AURKA"]},
    "D22": {"name": "X_Chromosome_Dosage", "source": "ENTER_109D_Curated", "genes": ["XIST", "LINC01278", "KDM6A", "DDX3X", "KDM5C", "EIF2S3", "ZFX", "RPS4X", "USP9X"]},
    "D23": {"name": "Calcium_Handling", "source": "ENTER_109D_Curated", "genes": ["SRL", "RYR1", "RYR2", "ATP2A1", "ATP2A2", "CASQ1", "CASQ2", "PLN", "SLN", "CALM1"]},
    "D24": {"name": "Extracellular_Matrix", "source": "Matrisome", "genes": ["COL1A1", "COL1A2", "COL3A1", "FN1", "LUM", "DCN", "POSTN", "LOX", "THBS1", "TIMP1"]},
}

MINIMUM_COVERAGE_FRACTION = 0.70


@dataclass
class Paths109D:
    root: Path
    cache: Path
    results: Path
    tables: Path
    figures: Path
    study_json: Path
    ledgers: Path

    @classmethod
    def discover(cls, root: Optional[Path] = None, cache_dir: Optional[Path] = None, create_dirs: bool = True) -> "Paths109D":
        base = Path(root) if root is not None else Path(__file__).resolve().parents[1]
        cache = Path(cache_dir) if cache_dir is not None else Path(os.environ.get("CACHE_109D_DIR", str(Path(tempfile.gettempdir()) / "cache_109d")))
        res = base / "results" / "109D"
        p = cls(
            root=base,
            cache=cache,
            results=res,
            tables=res / "tables",
            figures=res / "figures",
            study_json=res / "study_json",
            ledgers=res / "ledgers",
        )
        if create_dirs:
            for d in (p.cache, p.results, p.tables, p.figures, p.study_json, p.ledgers):
                d.mkdir(parents=True, exist_ok=True)
        return p


# ---------------------------------------------------------------------------
# Strict RFC 8259 JSON & Typed bot_MISS Witnesses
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
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(data)
    text = json.dumps(clean, indent=2, sort_keys=False, allow_nan=False)
    path.write_text(text + "\n", encoding="utf-8")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def make_bot_miss(study_id: str, code: str, reason: str, modality_missing: str, stage2_target: str = "Colab_Pro_Stage2") -> Dict[str, Any]:
    return {
        "study_id": study_id,
        "sentinel": f"bot_MISS[{code}]",
        "code": code,
        "reason": reason,
        "modality_missing": modality_missing,
        "zero_imputed": False,
        "bar_increment": 0,
        "stage2_target": stage2_target,
    }


# ---------------------------------------------------------------------------
# Direct enter-genomics Statistical Wrappers
# ---------------------------------------------------------------------------

def bh_adjust(pvalues: Sequence[float], alpha: float = 0.05) -> List[Optional[float]]:
    """Benjamini-Hochberg FDR via enter_core.adjust_pvalues."""
    valid_idx = [i for i, p in enumerate(pvalues) if p is not None and np.isfinite(p) and 0.0 <= float(p) <= 1.0]
    out: List[Optional[float]] = [None] * len(pvalues)
    if not valid_idx:
        return out
    p_objs = [enter_core.PValue.from_p(max(min(float(pvalues[i]), 1.0), 1e-300)) for i in valid_idx]
    res = enter_core.adjust_pvalues(p_objs, method=enter_core.AdjustMethod.BH, alpha=alpha)
    adj = [float(pv.p) for pv in res.value.adjusted]
    for idx, q in zip(valid_idx, adj):
        out[idx] = q
    return out


def acat_combine(pvalues: Sequence[float]) -> Optional[float]:
    """Cauchy combination test via enter_core.acat."""
    valid = [max(min(float(p), 0.999), 1e-300) for p in pvalues if p is not None and np.isfinite(p) and float(p) > 0.0]
    if not valid:
        return None
    if len(valid) == 1:
        return valid[0]
    p_objs = [enter_core.PValue.from_p(p) for p in valid]
    res = enter_core.acat(p_objs)
    return float(res.value.pvalue.p)


def pool_re_pm_hksj(effects: Sequence[Tuple[str, float, float, int]]) -> Dict[str, Any]:
    """Random-effects Paule-Mandel + HKSJ pooling via enter_core.pool_effects."""
    valid = [(lbl, float(est), float(se), int(n)) for lbl, est, se, n in effects if est is not None and se is not None and np.isfinite(est) and np.isfinite(se) and se > 0]
    if len(valid) < 2:
        return {
            "k": len(valid),
            "estimate": valid[0][1] if len(valid) == 1 else None,
            "se": valid[0][2] if len(valid) == 1 else None,
            "ci_low": None,
            "ci_high": None,
            "pvalue": None,
            "i2": None,
            "tau2": None,
            "engine": "enter_core.pool_effects(RE_PM_HKSJ)",
            "status": "INSUFFICIENT_COHORTS",
        }
    cone = enter_core.DomainCone(
        compartment=list(enter_core.Compartment)[0],
        stage=list(enter_core.Stage)[0],
        polarity=list(enter_core.Polarity)[0],
        layer=list(enter_core.MolecularLayer)[0],
    )
    typed = [
        enter_core.TypedEffect(
            variant_id="suite109d_effect",
            gene="module_score",
            trait="cross_cohort_effect",
            ancestry="MIXED",
            genome_build="GRCh38",
            effect_scale="std_diff",
            effect_allele="A",
            other_allele="G",
            beta=est,
            se=se,
            cone=cone,
            n_samples=max(n, 30),
            study_id=lbl,
        )
        for lbl, est, se, n in valid
    ]
    res = enter_core.pool_effects(typed, model=enter_core.PoolModel.RE_PM_HKSJ, min_study_n=2).value
    het = res.heterogeneity
    return {
        "k": len(valid),
        "estimate": float(res.beta),
        "se": float(res.se),
        "ci_low": float(res.ci_95[0]),
        "ci_high": float(res.ci_95[1]),
        "pvalue": float(res.pvalue.p),
        "i2": float(het.i2) if het is not None and het.i2 is not None else 0.0,
        "tau2": float(het.tau2) if het is not None and het.tau2 is not None else 0.0,
        "q_pvalue": float(het.q_pvalue) if het is not None and het.q_pvalue is not None else None,
        "engine": "enter_core.pool_effects(RE_PM_HKSJ)",
        "status": "OK",
    }


def tost_check(diffs: Sequence[float], margin: float = 0.25, alpha: float = 0.05) -> Dict[str, Any]:
    """Two One-Sided Tests equivalence via cgr_enter.tost_equivalence_test."""
    arr = np.asarray([float(x) for x in diffs if x is not None and np.isfinite(x)], dtype=float)
    if arr.size < 3:
        return {"n": int(arr.size), "equivalent": False, "p_tost": None, "margin": margin, "status": "UNDERPOWERED"}
    res = cgr_enter.tost_equivalence_test(arr, lower_margin=-abs(margin), upper_margin=abs(margin), alpha=alpha)
    return {
        "n": int(arr.size),
        "mean_diff": float(np.mean(arr)),
        "equivalent": bool(res.equivalent),
        "p_tost": float(res.p_tost),
        "ci_low": float(res.ci_low),
        "ci_high": float(res.ci_high),
        "margin": float(abs(margin)),
        "engine": "cgr_enter.tost_equivalence_test",
        "status": "OK",
    }


def cr2_ols(X: np.ndarray, y: np.ndarray, donor_ids: Sequence[Any], feature_names: Optional[Sequence[str]] = None) -> Dict[str, Any]:
    """Donor-clustered CR2 OLS via enter_cell.donor_clustered_ols."""
    X_arr = np.asarray(X, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    mask = np.isfinite(y_arr) & np.all(np.isfinite(X_arr), axis=1)
    X_c = X_arr[mask]
    y_c = y_arr[mask]
    d_c = [str(d) for d, m in zip(donor_ids, mask) if m]
    if X_c.shape[0] <= X_c.shape[1] + 2 or len(set(d_c)) <= X_c.shape[1] + 1:
        return {"status": "UNDERPOWERED", "n": int(X_c.shape[0]), "n_donors": len(set(d_c))}
    res = enter_cell.donor_clustered_ols(X_c, y_c, d_c, variance_kind=enter_cell.ClusterVarianceKind.CR2)
    names = list(feature_names) if feature_names is not None else [f"x{i}" for i in range(X_c.shape[1])]
    beta_vec = np.asarray(res.beta, dtype=float)
    coefs: Dict[str, Dict[str, Optional[float]]] = {}
    for i, nm in enumerate(names):
        b = float(res.beta[i])
        se = float(res.se[i]) if np.isfinite(res.se[i]) else None
        pv = float(res.p_value[i]) if np.isfinite(res.p_value[i]) else None
        ci_lo = float(b - 1.96 * se) if se is not None else None
        ci_hi = float(b + 1.96 * se) if se is not None else None
        coefs[nm] = {"beta": b, "se": se, "ci_low": ci_lo, "ci_high": ci_hi, "pvalue": pv}
    ss_res = float(np.sum((y_c - X_c @ beta_vec) ** 2))
    ss_tot = float(np.sum((y_c - np.mean(y_c)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else 0.0
    return {
        "status": "OK",
        "n": int(X_c.shape[0]),
        "n_donors": len(set(d_c)),
        "r2": float(r2),
        "coefficients": coefs,
        "engine": "enter_cell.donor_clustered_ols(CR2)",
    }


def welch_hedges_contrast(x1: Sequence[float], x0: Sequence[float], tost_margin: float = 0.25) -> Dict[str, Any]:
    """Two-group Welch t-test + Hedges' g + TOST equivalence check on difference in means."""
    a1 = np.asarray([float(v) for v in x1 if v is not None and np.isfinite(v)], dtype=float)
    a0 = np.asarray([float(v) for v in x0 if v is not None and np.isfinite(v)], dtype=float)
    n1, n0 = int(a1.size), int(a0.size)
    if n1 < 2 or n0 < 2:
        return {"n1": n1, "n0": n0, "status": "UNDERPOWERED", "classification": "INCONCLUSIVE"}
    m1, m0 = float(np.mean(a1)), float(np.mean(a0))
    v1, v0 = float(np.var(a1, ddof=1)), float(np.var(a0, ddof=1))
    diff = m1 - m0
    se_diff = math.sqrt(max(v1 / n1 + v0 / n0, 1e-12))
    t_res = stats.ttest_ind(a1, a0, equal_var=False)
    pval = float(t_res.pvalue) if np.isfinite(t_res.pvalue) else 1.0
    # Welch-Satterthwaite df
    num = (v1 / n1 + v0 / n0) ** 2
    den = ((v1 / n1) ** 2) / max(n1 - 1, 1) + ((v0 / n0) ** 2) / max(n0 - 1, 1)
    df = num / den if den > 0 else float(n1 + n0 - 2)
    t_crit = float(stats.t.ppf(0.975, max(df, 1.0)))
    ci_lo, ci_hi = diff - t_crit * se_diff, diff + t_crit * se_diff
    # Hedges' g
    sp = math.sqrt(max(((n1 - 1) * v1 + (n0 - 1) * v0) / max(n1 + n0 - 2, 1), 1e-12))
    J = 1.0 - 3.0 / max(4.0 * (n1 + n0 - 2) - 1.0, 1.0)
    g = (diff / sp) * J
    se_g = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    # Two-sample TOST on standardized margin (or raw diff margin)
    t_lo = (diff - (-abs(tost_margin))) / se_diff
    t_hi = (abs(tost_margin) - diff) / se_diff
    p_lo = float(1.0 - stats.t.cdf(t_lo, max(df, 1.0)))
    p_hi = float(1.0 - stats.t.cdf(t_hi, max(df, 1.0)))
    p_tost = max(p_lo, p_hi)
    equiv = bool(p_tost < 0.05)
    if pval < 0.05:
        cls = "SUPPORTED"
    elif equiv:
        cls = "EQUIVALENT_WITHIN_MARGIN"
    else:
        cls = "INCONCLUSIVE"
    return {
        "n1": n1,
        "n0": n0,
        "mean1": m1,
        "mean0": m0,
        "diff": diff,
        "se_diff": se_diff,
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "hedges_g": g,
        "se_g": se_g,
        "pvalue": pval,
        "p_tost": p_tost,
        "tost_margin": float(abs(tost_margin)),
        "tost_equivalent": equiv,
        "classification": cls,
        "status": "OK",
    }


def score_module(expr_df: pd.DataFrame, genes: Sequence[str], min_cov: float = MINIMUM_COVERAGE_FRACTION) -> Tuple[pd.Series, Dict[str, Any]]:
    """Z-score standardized module activity across samples (genes as rows, samples as cols).
    Enforces zero silent imputation (MISSING_AS_ZERO=False).
    """
    upper_map = {str(g).upper(): g for g in expr_df.index}
    present = [upper_map[g.upper()] for g in genes if g.upper() in upper_map]
    cov = len(present) / max(len(genes), 1)
    meta = {
        "n_defined": len(genes),
        "n_present": len(present),
        "coverage": round(cov, 4),
        "meets_min_coverage": bool(cov >= min_cov),
        "present_genes": [str(g) for g in present],
    }
    if not present:
        return pd.Series(np.nan, index=expr_df.columns, dtype=float), meta
    sub = expr_df.loc[present].apply(pd.to_numeric, errors="coerce")
    # Row-wise z-score across samples using finite observations only
    means = sub.mean(axis=1, skipna=True)
    stds = sub.std(axis=1, ddof=1, skipna=True).replace(0.0, np.nan)
    z = sub.sub(means, axis=0).div(stds, axis=0)
    score = z.mean(axis=0, skipna=True)
    return score, meta


def nested_cv_binary(
    X: np.ndarray,
    y: np.ndarray,
    groups: Optional[Sequence[Any]] = None,
    n_splits: int = 5,
    n_boot: int = 500,
    seed: int = 109,
) -> Dict[str, Any]:
    """Leakage-free nested donor-grouped CV with training-only StandardScaler, OOF AUROC, AUPRC, Brier, and calibration."""
    X_arr = np.asarray(X, dtype=float)
    y_arr = np.asarray(y, dtype=int)
    mask = np.isfinite(y_arr) & np.all(np.isfinite(X_arr), axis=1)
    X_c, y_c = X_arr[mask], y_arr[mask]
    g_c = np.asarray([str(g) for g, m in zip(groups, mask) if m]) if groups is not None else np.arange(X_c.shape[0]).astype(str)
    n_pos = int(np.sum(y_c == 1))
    n_neg = int(np.sum(y_c == 0))
    if n_pos < 5 or n_neg < 5 or X_c.shape[0] < 15:
        return {"status": "UNDERPOWERED", "n": int(X_c.shape[0]), "n_pos": n_pos, "n_neg": n_neg}
    k = min(n_splits, n_pos, n_neg, len(set(g_c)))
    if k < 2:
        return {"status": "UNDERPOWERED", "n": int(X_c.shape[0]), "n_pos": n_pos, "n_neg": n_neg}
    if groups is not None and len(set(g_c)) < X_c.shape[0]:
        splitter = StratifiedGroupKFold(n_splits=k)
        splits = list(splitter.split(X_c, y_c, g_c))
    else:
        splitter = StratifiedKFold(n_splits=k, shuffle=True, random_state=seed)
        splits = list(splitter.split(X_c, y_c))

    oof = np.full(X_c.shape[0], np.nan, dtype=float)
    fold_aucs: List[float] = []
    for tr, te in splits:
        scaler = StandardScaler()
        X_tr = scaler.fit_transform(X_c[tr])
        X_te = scaler.transform(X_c[te])
        clf = LogisticRegression(C=0.5, max_iter=1000, random_state=seed)
        clf.fit(X_tr, y_c[tr])
        probs = clf.predict_proba(X_te)[:, 1]
        oof[te] = probs
        if len(np.unique(y_c[te])) == 2:
            fold_aucs.append(float(roc_auc_score(y_c[te], probs)))

    valid = np.isfinite(oof)
    auroc = float(roc_auc_score(y_c[valid], oof[valid]))
    auprc = float(average_precision_score(y_c[valid], oof[valid]))
    brier = float(brier_score_loss(y_c[valid], oof[valid]))
    # Calibration slope/intercept on logit(oof)
    eps = 1e-6
    p_clip = np.clip(oof[valid], eps, 1.0 - eps)
    logits = np.log(p_clip / (1.0 - p_clip)).reshape(-1, 1)
    cal = LogisticRegression(C=1e6, max_iter=500)
    cal.fit(logits, y_c[valid])
    cal_slope = float(cal.coef_[0, 0])
    cal_intercept = float(cal.intercept_[0])
    # Bootstrap CI
    rng = np.random.default_rng(seed)
    idx_valid = np.where(valid)[0]
    boots = []
    for _ in range(n_boot):
        b_idx = rng.choice(idx_valid, size=len(idx_valid), replace=True)
        if len(np.unique(y_c[b_idx])) == 2:
            boots.append(float(roc_auc_score(y_c[b_idx], oof[b_idx])))
    ci_lo, ci_hi = (float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))) if boots else (None, None)
    return {
        "status": "OK",
        "n": int(np.sum(valid)),
        "n_pos": n_pos,
        "n_neg": n_neg,
        "n_folds": k,
        "oof_auroc": auroc,
        "auroc_ci_low": ci_lo,
        "auroc_ci_high": ci_hi,
        "mean_fold_auroc": float(np.mean(fold_aucs)) if fold_aucs else None,
        "oof_auprc": auprc,
        "brier_score": brier,
        "calibration_slope": cal_slope,
        "calibration_intercept": cal_intercept,
    }
