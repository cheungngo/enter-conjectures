"""Core infrastructure for Programme 083G (ENTER-SIS 4.2, 32-Module Registry, 14-Control Registry,
24-Ledger Contract L1-L24, 11-State Standardized Outcome Vocabulary, and cheungngo/enter-genomics bridge).
"""

from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import stats

# Reuse verified 083F core & loaders
_F_WORK = Path(__file__).resolve().parent.parent.parent / "083F_work"
if _F_WORK.exists() and str(_F_WORK) not in sys.path:
    sys.path.insert(0, str(_F_WORK))

import enter_core
from enter_core import (
    AdjustMethod,
    Compartment,
    DomainCone,
    MolecularLayer,
    PValue,
    Polarity,
    PoolModel,
    Stage,
    TypedEffect,
    acat,
    adjust_pvalues,
    calibrated_deattenuated_r,
    leave_one_gene_out_jackknife,
    pool_effects,
)
import cgr_enter
from cgr_enter import exact_donor_signflip_test, tost_equivalence_test, wild_cluster_bootstrap_paired
import enter_mr
from enter_mr.classical import anderson_rubin_test, fieller_confidence_set, wald_ratio
import enter_cell
from enter_cell import donor_clustered_ols
import enter_spatial
from enter_spatial import minimum_empirical_p

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GOVERNANCE_083G: Dict[str, Any] = {
    "PROGRAMME_ID": "083G",
    "PROGRAMME_VERSION": "1.0.0",
    "PUBLIC_DATA_ONLY": True,
    "ALLOW_CONTROLLED_ACCESS": False,
    "ALLOW_SYNTHETIC_EMPIRICAL_INPUTS": False,
    "ALLOW_MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "STRICT_RFC8259_JSON": True,
    "REQUIRE_ACCESSION_IDENTITY_CHECK": True,
    "REQUIRE_ASSAY_UNIT_CHECK": True,
    "REQUIRE_EXTERNAL_VALIDATION": True,
    "REQUIRE_EFFECT_SIZE_CI": True,
    "REQUIRE_MULTIPLICITY_DECLARATION": True,
    "REQUIRE_NARRATIVE_CONSISTENCY": True,
    "FREEZE_ORIGINAL_24_MODULES": True,
    "EXPLORATORY_MODULES": 8,
    "RNG_SEED": 83072026,
    "SHA256_PROVENANCE": True,
    "enter_genomics_versions": {
        "enter_core": getattr(enter_core, "__version__", "0.4.0"),
        "cgr_enter": getattr(cgr_enter, "__version__", "0.4.0"),
        "enter_mr": getattr(enter_mr, "__version__", "0.4.0"),
        "enter_cell": getattr(enter_cell, "__version__", "0.4.0"),
        "enter_spatial": getattr(enter_spatial, "__version__", "0.4.0"),
    },
}

OUTCOME_VOCABULARY = {
    "REPLICATED_DIRECTIONAL_ASSOCIATION",
    "SIGNIFICANT_NONREPLICATED",
    "EQUIVALENT_WITHIN_MARGIN",
    "INCONCLUSIVE",
    "CONTEXT_DEPENDENT",
    "CONFOUNDED",
    "NON_IDENTIFIABLE",
    "UNDERPOWERED",
    "bot_MISS",
    "CONFLICTING_EVIDENCE",
    "EXPLORATORY_ONLY",
}

# Frozen Original 24 Modules (M01-M24 from 083F)
MODULES_24_FROZEN: Dict[str, List[str]] = {
    "M01_DNA_Repair": ["OGG1", "APEX1", "XRCC1", "POLB", "BRCA1", "BRCA2", "RAD51", "PALB2", "MLH1", "MSH2", "ATM", "ATR", "WRN", "BLM"],
    "M02_Replication_Fidelity": ["POLE", "POLD1", "POLD2", "RFC1", "RFC2", "FEN1", "PCNA", "MCM2", "MCM4", "MCM6", "LIG1"],
    "M03_Chromosome_Structure": ["SMC1A", "SMC3", "RAD21", "STAG1", "STAG2", "NCAPD2", "NCAPG", "LMNA", "LMNB1", "CBX5", "HMGB1"],
    "M04_Telomere_Maintenance": ["TERT", "TERF1", "TERF2", "TINF2", "POT1", "ACD", "TERF2IP", "RTEL1", "DKC1", "NHP2"],
    "M05_NAD_Biosynthesis": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "NAPRT", "QPRT", "NADSYN1", "SLC25A51"],
    "M06_NAD_Consumption": ["CD38", "BST1", "PARP1", "PARP2", "SARM1", "NNMT", "AOX1"],
    "M07_Polyamine_Hypusination": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "OAZ1", "AZIN1", "DHPS", "DOHH", "EIF5A"],
    "M08_MitoRNA_Maintenance": ["POLRMT", "TFAM", "TFB2M", "MRPP1", "TRMT10C", "HSD17B10", "ELAC2", "PNPT1", "SUPV3L1", "LRPPRC", "SLIRP", "FASTKD2"],
    "M09_Mitophagy_Autophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "ATG5", "ATG7", "BECN1", "SQSTM1", "MAP1LC3B", "ULK1", "TFEB"],
    "M10_Chaperonin_Proteostasis": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA1A", "HSP90AA1", "BAG3"],
    "M11_Calcium_Handling": ["SRL", "CASQ1", "CASQ2", "ATP2A1", "ATP2A2", "ATP2A3", "RYR1", "RYR2", "PLN", "SLN", "STIM1", "ORAI1", "CACNA1S", "JPH1", "JPH2"],
    "M12_Immune_Checkpoints": ["PDCD1", "LAG3", "CTLA4", "TIGIT", "HAVCR2", "CD274", "NFKB1", "TCF7", "CD28", "TNF", "IFNG"],
    "M13_OXPHOS_Complexes_I_V": ["NDUFS1", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5PO"],
    "M14_Mito_Ribosomal_Translation": ["MRPL1", "MRPL12", "MRPL23", "MRPL37", "MRPS5", "MRPS12", "MRPS18B", "TUFM", "GFM1", "MTIF2"],
    "M15_Mito_Dynamics_Biogenesis": ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "PPARGC1A", "NRF1", "ESRRA", "MFF"],
    "M16_Glutathione_Redox": ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "TXNRD1", "SLC7A11"],
    "M17_NRF2_Oxidative_Stress": ["NFE2L2", "KEAP1", "NQO1", "HMOX1", "SOD1", "SOD2", "CAT", "PRDX1", "SESN2"],
    "M18_Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    "M19_SenMayo_Core": ["CDKN1A", "CDKN2A", "IL6", "CXCL8", "CCL2", "MMP1", "MMP3", "MMP9", "SERPINE1", "IGFBP7", "GDF15", "TNFRSF1B", "ICAM1", "SPP1", "VEGFA", "CXCL1", "CCL5", "PLAUR"],
    "M20_Senescence_Arrest_Indep": ["CDKN2B", "TP53", "RB1", "BTG2", "GADD45A", "GLB1", "HMGB1", "HMGB2", "LMNB1"],
    "M21_Vascular_Wall_Maintenance": ["CCDC71L", "PRKAR2B", "PIK3CG", "ACTA2", "MYH11", "TAGLN", "PECAM1", "VWF", "CDH5", "NOS3", "ELN", "FBLN5"],
    "M22_Synaptic_Interneuron": ["SST", "PVALB", "VIP", "GAD1", "GAD2", "SNAP25", "SYT1", "SYN1", "DLG4", "HOMER1"],
    "M23_Astrocytic_Homeostasis": ["SLC1A2", "SLC1A3", "GLUL", "AQP4", "GFAP", "ALDH1L1", "S100B", "SOX9"],
    "M24_Muscle_Regen_NMJ": ["PAX7", "MYF5", "MYOD1", "MYOG", "CHRNA1", "CHRNG", "MUSK", "AGRN", "NCAM1", "TRIM63", "FBXO32"],
}

# 8 Exploratory Expansion Modules (M25-M32)
MODULES_8_EXPLORATORY: Dict[str, List[str]] = {
    "M25_Insulin_Response": ["INSR", "IRS1", "IRS2", "PIK3R1", "AKT2", "SLC2A4", "TBC1D4", "PDK4", "HK2", "FOXO1"],
    "M26_Muscle_Denervation_Reinnervation": ["CHRNA1", "CHRND", "CHRNG", "MUSK", "DOK7", "NCAM1", "RUNX1", "GADD45A", "HDAC4"],
    "M27_Extracellular_Matrix_Fibrosis": ["COL1A1", "COL1A2", "COL3A1", "COL6A1", "FN1", "POSTN", "LOX", "LOXL2", "TIMP1", "TGFB1"],
    "M28_Circadian_Maintenance": ["ARNTL", "CLOCK", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP"],
    "M29_RNA_Processing_Splicing": ["SRSF1", "SRSF2", "SRSF3", "SF3B1", "U2AF1", "HNRNPA1", "HNRNPK", "RBFOX1", "RBFOX2", "MBNL1"],
    "M30_Endothelial_Homeostasis": ["PECAM1", "CDH5", "VWF", "KDR", "NOS3", "TIE1", "TEK", "CLDN5", "ERG", "ENG"],
    "M31_Cellular_Energy_Stress": ["PRKAA1", "PRKAA2", "PRKAB1", "STK11", "DDIT4", "SESN1", "SESN2", "ATF4", "TRIB3", "GDF15"],
    "M32_Epigenetic_Maintenance": ["DNMT1", "DNMT3A", "DNMT3B", "TET1", "TET2", "TET3", "EZH2", "SUZ12", "KDM6A", "KAT2B"],
}

MODULES_32: Dict[str, List[str]] = {**MODULES_24_FROZEN, **MODULES_8_EXPLORATORY}

CONTROL_PANELS_14: Dict[str, List[str]] = {
    "C01_Housekeeping": ["ACTB", "GAPDH", "RPLP0", "B2M", "PPIA", "TBP", "HPRT1"],
    "C02_CellCycle": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "BIRC5", "AURKB"],
    "C03_ImmuneInfiltration": ["PTPRC", "CD68", "C1QA", "C1QB", "CD3E", "CD8A", "MS4A1", "TYROBP"],
    "C04_Fibrosis": ["COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "ACTA2", "TGFB1"],
    "C05_Denervation": ["CHRNA1", "CHRNG", "RUNX1", "GADD45A", "NCAM1", "MYOG"],
    "C06_MuscleFibreComposition": ["MYH7", "MYH2", "MYH1", "MYH4", "ACTN3", "TNNI1", "TNNI2"],
    "C07_RNAQuality": ["RN7SL1", "MALAT1", "NEAT1"],
    "C08_IschemiaStress": ["FOS", "JUN", "EGR1", "HSPA1A", "HSPA1B", "DUSP1"],
    "C09_RNA_Degradation": ["XRN1", "EXOSC2", "CNOT1", "ZFP36", "DIS3"],
    "C10_Tissue_Fibrosis": ["COL4A1", "COL5A1", "LUM", "DCN", "SPARC", "FBN1"],
    "C11_Circadian_Sampling": ["PER1", "PER2", "NR1D1", "DBP", "CIART"],
    "C12_Platform_Tech": ["RPL13A", "RPS18", "EEF1A1", "FTL", "FTH1"],
    "C13_Acute_Stress": ["FOS", "FOSB", "JUNB", "ATF3", "NR4A1", "NR4A2"],
    "C14_Matched_Negative_Control": ["OR4F5", "KRT1", "HBB", "ALB", "INS", "AMY2A", "PGA3", "TTR"],
}


@dataclass
class Paths083G:
    work_dir: Path
    geo_cache: Path
    geo_cache_083f: Path
    http_cache: Path
    out_dir: Path
    tables_dir: Path
    figures_dir: Path
    drive_downloads: Path

    @classmethod
    def discover(cls, create_dirs: bool = True) -> "Paths083G":
        env_root = os.environ.get("ENTER_STUDIES_ROOT")
        if env_root:
            base = Path(env_root)
            work = base if (base / "results" / "083G").exists() else base / "Programme_083G"
            out = work / "results" / "083G"
            f_cache = base / "083F_work" / "geo_cache"
            dl = base / "downloads"
        else:
            here = Path(__file__).resolve()
            repo_root = next((p for p in here.parents if (p / "pyproject.toml").exists() and (p / "results").exists()), here.parents[1])
            work = repo_root
            out = repo_root / "results" / "083G"
            f_cache = repo_root.parent / "083F_work" / "geo_cache"
            dl = repo_root / "downloads"
            for anc in [work, *work.parents]:
                cand = anc / "downloads"
                if cand.exists():
                    dl = cand
                    break

        p = cls(
            work_dir=work,
            geo_cache=work / "geo_cache",
            geo_cache_083f=f_cache,
            http_cache=work / "http_cache",
            out_dir=out,
            tables_dir=out / "tables",
            figures_dir=out / "figures",
            drive_downloads=dl,
        )
        if create_dirs:
            for d in (p.geo_cache, p.http_cache, p.out_dir, p.tables_dir, p.figures_dir):
                d.mkdir(parents=True, exist_ok=True)
        return p


def sanitize_json(obj: Any) -> Any:
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, Path):
        return str(obj)
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [sanitize_json(v) for v in obj.tolist()]
    return str(obj)


def write_strict_json(path: Path, payload: Any) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(sanitize_json(payload), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    return path


def make_bot_miss(study_id: str, code: str, reason: str, upstream_url: str = "", colab_stage: str = "") -> Dict[str, Any]:
    return {
        "study_id": study_id,
        "status": "bot_MISS",
        "code": code,
        "reason": reason,
        "zero_imputed": False,
        "upstream_url": upstream_url,
        "colab_stage": colab_stage,
    }


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def http_get_json(url: str, params: Optional[Dict[str, Any]] = None, timeout: int = 20, cache_path: Optional[Path] = None) -> Tuple[Optional[Any], Optional[str]]:
    if cache_path and cache_path.exists():
        try:
            return json.loads(cache_path.read_text(encoding="utf-8")), None
        except Exception:
            pass
    headers = {"User-Agent": USER_AGENT, "Accept": "application/json"}
    last_err = None
    for attempt in range(3):
        try:
            resp = requests.get(url, params=params, headers=headers, timeout=timeout)
            if resp.status_code == 200:
                data = resp.json()
                if cache_path:
                    write_strict_json(cache_path, data)
                return data, None
            last_err = f"HTTP_{resp.status_code}"
            if resp.status_code in (400, 403, 404):
                break
        except Exception as exc:
            last_err = f"{type(exc).__name__}:{str(exc)[:80]}"
        time.sleep(0.5 * (attempt + 1))
    return None, last_err


def _pv_to_float(pv: Any) -> float:
    return float(math.exp(pv.logp)) if hasattr(pv, "logp") else float(pv)


def enter_bh_fdr(pvals: Sequence[Optional[float]]) -> List[Optional[float]]:
    idx = [i for i, p in enumerate(pvals) if p is not None and np.isfinite(p)]
    out: List[Optional[float]] = [None] * len(pvals)
    if not idx:
        return out
    pvs = [PValue(math.log(float(np.clip(pvals[i], 1e-300, 1.0)))) for i in idx]
    res = adjust_pvalues(pvs, method=AdjustMethod.BH, alpha=0.05)
    val = getattr(res, "value", None)
    if val is not None and hasattr(val, "adjusted"):
        for pos, q in zip(idx, val.adjusted):
            out[pos] = _pv_to_float(q)
    return out


def enter_acat(pvals: Sequence[Optional[float]]) -> Optional[float]:
    clean = [float(np.clip(p, 1e-300, 0.999)) for p in pvals if p is not None and np.isfinite(p)]
    if not clean:
        return None
    if len(clean) == 1:
        return clean[0]
    res = acat([PValue(math.log(p)) for p in clean])
    val = getattr(res, "value", None)
    return _pv_to_float(val.pvalue) if (val is not None and hasattr(val, "pvalue")) else None


def enter_pool_re(estimates: Sequence[Optional[float]], ses: Sequence[Optional[float]], study_ids: Optional[Sequence[str]] = None) -> Dict[str, Any]:
    valid = [
        (float(b), float(s), (study_ids[i] if study_ids else f"S{i}"))
        for i, (b, s) in enumerate(zip(estimates, ses))
        if b is not None and s is not None and np.isfinite(b) and np.isfinite(s) and s > 0
    ]
    if len(valid) < 2:
        if len(valid) == 1:
            b, s, _ = valid[0]
            return {"k": 1, "estimate": b, "se": s, "p_value": float(2 * stats.norm.sf(abs(b / s))), "i2": 0.0, "engine": "enter_core(k=1)"}
        return {"k": 0, "estimate": None, "se": None, "p_value": None, "i2": None}
    dc = DomainCone(list(Compartment)[0], list(Stage)[0], list(Polarity)[0], list(MolecularLayer)[0])
    te_list = [
        TypedEffect("mod", "EC", "RES", "EUR", "GRCh38", "SD", "A", "G", b, s, dc, n_samples=50, study_id=str(sid))
        for b, s, sid in valid
    ]
    res = pool_effects(te_list, model=PoolModel.RE_PM_HKSJ)
    val = getattr(res, "value", None)
    if val is not None and hasattr(val, "beta"):
        return {
            "k": int(val.k),
            "estimate": float(val.beta),
            "se": float(val.se),
            "ci_low": float(val.ci_95[0]),
            "ci_high": float(val.ci_95[1]),
            "p_value": _pv_to_float(val.pvalue),
            "i2": float(val.heterogeneity.i2),
            "tau2": float(val.heterogeneity.tau2),
            "engine": "enter_core.pool_effects(RE_PM_HKSJ)",
        }
    return {"k": len(valid), "estimate": None, "se": None, "p_value": None, "i2": None}


def ols_cr2(y: np.ndarray, X: np.ndarray, cluster_ids: Optional[Sequence[Any]] = None) -> Dict[str, Any]:
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X = y[mask], X[mask]
    if len(y) < X.shape[1] + 3:
        return {"n": int(len(y)), "beta": None, "se": None, "p_value": None}
    cl = np.arange(len(y)) if cluster_ids is None else np.asarray(cluster_ids)[mask]
    X_int = np.column_stack([np.ones(len(y)), X])
    try:
        res = donor_clustered_ols(y, X_int, cl)
        return {"n": int(len(y)), "beta": float(res.beta[1]), "se": float(res.se[1]), "p_value": float(res.p_value[1]), "engine": "enter_cell.donor_clustered_ols"}
    except Exception:
        coef, _, _, _ = np.linalg.lstsq(X_int, y, rcond=None)
        resid = y - X_int @ coef
        dof = max(len(y) - X_int.shape[1], 1)
        cov = (float(np.sum(resid ** 2)) / dof) * np.linalg.pinv(X_int.T @ X_int)
        se = float(math.sqrt(max(cov[1, 1], 1e-18)))
        p = float(2 * stats.t.sf(abs(coef[1] / se), dof))
        return {"n": int(len(y)), "beta": float(coef[1]), "se": se, "p_value": p, "engine": "ols"}


def paired_contrast_stats(diffs: np.ndarray, delta_tost: float = 0.35) -> Dict[str, Any]:
    d = np.asarray(diffs, dtype=float)
    d = d[np.isfinite(d)]
    n = len(d)
    if n < 3:
        return {"n_pairs": int(n), "mean_diff": None, "se": None, "p_t": None, "p_signflip": None, "tost_p": None, "equivalent_at_delta": None}
    mu = float(np.mean(d))
    sd = float(np.std(d, ddof=1))
    se = float(sd / math.sqrt(n)) if sd > 0 else 1e-9
    t_res = stats.ttest_1samp(d, 0.0)
    sf = exact_donor_signflip_test(d, alternative="two-sided")
    tost = tost_equivalence_test(d, lower_margin=-delta_tost, upper_margin=delta_tost)
    return {
        "n_pairs": int(n),
        "mean_diff": mu,
        "sd": sd,
        "se": se,
        "ci_low": float(mu - stats.t.ppf(0.975, n - 1) * se),
        "ci_high": float(mu + stats.t.ppf(0.975, n - 1) * se),
        "p_t": float(t_res.pvalue),
        "p_signflip": float(sf.p_value),
        "min_attainable_p": float(1.0 / (2 ** (n - 1))) if n <= 20 else 1e-4,
        "tost_p": float(tost.tost_p),
        "equivalent_at_delta": bool(tost.equivalent),
        "delta_tost": delta_tost,
        "engine": "cgr_enter(exact_donor_signflip_test + tost_equivalence_test)",
    }


def log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    arr = np.maximum(counts_df.values.astype(float), 0.0)
    lib = np.sum(arr, axis=0)
    lib = np.where(lib > 0, lib, 1.0)
    return pd.DataFrame(np.log2((arr / lib[None, :]) * 1e6 + 1.0), index=counts_df.index, columns=counts_df.columns)


def score_modules(log_df: pd.DataFrame, modules: Dict[str, List[str]] = MODULES_32) -> Tuple[pd.DataFrame, Dict[str, int]]:
    df_u = log_df.copy()
    df_u.index = pd.Index([str(g).upper().strip() for g in df_u.index])
    df_u = df_u[~df_u.index.duplicated(keep="first")]
    scores, cov = {}, {}
    for mname, genes in modules.items():
        present = [g.upper() for g in genes if g.upper() in df_u.index]
        cov[mname] = len(present)
        if len(present) >= 2:
            sub = df_u.loc[present].values.astype(float)
            mu = np.nanmean(sub, axis=1, keepdims=True)
            sd = np.nanstd(sub, axis=1, keepdims=True)
            sd = np.where(sd > 1e-8, sd, 1.0)
            scores[mname] = np.nanmean((sub - mu) / sd, axis=0)
        elif len(present) == 1:
            v = df_u.loc[present[0]].values.astype(float)
            sd = np.nanstd(v)
            scores[mname] = (v - np.nanmean(v)) / (sd if sd > 1e-8 else 1.0)
        else:
            scores[mname] = np.full(df_u.shape[1], np.nan)
    return pd.DataFrame(scores, index=df_u.columns), cov


def parse_series_matrix_meta(path: Path) -> pd.DataFrame:
    rows: Dict[str, List[str]] = {}
    char_idx = 0
    with gzip.open(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\n").split("\t")
                key = parts[0].replace("!Sample_", "")
                vals = [p.strip().strip('"') for p in parts[1:]]
                if key == "characteristics_ch1":
                    key = f"char_{char_idx}"
                    char_idx += 1
                rows[key] = vals
    if not rows:
        return pd.DataFrame()
    n = max(len(v) for v in rows.values())
    return pd.DataFrame({k: (v + [""] * (n - len(v))) for k, v in rows.items()})


# ---------------------------------------------------------------------------
# New 083G Profile-1 Data Loaders (Cached)
# ---------------------------------------------------------------------------

_GCACHE: Dict[str, Any] = {}


def load_ens_symbol_map(paths: Paths083G) -> Dict[str, str]:
    if "ens_map" in _GCACHE:
        return _GCACHE["ens_map"]
    df = pd.read_csv(
        paths.geo_cache_083f / "GSE133261_NR_norm.txt.gz",
        sep="\t",
        usecols=["ensembl_gene_id", "hgnc_symbol"],
        low_memory=False,
    )
    m = {}
    for _, r in df.iterrows():
        if pd.notna(r["ensembl_gene_id"]) and pd.notna(r["hgnc_symbol"]):
            ens = str(r["ensembl_gene_id"]).split(".")[0].strip()
            sym = str(r["hgnc_symbol"]).strip().upper()
            if ens and sym and sym != "NAN" and ens not in m:
                m[ens] = sym
    _GCACHE["ens_map"] = m
    return m


def load_gse310344(paths: Paths083G) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE310344 repeated human muscle disuse, recovery & 2nd atrophy (n=36, normalized CPM)."""
    if "gse310344" in _GCACHE:
        return _GCACHE["gse310344"]
    df = pd.read_csv(paths.geo_cache / "GSE310344_CPM.txt.gz", sep="\t", low_memory=False)
    sample_cols = [c for c in df.columns if c.startswith("GC-AS-10307-")]
    mat = df[sample_cols].copy()
    mat["__sym__"] = df["gene_name"].astype(str).str.upper().str.strip()
    mat = mat[~mat["__sym__"].isin(["", "NAN"])].groupby("__sym__").mean()
    # Already normalized CPM -> log2(CPM + 1) (do NOT re-apply library-size CPM)
    log_expr = pd.DataFrame(np.log2(np.maximum(mat.values.astype(float), 0.0) + 1.0), index=mat.index, columns=mat.columns)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE310344_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        t = str(r.get("title", "")).strip()
        sid = t.split(",")[0].strip()
        cond = str(r.get("char_1", "")).split(":", 1)[-1].strip()
        pid = str(r.get("char_2", "")).split(":", 1)[-1].strip()
        sex = str(r.get("char_3", "")).split(":", 1)[-1].strip()
        # Normalize condition label -> B, A1, R, A2
        cl = cond.lower()
        if "baseline" in cl:
            stage = "B"
        elif "repeated" in cl:
            stage = "A2"
        elif "recovery" in cl or "retrain" in cl:
            stage = "R"
        else:
            stage = "A1"
        rows.append({"sample_id": sid, "gsm": r.get("geo_accession", ""), "condition": cond, "stage": stage, "donor_id": pid, "sex": sex})
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _GCACHE["gse310344"] = (log_expr[common], meta.loc[common])
    return _GCACHE["gse310344"]


def load_gse174106(paths: Paths083G) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE174106 PROOF ~80-yr-old cohort (n=72) raw counts & clinical ALM variation."""
    if "gse174106" in _GCACHE:
        return _GCACHE["gse174106"]
    df = pd.read_csv(paths.geo_cache / "GSE174106_Bechet_Raw_Counts.txt.gz", sep="\t", low_memory=False)
    syms = [str(g).split("|")[0].upper().strip() for g in df["Gene"]]
    mat = df.drop(columns=["Gene"]).copy()
    # Strip |Group suffix from column headers to match series_matrix title
    mat.columns = [str(c).split("|")[0].strip() for c in mat.columns]
    mat["__sym__"] = syms
    mat = mat[~mat["__sym__"].isin(["", "NAN"])].groupby("__sym__").sum()
    log_expr = log2_cpm(mat)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE174106_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        sid = str(r.get("title", "")).strip()
        grp = str(r.get("char_0", "")).split(":", 1)[-1].strip()
        sex = str(r.get("char_1", "")).split(":", 1)[-1].strip().lower()
        age_s = str(r.get("char_2", "")).split(":", 1)[-1].strip()
        alm_cat = str(r.get("char_3", "")).split(":", 1)[-1].strip().lower()
        alm_var_s = str(r.get("char_4", "")).split(":", 1)[-1].strip()
        try:
            age = float(age_s)
        except Exception:
            age = np.nan
        try:
            alm_var = float(alm_var_s)
        except Exception:
            alm_var = np.nan
        rows.append({
            "sample_id": sid,
            "group": grp,
            "sex_m": 1.0 if sex == "male" else 0.0,
            "age": age,
            "alm_category": alm_cat,
            "alm_var_pct_yr": alm_var,
            "is_sarcopenic": 1.0 if "sarcopenic" in alm_cat else 0.0,
            "is_gain": 1.0 if "gain" in alm_cat else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _GCACHE["gse174106"] = (log_expr[common], meta.loc[common])
    return _GCACHE["gse174106"]


def load_gse226151(paths: Paths083G) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE226151 healthy aged (HA), presarcopenic (PS), and sarcopenic (SA) muscle (n=60)."""
    if "gse226151" in _GCACHE:
        return _GCACHE["gse226151"]
    df = pd.read_csv(paths.geo_cache / "GSE226151_counts.txt.gz", sep="\t", low_memory=False)
    df = df.dropna(subset=["Name"]).copy()
    df["Name"] = df["Name"].astype(str).str.upper().str.strip()
    df = df.set_index("Name").groupby(level=0).sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE226151_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        t = str(r.get("title", "")).strip()
        # "Skeletal muscle, HA 01" -> "HA_1"
        m = re.search(r"\b(HA|PS|SA|S)\s*0*(\d+)", t, re.I)
        sid = f"{m.group(1).upper()}_{int(m.group(2))}" if m else t
        sex = str(r.get("char_1", "")).split(":", 1)[-1].strip().lower()
        bmi_s = str(r.get("char_2", "")).split(":", 1)[-1].strip()
        ds = str(r.get("char_3", "")).split(":", 1)[-1].strip().lower()
        age_s = str(r.get("char_4", "")).split(":", 1)[-1].strip()
        ord_val = 0.0 if sid.startswith("HA_") else (1.0 if sid.startswith("PS_") else 2.0)
        rows.append({
            "sample_id": sid,
            "sex_m": 1.0 if sex == "male" else 0.0,
            "bmi": float(bmi_s) if re.match(r"^-?\d+(\.\d+)?$", bmi_s) else np.nan,
            "disease_state": ds,
            "age": float(age_s) if re.match(r"^-?\d+(\.\d+)?$", age_s) else np.nan,
            "ordinal_sarc": ord_val,
            "is_sarcopenia": 1.0 if ord_val == 2.0 else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _GCACHE["gse226151"] = (log_expr[common], meta.loc[common])
    return _GCACHE["gse226151"]


def load_gse330697(paths: Paths083G) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE330697 trained vs less-trained acute exercise muscle RNA-seq (n=93)."""
    if "gse330697" in _GCACHE:
        return _GCACHE["gse330697"]
    ens_map = load_ens_symbol_map(paths)
    df = pd.read_csv(paths.geo_cache / "GSE330697_counts.tsv.gz", sep="\t", index_col=0, low_memory=False)
    df["__sym__"] = [ens_map.get(str(g).split(".")[0], "") for g in df.index]
    df = df[df["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.geo_cache / "GSE330697_series_matrix.txt.gz")
    # Sample columns are Sample_01..Sample_93 aligned 1-to-1 with series_matrix order
    rows = []
    for i, (_, r) in enumerate(sm.iterrows()):
        sid = log_expr.columns[i] if i < len(log_expr.columns) else f"Sample_{i+1:02d}"
        t = str(r.get("title", "")).strip()
        m_id = re.search(r"ID\s+([A-Za-z0-9_-]+)", t)
        m_grp = re.search(r"Group\s+(\d+)", t)
        is_after = 1.0 if "after_exercise" in t.lower() or "post" in t.lower() else 0.0
        rows.append({
            "sample_id": sid,
            "gsm": r.get("geo_accession", ""),
            "title": t,
            "donor_id": m_id.group(1) if m_id else sid,
            "group_num": int(m_grp.group(1)) if m_grp else 0,
            "is_after_exercise": is_after,
            "is_trained_group": 1.0 if (m_grp and int(m_grp.group(1)) in (1, 2)) else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _GCACHE["gse330697"] = (log_expr[common], meta.loc[common])
    return _GCACHE["gse330697"]


def load_gse157988(paths: Paths083G) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE157988 human NMN RCT basal vs insulin-stimulated clamp RNA-seq (n=92, 23 donors)."""
    if "gse157988" in _GCACHE:
        return _GCACHE["gse157988"]
    df = pd.read_excel(paths.geo_cache / "GSE157988_NMN_counts.xlsx", sheet_name="all.gene_counts")
    df = df.dropna(subset=["Symbol"]).copy()
    df["Symbol"] = df["Symbol"].astype(str).str.upper().str.strip()
    df = df.set_index("Symbol").groupby(level=0).sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.drive_downloads / "GSE157988_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        sid = str(r.get("title", "")).strip()
        agent = str(r.get("char_0", "")).split(":", 1)[-1].strip()
        tp = str(r.get("char_1", "")).split(":", 1)[-1].strip()
        grp = str(r.get("char_2", "")).split(":", 1)[-1].strip()
        # Donor ID: e.g. NMN_11A_Basal_S91 -> NMN_11 (A=Before, C=After)
        m = re.match(r"^([A-Za-z]+_\d+)[A-Za-z]?_", sid)
        donor = m.group(1) if m else sid.split("_")[0]
        rows.append({
            "sample_id": sid,
            "donor_id": donor,
            "agent": agent,
            "is_nmn": 1.0 if "nmn" in agent.lower() else 0.0,
            "timepoint": tp,
            "is_after": 1.0 if "after" in tp.lower() else 0.0,
            "state": "Insulin" if "ins" in grp.lower() else "Basal",
            "is_insulin": 1.0 if "ins" in grp.lower() else 0.0,
        })
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _GCACHE["gse157988"] = (log_expr[common], meta.loc[common])
    return _GCACHE["gse157988"]


def load_gse111_cohort(paths: Paths083G, gse: str) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE111006 (Hertfordshire) or GSE111010 (Jamaica) sarcopenia cohort."""
    if gse in _GCACHE:
        return _GCACHE[gse]
    ens_map = load_ens_symbol_map(paths)
    tag = "hss" if gse == "GSE111006" else "jss"
    df = pd.read_csv(paths.geo_cache / f"{gse}_allSamplesCounts_htseqcov1_{tag}_forGEO.csv.gz", index_col=0, low_memory=False)
    df["__sym__"] = [ens_map.get(str(g).split(".")[0], "") for g in df.index]
    df = df[df["__sym__"] != ""].groupby("__sym__").sum()
    log_expr = log2_cpm(df)

    sm = parse_series_matrix_meta(paths.geo_cache / f"{gse}_series_matrix.txt.gz")
    rows = []
    for _, r in sm.iterrows():
        title = str(r.get("title", "")).split("[")[0].strip()
        sarc = str(r.get("char_1", "")).split(":")[-1].strip().lower()
        rows.append({"sample_id": title, "gsm": r.get("geo_accession", ""), "is_sarcopenia": 1.0 if sarc == "yes" else 0.0})
    meta = pd.DataFrame(rows).set_index("sample_id")
    common = [c for c in log_expr.columns if c in meta.index]
    _GCACHE[gse] = (log_expr[common], meta.loc[common])
    return _GCACHE[gse]
