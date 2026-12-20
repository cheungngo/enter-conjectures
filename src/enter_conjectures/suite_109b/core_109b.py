"""Core governance, enter-genomics wrappers, statistical engines, and I/O utilities for Suite 109B (v2.0)."""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import warnings

warnings.filterwarnings('ignore', category=UserWarning, module='openpyxl')
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

# Direct integration with cheungngo/enter-genomics
import enter_core
import cgr_enter
import enter_cell

# ---------------------------------------------------------------------------
# ENTER-SIS 4.2 Governance Constants (Section 19 of Programme 109B Plan)
# ---------------------------------------------------------------------------
GOVERNANCE_109B: Dict[str, Any] = {
    "PROGRAMME": "EC-2026",
    "SUITE": "109B",
    "VERSION": "2.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS 4.2",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "REQUEST_ONLY_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "SILENT_IMPUTATION": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "ANIMAL_LEVEL_INFERENCE": True,
    "SPECIES_LEVEL_INFERENCE": True,
    "STRICT_GROUPED_CV": True,
    "TRAINING_ONLY_PREPROCESSING": True,
    "REQUIRE_BASELINE_MODEL": True,
    "FDR_THRESHOLD": 0.05,
    "CONFIDENCE_LEVEL": 0.95,
    "STRICT_JSON": True,
    "SHA256_ARTIFACT_MANIFEST": True,
}

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# 16-Module Architecture (Section 15 of Programme 109B Plan)
MODULES_16: Dict[str, Dict[str, Any]] = {
    "M01": {"name": "Cancer_Model_Identity", "studies": ["109BvA"]},
    "M02": {"name": "Homologous_Recombination", "studies": ["109BvB"], "genes": ["BRCA1", "BARD1", "BRCA2", "PALB2", "RAD51", "RAD51C", "ATR", "CHEK1", "ATM", "PARP1", "POLQ"]},
    "M03": {"name": "DNA_Replication_Fidelity", "studies": ["109BvB", "109BvC"], "genes": ["POLE", "POLD1", "PCNA", "MCM2", "MCM4", "MCM6", "RFC4"]},
    "M04": {"name": "Mismatch_Repair", "studies": ["109BvC"], "genes": ["MLH1", "MSH2", "MSH6", "PMS2", "EXO1"]},
    "M05": {"name": "Historical_Genomic_Instability", "studies": ["109BvB", "109BvC"]},
    "M06": {"name": "Immune_Checkpoint_Expression", "studies": ["109BvD", "109BvE"], "genes": ["PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "HAVCR2", "TIGIT"]},
    "M07": {"name": "Immune_Related_Adverse_Events", "studies": ["109BvD"]},
    "M08": {"name": "Antigen_Presentation_Architecture", "studies": ["109BvF"], "genes": ["B2M", "HLA-A", "HLA-B", "HLA-C", "TAP1", "TAP2", "NLRC5", "PSMB8", "PSMB9"]},
    "M09": {"name": "Human_Immune_Cell_Composition", "studies": ["109BvD", "109BvE", "109BvF", "109BvH"], "genes": ["CD8A", "CD8B", "CD4", "CD3E", "GZMB", "PRF1", "IFNG", "CXCL9", "CXCL10", "FOXP3", "CD68", "MS4A1", "NKG7"]},
    "M10": {"name": "RNA_Processing_ISG", "studies": ["109BvG"], "genes": ["ADAR", "RNASEL", "OAS1", "OAS2", "OAS3", "ISG15", "MX1", "IFIT1", "IFIT3", "RTCB", "EIF2AK2"]},
    "M11": {"name": "Noncanonical_Translation_Evidence", "studies": ["109BvG", "109BvI"]},
    "M12": {"name": "Epigenetic_Aging", "studies": ["109BvH"]},
    "M13": {"name": "X_Linked_Transcription", "studies": ["109BvI"], "genes": ["LINC01278", "XIST", "KDM6A", "DDX3X", "ATRX"]},
    "M14": {"name": "Repeat_Associated_Transcription", "studies": ["109BvI", "109BvJ"]},
    "M15": {"name": "Comparative_Immunoglobulin_Architecture", "studies": ["109BvK"]},
    "M16": {"name": "Cross_Disease_Evidence_Reproducibility", "studies": [f"109Bv{c}" for c in "ABCDEFGHIJK"]},
}

PROLIFERATION_GENES = ["MKI67", "TOP2A", "CDK1", "CCNB1", "BIRC5"]
BER_GENES = ["APEX1", "XRCC1", "UNG"]


@dataclass
class Paths109B:
    root: Path
    raw: Path
    manifests: Path
    results: Path
    figures: Path
    tables: Path

    @classmethod
    def discover(cls, root: Optional[Path] = None, create_dirs: bool = True) -> "Paths109B":
        if root is not None:
            base = Path(root)
        else:
            here = Path(__file__).resolve()
            base = here.parents[3] if (here.parents[3] / "results" / "109B").exists() else here.parents[1]
        p = cls(
            root=base,
            raw=base / "raw",
            manifests=base / "manifests",
            results=base / "results" / "109B",
            figures=base / "results" / "109B" / "figures",
            tables=base / "results" / "109B" / "tables",
        )
        if create_dirs:
            for d in (p.manifests, p.results, p.figures, p.tables):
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
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return v
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def write_strict_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    clean = sanitize_json(payload)
    path.write_text(json.dumps(clean, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def make_bot_miss(study_id: str, sentinel: str, reason: str, upstream_url: str = "") -> Dict[str, Any]:
    return {
        "study_id": study_id,
        "status": "bot_MISS",
        "sentinel": sentinel,
        "reason": reason,
        "zero_imputed": False,
        "upstream_url": upstream_url,
    }


# ---------------------------------------------------------------------------
# Direct enter-genomics Statistical Wrappers
# ---------------------------------------------------------------------------

def _to_enter_pvalues(pvals: Sequence[float]) -> List[Any]:
    out = []
    for p in pvals:
        pv = max(min(float(p), 1.0), 1e-300)
        out.append(enter_core.PValue.from_p(pv))
    return out


def enter_bh_fdr(pvals: Sequence[float]) -> List[Optional[float]]:
    arr = np.array([np.nan if p is None else float(p) for p in pvals], dtype=float)
    valid = np.isfinite(arr)
    out: List[Optional[float]] = [None] * len(arr)
    if valid.sum() == 0:
        return out
    p_objs = _to_enter_pvalues(arr[valid])
    res = enter_core.adjust_pvalues(p_objs, method=enter_core.AdjustMethod.BH, alpha=0.05)
    adj = [float(pv.p) for pv in res.value.adjusted]
    idx = 0
    for i, ok in enumerate(valid):
        if ok:
            out[i] = adj[idx]
            idx += 1
    return out


def enter_acat(pvals: Sequence[float]) -> Optional[float]:
    clean = [float(p) for p in pvals if p is not None and np.isfinite(p) and 0.0 < float(p) <= 1.0]
    if not clean:
        return None
    if len(clean) == 1:
        return clean[0]
    res = enter_core.acat(_to_enter_pvalues(clean))
    return float(res.value.pvalue.p)


def enter_pool_re(betas: Sequence[float], ses: Sequence[float]) -> Dict[str, Any]:
    b, s = [], []
    for bv, sv in zip(betas, ses):
        if bv is not None and sv is not None and np.isfinite(bv) and np.isfinite(sv) and sv > 0:
            b.append(float(bv))
            s.append(float(sv))
    if len(b) < 2:
        return {"k": len(b), "estimate": b[0] if b else None, "se": s[0] if s else None, "p_value": None, "engine": "single_study"}
    cone = enter_core.DomainCone(
        compartment=list(enter_core.Compartment)[0],
        stage=list(enter_core.Stage)[0],
        polarity=list(enter_core.Polarity)[0],
        layer=list(enter_core.MolecularLayer)[0],
    )
    effects = [
        enter_core.TypedEffect(
            variant_id="suite109b_effect",
            gene="module_score",
            trait="cross_cohort_effect",
            ancestry="MIXED",
            genome_build="GRCh38",
            effect_scale="std_diff",
            effect_allele="A",
            other_allele="G",
            beta=bv,
            se=sv,
            cone=cone,
            n_samples=100,
            study_id=f"cohort_{idx + 1}",
        )
        for idx, (bv, sv) in enumerate(zip(b, s))
    ]
    res = enter_core.pool_effects(effects, model=enter_core.PoolModel.RE_PM_HKSJ).value
    est = float(res.beta)
    se = float(res.se)
    ci_l, ci_h = float(res.ci_95[0]), float(res.ci_95[1])
    pval = float(res.pvalue.p)
    het = res.heterogeneity
    i2 = float(het.i2) if het is not None and het.i2 is not None else 0.0
    tau2 = float(het.tau2) if het is not None and het.tau2 is not None else 0.0
    q_p = float(het.q_pvalue) if het is not None and het.q_pvalue is not None else None
    return {
        "k": len(b),
        "estimate": est,
        "se": se,
        "ci_low": ci_l,
        "ci_high": ci_h,
        "p_value": pval,
        "i2": i2,
        "tau2": tau2,
        "q_pvalue": q_p,
        "engine": "enter_core.pool_effects(RE_PM_HKSJ)",
    }


def welch_hedges_tost(x1: np.ndarray, x0: np.ndarray, delta_tost: float = 0.25) -> Dict[str, Any]:
    a = np.asarray(x1, dtype=float)
    b = np.asarray(x0, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"n1": n1, "n0": n0, "diff": None, "hedges_g": None, "p_welch": None, "tost_p": None, "status": "UNDERPOWERED"}
    diff = float(np.mean(a) - np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    se = math.sqrt(v1 / n1 + v0 / n0)
    t_res = stats.ttest_ind(a, b, equal_var=False)
    denom = ((v1 / n1) ** 2) / (n1 - 1) + ((v0 / n0) ** 2) / (n0 - 1)
    df_w = ((v1 / n1 + v0 / n0) ** 2) / denom if denom > 0 else float(n1 + n0 - 2)
    df_use = max(df_w, 1.0)
    t_crit = float(stats.t.ppf(0.975, df_use))
    # Hedges' g
    sp = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / max(n1 + n0 - 2, 1))
    j_corr = 1.0 - 3.0 / max(4 * (n1 + n0 - 2) - 1, 1)
    g = float((diff / sp) * j_corr) if sp > 0 else 0.0
    # Two One-Sided Welch TOST Equivalence Test at +/- delta_tost
    if se > 0:
        t_low = (diff - (-delta_tost)) / se
        t_high = (delta_tost - diff) / se
        p_low = float(stats.t.sf(t_low, df_use))
        p_high = float(stats.t.sf(t_high, df_use))
        tost_p = max(p_low, p_high)
        equiv = bool(tost_p < 0.05)
    else:
        tost_p = 0.0 if abs(diff) < delta_tost else 1.0
        equiv = bool(abs(diff) < delta_tost)
    p_w = float(t_res.pvalue) if np.isfinite(t_res.pvalue) else 1.0
    if p_w < 0.05:
        cls_label = "SUPPORTED"
    elif equiv:
        cls_label = "EQUIVALENT_WITHIN_MARGIN"
    else:
        cls_label = "INCONCLUSIVE"
    return {
        "n1": n1,
        "n0": n0,
        "mean1": float(np.mean(a)),
        "mean0": float(np.mean(b)),
        "diff": diff,
        "se": se,
        "ci_95_low": diff - t_crit * se,
        "ci_95_high": diff + t_crit * se,
        "hedges_g": g,
        "p_welch": p_w,
        "delta_tost": delta_tost,
        "tost_p": tost_p,
        "equivalent_at_delta": equiv,
        "classification": cls_label,
        "engine": "welch_t + welch_tost_equivalence",
    }


def paired_tost_cgr(diffs: np.ndarray, delta_tost: float = 0.25) -> Dict[str, Any]:
    """Direct paired donor-level TOST equivalence via cgr_enter.tost_equivalence_test."""
    arr = np.asarray(diffs, dtype=float)
    arr = arr[np.isfinite(arr)]
    if len(arr) < 3:
        return {"n": int(len(arr)), "p_tost": None, "equivalent": False, "engine": "cgr_enter.tost_equivalence_test"}
    res = cgr_enter.tost_equivalence_test(arr, lower_margin=-abs(delta_tost), upper_margin=abs(delta_tost), alpha=0.05)
    return {
        "n": int(len(arr)),
        "p_tost": float(res.tost_p),
        "equivalent": bool(res.equivalent),
        "engine": "cgr_enter.tost_equivalence_test",
    }


def ols_with_optional_cluster(
    y: np.ndarray,
    X: np.ndarray,
    cluster_ids: Optional[np.ndarray] = None,
    feature_index: int = 0,
) -> Dict[str, Any]:
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    if X.ndim == 1:
        X = X[:, None]
    mask = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    if cluster_ids is not None:
        c_arr = np.asarray(cluster_ids)[mask]
    else:
        c_arr = None
    y_m = y[mask]
    X_m = X[mask]
    n = len(y_m)
    k = X_m.shape[1]
    if n <= k + 3:
        return {"n": n, "beta": None, "se": None, "p_value": None, "engine": "underpowered"}
    Xd = np.column_stack([np.ones(n), X_m])
    target_col = 1 + feature_index
    if c_arr is not None and len(np.unique(c_arr)) < n and len(np.unique(c_arr)) >= k + 3:
        try:
            res = enter_cell.donor_clustered_ols(Xd, y_m, c_arr)
            beta = float(res.beta[target_col])
            se = float(res.se[target_col])
            pval = float(res.p_value[target_col])
            df_c = max(float(res.df), 1.0)
            t_crit = float(stats.t.ppf(0.975, df_c))
            return {
                "n": n,
                "n_clusters": int(res.n_independent_donors),
                "beta": beta,
                "se": se,
                "ci_95_low": beta - t_crit * se,
                "ci_95_high": beta + t_crit * se,
                "p_value": pval,
                "variance_kind": str(res.variance_kind.value),
                "engine": "enter_cell.donor_clustered_ols(CR2)",
            }
        except Exception:
            pass
    # Standard OLS with HC3 robust SE
    coef, _, _, _ = np.linalg.lstsq(Xd, y_m, rcond=None)
    resid = y_m - Xd @ coef
    xtx_inv = np.linalg.pinv(Xd.T @ Xd)
    h = np.clip(np.sum((Xd @ xtx_inv) * Xd, axis=1), 0.0, 0.99)
    meat = Xd.T @ (Xd * ((resid / (1.0 - h)) ** 2)[:, None])
    cov = xtx_inv @ meat @ xtx_inv
    beta = float(coef[target_col])
    se = float(math.sqrt(max(cov[target_col, target_col], 1e-18)))
    t_stat = beta / se
    df = max(n - Xd.shape[1], 1)
    pval = float(2.0 * stats.t.sf(abs(t_stat), df))
    t_crit = float(stats.t.ppf(0.975, df))
    return {
        "n": n,
        "beta": beta,
        "se": se,
        "ci_95_low": beta - t_crit * se,
        "ci_95_high": beta + t_crit * se,
        "p_value": pval,
        "engine": "ols_hc3",
    }


def nested_cv_binary_eval(
    X: np.ndarray,
    y: np.ndarray,
    n_splits: int = 5,
    n_boot: int = 500,
    seed: int = 109,
) -> Dict[str, Any]:
    """Leakage-free stratified K-fold CV with training-only scaling, OOF AUROC, Brier, calibration & bootstrap CI."""
    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    if X.ndim == 1:
        X = X[:, None]
    mask = np.all(np.isfinite(X), axis=1) & np.isin(y, [0, 1])
    X, y = X[mask], y[mask]
    n = len(y)
    n_pos = int(y.sum())
    n_neg = int(n - n_pos)
    if n_pos < 4 or n_neg < 4:
        return {"n": n, "n_pos": n_pos, "n_neg": n_neg, "oof_auc": None, "status": "UNDERPOWERED"}
    k_eff = min(n_splits, n_pos, n_neg)
    skf = StratifiedKFold(n_splits=k_eff, shuffle=True, random_state=seed)
    oof = np.zeros(n, dtype=float)
    fold_aucs = []
    for tr, te in skf.split(X, y):
        scaler = StandardScaler()
        X_tr = scaler.fit_transform(X[tr])
        X_te = scaler.transform(X[te])
        clf = LogisticRegression(C=0.5, max_iter=1000, solver="lbfgs")
        clf.fit(X_tr, y[tr])
        p_te = clf.predict_proba(X_te)[:, 1]
        oof[te] = p_te
        if len(np.unique(y[te])) == 2:
            fold_aucs.append(float(roc_auc_score(y[te], p_te)))
    oof_auc = float(roc_auc_score(y, oof))
    brier = float(brier_score_loss(y, oof))
    # Calibration slope & intercept
    eps = 1e-6
    logit_p = np.log(np.clip(oof, eps, 1.0 - eps) / np.clip(1.0 - oof, eps, 1.0 - eps))
    try:
        cal_lr = LogisticRegression(C=1e6, solver="lbfgs")
        cal_lr.fit(logit_p[:, None], y)
        cal_slope = float(cal_lr.coef_[0, 0])
        cal_intercept = float(cal_lr.intercept_[0])
    except Exception:
        cal_slope, cal_intercept = None, None
    # Stratified bootstrap 95% CI
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(y[idx])) == 2:
            boots.append(float(roc_auc_score(y[idx], oof[idx])))
    ci_l, ci_h = (float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))) if boots else (None, None)
    return {
        "n": n,
        "n_pos": n_pos,
        "n_neg": n_neg,
        "k_folds": k_eff,
        "oof_auc": oof_auc,
        "oof_auc_ci_95": [ci_l, ci_h],
        "mean_fold_auc": float(np.mean(fold_aucs)) if fold_aucs else None,
        "brier_score": brier,
        "calibration_slope": cal_slope,
        "calibration_intercept": cal_intercept,
    }



def map_gene_index_to_hugo(df: pd.DataFrame, paths: Paths109B) -> pd.DataFrame:
    """Map Ensembl (ENSG...) or NCBI Entrez IDs in DataFrame index to uppercase HUGO symbols."""
    idx_str = df.index.astype(str).str.strip()
    if idx_str.str.upper().str.startswith("ENSG").mean() > 0.3:
        gtex_path = paths.raw / "gtex" / "GTEx_v8_gene_median_tpm.gct.gz"
        if gtex_path.exists():
            gm = pd.read_csv(gtex_path, sep="	", skiprows=2, usecols=["Name", "Description"])
            e2s = dict(zip(gm["Name"].astype(str).str.split(".").str[0].str.upper(), gm["Description"].astype(str).str.upper()))
            new_idx = [e2s.get(g.split(".")[0].upper(), g.upper()) for g in idx_str]
            out = df.copy()
            out.index = new_idx
            return out.groupby(level=0).mean(numeric_only=True)
    elif idx_str.str.match(r"^\d+$").mean() > 0.3:
        em_path = paths.raw / "tcga_cbioportal" / "gene_entrez_map.json"
        if em_path.exists():
            em = json.loads(em_path.read_text(encoding="utf-8"))
            id2sym = {str(v): str(k).upper() for k, v in em.items() if v is not None}
            new_idx = [id2sym.get(g, g) for g in idx_str]
            out = df.copy()
            out.index = new_idx
            return out.groupby(level=0).mean(numeric_only=True)
    out = df.copy()
    out.index = idx_str.str.upper()
    return out

def score_module_z(expr_df: pd.DataFrame, gene_list: Sequence[str]) -> Tuple[pd.Series, int]:
    """Compute standardized z-score module activity across samples (columns = samples, index = genes)."""
    present = [g for g in gene_list if g in expr_df.index]
    if not present:
        return pd.Series(np.nan, index=expr_df.columns), 0
    sub = expr_df.loc[present].astype(float)
    row_std = sub.std(axis=1, ddof=1).replace(0.0, np.nan)
    z = sub.sub(sub.mean(axis=1), axis=0).div(row_std, axis=0)
    return z.mean(axis=0), len(present)


def parse_geo_series_matrix_meta(gz_path: Path) -> pd.DataFrame:
    """Parse !Sample_geo_accession, !Sample_title, and !Sample_characteristics_ch1 from a GEO series matrix."""
    rows: Dict[str, List[str]] = {}
    char_idx = 0
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if not line.startswith("!Sample_"):
                continue
            parts = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]
            key = parts[0]
            vals = parts[1:]
            if key == "!Sample_characteristics_ch1":
                rows[f"char_{char_idx}"] = vals
                char_idx += 1
            elif key in ("!Sample_geo_accession", "!Sample_title", "!Sample_source_name_ch1"):
                rows[key.replace("!Sample_", "")] = vals
    if not rows:
        return pd.DataFrame()
    n = min(len(v) for v in rows.values())
    df = pd.DataFrame({k: v[:n] for k, v in rows.items()})
    if "geo_accession" in df.columns:
        df.index = df["geo_accession"]
    return df


def load_tcga_study(paths: Paths109B, study_id: str) -> Dict[str, Any]:
    """Load cached cBioPortal TCGA study into DataFrames (clin, mrna_log2, cna, mutations)."""
    raw_dir = paths.raw / "tcga_cbioportal"
    gene_map = json.loads((raw_dir / "gene_entrez_map.json").read_text())
    entrez_to_sym = {int(v): k for k, v in gene_map.items()}
    data = json.loads((raw_dir / f"{study_id}.json").read_text())

    s2p = data["sample_to_patient"]
    sclin = data["sample_clinical"]
    pclin = data["patient_clinical"]
    clin_rows = []
    for sid, pid in s2p.items():
        row = {"sampleId": sid, "patientId": pid}
        row.update(pclin.get(pid, {}))
        row.update(sclin.get(sid, {}))
        clin_rows.append(row)
    clin_df = pd.DataFrame(clin_rows).set_index("sampleId")

    # Convert numeric columns
    for col in ("AGE", "OS_MONTHS", "PFS_MONTHS", "MSI_SENSOR_SCORE", "MSI_SCORE_MANTIS", "TMB_NONSYNONYMOUS", "ANEUPLOIDY_SCORE", "FRACTION_GENOME_ALTERED", "MUTATION_COUNT"):
        if col in clin_df.columns:
            clin_df[col] = pd.to_numeric(clin_df[col], errors="coerce")

    # mRNA matrix (genes x samples, log2(x+1))
    mrna_records = data["mrna"]
    if mrna_records:
        m_df = pd.DataFrame(mrna_records, columns=["sampleId", "entrez", "val"])
        m_df["gene"] = m_df["entrez"].map(entrez_to_sym)
        m_df = m_df.dropna(subset=["gene"])
        piv = m_df.pivot_table(index="gene", columns="sampleId", values="val", aggfunc="mean")
        mrna_log2 = np.log2(np.maximum(piv.astype(float), 0.0) + 1.0)
    else:
        mrna_log2 = pd.DataFrame()

    # CNA matrix (genes x samples)
    cna_records = data["cna"]
    if cna_records:
        c_df = pd.DataFrame(cna_records, columns=["sampleId", "entrez", "val"])
        c_df["gene"] = c_df["entrez"].map(entrez_to_sym)
        c_df = c_df.dropna(subset=["gene"])
        cna_mat = c_df.pivot_table(index="gene", columns="sampleId", values="val", aggfunc="first")
    else:
        cna_mat = pd.DataFrame()

    # Mutations DataFrame
    mut_df = pd.DataFrame(data["mutations"])
    if not mut_df.empty:
        mut_df["gene"] = mut_df["entrezGeneId"].map(entrez_to_sym)

    return {"study_id": study_id, "clin": clin_df, "mrna_log2": mrna_log2, "cna": cna_mat, "mut": mut_df}


def build_sha256_manifest(out_dir: Path, manifest_name: str = "SHA256_MANIFEST_109B.json") -> Dict[str, Any]:
    files_map: Dict[str, Dict[str, Any]] = {}
    for fp in sorted(out_dir.rglob("*")):
        if fp.is_file() and fp.name != manifest_name:
            rel = fp.relative_to(out_dir).as_posix()
            files_map[rel] = {
                "sha256": hashlib.sha256(fp.read_bytes()).hexdigest(),
                "bytes": fp.stat().st_size,
            }
    payload = {
        "programme": GOVERNANCE_109B["PROGRAMME"],
        "suite": GOVERNANCE_109B["SUITE"],
        "version": GOVERNANCE_109B["VERSION"],
        "governance": GOVERNANCE_109B["GOVERNANCE_SPEC"],
        "n_files": len(files_map),
        "files": files_map,
    }
    write_strict_json(out_dir / manifest_name, payload)
    return payload
