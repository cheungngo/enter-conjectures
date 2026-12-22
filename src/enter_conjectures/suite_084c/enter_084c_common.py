#!/usr/bin/env python3
"""
Programme 084C — Shared Governance, Module Registry & Statistical Engine (ENTER-SIS 4.4, v2.0.0)
Imports directly from cheungngo/enter-genomics.
"""
from __future__ import annotations

import os
import sys
import json
import math
import time
import hashlib
import warnings
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple, Any

import numpy as np
import pandas as pd
from scipy import stats

# Attach cheungngo/enter-genomics packages
_ENTER_ENV = os.environ.get("EC2026_ENTER_GENOMICS_DIR", "")
ENTER_REPO = Path(_ENTER_ENV) if _ENTER_ENV else Path(".") / "_enter_genomics_absent"
if ENTER_REPO.exists():
    for pkg_dir in sorted((ENTER_REPO / "packages").glob("*")):
        for cand in [pkg_dir / "src", pkg_dir]:
            if cand.exists() and str(cand) not in sys.path:
                sys.path.insert(0, str(cand))

import enter_core
import enter_coloc
import enter_twas
import enter_ldsc
import enter_magma
import enter_cell
import enter_spatial
import enter_mr
import cgr_enter

# ==============================================================================
# ENTER-SIS 4.4 Governance Contract Constants
# ==============================================================================
PROGRAMME_ID = "084C"
PROGRAMME_VERSION = "2.0.0"
GOVERNANCE_VERSION = "ENTER-SIS-4.4"

PUBLIC_DATA_ONLY = True
ALLOW_CONTROLLED_ACCESS = False
ALLOW_PRIVATE_DATASETS = False
ALLOW_APPLICATION_REQUIRED_DATA = False
ALLOW_UNVERIFIED_LOCAL_INPUTS = False

BAR_INCREMENT = 0
BH_FDR_ALPHA = 0.05
CONFIDENCE_LEVEL = 0.95
N_PERMUTATIONS = 10_000
N_BOOTSTRAPS = 2_000
CV_OUTER_FOLDS = 5
CV_INNER_FOLDS = 5

REQUIRE_DONOR_LEVEL_INFERENCE = True
REQUIRE_LEAKAGE_FREE_CV = True
REQUIRE_NEGATIVE_CONTROLS = True
REQUIRE_DATASET_PROVENANCE = True
REQUIRE_SHA256_MANIFEST = True
REQUIRE_MECHANISTIC_CEILINGS = True

RANDOM_SEED = 8403

_REPO_ROOT = Path(__file__).resolve().parents[3]
BASE_DIR = Path(os.environ.get("EC2026_084C_ROOT", str(_REPO_ROOT / "results" / "084C")))
CACHE_TWAS = BASE_DIR / "cache/twas"
CACHE_PUBLIC = BASE_DIR / "cache/public"
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = BASE_DIR / "figures"

# ==============================================================================
# Typed Missingness Witness (bot_MISS != 0.0)
# ==============================================================================
VALID_BOT_MISS_CODES = {
    "PUBLIC_DOWNLOAD_NOT_AVAILABLE",
    "CONTROLLED_ACCESS_REQUIRED",
    "DATASET_LICENSE_UNRESOLVED",
    "ANCESTRY_METADATA_UNVERIFIED",
    "SUBTYPE_NOT_AVAILABLE",
    "INSUFFICIENT_INDEPENDENT_DONORS",
    "INSUFFICIENT_EVENT_COUNT",
    "NO_MATCHED_PROTEOMIC_LAYER",
    "NO_DIRECT_METABOLITE_MEASUREMENT",
    "NO_SPLICE_JUNCTION_DATA",
    "NONIDENTIFIABLE_CONFOUNDED_DESIGN",
    "NO_INDEPENDENT_REPLICATION",
    "LD_REFERENCE_MISMATCH",
    "DRUG_IDENTITY_UNRESOLVED",
}


class BotMissWitness:
    """Typed missingness sentinel strictly distinct from 0.0, False, and None."""

    def __init__(self, code: str, study_id: str, context: str, detail: str):
        if code not in VALID_BOT_MISS_CODES:
            raise ValueError(f"Unknown bot_MISS code: {code}")
        self.code = code
        self.study_id = study_id
        self.context = context
        self.detail = detail
        self.token = f"bot_MISS[{code}]"

    def __eq__(self, other: object) -> bool:
        if isinstance(other, (int, float, bool)) or other is None:
            return False
        if isinstance(other, BotMissWitness):
            return self.code == other.code and self.study_id == other.study_id
        return self.token == other

    def __bool__(self) -> bool:
        return False

    def __repr__(self) -> str:
        return self.token

    def to_dict(self) -> Dict[str, str]:
        return {
            "study_id": self.study_id,
            "bot_miss_token": self.token,
            "code": self.code,
            "context": self.context,
            "detail": self.detail,
        }


# ==============================================================================
# Fixed 24-Module Biological Backbone (M01-M24)
# ==============================================================================
MODULES_24: Dict[str, Dict[str, Any]] = {
    "M01": {
        "name": "NAD+ salvage and synthesis",
        "domain": "Metabolism_NAD",
        "genes": ["NAMPT", "NAPRT", "NMNAT1", "NMNAT2", "NMNAT3", "NADSYN1", "QPRT", "NMRK1", "NMRK2", "NNMT"],
    },
    "M02": {
        "name": "Sirtuins and deacylation",
        "domain": "Metabolism_NAD",
        "genes": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    },
    "M03": {
        "name": "NAD+ consumption and PARP",
        "domain": "Metabolism_NAD",
        "genes": ["PARP1", "PARP2", "PARP3", "CD38", "BST1", "SARM1", "ART1", "TIPARP"],
    },
    "M04": {
        "name": "Mitochondrial OXPHOS",
        "domain": "Mitochondria",
        "genes": ["NDUFS1", "NDUFS2", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "ATP5MC1", "CYC1"],
    },
    "M05": {
        "name": "Mitochondrial RNA maintenance",
        "domain": "Mitochondria",
        "genes": ["TFAM", "POLRMT", "LRPPRC", "GRSF1", "TFB2M", "TWNK", "POLG", "MTIF2", "MRPL12", "MRPS12"],
    },
    "M06": {
        "name": "Glutamine and glutamate metabolism",
        "domain": "Metabolism_AminoAcid",
        "genes": ["GLS", "GLS2", "GLUL", "GLUD1", "SLC1A5", "SLC38A1", "SLC38A2", "GOT1", "GOT2", "GPT2"],
    },
    "M07": {
        "name": "Redox and glutathione",
        "domain": "Redox",
        "genes": ["GCLC", "GCLM", "GSR", "GPX4", "GPX1", "SLC7A11", "TXN", "TXNRD1", "SOD2", "NFE2L2", "NQO1"],
    },
    "M08": {
        "name": "Anti-apoptotic signalling",
        "domain": "Apoptosis",
        "genes": ["BCL2", "BCL2L1", "MCL1", "BCL2A1", "BCL2L2", "BIRC5", "XIAP", "BIRC2"],
    },
    "M09": {
        "name": "Pro-apoptotic signalling",
        "domain": "Apoptosis",
        "genes": ["BAX", "BAK1", "BAD", "BBC3", "PMAIP1", "BID", "BCL2L11", "BOK", "CASP3", "CASP9"],
    },
    "M10": {
        "name": "Cellular senescence",
        "domain": "Ageing_CellState",
        "genes": ["CDKN1A", "CDKN2A", "CDKN2B", "RB1", "GLB1", "TP53BP1", "LMNB1", "SERPINE1", "IGFBP7", "BTG2"],
    },
    "M11": {
        "name": "SASP and inflammatory signalling",
        "domain": "Ageing_CellState",
        "genes": ["IL6", "CXCL8", "CCL2", "MMP3", "MMP1", "IL1B", "IL1A", "TNF", "CXCL1", "ICAM1", "NFKB1"],
    },
    "M12": {
        "name": "Quiescence and cell-cycle arrest",
        "domain": "Ageing_CellState",
        "genes": ["CDKN1B", "CDKN1C", "FOXO3", "FOXO1", "RBL2", "BTG1", "GAS1", "MXI1", "KLF4"],
    },
    "M13": {
        "name": "Polyamine and hypusination",
        "domain": "Maintenance",
        "genes": ["ODC1", "SRM", "SMS", "DHPS", "DOHH", "EIF5A", "EIF5A2", "AMD1", "SAT1", "SMOX", "PAOX"],
    },
    "M14": {
        "name": "Autophagy and lysosomal maintenance",
        "domain": "Maintenance",
        "genes": ["BECN1", "ATG5", "ATG7", "MAP1LC3B", "SQSTM1", "ULK1", "LAMP1", "LAMP2", "TFEB", "CTSD"],
    },
    "M15": {
        "name": "Homologous recombination",
        "domain": "Genome_Stability",
        "genes": ["BRCA1", "BRCA2", "BARD1", "PALB2", "RAD51", "RAD51C", "RAD51D", "BRIP1", "XRCC2", "XRCC3"],
    },
    "M16": {
        "name": "Base excision and mismatch repair",
        "domain": "Genome_Stability",
        "genes": ["OGG1", "APEX1", "XRCC1", "MSH2", "MSH6", "MLH1", "PMS2", "UNG", "MUTYH", "LIG3"],
    },
    "M17": {
        "name": "Replication fidelity and helicases",
        "domain": "Genome_Stability",
        "genes": ["POLE", "POLD1", "BLM", "WRN", "RECQL", "RECQL4", "FEN1", "PCNA", "MCM2", "MCM6"],
    },
    "M18": {
        "name": "DNA damage response",
        "domain": "Genome_Stability",
        "genes": ["ATM", "ATR", "CHEK1", "CHEK2", "TP53", "MDC1", "H2AX", "MRE11", "RAD50", "NBN"],
    },
    "M19": {
        "name": "Telomere maintenance",
        "domain": "Genome_Stability",
        "genes": ["TERT", "TERC", "POT1", "TERF1", "TERF2", "TINF2", "ACD", "TERF2IP", "DKC1", "RTEL1"],
    },
    "M20": {
        "name": "CCT/TRiC proteostasis",
        "domain": "Proteostasis",
        "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    },
    "M21": {
        "name": "Calcium and ER homeostasis",
        "domain": "Proteostasis",
        "genes": ["ATP2A2", "ATP2A3", "ITPR1", "ITPR2", "ITPR3", "ORAI1", "STIM1", "CANX", "CALR", "HSPA5", "MCU"],
    },
    "M22": {
        "name": "Immune checkpoints",
        "domain": "Immune",
        "genes": ["CD274", "PDCD1", "CTLA4", "LAG3", "TIGIT", "HAVCR2", "PDCD1LG2", "IDO1", "CD8A", "GZMB", "IFNG"],
    },
    "M23": {
        "name": "Hypoxia and metabolic adaptation",
        "domain": "Microenvironment",
        "genes": ["HIF1A", "CA9", "VEGFA", "LDHA", "SLC2A1", "PGK1", "ENO1", "BNIP3", "PDK1", "P4HA1"],
    },
    "M24": {
        "name": "Neuroendocrine and CGR-linked signalling",
        "domain": "Neuroendocrine_CGR",
        "genes": ["ESR1", "PGR", "FOXA1", "GATA3", "NR3C1", "MAPK3", "SLC25A3", "AMT", "MAP1A", "GRIN1", "GRIN2A", "SIGMAR1"],
    },
}


def load_mitocarta_pathways() -> Dict[str, List[str]]:
    """Parse Broad MitoCarta 3.0 GMX file into pathway -> gene list."""
    p = CACHE_PUBLIC / "annot/Human.MitoPathways3.0.gmx"
    if not p.exists():
        return {}
    df = pd.read_csv(p, sep="\t", low_memory=False)
    out = {}
    for col in df.columns:
        genes = [str(g).strip() for g in df[col].iloc[1:].dropna().tolist() if str(g).strip()]
        if genes:
            out[col.strip()] = genes
    return out


# ==============================================================================
# Statistical Primitives (Wrapping enter_core & cgr_enter)
# ==============================================================================
def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs safely."""
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    mask = np.isfinite(p)
    if mask.sum() == 0:
        return q
    pm = p[mask]
    n = len(pm)
    order = np.argsort(pm)
    ranked = pm[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = ranked[i] * n / (i + 1)
        prev = min(prev, val)
        adj[i] = min(1.0, prev)
    res = np.empty(n, dtype=float)
    res[order] = adj
    q[mask] = res
    return q


def pool_pm_hksj(effects: List[float], ses: List[float]) -> Dict[str, Any]:
    """Paule-Mandel + HKSJ random-effects meta-analysis via enter_core or exact fallback."""
    eff = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    mask = np.isfinite(eff) & np.isfinite(se) & (se > 0)
    eff, se = eff[mask], se[mask]
    k = len(eff)
    if k == 0:
        return {"k": 0, "pooled": np.nan, "se": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p": np.nan, "i2": np.nan, "tau2": np.nan}
    if k == 1:
        z = eff[0] / se[0]
        p = float(2 * stats.norm.sf(abs(z)))
        return {"k": 1, "pooled": float(eff[0]), "se": float(se[0]), "ci_low": float(eff[0] - 1.96 * se[0]), "ci_high": float(eff[0] + 1.96 * se[0]), "p": p, "i2": 0.0, "tau2": 0.0}
    # Try enter_core.pool_effects first
    try:
        if hasattr(enter_core, "pool_effects"):
            res = enter_core.pool_effects(eff, se, method="RE_PM_HKSJ")
            if isinstance(res, dict) and "pooled" in res:
                return res
    except Exception:
        pass
    # Exact Paule-Mandel tau^2 + Hartung-Knapp-Sidik-Jonkman (HKSJ)
    v = se ** 2
    w_fe = 1.0 / v
    mu_fe = np.sum(w_fe * eff) / np.sum(w_fe)
    Q = float(np.sum(w_fe * (eff - mu_fe) ** 2))
    df = k - 1
    i2 = max(0.0, (Q - df) / Q) * 100.0 if Q > 0 else 0.0
    # Paule-Mandel iteration
    tau2 = 0.0
    if Q > df:
        lo, hi = 0.0, float(np.var(eff, ddof=1) * 10 + 1e-6)
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            w = 1.0 / (v + mid)
            mu = np.sum(w * eff) / np.sum(w)
            q_mid = float(np.sum(w * (eff - mu) ** 2))
            if q_mid > df:
                lo = mid
            else:
                hi = mid
        tau2 = 0.5 * (lo + hi)
    w = 1.0 / (v + tau2)
    mu = float(np.sum(w * eff) / np.sum(w))
    q_re = float(np.sum(w * (eff - mu) ** 2))
    hksj_scale = max(1.0, q_re / df)
    se_re = math.sqrt(hksj_scale / float(np.sum(w)))
    t_stat = mu / se_re if se_re > 0 else 0.0
    p_val = float(2 * stats.t.sf(abs(t_stat), df=df))
    t_crit = float(stats.t.ppf(0.975, df=df))
    return {
        "k": int(k),
        "pooled": mu,
        "se": se_re,
        "ci_low": mu - t_crit * se_re,
        "ci_high": mu + t_crit * se_re,
        "p": p_val,
        "i2": float(i2),
        "tau2": float(tau2),
    }


def covariance_adjusted_z(z_mat: np.ndarray, gene_indices: np.ndarray) -> Tuple[float, float, float]:
    """
    Compute tissue-covariance-adjusted meta-Z (Z_c) vs naive unweighted Stouffer Z.
    z_mat: (n_genes, n_tissues) matrix of S-PrediXcan Z-scores.
    Returns: (z_cov_adjusted, z_naive_stouffer, mean_tissue_corr)
    """
    # Estimate empirical tissue-tissue correlation matrix across all genes
    valid_all = np.isfinite(z_mat).all(axis=1)
    R = np.corrcoef(z_mat[valid_all], rowvar=False)
    R = np.nan_to_num(R, nan=0.0)
    np.fill_diagonal(R, 1.0)
    n_t = R.shape[0]
    off_diag = R[~np.eye(n_t, dtype=bool)]
    mean_r = float(np.mean(off_diag)) if len(off_diag) > 0 else 0.0

    # Per-gene covariance-adjusted Z across tissues: sum(Z_t) / sqrt(1^T R 1)
    sub = z_mat[gene_indices]
    gene_z_cov = []
    gene_z_naive = []
    for row in sub:
        m = np.isfinite(row)
        if m.sum() == 0:
            continue
        r_sub = R[np.ix_(m, m)]
        denom_cov = math.sqrt(max(float(np.sum(r_sub)), 1e-6))
        denom_naive = math.sqrt(float(m.sum()))
        s = float(np.sum(row[m]))
        gene_z_cov.append(s / denom_cov)
        gene_z_naive.append(s / denom_naive)
    if not gene_z_cov:
        return np.nan, np.nan, mean_r
    z_cov_set = float(np.sum(gene_z_cov) / math.sqrt(len(gene_z_cov)))
    z_naive_set = float(np.sum(gene_z_naive) / math.sqrt(len(gene_z_naive)))
    return z_cov_set, z_naive_set, mean_r


def tost_equivalence(diff: np.ndarray, margin: float = 0.25) -> Dict[str, Any]:
    """Formal Two One-Sided Tests (TOST) for distributional equivalence within [-margin, +margin]."""
    x = np.asarray(diff, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 3:
        return {"n": n, "mean_diff": np.nan, "se": np.nan, "p_tost": np.nan, "equivalent": False, "margin": margin}
    # Try cgr_enter.tost_equivalence_test if available
    try:
        if hasattr(cgr_enter, "tost_equivalence_test"):
            res = cgr_enter.tost_equivalence_test(x, delta=margin)
            if isinstance(res, dict) and "p_tost" in res:
                return res
    except Exception:
        pass
    mean = float(np.mean(x))
    se = float(np.std(x, ddof=1) / math.sqrt(n))
    df = n - 1
    if se == 0:
        equiv = abs(mean) < margin
        return {"n": n, "mean_diff": mean, "se": 0.0, "ci90_low": mean, "ci90_high": mean, "p_tost": 0.0 if equiv else 1.0, "equivalent": equiv, "margin": margin}
    t_upper = (mean - margin) / se  # H0: mu >= +margin; Ha: mu < +margin
    t_lower = (mean + margin) / se  # H0: mu <= -margin; Ha: mu > -margin
    p1 = float(stats.t.cdf(t_upper, df=df))
    p2 = float(stats.t.sf(t_lower, df=df))
    p_tost = max(p1, p2)
    t90 = float(stats.t.ppf(0.95, df=df))
    return {
        "n": int(n),
        "mean_diff": mean,
        "se": se,
        "ci90_low": mean - t90 * se,
        "ci90_high": mean + t90 * se,
        "p_tost": p_tost,
        "equivalent": bool(p_tost < 0.05),
        "margin": margin,
    }


def score_modules_expression(expr_df: pd.DataFrame, modules: Dict[str, Dict[str, Any]] = MODULES_24) -> pd.DataFrame:
    """
    Compute sample-level Z-scored module activity for all 24 modules.
    expr_df: genes (index, uppercase symbols) x samples (columns), already log-transformed.
    Returns: samples (index) x modules (columns) DataFrame.
    """
    idx_upper = expr_df.index.astype(str).str.upper()
    expr = expr_df.copy()
    expr.index = idx_upper
    expr = expr[~expr.index.duplicated(keep="first")]

    # Standardize each gene across samples
    means = expr.mean(axis=1)
    stds = expr.std(axis=1).replace(0, np.nan)
    z_expr = expr.sub(means, axis=0).div(stds, axis=0)

    scores = {}
    for mid, info in modules.items():
        genes = [g.upper() for g in info["genes"] if g.upper() in z_expr.index]
        if len(genes) >= 2:
            scores[mid] = z_expr.loc[genes].mean(axis=0)
        elif len(genes) == 1:
            scores[mid] = z_expr.loc[genes[0]]
        else:
            scores[mid] = pd.Series(np.nan, index=expr.columns)
    return pd.DataFrame(scores, index=expr.columns)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ==============================================================================
# Fast Cached Loaders for TCGA-BRCA, METABRIC, CPTAC-BRCA
# ==============================================================================
def load_tcga_brca() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load TCGA-BRCA log2(RSEM+1) expression, merged clinical, and mutations."""
    d = CACHE_PUBLIC / "tcga/brca_tcga_pan_can_atlas_2018"
    expr_raw = pd.read_csv(d / "data_mrna_seq_v2_rsem.txt", sep="\t", low_memory=False)
    expr_raw = expr_raw.dropna(subset=["Hugo_Symbol"])
    expr_raw = expr_raw.drop_duplicates(subset=["Hugo_Symbol"]).set_index("Hugo_Symbol")
    if "Entrez_Gene_Id" in expr_raw.columns:
        expr_raw = expr_raw.drop(columns=["Entrez_Gene_Id"])
    expr = np.log2(expr_raw.apply(pd.to_numeric, errors="coerce").clip(lower=0) + 1.0)

    clin_p = pd.read_csv(d / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
    clin_s = pd.read_csv(d / "data_clinical_sample.txt", sep="\t", comment="#", low_memory=False)
    clin = clin_s.merge(clin_p, on="PATIENT_ID", how="left")
    clin = clin.drop_duplicates(subset=["SAMPLE_ID"]).set_index("SAMPLE_ID")

    muts = pd.read_csv(d / "data_mutations.txt", sep="\t", comment="#", usecols=["Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"], low_memory=False)
    return expr, clin, muts


def load_metabric() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Load METABRIC microarray expression, merged clinical, and mutations."""
    d = CACHE_PUBLIC / "metabric/brca_metabric"
    expr_raw = pd.read_csv(d / "data_mrna_illumina_microarray.txt", sep="\t", low_memory=False)
    expr_raw = expr_raw.dropna(subset=["Hugo_Symbol"])
    expr_raw = expr_raw.drop_duplicates(subset=["Hugo_Symbol"]).set_index("Hugo_Symbol")
    if "Entrez_Gene_Id" in expr_raw.columns:
        expr_raw = expr_raw.drop(columns=["Entrez_Gene_Id"])
    expr = expr_raw.apply(pd.to_numeric, errors="coerce")

    clin_p = pd.read_csv(d / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
    clin_s = pd.read_csv(d / "data_clinical_sample.txt", sep="\t", comment="#", low_memory=False)
    clin = clin_s.merge(clin_p, on="PATIENT_ID", how="left")
    clin = clin.drop_duplicates(subset=["SAMPLE_ID"]).set_index("SAMPLE_ID")

    muts = pd.read_csv(d / "data_mutations.txt", sep="\t", comment="#", usecols=["Hugo_Symbol", "Tumor_Sample_Barcode", "Variant_Classification"], low_memory=False)
    return expr, clin, muts


def load_cptac_brca() -> Dict[str, pd.DataFrame]:
    """Load CPTAC-BRCA 2020 mRNA, global protein, phosphoprotein, acetylprotein, and clinical."""
    d = CACHE_PUBLIC / "cptac/brca_cptac_2020"
    out = {}

    def _read_mat(fname: str, key_col: str = "Hugo_Symbol") -> pd.DataFrame:
        df = pd.read_csv(d / fname, sep="\t", low_memory=False)
        if key_col not in df.columns:
            key_col = df.columns[0]
        df = df.dropna(subset=[key_col]).drop_duplicates(subset=[key_col]).set_index(key_col)
        for drop_c in ["Entrez_Gene_Id", "NAME", "DESCRIPTION", "GENE_SYMBOL", "ACETYLSITES", "PHOSPHOSITES"]:
            if drop_c in df.columns:
                df = df.drop(columns=[drop_c])
        return df.apply(pd.to_numeric, errors="coerce")

    out["mrna"] = _read_mat("data_mrna_seq_fpkm.txt")
    out["mrna"].index = out["mrna"].index.astype(str).str.upper()
    prot = _read_mat("data_protein_quantification.txt")
    prot.index = prot.index.astype(str).str.split("|").str[0].str.upper()
    out["protein"] = prot[~prot.index.duplicated(keep="first")]
    out["phospho"] = _read_mat("data_phosphoprotein_quantification.txt", key_col="ENTITY_STABLE_ID")
    out["acetyl"] = _read_mat("data_acetylprotein_quantification.txt", key_col="ENTITY_STABLE_ID")
    clin_p = pd.read_csv(d / "data_clinical_patient.txt", sep="\t", comment="#", low_memory=False)
    clin_s = pd.read_csv(d / "data_clinical_sample.txt", sep="\t", comment="#", low_memory=False)
    out["clinical"] = clin_s.merge(clin_p, on="PATIENT_ID", how="left").drop_duplicates(subset=["SAMPLE_ID"]).set_index("SAMPLE_ID")
    return out


def verify_enter_genomics_versions() -> Dict[str, str]:
    pkgs = {
        "enter_core": enter_core,
        "enter_coloc": enter_coloc,
        "enter_twas": enter_twas,
        "enter_ldsc": enter_ldsc,
        "enter_magma": enter_magma,
        "enter_cell": enter_cell,
        "enter_spatial": enter_spatial,
        "enter_mr": enter_mr,
        "cgr_enter": cgr_enter,
    }
    return {k: getattr(v, "__version__", "loaded") for k, v in pkgs.items()}


if __name__ == "__main__":
    print("Programme 084C Common Engine OK:", verify_enter_genomics_versions())
    print("Modules defined:", len(MODULES_24))
    print("MitoCarta 3.0 pathways:", len(load_mitocarta_pathways()))


def sanitize_json_obj(obj: Any) -> Any:
    """Recursively convert NaN/Inf floats to None for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json_obj(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json_obj(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return None if (math.isnan(val) or math.isinf(val)) else val
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def dumps_strict_json(obj: Any, *, indent: Optional[int] = 2) -> str:
    """Serialize to strict RFC-8259 JSON with allow_nan=False."""
    return json.dumps(sanitize_json_obj(obj), indent=indent, default=str, allow_nan=False)
