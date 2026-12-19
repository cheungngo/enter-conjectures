#!/usr/bin/env python3
"""
Programme EC-2026-108Cv — Shared Core Library (v2.0)
Governance: ENTER-SIS 4.0 | PUBLIC_DATA_ONLY=true | BAR_INCREMENT=0 | bot_MISS != 0.0
Implements all 18 mandatory corrections from Programme 108Cv Section 4.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
import tarfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path("artifacts/file_generation/ttl=63d/intermediate/EC2026_108Cv")
RAW = BASE / "01_raw_public_data"
PROC = BASE / "02_processed_data"
REG = BASE / "00_registry"
FIGS = BASE / "figures"
for _d in (RAW, PROC, REG, FIGS):
    _d.mkdir(parents=True, exist_ok=True)

# 30 Expanded Biological Maintenance Modules (A01-A30) from 108CvT
MODULES_30: Dict[str, List[str]] = {
    "A01_Homologous_Recombination": ["BRCA1", "BRCA2", "RAD51", "PALB2", "BARD1", "RAD51C", "RAD51D", "XRCC2", "XRCC3", "BRIP1"],
    "A02_Base_Excision_Repair": ["OGG1", "APEX1", "XRCC1", "POLB", "LIG3", "UNG", "MUTYH", "NTHL1", "NEIL1", "PARP1"],
    "A03_Mismatch_Repair": ["MLH1", "MSH2", "MSH6", "PMS2", "MSH3", "EXO1", "RFC1", "POLD1"],
    "A04_Replication_Machinery": ["POLE", "POLE2", "POLD1", "POLD2", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "FEN1"],
    "A05_DNA_Damage_Signaling": ["ATM", "ATR", "CHEK1", "CHEK2", "TP53BP1", "MDC1", "H2AX", "NBN", "MRE11", "RAD50"],
    "A06_Chromosome_Structure": ["SMC1A", "SMC2", "SMC3", "SMC4", "SMC5", "SMC6", "RAD21", "STAG1", "STAG2", "NCAPD2", "CTCF"],
    "A07_Telomere_Maintenance": ["TERT", "TERF1", "TERF2", "TINF2", "ACD", "POT1", "TERF2IP", "RTEL1", "DKC1", "NHP2", "NOP10", "GAR1"],
    "A08_Nuclear_Lamina": ["LMNA", "LMNB1", "LMNB2", "EMD", "LBR", "SUN1", "SUN2", "SYNE1", "SYNE2", "TMPO"],
    "A09_NAD_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "QPRT", "NADSYN1", "KYNU", "SLC25A51"],
    "A10_NAD_Consumption": ["CD38", "BST1", "PARP1", "PARP2", "SARM1"],
    "A11_Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    "A12_Polyamine_Synthesis": ["ODC1", "AMD1", "SRM", "SMS"],
    "A13_Polyamine_Degradation": ["SAT1", "SMOX", "PAOX", "OAZ1", "OAZ2", "AZIN1"],
    "A14_Hypusination": ["DHPS", "DOHH", "EIF5A"],
    "A15_MitoRNA_Maintenance": ["LRPPRC", "SLIRP", "PNPT1", "SUPV3L1", "ELAC2", "TRMT10C", "PRORP", "TRMT61B", "MTO1", "GTPBP3", "TFAM", "POLRMT", "TFB2M", "POLG", "TWNK", "SSBP1"],
    "A16_OXPHOS": ["NDUFA1", "NDUFS1", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B"],
    "A17_Mitophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "OPTN", "CALCOCO2"],
    "A18_Autophagy": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "ULK1", "ATG13", "TFEB", "LAMP1", "LAMP2", "CTSD"],
    "A19_Chaperonin_CCT": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "A20_Proteasome": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMB1", "PSMB2", "PSMB5", "PSMC1", "PSMC2", "PSMD1", "PSMD2"],
    "A21_Ribosome": ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL11", "RPS3", "RPS6", "RPS8", "RPS14", "RPS19", "RPS27A"],
    "A22_Calcium_Handling": ["SRL", "CASQ1", "CASQ2", "ATP2A1", "ATP2A2", "ATP2A3", "RYR1", "RYR2", "PLN", "SLN", "STIM1", "ORAI1", "CACNA1S", "JPH1", "JPH2"],
    "A23_Muscle_Fiber_Identity": ["MYH1", "MYH2", "MYH4", "MYH7", "ACTN2", "ACTN3", "TNNT1", "TNNT3", "MYL2", "MYL3"],
    "A24_Immune_Differentiation": ["CD3D", "CD3E", "CD4", "CD8A", "CD8B", "TCF7", "IL7R", "CCR7", "GZMB", "PRF1", "NKG7"],
    "A25_Immune_Checkpoints": ["PDCD1", "CD274", "PDCD1LG2", "CTLA4", "TIGIT", "LAG3", "HAVCR2", "CD28", "ICOS", "CD27"],
    "A26_Inflammatory_Signaling": ["IL6", "CXCL8", "TNF", "NFKB1", "RELA", "IL1B", "CCL2", "STAT3", "IFNG"],
    "A27_Cellular_Proliferation": ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "BUB1", "AURKB", "E2F1", "BIRC5"],
    "A28_Cellular_Senescence": ["CDKN2A", "CDKN1A", "GLB1", "MMP1", "MMP3", "SERPINE1", "IGFBP7", "GDF15"],
    "A29_Chromatin_Maintenance": ["CBX1", "CBX3", "CBX5", "SUV39H1", "EHMT2", "EZH2", "SUZ12", "EED", "DNMT1", "DNMT3A", "HDAC1", "HDAC2"],
    "A30_RNA_Splicing": ["SF3B1", "SRSF1", "SRSF2", "U2AF1", "U2AF2", "PRPF8", "SNRNP70", "HNRNPA1", "RBFOX1", "RBFOX2"],
}

# Original 12 EC-2026 Modules (for exact backward compatibility & 108CvS/108CvC/108CvR)
MODULES_12: Dict[str, List[str]] = {
    "M01_DNA_Repair": ["BRCA1", "BRCA2", "RAD51", "PALB2", "ATM", "ATR", "CHEK1", "CHEK2", "OGG1", "APEX1", "XRCC1", "MLH1", "MSH2", "MSH6", "WRN", "BLM", "RECQL4", "BARD1", "TP53BP1"],
    "M02_Replication_Fidelity": ["POLE", "POLE2", "POLD1", "POLD2", "PCNA", "MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "RFC1", "FEN1"],
    "M03_Chromosome_Structure": ["SMC1A", "SMC2", "SMC3", "SMC4", "SMC5", "SMC6", "RAD21", "STAG1", "STAG2", "NCAPD2", "CTCF"],
    "M04_Telomere_Maintenance": ["TERT", "TERF1", "TERF2", "TINF2", "ACD", "POT1", "TERF2IP", "RTEL1", "DKC1", "NHP2", "NOP10", "GAR1"],
    "M05_NAD_Biosynthesis": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "QPRT", "NADSYN1", "KYNU", "SLC25A51"],
    "M06_NAD_Consumption": ["CD38", "BST1", "PARP1", "PARP2", "SARM1"],
    "M07_Polyamine_Hypusination": ["ODC1", "AMD1", "SRM", "SMS", "SAT1", "SMOX", "PAOX", "OAZ1", "OAZ2", "AZIN1", "DHPS", "DOHH", "EIF5A"],
    "M08_MitoRNA_Maintenance": ["LRPPRC", "SLIRP", "PNPT1", "SUPV3L1", "ELAC2", "TRMT10C", "PRORP", "TRMT61B", "MTO1", "GTPBP3", "TFAM", "POLRMT", "TFB2M", "POLG", "TWNK", "SSBP1"],
    "M09_Mitophagy_Autophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "ULK1"],
    "M10_Chaperonin_Proteostasis": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA1A", "HSPA8", "HSP90AA1", "HSPB1", "DNAJA1", "DNAJB1", "PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMB1", "PSMB2", "PSMB5"],
    "M11_Calcium_Handling": ["SRL", "CASQ1", "CASQ2", "ATP2A1", "ATP2A2", "ATP2A3", "RYR1", "RYR2", "PLN", "SLN", "STIM1", "ORAI1", "CACNA1S", "JPH1", "JPH2"],
    "M12_Immune_Checkpoints": ["PDCD1", "CD274", "PDCD1LG2", "CTLA4", "TIGIT", "LAG3", "HAVCR2", "CD28", "ICOS", "CD27", "GZMB", "PRF1", "NKG7", "TCF7", "IL7R", "CCR7", "IL6", "TNF", "NFKB1"],
}

# 15 Curated Human Protein Complexes for 108CvB (CORUM/Complex Portal canonical subunits)
PROTEIN_COMPLEXES_15: Dict[str, List[str]] = {
    "CCT_TRiC": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "Proteasome_20S": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMA6", "PSMA7", "PSMB1", "PSMB2", "PSMB3", "PSMB4", "PSMB5", "PSMB6", "PSMB7"],
    "Proteasome_19S": ["PSMC1", "PSMC2", "PSMC3", "PSMC4", "PSMC5", "PSMC6", "PSMD1", "PSMD2", "PSMD3", "PSMD4", "PSMD6", "PSMD7", "PSMD11", "PSMD12"],
    "Mito_Complex_I": ["NDUFA1", "NDUFA2", "NDUFA4", "NDUFA6", "NDUFA9", "NDUFB8", "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2"],
    "Mito_Complex_III": ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "CYC1", "UQCR10", "UQCR11"],
    "ATP_Synthase": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5PB", "ATP5MC1", "ATP5PD", "ATP5PF", "ATP5PO"],
    "Cyto_Ribosome": ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPL11", "RPS3", "RPS6", "RPS8", "RPS14", "RPS18", "RPS19", "RPS27A"],
    "Mito_Ribosome": ["MRPL1", "MRPL2", "MRPL3", "MRPL4", "MRPL11", "MRPL12", "MRPL15", "MRPS5", "MRPS7", "MRPS9", "MRPS12", "MRPS15"],
    "Nuclear_Pore": ["NUP50", "NUP54", "NUP62", "NUP85", "NUP88", "NUP93", "NUP98", "NUP107", "NUP133", "NUP153", "NUP155", "NUP160", "NUP205", "TPR"],
    "Spliceosome_Core": ["SF3B1", "SF3B2", "SF3B3", "SF3A1", "SF3A2", "SF3A3", "PRPF8", "SNRNP200", "SNRNP70", "U2AF1", "U2AF2", "SNRPB"],
    "Cohesin": ["SMC1A", "SMC3", "RAD21", "STAG1", "STAG2", "NIPBL", "MAU2", "WAPL", "PDS5A", "PDS5B"],
    "Condensin": ["SMC2", "SMC4", "NCAPD2", "NCAPG", "NCAPH", "NCAPD3", "NCAPG2", "NCAPH2"],
    "MCM_Helicase": ["MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7"],
    "Shelterin": ["TERF1", "TERF2", "TINF2", "ACD", "POT1", "TERF2IP"],
    "LINC_Complex": ["SUN1", "SUN2", "SYNE1", "SYNE2", "LMNA", "LMNB1", "LMNB2", "EMD"],
}

# v2.1 HGNC Legacy Alias Map (fixes 108CvB ATP_Synthase n_subunits=0 in legacy-symbol cohorts)
HGNC_LEGACY_ALIAS_MAP: Dict[str, List[str]] = {
    "ATP5F1A": ["ATP5A1"],
    "ATP5F1B": ["ATP5B"],
    "ATP5F1C": ["ATP5C1"],
    "ATP5F1D": ["ATP5D"],
    "ATP5F1E": ["ATP5E"],
    "ATP5PB": ["ATP5F1"],
    "ATP5MC1": ["ATP5G1"],
    "ATP5MC2": ["ATP5G2"],
    "ATP5MC3": ["ATP5G3"],
    "ATP5PD": ["ATP5H"],
    "ATP5PF": ["ATP5J"],
    "ATP5PO": ["ATP5O"],
}

def resolve_genes(expr_index, genes: Sequence[str]) -> List[str]:
    """Resolve canonical HGNC symbols against an expression index with legacy alias fallback."""
    idx_set = set(expr_index)
    resolved: List[str] = []
    seen = set()
    for g in genes:
        if g in idx_set:
            if g not in seen:
                resolved.append(g); seen.add(g)
        else:
            for alt in HGNC_LEGACY_ALIAS_MAP.get(g, []):
                if alt in idx_set and alt not in seen:
                    resolved.append(alt); seen.add(alt)
                    break
    return resolved


# ==============================================================================
# STATISTICAL UTILITIES (GOVERNANCE-COMPLIANT)
# ==============================================================================

def bh_fdr(pvals: Sequence[float]) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan, dtype=float)
    valid = np.isfinite(arr) & (arr >= 0.0) & (arr <= 1.0)
    m = int(valid.sum())
    if m == 0:
        return out
    pv = arr[valid]
    order = np.argsort(pv)
    q = pv[order] * m / np.arange(1, m + 1, dtype=float)
    q = np.minimum.accumulate(q[::-1])[::-1]
    res = np.empty(m, dtype=float)
    res[order] = np.clip(q, 0.0, 1.0)
    out[valid] = res
    return out


def hedges_g(x1: Sequence[float], x0: Sequence[float]) -> Dict[str, float]:
    a = np.asarray(x1, dtype=float); a = a[np.isfinite(a)]
    b = np.asarray(x0, dtype=float); b = b[np.isfinite(b)]
    n1, n0 = len(a), len(b)
    if n1 < 2 or n0 < 2:
        return {"g": np.nan, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "n1": n1, "n0": n0}
    s1, s0 = np.var(a, ddof=1), np.var(b, ddof=1)
    sp = math.sqrt(((n1 - 1) * s1 + (n0 - 1) * s0) / max(n1 + n0 - 2, 1))
    if sp < 1e-12:
        return {"g": 0.0, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": 1.0, "n1": n1, "n0": n0}
    d = (np.mean(a) - np.mean(b)) / sp
    J = 1.0 - 3.0 / max(4 * (n1 + n0 - 2) - 1, 1)
    g = float(J * d)
    se = float(math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2 * (n1 + n0))))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return {"g": g, "se": se, "ci_lo": g - 1.96 * se, "ci_hi": g + 1.96 * se, "p": float(p), "n1": n1, "n0": n0}


def paired_dz(x_post: Sequence[float], x_pre: Sequence[float]) -> Dict[str, float]:
    a = np.asarray(x_post, dtype=float)
    b = np.asarray(x_pre, dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    diff = a[m] - b[m]
    n = len(diff)
    if n < 3:
        return {"dz": np.nan, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "n_pairs": n}
    sd = float(np.std(diff, ddof=1))
    if sd < 1e-12:
        return {"dz": 0.0, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": 1.0, "n_pairs": n}
    dz = float(np.mean(diff) / sd)
    se = float(math.sqrt(1.0 / n + (dz ** 2) / (2 * n)))
    _, p = stats.ttest_rel(a[m], b[m])
    return {"dz": dz, "se": se, "ci_lo": dz - 1.96 * se, "ci_hi": dz + 1.96 * se, "p": float(p), "n_pairs": n}


def log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    """Preserves NaN missingness (never fillna(0.0) per governance)."""
    num = counts_df.apply(pd.to_numeric, errors="coerce")
    lib = num.sum(axis=0, min_count=1).replace(0, np.nan)
    cpm = num.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def score_module_z(expr_df: pd.DataFrame, genes: Sequence[str], ref_cols: Optional[Sequence[str]] = None) -> pd.Series:
    present = resolve_genes(expr_df.index, genes)
    if not present:
        return pd.Series(np.nan, index=expr_df.columns)
    sub = expr_df.loc[present]
    ref = sub[ref_cols] if ref_cols is not None else sub
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0)


def complex_imbalance_shared_ref(expr_df: pd.DataFrame, genes: Sequence[str], ref_cols: Sequence[str]) -> Tuple[pd.Series, pd.Series]:
    """
    Shared-reference individual imbalance D_{complex,i} (108CvA Aim 2 & 108CvB).
    Standardizes every subunit against fixed ref_cols (e.g. Young baseline or all samples),
    NEVER within each group separately.
    Returns (D_imbalance_per_sample, mean_Z_abundance_per_sample).
    """
    present = resolve_genes(expr_df.index, genes)
    if len(present) < 3:
        nan_s = pd.Series(np.nan, index=expr_df.columns)
        return nan_s, nan_s
    sub = expr_df.loc[present]
    ref = sub[ref_cols]
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    d_imb = z.std(axis=0, ddof=1)
    mean_z = z.mean(axis=0)
    return d_imb, mean_z


def pairwise_corr_metrics(expr_df: pd.DataFrame, genes: Sequence[str], sample_cols: Sequence[str]) -> Dict[str, float]:
    present = resolve_genes(expr_df.index, genes)
    if len(present) < 3 or len(sample_cols) < 4:
        return {"n_genes": len(present), "n_samples": len(sample_cols), "mean_r": np.nan, "median_r": np.nan, "fisher_z_mean": np.nan, "pc1_var_pct": np.nan}
    sub = expr_df.loc[present, sample_cols].dropna(axis=0, how="all")
    arr = sub.to_numpy(dtype=float)
    # Remove constant genes
    keep = np.nanstd(arr, axis=1) > 1e-10
    arr = arr[keep]
    if arr.shape[0] < 3:
        return {"n_genes": int(arr.shape[0]), "n_samples": len(sample_cols), "mean_r": np.nan, "median_r": np.nan, "fisher_z_mean": np.nan, "pc1_var_pct": np.nan}
    corr = np.corrcoef(arr)
    tri = corr[np.triu_indices_from(corr, k=1)]
    tri = tri[np.isfinite(tri)]
    fz = np.arctanh(np.clip(tri, -0.999, 0.999))
    # PC1 variance explained on standardized genes
    z_arr = (arr - np.nanmean(arr, axis=1, keepdims=True)) / np.nanstd(arr, axis=1, keepdims=True)
    z_arr = np.nan_to_num(z_arr, nan=0.0)
    _, svals, _ = np.linalg.svd(z_arr.T, full_matrices=False)
    var_exp = float((svals[0] ** 2) / np.sum(svals ** 2) * 100.0) if np.sum(svals ** 2) > 0 else np.nan
    return {
        "n_genes": int(arr.shape[0]),
        "n_samples": len(sample_cols),
        "mean_r": float(np.mean(tri)),
        "median_r": float(np.median(tri)),
        "fisher_z_mean": float(np.mean(fz)),
        "pc1_var_pct": var_exp,
    }


def ols_fit(y: np.ndarray, X: np.ndarray, col_names: Sequence[str]) -> Dict[str, Any]:
    """Clean OLS with SE, t, two-sided p, 95% CI, and R^2."""
    m = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    yv, Xv = y[m], X[m]
    n, p = Xv.shape
    if n <= p + 2:
        return {"n": int(n), "r2": np.nan, "coefs": {c: {"beta": np.nan, "se": np.nan, "p": np.nan} for c in col_names}}
    XtX_inv = np.linalg.pinv(Xv.T @ Xv)
    beta = XtX_inv @ (Xv.T @ yv)
    resid = yv - Xv @ beta
    s2 = float(np.sum(resid ** 2) / (n - p))
    se = np.sqrt(np.maximum(np.diag(XtX_inv) * s2, 1e-18))
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=n - p)
    ss_tot = float(np.sum((yv - np.mean(yv)) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else np.nan
    coefs = {}
    for i, cname in enumerate(col_names):
        coefs[cname] = {"beta": float(beta[i]), "se": float(se[i]), "ci_lo": float(beta[i] - 1.96 * se[i]), "ci_hi": float(beta[i] + 1.96 * se[i]), "t": float(tval[i]), "p": float(pval[i])}
    return {"n": int(n), "r2": float(r2), "coefs": coefs}


def parse_series_meta(path: Path) -> pd.DataFrame:
    rows: Dict[str, List[str]] = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\r\n").split("\t")
                key = parts[0].lstrip("!")
                vals = [v.strip('"') for v in parts[1:]]
                if key in rows:
                    idx = sum(1 for k in rows if k.startswith(key))
                    rows[f"{key}_{idx}"] = vals
                else:
                    rows[key] = vals
    n = len(rows.get("Sample_geo_accession", []))
    return pd.DataFrame({k: v for k, v in rows.items() if len(v) == n})


def parse_series_matrix_table(path: Path) -> pd.DataFrame:
    lines = []
    in_tab = False
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tab:
                lines.append(line)
    import io
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", low_memory=False)
    df.columns = [c.strip('"') for c in df.columns]
    df.iloc[:, 0] = df.iloc[:, 0].astype(str).str.strip('"')
    return df.set_index(df.columns[0])


def load_id_maps() -> Dict[str, Dict[str, str]]:
    gi = pd.read_csv(RAW / "Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"])
    entrez_to_sym = dict(zip(gi["GeneID"].astype(str), gi["Symbol"].astype(str)))

    # Ensembl -> Symbol from GSE97084 raw counts header
    df97_ids = pd.read_csv(RAW / "GSE97084_counts.tsv.gz", sep="\t", usecols=["GeneID", "GeneName"])
    ensg_to_sym = dict(zip(df97_ids["GeneID"].astype(str).str.split(".").str[0], df97_ids["GeneName"].astype(str)))

    # Mouse Ensembl -> Mouse Symbol -> Uppercase Human-like symbol via Mus_musculus.gene_info.gz (dbXrefs)
    mgi = pd.read_csv(RAW / "Mus_musculus.gene_info.gz", sep="\t", usecols=["Symbol", "dbXrefs"])
    ensmusg_to_sym = {}
    for sym, xrefs in zip(mgi["Symbol"].astype(str), mgi["dbXrefs"].astype(str)):
        m = re.search(r"Ensembl:(ENSMUSG\d+)", xrefs)
        if m:
            ensmusg_to_sym[m.group(1)] = sym.upper()
    return {"entrez_to_sym": entrez_to_sym, "ensg_to_sym": ensg_to_sym, "ensmusg_to_sym": ensmusg_to_sym}


def parse_gpl_annot(path: Path) -> Dict[str, str]:
    """Parse GEO .annot.gz file into probe_id -> first gene symbol."""
    mp = {}
    in_tab = False
    sym_idx = None
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                hdr = f.readline().rstrip("\r\n").split("\t")
                sym_idx = next((i for i, h in enumerate(hdr) if h.lower() in ("gene symbol", "symbol")), None)
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tab and sym_idx is not None:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) > sym_idx:
                    sym = parts[sym_idx].split("///")[0].strip()
                    if sym and sym != "---":
                        mp[parts[0].strip()] = sym
    return mp


def load_all_cohorts() -> Dict[str, Any]:
    """Load & harmonize all Programme 108Cv expression cohorts with strict metadata & ID matching."""
    maps = load_id_maps()
    entrez_to_sym = maps["entrez_to_sym"]
    ensg_to_sym = maps["ensg_to_sym"]
    cohorts: Dict[str, Any] = {"maps": maps}

    # 1. GSE113957 (Fibroblast ageing 1-94y + 10 HGPS; use verified series matrix disease metadata!)
    m113_a = parse_series_meta(RAW / "GSE113957_matrix_18573.txt.gz")
    m113_b = parse_series_meta(RAW / "GSE113957_matrix_16791.txt.gz")
    m113_all = pd.concat([m113_a, m113_b], ignore_index=True)
    # Build verified HGPS lookup from series matrix characteristics
    hgps_titles = set()
    sex_by_title = {}
    for _, r in m113_all.iterrows():
        t = str(r.get("Sample_title", ""))
        row_txt = " ".join(str(v) for v in r.values)
        if "progeria" in row_txt.lower() or "hgps" in row_txt.lower():
            hgps_titles.add(t.split()[0])
        sm = re.search(r"gender:\s*(\w+)|sex:\s*(\w+)", row_txt, re.I)
        if sm:
            sex_by_title[t.split()[0]] = (sm.group(1) or sm.group(2)).upper()[0]

    df113 = pd.read_csv(RAW / "GSE113957_fpkm.txt.gz", sep="\t")
    df113["Symbol"] = df113["Annotation/Divergence"].astype(str).str.split("|").str[0]
    coords113 = df113[["Symbol", "chr", "start", "end", "Length"]].dropna().drop_duplicates("Symbol").copy()
    scols113 = [c for c in df113.columns[8:] if c != "Symbol"]
    e113 = np.log2(df113.groupby("Symbol")[scols113].mean() + 1.0)
    meta113_rows = []
    for c in scols113:
        sid = c.split("_")[0]
        age_m = re.search(r"_(\d+)(?:yr|y)?_", c, re.I)
        age = float(age_m.group(1)) if age_m else np.nan
        is_hgps = ("HGPS" in c.upper()) or ("PROGERIA" in c.upper()) or (sid in hgps_titles)
        sex_m = re.search(r"_(Male|Female|M|F)_", c, re.I)
        sex = sex_m.group(1).upper()[0] if sex_m else sex_by_title.get(sid, "U")
        meta113_rows.append({"col": c, "donor_id": sid, "age": age, "sex": sex, "is_progeria": is_hgps})
    meta113 = pd.DataFrame(meta113_rows).set_index("col")
    cohorts["GSE113957"] = {"expr": e113, "meta": meta113, "coords": coords113}

    # 2. GSE226189 (82 healthy GESTALT fibroblast donors, 22-89y)
    m226 = parse_series_meta(RAW / "GSE226189_matrix.txt.gz")
    m226_rows = []
    for _, r in m226.iterrows():
        gsm = str(r["Sample_geo_accession"])
        row_txt = " ".join(str(v) for v in r.values)
        am = re.search(r"age \(years\):\s*(\d+)", row_txt, re.I)
        sm = re.search(r"Sex:\s*(\w+)", row_txt, re.I)
        m226_rows.append({"gsm": gsm, "title": str(r.get("Sample_title", "")), "age": float(am.group(1)) if am else np.nan, "sex": sm.group(1)[0].upper() if sm else "U"})
    meta226 = pd.DataFrame(m226_rows).set_index("gsm")
    series_list = {}
    with tarfile.open(RAW / "GSE226189_RAW.tar") as tf:
        for mem in tf.getmembers():
            if "geneCOUNT" not in mem.name:
                continue
            gsm = mem.name.split("_")[0]
            with gzip.open(tf.extractfile(mem), "rt") as f:
                s = pd.read_csv(f, sep="\t", index_col=0).iloc[:, 0]
            series_list[gsm] = s
    c226 = pd.DataFrame(series_list)
    c226["Symbol"] = c226.index.astype(str).str.split(".").str[0].map(ensg_to_sym)
    c226 = c226.dropna(subset=["Symbol"]).groupby("Symbol").sum()
    e226 = log2_cpm(c226)
    meta226 = meta226.loc[e226.columns]
    cohorts["GSE226189"] = {"expr": e226, "meta": meta226}

    # 3. GSE307377 (Young vs Old primary human dermal fibroblasts, TPM)
    df307 = pd.read_csv(RAW / "GSE307377_tpm.txt.gz", sep="\t")
    df307["Symbol"] = df307.iloc[:, 7].astype(str).str.split("|").str[0]
    scols307 = [c for c in df307.columns[8:] if c != "Symbol"]
    e307 = np.log2(df307.groupby("Symbol")[scols307].sum() + 1.0)
    meta307_rows = []
    for c in scols307:
        grp = "Old" if "_O_" in c else ("Young" if "_Y_" in c else "Unknown")
        meta307_rows.append({"col": c, "group": grp})
    meta307 = pd.DataFrame(meta307_rows).set_index("col")
    cohorts["GSE307377"] = {"expr": e307, "meta": meta307}

    # 4. GSE97084 (Muscle ageing & chronic exercise training, paired subjects + modality!)
    df97 = pd.read_csv(RAW / "GSE97084_counts.tsv.gz", sep="\t")
    scols97 = [c for c in df97.columns if c.startswith("s_")]
    e97 = log2_cpm(df97.groupby("GeneName")[scols97].sum())
    m97 = parse_series_meta(RAW / "GSE97084_matrix.txt.gz")
    m97_rows = []
    for _, r in m97.iterrows():
        title = str(r.get("Sample_title", ""))
        sid = title.split()[0] if title else ""
        mc = next((c for c in scols97 if f"s_{sid}-" in c or f"s_{sid}_" in c), None)
        if mc:
            row_txt = " ".join(str(v) for v in r.values)
            ex_m = re.search(r"exercise type:\s*([^|]+)", str(r.get("Sample_characteristics_ch1_1", "")))
            m97_rows.append({
                "col": mc,
                "subject": re.sub(r"[A-Z]+$", "", sid),
                "age_group": "Older" if ("Older" in title or "Old" in row_txt) else "Young",
                "exercise": ex_m.group(1).strip() if ex_m else str(r.get("Sample_characteristics_ch1_1", "")).replace("exercise type: ", ""),
                "timepoint": "PostTraining" if "PostTraining" in title else "PreTraining",
            })
    meta97 = pd.DataFrame(m97_rows).drop_duplicates("col").set_index("col")
    e97 = e97[meta97.index]
    cohorts["GSE97084"] = {"expr": e97, "meta": meta97}

    # 5. GSE117525 (187 baseline + 72 follow-up muscle: Young, Healthy Older, Frail Older + Training)
    m117 = parse_series_meta(RAW / "GSE117525_matrix.txt.gz")
    m117_rows = []
    for _, r in m117.iterrows():
        row_txt = " | ".join(str(v) for v in r.values)
        def _ext(pat):
            mm = re.search(pat, row_txt, re.I)
            return mm.group(1).strip() if mm else ""
        age_s = _ext(r"age \(yrs\):\s*([\d.]+)")
        m117_rows.append({
            "gsm": str(r["Sample_geo_accession"]),
            "subject": _ext(r"subjectid:\s*([^|]+)"),
            "sex": _ext(r"Sex:\s*([^|]+)"),
            "age": float(age_s) if age_s else np.nan,
            "group": _ext(r"group:\s*([^|]+)"),
            "trained": _ext(r"received training:\s*([^|]+)"),
        })
    meta117 = pd.DataFrame(m117_rows).set_index("gsm")
    t117 = parse_series_matrix_table(RAW / "GSE117525_matrix.txt.gz")
    t117["Symbol"] = t117.index.astype(str).str.replace("_at$", "", regex=True).map(entrez_to_sym)
    e117 = t117.dropna(subset=["Symbol"]).groupby("Symbol").mean()
    e117 = e117[meta117.index]
    cohorts["GSE117525"] = {"expr": e117, "meta": meta117}

    # 6. GSE167186 (Bulk skeletal muscle n=72: Young, Old Healthy, Sarcopenia + clinical functional metrics)
    df167 = pd.read_csv(RAW / "GSE167186_counts.csv.gz", index_col=0)
    e167 = log2_cpm(df167.groupby(df167.index).sum())
    m167 = parse_series_meta(RAW / "GSE167186_matrix_20301.txt.gz")
    m167_rows = []
    for _, r in m167.iterrows():
        title = str(r.get("Sample_title", ""))
        row_txt = " | ".join(str(v) for v in r.values)
        def _e167(pat):
            mm = re.search(pat, row_txt, re.I)
            return mm.group(1).strip() if mm else ""
        age_s = _e167(r"age:\s*([\d.]+)")
        grip_s = _e167(r"grip strength \(kg\):\s*([\d.]+)")
        sppb_s = _e167(r"sppb:\s*([\d.]+)")
        if title in e167.columns:
            m167_rows.append({
                "col": title,
                "gsm": str(r["Sample_geo_accession"]),
                "group": _e167(r"group:\s*([^|]+)"),
                "age": float(age_s) if age_s else np.nan,
                "grip_kg": float(grip_s) if grip_s else np.nan,
                "sppb": float(sppb_s) if sppb_s else np.nan,
            })
    meta167 = pd.DataFrame(m167_rows).drop_duplicates("col").set_index("col")
    e167 = e167[meta167.index]
    cohorts["GSE167186"] = {"expr": e167, "meta": meta167}

    # 7. GSE165630 (Lifelong exercise-trained elderly vs sedentary aged, n=14)
    m165 = parse_series_meta(RAW / "GSE165630_matrix.txt.gz")
    m165_rows = []
    for _, r in m165.iterrows():
        row_txt = " | ".join(str(v) for v in r.values)
        hrs_m = re.search(r"average weekly hours of training:\s*([\d.]+)", row_txt, re.I)
        age_m = re.search(r"age \(years\):\s*([\d.]+)", row_txt, re.I)
        hrs = float(hrs_m.group(1)) if hrs_m else 0.0
        m165_rows.append({"gsm": str(r["Sample_geo_accession"]), "age": float(age_m.group(1)) if age_m else np.nan, "weekly_hrs": hrs, "group": "Trained_Elderly" if hrs > 0 else "Sedentary_Elderly"})
    meta165 = pd.DataFrame(m165_rows).set_index("gsm")
    s165 = {}
    with tarfile.open(RAW / "GSE165630_RAW.tar") as tf:
        for mem in tf.getmembers():
            gsm = mem.name.split("_")[0]
            with gzip.open(tf.extractfile(mem), "rt") as f:
                df_tmp = pd.read_csv(f, sep="\t")
            df_tmp["Symbol"] = df_tmp.iloc[:, 0].astype(str).str.split("_", n=1).str[1]
            s165[gsm] = df_tmp.dropna(subset=["Symbol"]).groupby("Symbol")[df_tmp.columns[1]].sum()
    e165 = np.log2(pd.DataFrame(s165) + 1.0)
    meta165 = meta165.loc[e165.columns]
    cohorts["GSE165630"] = {"expr": e165, "meta": meta165}

    # 8. GSE268487 (DIRECT sample-level counts: qui1-3, pro1-3, sen1-3 + edgeR tables)
    c268 = pd.read_csv(RAW / "GSE268487_counts.txt.gz", sep="\t", index_col=0)
    c268.columns = [c.strip() for c in c268.columns]
    c268 = c268[c268.index.astype(str).str.startswith("ENSG")].copy()
    c268["Symbol"] = c268.index.astype(str).str.split(".").str[0].map(ensg_to_sym)
    c268 = c268.dropna(subset=["Symbol"]).groupby("Symbol").sum()
    e268 = log2_cpm(c268)
    m268 = pd.DataFrame({
        "col": list(e268.columns),
        "state": ["Quiescent" if c.startswith("qui") else ("Proliferating" if c.startswith("pro") else "Senescent") for c in e268.columns],
    }).set_index("col")
    sen_pro = pd.read_csv(RAW / "GSE268487_sen_pro.txt.gz", sep=r"\s+", skiprows=1)
    sen_pro["Symbol"] = sen_pro.index.astype(str).str.split(".").str[0].map(ensg_to_sym)
    cohorts["GSE268487"] = {"expr": e268, "counts": c268, "meta": m268, "sen_pro": sen_pro}

    # 9. GSE262856 (MRC5 multiple senescence models — separate conditions, NEVER pooled!)
    df262 = pd.read_csv(RAW / "GSE262856_mrc5.txt.gz", sep="\t")
    df262["Gene Symbol"] = df262["Gene Symbol"].astype(str).str.strip("'\"")
    rc262 = [c for c in df262.columns if c.endswith("Read Count")]
    e262 = log2_cpm(df262.groupby("Gene Symbol")[rc262].sum())
    meta262 = pd.DataFrame({"col": rc262, "condition": [re.sub(r"_\d+\s+Read Count$", "", c) for c in rc262]}).set_index("col")
    cohorts["GSE262856"] = {"expr": e262, "meta": meta262}

    # 10. GSE42509 (Paired RNA-seq + Ribosome Profiling in Human Fibroblasts: C12, C3, Q, preS, S, Tr)
    df425 = pd.read_csv(RAW / "GSE42509_rna_rp.txt.gz", sep="\t")
    rna_cols = [c for c in df425.columns if c.endswith(".rna")]
    rp_cols = [c for c in df425.columns if c.endswith(".rp")]
    e425_rna = np.log2(df425.groupby("sym")[rna_cols].mean() + 1.0)
    e425_rp = np.log2(df425.groupby("sym")[rp_cols].mean() + 1.0)
    cohorts["GSE42509"] = {"rna": e425_rna, "rp": e425_rp}

    # 11. GSE65515 (CD4 T-cells 0y, 40y, 90-110y)
    df655 = pd.read_csv(RAW / "GSE65515_expr.txt.gz", sep="\t")
    df655["Symbol"] = df655["gene_ID"].astype(str).str.split(".").str[0].map(ensg_to_sym)
    cdpv = [c for c in df655.columns if c.endswith("_CDPV")]
    e655 = np.log2(df655.dropna(subset=["Symbol"]).groupby("Symbol")[cdpv].mean() + 1.0)
    m655 = pd.DataFrame({"col": cdpv, "age_group": ["0y_Newborn" if "_0y_" in c else ("40y_Adult" if "_40y_" in c else "90y_Longevous") for c in cdpv]}).set_index("col")
    cohorts["GSE65515"] = {"expr": e655, "meta": m655}

    # 12. GSE16717 (Leiden Longevity Study — Familial longevity: Offspring vs Partner Controls vs Long-lived Sibs)
    gpl2895 = parse_gpl_annot(RAW / "GPL2895.annot.gz")
    m16717 = parse_series_meta(RAW / "GSE16717_matrix.txt.gz")
    m16717_rows = []
    for _, r in m16717.iterrows():
        row_txt = " | ".join(str(v) for v in r.values)
        def _e17(pat):
            mm = re.search(pat, row_txt, re.I)
            return mm.group(1).strip() if mm else ""
        age_s = _e17(r"age:\s*([\d.]+)")
        m16717_rows.append({
            "gsm": str(r["Sample_geo_accession"]),
            "group": _e17(r"group:\s*([^|]+)"),
            "sex": _e17(r"gender:\s*([^|]+)"),
            "age": float(age_s) if age_s else np.nan,
            "family": _e17(r"family:\s*([^|]+)"),
        })
    meta16717 = pd.DataFrame(m16717_rows).set_index("gsm")
    t16717 = parse_series_matrix_table(RAW / "GSE16717_matrix.txt.gz")
    t16717["Symbol"] = t16717.index.astype(str).map(gpl2895)
    e16717 = t16717.dropna(subset=["Symbol"]).groupby("Symbol").mean()
    e16717 = e16717[meta16717.index]
    cohorts["GSE16717"] = {"expr": e16717, "meta": meta16717}

    # 13. GSE237029 (Middle-aged vs Old PBMCs, GPL570)
    gpl570 = parse_gpl_annot(RAW / "GPL570.annot.gz")
    m237 = parse_series_meta(RAW / "GSE237029_matrix.txt.gz")
    m237_rows = []
    for _, r in m237.iterrows():
        row_txt = " | ".join(str(v) for v in r.values)
        am = re.search(r"age:\s*([^|]+)", row_txt, re.I)
        gm = re.search(r"gender:\s*([^|]+)", row_txt, re.I)
        m237_rows.append({"gsm": str(r["Sample_geo_accession"]), "age_group": am.group(1).strip() if am else "Unknown", "sex": gm.group(1).strip() if gm else "U"})
    meta237 = pd.DataFrame(m237_rows).set_index("gsm")
    t237 = parse_series_matrix_table(RAW / "GSE237029_matrix.txt.gz")
    t237["Symbol"] = t237.index.astype(str).map(gpl570)
    e237 = np.log2(t237.dropna(subset=["Symbol"]).groupby("Symbol").mean().clip(lower=0) + 1.0)
    e237 = e237[meta237.index]
    cohorts["GSE237029"] = {"expr": e237, "meta": meta237}

    return cohorts


if __name__ == "__main__":
    c = load_all_cohorts()
    for k, v in c.items():
        if k == "maps":
            continue
        if "expr" in v:
            print(f"[LOADED] {k}: {v['expr'].shape[0]} genes x {v['expr'].shape[1]} samples")
        else:
            print(f"[LOADED] {k}: rna={v['rna'].shape}, rp={v['rp'].shape}")
