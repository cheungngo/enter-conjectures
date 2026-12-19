#!/usr/bin/env python3
"""
Programme EC-2026 — Study Suite 108F Core Library
Governance: ENTER-SIS 4.1 | PUBLIC_DATA_ONLY=True | BAR_INCREMENT=0 | MISSING_IS_ZERO=False
DONOR_IS_BIOLOGICAL_REPLICATE=True | REQUIRE_FROZEN_VALIDATION_MODULES=True
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

BASE = Path(os.environ.get("EC108F_BASE", "/tmp/suite_108F"))
DATA = BASE / "data"
RES = BASE / "results"
FIGS = BASE / "figures"
for _d in (DATA, RES, FIGS):
    _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_CONTRACT = {
    "programme": "EC-2026 Suite 108F",
    "governance_version": "ENTER-SIS 4.1",
    "BAR_INCREMENT": 0,
    "BH_FDR_THRESHOLD": 0.05,
    "MIN_BOOTSTRAP_ITERATIONS": 1000,
    "MIN_PERMUTATION_ITERATIONS": 1000,
    "MISSING_IS_ZERO": False,
    "ALLOW_SILENT_IMPUTATION": False,
    "ALLOW_THRESHOLD_RELAXATION": False,
    "PUBLIC_DATA_ONLY": True,
    "ALLOW_CONTROLLED_ACCESS_DATA": False,
    "DONOR_IS_BIOLOGICAL_REPLICATE": True,
    "ALLOW_SINGLE_CELL_PSEUDOREPLICATION": False,
    "ALLOW_SINGLE_FIBER_PSEUDOREPLICATION": False,
    "REQUIRE_COHORT_OVERLAP_AUDIT": True,
    "REQUIRE_FROZEN_VALIDATION_MODULES": True,
    "REQUIRE_PAIRED_ANALYSIS_IF_LONGITUDINAL": True,
    "REQUIRE_SHA256_MANIFEST": True,
}

# ==============================================================================
# FROZEN 108C MODULES & PROTEIN COMPLEXES (VERBATIM FROM cheungngo/enter-conjectures)
# ==============================================================================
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

# Frozen 108F Validation Panels (preserving 108C modules + adding 108F proteomic complexes)
MITO_COMPLEXES_108F: Dict[str, List[str]] = {
    "Complex_I": ["NDUFA1", "NDUFA2", "NDUFA4", "NDUFA6", "NDUFA9", "NDUFB8", "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2"],
    "Complex_II": ["SDHA", "SDHB", "SDHC", "SDHD"],
    "Complex_III": ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "CYC1", "UQCR10", "UQCR11"],
    "Complex_IV": ["COX4I1", "COX5A", "COX5B", "COX6A2", "COX6B1", "COX6C", "COX7A1", "COX7C", "COX8A", "MT-CO1", "MT-CO2"],
    "ATP_Synthase": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5PB", "ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5PD", "ATP5PF", "ATP5PO", "ATP5MF", "ATP5MG", "ATP5ME"],
    "Mito_Ribosome": ["MRPL1", "MRPL2", "MRPL3", "MRPL4", "MRPL11", "MRPL12", "MRPL15", "MRPS5", "MRPS7", "MRPS9", "MRPS12", "MRPS15"],
    "Mito_Import": ["TOMM20", "TOMM22", "TOMM40", "TOMM70", "TIMM23", "TIMM44", "TIMM50", "HSPA9", "SAMM50"],
    "Mito_PQC": ["LONP1", "CLPP", "CLPX", "AFG3L2", "SPG7", "YME1L1", "HSPD1", "HSPE1", "TRAP1", "OMA1"],
}

NUCLEAR_PANELS_108F: Dict[str, List[str]] = {
    "Nuclear_Lamina": ["LMNA", "LMNB1", "LMNB2"],
    "Nuclear_Envelope": ["EMD", "LBR", "LEMD2", "TMPO"],
    "LINC_Complex": ["SUN1", "SUN2", "SYNE1", "SYNE2"],
    "Nuclear_Pore": ["NUP50", "NUP54", "NUP62", "NUP85", "NUP88", "NUP93", "NUP98", "NUP107", "NUP133", "NUP153", "NUP155", "NUP160", "NUP205", "NUP210", "TPR"],
    "Nuclear_Transport": ["RAN", "RANBP1", "XPO1", "KPNA2", "KPNB1"],
}

SR_CALCIUM_PANELS_108F: Dict[str, List[str]] = {
    "SR_Ca_Buffering": ["SRL", "CASQ1", "CASQ2"],
    "Ca_Uptake": ["ATP2A1", "ATP2A2"],
    "Ca_Release": ["RYR1", "RYR3"],
    "EC_Coupling": ["CACNA1S", "STAC3"],
    "SR_Structure": ["TRDN", "ASPH", "JPH1", "JPH2"],
    "Ca_Pump_Reg": ["SLN", "PLN"],
}

REPLICATION_PANEL_9: Dict[str, List[str]] = {
    "A16_OXPHOS": MODULES_30["A16_OXPHOS"],
    "A08_Nuclear_Lamina": MODULES_30["A08_Nuclear_Lamina"],
    "ATP_Synthase": MITO_COMPLEXES_108F["ATP_Synthase"],
    "SR_Calcium": MODULES_30["A22_Calcium_Handling"],
    "Lysosomal_TFEB": MODULES_30["A18_Autophagy"],
    "NAD_Balance": MODULES_30["A09_NAD_Salvage"],
    "MitoRNA_Maintenance": MODULES_30["A15_MitoRNA_Maintenance"],
    "Spliceosome_Core": ["SF3B1", "SF3B2", "SF3B3", "SF3A1", "SF3A2", "SF3A3", "PRPF8", "SNRNP200", "SNRNP70", "U2AF1", "U2AF2", "SNRPB"],
    "CCT_TRiC": MODULES_30["A19_Chaperonin_CCT"],
    "A27_Cellular_Proliferation": MODULES_30["A27_Cellular_Proliferation"],
}

HGNC_LEGACY_ALIAS_MAP: Dict[str, List[str]] = {
    "ATP5F1A": ["ATP5A1"], "ATP5F1B": ["ATP5B"], "ATP5F1C": ["ATP5C1"],
    "ATP5F1D": ["ATP5D"], "ATP5F1E": ["ATP5E"], "ATP5PB": ["ATP5F1"],
    "ATP5MC1": ["ATP5G1"], "ATP5MC2": ["ATP5G2"], "ATP5MC3": ["ATP5G3"],
    "ATP5PD": ["ATP5H"], "ATP5PF": ["ATP5J"], "ATP5PO": ["ATP5O"],
    "ATP5MF": ["ATP5J2"], "ATP5MG": ["ATP5L"], "ATP5ME": ["ATP5I"],
    "PRKN": ["PARK2"], "H2AX": ["H2AFX"], "TWNK": ["C10orf2"],
    "PRORP": ["KIAA0391"], "TOMM70": ["TOMM70A"], "ELAC2": ["HPC2"],
    "STAC3": ["STAC3"], "SRL": ["SRL"], "TRDN": ["TRDN"],
}

# ==============================================================================
# STATISTICAL UTILITIES
# ==============================================================================
def resolve_genes(expr_index, genes: Sequence[str]) -> List[str]:
    idx_set = set(expr_index)
    out, seen = [], set()
    for g in genes:
        if g in idx_set:
            if g not in seen:
                out.append(g); seen.add(g)
        else:
            for alt in HGNC_LEGACY_ALIAS_MAP.get(g, []):
                if alt in idx_set and alt not in seen:
                    out.append(alt); seen.add(alt)
                    break
    return out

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
        return {"g": np.nan, "se": np.nan, "p": np.nan, "n1": n1, "n0": n0, "diff": np.nan}
    m1, m0 = float(np.mean(a)), float(np.mean(b))
    v1, v0 = float(np.var(a, ddof=1)), float(np.var(b, ddof=1))
    sp = math.sqrt(((n1 - 1) * v1 + (n0 - 1) * v0) / (n1 + n0 - 2))
    if sp == 0:
        return {"g": 0.0, "se": np.nan, "p": 1.0, "n1": n1, "n0": n0, "diff": m1 - m0}
    df = n1 + n0 - 2
    J = 1.0 - 3.0 / (4.0 * df - 1.0)
    g = J * (m1 - m0) / sp
    se = math.sqrt((n1 + n0) / (n1 * n0) + (g ** 2) / (2.0 * (n1 + n0)))
    _, p = stats.ttest_ind(a, b, equal_var=False)
    return {"g": float(g), "se": float(se), "p": float(p), "n1": n1, "n0": n0, "diff": float(m1 - m0)}

def paired_dz(x_post: Sequence[float], x_pre: Sequence[float]) -> Dict[str, float]:
    a = np.asarray(x_post, dtype=float)
    b = np.asarray(x_pre, dtype=float)
    ok = np.isfinite(a) & np.isfinite(b)
    d = a[ok] - b[ok]
    n = len(d)
    if n < 3:
        return {"dz": np.nan, "se": np.nan, "p": np.nan, "n": n, "mean_diff": np.nan}
    sd = float(np.std(d, ddof=1))
    md = float(np.mean(d))
    if sd == 0:
        return {"dz": 0.0, "se": np.nan, "p": 1.0, "n": n, "mean_diff": md}
    dz = md / sd
    se = math.sqrt(1.0 / n + (dz ** 2) / (2.0 * n))
    _, p = stats.ttest_1samp(d, 0.0)
    return {"dz": float(dz), "se": float(se), "p": float(p), "n": n, "mean_diff": md}

def ols_fit(y: np.ndarray, X: np.ndarray, names: Sequence[str]) -> Dict[str, Any]:
    y = np.asarray(y, dtype=float)
    X = np.asarray(X, dtype=float)
    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    y, X = y[ok], X[ok]
    n, p = X.shape
    if n <= p + 1:
        return {"n": n, "r2": np.nan, "params": {k: {"beta": np.nan, "se": np.nan, "p": np.nan} for k in names}}
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    df = n - p
    s2 = float(np.sum(resid ** 2) / df)
    cov = s2 * np.linalg.pinv(X.T @ X)
    se = np.sqrt(np.maximum(np.diag(cov), 1e-30))
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df)
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else np.nan
    return {
        "n": int(n),
        "r2": float(r2),
        "params": {
            names[i]: {"beta": float(beta[i]), "se": float(se[i]), "t": float(tval[i]), "p": float(pval[i])}
            for i in range(p)
        },
    }

def log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    arr = counts_df.astype(float).clip(lower=0.0)
    lib = arr.sum(axis=0).replace(0, np.nan)
    cpm = arr.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)

def score_module_z(expr_df: pd.DataFrame, genes: Sequence[str], ref_cols: Optional[Sequence[str]] = None) -> Tuple[pd.Series, List[str]]:
    found = resolve_genes(expr_df.index, genes)
    if len(found) == 0:
        return pd.Series(np.nan, index=expr_df.columns), []
    sub = expr_df.loc[found].astype(float)
    ref = sub[list(ref_cols)] if ref_cols is not None else sub
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0, skipna=True), found

def complex_imbalance_shared_ref(
    expr_df: pd.DataFrame,
    genes: Sequence[str],
    ref_cols: Optional[Sequence[str]] = None,
    min_subunits: int = 3,
) -> Tuple[pd.Series, pd.Series, List[str]]:
    """Shared-reference individual stoichiometric imbalance D_{complex,i} = std_g(z_{g,i})."""
    found = resolve_genes(expr_df.index, genes)
    if len(found) < min_subunits:
        nan_s = pd.Series(np.nan, index=expr_df.columns)
        return nan_s, nan_s, found
    sub = expr_df.loc[found].astype(float)
    ref = sub[list(ref_cols)] if ref_cols is not None else sub
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    abund = z.mean(axis=0, skipna=True)
    # Require >= min_subunits non-NaN per sample
    n_obs = z.notna().sum(axis=0)
    imb = z.std(axis=0, ddof=1, skipna=True)
    imb[n_obs < min_subunits] = np.nan
    abund[n_obs < min_subunits] = np.nan
    return abund, imb, found

def load_uniprot_map() -> Dict[str, str]:
    p = DATA / "uniprot_human_reviewed.tsv"
    if not p.exists():
        return {}
    df = pd.read_csv(p, sep="\t")
    mp = {}
    for _, row in df.iterrows():
        eid = str(row.get("Entry Name", "")).strip()
        gp = str(row.get("Gene Names (primary)", "")).strip()
        acc = str(row.get("Entry", "")).strip()
        if eid and gp and gp != "nan":
            mp[eid] = gp.split()[0]
        if acc and gp and gp != "nan":
            mp[acc] = gp.split()[0]
    return mp

def parse_series_meta(path: Path) -> pd.DataFrame:
    meta_rows: Dict[str, List[str]] = {}
    char_idx = 0
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = line.rstrip("\r\n").split("\t")
                key = parts[0].replace("!Sample_", "")
                vals = [v.strip('"') for v in parts[1:]]
                if key == "characteristics_ch1":
                    char_idx += 1
                    key = f"char_{char_idx}"
                meta_rows[key] = vals
    if not meta_rows:
        return pd.DataFrame()
    n = max(len(v) for v in meta_rows.values())
    for k in list(meta_rows.keys()):
        if len(meta_rows[k]) < n:
            meta_rows[k] += [""] * (n - len(meta_rows[k]))
    return pd.DataFrame(meta_rows)

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(131072), b""):
            h.update(chunk)
    return h.hexdigest()

def save_json(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=2, default=lambda o: None if isinstance(o, float) and not math.isfinite(o) else str(o))
