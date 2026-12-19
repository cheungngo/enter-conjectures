#!/usr/bin/env python3
"""
Programme EC-2026-108Dv — Shared Core Library (v3.0.0)
Governance: ENTER-SIS 4.0 | PUBLIC_DATA_ONLY=true | BAR_INCREMENT=0 | bot_MISS != 0.0
Implements all 20 mandatory methodological upgrades (D-A01..D-A20).
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
import re
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import optimize, stats

UA_HEADER = {
    "User-Agent": "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
}

BASE = Path(os.environ.get("EC108DV_BASE", str(Path.cwd() / "EC2026_108Dv"))).resolve()
RAW = BASE / "01_raw_public_data"
PROC = BASE / "02_processed_data"
REG = BASE / "00_registry"
STUDIES = BASE / "studies"
FIGS = BASE / "figures"
CODE = BASE / "code"
PREV_108CV = Path("./EC2026_108Dv")

for _d in (RAW, PROC, REG, STUDIES, FIGS, CODE):
    _d.mkdir(parents=True, exist_ok=True)

# ==============================================================================
# FROZEN 30 DISCOVERY MODULES (A01-A30) + 12 LEGACY MODULES + 15 COMPLEXES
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

# Non-overlapping proliferation marker set (for 108DvA/E sensitivity excluding PCNA/MCM)
PROLIF_NONOVERLAP = ["MKI67", "TOP2A", "CDK1", "CCNB1", "BUB1", "AURKB", "E2F1", "BIRC5", "UBE2C", "CDC20", "CCNA2", "PLK1"]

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

# Canonical HGNC legacy alias map -> modern symbol (fixes ATP_Synthase & older platforms!)
ALIAS_TO_CANONICAL: Dict[str, str] = {
    "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5C1": "ATP5F1C", "ATP5D": "ATP5F1D",
    "ATP5E": "ATP5F1E", "ATP5F1": "ATP5PB", "ATP5G1": "ATP5MC1", "ATP5H": "ATP5PD",
    "ATP5J": "ATP5PF", "ATP5O": "ATP5PO",
    "PARK2": "PRKN", "H2AFX": "H2AX", "C10ORF2": "TWNK", "PEO1": "TWNK",
    "MCART1": "SLC25A51", "KIAA0391": "PRORP", "MRPP3": "PRORP",
    "MRPP1": "TRMT10C", "RG9MTD1": "TRMT10C", "C2ORF56": "TRMT61B",
    "IL8": "CXCL8", "C14ORF156": "SLIRP", "MRE11A": "MRE11",
    "C19ORF10": "MYDGF", "BIRC5": "BIRC5", "C9ORF72": "C9ORF72",
    "NDUFA4": "NDUFA4", "COXFA4": "NDUFA4", "C1ORF163": "COA7",
    "SRL": "SRL", "SARCALUMENIN": "SRL",
}

ALL_TARGET_GENES: List[str] = sorted(set(
    [g for gl in MODULES_30.values() for g in gl]
    + [g for gl in MODULES_12.values() for g in gl]
    + [g for gl in PROTEIN_COMPLEXES_15.values() for g in gl]
    + PROLIF_NONOVERLAP
    + list(ALIAS_TO_CANONICAL.keys())
    + ["PAX7", "MYF5", "PDGFRA", "PECAM1", "PTPRC", "COL1A1", "COL1A2", "DCN", "LUM", "VIM", "ACTA2", "CD68", "CD14", "MS4A1", "GNLY", "TTN", "NEB", "CKM", "MB", "GAPDH", "ACTB"]
))


def harmonize_gene_index(df: pd.DataFrame, agg: str = "mean") -> pd.DataFrame:
    """Map legacy HGNC aliases to canonical symbols without silent zero-fill."""
    idx = df.index.astype(str).str.strip().str.upper()
    mapped = idx.map(lambda s: ALIAS_TO_CANONICAL.get(s, s))
    out = df.copy()
    out.index = mapped
    if out.index.has_duplicates:
        if agg == "sum":
            out = out.groupby(level=0).sum(min_count=1)
        else:
            out = out.groupby(level=0).mean()
    return out


# ==============================================================================
# PROVENANCE, HTTP DOWNLOAD & PARSING HELPERS
# ==============================================================================
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download_file(url: str, dest: Path, timeout: int = 90, retries: int = 4) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    last_err = None
    for attempt in range(retries):
        try:
            r = requests.get(url, headers=UA_HEADER, stream=True, timeout=timeout, allow_redirects=True)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2.0 * (attempt + 1))
                last_err = RuntimeError(f"HTTP {r.status_code} for {url}")
                continue
            r.raise_for_status()
            tmp = dest.with_suffix(dest.suffix + ".part")
            with open(tmp, "wb") as f:
                for chunk in r.iter_content(chunk_size=1 << 18):
                    if chunk:
                        f.write(chunk)
            tmp.replace(dest)
            return dest
        except Exception as e:
            last_err = e
            time.sleep(2.0 * (attempt + 1))
    raise RuntimeError(f"Download failed for {url}: {last_err}")


def parse_series_meta(path: Path) -> pd.DataFrame:
    rows: Dict[str, List[str]] = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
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
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_tab = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_tab:
                lines.append(line)
    df = pd.read_csv(io.StringIO("".join(lines)), sep="\t", low_memory=False)
    df.columns = [c.strip('"') for c in df.columns]
    df.iloc[:, 0] = df.iloc[:, 0].astype(str).str.strip('"')
    return df.set_index(df.columns[0])


# ==============================================================================
# STATISTICAL PRIMITIVES (ENTER-SIS 4.0 COMPLIANT)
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


def log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    """Preserves NaN missingness (never fillna(0.0))."""
    num = counts_df.apply(pd.to_numeric, errors="coerce")
    lib = num.sum(axis=0, min_count=1).replace(0, np.nan)
    cpm = num.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def score_module_z(expr_df: pd.DataFrame, genes: Sequence[str], ref_cols: Optional[Sequence[str]] = None, min_genes: int = 2) -> Tuple[pd.Series, int]:
    present = [g for g in genes if g in expr_df.index]
    if len(present) < min_genes:
        return pd.Series(np.nan, index=expr_df.columns), len(present)
    sub = expr_df.loc[present]
    ref = sub[ref_cols] if ref_cols is not None else sub
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0), len(present)


def complex_imbalance_shared_ref(expr_df: pd.DataFrame, genes: Sequence[str], ref_cols: Sequence[str]) -> Tuple[pd.Series, pd.Series, pd.Series, int]:
    """
    Returns (D_imbalance_SD, mean_Z_abundance, log_ratio_dispersion, n_present).
    Standardizes subunits against fixed ref_cols; also computes scale-free pairwise log-ratio SD.
    """
    present = [g for g in genes if g in expr_df.index]
    if len(present) < 3:
        nan_s = pd.Series(np.nan, index=expr_df.columns)
        return nan_s, nan_s, nan_s, len(present)
    sub = expr_df.loc[present]
    ref = sub[ref_cols]
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    d_imb = z.std(axis=0, ddof=1)
    mean_z = z.mean(axis=0)
    # Reference-free within-sample subunit centered log-ratio SD (sub - sample_median_of_complex)
    centered = sub.sub(sub.median(axis=0), axis=1)
    ref_centered_med = centered[ref_cols].median(axis=1)
    lr_disp = centered.sub(ref_centered_med, axis=0).std(axis=0, ddof=1)
    return d_imb, mean_z, lr_disp, len(present)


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


def paired_dz(x_post: Sequence[float], x_pre: Sequence[float], exact_perm: bool = True, n_perm: int = 10000, seed: int = 108) -> Dict[str, float]:
    a = np.asarray(x_post, dtype=float)
    b = np.asarray(x_pre, dtype=float)
    m = np.isfinite(a) & np.isfinite(b)
    diff = a[m] - b[m]
    n = len(diff)
    if n < 3:
        return {"dz": np.nan, "mean_diff": np.nan, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "p_perm": np.nan, "n_pairs": n}
    md = float(np.mean(diff))
    sd = float(np.std(diff, ddof=1))
    if sd < 1e-12:
        return {"dz": 0.0, "mean_diff": md, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": 1.0, "p_perm": 1.0, "n_pairs": n}
    dz = md / sd
    se = float(math.sqrt(1.0 / n + (dz ** 2) / (2 * n)))
    _, p = stats.ttest_rel(a[m], b[m])
    # Exact sign-flip permutation for n <= 13 (<= 8192 flips), else Monte Carlo
    if exact_perm and n <= 13:
        signs = np.array(np.meshgrid(*([[-1, 1]] * n))).T.reshape(-1, n)
        null_means = (signs * diff).mean(axis=1)
        p_perm = float(np.mean(np.abs(null_means) >= abs(md) - 1e-12))
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1.0, 1.0], size=(n_perm, n))
        null_means = (signs * diff).mean(axis=1)
        p_perm = float((np.sum(np.abs(null_means) >= abs(md) - 1e-12) + 1) / (n_perm + 1))
    return {"dz": float(dz), "mean_diff": md, "se": se, "ci_lo": dz - 1.96 * se, "ci_hi": dz + 1.96 * se, "p": float(p), "p_perm": p_perm, "n_pairs": n}


def tost_equivalence(beta: float, se: float, df: int, bound: float = 0.01) -> Dict[str, Any]:
    """Two One-Sided Tests (TOST) for equivalence within [-bound, +bound] (fixes D-A06)."""
    if not (np.isfinite(beta) and np.isfinite(se) and se > 0 and df > 0):
        return {"p_tost": np.nan, "equivalent": False, "bound": bound}
    t_lo = (beta - (-bound)) / se
    t_hi = (bound - beta) / se
    p_lo = float(stats.t.sf(t_lo, df=df))
    p_hi = float(stats.t.sf(t_hi, df=df))
    p_tost = max(p_lo, p_hi)
    return {"p_tost": p_tost, "equivalent": bool(p_tost < 0.05), "bound": bound}


def ols_fit(y: np.ndarray, X: np.ndarray, col_names: Sequence[str]) -> Dict[str, Any]:
    m = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    yv, Xv = y[m], X[m]
    n, p = Xv.shape
    if n <= p + 2:
        return {"n": int(n), "df": int(max(n - p, 0)), "r2": np.nan, "coefs": {c: {"beta": np.nan, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "t": np.nan, "p": np.nan} for c in col_names}}
    XtX_inv = np.linalg.pinv(Xv.T @ Xv)
    beta = XtX_inv @ (Xv.T @ yv)
    resid = yv - Xv @ beta
    df = n - p
    s2 = float(np.sum(resid ** 2) / df)
    se = np.sqrt(np.maximum(np.diag(XtX_inv) * s2, 1e-18))
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=df)
    ss_tot = float(np.sum((yv - np.mean(yv)) ** 2))
    r2 = 1.0 - float(np.sum(resid ** 2)) / ss_tot if ss_tot > 0 else np.nan
    coefs = {}
    for i, cname in enumerate(col_names):
        coefs[cname] = {
            "beta": float(beta[i]), "se": float(se[i]),
            "ci_lo": float(beta[i] - 1.96 * se[i]), "ci_hi": float(beta[i] + 1.96 * se[i]),
            "t": float(tval[i]), "p": float(pval[i]),
        }
    return {"n": int(n), "df": int(df), "r2": float(r2), "coefs": coefs}


def dersimonian_laird(effects: Sequence[float], ses: Sequence[float], labels: Optional[Sequence[str]] = None) -> Dict[str, Any]:
    eff = np.asarray(effects, dtype=float)
    se = np.asarray(ses, dtype=float)
    valid = np.isfinite(eff) & np.isfinite(se) & (se > 0)
    eff, se = eff[valid], se[valid]
    k = len(eff)
    if k == 0:
        return {"k": 0, "pooled": np.nan, "se": np.nan, "ci_lo": np.nan, "ci_hi": np.nan, "p": np.nan, "Q": np.nan, "I2": np.nan, "tau2": np.nan, "pi_lo": np.nan, "pi_hi": np.nan, "dir_concordance": np.nan, "loo_stable": False}
    if k == 1:
        z = eff[0] / se[0]
        p = float(2 * stats.norm.sf(abs(z)))
        return {"k": 1, "pooled": float(eff[0]), "se": float(se[0]), "ci_lo": float(eff[0] - 1.96 * se[0]), "ci_hi": float(eff[0] + 1.96 * se[0]), "p": p, "Q": 0.0, "I2": 0.0, "tau2": 0.0, "pi_lo": np.nan, "pi_hi": np.nan, "dir_concordance": 1.0, "loo_stable": False}
    w = 1.0 / (se ** 2)
    mu_fe = float(np.sum(w * eff) / np.sum(w))
    Q = float(np.sum(w * (eff - mu_fe) ** 2))
    df = k - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    w_re = 1.0 / (se ** 2 + tau2)
    mu_re = float(np.sum(w_re * eff) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z = mu_re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    # 95% prediction interval (t-distribution df=k-2 if k>=3)
    if k >= 3:
        t_crit = float(stats.t.ppf(0.975, df=k - 2))
        pi_half = t_crit * math.sqrt(tau2 + se_re ** 2)
        pi_lo, pi_hi = mu_re - pi_half, mu_re + pi_half
    else:
        pi_lo, pi_hi = np.nan, np.nan
    sgn = 1.0 if mu_re >= 0 else -1.0
    dir_conc = float(np.mean(np.sign(eff) == sgn))
    # Leave-one-out stability
    loo_same_sign = True
    if k >= 3:
        for i in range(k):
            m_i = np.arange(k) != i
            wi = 1.0 / (se[m_i] ** 2 + tau2)
            mui = float(np.sum(wi * eff[m_i]) / np.sum(wi))
            if np.sign(mui) != sgn:
                loo_same_sign = False
                break
    return {
        "k": int(k), "pooled": mu_re, "se": se_re,
        "ci_lo": mu_re - 1.96 * se_re, "ci_hi": mu_re + 1.96 * se_re,
        "p": p, "Q": Q, "I2": I2, "tau2": tau2,
        "pi_lo": float(pi_lo) if np.isfinite(pi_lo) else np.nan,
        "pi_hi": float(pi_hi) if np.isfinite(pi_hi) else np.nan,
        "dir_concordance": dir_conc, "loo_stable": loo_same_sign,
    }


def pgls_fit(y: np.ndarray, X: np.ndarray, V_phylo: np.ndarray, col_names: Sequence[str]) -> Dict[str, Any]:
    """
    Phylogenetic Generalized Least Squares (PGLS) with Pagel's lambda MLE in [0, 1].
    V(lambda) = lambda * V_phylo + (1 - lambda) * diag(V_phylo).
    """
    m = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    yv, Xv = y[m], X[m]
    V = V_phylo[np.ix_(m, m)].copy()
    n, p = Xv.shape
    if n <= p + 2:
        return {"n": int(n), "lambda": np.nan, "r2": np.nan, "coefs": {c: {"beta": np.nan, "se": np.nan, "p": np.nan} for c in col_names}}
    diag_V = np.diag(np.diag(V))

    def neg_loglik(lam: float) -> float:
        Vl = lam * V + (1.0 - lam) * diag_V + 1e-8 * np.eye(n)
        try:
            L = np.linalg.cholesky(Vl)
        except np.linalg.LinAlgError:
            return 1e12
        logdet = 2.0 * np.sum(np.log(np.diag(L)))
        Vi_X = np.linalg.solve(Vl, Xv)
        Vi_y = np.linalg.solve(Vl, yv)
        beta = np.linalg.pinv(Xv.T @ Vi_X) @ (Xv.T @ Vi_y)
        r = yv - Xv @ beta
        s2 = float((r @ np.linalg.solve(Vl, r)) / n)
        if s2 <= 1e-18:
            return 1e12
        return 0.5 * (n * math.log(2.0 * math.pi * s2) + logdet + n)

    res = optimize.minimize_scalar(neg_loglik, bounds=(0.0, 1.0), method="bounded")
    lam_hat = float(res.x)
    Vl = lam_hat * V + (1.0 - lam_hat) * diag_V + 1e-8 * np.eye(n)
    Vi_X = np.linalg.solve(Vl, Xv)
    Vi_y = np.linalg.solve(Vl, yv)
    XtViX_inv = np.linalg.pinv(Xv.T @ Vi_X)
    beta = XtViX_inv @ (Xv.T @ Vi_y)
    resid = yv - Xv @ beta
    df = n - p
    s2 = float((resid @ np.linalg.solve(Vl, resid)) / df)
    se = np.sqrt(np.maximum(np.diag(XtViX_inv) * s2, 1e-18))
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=df)
    coefs = {
        cname: {"beta": float(beta[i]), "se": float(se[i]), "ci_lo": float(beta[i] - 1.96 * se[i]), "ci_hi": float(beta[i] + 1.96 * se[i]), "t": float(tval[i]), "p": float(pval[i])}
        for i, cname in enumerate(col_names)
    }
    return {"n": int(n), "df": int(df), "lambda": lam_hat, "coefs": coefs}


def nested_ridge_cv(X: np.ndarray, y: np.ndarray, alphas: Sequence[float] = (0.1, 1.0, 10.0, 100.0, 1000.0), outer_k: int = 5, inner_k: int = 4, seed: int = 108) -> Dict[str, Any]:
    """
    Strictly nested CV Ridge regression (fixes D-A03 & D-A04):
    Feature standardization (mean/sd) is refit INSIDE every inner training fold.
    Rows/features with NaN are NOT silently zero-filled: any feature missing in training is excluded;
    samples with missing required features are dropped with explicit count reported.
    """
    valid_row = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    Xv, yv = X[valid_row], y[valid_row]
    n, p = Xv.shape
    if n < max(outer_k * 2, 10) or p == 0:
        return {"n_used": int(n), "n_dropped": int(len(y) - n), "r2": np.nan, "mae": np.nan, "rmse": np.nan, "rho": np.nan, "oof_pred": np.full(len(y), np.nan)}

    rng = np.random.default_rng(seed)
    idx = rng.permutation(n)
    folds = np.array_split(idx, outer_k)
    oof = np.full(n, np.nan)

    def _fit_pred_ridge(Xtr, ytr, Xte, alpha):
        mu = Xtr.mean(axis=0)
        sd = Xtr.std(axis=0)
        sd[sd < 1e-12] = 1.0
        Ztr = (Xtr - mu) / sd
        Zte = (Xte - mu) / sd
        y_mu = float(ytr.mean())
        yc = ytr - y_mu
        d = Ztr.shape[1]
        w = np.linalg.solve(Ztr.T @ Ztr + alpha * np.eye(d), Ztr.T @ yc)
        return y_mu + Zte @ w, mu, sd, y_mu, w

    chosen_alphas = []
    for k in range(outer_k):
        te_idx = folds[k]
        tr_idx = np.concatenate([folds[j] for j in range(outer_k) if j != k])
        # Inner CV
        in_folds = np.array_split(tr_idx, min(inner_k, len(tr_idx)))
        best_a, best_mse = alphas[0], float("inf")
        for a in alphas:
            mses = []
            for j in range(len(in_folds)):
                ite = in_folds[j]
                itr = np.concatenate([in_folds[m] for m in range(len(in_folds)) if m != j])
                pred_i, *_ = _fit_pred_ridge(Xv[itr], yv[itr], Xv[ite], a)
                mses.append(float(np.mean((yv[ite] - pred_i) ** 2)))
            if np.mean(mses) < best_mse:
                best_mse = float(np.mean(mses))
                best_a = a
        chosen_alphas.append(best_a)
        pred_o, *_ = _fit_pred_ridge(Xv[tr_idx], yv[tr_idx], Xv[te_idx], best_a)
        oof[te_idx] = pred_o

    # Fit final locked model on all valid training data using median chosen alpha
    final_alpha = float(np.median(chosen_alphas))
    _, mu_f, sd_f, ymu_f, w_f = _fit_pred_ridge(Xv, yv, Xv[:1], final_alpha)

    full_oof = np.full(len(y), np.nan)
    full_oof[valid_row] = oof
    metrics = regression_metrics(yv, oof)
    metrics.update({
        "n_used": int(n), "n_dropped": int(len(y) - n),
        "final_alpha": final_alpha, "model": {"mu": mu_f, "sd": sd_f, "y_mu": ymu_f, "w": w_f},
        "oof_pred": full_oof,
    })
    return metrics


def regression_metrics(y_true: Sequence[float], y_pred: Sequence[float]) -> Dict[str, float]:
    yt = np.asarray(y_true, dtype=float)
    yp = np.asarray(y_pred, dtype=float)
    m = np.isfinite(yt) & np.isfinite(yp)
    yt, yp = yt[m], yp[m]
    n = len(yt)
    if n < 3:
        return {"n": int(n), "mae": np.nan, "rmse": np.nan, "r2": np.nan, "pearson_r": np.nan, "spearman_rho": np.nan, "cal_intercept": np.nan, "cal_slope": np.nan}
    err = yp - yt
    mae = float(np.mean(np.abs(err)))
    rmse = float(math.sqrt(np.mean(err ** 2)))
    ss_res = float(np.sum(err ** 2))
    ss_tot = float(np.sum((yt - np.mean(yt)) ** 2))
    r2 = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan
    pr = float(stats.pearsonr(yt, yp)[0]) if np.std(yp) > 1e-12 and np.std(yt) > 1e-12 else np.nan
    sr = float(stats.spearmanr(yt, yp)[0]) if np.std(yp) > 1e-12 and np.std(yt) > 1e-12 else np.nan
    # Calibration slope/intercept: y_true ~ intercept + slope * y_pred
    if np.std(yp) > 1e-12:
        sl, ic = np.polyfit(yp, yt, 1)
    else:
        sl, ic = np.nan, np.nan
    return {"n": int(n), "mae": mae, "rmse": rmse, "r2": float(r2), "pearson_r": pr, "spearman_rho": sr, "cal_intercept": float(ic), "cal_slope": float(sl)}
