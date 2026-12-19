#!/usr/bin/env python3
"""
Programme EC-2026 — Study Suite 108G Core Library (v1.0.0)
Governance: ENTER-SIS 4.2 | PUBLIC_DATA_ONLY=True | CONTROLLED_ACCESS_DATA=False
SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False | BAR_INCREMENT=0 | bot_MISS != 0.0
DONOR_IS_BIOLOGICAL_REPLICATE=True | REQUIRE_FROZEN_VALIDATION_MODULES=True
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import math
import os
import re
import subprocess
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import requests
from scipy import optimize, stats

UA_STRING = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
UA_HEADER = {"User-Agent": UA_STRING}

BASE = Path(os.environ.get("EC108G_BASE", os.environ.get("ENTER_108G_ROOT", "."))).resolve()
CACHE = Path(os.environ.get("EC108G_CACHE", "results/108G")).resolve()
RES = Path(os.environ.get("EC108G_RES", str(BASE / "results"))).resolve()
FIGS = Path(os.environ.get("EC108G_FIGS", str(BASE / "figures"))).resolve()
for _d in (BASE, CACHE, RES, FIGS):
    _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE_CONTRACT = {
    "programme": "EC-2026 Suite 108G",
    "governance_version": "ENTER-SIS 4.2",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "BAR_INCREMENT": 0,
    "BH_FDR_THRESHOLD": 0.05,
    "MISSING_IS_ZERO": False,
    "DONOR_IS_BIOLOGICAL_REPLICATE": True,
    "ALLOW_SINGLE_CELL_PSEUDOREPLICATION": False,
    "REQUIRE_FROZEN_VALIDATION_MODULES": True,
    "BATCH_COLLINEARITY_CRAMERS_V_MAX": 0.85,
    "PALINDROME_EAF_EXCLUDE": [0.42, 0.58],
    "REQUIRE_SHA256_MANIFEST": True,
}

# ==============================================================================
# FROZEN MODULES, COMPLEXES & TARGETS (INHERITED VERBATIM FROM 108C/108D/108F)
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

NUCLEAR_PANELS_108F: Dict[str, List[str]] = {
    "Nuclear_Lamina": ["LMNA", "LMNB1", "LMNB2"],
    "Nuclear_Envelope": ["EMD", "LBR", "LEMD2", "TMPO"],
    "LINC_Complex": ["SUN1", "SUN2", "SYNE1", "SYNE2"],
    "Nuclear_Pore": ["NUP50", "NUP54", "NUP62", "NUP85", "NUP88", "NUP93", "NUP98", "NUP107", "NUP133", "NUP153", "NUP155", "NUP160", "NUP205", "NUP210", "TPR"],
    "Nuclear_Transport": ["RAN", "RANBP1", "XPO1", "KPNA2", "KPNB1"],
}

MITO_COMPLEXES_108F: Dict[str, List[str]] = {
    "Complex_I": ["NDUFA1", "NDUFA2", "NDUFA4", "NDUFA6", "NDUFA9", "NDUFB8", "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2"],
    "Complex_II": ["SDHA", "SDHB", "SDHC", "SDHD"],
    "Complex_III": ["UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB", "UQCRQ", "UQCRH", "CYC1", "UQCR10", "UQCR11"],
    "Complex_IV": ["COX4I1", "COX5A", "COX5B", "COX6A2", "COX6B1", "COX6C", "COX7A1", "COX7C", "COX8A", "MT-CO1", "MT-CO2"],
    "ATP_Synthase": ["ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5F1E", "ATP5PB", "ATP5MC1", "ATP5MC2", "ATP5MC3", "ATP5PD", "ATP5PF", "ATP5PO", "ATP5MF", "ATP5MG", "ATP5ME"],
    "Mito_Ribosome": ["MRPL1", "MRPL2", "MRPL3", "MRPL4", "MRPL11", "MRPL12", "MRPL15", "MRPS5", "MRPS7", "MRPS9", "MRPS12", "MRPS15"],
}

REPLICATION_PANEL_9: Dict[str, List[str]] = {
    "A16_OXPHOS": MODULES_30["A16_OXPHOS"],
    "A08_Nuclear_Lamina": MODULES_30["A08_Nuclear_Lamina"],
    "Nuclear_Pore": NUCLEAR_PANELS_108F["Nuclear_Pore"],
    "ATP_Synthase": MITO_COMPLEXES_108F["ATP_Synthase"],
    "SR_Calcium": MODULES_30["A22_Calcium_Handling"],
    "Lysosomal_TFEB": MODULES_30["A18_Autophagy"],
    "NAD_Balance": MODULES_30["A09_NAD_Salvage"],
    "MitoRNA_Maintenance": MODULES_30["A15_MitoRNA_Maintenance"],
    "Spliceosome_Core": ["SF3B1", "SF3B2", "SF3B3", "SF3A1", "SF3A2", "SF3A3", "PRPF8", "SNRNP200", "SNRNP70", "U2AF1", "U2AF2", "SNRPB"],
    "CCT_TRiC": MODULES_30["A19_Chaperonin_CCT"],
    "A28_Cellular_Senescence": MODULES_30["A28_Cellular_Senescence"],
    "A29_Chromatin_Maintenance": MODULES_30["A29_Chromatin_Maintenance"],
    "cGAS_STING_IFN": ["CGAS", "STING1", "TMEM173", "MB21D1", "IRF3", "IRF7", "STAT1", "ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "IFI44L"],
}

# 17 Priority Targets from 108FvS + SOCE/Centenarian loci with verified GRCh38 coordinates
TARGETS_17_META: Dict[str, Dict[str, Any]] = {
    "LMNA":    {"ensg": "ENSG00000160789", "chr": "1",  "tss": 156082573, "grade_108f": "A+", "axis": "A08_Nuclear_Lamina"},
    "LMNB1":   {"ensg": "ENSG00000113368", "chr": "5",  "tss": 126776566, "grade_108f": "A",  "axis": "A08_Nuclear_Lamina"},
    "NUP93":   {"ensg": "ENSG00000102900", "chr": "16", "tss": 56727536,  "grade_108f": "A",  "axis": "A08_Nuclear_Pore"},
    "NUP153":  {"ensg": "ENSG00000124789", "chr": "6",  "tss": 17615270,  "grade_108f": "A",  "axis": "A08_Nuclear_Pore"},
    "ATP5F1A": {"ensg": "ENSG00000152234", "chr": "18", "tss": 46078556,  "grade_108f": "A",  "axis": "A16_OXPHOS"},
    "ATP5F1B": {"ensg": "ENSG00000110955", "chr": "12", "tss": 56638174,  "grade_108f": "A",  "axis": "A16_OXPHOS"},
    "NDUFS1":  {"ensg": "ENSG00000023228", "chr": "2",  "tss": 206122770, "grade_108f": "A",  "axis": "A16_OXPHOS"},
    "SRL":     {"ensg": "ENSG00000185739", "chr": "16", "tss": 4242283,   "grade_108f": "B",  "axis": "A22_SR_Calcium"},
    "ATP2A1":  {"ensg": "ENSG00000196296", "chr": "16", "tss": 28878577,  "grade_108f": "B",  "axis": "A22_SR_Calcium"},
    "PDCD1":   {"ensg": "ENSG00000188389", "chr": "2",  "tss": 241858894, "grade_108f": "B",  "axis": "A25_Checkpoints"},
    "LAG3":    {"ensg": "ENSG00000089692", "chr": "12", "tss": 6772520,   "grade_108f": "B",  "axis": "A25_Checkpoints"},
    "NFKB1":   {"ensg": "ENSG00000109320", "chr": "4",  "tss": 102501330, "grade_108f": "B",  "axis": "A26_Inflammatory"},
    "EIF5A":   {"ensg": "ENSG00000132507", "chr": "17", "tss": 7306811,   "grade_108f": "C",  "axis": "A14_Hypusination"},
    "DOHH":    {"ensg": "ENSG00000129932", "chr": "19", "tss": 3491292,   "grade_108f": "C",  "axis": "A14_Hypusination"},
    "ODC1":    {"ensg": "ENSG00000115758", "chr": "2",  "tss": 10440021,  "grade_108f": "C",  "axis": "A12_Polyamine"},
    "TCP1":    {"ensg": "ENSG00000120438", "chr": "6",  "tss": 159774870, "grade_108f": "D",  "axis": "A19_CCT_TRiC"},
    "NAMPT":   {"ensg": "ENSG00000105835", "chr": "7",  "tss": 106285161, "grade_108f": "M",  "axis": "A09_NAD_Salvage"},
    # Additional 108G SOCE & Centenarian Checkpoint loci
    "STIM1":   {"ensg": "ENSG00000167323", "chr": "11", "tss": 3855495,   "grade_108f": "B+", "axis": "A22_SOCE"},
    "ORAI1":   {"ensg": "ENSG00000276045", "chr": "12", "tss": 121626794, "grade_108f": "B+", "axis": "A22_SOCE"},
    "ATP2A2":  {"ensg": "ENSG00000174437", "chr": "12", "tss": 110281376, "grade_108f": "B+", "axis": "A22_SOCE"},
    "JPH2":    {"ensg": "ENSG00000149596", "chr": "20", "tss": 44188894,  "grade_108f": "B+", "axis": "A22_SOCE"},
    "CACNA1S": {"ensg": "ENSG00000081248", "chr": "1",  "tss": 201112708, "grade_108f": "B+", "axis": "A22_SOCE"},
    "TCF7":    {"ensg": "ENSG00000081059", "chr": "5",  "tss": 134114575, "grade_108f": "B",  "axis": "A24_Immune"},
    "CD28":    {"ensg": "ENSG00000178562", "chr": "2",  "tss": 203706475, "grade_108f": "B",  "axis": "A25_Checkpoints"},
    "IL7R":    {"ensg": "ENSG00000168685", "chr": "5",  "tss": 35856977,  "grade_108f": "B",  "axis": "A24_Immune"},
}

CENTENARIAN_6_CPGS: Dict[str, str] = {
    "cg07281781": "PDCD1",
    "cg21583111": "NFKB1",
    "cg06175418": "TCF7",
    "cg20725586": "CD28",
    "cg01820374": "LAG3",
    "cg12224417": "IL7R",
}

ALIAS_TO_CANONICAL: Dict[str, str] = {
    "ATP5A1": "ATP5F1A", "ATP5B": "ATP5F1B", "ATP5C1": "ATP5F1C", "ATP5D": "ATP5F1D",
    "ATP5E": "ATP5F1E", "ATP5F1": "ATP5PB", "ATP5G1": "ATP5MC1", "ATP5G2": "ATP5MC2",
    "ATP5G3": "ATP5MC3", "ATP5H": "ATP5PD", "ATP5J": "ATP5PF", "ATP5O": "ATP5PO",
    "ATP5J2": "ATP5MF", "ATP5L": "ATP5MG", "ATP5I": "ATP5ME",
    "PARK2": "PRKN", "H2AFX": "H2AX", "C10ORF2": "TWNK", "PEO1": "TWNK",
    "MCART1": "SLC25A51", "KIAA0391": "PRORP", "MRPP3": "PRORP",
    "MRPP1": "TRMT10C", "RG9MTD1": "TRMT10C", "C2ORF56": "TRMT61B",
    "IL8": "CXCL8", "C14ORF156": "SLIRP", "MRE11A": "MRE11",
    "TMEM173": "STING1", "MB21D1": "CGAS", "TOMM70A": "TOMM70",
}

# ==============================================================================
# PROVENANCE, DOWNLOAD & PARSING HELPERS
# ==============================================================================
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download_file(url: str, dest: Path, timeout: int = 120, retries: int = 3) -> Path:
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

def curl_download(url: str, dest: Path, timeout: int = 180) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    cmd = [
        "curl", "-4", "--http1.1", "-fSL", "-A", UA_STRING,
        "--retry", "3", "--retry-delay", "2",
        "--max-time", str(timeout),
        "-o", str(tmp), url,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        if tmp.exists():
            tmp.unlink()
        raise RuntimeError(f"curl failed ({res.returncode}) for {url}: {res.stderr.strip()[:200]}")
    tmp.replace(dest)
    return dest

def harmonize_gene_index(df: pd.DataFrame, agg: str = "mean") -> pd.DataFrame:
    idx = df.index.astype(str).str.strip().str.upper()
    mapped = idx.map(lambda s: ALIAS_TO_CANONICAL.get(s, s))
    out = df.copy()
    out.index = mapped
    if out.index.has_duplicates:
        out = out.groupby(level=0).sum(min_count=1) if agg == "sum" else out.groupby(level=0).mean()
    return out

def resolve_genes(expr_index, genes: Sequence[str]) -> List[str]:
    idx_set = set(str(x).upper() for x in expr_index)
    out, seen = [], set()
    for g in genes:
        gu = g.upper()
        if gu in idx_set and gu not in seen:
            out.append(gu); seen.add(gu)
        else:
            for alt, canon in ALIAS_TO_CANONICAL.items():
                if canon == gu and alt in idx_set and alt not in seen:
                    out.append(alt); seen.add(alt)
                    break
    return out

def log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    arr = counts_df.astype(float).clip(lower=0.0)
    lib = arr.sum(axis=0).replace(0, np.nan)
    return np.log2(arr.div(lib, axis=1) * 1e6 + 1.0)

def score_module_z(expr_df: pd.DataFrame, genes: Sequence[str], ref_cols: Optional[Sequence[str]] = None) -> Tuple[pd.Series, List[str]]:
    df_u = expr_df.copy()
    df_u.index = df_u.index.astype(str).str.upper()
    found = resolve_genes(df_u.index, genes)
    if len(found) == 0:
        return pd.Series(np.nan, index=df_u.columns), []
    sub = df_u.loc[found].astype(float)
    if sub.index.has_duplicates:
        sub = sub.groupby(level=0).mean()
    ref = sub[list(ref_cols)] if ref_cols is not None else sub
    mu = ref.mean(axis=1)
    sd = ref.std(axis=1, ddof=1).replace(0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0)
    return z.mean(axis=0, skipna=True), found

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
                    key = f"{key}_{idx}"
                rows[key] = vals
    if not rows:
        return pd.DataFrame()
    n = max(len(v) for v in rows.values())
    df = pd.DataFrame({k: (v + [""] * (n - len(v))) for k, v in rows.items()})
    if "Sample_geo_accession" in df.columns:
        df = df.set_index("Sample_geo_accession", drop=False)
    return df

# ==============================================================================
# STATISTICAL UTILITIES (ENTER-SIS 4.2)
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

def dl_meta(effects: Sequence[float], ses: Sequence[float]) -> Dict[str, float]:
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[ok], s[ok]
    k = len(y)
    if k == 0:
        return {"k": 0, "beta": np.nan, "se": np.nan, "z": np.nan, "p": np.nan, "I2": np.nan, "tau2": np.nan, "dir_conc": np.nan}
    if k == 1:
        z = y[0] / s[0]
        return {"k": 1, "beta": float(y[0]), "se": float(s[0]), "z": float(z), "p": float(2 * stats.norm.sf(abs(z))), "I2": 0.0, "tau2": 0.0, "dir_conc": 1.0}
    w = 1.0 / (s ** 2)
    mu_fe = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * ((y - mu_fe) ** 2)))
    df = k - 1
    C = float(np.sum(w) - np.sum(w ** 2) / np.sum(w))
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = math.sqrt(1.0 / float(np.sum(w_re)))
    z = mu_re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = max(0.0, (Q - df) / Q * 100.0) if Q > 0 else 0.0
    dir_conc = float(max(np.mean(y > 0), np.mean(y < 0)))
    return {"k": k, "beta": mu_re, "se": se_re, "z": float(z), "p": p, "I2": float(I2), "tau2": float(tau2), "dir_conc": dir_conc}

def wakefield_coloc(b1: np.ndarray, se1: np.ndarray, b2: np.ndarray, se2: np.ndarray,
                    W1: float = 0.04, W2: float = 0.04,
                    p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5) -> Dict[str, float]:
    """Exact Wakefield ABF two-trait colocalization (Giambartolomei 2014)."""
    ok = np.isfinite(b1) & np.isfinite(se1) & (se1 > 0) & np.isfinite(b2) & np.isfinite(se2) & (se2 > 0)
    b1, se1, b2, se2 = b1[ok], se1[ok], b2[ok], se2[ok]
    if len(b1) < 5:
        return {"n_snps": int(len(b1)), "PP.H0": np.nan, "PP.H1": np.nan, "PP.H2": np.nan, "PP.H3": np.nan, "PP.H4": np.nan}
    v1, v2 = se1 ** 2, se2 ** 2
    r1, r2 = W1 / (W1 + v1), W2 / (W2 + v2)
    z1, z2 = b1 / se1, b2 / se2
    l1 = 0.5 * (np.log(1.0 - r1) + r1 * (z1 ** 2))
    l2 = 0.5 * (np.log(1.0 - r2) + r2 * (z2 ** 2))
    lsum = l1 + l2

    def logsum(x):
        m = np.max(x)
        return float(m + np.log(np.sum(np.exp(x - m))))

    lh0 = 0.0
    lh1 = math.log(p1) + logsum(l1)
    lh2 = math.log(p2) + logsum(l2)
    # H3 = sum_{i != j} exp(l1_i + l2_j) = exp(logsum(l1)+logsum(l2)) - exp(logsum(l1+l2))
    l_prod = logsum(l1) + logsum(l2)
    l_diag = logsum(lsum)
    diff = l_prod + math.log(max(1.0 - math.exp(min(0.0, l_diag - l_prod)), 1e-300))
    lh3 = math.log(p1) + math.log(p2) + diff
    lh4 = math.log(p12) + l_diag
    all_l = np.array([lh0, lh1, lh2, lh3, lh4])
    all_l -= np.max(all_l)
    pp = np.exp(all_l)
    pp /= np.sum(pp)
    return {"n_snps": int(len(b1)), "PP.H0": float(pp[0]), "PP.H1": float(pp[1]), "PP.H2": float(pp[2]), "PP.H3": float(pp[3]), "PP.H4": float(pp[4])}

def save_json(obj: Any, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2, default=str)

def log_bot_miss(study_id: str, dataset: str, reason: str, ledger_path: Optional[Path] = None) -> None:
    p = ledger_path or (RES / "108G_BOT_MISS_LEDGER.json")
    cur = []
    if p.exists():
        try:
            cur = json.loads(p.read_text())
        except Exception:
            cur = []
    cur.append({"study": study_id, "dataset": dataset, "reason": reason, "timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    save_json(cur, p)
