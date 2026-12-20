"""
Programme 083H — Core Governance, Modules, enter-genomics Bridges & Parsers
Version: 083H v1.0.0 | Governance: ENTER-SIS 4.3
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import os
import re
import sys
import zipfile
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------------------
# 1. Bind cheungngo/enter-genomics packages directly
# ---------------------------------------------------------------------------
ENTER_GENOMICS_ROOT = os.environ.get("ENTER_GENOMICS_ROOT", "")
ENTER_CONJECTURES_ROOT = os.environ.get("ENTER_CONJECTURES_ROOT", str(Path(__file__).resolve().parents[3]))

if ENTER_GENOMICS_ROOT and os.path.isdir(os.path.join(ENTER_GENOMICS_ROOT, "packages")):
    for _pkg in sorted(os.listdir(os.path.join(ENTER_GENOMICS_ROOT, "packages"))):
        _src = os.path.join(ENTER_GENOMICS_ROOT, "packages", _pkg, "src")
        if os.path.isdir(_src) and _src not in sys.path:
            sys.path.insert(0, _src)

import enter_core
import cgr_enter
import enter_cell
import enter_spatial
import enter_coloc
import enter_mr
import enter_fmap

# ---------------------------------------------------------------------------
# 2. ENTER-SIS 4.3 Governance Contract
# ---------------------------------------------------------------------------
GOVERNANCE_CONTRACT: Dict[str, Any] = {
    "PROGRAMME_ID": "083H",
    "PROGRAMME_VERSION": "1.0.0",
    "GOVERNANCE_SPEC": "ENTER-SIS 4.3",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "REQUEST_ONLY_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": int(enter_core.BAR_INCREMENT),
    "DONOR_LEVEL_INFERENCE": True,
    "ANIMAL_LEVEL_INFERENCE": True,
    "SPECIES_LEVEL_INFERENCE": True,
    "STRICT_RFC8259_JSON": True,
    "SHA256_PROVENANCE": True,
    "FREEZE_LEGACY_MODULES": True,
    "REQUIRE_COHORT_OVERLAP_AUDIT": True,
    "REQUIRE_MODALITY_IDENTITY_CHECK": True,
    "REQUIRE_ASSAY_COVERAGE_AUDIT": True,
    "REQUIRE_EFFECT_SIZE_CI": True,
    "REQUIRE_MULTIPLICITY_FAMILY": True,
    "REQUIRE_EXTERNAL_VALIDATION_LEDGER": True,
    "MIN_MONTE_CARLO_ITERATIONS": 10000,
    "FDR_THRESHOLD": 0.05,
    "ENTER_CORE_VERSION": getattr(enter_core, "__version__", "2.1.0"),
}

if GOVERNANCE_CONTRACT["BAR_INCREMENT"] != 0:
    raise RuntimeError("ENTER-SIS invariant: BAR_INCREMENT must be 0")

# ---------------------------------------------------------------------------
# 3. Frozen Legacy Modules (108I / 108Cv) + New 083H Research Panels (H01-H16)
# ---------------------------------------------------------------------------
LEGACY_MODULES_108I: Dict[str, List[str]] = {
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
    "A15_MitoRNA_Maintenance": ["LRPPRC", "SLIRP", "PNPT1", "SUPV3L1", "ELAC2", "TRMT10C", "PRORP", "TRMT61B", "MTO1", "GTPBP3", "TFAM", "POLRMT", "TFB2M"],
    "A16_OXPHOS": ["NDUFA1", "NDUFS1", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "ATP5F1A", "ATP5F1B", "ATP5A1", "ATP5B"],
    "A17_Mitophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "OPTN", "CALCOCO2"],
    "A18_Autophagy": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "ULK1", "ATG13", "TFEB", "LAMP1", "LAMP2", "CTSD"],
    "A19_Chaperonin_CCT": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
    "A20_Proteasome": ["PSMA1", "PSMA2", "PSMA3", "PSMA4", "PSMA5", "PSMB1", "PSMB2", "PSMB5", "PSMC1", "PSMC2", "PSMD1", "PSMD2"],
    "A21_Ribosome": ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL11", "RPS3", "RPS6", "RPS8", "RPS14", "RPS19", "RPS27A"],
    "A22_Calcium_Handling": ["SRL", "CASQ1", "CASQ2", "ATP2A1", "ATP2A2", "ATP2A3", "RYR1", "RYR2", "PLN", "SLN", "STIM1", "ORAI1", "CACNA1S", "JPH1"],
    "A23_Muscle_Fiber_Identity": ["MYH1", "MYH2", "MYH4", "MYH7", "ACTN2", "ACTN3", "TNNT1", "TNNT3", "MYL2", "MYL3"],
    "A24_Immune_Differentiation": ["CD3D", "CD3E", "CD4", "CD8A", "CD8B", "TCF7", "IL7R", "CCR7", "GZMB", "PRF1", "NKG7"],
    "A25_Immune_Checkpoints": ["PDCD1", "CD274", "PDCD1LG2", "CTLA4", "TIGIT", "LAG3", "HAVCR2", "CD28", "ICOS", "CD27"],
    "A26_Inflammatory_Signaling": ["IL6", "CXCL8", "TNF", "NFKB1", "RELA", "IL1B", "CCL2", "STAT3", "IFNG"],
    "A27_Cellular_Proliferation": ["MKI67", "TOP2A", "CDK1", "CCNB1", "PCNA", "BUB1", "AURKB", "E2F1", "BIRC5"],
    "A28_Cellular_Senescence": ["CDKN2A", "CDKN1A", "GLB1", "MMP1", "MMP3", "SERPINE1", "IGFBP7", "GDF15"],
    "A29_Chromatin_Maintenance": ["CBX1", "CBX3", "CBX5", "SUV39H1", "EHMT2", "EZH2", "SUZ12", "EED", "DNMT1", "DNMT3A", "HDAC1", "HDAC2"],
    "A30_RNA_Splicing": ["SF3B1", "SRSF1", "SRSF2", "U2AF1", "U2AF2", "PRPF8", "SNRNP70", "HNRNPA1", "RBFOX1", "RBFOX2"],
}

GSH_REDOX_GENES: List[str] = [
    "GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "SOD1", "SOD2", "TXN", "TXNRD1", "NFE2L2", "SLC7A11", "PRDX1", "PRDX3"
]

MITO_RIBOSOME_GENES: List[str] = [
    "MRPL1", "MRPL2", "MRPL3", "MRPL4", "MRPL10", "MRPL11", "MRPL12", "MRPS2", "MRPS5", "MRPS7", "MRPS9", "MRPS12"
]

NUCLEAR_PORE_GENES: List[str] = [
    "NUP50", "NUP62", "NUP85", "NUP88", "NUP93", "NUP98", "NUP107", "NUP133", "NUP153", "NUP155", "NUP160", "NUP205", "NUP214", "TPR", "RANBP2"
]

SYNAPTIC_MAINTENANCE_GENES: List[str] = [
    "SYN1", "SYP", "SYT1", "SNAP25", "STX1A", "DLG4", "HOMER1", "SHANK1", "SHANK3", "CAMK2A", "GRIA1", "GRIN1", "BSN", "PCLO"
]

CIRCADIAN_CORE_GENES: List[str] = [
    "ARNTL", "CLOCK", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "DBP", "TEF", "HLF", "BHLHE40", "BHLHE41"
]

MODULES_083H: Dict[str, Dict[str, Any]] = {
    "H01_TRANSLATIONAL_MAINTENANCE": {
        "kind": "gene_set", "required_modality": "RNA_or_Ribo",
        "genes": ["EIF2S1", "EIF3A", "EIF4E", "EIF4G1", "EIF5A", "EEF1A1", "EEF2", "EIF2B1", "EIF4A1", "PABPC1"],
    },
    "H02_RIBOSOME_QUALITY_CONTROL": {
        "kind": "gene_set", "required_modality": "RNA_or_Ribo",
        "genes": ["ZNF598", "LTN1", "NEMF", "VCP", "PELOTA", "PELO", "HBS1L", "ABCE1", "ANKZF1", "EDF1", "GIGYF2"],
    },
    "H03_RIBOSOME_BIOGENESIS": {
        "kind": "gene_set", "required_modality": "RNA_or_Ribo",
        "genes": ["FBL", "NOP56", "NOP58", "DKC1", "GAR1", "NHP2", "NOP10", "BOP1", "PES1", "WDR12", "RRS1", "NPM1"],
    },
    "H04_SUBCELLULAR_RNA_LOCALIZATION": {
        "kind": "derived_spatial_ratio", "required_modality": "Spatial_RNA_Ribo",
        "genes": ["FMR1", "FXR1", "PUM1", "PUM2", "STAU1", "STAU2", "IGF2BP1", "HNRNPA2B1", "KIF5A", "KIF5C", "SYN1", "CAMK2A"],
    },
    "H05_COMPLEX_STOICHIOMETRY": {
        "kind": "derived_dispersion", "required_modality": "RNA_Ribo_Protein",
        "genes": LEGACY_MODULES_108I["A19_Chaperonin_CCT"] + LEGACY_MODULES_108I["A20_Proteasome"] + NUCLEAR_PORE_GENES[:8],
    },
    "H06_PROTEIN_TURNOVER": {
        "kind": "gene_set", "required_modality": "RNA_or_Protein",
        "genes": ["UBB", "UBC", "UBA1", "UBE2D1", "VCP", "HSPA8", "HSP90AA1", "HSP90AB1", "HSPA1A", "STUB1", "BAG3", "SQSTM1"],
    },
    "H07_NUCLEAR_PORE_MAINTENANCE": {
        "kind": "gene_set", "required_modality": "RNA_Ribo_Protein",
        "genes": NUCLEAR_PORE_GENES,
    },
    "H08_CHROMATIN_ARCHITECTURE": {
        "kind": "gene_set", "required_modality": "ATAC_or_RNA",
        "genes": ["CTCF", "RAD21", "SMC1A", "SMC3", "LMNA", "LMNB1", "CBX1", "CBX3", "CBX5", "KMT2A", "EZH2", "SUZ12"],
    },
    "H09_REGULATORY_BUFFERING": {
        "kind": "derived_cross_modality", "required_modality": "ATAC_plus_RNA",
        "genes": LEGACY_MODULES_108I["A29_Chromatin_Maintenance"],
    },
    "H10_GLIAL_METABOLIC_HOMEOSTASIS": {
        "kind": "gene_set", "required_modality": "SingleCell_or_Glial_RNA",
        "genes": ["GLUL", "SLC1A2", "SLC1A3", "AQP4", "GFAP", "ALDH1L1", "APOE", "GCLC", "GCLM", "GSR", "GPX4", "NFE2L2"],
    },
    "H11_NEURONAL_SPATIAL_MAINTENANCE": {
        "kind": "gene_set", "required_modality": "Spatial_or_SingleCell",
        "genes": SYNAPTIC_MAINTENANCE_GENES,
    },
    "H12_CIRCADIAN_COORDINATION": {
        "kind": "derived_cosinor", "required_modality": "TimeSeries_RNA_Ribo",
        "genes": CIRCADIAN_CORE_GENES,
    },
    "H13_RNA_PROTEIN_DISCORDANCE": {
        "kind": "derived_cross_modality", "required_modality": "RNA_plus_Protein",
        "genes": LEGACY_MODULES_108I["A16_OXPHOS"] + LEGACY_MODULES_108I["A19_Chaperonin_CCT"] + LEGACY_MODULES_108I["A20_Proteasome"],
    },
    "H14_CELLULAR_NEIGHBORHOOD": {
        "kind": "derived_spatial_neighborhood", "required_modality": "Spatial_Omics",
        "genes": ["APOE", "TREM2", "C1QA", "C1QB", "TYROBP", "AQP4", "SLC1A2", "CLDN5", "PECAM1", "PDGFRB"],
    },
    "H15_EVOLUTIONARY_MAINTENANCE": {
        "kind": "derived_phylogenetic", "required_modality": "CrossSpecies_RNA",
        "genes": LEGACY_MODULES_108I["A01_Homologous_Recombination"] + LEGACY_MODULES_108I["A16_OXPHOS"] + GSH_REDOX_GENES[:6],
    },
    "H16_NETWORK_COORDINATION": {
        "kind": "derived_covariance", "required_modality": "MultiGene_Expression",
        "genes": (
            LEGACY_MODULES_108I["A16_OXPHOS"][:6]
            + GSH_REDOX_GENES[:6]
            + LEGACY_MODULES_108I["A19_Chaperonin_CCT"][:6]
            + LEGACY_MODULES_108I["A08_Nuclear_Lamina"][:6]
            + LEGACY_MODULES_108I["A20_Proteasome"][:6]
        ),
    },
}

MODULE_CROSSWALK: List[Dict[str, str]] = [
    {"legacy_108I": "A16_OXPHOS", "legacy_083F": "M13_OXPHOS", "new_083H": "H13_RNA_PROTEIN_DISCORDANCE", "equivalence_note": "NOT_IDENTICAL: A16 is 10-12 core subunits; M13 is expanded 083F MitoCarta panel; H13 is derived cross-modality divergence"},
    {"legacy_108I": "A08_Nuclear_Lamina", "legacy_083F": "M08_Nuclear_Lamina", "new_083H": "H07_NUCLEAR_PORE_MAINTENANCE / H08_CHROMATIN_ARCHITECTURE", "equivalence_note": "SEPARATED: Nuclear lamina (A08) kept distinct from nuclear pore complex (H07) and 3D chromatin (H08)"},
    {"legacy_108I": "A19_Chaperonin_CCT", "legacy_083F": "M19_CCT_TRiC", "new_083H": "H05_COMPLEX_STOICHIOMETRY", "equivalence_note": "EXTENDED: A19 mean expression vs H05 subunit MAD dispersion across RNA/Ribo/Protein"},
    {"legacy_108I": "A21_Ribosome", "legacy_083F": "M21_Ribosome", "new_083H": "H01_TRANSLATIONAL_MAINTENANCE / H02_RQC / H03_RIBOSOME_BIOGENESIS", "equivalence_note": "DECOMPOSED: Structural ribosome separated from translation factors (H01), RQC (H02), biogenesis (H03)"},
    {"legacy_108I": "A22_Calcium_Handling", "legacy_083F": "M22_SR_Calcium", "new_083H": "H16_NETWORK_COORDINATION", "equivalence_note": "EXTENDED: Gene-level A22 extended to ENST isoform-usage (083HvP) and covariance (083HvV)"},
    {"legacy_108I": "A28_Cellular_Senescence", "legacy_083F": "M28_Senescence", "new_083H": "083HvJ_Senescence_Specificity", "equivalence_note": "DECONFOUNDED: A28 partitioned against A27 proliferation and A26 inflammation"},
]

# ---------------------------------------------------------------------------
# 4. Strict RFC 8259 JSON, SHA-256 & bot_MISS Registry
# ---------------------------------------------------------------------------
def sanitize_rfc8259(obj: Any) -> Any:
    """Recursively convert numpy types and replace NaN/Inf with None for strict RFC 8259 JSON."""
    if obj is None or isinstance(obj, (bool, str)):
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        if math.isnan(v) or math.isinf(v):
            return None
        return round(v, 8) if abs(v) > 1e-12 else v
    if isinstance(obj, dict):
        return {str(k): sanitize_rfc8259(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, np.ndarray)):
        return [sanitize_rfc8259(x) for x in obj]
    return str(obj)


def write_strict_json(path: str | Path, data: Any) -> str:
    clean = sanitize_rfc8259(data)
    text = json.dumps(clean, indent=2, allow_nan=False, sort_keys=False)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(text + "\n", encoding="utf-8")
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 18), b""):
            h.update(chunk)
    return h.hexdigest()


def bh_fdr(pvals: Sequence[float]) -> List[Optional[float]]:
    arr = np.array([np.nan if (p is None or np.isnan(p)) else float(p) for p in pvals], dtype=float)
    valid = np.isfinite(arr)
    out = [None] * len(arr)
    m = int(valid.sum())
    if m == 0:
        return out
    idx = np.where(valid)[0]
    pv = arr[idx]
    order = np.argsort(pv)
    ranks = np.arange(1, m + 1, dtype=float)
    q_sorted = np.minimum.accumulate((pv[order] * m / ranks)[::-1])[::-1]
    q_sorted = np.clip(q_sorted, 0.0, 1.0)
    for k, orig_i in enumerate(idx[order]):
        out[int(orig_i)] = float(q_sorted[k])
    return out


class BotMissRegistry:
    """Explicit typed bot_MISS[...] ledger under ENTER-SIS 4.3 (MISSING_AS_ZERO = False)."""
    def __init__(self) -> None:
        self.entries: List[Dict[str, str]] = []

    def add(self, study_id: str, code: str, resource: str, detail: str, stage2_action: str = "Colab Pro Stage-2") -> str:
        token = f"bot_MISS[{code}]"
        self.entries.append({
            "study_id": study_id,
            "bot_miss_token": token,
            "code": code,
            "resource": resource,
            "detail": detail,
            "resolution_path": stage2_action,
        })
        return token

    def to_dataframe(self) -> pd.DataFrame:
        return pd.DataFrame(self.entries) if self.entries else pd.DataFrame(
            columns=["study_id", "bot_miss_token", "code", "resource", "detail", "resolution_path"]
        )


# ---------------------------------------------------------------------------
# 5. Core Statistical Helpers & ALG-H01..H16 Shared Primitives
# ---------------------------------------------------------------------------
def fisher_z_ci(r: float, n: int, alpha: float = 0.05) -> Tuple[Optional[float], Optional[float], Optional[float]]:
    if n <= 3 or r is None or not np.isfinite(r):
        return None, None, None
    r_clip = float(np.clip(r, -0.999999, 0.999999))
    z = 0.5 * math.log((1 + r_clip) / (1 - r_clip))
    se = 1.0 / math.sqrt(n - 3)
    zc = stats.norm.ppf(1 - alpha / 2)
    lo = math.tanh(z - zc * se)
    hi = math.tanh(z + zc * se)
    p = float(2 * (1 - stats.t.cdf(abs(r_clip) * math.sqrt((n - 2) / max(1e-12, 1 - r_clip**2)), df=n - 2)))
    return lo, hi, p


def alg_h01_diff_correlation(x1: np.ndarray, y1: np.ndarray, x2: np.ndarray, y2: np.ndarray) -> Dict[str, Any]:
    """ALG-H01: Donor-level Fisher-z differential correlation with 95% CI."""
    n1, n2 = len(x1), len(x2)
    if n1 < 4 or n2 < 4:
        return {"r1": None, "r2": None, "delta_r": None, "z_diff": None, "p_diff": None, "n1": n1, "n2": n2}
    r1 = float(stats.pearsonr(x1, y1)[0])
    r2 = float(stats.pearsonr(x2, y2)[0])
    z1 = np.arctanh(np.clip(r1, -0.9999, 0.9999))
    z2 = np.arctanh(np.clip(r2, -0.9999, 0.9999))
    se = math.sqrt(1.0 / (n1 - 3) + 1.0 / (n2 - 3))
    z_diff = float((z1 - z2) / se)
    p_diff = float(2 * (1 - stats.norm.cdf(abs(z_diff))))
    lo1, hi1, p1 = fisher_z_ci(r1, n1)
    lo2, hi2, p2 = fisher_z_ci(r2, n2)
    return {
        "r1": r1, "r1_ci95": [lo1, hi1], "p1": p1, "n1": n1,
        "r2": r2, "r2_ci95": [lo2, hi2], "p2": p2, "n2": n2,
        "delta_r": float(r1 - r2), "z_diff": z_diff, "p_diff": p_diff,
    }


def score_module_matrix(expr_df: pd.DataFrame, genes: Sequence[str], case_insensitive: bool = True) -> Tuple[pd.Series, List[str]]:
    """Z-score each detected gene across samples and return sample-level mean module score + matched genes."""
    if case_insensitive:
        idx_map = {str(g).upper(): g for g in expr_df.index}
        matched = [idx_map[g.upper()] for g in genes if g.upper() in idx_map]
    else:
        matched = [g for g in genes if g in expr_df.index]
    matched = list(dict.fromkeys(matched))
    if len(matched) < 2:
        return pd.Series(np.nan, index=expr_df.columns, dtype=float), matched
    sub = expr_df.loc[matched].astype(float)
    mu = sub.mean(axis=1)
    sd = sub.std(axis=1, ddof=1).replace(0.0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0).dropna(how="all")
    if len(z) < 2:
        return pd.Series(np.nan, index=expr_df.columns, dtype=float), matched
    return z.mean(axis=0), list(z.index)


def compute_complex_dispersion(expr_df: pd.DataFrame, genes: Sequence[str], case_insensitive: bool = True) -> Tuple[pd.Series, List[str]]:
    """ALG-H04: Complex-relative dispersion D_ik = MAD_{g in k}(Z_ig) across standardized subunits."""
    if case_insensitive:
        idx_map = {str(g).upper(): g for g in expr_df.index}
        matched = [idx_map[g.upper()] for g in genes if g.upper() in idx_map]
    else:
        matched = [g for g in genes if g in expr_df.index]
    matched = list(dict.fromkeys(matched))
    if len(matched) < 3:
        return pd.Series(np.nan, index=expr_df.columns, dtype=float), matched
    sub = expr_df.loc[matched].astype(float)
    mu = sub.mean(axis=1)
    sd = sub.std(axis=1, ddof=1).replace(0.0, np.nan)
    z = sub.sub(mu, axis=0).div(sd, axis=0).dropna(how="all")
    if len(z) < 3:
        return pd.Series(np.nan, index=expr_df.columns, dtype=float), matched
    med = z.median(axis=0)
    mad = (z.sub(med, axis=1)).abs().median(axis=0) * 1.4826
    return mad, list(z.index)


def log2_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    arr = counts_df.astype(float)
    lib = arr.sum(axis=0).replace(0.0, np.nan)
    cpm = arr.div(lib, axis=1) * 1e6
    return np.log2(cpm + 1.0)


def parse_geo_series_matrix(path: str | Path) -> pd.DataFrame:
    """Parse sample titles, GSM IDs, and characteristics from a GEO series_matrix.txt.gz."""
    rows: Dict[str, List[str]] = {}
    char_idx = 0
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0].replace("!Sample_", "")
                vals = parts[1:]
                if key == "characteristics_ch1":
                    char_idx += 1
                    key = f"char_{char_idx}"
                rows[key] = vals
    if not rows:
        return pd.DataFrame()
    n = max(len(v) for v in rows.values())
    df = pd.DataFrame({k: (v + [""] * (n - len(v)))[:n] for k, v in rows.items()})
    return df


def load_mouse_ensmusg_to_symbol(cache_dir: str | Path) -> Dict[str, str]:
    """Build exact ENSMUSG -> uppercase symbol map from downloaded GSE139204 table."""
    p = Path(cache_dir) / "GSE139204_aging_rm_tpms.txt.gz"
    mapping: Dict[str, str] = {}
    with gzip.open(p, "rt", errors="replace") as f:
        header = f.readline()
        for line in f:
            parts = line.split("\t", 3)
            if len(parts) >= 2:
                eid = parts[0].split(".")[0].strip()
                sym = parts[1].strip().upper()
                if eid and sym:
                    mapping[eid] = sym
    return mapping


def load_human_ensg_to_symbol(cache_dir: str | Path) -> Dict[str, str]:
    """Build exact ENSG -> uppercase symbol map from downloaded GSE242202 & GSE133261 tables."""
    mapping: Dict[str, str] = {}
    for fn, eid_col, sym_col in [
        ("GSE242202_Read_counts.txt.gz", 0, 1),
        ("GSE133261_norm_counts.txt.gz", 1, 2),
    ]:
        p = Path(cache_dir) / fn
        if not p.exists():
            continue
        with gzip.open(p, "rt", errors="replace") as f:
            _ = f.readline()
            for line in f:
                parts = line.split("\t", 4)
                if len(parts) > max(eid_col, sym_col):
                    eid = parts[eid_col].split(".")[0].strip()
                    sym = parts[sym_col].strip().upper()
                    if eid and sym and sym != "NA":
                        mapping[eid] = sym
    return mapping


def bootstrap_ols_slope(x: np.ndarray, y: np.ndarray, n_boot: int = 2000, seed: int = 20261220) -> Dict[str, Any]:
    """OLS slope with analytical SE/p + percentile bootstrap 95% CI."""
    mask = np.isfinite(x) & np.isfinite(y)
    xv, yv = x[mask], y[mask]
    n = len(xv)
    if n < 5 or np.std(xv) == 0 or np.std(yv) == 0:
        return {"n": n, "beta": None, "se": None, "p": None, "ci95": [None, None], "r": None}
    res = stats.linregress(xv, yv)
    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n, size=n)
        xb, yb = xv[idx], yv[idx]
        vx = np.var(xb)
        boots[b] = np.cov(xb, yb, ddof=0)[0, 1] / vx if vx > 1e-12 else np.nan
    boots = boots[np.isfinite(boots)]
    ci = [float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))] if len(boots) > 10 else [None, None]
    return {
        "n": int(n),
        "beta": float(res.slope),
        "se": float(res.stderr),
        "p": float(res.pvalue),
        "r": float(res.rvalue),
        "ci95": ci,
    }


def tost_via_cgr_enter(values: np.ndarray, bound: float = 0.25) -> Dict[str, Any]:
    """Direct bridge to cgr_enter.tost_equivalence_test with graceful fallback."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < 3:
        return {"equivalent": False, "tost_p": None, "bound": bound, "mean": None}
    try:
        res = cgr_enter.tost_equivalence_test(v, low=-bound, high=bound)
        if hasattr(res, "__dict__"):
            d = {k: getattr(res, k) for k in dir(res) if not k.startswith("_") and not callable(getattr(res, k))}
            p_tost = d.get("p_tost", d.get("p_value", d.get("tost_p", None)))
            eq = bool(p_tost is not None and p_tost < 0.05)
            return {"equivalent": eq, "tost_p": float(p_tost) if p_tost is not None else None, "bound": bound, "mean": float(np.mean(v)), "engine": "cgr_enter.tost_equivalence_test"}
    except Exception:
        pass
    # Exact analytical TOST
    mu = float(np.mean(v))
    se = float(np.std(v, ddof=1) / math.sqrt(len(v)))
    if se <= 1e-12:
        return {"equivalent": abs(mu) < bound, "tost_p": 0.0 if abs(mu) < bound else 1.0, "bound": bound, "mean": mu, "engine": "analytical_tost"}
    df = len(v) - 1
    p1 = float(1 - stats.t.cdf((mu - (-bound)) / se, df=df))
    p2 = float(stats.t.cdf((mu - bound) / se, df=df))
    p_tost = max(p1, p2)
    return {"equivalent": p_tost < 0.05, "tost_p": p_tost, "bound": bound, "mean": mu, "engine": "analytical_tost"}
