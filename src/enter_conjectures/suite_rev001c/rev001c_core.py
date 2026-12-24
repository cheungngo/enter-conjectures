import tempfile
#!/usr/bin/env python3
"""
REV001C Core Registry & Statistical Library:
  - Canonical OUT_ROOT (AUD-02)
  - Frozen 48 candidate genes (12 original + 36 prospectively selected from public pathway/cancer/repair registries)
  - Frozen NOC-PUBLIC48-v1.0 (48 modules across 6 biological families A-F)
  - Frozen 40 evidence dimensions (3,840-slot Evidence Atlas = 96 entities x 40 dims)
  - Extended bot_MISS ontology (13 reason codes)
  - Reusable GEO series_matrix / GPL / STAR count parsers + exact statistical engines from rev001b_core
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

# Reuse verified mathematical engines from REV001B
sys.path.insert(0, str(Path(tempfile.gettempdir()) / "rev001b/scripts"))
import rev001b_core as B  # noqa: E402

OUT_ROOT = Path(os.environ.get("REV001C_OUT_ROOT", str(Path(tempfile.gettempdir()) / "rev001c")))
DATA_DIR = OUT_ROOT / "data"
RES_DIR = OUT_ROOT / "results"
TABLES_DIR = RES_DIR / "tables"
FIGS_DIR = RES_DIR / "figures"
ATLAS_DIR = RES_DIR / "atlas"
KG_DIR = RES_DIR / "knowledge_graph"
AUDIT_DIR = RES_DIR / "audit"
GRADER_DIR = RES_DIR / "grader"
MANIFEST_DIR = OUT_ROOT / "manifests"

for d in (DATA_DIR, RES_DIR, TABLES_DIR, FIGS_DIR, ATLAS_DIR, KG_DIR, AUDIT_DIR, GRADER_DIR, MANIFEST_DIR):
    d.mkdir(parents=True, exist_ok=True)

# 12 Original NNK Candidate Genes (unchanged from REV001A/B)
ORIG12: List[str] = [
    "DUSP4", "MYC", "DDIT4", "TXNIP", "DEK", "TFAP2A",
    "NFE2L2", "DUSP1", "PHGDH", "SPINT1", "LDLR", "TSPAN7",
]

# 36 Prospectively Selected Additional Candidate Genes (frozen before confirmatory runs,
# spanning DNA repair/damage, bioactivation, oxidative/ER stress, interferon, fibrosis, HCC drivers)
ADD36: List[str] = [
    # Genome integrity & alkylation repair (6)
    "MGMT", "TP53", "CDKN1A", "MDM2", "GADD45A", "MPG",
    # Bioactivation & hepatic identity (6)
    "CYP2E1", "CYP2A6", "CYP1A2", "CYP3A4", "ALB", "HNF4A",
    # Oxidative, glutathione & ER proteostasis (6)
    "NQO1", "HMOX1", "GCLC", "GCLM", "HSPA5", "DDIT3",
    # Interferon & inflammatory remodeling (6)
    "ISG15", "IFIT1", "STAT1", "CXCL10", "CCL2", "TNF",
    # Fibrosis, HSC activation & ECM remodeling (6)
    "COL1A1", "COL3A1", "ACTA2", "TIMP1", "TGFB1", "LOXL2",
    # Proliferation, somatic HCC drivers & resilience (6)
    "MKI67", "TOP2A", "CCNB1", "CTNNB1", "TERT", "AFP",
]

CANDIDATES_48: List[str] = ORIG12 + ADD36
if len(CANDIDATES_48) != 48 or len(set(CANDIDATES_48)) != 48:
    raise RuntimeError("CANDIDATES_48 must contain 48 unique symbols")

# Frozen NOC-PUBLIC48-v1.0 Module Registry (6 families x 8 modules = 48 modules)
NOC_PUBLIC48: Dict[str, List[str]] = {
    # Family A: Genome integrity
    "NOC01_DNA_Alkylation_Response": ["MGMT", "MPG", "CDKN1A", "GADD45A", "MDM2", "TP53", "DDB2", "BAX", "BBC3", "SESN2"],
    "NOC02_Direct_DNA_Reversal": ["MGMT", "ALKBH2", "ALKBH3", "ALKBH1", "MPG", "APEX1"],
    "NOC03_Base_Excision_Repair": ["MPG", "APEX1", "PARP1", "XRCC1", "OGG1", "UNG", "LIG3", "POLB"],
    "NOC04_Mismatch_Repair": ["MLH1", "MSH2", "MSH6", "PMS2", "MSH3", "EXO1", "RFC4", "PCNA"],
    "NOC05_Nucleotide_Excision_Repair": ["XPC", "DDB2", "ERCC1", "ERCC2", "ERCC3", "XPA", "RAD23B", "POLH"],
    "NOC06_Homologous_Recombination": ["BRCA1", "BRCA2", "RAD51", "RAD51C", "PALB2", "BARD1", "BLM", "EXO1"],
    "NOC07_Replication_Stress": ["ATR", "CHEK1", "CLSPN", "TOPBP1", "RPA1", "RPA2", "MCM2", "MCM4", "PCNA"],
    "NOC08_DNA_Damage_Checkpoint": ["ATM", "CHEK2", "TP53", "CDKN1A", "MDM2", "GADD45A", "GADD45B", "BTG2", "PPM1D"],
    # Family B: Cellular homeostasis
    "NOC09_Oxidative_Stress": ["NFE2L2", "NQO1", "HMOX1", "SOD1", "SOD2", "CAT", "PRDX1", "TXNRD1", "TXNIP"],
    "NOC10_Glutathione_Homeostasis": ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4", "GSTA1", "GSTM1", "SLC7A11"],
    "NOC11_Electrophilic_Stress": ["NFE2L2", "KEAP1", "NQO1", "AKR1C1", "AKR1C2", "AKR1B10", "SRXN1", "EPHX1"],
    "NOC12_Mitochondrial_OXPHOS": ["NDUFA9", "NDUFB8", "SDHA", "SDHB", "UQCRC2", "COX4I1", "ATP5F1A", "PPARGC1A"],
    "NOC13_NAD_Metabolism": ["NAMPT", "NMNAT1", "NMNAT2", "PARP1", "SIRT1", "SIRT3", "CD38", "NNMT"],
    "NOC14_Amino_Acid_Stress": ["ATF4", "ASNS", "PHGDH", "PSAT1", "PSPH", "SLC7A11", "SLC1A5", "TRIB3", "DDIT4"],
    "NOC15_Integrated_Stress_Response": ["ATF4", "DDIT3", "DDIT4", "PPP1R15A", "EIF2AK3", "EIF2AK4", "TRIB3", "CHAC1"],
    "NOC16_Unfolded_Protein_Response": ["HSPA5", "HSP90B1", "XBP1", "ERN1", "ATF6", "DDIT3", "CALR", "PDIA4", "HERPUD1"],
    # Family C: Metabolic resilience
    "NOC17_Xenobiotic_Metabolism": ["CYP2E1", "CYP2A6", "CYP1A2", "CYP3A4", "CYP2B6", "UGT1A1", "SULT1A1", "CES1", "GSTA1"],
    "NOC18_Hepatic_Differentiation": ["ALB", "HNF4A", "HNF1A", "FOXA2", "TTR", "APOB", "SERPINA1", "TAT", "FGB"],
    "NOC19_Lipid_Homeostasis": ["FASN", "ACACA", "SCD", "SREBF1", "PPARA", "CD36", "FABP1", "PLIN2"],
    "NOC20_Cholesterol_Metabolism": ["LDLR", "HMGCR", "HMGCS1", "SQLE", "SREBF2", "PCSK9", "CYP7A1", "ABCA1"],
    "NOC21_Glycolysis": ["HK2", "PFKP", "ALDOA", "GAPDH", "PGK1", "ENO1", "PKM", "LDHA", "SLC2A1"],
    "NOC22_Fatty_Acid_Oxidation": ["CPT1A", "ACOX1", "ACADM", "ACADL", "HADHA", "EHHADH", "PPARA", "CYP4A11"],
    "NOC23_One_Carbon_Metabolism": ["PHGDH", "PSAT1", "SHMT2", "MTHFD2", "MAT1A", "MAT2A", "AHCY", "BHMT"],
    "NOC24_Nucleotide_Metabolism": ["RRM1", "RRM2", "TYMS", "DHFR", "IMPDH2", "CAD", "UMPS", "TK1"],
    # Family D: Cell fate
    "NOC25_Apoptosis": ["BAX", "BAK1", "BBC3", "PMAIP1", "CASP3", "CASP8", "FAS", "TNFRSF10B", "BCL2L1"],
    "NOC26_Cellular_Senescence": ["CDKN1A", "CDKN2A", "TP53", "SERPINE1", "IL6", "CXCL8", "IGFBP7", "GLB1"],
    "NOC27_Autophagy": ["BECN1", "ATG5", "ATG7", "MAP1LC3B", "SQSTM1", "ULK1", "GABARAPL1", "BNIP3"],
    "NOC28_Lysosomal_Homeostasis": ["LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "ATP6V1A", "TFEB", "GPNMB"],
    "NOC29_Cell_Cycle_Progression": ["MKI67", "TOP2A", "CCNB1", "CCNA2", "CDK1", "BUB1", "PLK1", "AURKB", "CDC20"],
    "NOC30_Compensatory_Proliferation": ["MYC", "CCND1", "E2F1", "FOXM1", "PCNA", "MCM2", "HGF", "MET"],
    "NOC31_Chromatin_Organization": ["DEK", "EZH2", "DNMT1", "HMGB1", "HMGB2", "HIST1H1C", "SMARCA4", "KDM6B"],
    "NOC32_Transcriptional_Instability": ["DUSP1", "DUSP4", "FOS", "JUN", "EGR1", "ATF3", "IER2", "ZFP36"],
    # Family E: Immune and tissue remodeling
    "NOC33_TypeI_Interferon": ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "STAT1", "IRF7", "USP18"],
    "NOC34_Interferon_Gamma": ["STAT1", "IRF1", "GBP1", "GBP2", "CXCL9", "CXCL10", "IDO1", "HLA-DRA", "B2M"],
    "NOC35_Inflammatory_Signaling": ["TNF", "IL1B", "IL6", "NFKBIA", "CCL2", "CXCL1", "PTGS2", "ICAM1"],
    "NOC36_Macrophage_Infiltration": ["CD68", "CD163", "MRC1", "MARCO", "CSF1R", "LYZ", "C1QA", "C1QB", "AIF1"],
    "NOC37_Endothelial_Remodeling": ["PECAM1", "CDH5", "VWF", "KDR", "FLT1", "ENG", "TSPAN7", "PLVAP"],
    "NOC38_HSC_Activation": ["ACTA2", "PDGFRB", "LRAT", "DES", "VIM", "RGS5", "TAGLN", "LOX"],
    "NOC39_ECM_Remodeling": ["COL1A1", "COL1A2", "COL3A1", "FN1", "MMP2", "MMP9", "TIMP1", "TIMP2", "LOXL2"],
    "NOC40_Fibrosis_Core": ["COL1A1", "COL3A1", "ACTA2", "TIMP1", "TGFB1", "CTGF", "SERPINE1", "POSTN", "SPP1"],
    # Family F: Disease progression & tissue architecture
    "NOC41_Hepatic_Zonation": ["GLUL", "CYP2E1", "ASS1", "CPS1", "ARG1", "HAL", "SDS", "PCK1", "G6PC"],
    "NOC42_Cholangiocyte_Identity": ["KRT19", "KRT7", "EPCAM", "SOX9", "SPINT1", "CFTR", "SPP1", "TACSTD2"],
    "NOC43_Tissue_Regeneration": ["HGF", "EGFR", "MET", "YAP1", "WWTR1", "CTGF", "CYR61", "SPP1"],
    "NOC44_EMT_Remodeling": ["VIM", "SNAI1", "SNAI2", "TWIST1", "ZEB1", "CDH2", "FN1", "SPINT1"],
    "NOC45_Angiogenesis": ["VEGFA", "ANGPT2", "KDR", "FLT1", "PGF", "HIF1A", "PDGFA", "PLVAP"],
    "NOC46_Tumor_Proliferation": ["AFP", "GPC3", "MKI67", "TOP2A", "BIRC5", "AURKA", "CCNB1", "UBD", "TERT"],
    "NOC47_Loss_Hepatic_Identity": ["ALB", "HNF4A", "CYP3A4", "CYP1A2", "CYP2E1", "TAT", "APOB", "G6PC"],
    "NOC48_Cross_System_Resilience": ["DDIT4", "NFE2L2", "DUSP1", "DUSP4", "TXNIP", "CDKN1A", "GADD45A", "MGMT", "NQO1", "HSPA5"],
}
if len(NOC_PUBLIC48) != 48:
    raise RuntimeError("NOC_PUBLIC48 must contain 48 modules")

# 40 Frozen Evidence Dimensions (3,840-slot Atlas = 96 entities x 40 dims)
DIMS_40: List[Tuple[str, str]] = [
    # 1. Measurement & platform reliability (4)
    ("D01_AALE_SFL_Exact", "Measurement"), ("D02_AALE_3pDGE_Exact", "Measurement"),
    ("D03_AALE_Affy_NNK", "Measurement"), ("D04_AALE_Recomputed_LOBO", "Measurement"),
    # 2. Temporal response & persistence (6)
    ("D05_Caco2_1h_6h_24h", "Temporal"), ("D06_Mouse_Day2_Acute", "Temporal"),
    ("D07_Mouse_Week10_Mid", "Temporal"), ("D08_Mouse_Mgmt_Time_Int", "Temporal"),
    ("D09_RLV_Single24h_vs_Repeat29d", "Temporal"), ("D10_Residual_Variance_Memory", "Temporal"),
    # 3. Cross-tissue & cross-species evidence (5)
    ("D11_PHH_NDEA_24h", "CrossSpecies"), ("D12_PRH_NDEA_24h", "CrossSpecies"),
    ("D13_RLV_Single_NDEA", "CrossSpecies"), ("D14_GSE304540_Liver_RNAseq", "CrossSpecies"),
    ("D15_GSE304540_BoneMarrow", "CrossSpecies"),
    # 4. Disease progression (5)
    ("D16_GSE182860_Rat_DEN_Tumor", "Progression"), ("D17_GSE93392_Mouse_Adenoma", "Progression"),
    ("D18_GSE93392_Mouse_EarlyHCC", "Progression"), ("D19_GSE93392_Mouse_AdvHCC", "Progression"),
    ("D20_GSE6764_Human_Cirrhosis_HCC", "Progression"),
    # 5. Somatic & orthogonal molecular evidence (4)
    ("D21_PRJEB37808_Mouse_WGS", "Somatic_Multiomics"), ("D22_TCGA_LIHC_Open_SSM", "Somatic_Multiomics"),
    ("D23_PXD021142_Phospho_Audit", "Somatic_Multiomics"), ("D24_TGGATES_Pathology_ALT", "Somatic_Multiomics"),
    # 6. Spatial architecture (4)
    ("D25_Visium_10Mo_NDMA_MoranI", "Spatial"), ("D26_Visium_10Mo_Saline_MoranI", "Spatial"),
    ("D27_Visium_Zonation_vs_Injury", "Spatial"), ("D28_Visium_Replicate_Firewall", "Spatial"),
    # 7. Cellular composition (4)
    ("D29_GSE63726_Rat_Hep_vs_NPC", "Cellular"), ("D30_GSE115469_Human_Liver_Tau", "Cellular"),
    ("D31_GSE304540_Composition_Shift", "Cellular"), ("D32_GSE138806_Cholangiocyte", "Cellular"),
    # 8. Human disease & tissue context (4)
    ("D33_OpenTargets_HCC_Score", "HumanContext"), ("D34_OpenTargets_Cirrhosis_Score", "HumanContext"),
    ("D35_HPA_Liver_Specificity", "HumanContext"), ("D36_Human_Exposure_Cohort", "HumanContext"),
    # 9. Robustness & negative-control challenges (4)
    ("D37_PHH_MNU_vs_APAP_TUN_Mimic", "Robustness"), ("D38_GSE89632_Steatosis_NASH_Ctrl", "Robustness"),
    ("D39_Proliferation_Adjusted_HCC", "Robustness"), ("D40_LODO_Driver_Removal", "Robustness"),
]
if len(DIMS_40) != 40:
    raise RuntimeError("DIMS_40 must contain 40 dimensions")


def sha256_file(path: Path) -> Dict[str, Any]:
    h = hashlib.sha256()
    total = 0
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
            total += len(chunk)
    return {"sha256": h.hexdigest(), "bytes": total}


def bot_miss(reason: str, detail: str = "") -> Dict[str, Any]:
    d = {"status": "bot_MISS", "reason": reason}
    if detail:
        d["detail"] = detail
    return d


def write_strict_json(path: Path, obj: Any) -> None:
    def _clean(x: Any) -> Any:
        if isinstance(x, dict):
            return {str(k): _clean(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [_clean(v) for v in x]
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, (np.floating, float)):
            fv = float(x)
            return fv if math.isfinite(fv) else bot_miss("NON_FINITE")
        if isinstance(x, (np.bool_,)):
            return bool(x)
        return x
    with open(path, "w") as f:
        json.dump(_clean(obj), f, indent=2, allow_nan=False)


def parse_series_matrix(gz_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse standard GEO series_matrix.txt.gz into (expr_df [probes x samples], meta_df [samples x fields])."""
    meta: Dict[str, List[str]] = {}
    char_idx = 0
    data_lines: List[str] = []
    in_table = False
    with gzip.open(gz_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                data_lines.append(line.rstrip("\n"))
            elif line.startswith("!Sample_"):
                parts = [p.strip().strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0].replace("!Sample_", "")
                if key == "characteristics_ch1":
                    char_idx += 1
                    key = f"char_{char_idx}"
                meta[key] = parts[1:]
    if not data_lines:
        return pd.DataFrame(), pd.DataFrame(meta)
    hdr = [c.strip('"') for c in data_lines[0].split("\t")]
    samples = hdr[1:]
    n_s = len(samples)
    probes, rows = [], []
    for ln in data_lines[1:]:
        parts = ln.split("\t")
        if len(parts) < n_s + 1:
            continue
        pr = parts[0].strip('"')
        vals = []
        ok = True
        for x in parts[1:n_s + 1]:
            x = x.strip('"')
            try:
                vals.append(float(x))
            except ValueError:
                vals.append(np.nan)
        probes.append(pr)
        rows.append(vals)
    expr = pd.DataFrame(np.asarray(rows, dtype=np.float64), index=probes, columns=samples) if rows else pd.DataFrame(columns=samples)
    meta_df = pd.DataFrame({k: v[:n_s] for k, v in meta.items() if len(v) >= n_s}, index=samples)
    return expr, meta_df


def parse_gpl_soft_to_symbol(soft_path: Path) -> Dict[str, str]:
    """Parse GEO GPL SOFT text table to {probe_id: uppercase_gene_symbol}."""
    mapping: Dict[str, str] = {}
    in_tbl = False
    id_col = 0
    sym_col = -1
    with open(soft_path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                hdr = f.readline().rstrip("\n").split("\t")
                low = [h.lower().strip() for h in hdr]
                for cand in ("symbol", "gene symbol", "gene_symbol", "ilmn_gene", "gene_assignment", "genesymbol"):
                    for idx, h in enumerate(low):
                        if h == cand or cand in h:
                            sym_col = idx
                            break
                    if sym_col >= 0:
                        break
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tbl and sym_col >= 0:
                parts = line.rstrip("\n").split("\t")
                if len(parts) > max(id_col, sym_col):
                    pid = parts[id_col].strip()
                    raw = parts[sym_col].strip()
                    if not raw or raw in ("---", "NA"):
                        continue
                    if "//" in raw:
                        toks = [t.strip() for t in raw.split("//")]
                        sym = toks[1] if len(toks) > 1 else toks[0]
                    else:
                        sym = raw.split("///")[0].split(";")[0].split(",")[0].strip()
                    if sym and sym not in ("---", "NA"):
                        mapping[pid] = sym.upper()
    return mapping


def limma_two_group(expr: pd.DataFrame, g1_cols: List[str], g0_cols: List[str]) -> pd.DataFrame:
    """Fast empirical-Bayes moderated two-group contrast (g1 - g0) with BH FDR."""
    y1 = expr[g1_cols].to_numpy(dtype=np.float64)
    y0 = expr[g0_cols].to_numpy(dtype=np.float64)
    n1, n0 = y1.shape[1], y0.shape[1]
    m1 = np.nanmean(y1, axis=1)
    m0 = np.nanmean(y0, axis=1)
    lfc = m1 - m0
    v1 = np.nanvar(y1, axis=1, ddof=1) if n1 > 1 else np.zeros_like(lfc)
    v0 = np.nanvar(y0, axis=1, ddof=1) if n0 > 1 else np.zeros_like(lfc)
    df_res = max(1, n1 + n0 - 2)
    s2 = ((n1 - 1) * v1 + (n0 - 1) * v0) / df_res
    s2 = np.where(np.isfinite(s2) & (s2 > 1e-10), s2, np.nanmedian(s2[np.isfinite(s2) & (s2 > 1e-10)]))
    # Empirical Bayes prior variance shrinkage (Smyth 2004 approximation, d0=4)
    d0 = 4.0
    s0_2 = float(np.exp(np.nanmean(np.log(s2))))
    s2_post = (d0 * s0_2 + df_res * s2) / (d0 + df_res)
    se = np.sqrt(s2_post * (1.0 / n1 + 1.0 / n0))
    t_stat = lfc / np.where(se > 1e-12, se, np.nan)
    pval = 2.0 * stats.t.sf(np.abs(t_stat), df=df_res + d0)
    pval = np.where(np.isfinite(pval), pval, 1.0)
    fdr = multipletests(pval, method="fdr_bh")[1]
    return pd.DataFrame({"logFC": lfc, "t": t_stat, "P": pval, "FDR": fdr}, index=expr.index)


def module_scores_from_lfc(lfc_series: pd.Series, modules: Dict[str, List[str]] = NOC_PUBLIC48) -> pd.Series:
    """Compute mean module logFC across genes present in lfc_series."""
    out = {}
    idx = set(lfc_series.index)
    for m, gs in modules.items():
        pres = [g for g in gs if g in idx and np.isfinite(lfc_series.loc[g])]
        out[m] = float(lfc_series.loc[pres].mean()) if len(pres) >= 2 else np.nan
    return pd.Series(out)
