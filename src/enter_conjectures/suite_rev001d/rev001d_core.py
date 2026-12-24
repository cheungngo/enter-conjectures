#!/usr/bin/env python3
"""
REV001D Core Registry, Frozen Ontologies, Statistical Primitives & Strict I/O
Programme REV001D-R1 | ENTER-SIS 4.4 + ENTER-KIS 1.0 + EC-2026
"""
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, "/tmp/rev001c/scripts")
import rev001c_core as C1C

ROOT = Path("/tmp/rev001d")
DATA_DIR = ROOT / "data"
RES_DIR = ROOT / "results"
TABLES_DIR = RES_DIR / "tables"
FIGS_DIR = RES_DIR / "figures"
ATLAS_DIR = RES_DIR / "atlas"
GRADER_DIR = RES_DIR / "grader"
GRAPH_DIR = RES_DIR / "graph"
AUDIT_DIR = RES_DIR / "audit"
CONN_DIR = ROOT / "connections"
KNOW_DIR = CONN_DIR / "knowledge"
BRIDGES_DIR = CONN_DIR / "bridges"
MANIFEST_DIR = ROOT / "manifests"

for d in [TABLES_DIR, FIGS_DIR, ATLAS_DIR, GRADER_DIR, GRAPH_DIR, AUDIT_DIR, KNOW_DIR, BRIDGES_DIR, MANIFEST_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# -------------------------------------------------------------------------
# Frozen 72 Anchor Candidates: ORIG12 + ADD36 (exact REV001C) + BRIDGE24
# -------------------------------------------------------------------------
ORIG12: List[str] = list(C1C.ORIG12)
ADD36: List[str] = [g for g in C1C.CANDIDATES_48 if g not in set(ORIG12)]
BRIDGE24_CELLULARITY = ["PDGFRB", "CD68", "PECAM1", "KRT19", "TTR", "CD3D", "MS4A1", "S100A8"]
BRIDGE24_LIVER_DISEASE = ["LOX", "MMP2", "SMAD3", "GLUL", "ASS1", "APOB", "PNPLA3", "SERPINA1"]
BRIDGE24_REGULATORY = ["DNMT1", "DNMT3A", "TET2", "EZH2", "CALR", "ATF6", "POLR2A", "ACTB"]
BRIDGE24: List[str] = BRIDGE24_CELLULARITY + BRIDGE24_LIVER_DISEASE + BRIDGE24_REGULATORY
ANCHORS_72: List[str] = ORIG12 + ADD36 + BRIDGE24
if not (len(ORIG12) == 12 and len(ADD36) == 36 and len(BRIDGE24) == 24 and len(set(ANCHORS_72)) == 72):
    raise ValueError('ANCHORS_72 partition invariant violated')

# -------------------------------------------------------------------------
# Frozen NOC-PUBLIC72-v1.0 Modules (48 exact REV001C + 24 new Families G/H/I)
# -------------------------------------------------------------------------
NEW_MODULES_24: Dict[str, List[str]] = {
    # Family G: Cellular composition and tissue architecture
    "NOC49_Hepatic_Stellate_Identity": ["ACTA2", "COL1A1", "COL1A2", "COL3A1", "PDGFRB", "LRAT", "RGS5", "TIMP1", "LOXL2", "TAGLN"],
    "NOC50_Fibroblast_Stromal_Abundance": ["DCN", "LUM", "FAP", "POSTN", "FN1", "VIM", "MMP2", "COL4A1", "SPARC", "THY1"],
    "NOC51_Resident_Hepatic_Macrophages": ["CD68", "CD163", "MARCO", "VSIG4", "TIMD4", "C1QA", "C1QB", "C1QC", "CSF1R", "ADGRE1"],
    "NOC52_Recruited_Immune_Expression": ["S100A8", "S100A9", "CCR2", "LYZ", "CD3D", "CD3E", "CD8A", "MS4A1", "NKG7", "PTPRC"],
    "NOC53_LSEC_Endothelial_Identity": ["PECAM1", "KDR", "FLT1", "CDH5", "VWF", "STAB1", "STAB2", "CLEC4G", "ENG", "TIE1"],
    "NOC54_Hepatocyte_Differentiation": ["ALB", "APOB", "HNF4A", "TTR", "SERPINA1", "FGA", "FGB", "CYP3A4", "CYP1A2", "PCK1"],
    "NOC55_Periportal_Zonation": ["ASS1", "ASL", "CPS1", "HAL", "SDS", "PCK1", "ALB", "SCD", "CYP2F1", "ARG1"],
    "NOC56_Pericentral_Zonation": ["GLUL", "CYP2E1", "CYP1A2", "CYP3A4", "LGR5", "AXIN2", "OAT", "SLCO1B3", "RHBG", "TBX3"],
    # Family H: Regulatory and molecular stability
    "NOC57_RNA_Splicing_Processing": ["SF3B1", "SRSF1", "SRSF2", "U2AF1", "PRPF8", "SNRNP200", "HNRNPA1", "HNRNPC", "PTBP1", "RBFOX2"],
    "NOC58_RNA_Surveillance": ["UPF1", "UPF2", "UPF3B", "SMG1", "SMG6", "EXOSC3", "EXOSC10", "DIS3", "XRN1", "XRN2"],
    "NOC59_RNA_Stability": ["ELAVL1", "ZFP36", "ZFP36L1", "PABPC1", "CNOT1", "CNOT7", "METTL3", "METTL14", "YTHDF2", "IGF2BP1"],
    "NOC60_Chromatin_Accessibility": ["SMARCA4", "SMARCB1", "ARID1A", "ARID2", "PBRM1", "CHD4", "CTCF", "RAD21", "SMC1A", "KDM6A"],
    "NOC61_DNA_Methylation_Regulation": ["DNMT1", "DNMT3A", "DNMT3B", "TET1", "TET2", "TET3", "UHRF1", "MBD2", "MECP2", "TDG"],
    "NOC62_Histone_Regulation": ["EZH2", "SUZ12", "EED", "KMT2A", "KMT2D", "HDAC1", "HDAC2", "EP300", "CREBBP", "SETD2"],
    "NOC63_Mitochondrial_Translation": ["MRPL12", "MRPL19", "MRPS12", "MRPS15", "TUFM", "GFM1", "MTIF2", "POLRMT", "TFAM", "TWNK"],
    "NOC64_Protein_Quality_Control": ["HSPA5", "DDIT3", "ATF4", "ATF6", "XBP1", "HSP90B1", "CALR", "CANX", "VCP", "UBE2D1"],
    # Family I: Comparative resilience and specificity
    "NOC65_Physiological_Aging": ["CDKN2A", "CDKN1A", "TP53", "LMNB1", "IGF1", "SIRT1", "SIRT6", "FOXO3", "TERT", "KL"],
    "NOC66_Tissue_Repair_Resolution": ["HGF", "EGF", "EGFR", "MET", "STAT3", "SOCS3", "IL6", "VEGFA", "ANXA1", "SPP1"],
    "NOC67_Metabolic_Liver_Disease": ["PNPLA3", "TM6SF2", "MBOAT7", "HSD17B13", "FASN", "SCD", "SREBF1", "PPARA", "PPARG", "CD36"],
    "NOC68_Generic_Liver_Injury": ["DDIT4", "GDF15", "ATF3", "JUN", "FOS", "EGR1", "DUSP1", "HMOX1", "SQSTM1", "LCN2"],
    "NOC69_Regenerative_Proliferation": ["MKI67", "TOP2A", "CCNB1", "CDK1", "PCNA", "MCM2", "MCM6", "BIRC5", "AURKA", "FOXM1"],
    "NOC70_Tumor_Microenvironment": ["TGFB1", "CXCL10", "CCL2", "PDCD1", "CD274", "CTLA4", "VEGFA", "MMP9", "SPP1", "TREM2"],
    "NOC71_Blood_Liver_Shared": ["NFKBIA", "TNF", "IL1B", "CXCL8", "STAT1", "ISG15", "IFIT1", "NAMPT", "SOD2", "TXNIP"],
    "NOC72_Housekeeping_Reference": ["ACTB", "GAPDH", "POLR2A", "RPLP0", "RPS18", "B2M", "HPRT1", "TBP", "PPIA", "YWHAZ"],
}
NOC_PUBLIC72: Dict[str, List[str]] = dict(C1C.NOC_PUBLIC48)
NOC_PUBLIC72.update(NEW_MODULES_24)
if len(NOC_PUBLIC72) != 72:
    raise ValueError(f'Expected 72 modules, got {len(NOC_PUBLIC72)}')

# -------------------------------------------------------------------------
# Frozen 64 Evidence Dimensions (11 Families -> 144 x 64 = 9,216 slots)
# -------------------------------------------------------------------------
DIMS_64: List[Tuple[str, str]] = [
    # 1. Measurement & platform calibration (6)
    ("D01_AALE_SFL_Exact", "Measurement_Calibration"),
    ("D02_AALE_3pDGE_Exact", "Measurement_Calibration"),
    ("D03_AALE_Affy_NNK", "Measurement_Calibration"),
    ("D04_AALE_Recomputed_LOBO", "Measurement_Calibration"),
    ("D05_Null_FPR_Calibration", "Measurement_Calibration"),
    ("D06_Isoform_Assay_Compatibility", "Measurement_Calibration"),
    # 2. Temporal persistence & recovery (8)
    ("D07_Mouse_WT_Day1", "Temporal_Memory"),
    ("D08_Mouse_WT_Month10_TOST", "Temporal_Memory"),
    ("D09_Mouse_Mgmt_Day1", "Temporal_Memory"),
    ("D10_Mouse_Mgmt_Week10", "Temporal_Memory"),
    ("D11_Mouse_Mgmt_Month10", "Temporal_Memory"),
    ("D12_Mouse_Age_Adjusted_Memory", "Temporal_Memory"),
    ("D13_Mouse_Residual_Variance", "Temporal_Memory"),
    ("D14_Caco2_Temporal_1h_6h_24h", "Temporal_Memory"),
    # 3. Human exposure & biomonitoring (6)
    ("D15_GSE23919_Blood_Coverage", "Human_Exposure"),
    ("D16_GSE23919_Exposure_Linkage", "Human_Exposure"),
    ("D17_GSE23919_Blood_Epithelial_Transfer", "Human_Exposure"),
    ("D18_NHANES_TSNA_NNAL_Prevalence", "Human_Exposure"),
    ("D19_NHANES_NNAL_ALT_Adjusted", "Human_Exposure"),
    ("D20_NHANES_NNAL_WBC_Adjusted", "Human_Exposure"),
    # 4. Disease-stage replication (8)
    ("D21_GSE182860_Rat_DEN_HCC", "Disease_Replication"),
    ("D22_GSE93392_Mouse_Adenoma", "Disease_Replication"),
    ("D23_GSE93392_Mouse_AdvHCC", "Disease_Replication"),
    ("D24_GSE6764_Human_Cirrhosis", "Disease_Replication"),
    ("D25_GSE6764_Human_HCC", "Disease_Replication"),
    ("D26_GSE25097_HCC_vs_Healthy", "Disease_Replication"),
    ("D27_GSE25097_HCC_vs_Adjacent", "Disease_Replication"),
    ("D28_GSE45114_Paired_HCC", "Disease_Replication"),
    # 5. Epigenomic evidence (6)
    ("D29_GSE60753_HCC_vs_Normal_Meth", "Epigenomics"),
    ("D30_GSE60753_Cirr_vs_Normal_Meth", "Epigenomics"),
    ("D31_GSE60753_Promoter_vs_Body", "Epigenomics"),
    ("D32_GSE60753_Etiology_Heterogeneity", "Epigenomics"),
    ("D33_GSE60753_CellLine_Exclusion", "Epigenomics"),
    ("D34_RNA_Methylation_Concordance", "Epigenomics"),
    # 6. Cell-lineage attribution (6)
    ("D35_GSE149614_HCC_scRNA_Shift", "Cell_Lineage"),
    ("D36_GSE136103_Cirrhosis_Donor_Ref", "Cell_Lineage"),
    ("D37_GSE63726_Rat_Hep_vs_NPC", "Cell_Lineage"),
    ("D38_GSE115469_Human_Liver_Tau", "Cell_Lineage"),
    ("D39_HPA_Liver_Specificity", "Cell_Lineage"),
    ("D40_COL1A1_Stromal_Firewall", "Cell_Lineage"),
    # 7. Spatial architecture (6)
    ("D41_GSE332601_NDMA_MoransI", "Spatial_Architecture"),
    ("D42_GSE332601_Saline_MoransI", "Spatial_Architecture"),
    ("D43_GSE332601_Unit_Firewall", "Spatial_Architecture"),
    ("D44_GSE311383_Healthy_Zonation_Ref", "Spatial_Architecture"),
    ("D45_GSE292268_MASLD_Fibrosis_Spatial", "Spatial_Architecture"),
    ("D46_GSE280515_Generic_Injury_Spatial", "Spatial_Architecture"),
    # 8. Somatic & orthogonal evidence (5)
    ("D47_TCGA_LIHC_Mutation_Match", "Somatic_Orthogonal"),
    ("D48_TCGA_Adjusted_Enrichment", "Somatic_Orthogonal"),
    ("D49_PRJEB37808_Archive_vs_Analyzed", "Somatic_Orthogonal"),
    ("D50_PXD021142_Phospho_Audit", "Somatic_Orthogonal"),
    ("D51_TGGATES_Pathology_ALT", "Somatic_Orthogonal"),
    # 9. Specificity & negative controls (5)
    ("D52_GSE89632_Human_NASH", "Specificity_NegCtrl"),
    ("D53_GSE135251_MASLD_Fibrosis_RNAseq", "Specificity_NegCtrl"),
    ("D54_PHH_MNU_Mimic_Baseline", "Specificity_NegCtrl"),
    ("D55_Proliferation_Adjusted_HCC", "Specificity_NegCtrl"),
    ("D56_LODO_Driver_Removal", "Specificity_NegCtrl"),
    # 10. Cross-species & tissue covariance (4)
    ("D57_Rat_vs_Human_Polarity", "CrossSpecies_Tissue"),
    ("D58_PHH_PRH_RLV_Bioactivation", "CrossSpecies_Tissue"),
    ("D59_GSE304540_Liver_vs_BM", "CrossSpecies_Tissue"),
    ("D60_Mito_vs_Hepatocyte_Identity", "CrossSpecies_Tissue"),
    # 11. Provenance & independent replication (4)
    ("D61_Cohort_Independence_Firewall", "Provenance_Replication"),
    ("D62_OpenTargets_HCC_Context", "Provenance_Replication"),
    ("D63_OpenTargets_Cirrhosis_Context", "Provenance_Replication"),
    ("D64_Direct_Human_Exposure_Tier", "Provenance_Replication"),
]
if len(DIMS_64) != 64:
    raise ValueError(f'Expected 64 evidence dimensions, got {len(DIMS_64)}')


def write_strict_json(path: Path, obj: Any) -> None:
    def _clean(x):
        if isinstance(x, dict):
            return {str(k): _clean(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [_clean(v) for v in x]
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, (np.floating, float)):
            f = float(x)
            return None if (math.isnan(f) or math.isinf(f)) else f
        if isinstance(x, (np.bool_,)):
            return bool(x)
        return x
    path.write_text(json.dumps(_clean(obj), indent=2, allow_nan=False) + "\n")


def sha256_file(path: Path) -> Dict[str, Any]:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 16), b""):
            h.update(ch)
    return {"sha256": h.hexdigest(), "bytes": int(path.stat().st_size)}


def welch_de_matrix(df: pd.DataFrame, g1_cols: List[str], g0_cols: List[str], logged: bool = True) -> pd.DataFrame:
    """Fast vectorized Welch t-test + BH-FDR + 95% CI + TOST equivalence p-value (±log2(1.5))."""
    x1 = df[g1_cols].to_numpy(dtype=np.float64)
    x0 = df[g0_cols].to_numpy(dtype=np.float64)
    if not logged:
        x1 = np.log2(np.maximum(x1, 0.0) + 1.0)
        x0 = np.log2(np.maximum(x0, 0.0) + 1.0)
    n1 = np.sum(~np.isnan(x1), axis=1)
    n0 = np.sum(~np.isnan(x0), axis=1)
    m1 = np.nanmean(x1, axis=1)
    m0 = np.nanmean(x0, axis=1)
    v1 = np.nanvar(x1, axis=1, ddof=1)
    v0 = np.nanvar(x0, axis=1, ddof=1)
    lfc = m1 - m0
    se = np.sqrt(np.maximum(v1 / np.maximum(n1, 1) + v0 / np.maximum(n0, 1), 1e-12))
    # Welch-Satterthwaite df
    num = (v1 / np.maximum(n1, 1) + v0 / np.maximum(n0, 1)) ** 2
    den = ((v1 / np.maximum(n1, 1)) ** 2) / np.maximum(n1 - 1, 1) + ((v0 / np.maximum(n0, 1)) ** 2) / np.maximum(n0 - 1, 1)
    dof = np.where(den > 0, num / den, np.maximum(n1 + n0 - 2, 1))
    tstat = lfc / se
    pval = 2.0 * stats.t.sf(np.abs(tstat), np.maximum(dof, 1.0))
    pval = np.where(np.isfinite(pval), pval, 1.0)
    _, fdr, _, _ = multipletests(pval, method="fdr_bh")
    # 90% CI for TOST equivalence at delta = log2(1.5) = 0.58496
    delta = math.log2(1.5)
    t_low = (lfc - (-delta)) / se
    t_high = (delta - lfc) / se
    p_low = stats.t.sf(t_low, np.maximum(dof, 1.0))
    p_high = stats.t.sf(t_high, np.maximum(dof, 1.0))
    tost_p = np.maximum(p_low, p_high)
    tost_p = np.where(np.isfinite(tost_p), tost_p, 1.0)
    ci95 = stats.t.ppf(0.975, np.maximum(dof, 1.0)) * se
    return pd.DataFrame({
        "gene": df.index.astype(str),
        "log2FC": lfc,
        "se": se,
        "ci95_low": lfc - ci95,
        "ci95_high": lfc + ci95,
        "tstat": tstat,
        "pval": pval,
        "fdr": fdr,
        "tost_p_1p5": tost_p,
    }).set_index("gene")


def parse_geo_series_matrix(path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Parse GEO series_matrix.txt.gz into (sample_meta_df, expr_df)."""
    meta: Dict[str, List[str]] = {}
    char_idx = 0
    rows = []
    cols = None
    in_tbl = False
    with gzip.open(path, "rt", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("!Sample_geo_accession"):
                meta["gsm"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                meta["title"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_source_name_ch1"):
                meta["source"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                char_idx += 1
                meta[f"char_{char_idx}"] = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                hdr = next(f, "").rstrip("\r\n").split("\t")
                cols = [x.strip('"') for x in hdr]
            elif line.startswith("!series_matrix_table_end"):
                in_tbl = False
                break
            elif in_tbl and line:
                rows.append(line.split("\t"))
    meta_df = pd.DataFrame(meta)
    if rows and cols and len(cols) > 1:
        idx = [r[0].strip('"') for r in rows]
        vals = []
        for r in rows:
            vals.append([float(v) if v not in {"", "null", "NA", "NaN", "NULL"} else np.nan for v in r[1:len(cols)]])
        expr_df = pd.DataFrame(vals, index=idx, columns=cols[1:])
    else:
        expr_df = pd.DataFrame()
    return meta_df, expr_df
