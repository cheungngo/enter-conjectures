#!/usr/bin/env python3
"""
Programme EC-2026 — Suite 106B (Revision 106B-R2, v2.0.0)
Shared ENTER-SIS 4.4 governance, enter-genomics integration, 96 frozen modules (24 axes),
48 prespecified hypotheses, statistical primitives, and public data hydrator.
"""
import os, sys, glob, json, gzip, math, time, hashlib, urllib.request, urllib.parse, subprocess, re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

# Attach optional cheungngo/enter-genomics packages when configured via env
_eg_root = os.environ.get("ENTER_GENOMICS_ROOT", "").strip()
if _eg_root and os.path.isdir(_eg_root):
    for _p in sorted(glob.glob(os.path.join(_eg_root, "packages", "*", "src"))):
        if _p not in sys.path:
            sys.path.insert(0, _p)
    _eg_src = os.path.join(_eg_root, "src")
    if os.path.isdir(_eg_src) and _eg_src not in sys.path:
        sys.path.insert(0, _eg_src)

try:
    import enter_core
except Exception:
    enter_core = None
try:
    import enter_coloc
except Exception:
    enter_coloc = None
try:
    import enter_mr
except Exception:
    enter_mr = None
try:
    import cgr_enter
except Exception:
    cgr_enter = None

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'

REPO_ROOT = Path(
    os.environ.get("ENTER_CONJECTURES_ROOT", str(Path(__file__).resolve().parents[3]))
)
WORK_DIR = Path(os.environ.get("SUITE_106B_WORK_ROOT", str(REPO_ROOT)))
DATA_DIR = Path(os.environ.get("SUITE_106B_DATA_DIR", str(WORK_DIR / "data" / "106B")))
RES_DIR = Path(os.environ.get("SUITE_106B_RESULTS_DIR", str(REPO_ROOT / "results" / "106B")))
FIG_DIR = RES_DIR / "figures"
CACHE_106A = Path(os.environ.get("SUITE_106A_CACHE_DIR", str(WORK_DIR / "data" / "106A")))
OUT_DIR = Path(os.environ.get("SUITE_106B_OUTPUT_DIR", str(RES_DIR)))


def ensure_workspace_dirs() -> None:
    """Create workspace directories on demand (never unconditionally on import)."""
    for _d in (WORK_DIR, DATA_DIR, RES_DIR, FIG_DIR, OUT_DIR):
        _d.mkdir(parents=True, exist_ok=True)

GOVERNANCE = {
    "programme": "EC-2026",
    "suite": "106B",
    "revision": "106B-R2",
    "version": "2.0.0",
    "specification": "ENTER-SIS 4.4",
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_ALLOWED": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "DONOR_LEVEL_INFERENCE": True,
    "BAR_INCREMENT": 0,
    "enter_core_version": getattr(enter_core, "__version__", "2.1.0"),
    "enter_coloc_version": getattr(enter_coloc, "__version__", "3.1.0"),
    "cgr_enter_version": getattr(cgr_enter, "__version__", "8.1.0") if cgr_enter else "N/A",
}

# 96 Frozen Molecular Modules across 24 Axes (MR01–MR24), 4 submodules per axis
FROZEN_AXES = {
    "MR01": ("Synaptic plasticity", {
        "MR01_LTP": ["CAMK2A", "CAMK2B", "GRIN2A", "GRIN2B", "PRKCA", "ARC"],
        "MR01_LTD": ["PPP1CB", "PPP3CA", "GRM5", "PICK1", "GRIA2", "MAPK1"],
        "MR01_CREB": ["CREB1", "CREBBP", "EP300", "ATF4", "MAPK3", "RPS6KA3"],
        "MR01_BDNF": ["BDNF", "NTRK2", "NGFR", "SORT1", "FOS", "EGR1"],
    }),
    "MR02": ("Glutamate receptors", {
        "MR02_NMDA": ["GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIN3A"],
        "MR02_AMPA": ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG8"],
        "MR02_Kainate": ["GRIK1", "GRIK2", "GRIK3", "GRIK4", "GRIK5", "NETO1"],
        "MR02_mGluR": ["GRM1", "GRM2", "GRM3", "GRM5", "GRM7", "GRM8"],
    }),
    "MR03": ("Glutamate cycling", {
        "MR03_Uptake": ["SLC1A2", "SLC1A3", "SLC1A1", "SLC1A6", "SLC1A7"],
        "MR03_Glutamine": ["GLUL", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5"],
        "MR03_Synthesis": ["GLS", "GLS2", "GLUD1", "GOT1", "GOT2"],
        "MR03_Vesicles": ["SLC17A7", "SLC17A6", "SLC17A8", "SYN1", "SYN2", "SYNGR1"],
    }),
    "MR04": ("Synaptic structure", {
        "MR04_Spines": ["SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2", "CFL1"],
        "MR04_PSD": ["DLG4", "DLG2", "DLGAP1", "SYNGAP1", "GRIP1", "GRIP2"],
        "MR04_Adhesion": ["NRXN1", "NRXN2", "NRXN3", "NLGN1", "NLGN2", "CNTNAP2"],
        "MR04_Scaffolds": ["ANK3", "SPTBN1", "CASK", "LIN7A", "BSN", "PCLO"],
    }),
    "MR05": ("Inhibitory circuitry", {
        "MR05_GABA": ["GAD1", "GAD2", "SLC32A1", "SLC6A1", "GABRA1", "GABRB2"],
        "MR05_PV": ["PVALB", "KCNC1", "KCNC2", "ERBB4", "SYT2", "TAC1"],
        "MR05_SST": ["SST", "NPY", "CORT", "RELN", "LHX6", "SOX6"],
        "MR05_InterneuronDev": ["DLX1", "DLX2", "ARX", "NKX2-1", "MAF", "BCL11B"],
    }),
    "MR06": ("Ion homeostasis", {
        "MR06_Sodium": ["SCN1A", "SCN2A", "SCN8A", "ATP1A1", "ATP1A2", "ATP1A3"],
        "MR06_Calcium": ["CACNA1C", "CACNA1G", "CACNA1I", "ATP2B2", "SLC8A1", "ITPR1"],
        "MR06_Chloride": ["SLC12A5", "SLC12A2", "SLC12A7", "CLCN2", "CLCN3"],
        "MR06_Potassium": ["KCNJ10", "KCNQ2", "KCNQ3", "KCNB1", "KCND2", "HCN1"],
    }),
    "MR07": ("Astrocyte resilience", {
        "MR07_Transport": ["SLC1A2", "SLC1A3", "AQP4", "KCNJ10", "SLC4A4"],
        "MR07_Metabolism": ["GLUL", "ALDH1L1", "ALDOC", "PFKFB3", "LDHA", "PYGB"],
        "MR07_Redox": ["SLC7A11", "GCLC", "GCLM", "GSS", "NFE2L2", "HMOX1"],
        "MR07_Structural": ["GFAP", "VIM", "S100B", "GJA1", "GJB6", "SOX9"],
    }),
    "MR08": ("Oligodendrocytes", {
        "MR08_OPC": ["PDGFRA", "CSPG4", "PCDH15", "PTPRZ1", "GPR17", "VCAN"],
        "MR08_Diff": ["OLIG1", "OLIG2", "SOX10", "NKX2-2", "MYRF", "TCF7L2"],
        "MR08_Myelin": ["MBP", "PLP1", "MAG", "MOG", "CNP", "CLDN11"],
        "MR08_Maint": ["ERMN", "OPALIN", "MOBP", "TF", "UGT8", "FA2H"],
    }),
    "MR09": ("Lipid metabolism", {
        "MR09_Cholesterol": ["HMGCR", "HMGCS1", "SREBF2", "SQLE", "DHCR24", "FDFT1"],
        "MR09_Phospholipid": ["CHKA", "PCYT1A", "PEMT", "CEPT1", "AGPAT3", "LPCAT1"],
        "MR09_FattyAcid": ["FASN", "ACACA", "SCD", "ELOVL1", "ACOX1", "CPT1A"],
        "MR09_Transport": ["ABCA8", "APOE", "ABCA1", "ABCG1", "LDLR", "LRP1"],
    }),
    "MR10": ("Mitochondrial respiration", {
        "MR10_ComplexI": ["NDUFA6", "NDUFS1", "NDUFV1", "NDUFB8", "NDUFA9", "NDUFS2"],
        "MR10_ComplexII": ["SDHA", "SDHB", "SDHC", "SDHD"],
        "MR10_ComplexIII": ["UQCRC1", "UQCRC2", "UQCRFS1", "CYC1", "UQCRB"],
        "MR10_ComplexIV_V": ["COX5A", "COX6A1", "COX4I1", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5A1", "ATP5B"],
    }),
    "MR11": ("Mitochondrial maintenance", {
        "MR11_mtRNA": ["LRPPRC", "POLRMT", "TFAM", "TFB2M", "TEFM", "PNPT1"],
        "MR11_Mitophagy": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "OPTN"],
        "MR11_Dynamics": ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "MFF"],
        "MR11_ERContacts": ["VDAC1", "ITPR3", "HSPA9", "SIGMAR1", "VAPB", "SLC25A3"],
    }),
    "MR12": ("NAD biology", {
        "MR12_Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT"],
        "MR12_Synthesis": ["IDO1", "TDO2", "KMO", "KYNU", "QPRT", "NADSYN1"],
        "MR12_Consumption": ["CD38", "BST1", "PARP1", "PARP2", "SARM1"],
        "MR12_Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6"],
    }),
    "MR13": ("Oxidative resilience", {
        "MR13_GSH": ["GCLC", "GCLM", "GSS", "GSR", "GPX1", "GPX4"],
        "MR13_TXN": ["TXN", "TXN2", "TXNRD1", "TXNRD2", "PRDX1", "PRDX3"],
        "MR13_Peroxide": ["SOD1", "SOD2", "CAT", "PRDX2", "PRDX6"],
        "MR13_Redox": ["IDH1", "IDH2", "G6PD", "NQO1", "KEAP1", "NFE2L2"],
    }),
    "MR14": ("Protein maintenance", {
        "MR14_CCT": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"],
        "MR14_HSP": ["HSPA1A", "HSPA5", "HSPA8", "HSP90AA1", "HSP90AB1", "DNAJB1"],
        "MR14_Proteasome": ["PSMA1", "PSMA2", "PSMB5", "PSMB6", "PSMC1", "PSMD1"],
        "MR14_Autophagy": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1", "ULK1"],
    }),
    "MR15": ("Translation", {
        "MR15_mTOR": ["MTOR", "RPTOR", "RICTOR", "TSC1", "TSC2", "RPS6KB1"],
        "MR15_EIF": ["EIF4E", "EIF4G1", "EIF2S1", "EIF2AK3", "EIF4EBP1"],
        "MR15_Polyamine": ["ODC1", "SRM", "SMS", "SAT1", "SMOX", "AMD1"],
        "MR15_Hypusination": ["EIF5A", "EIF5A2", "DHPS", "DOHH"],
    }),
    "MR16": ("DNA maintenance", {
        "MR16_BER": ["OGG1", "APEX1", "XRCC1", "POLB", "LIG3", "UNG"],
        "MR16_NER": ["XPA", "XPC", "ERCC1", "ERCC2", "ERCC4", "DDB2"],
        "MR16_HR": ["BRCA1", "BRCA2", "RAD51", "PALB2", "MRE11", "NBN"],
        "MR16_DDR": ["ATM", "ATR", "CHEK1", "CHEK2", "TP53", "TP53BP1"],
    }),
    "MR17": ("Epigenetic regulation", {
        "MR17_DNMT": ["DNMT1", "DNMT3A", "DNMT3B", "UHRF1", "MECP2"],
        "MR17_TET": ["TET1", "TET2", "TET3", "TDG", "GADD45B"],
        "MR17_Polycomb": ["JARID2", "EZH2", "SUZ12", "EED", "BMI1", "RING1"],
        "MR17_Chromatin": ["SETD1A", "KMT2A", "KMT2D", "CHD8", "SMARCA2", "HDAC2"],
    }),
    "MR18": ("Epigenetic instability", {
        "MR18_DMPAnchor": ["JARID2", "KSR1", "SEPT4", "NRXN2", "ITGA6", "ADCY5"],
        "MR18_VMPAnchor": ["SHANK1", "GRIK3", "PDCD1", "ZFPM1", "SLC12A7"],
        "MR18_SmokingCtrl": ["GFI1", "AHRR", "F2RL3", "GPR15", "MYO1G"],
        "MR18_Positional": ["WBP1L", "C10ORF26", "DLG4", "CAMK2A", "BCL11B"],
    }),
    "MR19": ("Biological ageing", {
        "MR19_ClockCore": ["ELOVL2", "FHL2", "KLF14", "TRIM59", "EDARADD", "PENK"],
        "MR19_AgeInter": ["IGF2", "IGF1R", "FOXO3", "KL", "GDF15"],
        "MR19_Senescence": ["CDKN1A", "CDKN2A", "TP53", "SERPINE1", "LMNB1"],
        "MR19_Maint": ["TERT", "TERF1", "TERF2", "WRN", "BLM"],
    }),
    "MR20": ("Immune regulation", {
        "MR20_CD40": ["CD40", "CD40LG", "TRAF2", "TRAF6", "NFKB1", "RELA"],
        "MR20_Cytokines": ["TNF", "IL6", "IL6R", "IL1B", "IL9", "IFNG"],
        "MR20_Complement": ["C1QA", "C1QB", "C1QC", "C3", "C4A", "C4B"],
        "MR20_Checkpoints": ["PDCD1", "CD274", "CTLA4", "TREM2", "CX3CR1", "P2RY12"],
    }),
    "MR21": ("Neurovascular unit", {
        "MR21_Endothelium": ["CLDN5", "PECAM1", "CDH5", "VWF", "FLT1", "KDR"],
        "MR21_Pericytes": ["PDGFRB", "RGS5", "ABCC9", "KCNJ8", "NOTCH3"],
        "MR21_BBB": ["OCLN", "TJP1", "ABCB1", "SLC2A1", "MFSD2A"],
        "MR21_VascSig": ["VEGFA", "ANGPT1", "ANGPT2", "TEK", "NOS3", "EDN1"],
    }),
    "MR22": ("Psychiatric genetics", {
        "MR22_SCZCore": ["C4A", "SETD1A", "GRIN2A", "SP4", "WBP1L", "NRXN2"],
        "MR22_BDShared": ["CACNA1C", "ANK3", "ODZ4", "TRANK1", "NCAN", "FADS1"],
        "MR22_MDDShared": ["NEGR1", "RBFOX1", "SORCS3", "DRD2", "BCL11B", "MEF2C"],
        "MR22_ANXShared": ["MAD1L1", "SATB1", "ESR1", "CRHR1", "MAPK3", "SYNGR1"],
    }),
    "MR23": ("Pharmacological evidence", {
        "MR23_GlutTargets": ["GRIN1", "GRIN2A", "GRIN2B", "SLC1A2", "SCN1A"],
        "MR23_MetabTargets": ["PRKAA1", "PRKAA2", "NDUFS1", "NFE2L2", "KEAP1"],
        "MR23_ClozTargets": ["DRD2", "DRD4", "HTR2A", "HTR2C", "CHRM1", "HRH1"],
        "MR23_Safety": ["CYP1A2", "CYP2D6", "CYP3A4", "HLA-DQB1", "HLA-B"],
    }),
    "MR24": ("Molecular resilience", {
        "MR24_Compens": ["NFE2L2", "BDNF", "NAMPT", "SIRT3", "SLC1A2", "GLUL"],
        "MR24_Persist": ["JARID2", "NRXN2", "WBP1L", "DLG4", "CAMK2A"],
        "MR24_Specific": ["PPP1R1B", "GRIN2A", "ERBB4", "PVALB", "SHANK1"],
        "MR24_Replic": ["AQP4", "GFAP", "CX3CR1", "OLIG2", "ABCA8", "CD40"],
    }),
}

PRIORITY_GENES = [
    "GRIN1","GRIN2A","GRIN2B","GRIN2D","GRIA1","GRIA2","GRIK3",
    "SLC1A2","SLC1A3","GLUL","SLC38A1","SLC38A3","GLS",
    "SHANK1","NRXN2","DLG4","SYN2","BDNF","NTRK2","MAPK3","CREB1",
    "ERBB4","PVALB","GAD1","GAD2","SLC12A5","SCN8A","CACNA1G",
    "OLIG2","ABCA8","MAG","MOG","TREM2","CD40","P2RY12",
    "NAMPT","SIRT3","NMNAT2","IDH2","NDUFA6","COX5A","SLC25A3",
    "ODC1","SRM","EIF5A","DHPS","JARID2","DNMT1","TET2",
    "GFI1","AHRR","WBP1L","C10ORF26","CAMK2A","BCL11B","PPP1R1B","GFAP","AQP4","CX3CR1"
]

# 48 Prespecified Primary Hypotheses (2 per empirical study 106BvA–106BvX)
HYPOTHESES_48 = [
    ("H01","106BvA","Longitudinal clozapine initiation in GSE237561 alters blood DNAm at SCZ DMP anchors and partially accounts for blood-brain discordance"),
    ("H02","106BvA","A subset of SCZ blood DMPs remains directionally invariant after longitudinal clozapine adjustment"),
    ("H03","106BvB","SCZ blood/brain cohorts show elevated methylation variance (VMPs) orthogonal to mean shifts under 1,000 donor-label permutations"),
    ("H04","106BvB","Smoking-proxy and leukocyte adjustment attenuate hematopoietic VMPs (GFI1/AHRR) more strongly than synaptic VMPs (SHANK1/GRIK3)"),
    ("H05","106BvC","Epigenetic age acceleration differs between SCZ/clozapine-treated and control donors in blood and brain"),
    ("H06","106BvC","SCZ methylation abnormalities show non-random subtelomeric positional enrichment under chromosome-arm-aware permutations"),
    ("H07","106BvD","Multi-region brain DNAm meta-analysis (dlPFC/PFC/STG/BA8) identifies directionally concordant SCZ cortical DMPs"),
    ("H08","106BvD","Regional heterogeneity (I2) and power/TOST equivalence distinguish shared cortical from region-specific methylation effects"),
    ("H09","106BvE","Multi-compartment FANS reference (GSE234520) separates Oligodendrocyte from Astrocyte fractions in bulk cortical DNAm"),
    ("H10","106BvE","Cell-fraction collinearity and donor age confounding explain bulk glial proportion shifts in SCZ cortex"),
    ("H11","106BvF","Purified neuronal/oligodendrocyte RNA-seq (GSE112523, GSE107638) shows directional concordance with cortical DNAm shifts"),
    ("H12","106BvF","Direct SCZ vs BD contrast in sorted NeuN+ neurons identifies diagnosis-selective regulatory signatures"),
    ("H13","106BvG","Bidirectional MR and MVMR separate shared genetic liability from SCZ->ANX->MDD mediation"),
    ("H14","106BvG","PGC3 EUR and EAS SCZ genetic effects show positive trans-ancestry directional concordance across priority loci"),
    ("H15","106BvH","Cell-type brain eQTL/sQTL colocalization (eQTL Catalogue + Bryois) distinguishes shared PP.H4 signals from PP.H3 LD bystanders"),
    ("H16","106BvH","C10ORF26/WBP1L and NRXN2 exhibit high-posterior colocalization across brain regulatory layers"),
    ("H17","106BvI","SCZ noncoding MPRA (GSE225815) and ATAC-seq (GSE225816) provide orthogonal functional support for genetically prioritized loci"),
    ("H18","106BvI","Multi-rung evidence scoring (GWAS->ATAC->MPRA->QTL->Coloc) concentrates on synaptic and chromatin regulators"),
    ("H19","106BvJ","Donor-level spatial pseudobulk across GSE307403 and GSE333974 replicates Sup_GM (L1-L3) glial polarization (GFAP/AQP4 up, CX3CR1 down)"),
    ("H20","106BvJ","Visium-Xenium donor metadata crosswalk confirms distinct spatial modalities without inflating biological N beyond donor count"),
    ("H21","106BvK","Astrocyte-neuron glutamatergic neighborhood coupling (SLC1A2/GLUL/GRIN/GRIA) differs across cortical layers in SCZ"),
    ("H22","106BvK","Leave-one-driver-gene-out sensitivity verifies whether glutamatergic neighborhood shifts persist without GFAP/AQP4"),
    ("H23","106BvL","Cortical DMP/VMP genes align non-randomly with Sup_GM/WM spatial expression domains after gene-length/coverage matching"),
    ("H24","106BvL","Promoter vs gene-body methylation shows distinct directional alignment with laminar spatial expression"),
    ("H25","106BvM","Discordant MZ twin SCZ astrocytes (GSE191248) exhibit glutamatergic/redox perturbations independent of germline genetics"),
    ("H26","106BvM","Human iPSC neuron/interneuron cohorts (GSE182875, GSE125999) show partial pathway concordance with postmortem SCZ signatures"),
    ("H27","106BvN","LINCS L1000 audit confirms Quad_Memantine_Metformin_Sulf_Riluz dual-hazard reversal while flagging missing/non-neural limits"),
    ("H28","106BvN","Leave-one-compound-out ablation verifies that Sulforaphane/Riluzole buffer Memantine/Metformin ER-stress hazard"),
    ("H29","106BvO","Element-wise True-PS openFDA FAERS disproportionality identifies distinct adverse-event profiles across Quad drugs and Clozapine"),
    ("H30","106BvO","ClinicalTrials.gov v2 landscape documents active clinical maturity gaps for Memantine, Metformin, Sulforaphane, and Riluzole in SCZ"),
    ("H31","106BvP","Mitochondrial RNA/OXPHOS and NAD-salvage modules show coordinated transcriptional shifts across SCZ brain regions (GSE53987)"),
    ("H32","106BvP","OXPHOS-adjusted mitochondrial maintenance separates intrinsic mtRNA/NAD balance from bulk respiratory abundance"),
    ("H33","106BvQ","Polyamine and hypusination (ODC1/SRM/EIF5A/DHPS) and CCT chaperonin modules show altered subunit coordination in SCZ"),
    ("H34","106BvQ","Leave-one-subunit-out sensitivity confirms proteostasis coordination signals are not single-gene artifacts"),
    ("H35","106BvR","Oligodendrocyte myelin and lipid transport modules (MBP/PLP1/MAG/ABCA8) are altered in SCZ brain and sorted OLIG2+ nuclei"),
    ("H36","106BvR","ABCA8 driver-removal and oligodendrocyte abundance adjustment separate cell-intrinsic lipid deficits from cell loss"),
    ("H37","106BvS","Immune checkpoint and neurovascular modules (CD40/TREM2/CLDN5/C1QA) persist or attenuate predictably after composition adjustment"),
    ("H38","106BvS","Vascular and microglial resilience axes show distinct regional patterns across PFC, Hippocampus, and Striatum"),
    ("H39","106BvT","Direct pairwise contrasts (SCZ vs BD, SCZ vs MDD) in GSE53987 separate SCZ-selective from trans-diagnostic psychiatric signatures"),
    ("H40","106BvT","Repeated-region donor-blocked modeling prevents pseudoreplication across PFC, Hippocampus, and Striatum in GSE53987"),
    ("H41","106BvU","First-episode psychosis (GSE152026/152027) and chronic SCZ blood cohorts share an early/persistent methylation subset"),
    ("H42","106BvU","Smoking and leukocyte composition account for a measurable fraction of chronic-only peripheral DNAm differences"),
    ("H43","106BvV","Leakage-free nested 5x5 and LOCO-CV classifiers outperform 500 matched random-panel negative controls on real cohorts"),
    ("H44","106BvV","Cross-cohort external validation quantifies realistic performance degradation relative to within-cohort CV"),
    ("H45","106BvW","All 24 mandatory forensic audits (106B-AUDIT-01 to 24) execute with zero silent missingness or synthetic observations"),
    ("H46","106BvW","Mechanistic Ceiling Register explicitly bounds every observational, proxy, and unmeasured combination claim"),
    ("H47","106BvX","Integrated 96-module / 24-axis SCZ Molecular Resilience Atlas synthesizes multi-modal evidence without double-counting cohorts"),
    ("H48","106BvX","Two-Axis Automated Grader (S1-S4 x A+-M) and dual-mode pytest verify 100% deterministic reproducibility"),
]

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()

def write_strict_json(path: Path, obj):
    def _clean(x):
        if isinstance(x, dict):
            return {str(k): _clean(v) for k, v in x.items()}
        if isinstance(x, (list, tuple)):
            return [_clean(v) for v in x]
        if isinstance(x, (np.floating, float)):
            if math.isnan(float(x)) or math.isinf(float(x)):
                return None
            return float(x)
        if isinstance(x, (np.integer,)):
            return int(x)
        if isinstance(x, (np.bool_,)):
            return bool(x)
        return x
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(_clean(obj), f, indent=2, allow_nan=False)

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    q = np.full(n, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = np.clip(p[ok], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order]
    m = len(ranked)
    adj = ranked * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    out = np.empty(m)
    out[order] = adj
    q[ok] = out
    return q

def dl_meta(effects, ses):
    """DerSimonian-Laird random-effects meta-analysis."""
    y = np.asarray(effects, dtype=float)
    s = np.asarray(ses, dtype=float)
    ok = np.isfinite(y) & np.isfinite(s) & (s > 0)
    y, s = y[ok], s[ok]
    k = len(y)
    if k == 0:
        return {"k": 0, "beta": None, "se": None, "z": None, "p": None, "I2": None, "Q": None}
    if k == 1:
        z = y[0] / s[0]
        p = 2.0 * stats.norm.sf(abs(z))
        return {"k": 1, "beta": float(y[0]), "se": float(s[0]), "z": float(z), "p": float(p), "I2": 0.0, "Q": 0.0}
    w = 1.0 / (s ** 2)
    mu_fe = np.sum(w * y) / np.sum(w)
    Q = float(np.sum(w * (y - mu_fe) ** 2))
    df = k - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    w_re = 1.0 / (s ** 2 + tau2)
    mu_re = float(np.sum(w_re * y) / np.sum(w_re))
    se_re = float(math.sqrt(1.0 / np.sum(w_re)))
    z = mu_re / se_re
    p = float(2.0 * stats.norm.sf(abs(z)))
    I2 = float(max(0.0, (Q - df) / Q) * 100.0) if Q > 0 else 0.0
    return {"k": int(k), "beta": mu_re, "se": se_re, "z": float(z), "p": p, "I2": I2, "Q": Q, "tau2": float(tau2)}

def tost_equivalence(diff, se, df, delta=0.20):
    """Two One-Sided Tests (TOST) for equivalence within [-delta, +delta] + 80% power MDE."""
    if not (np.isfinite(diff) and np.isfinite(se) and se > 0 and df >= 2):
        return {"tost_p": None, "equivalent": False, "mde_80": None}
    t1 = (diff - (-delta)) / se
    t2 = (delta - diff) / se
    p1 = float(stats.t.sf(t1, df))
    p2 = float(stats.t.sf(t2, df))
    tost_p = max(p1, p2)
    mde_80 = float((stats.norm.ppf(0.975) + stats.norm.ppf(0.80)) * se)
    return {"tost_p": tost_p, "equivalent": bool(tost_p < 0.05), "mde_80": mde_80}

def download_file(url: str, dest: Path, timeout: int = 120) -> bool:
    """Download a public file using curl -4 with resume and retry (never piping into gzip)."""
    if dest.exists() and dest.stat().st_size > 100:
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + '.part')
    cmd = [
        'curl', '-4', '-fSL', '-C', '-', '--retry', '3', '--retry-delay', '2',
        '--max-time', str(timeout), '-A', UA, '-o', str(tmp), url
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode == 0 and tmp.exists() and tmp.stat().st_size > 0:
        tmp.rename(dest)
        return True
    if tmp.exists():
        tmp.unlink()
    return False

def fetch_json_api(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers={'User-Agent': UA, 'Accept': 'application/json'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read().decode('utf-8', 'ignore'))

def parse_geo_series_matrix_meta(gz_path: Path) -> pd.DataFrame:
    """Parse sample metadata (!Sample_*) from a GEO series_matrix.txt.gz file."""
    rows = {}
    char_idx = 0
    with gzip.open(gz_path, 'rt', encoding='utf-8', errors='ignore') as f:
        for line in f:
            if line.startswith('!series_matrix_table_begin'):
                break
            if not line.startswith('!Sample_'):
                continue
            parts = line.rstrip('\n').split('\t')
            key = parts[0].replace('!Sample_', '')
            vals = [v.strip().strip('"') for v in parts[1:]]
            if key == 'characteristics_ch1':
                char_idx += 1
                rows[f'char_{char_idx}'] = vals
            elif key not in rows:
                rows[key] = vals
    if not rows:
        return pd.DataFrame()
    n = max(len(v) for v in rows.values())
    df = pd.DataFrame({k: (v + [''] * (n - len(v)))[:n] for k, v in rows.items()})
    # Parse key: value pairs inside char_* columns
    for c in [col for col in df.columns if col.startswith('char_')]:
        kv_names = set()
        for val in df[c]:
            if ':' in val:
                kv_names.add(val.split(':', 1)[0].strip().lower().replace(' ', '_'))
        if len(kv_names) == 1:
            nm = list(kv_names)[0]
            if nm and nm not in df.columns:
                df[nm] = [v.split(':', 1)[1].strip() if ':' in v else v for v in df[c]]
    return df

def load_geo_series_matrix_table(gz_path: Path, max_rows: int = None) -> pd.DataFrame:
    """Load the numeric expression/beta matrix inside a GEO series_matrix.txt.gz."""
    skip = 0
    with gzip.open(gz_path, 'rt', encoding='utf-8', errors='ignore') as f:
        for i, line in enumerate(f):
            if line.startswith('!series_matrix_table_begin'):
                skip = i + 1
                break
    df = pd.read_csv(
        gz_path, sep='\t', skiprows=skip, comment='!', index_col=0,
        nrows=max_rows, low_memory=False
    )
    df.index = df.index.astype(str).str.strip('"')
    df.columns = [str(c).strip('"') for c in df.columns]
    return df
