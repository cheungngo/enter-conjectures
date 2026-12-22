"""Frozen configuration, registries, modules, claims, and governance constants for Suite 091K v2.0."""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

PROGRAMME = "EC-2026"
SUITE_ID = "091K"
SUITE_VERSION = "2.0.0"
GOVERNANCE = "ENTER-SIS-4.4"
BAR_INCREMENT = 0
PRIMARY_FDR = 0.05
CONFIDENCE_LEVEL = 0.95
BOOTSTRAP_ITERATIONS = 2000
PERMUTATION_ITERATIONS = 10000
MATCHED_CONTROL_PANELS = 500
COLOC_P12_PRIMARY = 1e-5
COLOC_P12_SENSITIVITY = 1e-6
MASTER_SEED = 20260911

USER_AGENT = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

ALL_25_STUDIES = [
    "091Kv0",
    "091KvA", "091KvB", "091KvC", "091KvD",
    "091KvE", "091KvF", "091KvG", "091KvH",
    "091KvI", "091KvJ", "091KvK", "091KvL",
    "091KvM", "091KvN", "091KvO", "091KvP",
    "091KvQ", "091KvR", "091KvS", "091KvT",
    "091KvU", "091KvV", "091KvW", "091KvX",
]

VALID_FINAL_CLASSIFICATIONS = {
    "SUPPORTED_REPLICATED",
    "SUPPORTED_INDEPENDENT_HUMAN_COHORT",
    "SUPPORTED_CONTEXT_SPECIFIC",
    "SUPPORTED_HUMAN_IN_VITRO",
    "SUPPORTED_ANATOMICAL_LOCALIZATION",
    "SUPPORTED_REGULATORY_ASSOCIATION",
    "DIRECTIONAL_CONFLICT",
    "PRIOR_SENSITIVE",
    "DRIVER_DEPENDENT",
    "DENSE_LD_SENSITIVE",
    "COMPOSITION_SENSITIVE",
    "TEMPORALLY_CONFOUNDED",
    "SEX_COHORT_CONFOUNDED",
    "METABOLICALLY_CONFOUNDED",
    "PROXY_ONLY",
    "DESCRIPTIVE_ONLY",
    "EQUIVALENCE_SUPPORTED",
    "NOT_SUPPORTED",
    "UNDERPOWERED",
    "NOT_IDENTIFIABLE",
    "bot_MISS",
}

def get_base_dir() -> Path:
    env = os.environ.get("EC_091K_BASE_DIR")
    if env:
        return Path(env)
    return Path(__file__).resolve().parents[3]

def get_data_dir() -> Path:
    env = os.environ.get("EC_DATA_DIR")
    if env:
        p = Path(env)
    else:
        p = Path(tempfile.gettempdir()) / "ec_091k_data"
    p.mkdir(parents=True, exist_ok=True)
    return p

def get_results_dir() -> Path:
    env = os.environ.get("EC_RES_DIR")
    if env:
        p = Path(env)
    else:
        p = get_base_dir() / "results" / "091K"
    p.mkdir(parents=True, exist_ok=True)
    return p

def get_configs_dir() -> Path:
    return get_base_dir() / "configs" / "091K"

def get_scratch_dir() -> Path:
    env = os.environ.get("EC_SCRATCH_DIR")
    p = Path(env) if env else Path(tempfile.gettempdir()) / "ec_091k_scratch"
    p.mkdir(parents=True, exist_ok=True)
    return p

def load_frozen_091j_modules() -> dict[str, Any]:
    path = get_configs_dir() / "frozen_091j_modules.json"
    return json.loads(path.read_text(encoding="utf-8"))

# 19 unique frozen genetic candidates (15 from 091I/091J + 4 non-duplicated CGR anchors)
CANDIDATE_15_091J = [
    "RHOA", "RHOB", "ERBB4", "PLEKHG3", "LDB2",
    "SPATA13", "TNR", "TENM2", "NEXN", "CCDC25",
    "KCNQ2", "CYP1A1", "GCH1", "GIGYF1", "CD40",
]
CANDIDATE_4_CGR_NEW = ["GRIN2A", "CACNA1C", "MAPK3", "SLC12A5"]
CANDIDATE_19_GENES = CANDIDATE_15_091J + CANDIDATE_4_CGR_NEW

# 12 CGR-inspired extension modules (K01-K12), frozen prior to validation
EXTENSION_12_MODULES: dict[str, dict[str, Any]] = {
    "K01": {
        "family": "K_Ion_Channel",
        "name": "Sodium-channel expression",
        "anchors": ["SCN8A", "SCN2A", "SCN1A"],
        "genes": ["SCN8A", "SCN2A", "SCN1A", "SCN3A", "SCN1B", "SCN2B", "SCN3B", "SCN4B", "ANK3", "FGF12", "FGF13", "FGF14"],
    },
    "K02": {
        "family": "K_Ion_Channel",
        "name": "Calcium-channel expression",
        "anchors": ["CACNA1G", "CACNA1C", "CACNA1A"],
        "genes": ["CACNA1G", "CACNA1C", "CACNA1A", "CACNA1B", "CACNA1D", "CACNA1E", "CACNA1H", "CACNA1I", "CACNB2", "CACNB4", "CACNA2D1", "CACNA2D2"],
    },
    "K03": {
        "family": "K_Ion_Channel",
        "name": "Chloride-associated transport",
        "anchors": ["SLC12A5", "SLC12A2"],
        "genes": ["SLC12A5", "SLC12A2", "SLC12A4", "SLC12A6", "SLC12A7", "WNK1", "WNK3", "OXSR1", "STK39", "GABRA1", "GABRB2", "GABRG2"],
    },
    "K04": {
        "family": "K_Glia_NVU",
        "name": "Astrocytic glutamate metabolism",
        "anchors": ["SLC1A2", "SLC1A3", "GLUL"],
        "genes": ["SLC1A2", "SLC1A3", "GLUL", "SLC38A3", "SLC38A5", "AQP4", "ALDH1L1", "GFAP", "GJA1", "KCNJ10", "S100B", "SOX9"],
    },
    "K05": {
        "family": "K_Glia_NVU",
        "name": "Myelin maintenance",
        "anchors": ["MBP", "PLP1", "MOG"],
        "genes": ["MBP", "PLP1", "MOG", "MAG", "CNP", "CLDN11", "MOBP", "OPALIN", "ERMN", "FA2H", "UGT8", "MYRF"],
    },
    "K06": {
        "family": "K_Glia_NVU",
        "name": "OPC identity",
        "anchors": ["PDGFRA", "CSPG4", "OLIG2"],
        "genes": ["PDGFRA", "CSPG4", "OLIG2", "OLIG1", "SOX10", "NKX2-2", "GPR17", "PCDH15", "VCAN", "PTPRZ1", "TNR", "BCAN"],
    },
    "K07": {
        "family": "K_Glia_NVU",
        "name": "Neurovascular identity",
        "anchors": ["CLDN5", "PECAM1", "RGS5"],
        "genes": ["CLDN5", "PECAM1", "RGS5", "PDGFRB", "FLT1", "KDR", "VWF", "CDH5", "ABCB1", "SLC2A1", "MFSD2A", "CD40"],
    },
    "K08": {
        "family": "K_Bioenergetics",
        "name": "Mitochondrial phosphate transport",
        "anchors": ["SLC25A3", "SLC25A4"],
        "genes": ["SLC25A3", "SLC25A4", "SLC25A5", "SLC25A6", "SLC25A12", "SLC25A13", "SLC25A22", "ATP5F1A", "ATP5F1B", "ATP5MC1", "VDAC1", "CKMT1A"],
    },
    "K09": {
        "family": "K_Bioenergetics",
        "name": "Mitochondrial translation",
        "anchors": ["MRPL34", "MRPS27", "LARS2"],
        "genes": ["MRPL34", "MRPS27", "LARS2", "MRPL12", "MRPL15", "MRPL23", "MRPS12", "MRPS18B", "TUFM", "TSFM", "GFM1", "MARS2"],
    },
    "K10": {
        "family": "K_Bioenergetics",
        "name": "NAD-associated maintenance",
        "anchors": ["NAMPT", "SIRT3", "NMNAT1"],
        "genes": ["NAMPT", "SIRT3", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "NAPRT", "SIRT1", "SIRT5", "PARP1", "CD38"],
    },
    "K11": {
        "family": "K_Bioenergetics",
        "name": "Chaperonin coordination",
        "anchors": ["TCP1", "CCT2", "CCT3", "CCT4"],
        "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA8", "HSP90AA1", "HSPD1", "HSPE1"],
    },
    "K12": {
        "family": "K_Bioenergetics",
        "name": "Redox maintenance",
        "anchors": ["SOD2", "GPX4", "PRDX3"],
        "genes": ["SOD2", "GPX4", "PRDX3", "SOD1", "GPX1", "PRDX1", "PRDX5", "TXN2", "TXNRD2", "GSR", "GCLC", "NFE2L2"],
    },
}

# 12 Mitochondrial / Cellular Maintenance Axes for 091KvR (R01-R12)
MAINTENANCE_12_AXES: dict[str, dict[str, Any]] = {
    "R01": {"name": "Respiratory Complex I", "genes": ["NDUFA1", "NDUFA2", "NDUFA4", "NDUFA6", "NDUFA9", "NDUFB8", "NDUFS1", "NDUFS2", "NDUFS3", "NDUFV1", "NDUFV2"]},
    "R02": {"name": "Respiratory Complexes II-V", "genes": ["SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "COX6A1", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO"]},
    "R03": {"name": "Mitochondrial ribosome", "genes": ["MRPL12", "MRPL15", "MRPL23", "MRPL34", "MRPL37", "MRPS12", "MRPS18B", "MRPS22", "MRPS27", "MRPS34"]},
    "R04": {"name": "Mitochondrial RNA maintenance", "genes": ["POLRMT", "TFAM", "TFB2M", "TEFM", "LRPPRC", "SLIRP", "PNPT1", "SUPV3L1", "FASTKD2", "ELAC2"]},
    "R05": {"name": "Mitochondrial protein import", "genes": ["TOMM20", "TOMM22", "TOMM40", "TOMM70", "TIMM17A", "TIMM23", "TIMM44", "TIMM50", "HSPA9", "SAMM50"]},
    "R06": {"name": "NAD biosynthesis", "genes": ["NAMPT", "NAPRT", "NMNAT1", "NMNAT2", "NMNAT3", "NMRK1", "NMRK2", "QPRT", "NADSYN1", "KMO"]},
    "R07": {"name": "NAD consumption", "genes": ["PARP1", "PARP2", "CD38", "BST1", "SARM1", "ART1", "ART3", "TIPARP"]},
    "R08": {"name": "Sirtuin-associated expression", "genes": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7", "PPARGC1A", "FOXO3"]},
    "R09": {"name": "Cytosolic translation", "genes": ["RPL3", "RPL4", "RPL5", "RPL7", "RPS3", "RPS6", "RPS18", "EEF1A1", "EEF2", "EIF4E", "EIF4G1"]},
    "R10": {"name": "Redox-associated transcription", "genes": ["SOD1", "SOD2", "GPX1", "GPX4", "PRDX1", "PRDX3", "PRDX5", "TXN", "TXN2", "TXNRD2", "GSR", "NFE2L2"]},
    "R11": {"name": "Protein-folding maintenance", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "HSPA8", "HSP90AA1", "HSPD1", "HSPE1"]},
    "R12": {"name": "Autophagy-associated transcription", "genes": ["BECN1", "ATG5", "ATG7", "ATG12", "ULK1", "MAP1LC3B", "SQSTM1", "PINK1", "PRKN", "BNIP3L", "TFEB"]},
}

# Frozen spatial neighbourhood anchors for 091KvT
NEIGHBOURHOOD_ANCHORS: dict[str, list[str]] = {
    "Excitatory_Neurons": ["SLC17A7", "SATB2", "CAMK2A", "NRGN"],
    "Inhibitory_Neurons": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST"],
    "Astrocytes": ["SLC1A2", "SLC1A3", "GLUL", "AQP4", "ALDH1L1"],
    "Microglia": ["P2RY12", "CX3CR1", "TMEM119", "C1QA", "AIF1"],
    "OPCs": ["PDGFRA", "CSPG4", "OLIG2", "VCAN"],
    "Oligodendrocytes": ["MBP", "MOG", "PLP1", "MAG", "MOBP"],
    "Endothelial_Cells": ["CLDN5", "PECAM1", "FLT1", "VWF"],
    "Pericytes": ["RGS5", "PDGFRB", "NOTCH3", "ABCC9"],
}

# 31 GEO + external public dataset registry (exact direct repository URLs)
DATASET_REGISTRY: list[dict[str, Any]] = [
    {"id": "D01", "accession": "GSE172074", "category": "geo", "status": "A", "study": "091KvA", "context": "Pig psilocybin cortex RNA-seq (n=23)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE172nnn/GSE172074/suppl/GSE172074_featureCounts_ensGene.txt.gz", "soft_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE172nnn/GSE172074/soft/GSE172074_family.soft.gz"},
    {"id": "D02", "accession": "GSE341751", "category": "geo", "status": "B", "study": "091KvB", "context": "Human ketamine/ECT longitudinal blood", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE341nnn/GSE341751/soft/GSE341751_family.soft.gz"},
    {"id": "D03", "accession": "GSE234669", "category": "geo", "status": "A", "study": "091KvB", "context": "Human TRD PBMC ECT/ketamine/TAU (n=35)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234669/suppl/GSE234669_RAW.tar", "soft_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE234nnn/GSE234669/soft/GSE234669_family.soft.gz"},
    {"id": "D04", "accession": "GSE194289", "category": "geo", "status": "A", "study": "091KvC", "context": "Rat 27-region fluoxetine RNA-seq", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194289/suppl/GSE194289_RAW.tar", "soft_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194289/soft/GSE194289_family.soft.gz"},
    {"id": "D05", "accession": "GSE330695", "category": "geo", "status": "B", "study": "091KvC", "context": "Rat esketamine comorbid depression ACC", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330695/soft/GSE330695_family.soft.gz"},
    {"id": "D06", "accession": "GSE191016", "category": "geo", "status": "A", "study": "091KvC", "context": "Mouse ketamine mPFC/BLA single-cell (737 MB Colab)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE191nnn/GSE191016/soft/GSE191016_family.soft.gz"},
    {"id": "D07", "accession": "GSE233226", "category": "geo", "status": "A", "study": "091KvC", "context": "Mouse aPVT (2S,6S)-HNK transcriptomics", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233226/suppl/GSE233226_ReadCount.txt.gz", "soft_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE233nnn/GSE233226/soft/GSE233226_family.soft.gz"},
    {"id": "D08", "accession": "GSE333441", "category": "geo", "status": "C", "study": "091KvD", "context": "Psilocybin neuropathy & mitochondria (conditional)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333441/soft/GSE333441_family.soft.gz"},
    {"id": "D09", "accession": "GSE281878", "category": "geo", "status": "A", "study": "091KvE", "context": "Mouse sex x opioid x psilocybin H3K27ac (22.9 GB Colab)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281878/soft/GSE281878_family.soft.gz"},
    {"id": "D10", "accession": "GSE303789", "category": "geo", "status": "B", "study": "091KvE", "context": "Female rat estrous cycle ketamine translatomics (n=39)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE303nnn/GSE303789/soft/GSE303789_family.soft.gz"},
    {"id": "D11", "accession": "GSE262989", "category": "geo", "status": "A", "study": "091KvF", "context": "Neuroimmune fear SuperSeries (12.3 GB Colab)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262989/soft/GSE262989_family.soft.gz"},
    {"id": "D12", "accession": "GSE262982", "category": "geo", "status": "B", "study": "091KvF", "context": "Human peripheral monocytes SubSeries", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262982/soft/GSE262982_family.soft.gz"},
    {"id": "D13", "accession": "GSE274449", "category": "geo", "status": "A", "study": "091KvF", "context": "Human 5-HT2A myeloid/Langerhans counts (n=12)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274449/suppl/GSE274449_gene_count_matrix.csv.gz", "soft_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274449/soft/GSE274449_family.soft.gz"},
    {"id": "D14", "accession": "GSE143820", "category": "geo", "status": "B", "study": "091KvG", "context": "Mouse PFC combined ketamine-scopolamine-light", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143820/soft/GSE143820_family.soft.gz"},
    {"id": "D15", "accession": "GSE325386", "category": "geo", "status": "B", "study": "091KvG", "context": "Social hierarchy x stress x ketamine (n=79)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE325nnn/GSE325386/soft/GSE325386_family.soft.gz"},
    {"id": "D16", "accession": "GSE293349", "category": "geo", "status": "C", "study": "091KvG", "context": "NAc antidepressant resistance (conditional)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE293nnn/GSE293349/soft/GSE293349_family.soft.gz"},
    {"id": "D17", "accession": "GSE23728", "category": "geo", "status": "B", "study": "091KvG", "context": "Rat maternal separation x DOI microarray (n=15)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23728/matrix/GSE23728_series_matrix.txt.gz"},
    {"id": "D18", "accession": "GSE333974", "category": "geo", "status": "C", "study": "091KvI", "context": "Human spatial PFC mood disorders & sex (conditional)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE333nnn/GSE333974/soft/GSE333974_family.soft.gz"},
    {"id": "D19", "accession": "GSE214138", "category": "geo", "status": "B", "study": "091KvI", "context": "Human hippocampus spatial multi-omics MDD", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214138/soft/GSE214138_family.soft.gz"},
    {"id": "D20", "accession": "GSE344216", "category": "geo", "status": "C", "study": "091KvJ", "context": "Human DLPFC MDD snRNA-seq (conditional)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE344nnn/GSE344216/soft/GSE344216_family.soft.gz"},
    {"id": "D21", "accession": "GSE213982", "category": "geo", "status": "B", "study": "091KvJ", "context": "Female MDD BA9 snRNA-seq (n=38)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/GSE213982/soft/GSE213982_family.soft.gz"},
    {"id": "D22", "accession": "GSE144136", "category": "geo", "status": "B", "study": "091KvJ", "context": "Male MDD DLPFC snRNA-seq (n=34)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/soft/GSE144136_family.soft.gz"},
    {"id": "D23", "accession": "GSE193040", "category": "geo", "status": "B", "study": "091KvU", "context": "Fluoxetine chromatin profiling (same-programme)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE193nnn/GSE193040/soft/GSE193040_family.soft.gz"},
    {"id": "D24", "accession": "GSE197622", "category": "geo", "status": "B", "study": "091KvU", "context": "Fluoxetine single-cell RNA (same-programme)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197622/soft/GSE197622_family.soft.gz"},
    {"id": "D25", "accession": "GSE161626", "category": "geo", "status": "B", "study": "091KvQ", "context": "DOI mouse H3K27ac & RNA reference", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161626/soft/GSE161626_family.soft.gz"},
    {"id": "D26", "accession": "GSE286904", "category": "geo", "status": "B", "study": "091KvQ", "context": "Persistent DOI/psilocybin RiboTag RNA", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286904/soft/GSE286904_family.soft.gz"},
    {"id": "D27", "accession": "GSE285605", "category": "geo", "status": "B", "study": "091KvG", "context": "Psilocybin x visual light 2x2 counts", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285605/suppl/GSE285605_countsMatrix.tsv.gz"},
    {"id": "D28", "accession": "GSE179379", "category": "geo", "status": "B", "study": "091KvC", "context": "Chronic LSD rat mPFC raw counts", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179379/suppl/GSE179379_Raw_gene_counts_matrix.txt.gz"},
    {"id": "D29", "accession": "GSE281355", "category": "geo", "status": "B", "study": "091KvF", "context": "Stress-associated amygdala astrocytes", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281355/soft/GSE281355_family.soft.gz"},
    {"id": "D30", "accession": "GSE92742", "category": "geo", "status": "B", "study": "091KvM", "context": "LINCS Phase I metadata", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/"},
    {"id": "D31", "accession": "GSE70138", "category": "geo", "status": "A", "study": "091KvM", "context": "LINCS Phase II pert/gene/cell/sig metadata", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz"},
    # Non-GEO public endpoints
    {"id": "E01", "accession": "Schmidt2025_iPSC", "category": "external", "status": "A", "study": "091KvA", "context": "Human iPSC cortical neurons psilocin eLife 104006", "url": "https://cdn.elifesciences.org/articles/104006/elife-104006-fig2-data1-v1.zip"},
    {"id": "E02", "accession": "OpenNeuro_ds006072", "category": "imaging", "status": "A", "study": "091KvH", "context": "Psilocybin PFM README & participants (N=7 unique)", "url": "https://raw.githubusercontent.com/OpenNeuroDatasets/ds006072/master/README"},
    {"id": "E03", "accession": "OpenNeuro_ds003059", "category": "imaging", "status": "A", "study": "091KvH", "context": "LSD multimodal neuroimaging README", "url": "https://raw.githubusercontent.com/OpenNeuroDatasets/ds003059/master/README"},
    {"id": "E04", "accession": "OpenNeuro_ds005917", "category": "imaging", "status": "A", "study": "091KvH", "context": "NIMH ketamine neuroimaging README (N=58)", "url": "https://raw.githubusercontent.com/OpenNeuroDatasets/ds005917/master/README"},
    {"id": "E05", "accession": "GTEx_v10_TPM", "category": "reference", "status": "A", "study": "091KvH", "context": "GTEx v10 median gene TPM", "url": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"},
    {"id": "E06", "accession": "eQTL_R8_meta", "category": "genetics", "status": "A", "study": "091KvK", "context": "eQTL Catalogue R8 metadata (GTEx v10)", "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv"},
    {"id": "E07", "accession": "Bryois_7276971", "category": "genetics", "status": "A", "study": "091KvL", "context": "Bryois 8-cell-type brain cis-eQTLs", "url": "https://zenodo.org/api/records/7276971"},
    {"id": "E08", "accession": "Haglund_15528124", "category": "genetics", "status": "A", "study": "091KvL", "context": "Haglund expanded brain cis-eQTLs (391 / 183 ctrl)", "url": "https://zenodo.org/api/records/15528124"},
    {"id": "E09", "accession": "MitoCarta3_Human", "category": "reference", "status": "A", "study": "091KvD", "context": "Broad Human MitoPathways 3.0", "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"},
    {"id": "E10", "accession": "NCBI_orthologs", "category": "reference", "status": "A", "study": "091KvS", "context": "NCBI gene_orthologs.gz", "url": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz"},
    {"id": "E11", "accession": "AnAge", "category": "reference", "status": "A", "study": "091KvS", "context": "AnAge species lifespan database", "url": "https://genomics.senescence.info/species/dataset.zip"},
    {"id": "E12", "accession": "OpenFDA_FAERS", "category": "clinical", "status": "A", "study": "091KvO", "context": "OpenFDA drug adverse event API", "url": "https://api.fda.gov/download.json"},
    {"id": "E13", "accession": "ClinicalTrials_v2", "category": "clinical", "status": "A", "study": "091KvO", "context": "ClinicalTrials.gov v2 API", "url": "https://clinicaltrials.gov/api/v2/version"},
    {"id": "E14", "accession": "SigCom_LINCS", "category": "perturbational", "status": "A", "study": "091KvM", "context": "SigCom LINCS metadata API", "url": "https://maayanlab.cloud/sigcom-lincs/metadata-api/libraries"},
]

PDB_REGISTRY: list[dict[str, str]] = [
    {"pdb_id": "6WGT", "expected_context": "HTR2A LSD crystal structure (identity audit)", "expected_ligand": "7LD", "url": "https://files.rcsb.org/download/6WGT.cif"},
    {"pdb_id": "6WHA", "expected_context": "25-CN-NBOH-HTR2A-Gq cryo-EM complex", "expected_ligand": "U0G", "url": "https://files.rcsb.org/download/6WHA.cif"},
    {"pdb_id": "7RAN", "expected_context": "HTR2A agonist complex", "expected_ligand": "ANY", "url": "https://files.rcsb.org/download/7RAN.cif"},
    {"pdb_id": "7WC5", "expected_context": "Psilocin-HTR2A structure", "expected_ligand": "ANY", "url": "https://files.rcsb.org/download/7WC5.cif"},
    {"pdb_id": "7WC6", "expected_context": "LSD-HTR2A structure", "expected_ligand": "7LD", "url": "https://files.rcsb.org/download/7WC6.cif"},
    {"pdb_id": "9AS8", "expected_context": "Psilocin-HTR2A receptor complex", "expected_ligand": "ANY", "url": "https://files.rcsb.org/download/9AS8.cif"},
    {"pdb_id": "9LL8", "expected_context": "Psilocin-HTR2A-Gi complex", "expected_ligand": "ANY", "url": "https://files.rcsb.org/download/9LL8.cif"},
    {"pdb_id": "8UWL", "expected_context": "Lisuride-HTR2A receptor structure", "expected_ligand": "ANY", "url": "https://files.rcsb.org/download/8UWL.cif"},
    {"pdb_id": "7EOQ", "expected_context": "GluN1/GluN2A glycine/CPP-bound control (NOT ketamine)", "expected_ligand": "7RC", "url": "https://files.rcsb.org/download/7EOQ.cif"},
    {"pdb_id": "7EU8", "expected_context": "Human GluN1/GluN2B S-ketamine complex", "expected_ligand": "JC9", "url": "https://files.rcsb.org/download/7EU8.cif"},
    {"pdb_id": "6DK1", "expected_context": "Human SIGMAR1 with (+)-pentazocine", "expected_ligand": "GM4", "url": "https://files.rcsb.org/download/6DK1.cif"},
]

PGC_GWAS_REGISTRY: list[dict[str, Any]] = [
    {"trait": "SCZ", "label": "Schizophrenia (PGC3 2022)", "figshare_id": 19426775, "primary_7": True, "efo_id": "MONDO_0005090"},
    {"trait": "MDD", "label": "Major Depression (PGC 2025)", "figshare_id": 27061255, "primary_7": True, "efo_id": "MONDO_0002050"},
    {"trait": "BIP", "label": "Bipolar Disorder (PGC 2024)", "figshare_id": 27216117, "primary_7": True, "efo_id": "MONDO_0004985"},
    {"trait": "OCD", "label": "OCD (PGC 2025)", "figshare_id": 28707155, "primary_7": True, "efo_id": "EFO_0004242"},
    {"trait": "ANX", "label": "Anxiety Disorders (PGC 2026)", "figshare_id": 31389910, "primary_7": True, "efo_id": "EFO_0006788"},
    {"trait": "PTSD", "label": "PTSD (PGC 2024)", "figshare_id": 26349322, "primary_7": True, "efo_id": "EFO_0001358"},
    {"trait": "OUD", "label": "Opioid Dependence (PGC SUD 2020)", "figshare_id": 14672211, "primary_7": True, "efo_id": "EFO_0005611"},
    {"trait": "CDG2025", "label": "Cross-Disorder 2025", "figshare_id": 30359017, "primary_7": False, "efo_id": ""},
    {"trait": "CDG2019", "label": "Cross-Disorder 2019", "figshare_id": 14672034, "primary_7": False, "efo_id": ""},
    {"trait": "SCZ_EAS", "label": "East Asian Schizophrenia", "figshare_id": 19193084, "primary_7": False, "efo_id": ""},
    {"trait": "MDD_DIV", "label": "Diverse-Ancestry Depression", "figshare_id": 24799299, "primary_7": False, "efo_id": ""},
    {"trait": "OCS", "label": "Obsessive-Compulsive Symptoms", "figshare_id": 26352157, "primary_7": False, "efo_id": ""},
    {"trait": "ANX_Q", "label": "Quantitative Anxiety", "figshare_id": 31631515, "primary_7": False, "efo_id": ""},
    {"trait": "AN", "label": "Anorexia Nervosa", "figshare_id": 14671980, "primary_7": False, "efo_id": ""},
    {"trait": "CIA", "label": "Clozapine-Induced Agranulocytosis", "figshare_id": 26359624, "primary_7": False, "efo_id": ""},
]

PREREGISTERED_48_CLAIMS: list[dict[str, str]] = [
    {"claim_id": "K01", "study": "091KvA", "hypothesis": "Pig expression reproduces frozen neuronal modules"},
    {"claim_id": "K02", "study": "091KvA", "hypothesis": "Associations persist at delayed sampling"},
    {"claim_id": "K03", "study": "091KvB", "hypothesis": "Human peripheral expression changes longitudinally"},
    {"claim_id": "K04", "study": "091KvB", "hypothesis": "Associations reproduce across independent blood cohorts"},
    {"claim_id": "K05", "study": "091KvC", "hypothesis": "Psychedelic-associated signatures differ from fluoxetine"},
    {"claim_id": "K06", "study": "091KvC", "hypothesis": "Differences survive assay and region matching"},
    {"claim_id": "K07", "study": "091KvD", "hypothesis": "Peripheral mitochondrial transcription differs by experimental context"},
    {"claim_id": "K08", "study": "091KvD", "hypothesis": "Associations remain after general expression adjustment"},
    {"claim_id": "K09", "study": "091KvE", "hypothesis": "Chromatin responses differ by sex"},
    {"claim_id": "K10", "study": "091KvE", "hypothesis": "Estrous-associated responses differ across neuronal populations"},
    {"claim_id": "K11", "study": "091KvF", "hypothesis": "Immune expression differs across compartments"},
    {"claim_id": "K12", "study": "091KvF", "hypothesis": "Apparent overlap survives composition adjustment"},
    {"claim_id": "K13", "study": "091KvG", "hypothesis": "Environmental context modifies expression"},
    {"claim_id": "K14", "study": "091KvG", "hypothesis": "Associations persist after immediate-early exclusion"},
    {"claim_id": "K15", "study": "091KvH", "hypothesis": "Imaging differences align with expression gradients"},
    {"claim_id": "K16", "study": "091KvH", "hypothesis": "Alignment exceeds spatially matched null expectations"},
    {"claim_id": "K17", "study": "091KvI", "hypothesis": "Cortical modules show laminar specificity"},
    {"claim_id": "K18", "study": "091KvI", "hypothesis": "Spatial observations replicate across donors"},
    {"claim_id": "K19", "study": "091KvJ", "hypothesis": "MDD-associated expression varies by cell type"},
    {"claim_id": "K20", "study": "091KvJ", "hypothesis": "Associations survive abundance adjustment"},
    {"claim_id": "K21", "study": "091KvK", "hypothesis": "Candidate regions share regulatory and psychiatric associations"},
    {"claim_id": "K22", "study": "091KvK", "hypothesis": "Splicing evidence differs from gene-level evidence"},
    {"claim_id": "K23", "study": "091KvL", "hypothesis": "Regulatory evidence varies across brain cell types"},
    {"claim_id": "K24", "study": "091KvL", "hypothesis": "Findings persist in controls-only sensitivity"},
    {"claim_id": "K25", "study": "091KvM", "hypothesis": "Exact compound signatures are available"},
    {"claim_id": "K26", "study": "091KvM", "hypothesis": "Signature correspondence survives cellular-context sensitivity"},
    {"claim_id": "K27", "study": "091KvN", "hypothesis": "Deposited ligand identities match proposed annotations"},
    {"claim_id": "K28", "study": "091KvN", "hypothesis": "Published assay evidence supports unambiguous classifications"},
    {"claim_id": "K29", "study": "091KvO", "hypothesis": "Reporting patterns differ between compounds"},
    {"claim_id": "K30", "study": "091KvO", "hypothesis": "Results persist under primary-suspect restriction"},
    {"claim_id": "K31", "study": "091KvP", "hypothesis": "Predecessor gaps can be addressed publicly"},
    {"claim_id": "K32", "study": "091KvP", "hypothesis": "Findings survive the 24-point audit"},
    {"claim_id": "K33", "study": "091KvQ", "hypothesis": "RNA-processing associations persist beyond total RNA changes"},
    {"claim_id": "K34", "study": "091KvQ", "hypothesis": "Persistence varies by assay"},
    {"claim_id": "K35", "study": "091KvR", "hypothesis": "Mitochondrial associations show pathway specificity"},
    {"claim_id": "K36", "study": "091KvR", "hypothesis": "Plasticity-associated observations survive metabolic adjustment"},
    {"claim_id": "K37", "study": "091KvS", "hypothesis": "Candidate modules show distinctive conservation"},
    {"claim_id": "K38", "study": "091KvS", "hypothesis": "Measured expression generalizes across species"},
    {"claim_id": "K39", "study": "091KvT", "hypothesis": "Candidate modules localize to distinct cellular neighbourhoods"},
    {"claim_id": "K40", "study": "091KvT", "hypothesis": "Localization persists after composition adjustment"},
    {"claim_id": "K41", "study": "091KvU", "hypothesis": "Chromatin-RNA concordance differs across drug classes"},
    {"claim_id": "K42", "study": "091KvU", "hypothesis": "Concordance exceeds matched genomic controls"},
    {"claim_id": "K43", "study": "091KvV", "hypothesis": "Psychiatric associations survive shared-liability adjustment"},
    {"claim_id": "K44", "study": "091KvV", "hypothesis": "Findings generalize across compatible ancestry references"},
    {"claim_id": "K45", "study": "091KvW", "hypothesis": "Findings survive driver removal"},
    {"claim_id": "K46", "study": "091KvW", "hypothesis": "Selected null results meet equivalence criteria"},
    {"claim_id": "K47", "study": "091KvX", "hypothesis": "Core associations reproduce across independent cohorts"},
    {"claim_id": "K48", "study": "091KvX", "hypothesis": "Main conclusions survive evidence downgrading"},
]

FORENSIC_AUDITS_24: list[dict[str, str]] = [
    {"audit_id": "P01", "objective": "Public download without credentials"},
    {"audit_id": "P02", "objective": "Archive and compression integrity"},
    {"audit_id": "P03", "objective": "Experimental accession identity"},
    {"audit_id": "P04", "objective": "Species and genome assembly"},
    {"audit_id": "P05", "objective": "Gene and transcript identifiers"},
    {"audit_id": "P06", "objective": "Treatment and comparator polarity"},
    {"audit_id": "P07", "objective": "Technical replicate identification"},
    {"audit_id": "P08", "objective": "Independent biological units"},
    {"audit_id": "P09", "objective": "Repeated brain-region dependence"},
    {"audit_id": "P10", "objective": "Cohort and donor overlap"},
    {"audit_id": "P11", "objective": "Sex-by-cohort confounding"},
    {"audit_id": "P12", "objective": "Exposure-time confounding"},
    {"audit_id": "P13", "objective": "Disease-model specificity"},
    {"audit_id": "P14", "objective": "Cellular composition"},
    {"audit_id": "P15", "objective": "Immediate-early gene sensitivity"},
    {"audit_id": "P16", "objective": "Glucocorticoid-associated expression"},
    {"audit_id": "P17", "objective": "OXPHOS-associated expression"},
    {"audit_id": "P18", "objective": "Ortholog mapping completeness"},
    {"audit_id": "P19", "objective": "Spatial autocorrelation"},
    {"audit_id": "P20", "objective": "Regulatory-QTL allele orientation"},
    {"audit_id": "P21", "objective": "Dense-LD and prior sensitivity"},
    {"audit_id": "P22", "objective": "Compound and receptor identity"},
    {"audit_id": "P23", "objective": "Primary-suspect classification"},
    {"audit_id": "P24", "objective": "Numerical clinical evidence verification"},
]
