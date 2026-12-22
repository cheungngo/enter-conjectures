"""Suite 091J v2.0 frozen configuration, 24-module backbone, registries, and 48 claims."""
from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Any

SUITE_ID = "091J"
SUITE_VERSION = "2.0.0"
PROGRAMME = "EC-2026"
GOVERNANCE = "ENTER-SIS-4.4"
GRADER_TARGET = "2.29.0"
METHODS_ENGINE_TARGET = "0.10.0"
BAR_INCREMENT = 0
PRIMARY_FDR = 0.05
CONFIDENCE_LEVEL = 0.95
BOOTSTRAP_ITERATIONS = 2000
PERMUTATION_ITERATIONS = 10000
MATCHED_NEGATIVE_CONTROL_PANELS = 500
MASTER_SEED = 20260910

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)


def get_base_dir() -> Path:
    env_dir = os.environ.get("SUITE_091J_BASE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[3]


def get_results_dir() -> Path:
    env_dir = os.environ.get("SUITE_091J_RESULTS_DIR")
    if env_dir:
        return Path(env_dir)
    return get_base_dir() / "results" / "091J"


def get_cache_dir() -> Path:
    env_dir = os.environ.get("SUITE_091J_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(tempfile.gettempdir()) / "091j_cache"


# Frozen 24-module molecular backbone (4 families x 6 modules, CGR-inspired, locked in 091Jv0)
FROZEN_24_MODULES: dict[str, dict[str, Any]] = {
    # Family A — Synaptic and neuronal plasticity
    "P01": {
        "family": "A_Plasticity",
        "name": "Long-term potentiation-associated transcription",
        "anchors": ["GRIN2A", "GRIN2B", "CAMK2A", "CAMK2B"],
        "genes": [
            "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "CAMK2A", "CAMK2B",
            "CAMK2G", "PRKCG", "PPP3CA", "PPP3CB", "PPP1R1B", "NRGN", "CALM1",
            "CALM2", "CALM3", "CACNA1C", "GRM5",
        ],
    },
    "P02": {
        "family": "A_Plasticity",
        "name": "cAMP-CREB-associated transcription",
        "anchors": ["ADCY1", "PDE4B", "CREB1", "PRKACA"],
        "genes": [
            "ADCY1", "ADCY8", "ADCY5", "PDE4B", "PDE4D", "PDE10A", "CREB1",
            "CREBBP", "EP300", "PRKACA", "PRKACB", "PRKAR1B", "PRKAR2B",
            "CRTC1", "CRTC2", "ATF1", "ATF4",
        ],
    },
    "P03": {
        "family": "A_Plasticity",
        "name": "Neurotrophic signalling",
        "anchors": ["BDNF", "NTRK2", "MAPK1", "MAPK3"],
        "genes": [
            "BDNF", "NTRK2", "NTRK3", "NGF", "NTF3", "MAPK1", "MAPK3",
            "MAP2K1", "MAP2K2", "RAF1", "BRAF", "GRB2", "SOS1", "SHC1",
            "PIK3CA", "AKT1", "PLCG1", "VGF",
        ],
    },
    "P04": {
        "family": "A_Plasticity",
        "name": "mTOR and translation-associated expression",
        "anchors": ["MTOR", "RPTOR", "TSC1", "TSC2"],
        "genes": [
            "MTOR", "RPTOR", "RICTOR", "MLST8", "TSC1", "TSC2", "RHEB",
            "RPS6KB1", "RPS6", "EIF4EBP1", "EIF4E", "EIF4G1", "EIF2S1",
            "EEF2", "EEF2K", "DDIT4", "AKT1S1",
        ],
    },
    "P05": {
        "family": "A_Plasticity",
        "name": "Postsynaptic organization",
        "anchors": ["DLG4", "SHANK2", "SHANK3", "HOMER1"],
        "genes": [
            "DLG4", "DLG3", "DLG2", "DLGAP1", "DLGAP2", "SHANK1", "SHANK2",
            "SHANK3", "HOMER1", "HOMER2", "SYNGAP1", "GRIP1", "PICK1",
            "NLGN2", "GPHN", "LRRTM2", "CNTNAP2",
        ],
    },
    "P06": {
        "family": "A_Plasticity",
        "name": "Synaptic vesicle organization",
        "anchors": ["SYN1", "SYN2", "SYP", "SNAP25"],
        "genes": [
            "SYN1", "SYN2", "SYN3", "SYP", "SNAP25", "STX1A", "STX1B",
            "VAMP2", "SYT1", "SYT4", "SV2A", "SV2B", "RIMS1", "UNC13A",
            "CPLX1", "CPLX2", "RAB3A", "BSN", "PCLO",
        ],
    },
    # Family B — Cytoskeletal and extracellular architecture
    "A01": {
        "family": "B_Cytoskeletal_ECM",
        "name": "Rho-associated cytoskeletal transcription",
        "anchors": ["RHOA", "RHOB", "RAC1", "CDC42"],
        "genes": [
            "RHOA", "RHOB", "RHOC", "RAC1", "RAC3", "CDC42", "ROCK1", "ROCK2",
            "PAK1", "PAK3", "WASL", "DIAPH1", "CIT", "RHOG", "RND2", "RND3",
        ],
    },
    "A02": {
        "family": "B_Cytoskeletal_ECM",
        "name": "Actin organization",
        "anchors": ["ACTB", "CFL1", "LIMK1", "ARPC3"],
        "genes": [
            "ACTB", "ACTG1", "CFL1", "CFL2", "LIMK1", "LIMK2", "ARPC1A",
            "ARPC2", "ARPC3", "ARPC4", "ARPC5", "ACTR2", "ACTR3", "PFN1",
            "PFN2", "DBN1", "CTTN", "MYH10",
        ],
    },
    "A03": {
        "family": "B_Cytoskeletal_ECM",
        "name": "Rho regulatory proteins",
        "anchors": ["PLEKHG3", "SPATA13", "ARHGEF7"],
        "genes": [
            "PLEKHG3", "SPATA13", "ARHGEF7", "ARHGEF2", "ARHGEF6", "ARHGEF9",
            "ARHGEF11", "ARHGEF12", "KALRN", "TRIO", "TIAM1", "VAV2",
            "ARHGAP5", "ARHGAP32", "ARHGAP35", "SRGAP2",
        ],
    },
    "A04": {
        "family": "B_Cytoskeletal_ECM",
        "name": "Extracellular matrix",
        "anchors": ["TNR", "BCAN", "NCAN", "HAPLN1"],
        "genes": [
            "TNR", "TNC", "BCAN", "NCAN", "ACAN", "VCAN", "HAPLN1", "HAPLN4",
            "RELN", "MMP9", "TIMP1", "TIMP2", "ADAMTS4", "COL4A1", "LAMA1",
            "SPP1", "SPARC",
        ],
    },
    "A05": {
        "family": "B_Cytoskeletal_ECM",
        "name": "Synaptic adhesion",
        "anchors": ["TENM2", "NRXN1", "NLGN1", "NLGN3"],
        "genes": [
            "TENM1", "TENM2", "TENM3", "TENM4", "NRXN1", "NRXN2", "NRXN3",
            "NLGN1", "NLGN3", "NLGN4X", "CDH2", "CDH8", "CDH10", "NCAM1",
            "L1CAM", "ADGRL1", "ADGRL3", "PTPRD",
        ],
    },
    "A06": {
        "family": "B_Cytoskeletal_ECM",
        "name": "Neuronal differentiation and organization",
        "anchors": ["ERBB4", "LDB2", "NEXN", "CCDC25"],
        "genes": [
            "ERBB4", "NRG1", "NRG3", "LDB2", "NEXN", "CCDC25", "DCX", "MAP2",
            "MAPT", "TUBB3", "NEFL", "NEFM", "NEFH", "GAP43", "SEMA3A",
            "ROBO1", "SLIT2", "EPHA4",
        ],
    },
    # Family C — Neuronal and glial compartment identity
    "C01": {
        "family": "C_Compartment",
        "name": "Serotonin receptor-associated expression",
        "anchors": ["HTR1A", "HTR1B", "HTR2A", "HTR2C"],
        "genes": [
            "HTR1A", "HTR1B", "HTR1D", "HTR1F", "HTR2A", "HTR2B", "HTR2C",
            "HTR3A", "HTR4", "HTR5A", "HTR6", "HTR7", "SLC6A4", "TPH2",
            "GNAQ", "GNA11", "ARRB2",
        ],
    },
    "C02": {
        "family": "C_Compartment",
        "name": "Excitatory neuronal identity",
        "anchors": ["SLC17A7", "SATB2", "TBR1"],
        "genes": [
            "SLC17A7", "SLC17A6", "SATB2", "TBR1", "CUX2", "RORB", "FEZF2",
            "BCL11B", "FOXP2", "TLE4", "NEUROD6", "NEUROD2", "ENC1", "PCP4",
            "THEMIS",
        ],
    },
    "C03": {
        "family": "C_Compartment",
        "name": "Inhibitory neuronal identity",
        "anchors": ["GAD1", "GAD2", "PVALB", "SST", "VIP"],
        "genes": [
            "GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP", "LAMP5", "SNCG",
            "NPY", "CCK", "CALB1", "CALB2", "KCNC1", "KCNC2", "LHX6", "DLX1",
            "DLX2",
        ],
    },
    "C04": {
        "family": "C_Compartment",
        "name": "Chloride regulation",
        "anchors": ["SLC12A5", "SLC12A2"],
        "genes": [
            "SLC12A5", "SLC12A2", "SLC12A4", "SLC12A6", "WNK1", "WNK3",
            "OXSR1", "STK39", "GABRA1", "GABRA2", "GABRB2", "GABRG2", "CLCN2",
        ],
    },
    "C05": {
        "family": "C_Compartment",
        "name": "Astrocytic glutamate homeostasis",
        "anchors": ["SLC1A2", "SLC1A3", "GLUL"],
        "genes": [
            "SLC1A2", "SLC1A3", "GLUL", "AQP4", "GFAP", "ALDH1L1", "SOX9",
            "S100B", "GJA1", "GJB6", "KCNJ10", "GLUD1", "ALDOC", "CLU",
        ],
    },
    "C06": {
        "family": "C_Compartment",
        "name": "Oligodendrocyte and myelin identity",
        "anchors": ["OLIG2", "MBP", "PLP1", "MOG"],
        "genes": [
            "OLIG1", "OLIG2", "SOX10", "MBP", "PLP1", "MOG", "MAG", "MOBP",
            "CNP", "CLDN11", "ERMN", "OPALIN", "PDGFRA", "CSPG4", "GPR17",
        ],
    },
    # Family D — Alternative biological explanations
    "X01": {
        "family": "D_Alternative",
        "name": "Immediate-early transcription",
        "anchors": ["FOS", "FOSB", "EGR1", "ARC", "NPAS4"],
        "genes": [
            "FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "EGR1", "EGR2",
            "EGR3", "EGR4", "ARC", "NPAS4", "NR4A1", "NR4A2", "NR4A3",
            "IER2", "BTG2", "GADD45B", "CSRNP1",
        ],
    },
    "X02": {
        "family": "D_Alternative",
        "name": "Glucocorticoid-responsive transcription",
        "anchors": ["FKBP5", "SGK1", "TSC22D3", "DUSP1"],
        "genes": [
            "FKBP5", "SGK1", "TSC22D3", "DUSP1", "NR3C1", "NR3C2", "PER1",
            "ZBTB16", "ERRFI1", "NFKBIA", "KLF9", "CDKN1A", "PDK4", "ANGPTL4",
            "SULT1A1", "HSD11B1",
        ],
    },
    "X03": {
        "family": "D_Alternative",
        "name": "Mitochondrial OXPHOS",
        "anchors": ["NDUFS1", "NDUFV1", "COX5A", "ATP5F1A"],
        "genes": [
            "NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1",
            "UQCRC2", "CYC1", "COX4I1", "COX5A", "COX5B", "COX6C", "ATP5F1A",
            "ATP5F1B", "ATP5MC1", "ATP5PO", "NDUFB8",
        ],
    },
    "X04": {
        "family": "D_Alternative",
        "name": "Mitochondrial RNA and translation",
        "anchors": ["TFAM", "MRPL34", "MRPS27", "LARS2"],
        "genes": [
            "TFAM", "TFB2M", "POLRMT", "MRPL34", "MRPL12", "MRPL23", "MRPS27",
            "MRPS15", "MRPS18B", "LARS2", "AARS2", "MARS2", "TUFM", "GFM1",
            "MTIF2", "LRPPRC", "SLIRP", "PNPT1",
        ],
    },
    "X05": {
        "family": "D_Alternative",
        "name": "NAD and redox maintenance",
        "anchors": ["NAMPT", "SIRT3", "SOD2", "GPX4"],
        "genes": [
            "NAMPT", "NMNAT1", "NMNAT2", "NAPRT", "SIRT1", "SIRT3", "PARP1",
            "CD38", "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "PRDX1", "PRDX3",
            "TXN2", "TXNRD2", "GSR", "NFE2L2",
        ],
    },
    "X06": {
        "family": "D_Alternative",
        "name": "Microglial and inflammatory expression",
        "anchors": ["P2RY12", "CX3CR1", "AIF1", "C1QA"],
        "genes": [
            "P2RY12", "CX3CR1", "AIF1", "TMEM119", "C1QA", "C1QB", "C1QC",
            "CSF1R", "ITGAM", "PTPRC", "TYROBP", "TREM2", "CD68", "CD74",
            "IL1B", "TNF", "CCL2", "NFKB1",
        ],
    },
}

CANDIDATE_15_GENES: list[str] = [
    "RHOA", "RHOB", "ERBB4", "PLEKHG3", "LDB2",
    "SPATA13", "TNR", "TENM2", "NEXN", "CCDC25",
    "KCNQ2", "CYP1A1", "GCH1", "GIGYF1", "CD40",
]

CANDIDATE_5_PANEL: list[str] = ["RHOA", "ERBB4", "PLEKHG3", "LDB2", "SPATA13"]

# Corrected PDB structures (Section 1.2 & 8)
PDB_STRUCTURES: list[dict[str, str]] = [
    {"pdb_id": "6WGT", "expected_ligand": "25-CN-NBOH", "url": "https://files.rcsb.org/download/6WGT.cif"},
    {"pdb_id": "7WC6", "expected_ligand": "LSD", "url": "https://files.rcsb.org/download/7WC6.cif"},
    {"pdb_id": "7WC5", "expected_ligand": "Psilocin", "url": "https://files.rcsb.org/download/7WC5.cif"},
    {"pdb_id": "8UWL", "expected_ligand": "Lisuride", "url": "https://files.rcsb.org/download/8UWL.cif"},
    {"pdb_id": "9AS8", "expected_ligand": "Psilocin", "url": "https://files.rcsb.org/download/9AS8.cif"},
    {"pdb_id": "9LL8", "expected_ligand": "Psilocin", "url": "https://files.rcsb.org/download/9LL8.cif"},
]

# 48 Preregistered claims (Section 12)
PREREGISTERED_48_CLAIMS: list[dict[str, str]] = [
    {"claim_id": "H01", "study": "091JvA", "hypothesis": "DOI-associated H3K27ac differences persist"},
    {"claim_id": "H02", "study": "091JvA", "hypothesis": "Associations survive regulatory-window controls"},
    {"claim_id": "H03", "study": "091JvB", "hypothesis": "Persistent chromatin associations have concordant RNA effects"},
    {"claim_id": "H04", "study": "091JvB", "hypothesis": "A subset meets transcriptional equivalence criteria"},
    {"claim_id": "H05", "study": "091JvC", "hypothesis": "Frozen signatures generalize across compounds"},
    {"claim_id": "H06", "study": "091JvC", "hypothesis": "Generalization exceeds non-psychedelic comparisons"},
    {"claim_id": "H07", "study": "091JvD", "hypothesis": "Associations differ across neuronal populations"},
    {"claim_id": "H08", "study": "091JvD", "hypothesis": "Differences survive animal-level inference"},
    {"claim_id": "H09", "study": "091JvE", "hypothesis": "Chromatin responses differ by sex"},
    {"claim_id": "H10", "study": "091JvE", "hypothesis": "Prior opioid exposure modifies associations"},
    {"claim_id": "H11", "study": "091JvF", "hypothesis": "Glucocorticoid responses explain shared expression"},
    {"claim_id": "H12", "study": "091JvF", "hypothesis": "Amyloid-related expression shows distinct contextual associations"},
    {"claim_id": "H13", "study": "091JvG", "hypothesis": "Plasticity modules show psychiatric genetic enrichment"},
    {"claim_id": "H14", "study": "091JvG", "hypothesis": "Enrichment exceeds annotation-matched controls"},
    {"claim_id": "H15", "study": "091JvH", "hypothesis": "Candidate loci share regulatory and psychiatric signals"},
    {"claim_id": "H16", "study": "091JvH", "hypothesis": "Splicing evidence differs from total expression"},
    {"claim_id": "H17", "study": "091JvI", "hypothesis": "Candidate associations show human cell-type specificity"},
    {"claim_id": "H18", "study": "091JvI", "hypothesis": "Regional specificity supports nominated anatomy"},
    {"claim_id": "H19", "study": "091JvJ", "hypothesis": "Existing structures support the recorded ligand identities"},
    {"claim_id": "H20", "study": "091JvJ", "hypothesis": "Published pharmacological evidence is internally consistent"},
    {"claim_id": "H21", "study": "091JvK", "hypothesis": "Persistent modules show elevated ortholog retention"},
    {"claim_id": "H22", "study": "091JvK", "hypothesis": "Conservation exceeds matched neuronal expectations"},
    {"claim_id": "H23", "study": "091JvL", "hypothesis": "Reporting patterns differ between compound groups"},
    {"claim_id": "H24", "study": "091JvL", "hypothesis": "Findings survive reporting-context adjustment"},
    {"claim_id": "H25", "study": "091JvM", "hypothesis": "Persistent splicing differences occur beyond total RNA"},
    {"claim_id": "H26", "study": "091JvM", "hypothesis": "RNA-processing findings show neuronal specificity"},
    {"claim_id": "H27", "study": "091JvN", "hypothesis": "Peripheral signatures differ from neuronal signatures"},
    {"claim_id": "H28", "study": "091JvN", "hypothesis": "Endothelial findings are injury-context dependent"},
    {"claim_id": "H29", "study": "091JvO", "hypothesis": "Candidate modules show cortical-layer specificity"},
    {"claim_id": "H30", "study": "091JvO", "hypothesis": "Spatial findings replicate across human donors"},
    {"claim_id": "H31", "study": "091JvP", "hypothesis": "Human neuronal data reproduce rodent-associated modules"},
    {"claim_id": "H32", "study": "091JvP", "hypothesis": "Concordance survives cell-line sensitivity"},
    {"claim_id": "H33", "study": "091JvQ", "hypothesis": "Mitochondrial associations are pathway specific"},
    {"claim_id": "H34", "study": "091JvQ", "hypothesis": "Plasticity-associated findings survive metabolic adjustment"},
    {"claim_id": "H35", "study": "091JvR", "hypothesis": "Frozen associations generalize without refitting"},
    {"claim_id": "H36", "study": "091JvR", "hypothesis": "Generalization survives ortholog-coverage controls"},
    {"claim_id": "H37", "study": "091JvS", "hypothesis": "Neuronal identity explains independent variation"},
    {"claim_id": "H38", "study": "091JvS", "hypothesis": "Associations survive glial and neuronal composition adjustment"},
    {"claim_id": "H39", "study": "091JvT", "hypothesis": "Associations remain after immediate-early gene exclusion"},
    {"claim_id": "H40", "study": "091JvT", "hypothesis": "Sensory context explains some apparent compound responses"},
    {"claim_id": "H41", "study": "091JvU", "hypothesis": "Psychiatric associations remain after dense-LD exclusion"},
    {"claim_id": "H42", "study": "091JvU", "hypothesis": "Associations exceed shared psychiatric genetic liability"},
    {"claim_id": "H43", "study": "091JvV", "hypothesis": "Direct human outcome evidence exists for nominated indications"},
    {"claim_id": "H44", "study": "091JvV", "hypothesis": "Human biomarker measurements support nominated pathways"},
    {"claim_id": "H45", "study": "091JvW", "hypothesis": "Findings survive matched negative controls"},
    {"claim_id": "H46", "study": "091JvW", "hypothesis": "Findings survive candidate-driver removal"},
    {"claim_id": "H47", "study": "091JvX", "hypothesis": "Core associations replicate across independent datasets"},
    {"claim_id": "H48", "study": "091JvX", "hypothesis": "Conclusions remain supported after evidence downgrading"},
]

FORENSIC_AUDITS_24: list[dict[str, str]] = [
    {"audit_id": "W01", "purpose": "Dataset accession and experimental identity"},
    {"audit_id": "W02", "purpose": "Correct organism and genome assembly"},
    {"audit_id": "W03", "purpose": "Gene symbol and legacy alias mapping"},
    {"audit_id": "W04", "purpose": "Treatment/control polarity"},
    {"audit_id": "W05", "purpose": "Technical replicate duplication"},
    {"audit_id": "W06", "purpose": "Biological animal or donor identity"},
    {"audit_id": "W07", "purpose": "Repeated-region dependence"},
    {"audit_id": "W08", "purpose": "Sex and age composition"},
    {"audit_id": "W09", "purpose": "Acute versus persistent exposure"},
    {"audit_id": "W10", "purpose": "General immediate-early gene activation"},
    {"audit_id": "W11", "purpose": "Glucocorticoid-associated transcription"},
    {"audit_id": "W12", "purpose": "Mitochondrial and OXPHOS adjustment"},
    {"audit_id": "W13", "purpose": "Cellular composition"},
    {"audit_id": "W14", "purpose": "Gene length and annotation density"},
    {"audit_id": "W15", "purpose": "Regulatory-window sensitivity"},
    {"audit_id": "W16", "purpose": "Ortholog mapping completeness"},
    {"audit_id": "W17", "purpose": "Leave-one-gene-out analysis"},
    {"audit_id": "W18", "purpose": "Leave-one-locus-out analysis"},
    {"audit_id": "W19", "purpose": "Dense-LD region exclusion"},
    {"audit_id": "W20", "purpose": "Colocalization prior sensitivity"},
    {"audit_id": "W21", "purpose": "Prediction-model leakage"},
    {"audit_id": "W22", "purpose": "Compound and PDB identity"},
    {"audit_id": "W23", "purpose": "Regulatory versus clinical evidence separation"},
    {"audit_id": "W24", "purpose": "Public access, provenance and output integrity"},
]

VALID_FINAL_CLASSIFICATIONS = frozenset({
    "SUPPORTED_REPLICATED",
    "SUPPORTED_SINGLE_COHORT",
    "SUPPORTED_CONTEXT_SPECIFIC",
    "SUPPORTED_HUMAN_IN_VITRO",
    "DIRECTIONAL_CONFLICT",
    "PRIOR_SENSITIVE",
    "DRIVER_DEPENDENT",
    "DENSE_LD_SENSITIVE",
    "COMPOSITION_SENSITIVE",
    "METABOLICALLY_CONFOUNDED",
    "PROXY_ONLY",
    "EQUIVALENCE_SUPPORTED",
    "NOT_SUPPORTED",
    "UNDERPOWERED",
    "NOT_IDENTIFIABLE",
    "bot_MISS",
})

# Consolidated 60-entry public resource registry (Section 11)
DATASET_REGISTRY_60: list[dict[str, str]] = [
    # 11.1 Experimental transcriptomics and epigenomics (D01-D20)
    {"id": "D01", "accession": "GSE161626", "category": "experimental", "status": "A", "context": "Mouse DOI H3K27ac and RNA", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161626/soft/GSE161626_family.soft.gz", "bulk_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161626/suppl/GSE161626_RAW.tar"},
    {"id": "D02", "accession": "GSE179379", "category": "experimental", "status": "A", "context": "Chronic LSD rat mPFC", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179379/suppl/GSE179379_Raw_gene_counts_matrix.txt.gz"},
    {"id": "D03", "accession": "GSE263662", "category": "experimental", "status": "B", "context": "Acute LSD mouse expression", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE263nnn/GSE263662/suppl/"},
    {"id": "D04", "accession": "GSE285605", "category": "experimental", "status": "B", "context": "Psilocybin and light", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285605/suppl/GSE285605_countsMatrix.tsv.gz"},
    {"id": "D05", "accession": "GSE235175", "category": "experimental", "status": "B", "context": "Psilocybin/ketanserin rat PFC", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235175/suppl/"},
    {"id": "D06", "accession": "GSE277053", "category": "experimental", "status": "A", "context": "Mouse PFC snRNA-seq", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277053/soft/GSE277053_family.soft.gz", "bulk_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE277nnn/GSE277053/suppl/GSE277053_RAW.tar"},
    {"id": "D07", "accession": "GSE283929", "category": "experimental", "status": "B", "context": "Female mouse mPFC scRNA-seq", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283929/suppl/"},
    {"id": "D08", "accession": "GSE281878", "category": "experimental", "status": "A", "context": "Sex-specific mouse H3K27ac", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281878/soft/GSE281878_family.soft.gz", "bulk_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281878/suppl/GSE281878_RAW.tar"},
    {"id": "D09", "accession": "GSE286904", "category": "experimental", "status": "B", "context": "Persistent RNA processing", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286904/suppl/"},
    {"id": "D10", "accession": "GSE246451", "category": "experimental", "status": "A", "context": "Mouse OFC snRNA-seq (descriptive, 2 GSMs)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246451/soft/GSE246451_family.soft.gz"},
    {"id": "D11", "accession": "GSE278644", "category": "experimental", "status": "B", "context": "Responsive neuronal populations", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278644/suppl/"},
    {"id": "D12", "accession": "GSE326966", "category": "experimental", "status": "B", "context": "LSD and amyloid-associated expression", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326966/suppl/GSE326966_salmon.merged.gene_counts.tsv.gz"},
    {"id": "D13", "accession": "GSE262982", "category": "experimental", "status": "B", "context": "Human monocyte expression", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262982/suppl/"},
    {"id": "D14", "accession": "GSE287518", "category": "experimental", "status": "A", "context": "Rat endothelial injury-response expression", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287518/suppl/GSE287518_raw_allsamples.xlsx"},
    {"id": "D15", "accession": "GSE194289", "category": "experimental", "status": "B", "context": "Fluoxetine 27 rat brain regions comparator", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194289/suppl/"},
    {"id": "D16", "accession": "GSE174407", "category": "experimental", "status": "A", "context": "Human schizophrenia postmortem observational", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174407/soft/GSE174407_family.soft.gz"},
    {"id": "D17", "accession": "GSE5281", "category": "experimental", "status": "B", "context": "Human Alzheimers disease reference", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE5nnn/GSE5281/matrix/"},
    {"id": "D18", "accession": "Dryad_xsj3tx9w3", "category": "experimental", "status": "B", "context": "Human iPSC cortical neurons psilocin (Schmidt et al. eLife 104006)", "url": "https://cdn.elifesciences.org/articles/104006/elife-104006-fig2-data1-v1.zip"},
    {"id": "D19", "accession": "Figshare_26999302", "category": "experimental", "status": "B", "context": "TBG experimental neuroplasticity source data", "url": "https://api.figshare.com/v2/articles/26999302"},
    {"id": "D20", "accession": "GSE284065", "category": "experimental", "status": "C", "context": "Five-region rat psilocybin study (PMC13202413)", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284065/suppl/"},
    # 11.2 Statistical genetics and reference datasets (G01-G18)
    {"id": "G01", "accession": "PGC_SCZ_2022", "category": "genetics", "status": "A", "context": "SCZ 2022 GWAS", "url": "https://api.figshare.com/v2/articles/19426775"},
    {"id": "G02", "accession": "PGC_OCD_2025", "category": "genetics", "status": "A", "context": "OCD 2025 GWAS", "url": "https://api.figshare.com/v2/articles/28707155"},
    {"id": "G03", "accession": "PGC_MDD_2025", "category": "genetics", "status": "A", "context": "MDD 2025 GWAS", "url": "https://api.figshare.com/v2/articles/27061255"},
    {"id": "G04", "accession": "PGC_BIP_2024", "category": "genetics", "status": "A", "context": "BIP 2024 GWAS", "url": "https://api.figshare.com/v2/articles/27216117"},
    {"id": "G05", "accession": "PGC_ANX_2026", "category": "genetics", "status": "A", "context": "ANX 2026 case-control GWAS", "url": "https://api.figshare.com/v2/articles/31389910"},
    {"id": "G06", "accession": "PGC_ANX_QUANT_2026", "category": "genetics", "status": "A", "context": "Anxiety quantitative 2026 GWAS", "url": "https://api.figshare.com/v2/articles/31631515"},
    {"id": "G07", "accession": "PGC_OCS_2024", "category": "genetics", "status": "A", "context": "OCD symptoms 2024 GWAS", "url": "https://api.figshare.com/v2/articles/26352157"},
    {"id": "G08", "accession": "PGC_CDG_2025", "category": "genetics", "status": "A", "context": "Cross-disorder 2025 GWAS", "url": "https://api.figshare.com/v2/articles/30359017"},
    {"id": "G09", "accession": "PGC_PTSD", "category": "genetics", "status": "A", "context": "PTSD GWAS", "url": "https://api.figshare.com/v2/articles/26349322"},
    {"id": "G10", "accession": "PGC_OUD", "category": "genetics", "status": "A", "context": "Opioid dependence GWAS", "url": "https://api.figshare.com/v2/articles/14672211"},
    {"id": "G11", "accession": "PGC_CIA", "category": "genetics", "status": "A", "context": "Clozapine-induced agranulocytosis GWAS", "url": "https://api.figshare.com/v2/articles/26359624"},
    {"id": "G12", "accession": "1000G_P3", "category": "genetics", "status": "A", "context": "1000 Genomes Phase 3 panel", "url": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"},
    {"id": "G13", "accession": "PredictDB_GTEx_v8", "category": "genetics", "status": "B", "context": "PredictDB GTEx v8 MASHR models", "url": "https://predictdb.org/post/2021/07/21/gtex-v8-models-on-eqtl-and-sqtl/"},
    {"id": "G14", "accession": "eQTL_Catalogue_R8", "category": "genetics", "status": "A", "context": "eQTL Catalogue R8 FTP", "url": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/"},
    {"id": "G15", "accession": "eQTL_Catalogue_R8_meta", "category": "genetics", "status": "A", "context": "eQTL Catalogue R8 metadata", "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv"},
    {"id": "G16", "accession": "Bryois_2022", "category": "genetics", "status": "A", "context": "Bryois 8-cell-type brain cis-eQTLs", "url": "https://zenodo.org/api/records/7276971"},
    {"id": "G17", "accession": "Zenodo_15528124", "category": "genetics", "status": "A", "context": "Brain cell-specific eQTL expansion", "url": "https://zenodo.org/api/records/15528124"},
    {"id": "G18", "accession": "GTEx_v10_median_TPM", "category": "genetics", "status": "A", "context": "GTEx v10 median gene TPM", "url": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz"},
    # 11.3 Clinical, structural and comparative resources (R01-R22)
    {"id": "R01", "accession": "PDB_6WGT", "category": "reference", "status": "A", "context": "RCSB 6WGT 5-HT2A", "url": "https://files.rcsb.org/download/6WGT.cif"},
    {"id": "R02", "accession": "PDB_7WC6", "category": "reference", "status": "A", "context": "RCSB 7WC6 LSD", "url": "https://files.rcsb.org/download/7WC6.cif"},
    {"id": "R03", "accession": "PDB_7WC5", "category": "reference", "status": "A", "context": "RCSB 7WC5 Psilocin", "url": "https://files.rcsb.org/download/7WC5.cif"},
    {"id": "R04", "accession": "PDB_8UWL", "category": "reference", "status": "A", "context": "RCSB 8UWL Lisuride", "url": "https://files.rcsb.org/download/8UWL.cif"},
    {"id": "R05", "accession": "PDB_9AS8", "category": "reference", "status": "A", "context": "RCSB 9AS8 Psilocin-5HT2A", "url": "https://files.rcsb.org/download/9AS8.cif"},
    {"id": "R06", "accession": "PDB_9LL8", "category": "reference", "status": "A", "context": "RCSB 9LL8 Psilocin-5HT2A-Gi", "url": "https://files.rcsb.org/download/9LL8.cif"},
    {"id": "R07", "accession": "ChEMBL_REST", "category": "reference", "status": "A", "context": "ChEMBL HTR2A pharmacology", "url": "https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL224.json"},
    {"id": "R08", "accession": "AnAge", "category": "reference", "status": "A", "context": "AnAge species lifespan database", "url": "https://genomics.senescence.info/species/dataset.zip"},
    {"id": "R09", "accession": "NCBI_gene_orthologs", "category": "reference", "status": "A", "context": "NCBI gene_orthologs.gz", "url": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz"},
    {"id": "R10", "accession": "Human_MitoCarta3", "category": "reference", "status": "A", "context": "Human MitoCarta 3.0", "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls"},
    {"id": "R11", "accession": "Mouse_MitoCarta3", "category": "reference", "status": "A", "context": "Mouse MitoCarta 3.0", "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Mouse.MitoCarta3.0.xls"},
    {"id": "R12", "accession": "Human_MitoPathways3", "category": "reference", "status": "A", "context": "Human MitoPathways 3.0", "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx"},
    {"id": "R13", "accession": "Gene_Ontology", "category": "reference", "status": "A", "context": "Gene Ontology OBO", "url": "https://purl.obolibrary.org/obo/go/go-basic.obo"},
    {"id": "R14", "accession": "Reactome_GMT", "category": "reference", "status": "A", "context": "Reactome Pathways GMT", "url": "https://reactome.org/download/current/ReactomePathways.gmt.zip"},
    {"id": "R15", "accession": "SpatialLIBD", "category": "reference", "status": "B", "context": "SpatialLIBD cortical layers", "url": "https://api.github.com/repos/LieberInstitute/spatialLIBD"},
    {"id": "R16", "accession": "Allen_Human_Brain", "category": "reference", "status": "B", "context": "Allen Human Brain Atlas", "url": "https://human.brain-map.org/static/download"},
    {"id": "R17", "accession": "BrainSpan", "category": "reference", "status": "B", "context": "BrainSpan developmental transcriptome", "url": "https://www.brainspan.org/static/download.html"},
    {"id": "R18", "accession": "FDA_FAERS_Quarterly", "category": "reference", "status": "B", "context": "FDA FAERS quarterly extract interface", "url": "https://fis.fda.gov/extensions/fpd-qde-faers/fpd-qde-faers.html"},
    {"id": "R19", "accession": "OpenFDA_FAERS", "category": "reference", "status": "A", "context": "OpenFDA drug event API", "url": "https://api.fda.gov/download.json"},
    {"id": "R20", "accession": "ClinicalTrials_v2", "category": "reference", "status": "A", "context": "ClinicalTrials.gov v2 API", "url": "https://clinicaltrials.gov/api/v2/version"},
    {"id": "R21", "accession": "OpenTargets_GraphQL", "category": "reference", "status": "A", "context": "Open Targets Platform API", "url": "https://api.platform.opentargets.org/api/v4/graphql"},
    {"id": "R22", "accession": "UniProt_HTR2A", "category": "reference", "status": "A", "context": "UniProt P28223 HTR2A", "url": "https://rest.uniprot.org/uniprotkb/P28223.json"},
]
