"""Suite 011C v2.0 — Configuration, Paths, and ENTER-SIS 4.4 Governance."""
from __future__ import annotations

import os
from pathlib import Path

SUITE_ID = "011C"
SUITE_VERSION = "2.0.0"
PROGRAMME_ID = "EC-2026"
PARENT_STUDY = "011B"
GOVERNANCE_SPEC = "ENTER-SIS 4.4"
WITNESS_SCHEMA = "ENTER-EXECUTION-WITNESS/1.0"
MANIFEST_SCHEMA = "ENTER-SHA256-MANIFEST/2.0"

UA_STRING = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GOVERNANCE_FLAGS = {
    "PUBLIC_DATA_ONLY": True,
    "CONTROLLED_ACCESS_DATA": False,
    "MANDATORY_LOGIN_DATA": False,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": False,
    "MISSING_AS_ZERO": False,
    "BAR_INCREMENT": 0,
    "DONOR_LEVEL_INFERENCE": True,
    "COMPARTMENT_QUARANTINE": True,
    "PHENOTYPE_QUARANTINE": True,
    "PRIMARY_FDR": 0.05,
    "BOOTSTRAP_ITERATIONS": 2000,
    "PERMUTATION_ITERATIONS": 10000,
    "MATCHED_NEGATIVE_CONTROL_PANELS": 500,
    "STRICT_RFC8259_JSON": True,
    "ALLOW_NAN": False,
    "SHA256_MANIFEST": True,
    "DUAL_MODE_PYTEST": True,
}


def get_data_dir() -> Path:
    return Path(os.environ.get("ENTER_011C_DATA_DIR", "./data/011C")).resolve()


def get_out_dir() -> Path:
    return Path(os.environ.get("ENTER_011C_OUT_DIR", "./results/011C")).resolve()


def get_cache_dir() -> Path:
    return Path(os.environ.get("ENTER_011C_CACHE_DIR", "./cache/011C")).resolve()


def ensure_dirs(*paths: Path) -> None:
    for p in paths:
        p.mkdir(parents=True, exist_ok=True)


# 24 Frozen Molecular Modules (Anchor seeds; expanded from MitoCarta 3.0 & Reactome in 011Cv0)
MODULE_DEFINITIONS = {
    # Build-associated (B01-B06)
    "B01": {
        "name": "Mitochondrial Complex I",
        "family": "Build",
        "anchors": [
            "NDUFS1", "NDUFS2", "NDUFS3", "NDUFS4", "NDUFS6", "NDUFS7", "NDUFS8",
            "NDUFV1", "NDUFV2", "NDUFA1", "NDUFA2", "NDUFA4", "NDUFA5", "NDUFA6",
            "NDUFA8", "NDUFA9", "NDUFA10", "NDUFAB1", "NDUFB3", "NDUFB5", "NDUFB8",
            "NDUFB10", "NDUFB11", "NDUFC2",
        ],
        "mitocarta_pathway": "CI subunits",
    },
    "B02": {
        "name": "Respiratory Chain II-V",
        "family": "Build",
        "anchors": [
            "SDHA", "SDHB", "SDHC", "SDHD", "UQCRC1", "UQCRC2", "UQCRFS1", "UQCRB",
            "CYC1", "COX4I1", "COX5A", "COX5B", "COX6A1", "COX6B1", "COX6C", "COX7A2",
            "COX7C", "COX8A", "ATP5F1A", "ATP5F1B", "ATP5F1C", "ATP5F1D", "ATP5PO", "ATP5MC1",
        ],
        "mitocarta_pathway": "OXPHOS subunits",
    },
    "B03": {
        "name": "Mitochondrial Translation",
        "family": "Build",
        "anchors": [
            "MRPL3", "MRPL11", "MRPL12", "MRPL15", "MRPL20", "MRPL23", "MRPL34",
            "MRPL37", "MRPL40", "MRPS5", "MRPS7", "MRPS12", "MRPS15", "MRPS18B",
            "MRPS22", "MRPS27", "LARS2", "VARS2", "MARS2", "TUFM", "GFM1", "TSFM",
        ],
        "mitocarta_pathway": "Mitochondrial ribosome",
    },
    "B04": {
        "name": "Cytosolic Ribosomal Biogenesis",
        "family": "Build",
        "anchors": [
            "RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPL10", "RPL11", "RPL13",
            "RPL18", "RPL23", "RPL27", "RPS3", "RPS6", "RPS8", "RPS11", "RPS14",
            "RPS18", "RPS23", "RPS27A", "NCL", "FBL", "NPM1", "BOP1",
        ],
        "reactome_keyword": "Eukaryotic Translation Elongation",
    },
    "B05": {
        "name": "Microtubule & Cytoskeletal Organization",
        "family": "Build",
        "anchors": [
            "MAP1A", "MAP1B", "MAP2", "MAPT", "TUBA1A", "TUBA1B", "TUBB2A", "TUBB2B",
            "TUBB3", "TUBB4A", "STMN1", "STMN2", "DPYSL2", "DPYSL3", "ACTG1", "ACTB",
            "KIF1A", "KIF5A", "DYNC1H1", "SPAST",
        ],
        "reactome_keyword": "Axon guidance",
    },
    "B06": {
        "name": "Axon Development & Neuronal Differentiation",
        "family": "Build",
        "anchors": [
            "DCX", "NEUROD1", "NEUROD2", "NEUROD6", "GAP43", "SOX4", "SOX11", "TBR1",
            "SATB2", "BCL11B", "FEZF2", "ROBO1", "ROBO2", "SLIT1", "SLIT2", "SEMA3A",
            "NRP1", "L1CAM", "NCAM1", "DPYSL5",
        ],
        "reactome_keyword": "Nervous system development",
    },
    # Refine-associated (R01-R06)
    "R01": {
        "name": "Astrocyte Glutamate Uptake",
        "family": "Refine",
        "anchors": [
            "SLC1A2", "SLC1A3", "SLC1A4", "AQP4", "ALDH1L1", "GFAP", "S100B", "SOX9",
            "GJA1", "KCNJ10", "ATP1A2", "FGFR3", "BMPR1B", "HEPACAM", "MLC1",
        ],
        "reactome_keyword": "Astrocytic",
    },
    "R02": {
        "name": "Glutamate-Glutamine Recycling",
        "family": "Refine",
        "anchors": [
            "GLUL", "GLS", "GLS2", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5",
            "SLC17A7", "SLC17A6", "GOT1", "GOT2", "GLUD1", "GAD1", "GAD2", "ABAT",
        ],
        "reactome_keyword": "Glutamate Neurotransmitter Release Cycle",
    },
    "R03": {
        "name": "Complement-Associated Transcription",
        "family": "Refine",
        "anchors": [
            "C1QA", "C1QB", "C1QC", "C1R", "C1S", "C2", "C3", "C4A", "C4B", "C5",
            "C3AR1", "C5AR1", "CR1", "CD46", "CD55", "CD59", "SERPING1", "CFH", "ITGAM", "ITGB2",
        ],
        "reactome_keyword": "Complement cascade",
    },
    "R04": {
        "name": "Microglial Maintenance",
        "family": "Refine",
        "anchors": [
            "P2RY12", "TMEM119", "CX3CR1", "TREM2", "TYROBP", "AIF1", "CSF1R", "C1QA",
            "HEX B".replace(" ", ""), "GPR34", "OLFML3", "SALL1", "SPI1", "ITGAX", "CD68", "CD74", "MERTK", "AXL",
        ],
        "reactome_keyword": "Innate Immune System",
    },
    "R05": {
        "name": "Vesicular & Endolysosomal Regulation",
        "family": "Refine",
        "anchors": [
            "LRRK2", "RAB8A", "RAB10", "RAB12", "RAB29", "VPS35", "SNCA", "GBA1",
            "LAMP1", "LAMP2", "CTSD", "CTSB", "TFEB", "BECN1", "ATG5", "ATG7",
            "SQSTM1", "MAP1LC3B", "ULK1", "MUC19", "SLC2A13",
        ],
        "reactome_keyword": "Macroautophagy",
    },
    "R06": {
        "name": "Astrocyte Metabolic Support",
        "family": "Refine",
        "anchors": [
            "SLC16A1", "SLC16A3", "SLC16A7", "LDHA", "LDHB", "PFKFB3", "HK1", "HK2",
            "PKM", "ENO1", "ENO2", "SLC2A1", "PYGB", "GYS1", "IDH1", "MDH1",
        ],
        "reactome_keyword": "Glycolysis",
    },
    # Shared Synaptic & Developmental (S01-S06)
    "S01": {
        "name": "NMDA Receptor Signalling",
        "family": "Shared_Synaptic",
        "anchors": [
            "GRIN1", "GRIN2A", "GRIN2B", "GRIN2C", "GRIN2D", "GRIN3A", "DLG4",
            "CAMK2A", "CAMK2B", "NOS1", "RASGRF1", "SYNGAP1", "ARC", "EGR1",
        ],
        "reactome_keyword": "Activation of NMDA receptors",
    },
    "S02": {
        "name": "AMPA Receptor Signalling",
        "family": "Shared_Synaptic",
        "anchors": [
            "GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG3", "CACNG8",
            "GRIP1", "PICK1", "NSF", "HOMER1", "SHANK3", "PRKCA", "PRKCB",
        ],
        "reactome_keyword": "Trafficking of AMPA receptors",
    },
    "S03": {
        "name": "Synaptic Vesicle Organization",
        "family": "Shared_Synaptic",
        "anchors": [
            "SYN1", "SYN2", "SYN3", "SYP", "SYT1", "SNAP25", "STX1A", "STXBP1",
            "VAMP2", "SV2A", "SV2B", "RAB3A", "RIMS1", "PCLO", "BSN", "UNC13A",
        ],
        "reactome_keyword": "Neurotransmitter release cycle",
    },
    "S04": {
        "name": "Postsynaptic Organization",
        "family": "Shared_Synaptic",
        "anchors": [
            "DLG4", "DLG2", "DLGAP1", "SHANK1", "SHANK2", "SHANK3", "NLGN1", "NLGN2",
            "NLGN3", "NLGN4X", "NRXN1", "NRXN2", "NRXN3", "HOMER1", "HOMER2", "CNTNAP2",
        ],
        "reactome_keyword": "Protein-protein interactions at synapses",
    },
    "S05": {
        "name": "Neurotrophic Signalling",
        "family": "Shared_Synaptic",
        "anchors": [
            "BDNF", "NTRK2", "NTRK3", "NGF", "NTF3", "CREB1", "FOS", "NPAS4",
            "EGR1", "ARC", "VGF", "MAPK1", "MAPK3", "PIK3CA", "AKT1",
        ],
        "reactome_keyword": "Signaling by NTRKs",
    },
    "S06": {
        "name": "mTOR-Associated Transcription",
        "family": "Shared_Synaptic",
        "anchors": [
            "MTOR", "TSC1", "TSC2", "RPTOR", "RICTOR", "MLST8", "RHEB", "PTEN",
            "AKT1", "AKT2", "RPS6KB1", "EIF4EBP1", "EIF4E", "ULK1", "DEPTOR",
        ],
        "reactome_keyword": "mTOR signalling",
    },
    # Alternative Explanatory (C01-C06)
    "C01": {
        "name": "Cellular Senescence-Associated Transcription",
        "family": "Alternative",
        "anchors": [
            "CDKN1A", "CDKN2A", "CDKN2B", "TP53", "RB1", "LMNB1", "GLB1", "HMGB1",
            "IL6", "CXCL8", "CCL2", "MMP3", "SERPINE1", "IGFBP7", "GDF15", "ATM",
        ],
        "reactome_keyword": "Cellular Senescence",
    },
    "C02": {
        "name": "Oxidative Stress & Redox Maintenance",
        "family": "Alternative",
        "anchors": [
            "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "PRDX1", "PRDX3", "TXN", "TXN2",
            "TXNRD1", "GSR", "GCLC", "GCLM", "NQO1", "HMOX1", "NFE2L2", "KEAP1",
        ],
        "reactome_keyword": "Detoxification of Reactive Oxygen Species",
    },
    "C03": {
        "name": "NAD Metabolism & Sirtuins",
        "family": "Alternative",
        "anchors": [
            "NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NADSYN1", "QPRT",
            "CD38", "PARP1", "PARP2", "SIRT1", "SIRT2", "SIRT3", "SIRT5", "SIRT6", "NNMT",
        ],
        "reactome_keyword": "Nicotinate metabolism",
    },
    "C04": {
        "name": "Oligodendrocyte Differentiation & Myelin",
        "family": "Alternative",
        "anchors": [
            "OLIG1", "OLIG2", "SOX10", "NKX2-2", "MBP", "PLP1", "MOG", "MAG",
            "CNP", "CLDN11", "MOBP", "OPALIN", "BCAS1", "PDGFRA", "CSPG4", "GPR17",
        ],
        "reactome_keyword": "Oligodendrocyte",
    },
    "C05": {
        "name": "Inhibitory Neuronal Maturation",
        "family": "Alternative",
        "anchors": [
            "PVALB", "SST", "VIP", "LAMP5", "GAD1", "GAD2", "SLC32A1", "SLC6A1",
            "KCNC1", "KCNC2", "ERBB4", "LHX6", "SOX6", "RELN", "SLC12A5", "SLC12A2",
        ],
        "reactome_keyword": "GABA synthesis",
    },
    "C06": {
        "name": "General Cellular Maintenance",
        "family": "Alternative",
        "anchors": [
            "HSPA8", "HSPA1A", "HSP90AA1", "HSP90AB1", "CCT2", "CCT3", "CCT4",
            "CCT5", "CCT6A", "CCT7", "CCT8", "TCP1", "PSMA1", "PSMB5", "UBB", "UBC",
        ],
        "reactome_keyword": "Chaperonin-mediated protein folding",
    },
}

# Known GENCODE v26 / legacy symbol aliases (per 111C-AUDIT-01 & GTEx v8 Complex_V registry)
KNOWN_ALIASES = {
    "ATP5A1": "ATP5F1A",
    "ATP5B": "ATP5F1B",
    "ATP5C1": "ATP5F1C",
    "ATP5D": "ATP5F1D",
    "ATP5O": "ATP5PO",
    "ATP5G1": "ATP5MC1",
    "ATP5G2": "ATP5MC2",
    "ATP5G3": "ATP5MC3",
    "GBA": "GBA1",
    "GPER": "GPER1",
    "C1orf106": "INAVA",
}

PRIORITY_GENES = [
    "LRRK2", "MUC19", "SLC2A13", "C1QA", "C1QB", "C1QC", "C3", "C4A", "C4B",
    "MAP1A", "SLC1A2", "SLC1A3", "GLUL", "GRIN2A", "GRIN2B", "GRIA1",
    "BDNF", "NTRK2", "MTOR", "COX5A", "NDUFS1", "NDUFV1", "PVALB", "CDKN2A",
]

SEX_CHRX_CANDIDATES = [
    "SYN1", "NLGN3", "NLGN4X", "MECP2", "FMR1", "DDX3X", "KDM6A", "KDM5C",
    "SLC6A14", "MAOA", "MAOB", "NDUFA1", "NDUFB11",
]
