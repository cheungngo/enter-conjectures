"""Suite 110H (110H-R1) frozen configuration: 36 studies, 36 modules, 50 targets, 28 atlas dimensions, 12 paradoxes, 32 datasets."""
from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Any

PROGRAMME = "EC-2026"
SUITE_ID = "110H"
SUITE_REVISION = "110H-R1"
SUITE_VERSION = "1.0.0"
GOVERNANCE = "ENTER-SIS-4.4"
BAR_INCREMENT = 0
PRIMARY_FDR = 0.05
CONFIDENCE_LEVEL = 0.95
MASTER_SEED = 20261108

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)


def get_base_dir() -> Path:
    env_dir = os.environ.get("SUITE_110H_BASE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[3]


def get_results_dir() -> Path:
    env_dir = os.environ.get("SUITE_110H_RESULTS_DIR")
    if env_dir:
        return Path(env_dir)
    return get_base_dir() / "results" / "110H"


def get_cache_dir() -> Path:
    env_dir = os.environ.get("SUITE_110H_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(tempfile.gettempdir()) / "110h_cache"


# 36 Frozen Modules: ALS01-ALS20 (retained from 110E) + H01-H16 (new mechanistic extensions, labeled CGR_INSPIRED)
ALS_RETAINED_20_MODULES: dict[str, dict[str, Any]] = {
    "ALS01": {"name": "Motor_Neuron_Identity", "source": "110E_RETAINED", "genes": ["CHAT", "MNX1", "ISL1", "SLC18A3", "NEFH", "NEFM", "NEFL", "PRPH"]},
    "ALS02": {"name": "Axonal_Maintenance_STMN2", "source": "110E_RETAINED", "genes": ["STMN2", "UNC13A", "KIF5A", "DCTN1", "TUBA4A", "PFN1", "SPAST", "NMNAT2"]},
    "ALS03": {"name": "TDP43_RNA_Processing", "source": "110E_RETAINED", "genes": ["TARDBP", "FUS", "HNRNPA1", "HNRNPA2B1", "MATR3", "TIA1", "ELAVL3", "SRRM4"]},
    "ALS04": {"name": "Nuclear_OXPHOS_Complex_I_V", "source": "110E_RETAINED", "genes": ["NDUFS6", "NDUFA12", "NDUFB9", "SDHB", "UQCRC2", "COX6A1", "COX7C", "ATP5MF", "ATP5F1A", "CYCS"]},
    "ALS05": {"name": "Mito_Encoded_OXPHOS", "source": "110E_RETAINED", "genes": ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND5", "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-CYB"]},
    "ALS06": {"name": "NAD_Salvage_SARM1_Axis", "source": "110E_RETAINED", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SARM1", "SIRT3", "SIRT5", "NAPRT", "NADSYN1", "NMRK1", "CD38", "PARP1"]},
    "ALS07": {"name": "Complement_Microglia_Cascade", "source": "110E_RETAINED", "genes": ["C1QA", "C1QB", "C1QC", "C3", "C3AR1", "C5AR1", "CR1", "TYROBP", "TREM2", "APOE"]},
    "ALS08": {"name": "One_Carbon_Sarcosine_C08", "source": "110E_RETAINED", "genes": ["MTHFR", "MTR", "MTRR", "SHMT1", "SHMT2", "SARDH", "GNMT", "AHCY", "MAT2A", "BHMT"]},
    "ALS09": {"name": "Autophagy_Mitophagy_Clearance", "source": "110E_RETAINED", "genes": ["SQSTM1", "OPTN", "TBK1", "VCP", "UBQLN2", "PINK1", "PRKN", "ATG4B", "TFEB", "MAP1LC3B"]},
    "ALS10": {"name": "ER_Stress_UPR_Proteostasis", "source": "110E_RETAINED", "genes": ["HSPA5", "EIF2AK3", "ATF4", "DDIT3", "XBP1", "ERN1", "SIGMAR1", "HSP90AA1", "DNAJB1"]},
    "ALS11": {"name": "Astrocyte_Glutamate_Homeostasis", "source": "110E_RETAINED", "genes": ["SLC1A2", "SLC1A3", "GLUL", "AQP4", "KCNJ10", "GFAP", "ALDH1L1", "S100B"]},
    "ALS12": {"name": "Oligodendrocyte_Myelin_Lactate", "source": "110E_RETAINED", "genes": ["SLC16A1", "SLC16A7", "MBP", "PLP1", "MAG", "MOG", "SOX10", "OLIG2"]},
    "ALS13": {"name": "Synaptic_Vesicle_Release", "source": "110E_RETAINED", "genes": ["UNC13A", "SNAP25", "STX1A", "SYT1", "VAMP2", "SYN1", "SYN2", "CPLX1", "RAB3A"]},
    "ALS14": {"name": "Glutamatergic_Postsynaptic", "source": "110E_RETAINED", "genes": ["GRIA1", "GRIA2", "GRIN1", "GRIN2A", "GRIN2B", "DLG4", "SHANK3", "HOMER1"]},
    "ALS15": {"name": "Oxidative_Stress_NRF2", "source": "110E_RETAINED", "genes": ["SOD1", "SOD2", "NFE2L2", "NQO1", "HMOX1", "GCLC", "GCLM", "PRDX1", "TXNRD1", "GPX4"]},
    "ALS16": {"name": "Neurovascular_BBB_TightJunction", "source": "110E_RETAINED", "genes": ["CLDN5", "OCLN", "TJP1", "PECAM1", "CDH5", "VWF", "PDGFRB", "RGS5", "ABCB1"]},
    "ALS17": {"name": "Peripheral_Monocyte_Myeloid", "source": "110E_RETAINED", "genes": ["CD14", "FCGR3A", "CCR2", "CX3CR1", "LYZ", "S100A8", "S100A9", "ITGAM", "CD68"]},
    "ALS18": {"name": "T_Cell_Regulatory_Immune", "source": "110E_RETAINED", "genes": ["CD3D", "CD4", "CD8A", "FOXP3", "IL2RA", "CTLA4", "TIGIT", "GZMB", "PRF1", "NKG7"]},
    "ALS19": {"name": "DNA_Damage_FUS_GenomeMaint", "source": "110E_RETAINED", "genes": ["NEK1", "C21ORF2", "ATM", "ATR", "PARP1", "XRCC1", "BRCA1", "TP53BP1", "H2AX"]},
    "ALS20": {"name": "C9orf72_Endolysosomal_Stress", "source": "110E_RETAINED", "genes": ["C9ORF72", "SMCR8", "WDR41", "RAB7A", "LAMP1", "LAMP2", "CTSD", "GRN", "CHMP2B"]},
}

NEW_110H_16_MODULES: dict[str, dict[str, Any]] = {
    "H01": {"name": "Nuclear_Encoded_OXPHOS", "source": "CGR_INSPIRED", "genes": ["NDUFA1", "NDUFA4", "NDUFA12", "NDUFB8", "NDUFB9", "NDUFS6", "COX4I1", "COX6A1", "COX7C", "ATP5MF", "ATP5MC1", "UQCRB"]},
    "H02": {"name": "Mito_Encoded_Respiratory", "source": "CGR_INSPIRED", "genes": ["MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-ND6", "MT-CO1", "MT-CO2", "MT-CO3", "MT-ATP6", "MT-ATP8", "MT-CYB"]},
    "H03": {"name": "NAD_Redox_Maintenance", "source": "CGR_INSPIRED", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SARM1", "SIRT3", "SIRT5", "NAPRT", "NADSYN1", "NMRK1", "CD38", "PARP1"]},
    "H04": {"name": "Axonal_Mito_Transport", "source": "CGR_INSPIRED", "genes": ["RHOT1", "RHOT2", "TRAK1", "TRAK2", "KIF5A", "KIF5B", "KIF5C", "DCTN1", "SYBU", "SNPH", "MFN2"]},
    "H05": {"name": "Mito_Quality_Control", "source": "CGR_INSPIRED", "genes": ["PINK1", "PRKN", "DNM1L", "FIS1", "MFN1", "MFN2", "OPA1", "TOMM22", "TOMM20", "LONP1", "CLPP", "BNIP3"]},
    "H06": {"name": "TDP43_RNA_Processing", "source": "CGR_INSPIRED", "genes": ["TARDBP", "STMN2", "UNC13A", "RAP1GAP", "PFKP", "ATG4B", "RANBP1", "G3BP1", "POLDIP3", "SORT1"]},
    "H07": {"name": "Cryptic_Exon_Transcript_Loss", "source": "CGR_INSPIRED", "genes": ["STMN2", "UNC13A", "KALRN", "AARS1", "ELAVL3", "CELF5", "CAMK2B", "SYT7", "ACTL6B", "INSR"]},
    "H08": {"name": "Presynaptic_Vesicle_Release", "source": "CGR_INSPIRED", "genes": ["UNC13A", "SNAP25", "STX1A", "SYT1", "VAMP2", "CPLX1", "RIMS1", "BSN", "PCLO", "SYN1"]},
    "H09": {"name": "Astrocytic_Glutamate_Clearance", "source": "CGR_INSPIRED", "genes": ["SLC1A2", "SLC1A3", "AQP4", "KCNJ10", "ATP1A2", "GJA1", "GFAP", "ALDH1L1"]},
    "H10": {"name": "Glutamate_Glutamine_Cycling", "source": "CGR_INSPIRED", "genes": ["GLUL", "GLS", "GLS2", "SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5", "SLC17A7", "SLC17A6"]},
    "H11": {"name": "Calcium_Handling_Excitability", "source": "CGR_INSPIRED", "genes": ["GRIA2", "GRIN1", "GRIN2B", "ATP2B2", "SLC8A1", "MCU", "MICU1", "RYR2", "CACNA1A", "KCNQ2"]},
    "H12": {"name": "Oligodendrocyte_Metabolic_Support", "source": "CGR_INSPIRED", "genes": ["SLC16A1", "SLC16A7", "BSG", "MBP", "PLP1", "MAG", "MOG", "SOX10", "OLIG2", "CNP"]},
    "H13": {"name": "Complement_Phagocytic_States", "source": "CGR_INSPIRED", "genes": ["C1QA", "C1QB", "C1QC", "C3", "C3AR1", "C5AR1", "CR1", "TYROBP", "TREM2", "APOE", "CD68", "SPP1"]},
    "H14": {"name": "Neurovascular_Barrier_Integrity", "source": "CGR_INSPIRED", "genes": ["CLDN5", "OCLN", "TJP1", "CDH5", "PECAM1", "PDGFRB", "NOTCH3", "COL4A1", "COL4A2", "LAMA2"]},
    "H15": {"name": "One_Carbon_Methyl_Donor", "source": "CGR_INSPIRED", "genes": ["MTHFR", "MTR", "MTRR", "SHMT1", "SHMT2", "SARDH", "GNMT", "AHCY", "MAT2A", "BHMT", "TYMS"]},
    "H16": {"name": "ISR_Proteostasis_Resilience", "source": "CGR_INSPIRED", "genes": ["EIF2AK3", "ATF4", "DDIT3", "PPP1R15A", "HSPA5", "NFE2L2", "SQSTM1", "VCP", "SIGMAR1", "MTOR", "RAPGEF3"]},
}

FROZEN_36_MODULES: dict[str, dict[str, Any]] = {**ALS_RETAINED_20_MODULES, **NEW_110H_16_MODULES}

# 50-Target Panel (Section 3, 110HvAD & 110HvAJ)
TARGETS_50: list[dict[str, str]] = [
    # ALS genetics and RNA (10)
    *[{"gene": g, "domain": "ALS_Genetics_RNA"} for g in ["C9ORF72", "SOD1", "TARDBP", "FUS", "UNC13A", "STMN2", "ATXN2", "TBK1", "OPTN", "NEK1"]],
    # Axonal and metabolic (10)
    *[{"gene": g, "domain": "Axonal_Metabolic"} for g in ["SARM1", "NMNAT2", "NAMPT", "SIRT3", "SIRT5", "PINK1", "PRKN", "MFN2", "RHOT1", "DNM1L"]],
    # Glutamatergic and synaptic (10)
    *[{"gene": g, "domain": "Glutamatergic_Synaptic"} for g in ["SLC1A2", "SLC1A3", "GLUL", "GLS", "SLC38A3", "GRIA2", "GRIN1", "GRIN2B", "SNAP25", "SYT1"]],
    # Glia and immune (10)
    *[{"gene": g, "domain": "Glia_Immune"} for g in ["C3", "C3AR1", "C5AR1", "TREM2", "CX3CR1", "TYROBP", "RIPK1", "CD40", "APOE", "SLC16A1"]],
    # Proteostasis and resilience (10)
    *[{"gene": g, "domain": "Proteostasis_Resilience"} for g in ["SIGMAR1", "SQSTM1", "VCP", "HSPA5", "EIF2AK3", "ATF4", "NFE2L2", "TFEB", "MTOR", "RAPGEF3"]],
]

# 28 Evidence Dimensions (50 x 28 = 1,400 Atlas Cells)
EVIDENCE_DIMENSIONS_28: list[str] = [
    "01_ALS_genetic_association",
    "02_Expression_QTL",
    "03_Splicing_QTL",
    "04_Colocalization",
    "05_Motor_cortex_bulk_RNA",
    "06_Cervical_spinal_cord_RNA",
    "07_Lumbar_spinal_cord_RNA",
    "08_Neuronal_pseudobulk",
    "09_Astrocyte_pseudobulk",
    "10_Microglial_pseudobulk",
    "11_Oligodendrocyte_pseudobulk",
    "12_Endothelial_pseudobulk",
    "13_Spatial_neighborhood",
    "14_Chromatin_accessibility",
    "15_TDP43_pathology",
    "16_C9orf72_associated_evidence",
    "17_FUS_TARDBP_associated_evidence",
    "18_Isoform_or_junction_evidence",
    "19_Direct_respiratory_evidence",
    "20_Axonal_transport_evidence",
    "21_Protein_evidence",
    "22_Blood_RNA",
    "23_Blood_methylation",
    "24_PBMC_single_cell_evidence",
    "25_Plasma_proteomics",
    "26_Clinical_intervention_evidence",
    "27_Safety_evidence",
    "28_Independent_replication_robustness",
]

# 12 ALS Molecular Paradoxes (110HvAH)
PARADOXES_12: list[dict[str, str]] = [
    {"paradox_id": "P01", "contradiction": "Increased OXPHOS RNA versus reduced measured respiration"},
    {"paradox_id": "P02", "contradiction": "Increased NAD-related transcription versus impaired axonal maintenance"},
    {"paradox_id": "P03", "contradiction": "Bulk complement elevation versus glial abundance"},
    {"paradox_id": "P04", "contradiction": "Blood methylation changes versus composition-adjusted nulls"},
    {"paradox_id": "P05", "contradiction": "Genetic risk direction versus disease-state expression"},
    {"paradox_id": "P06", "contradiction": "Cortical versus spinal expression direction"},
    {"paradox_id": "P07", "contradiction": "Nuclear versus mitochondrial respiratory transcripts"},
    {"paradox_id": "P08", "contradiction": "STMN2 depletion versus preserved total expression in some datasets"},
    {"paradox_id": "P09", "contradiction": "C9 repeat-associated versus loss-of-function signatures"},
    {"paradox_id": "P10", "contradiction": "ALS versus FTD regulatory divergence"},
    {"paradox_id": "P11", "contradiction": "Plasma protein versus blood RNA disagreement"},
    {"paradox_id": "P12", "contradiction": "Strong molecular evidence versus weak clinical evidence"},
]

VALID_PARADOX_CLASSES = frozenset({
    "RESOLVED_BY_COMPOSITION",
    "RESOLVED_BY_TISSUE",
    "RESOLVED_BY_GENOTYPE",
    "RESOLVED_BY_ASSAY",
    "RESOLVED_BY_DONOR_OVERLAP",
    "COMPENSATION_PLAUSIBLE_NOT_PROVEN",
    "TRUE_DIRECTIONAL_DISCORDANCE",
    "INSUFFICIENT_EVIDENCE",
})

VALID_ADJUDICATION_STATES = frozenset({
    "SUPPORTED_DIRECT",
    "SUPPORTED_REPLICATED",
    "PARTIALLY_SUPPORTED",
    "CONTEXT_DEPENDENT",
    "CONTRADICTED",
    "EQUIVALENT_WITHIN_MARGIN",
    "INCONCLUSIVE_LOW_POWER",
    "NOT_IDENTIFIABLE",
    "MISSING_PUBLIC_DATA",
})

VALID_EVIDENCE_TIERS = frozenset({"E5", "E4", "E3", "E2", "E1", "E0"})

MISSING_EVIDENCE_TAXONOMY = frozenset({
    "PUBLIC_FILE_UNAVAILABLE",
    "ACCESS_RESTRICTED",
    "DOWNLOAD_FAILED",
    "METADATA_INCOMPLETE",
    "DONOR_MAPPING_UNAVAILABLE",
    "DONOR_OVERLAP_UNKNOWN",
    "FEATURE_NOT_MEASURED",
    "FEATURE_BELOW_DETECTION",
    "INSUFFICIENT_JUNCTION_COVERAGE",
    "INSUFFICIENT_BIOLOGICAL_REPLICATES",
    "INSUFFICIENT_STATISTICAL_POWER",
    "MODALITY_NOT_APPLICABLE",
    "DIRECT_FUNCTION_NOT_MEASURED",
    "EXACT_GENE_SET_UNAVAILABLE",
    "NONIDENTIFIABLE_CONTRAST",
})

# 32-Dataset Public Registry (D01-D32)
PUBLIC_DATASETS_32: list[dict[str, str]] = [
    {"id": "D01", "accession": "Zenodo_18370646", "priority": "P1", "tier": "Tier2_Colab", "url": "https://zenodo.org/api/records/18370646", "context": "Ruf et al. 2026 motor cortex multiome (79 donors)"},
    {"id": "D02", "accession": "Zenodo_18371193", "priority": "P1", "tier": "Tier2_Colab", "url": "https://zenodo.org/api/records/18371193", "context": "Ruf et al. 2026 FANS-seq neuronal nuclei"},
    {"id": "D03", "accession": "GSE226482", "priority": "P1", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226482/suppl/", "context": "Schweingruber FUS & TARDBP MN scRNA-seq"},
    {"id": "D04", "accession": "Schweingruber_MOESM10_Respiration", "priority": "P1", "tier": "Tier1_VM", "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-59679-1/MediaObjects/41467_2025_59679_MOESM10_ESM.xlsx", "context": "Direct Seahorse metabolic flux (intact & permeabilized)"},
    {"id": "D05", "accession": "Schweingruber_MOESM10_Protein", "priority": "P1", "tier": "Tier1_VM", "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-59679-1/MediaObjects/41467_2025_59679_MOESM10_ESM.xlsx", "context": "Direct mitochondrial protein measurements (TOM22/NEFM)"},
    {"id": "D06", "accession": "Schweingruber_MOESM10_Transport", "priority": "P1", "tier": "Tier1_VM", "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-59679-1/MediaObjects/41467_2025_59679_MOESM10_ESM.xlsx", "context": "Direct axonal mitochondrial motility & distance tracking"},
    {"id": "D07", "accession": "Schweingruber_MOESM10_CopyNumber", "priority": "P1", "tier": "Tier1_VM", "url": "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-59679-1/MediaObjects/41467_2025_59679_MOESM10_ESM.xlsx", "context": "Direct mitochondrial copy number measurements"},
    {"id": "D08", "accession": "Zenodo_18894683", "priority": "P1", "tier": "Tier1_VM", "url": "https://zenodo.org/api/records/18894683", "context": "Chia et al. ALS Olink plasma proteomics (Discovery & Replication)"},
    {"id": "D09", "accession": "GSE219280", "priority": "P1", "tier": "Tier4_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219280/soft/GSE219280_family.soft.gz", "context": "C9-ALS/C9-FTD snRNA-seq (10.2 GB RAW)"},
    {"id": "D10", "accession": "GSE219279", "priority": "P1", "tier": "Tier4_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE219nnn/GSE219279/soft/GSE219279_family.soft.gz", "context": "C9-ALS/C9-FTD snATAC-seq (23.7 GB RAW)"},
    {"id": "D11", "accession": "Zenodo_6385747", "priority": "P1", "tier": "Tier1_VM", "url": "https://zenodo.org/api/records/6385747", "context": "NYGC spinal cord gene counts (Cervical/Thoracic/Lumbar)"},
    {"id": "D12", "accession": "Zenodo_16039496", "priority": "P1", "tier": "Tier2_Colab", "url": "https://zenodo.org/api/records/16039496", "context": "ALS immune mass cytometry & scRNA validation"},
    {"id": "D13", "accession": "GSE330130", "priority": "P2", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/suppl/", "context": "Lumbar spinal cord snRNA-seq"},
    {"id": "D14", "accession": "GSE287257", "priority": "P2", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287257/suppl/", "context": "Cervical spinal cord snRNA-seq (8 ALS, 4 Ctrl)"},
    {"id": "D15", "accession": "GSE288365", "priority": "P2", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE288nnn/GSE288365/suppl/", "context": "ALS spatial transcriptomics"},
    {"id": "D16", "accession": "GSE153960", "priority": "P2", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE153nnn/GSE153960/suppl/", "context": "NYGC multi-region ALS CNS expression"},
    {"id": "D17", "accession": "GSE124439", "priority": "P2", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE124nnn/GSE124439/suppl/", "context": "ALS CNS replication (Tam et al.)"},
    {"id": "D18", "accession": "GSE67196", "priority": "P2", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/suppl/", "context": "C9-ALS & sALS frontal cortex & cerebellum"},
    {"id": "D19", "accession": "GSE308462", "priority": "P2", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE308nnn/GSE308462/suppl/", "context": "Cortical molecular subtypes"},
    {"id": "D20", "accession": "GSE315972", "priority": "P2", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE315nnn/GSE315972/suppl/", "context": "Long-read cortical isoforms"},
    {"id": "D21", "accession": "GSE121569", "priority": "P3", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121569/suppl/", "context": "TDP-43 depletion human iPSC neurons (Klim et al.)"},
    {"id": "D22", "accession": "GSE126542", "priority": "P3", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE126nnn/GSE126542/suppl/", "context": "Human TDP-43+ vs TDP-43- neuronal nuclei (Liu et al.)"},
    {"id": "D23", "accession": "GSE116622", "priority": "P3", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116622/suppl/", "context": "Splice-junction analysis"},
    {"id": "D24", "accession": "GSE143743", "priority": "P3", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE143nnn/GSE143743/suppl/", "context": "C9orf72 isogenic HRE & LOF motor neurons"},
    {"id": "D25", "accession": "GSE168831", "priority": "P3", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE168nnn/GSE168831/suppl/", "context": "ALS-C9 and ALS-FUS motor-neuron comparison"},
    {"id": "D26", "accession": "GSE112676", "priority": "P4", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112676/matrix/GSE112676_series_matrix.txt.gz", "context": "Whole-blood ALS expression (Illumina HT-12 v3)"},
    {"id": "D27", "accession": "GSE112680", "priority": "P4", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE112nnn/GSE112680/matrix/GSE112680_series_matrix.txt.gz", "context": "Whole-blood ALS vs healthy vs ALS mimics (HT-12 v4)"},
    {"id": "D28", "accession": "GSE239901", "priority": "P4", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE239nnn/GSE239901/soft/GSE239901_family.soft.gz", "context": "ALS whole-blood DNA methylation"},
    {"id": "D29", "accession": "GSE35069", "priority": "P4", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE35nnn/GSE35069/soft/GSE35069_family.soft.gz", "context": "Reference leukocyte DNA methylation"},
    {"id": "D30", "accession": "GSE244263", "priority": "P4", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE244nnn/GSE244263/soft/GSE244263_family.soft.gz", "context": "ALS PBMC scRNA-seq (30 ALS, 10 Ctrl)"},
    {"id": "D31", "accession": "GSE268995", "priority": "P4", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268995/soft/GSE268995_family.soft.gz", "context": "Independent ALS PBMC immune profiling (22 ALS, 18 Ctrl)"},
    {"id": "D32", "accession": "PXD020629", "priority": "P4", "tier": "Tier2_Colab", "url": "https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD020629", "context": "Plasma extracellular-vesicle proteomics (PRIDE)"},
]

ALL_36_STUDY_IDS: list[str] = [
    "110HvA", "110HvB", "110HvC",
    "110HvD", "110HvE", "110HvF", "110HvG", "110HvH",
    "110HvI", "110HvJ", "110HvK", "110HvL", "110HvM",
    "110HvN", "110HvO", "110HvP", "110HvQ", "110HvR",
    "110HvS", "110HvT", "110HvU", "110HvV", "110HvW",
    "110HvX", "110HvY", "110HvZ", "110HvAA", "110HvAB",
    "110HvAC", "110HvAD", "110HvAE", "110HvAF",
    "110HvAG", "110HvAH", "110HvAI", "110HvAJ",
]

ORIGINAL_075_CLAIMS_14: list[dict[str, str]] = [
    {"claim_id": "C01", "topic": "Motor-neuron selective vulnerability & axonal loss", "prior": "Context-dependent"},
    {"claim_id": "C02", "topic": "C9orf72 bioenergetic & synaptic reserve", "prior": "Not statistically resolved"},
    {"claim_id": "C03", "topic": "Cortical vs spinal regional polarity", "prior": "Context-dependent"},
    {"claim_id": "C04", "topic": "Nuclear vs mitochondrial OXPHOS imbalance", "prior": "Exploratory"},
    {"claim_id": "C05", "topic": "TDP-43 pathology STMN2/UNC13A cryptic loss", "prior": "Corroborated"},
    {"claim_id": "C06", "topic": "Astrocytic glutamate clearance (SLC1A2/GLUL)", "prior": "Partially supported"},
    {"claim_id": "C07", "topic": "Complement & microglial activation (CNS vs blood)", "prior": "Contradicted/null in blood"},
    {"claim_id": "C08", "topic": "One-carbon & sarcosine pathway in peripheral blood", "prior": "Corroborated"},
    {"claim_id": "C09", "topic": "NAD/SARM1/SIRT5 genetic & metabolic axis", "prior": "Partially supported"},
    {"claim_id": "C10", "topic": "Oligodendrocyte lactate/metabolic support", "prior": "Exploratory"},
    {"claim_id": "C11", "topic": "Neurovascular & BBB tight-junction remodeling", "prior": "Exploratory"},
    {"claim_id": "C12", "topic": "Peripheral immune progression signatures", "prior": "Context-dependent"},
    {"claim_id": "C13", "topic": "DNA methylation composition-adjusted signal", "prior": "Context-dependent"},
    {"claim_id": "C14", "topic": "Translational target efficacy vs clinical failure", "prior": "Observational ceiling"},
]
