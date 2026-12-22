"""Configuration, ENTER-SIS 4.4 locks, frozen gene sets, and dataset registry for Suite 104B v2.0."""
from __future__ import annotations

import os
from pathlib import Path

SUITE_ID = "104B"
SUITE_VERSION = "2.0.0"
PROGRAMME = "EC-2026"
GOVERNANCE = "ENTER-SIS-4.4"
WITNESS_SCHEMA = "ENTER-EXECUTION-WITNESS/1.0"

# Mandatory epistemic locks
PUBLIC_DATA_ONLY = True
CONTROLLED_ACCESS_DATA = False
AUTHENTICATION_REQUIRED_DATA = False
SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False
MISSING_AS_ZERO = False
BAR_INCREMENT = 0
DONOR_LEVEL_INFERENCE = True
COMPARTMENT_QUARANTINE = True
EXTERNAL_VALIDATION_REQUIRED = True
PRIMARY_FDR = 0.05
BOOTSTRAP_ITERATIONS = 2000
PERMUTATION_ITERATIONS = 2000
STRICT_RFC8259_JSON = True
SHA256_PROVENANCE = True

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

WORK_ROOT = Path(os.environ.get("SUITE_104B_WORK", os.environ.get("EC2026_104B_ROOT", str(Path(__file__).resolve().parents[3] / "results" / "104B"))))
CACHE_DIR = WORK_ROOT / "cache"
RESULTS_DIR = WORK_ROOT / "results"
FIGURES_DIR = WORK_ROOT / "figures"
SCRIPTS_DIR = WORK_ROOT / "scripts"
TESTS_DIR = WORK_ROOT / "tests"

# Canonical 25 study IDs
STUDY_REGISTRY = [
    ("104Bv0", "Public-data governance and dependency auditor", "Mandatory", "Track 0"),
    ("104BvA", "Multi-prior genetic colocalization and bystander-gene audit", "P1", "Track 1"),
    ("104BvB", "Chromosome X, sex and neuroenergetic expression", "P1", "Track 1"),
    ("104BvC", "Endocannabinoid genetics and circulating metabolomics", "P1", "Track 1"),
    ("104BvD", "Cross-syndrome mitochondrial translation replication", "P1", "Track 2"),
    ("104BvE", "LPS, glucocorticoid and NMN perturbation contrasts", "P1", "Track 2"),
    ("104BvF", "Frozen peripheral fatigue resilience score", "P1", "Track 2"),
    ("104BvG", "Single-nucleus cortical MDD decomposition", "P1", "Track 3"),
    ("104BvH", "Cortical RNA-protein mitochondrial concordance", "P1", "Track 3"),
    ("104BvI", "Lifespan cortical mitochondrial and synaptic coupling", "P1", "Track 3"),
    ("104BvJ", "Maca compound identity and pharmacological evidence audit", "P2", "Track 4"),
    ("104BvK", "High-altitude physiology and evolutionary conservation", "P2", "Track 4"),
    ("104BvL", "Clinical-trial and pharmacovigilance evidence audit", "P1", "Track 4"),
    ("104BvM", "Cholinergic-glutamatergic-mitochondrial convergence", "P1", "Track 5"),
    ("104BvN", "Spatial corticolimbic mitochondrial architecture", "P2", "Track 5"),
    ("104BvO", "OPC differentiation, myelin and redox resilience", "P1", "Track 5"),
    ("104BvP", "NAD, OXPHOS and mitochondrial maintenance specificity", "P1", "Track 5"),
    ("104BvQ", "Public perturbational transcriptome concordance", "P2", "Track 5"),
    ("104BvR", "Pharmacological proxy identity and robustness audit", "P2", "Track 5"),
    ("104BvS", "Cross-disorder psychiatric pathway specificity", "P1", "Track 5"),
    ("104BvT", "Metabolic confounding and symptom specificity", "P1", "Track 6"),
    ("104BvU", "Acute depression versus remission and recovery", "P1", "Track 6"),
    ("104BvV", "Direct human Maca intervention evidence", "P1", "Track 6"),
    ("104BvW", "Negative controls, falsification and external validation", "Mandatory", "Track 6"),
    ("104BvX", "Integrated molecular resilience evidence atlas", "Mandatory", "Track 6"),
]

# Frozen gene sets (locked before inspecting validation outcomes)
FROZEN_GENE_SETS = {
    "Maca_Tier3_Mito_Transl_Core_v1": ["MRPL34", "MRPS27", "MRPL15", "LARS2"],
    "FRS_Inflammatory_v1": ["TNF", "IL1B", "IL6", "NFKBIA", "TLR2", "RELA", "CXCL8", "PTGS2", "S100A8", "S100A9"],
    "FRS_GlucocorticoidStress_v1": ["FKBP5", "TSC22D3", "ZBTB16", "PER1", "DUSP1", "NR3C1", "SGK1", "ERRFI1"],
    "Track1_Coloc_Targets": ["SYN2", "BCHE", "ACHE", "RELA", "FAAH", "BDNF", "NTRK2", "SIRT1", "SIRT3"],
    "Track1_ChrX_Targets": ["SYN1", "MAOA", "MAOB", "HTR2C", "NDUFA1", "NDUFB11", "TIMM8A", "SLC25A5"],
    "Track1_Endocannabinoid": ["FAAH", "MGLL", "DAGLA", "NAPEPLD", "CNR1", "CNR2", "PPARA"],
    "CGR_Cholinergic": ["ACHE", "BCHE", "CHAT", "SLC5A7"],
    "CGR_GlutamateTransport": ["SLC1A2", "SLC1A3", "SLC17A7"],
    "CGR_GlutamateRecycling": ["GLUL", "GLS", "SLC38A3"],
    "CGR_SynapticPlasticity": ["BDNF", "NTRK2", "CREB1", "DLG4"],
    "CGR_VesicleOrg": ["SYN1", "SYN2", "SYP"],
    "OPC_Identity": ["PDGFRA", "CSPG4", "OLIG1", "OLIG2"],
    "Myelin_Maintenance": ["MBP", "PLP1", "MOG", "MAG"],
    "Antioxidant_Redox": ["SOD2", "GPX4", "NQO1", "GCLC"],
    "Neutrophil_Proxy": ["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9", "MPO", "ELANE"],
    "Lymphocyte_Proxy": ["CD3D", "CD3E", "CD4", "CD8A", "CD19", "MS4A1", "IL7R"],
    "Hypoxia_Response": ["HIF1A", "VEGFA", "LDHA", "SLC2A1", "BNIP3", "PDK1", "EPAS1", "EGLN1"],
    "Metabolic_Adiposity_Proxy": ["LEP", "ADIPOQ", "PPARG", "FASN", "SREBF1", "INSR", "IRS1", "CPT1A"],
    "Cortical_Layer_L2_3": ["CUX2", "RASGRF2", "LAMP5"],
    "Cortical_Layer_L4_5": ["RORB", "FEZF2", "BCL11B", "PCP4"],
    "Cortical_Layer_L6_WM": ["FOXP2", "TLE4", "MBP", "MOBP"],
}

# 9 strictly non-overlapping modules for 104BvP
NONOVERLAPPING_MITO_MODULES = {
    "MitoTranslation": ["MRPL34", "MRPS27", "MRPL15", "LARS2", "TUFM", "TSFM", "GFM1", "MARS2", "VARS2", "YARS2"],
    "MitoRibosome": ["MRPL1", "MRPL2", "MRPL3", "MRPL4", "MRPL9", "MRPL10", "MRPL11", "MRPL12", "MRPS2", "MRPS5", "MRPS6", "MRPS7"],
    "OXPHOS": ["NDUFS1", "NDUFS2", "NDUFV1", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "CYC1"],
    "MitoBiogenesis": ["PPARGC1A", "PPARGC1B", "NRF1", "NFE2L2", "TFAM", "TFB1M", "TFB2M", "ESRRA"],
    "NAD_Biosynthesis": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "QPRT", "NADSYN1"],
    "NAD_Consumption": ["PARP1", "PARP2", "CD38", "BST1", "SARM1"],
    "Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    "MitoProteostasis": ["LONP1", "CLPP", "CLPX", "HSPD1", "HSPE1", "HSPA9", "AFG3L2", "SPG7", "OMA1", "YME1L1"],
    "CytosolicRibosome_NegCtrl": ["RPL3", "RPL4", "RPL5", "RPL6", "RPL7", "RPL8", "RPS3", "RPS4X", "RPS6", "RPS8", "RPS11", "RPS14"],
}

# 26 canonical atlas targets for 104BvX
ATLAS_TARGETS = [
    ("MRPL34", "Mitochondrial translation"),
    ("MRPS27", "Mitochondrial translation"),
    ("MRPL15", "Mitochondrial translation"),
    ("LARS2", "Mitochondrial translation"),
    ("SIRT1", "NAD-associated regulation"),
    ("SIRT3", "Mitochondrial maintenance"),
    ("PPARGC1A", "Mitochondrial biogenesis"),
    ("NAMPT", "NAD metabolism"),
    ("BDNF", "Neurotrophic signalling"),
    ("NTRK2", "Neurotrophic signalling"),
    ("SYN1", "Synaptic vesicles"),
    ("SYN2", "Synaptic vesicles"),
    ("ACHE", "Cholinergic signalling"),
    ("BCHE", "Cholinergic signalling"),
    ("FAAH", "Endocannabinoid metabolism"),
    ("MGLL", "Endocannabinoid metabolism"),
    ("SLC1A2", "Glutamate clearance"),
    ("GLUL", "Glutamate recycling"),
    ("SLC17A7", "Excitatory neurotransmission"),
    ("NOS1AP", "Postsynaptic signalling"),
    ("CREB1", "Transcriptional plasticity"),
    ("DLG4", "Postsynaptic architecture"),
    ("TNF", "Inflammatory signalling"),
    ("TLR2", "Innate immune signalling"),
    ("NR3C1", "Glucocorticoid signalling"),
    ("RELA", "Inflammatory transcription"),
]

# Public dataset registry (compact downloadable files + live APIs)
PUBLIC_DATASETS = [
    {
        "accession": "GSE19738",
        "institution": "NCBI GEO (Spijker et al.)",
        "compartment": "WHOLE_BLOOD",
        "design": "Paired ex vivo LPS vs unstimulated blood in MDD & controls",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19738/matrix/GSE19738_series_matrix.txt.gz",
        "filename": "GSE19738_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvD", "104BvE", "104BvK", "104BvP", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE46743",
        "institution": "NCBI GEO (Arloth et al.)",
        "compartment": "WHOLE_BLOOD",
        "design": "Oral dexamethasone suppression test in 160 male subjects (baseline vs dex)",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE46nnn/GSE46743/matrix/GSE46743_series_matrix.txt.gz",
        "filename": "GSE46743_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvE", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE157988",
        "institution": "NCBI GEO (Yoshino et al., Science 2021)",
        "compartment": "SKELETAL_MUSCLE",
        "design": "Randomized placebo-controlled NMN intervention in skeletal muscle RNA-seq",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE157nnn/GSE157988/suppl/GSE157988_NMN_all.gene_counts.xlsx",
        "filename": "GSE157988_NMN_all.gene_counts.xlsx",
        "kind": "xlsx",
        "studies": ["104Bv0", "104BvE", "104BvP", "104BvT", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE275334",
        "institution": "NCBI GEO (ME/CFS & Long COVID PBMC)",
        "compartment": "PBMC",
        "design": "Cross-syndrome ME/CFS, Long COVID, and healthy controls normalized PBMC expression",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE275nnn/GSE275334/suppl/GSE275334_File_1_Normalised.xlsx",
        "filename": "GSE275334_File_1_Normalised.xlsx",
        "kind": "xlsx",
        "studies": ["104Bv0", "104BvD", "104BvF", "104BvP", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE38206",
        "institution": "NCBI GEO (Belzeaux et al.)",
        "compartment": "PBMC",
        "design": "Acute MDD vs remitted MDD vs healthy controls PBMC",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE38nnn/GSE38206/matrix/GSE38206_series_matrix.txt.gz",
        "filename": "GSE38206_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvD", "104BvF", "104BvU", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE39653",
        "institution": "NCBI GEO (Savitz et al.)",
        "compartment": "PBMC",
        "design": "MDD, Bipolar Disorder, and healthy controls PBMC",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39653/matrix/GSE39653_series_matrix.txt.gz",
        "filename": "GSE39653_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvD", "104BvF", "104BvS", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE98793",
        "institution": "NCBI GEO (Leday et al.)",
        "compartment": "WHOLE_BLOOD",
        "design": "MDD vs healthy controls whole blood (N=192)",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98793/matrix/GSE98793_series_matrix.txt.gz",
        "filename": "GSE98793_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvD", "104BvF", "104BvP", "104BvT", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE76826",
        "institution": "NCBI GEO (Miyata et al.)",
        "compartment": "WHOLE_BLOOD",
        "design": "MDD acute/remitted vs healthy controls blood",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE76nnn/GSE76826/matrix/GSE76826_series_matrix.txt.gz",
        "filename": "GSE76826_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvD", "104BvF", "104BvU", "104BvW"],
        "download": True,
    },
    {
        "accession": "GSE30272",
        "institution": "NCBI GEO (Colantuoni et al., Nature 2011)",
        "compartment": "CNS_BULK",
        "design": "Human PFC lifespan transcriptome (269 donors, fetal to 80 yr, age & sex)",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30272/matrix/GSE30272_series_matrix.txt.gz",
        "filename": "GSE30272_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvB", "104BvI", "104BvM", "104BvN", "104BvO", "104BvP"],
        "download": True,
    },
    {
        "accession": "GSE30272_ModelMatrix",
        "institution": "NCBI GEO (Colantuoni et al.)",
        "compartment": "CNS_BULK",
        "design": "Donor-level covariates for GSE30272",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30272/suppl/GSE30272_ModelMatrix.txt.gz",
        "filename": "GSE30272_ModelMatrix.txt.gz",
        "kind": "tsv_gz",
        "studies": ["104Bv0", "104BvB", "104BvI"],
        "download": True,
    },
    {
        "accession": "GSE53987",
        "institution": "NCBI GEO (Lanz et al.)",
        "compartment": "CNS_BULK",
        "design": "3-region human brain (PFC, HIP, STR) in MDD, BD, SCZ, controls",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53987/matrix/GSE53987_series_matrix.txt.gz",
        "filename": "GSE53987_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvG", "104BvM", "104BvN", "104BvO", "104BvS"],
        "download": True,
    },
    {
        "accession": "GSE54568",
        "institution": "NCBI GEO (Chang et al.)",
        "compartment": "CNS_BULK",
        "design": "Human dlPFC BA9 MDD vs control bulk expression",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE54nnn/GSE54568/matrix/GSE54568_series_matrix.txt.gz",
        "filename": "GSE54568_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvG", "104BvM", "104BvO"],
        "download": True,
    },
    {
        "accession": "GSE68719",
        "institution": "NCBI GEO (Dumitriu et al.)",
        "compartment": "CNS_BULK",
        "design": "Human BA9 cortex RNA-seq + matched proteomics (PD vs control)",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE68nnn/GSE68719/matrix/GSE68719_series_matrix.txt.gz",
        "filename": "GSE68719_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvH"],
        "download": True,
    },
    {
        "accession": "GSE46480",
        "institution": "NCBI GEO (AltitudeOmics)",
        "compartment": "PBMC",
        "design": "196 PBMC samples sea-level vs acute high-altitude exposure",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE46nnn/GSE46480/matrix/GSE46480_series_matrix.txt.gz",
        "filename": "GSE46480_series_matrix.txt.gz",
        "kind": "geo_matrix",
        "studies": ["104Bv0", "104BvK"],
        "download": True,
    },
    {
        "accession": "MitoCarta3.0",
        "institution": "Broad Institute",
        "compartment": "ANNOTATION",
        "design": "Human MitoCarta 3.0 (1,136 mitochondrial genes & MitoPathways)",
        "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoCarta3.0.xls",
        "filename": "Human.MitoCarta3.0.xls",
        "kind": "xls",
        "studies": ["104Bv0", "104BvD", "104BvH", "104BvK", "104BvM", "104BvP"],
        "download": True,
    },
    {
        "accession": "GTEx_v10_MedianTPM",
        "institution": "GTEx Consortium (Broad)",
        "compartment": "CNS_BULK",
        "design": "GTEx v10 54-tissue median TPM reference",
        "url": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz",
        "filename": "GTEx_v10_gene_median_tpm.gct.gz",
        "kind": "gct_gz",
        "studies": ["104Bv0", "104BvB", "104BvI"],
        "download": True,
    },
    {
        "accession": "HPA_Brain_GTEx",
        "institution": "Human Protein Atlas",
        "compartment": "CNS_BULK",
        "design": "HPA brain regional RNA & protein reference",
        "url": "https://www.proteinatlas.org/download/tsv/rna_brain_gtex.tsv.zip",
        "filename": "rna_brain_gtex.tsv.zip",
        "kind": "zip_tsv",
        "studies": ["104Bv0", "104BvH"],
        "download": True,
    },
    {
        "accession": "eQTL_Catalogue_R8_Meta",
        "institution": "EMBL-EBI eQTL Catalogue",
        "compartment": "GENETICS",
        "design": "eQTL Catalogue R8 dataset metadata table",
        "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv",
        "filename": "dataset_metadata_r8.tsv",
        "kind": "tsv",
        "studies": ["104Bv0", "104BvA", "104BvC", "104BvS"],
        "download": True,
    },
    {
        "accession": "AnAge_Build15",
        "institution": "Human Ageing Genomic Resources",
        "compartment": "EVOLUTIONARY",
        "design": "AnAge comparative vertebrate longevity database",
        "url": "https://genomics.senescence.info/species/dataset.zip",
        "filename": "anage_dataset.zip",
        "kind": "zip_tsv",
        "studies": ["104Bv0", "104BvK"],
        "download": True,
    },
    {
        "accession": "Reactome_GMT",
        "institution": "Reactome Consortium",
        "compartment": "ANNOTATION",
        "design": "Reactome curated human pathway GMT",
        "url": "https://reactome.org/download/current/ReactomePathways.gmt.zip",
        "filename": "ReactomePathways.gmt.zip",
        "kind": "zip_gmt",
        "studies": ["104Bv0", "104BvI", "104BvM"],
        "download": True,
    },
    # Metadata-only / API-audited large archives (HEAD/preflight checked, not bulk-downloaded to protect disk)
    {
        "accession": "GSE144136",
        "institution": "NCBI GEO (Nagy et al., Nat Neurosci 2020)",
        "compartment": "CNS_EXCITATORY_NEURON",
        "design": "Human dlPFC snRNA-seq (17 male MDD suicide vs 17 male controls; 78,886 nuclei)",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144136/suppl/",
        "filename": "GSE144136_suppl_index.html",
        "kind": "dir_audit",
        "studies": ["104Bv0", "104BvG", "104BvM", "104BvO", "104BvP"],
        "download": False,
    },
    {
        "accession": "GSE144239",
        "institution": "NCBI GEO / SpatialLIBD",
        "compartment": "CNS_BULK",
        "design": "Spatial transcriptomics preflight audit (verify assay identity before admission)",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE144nnn/GSE144239/suppl/",
        "filename": "GSE144239_suppl_index.html",
        "kind": "dir_audit",
        "studies": ["104Bv0", "104BvN"],
        "download": False,
    },
    {
        "accession": "GSE92742_GSE70138",
        "institution": "NCBI GEO / Broad LINCS L1000",
        "compartment": "IN_VITRO_L1000",
        "design": "LINCS L1000 Phase I/II perturbational transcriptomics directory & SigCom audit",
        "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/",
        "filename": "GSE92742_suppl_index.html",
        "kind": "dir_audit",
        "studies": ["104Bv0", "104BvQ", "104BvR"],
        "download": False,
    },
]
