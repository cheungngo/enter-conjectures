"""Suite 091L v1.0 frozen configuration: 48 modules (24 immutable 091J + 24 new E01-H06), 48 claims, 36 audits."""
from __future__ import annotations

import os
import tempfile
from pathlib import Path
from typing import Any

PROGRAMME = "EC-2026"
SUITE_ID = "091L"
SUITE_VERSION = "1.0.0"
GOVERNANCE = "ENTER-SIS-4.4"
BAR_INCREMENT = 0
PRIMARY_FDR = 0.05
CONFIDENCE_LEVEL = 0.95
MIN_BOOTSTRAPS = 2000
BOOTSTRAP_ITERATIONS = MIN_BOOTSTRAPS
MIN_PERMUTATIONS = 10000
MASTER_SEED = 20260912

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)


def get_base_dir() -> Path:
    env_dir = os.environ.get("SUITE_091L_BASE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(__file__).resolve().parents[3]


def get_results_dir() -> Path:
    env_dir = os.environ.get("SUITE_091L_RESULTS_DIR")
    if env_dir:
        return Path(env_dir)
    return get_base_dir() / "results" / "091L"


def get_cache_dir() -> Path:
    env_dir = os.environ.get("SUITE_091L_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(tempfile.gettempdir()) / "091l_cache"


def get_091j_cache_dir() -> Path:
    env_dir = os.environ.get("SUITE_091J_CACHE_DIR")
    if env_dir:
        return Path(env_dir)
    return Path(tempfile.gettempdir()) / "091j_cache"


# 24 Immutable 091J Modules (retained verbatim as reference backbone)
IMMUTABLE_091J_24_MODULES: dict[str, dict[str, Any]] = {
    "P01": {"family": "A_Plasticity", "origin": "091J", "name": "Long-term potentiation-associated transcription", "anchors": ["GRIN2A", "GRIN2B", "CAMK2A", "CAMK2B"], "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "CAMK2A", "CAMK2B", "CAMK2G", "PRKCG", "PPP3CA", "PPP3CB", "PPP1R1B", "NRGN", "CALM1", "CALM2", "CALM3", "CACNA1C", "GRM5"]},
    "P02": {"family": "A_Plasticity", "origin": "091J", "name": "cAMP-CREB-associated transcription", "anchors": ["ADCY1", "PDE4B", "CREB1", "PRKACA"], "genes": ["ADCY1", "ADCY8", "ADCY5", "PDE4B", "PDE4D", "PDE10A", "CREB1", "CREBBP", "EP300", "PRKACA", "PRKACB", "PRKAR1B", "PRKAR2B", "CRTC1", "CRTC2", "ATF1", "ATF4"]},
    "P03": {"family": "A_Plasticity", "origin": "091J", "name": "Neurotrophic signalling", "anchors": ["BDNF", "NTRK2", "MAPK1", "MAPK3"], "genes": ["BDNF", "NTRK2", "NTRK3", "NGF", "NTF3", "MAPK1", "MAPK3", "MAP2K1", "MAP2K2", "RAF1", "BRAF", "GRB2", "SOS1", "SHC1", "PIK3CA", "AKT1", "PLCG1", "VGF"]},
    "P04": {"family": "A_Plasticity", "origin": "091J", "name": "mTOR and translation-associated expression", "anchors": ["MTOR", "RPTOR", "TSC1", "TSC2"], "genes": ["MTOR", "RPTOR", "RICTOR", "MLST8", "TSC1", "TSC2", "RHEB", "RPS6KB1", "RPS6", "EIF4EBP1", "EIF4E", "EIF4G1", "EIF2S1", "EEF2", "EEF2K", "DDIT4", "AKT1S1"]},
    "P05": {"family": "A_Plasticity", "origin": "091J", "name": "Postsynaptic organization", "anchors": ["DLG4", "SHANK2", "SHANK3", "HOMER1"], "genes": ["DLG4", "DLG3", "DLG2", "DLGAP1", "DLGAP2", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "HOMER2", "SYNGAP1", "GRIP1", "PICK1", "NLGN2", "GPHN", "LRRTM2", "CNTNAP2"]},
    "P06": {"family": "A_Plasticity", "origin": "091J", "name": "Synaptic vesicle organization", "anchors": ["SYN1", "SYN2", "SYP", "SNAP25"], "genes": ["SYN1", "SYN2", "SYN3", "SYP", "SNAP25", "STX1A", "STX1B", "VAMP2", "SYT1", "SYT4", "SV2A", "SV2B", "RIMS1", "UNC13A", "CPLX1", "CPLX2", "RAB3A", "BSN", "PCLO"]},
    "A01": {"family": "B_Cytoskeletal_ECM", "origin": "091J", "name": "Rho-associated cytoskeletal transcription", "anchors": ["RHOA", "RHOB", "RAC1", "CDC42"], "genes": ["RHOA", "RHOB", "RHOC", "RAC1", "RAC3", "CDC42", "ROCK1", "ROCK2", "PAK1", "PAK3", "WASL", "DIAPH1", "CIT", "RHOG", "RND2", "RND3"]},
    "A02": {"family": "B_Cytoskeletal_ECM", "origin": "091J", "name": "Actin organization", "anchors": ["ACTB", "CFL1", "LIMK1", "ARPC3"], "genes": ["ACTB", "ACTG1", "CFL1", "CFL2", "LIMK1", "LIMK2", "ARPC1A", "ARPC2", "ARPC3", "ARPC4", "ARPC5", "ACTR2", "ACTR3", "PFN1", "PFN2", "DBN1", "CTTN", "MYH10"]},
    "A03": {"family": "B_Cytoskeletal_ECM", "origin": "091J", "name": "Rho regulatory proteins", "anchors": ["PLEKHG3", "SPATA13", "ARHGEF7"], "genes": ["PLEKHG3", "SPATA13", "ARHGEF7", "ARHGEF2", "ARHGEF6", "ARHGEF9", "ARHGEF11", "ARHGEF12", "KALRN", "TRIO", "TIAM1", "VAV2", "ARHGAP5", "ARHGAP32", "ARHGAP35", "SRGAP2"]},
    "A04": {"family": "B_Cytoskeletal_ECM", "origin": "091J", "name": "Extracellular matrix", "anchors": ["TNR", "BCAN", "NCAN", "HAPLN1"], "genes": ["TNR", "TNC", "BCAN", "NCAN", "ACAN", "VCAN", "HAPLN1", "HAPLN4", "RELN", "MMP9", "TIMP1", "TIMP2", "ADAMTS4", "COL4A1", "LAMA1", "SPP1", "SPARC"]},
    "A05": {"family": "B_Cytoskeletal_ECM", "origin": "091J", "name": "Synaptic adhesion", "anchors": ["TENM2", "NRXN1", "NLGN1", "NLGN3"], "genes": ["TENM1", "TENM2", "TENM3", "TENM4", "NRXN1", "NRXN2", "NRXN3", "NLGN1", "NLGN3", "NLGN4X", "CDH2", "CDH8", "CDH10", "NCAM1", "L1CAM", "ADGRL1", "ADGRL3", "PTPRD"]},
    "A06": {"family": "B_Cytoskeletal_ECM", "origin": "091J", "name": "Neuronal differentiation and organization", "anchors": ["ERBB4", "LDB2", "NEXN", "CCDC25"], "genes": ["ERBB4", "NRG1", "NRG3", "LDB2", "NEXN", "CCDC25", "DCX", "MAP2", "MAPT", "TUBB3", "NEFL", "NEFM", "NEFH", "GAP43", "SEMA3A", "ROBO1", "SLIT2", "EPHA4"]},
    "C01": {"family": "C_Compartment", "origin": "091J", "name": "Serotonin receptor-associated expression", "anchors": ["HTR1A", "HTR1B", "HTR2A", "HTR2C"], "genes": ["HTR1A", "HTR1B", "HTR1D", "HTR1F", "HTR2A", "HTR2B", "HTR2C", "HTR3A", "HTR4", "HTR5A", "HTR6", "HTR7", "SLC6A4", "TPH2", "GNAQ", "GNA11", "ARRB2"]},
    "C02": {"family": "C_Compartment", "origin": "091J", "name": "Excitatory neuronal identity", "anchors": ["SLC17A7", "SATB2", "TBR1"], "genes": ["SLC17A7", "SLC17A6", "SATB2", "TBR1", "CUX2", "RORB", "FEZF2", "BCL11B", "FOXP2", "TLE4", "NEUROD6", "NEUROD2", "ENC1", "PCP4", "THEMIS"]},
    "C03": {"family": "C_Compartment", "origin": "091J", "name": "Inhibitory neuronal identity", "anchors": ["GAD1", "GAD2", "PVALB", "SST", "VIP"], "genes": ["GAD1", "GAD2", "SLC32A1", "PVALB", "SST", "VIP", "LAMP5", "SNCG", "NPY", "CCK", "CALB1", "CALB2", "KCNC1", "KCNC2", "LHX6", "DLX1", "DLX2"]},
    "C04": {"family": "C_Compartment", "origin": "091J", "name": "Chloride regulation", "anchors": ["SLC12A5", "SLC12A2"], "genes": ["SLC12A5", "SLC12A2", "SLC12A4", "SLC12A6", "WNK1", "WNK3", "OXSR1", "STK39", "GABRA1", "GABRA2", "GABRB2", "GABRG2", "CLCN2"]},
    "C05": {"family": "C_Compartment", "origin": "091J", "name": "Astrocytic glutamate homeostasis", "anchors": ["SLC1A2", "SLC1A3", "GLUL"], "genes": ["SLC1A2", "SLC1A3", "GLUL", "AQP4", "GFAP", "ALDH1L1", "SOX9", "S100B", "GJA1", "GJB6", "KCNJ10", "GLUD1", "ALDOC", "CLU"]},
    "C06": {"family": "C_Compartment", "origin": "091J", "name": "Oligodendrocyte and myelin identity", "anchors": ["OLIG2", "MBP", "PLP1", "MOG"], "genes": ["OLIG1", "OLIG2", "SOX10", "MBP", "PLP1", "MOG", "MAG", "MOBP", "CNP", "CLDN11", "ERMN", "OPALIN", "PDGFRA", "CSPG4", "GPR17"]},
    "X01": {"family": "D_Alternative", "origin": "091J", "name": "Immediate-early transcription", "anchors": ["FOS", "FOSB", "EGR1", "ARC", "NPAS4"], "genes": ["FOS", "FOSB", "FOSL1", "FOSL2", "JUN", "JUNB", "EGR1", "EGR2", "EGR3", "EGR4", "ARC", "NPAS4", "NR4A1", "NR4A2", "NR4A3", "IER2", "BTG2", "GADD45B", "CSRNP1"]},
    "X02": {"family": "D_Alternative", "origin": "091J", "name": "Glucocorticoid-responsive transcription", "anchors": ["FKBP5", "SGK1", "TSC22D3", "DUSP1"], "genes": ["FKBP5", "SGK1", "TSC22D3", "DUSP1", "NR3C1", "NR3C2", "PER1", "ZBTB16", "ERRFI1", "NFKBIA", "KLF9", "CDKN1A", "PDK4", "ANGPTL4", "SULT1A1", "HSD11B1"]},
    "X03": {"family": "D_Alternative", "origin": "091J", "name": "Mitochondrial OXPHOS", "anchors": ["NDUFS1", "NDUFV1", "COX5A", "ATP5F1A"], "genes": ["NDUFS1", "NDUFS2", "NDUFV1", "NDUFA9", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "CYC1", "COX4I1", "COX5A", "COX5B", "COX6C", "ATP5F1A", "ATP5F1B", "ATP5MC1", "ATP5PO", "NDUFB8"]},
    "X04": {"family": "D_Alternative", "origin": "091J", "name": "Mitochondrial RNA and translation", "anchors": ["TFAM", "MRPL34", "MRPS27", "LARS2"], "genes": ["TFAM", "TFB2M", "POLRMT", "MRPL34", "MRPL12", "MRPL23", "MRPS27", "MRPS15", "MRPS18B", "LARS2", "AARS2", "MARS2", "TUFM", "GFM1", "MTIF2", "LRPPRC", "SLIRP", "PNPT1"]},
    "X05": {"family": "D_Alternative", "origin": "091J", "name": "NAD and redox maintenance", "anchors": ["NAMPT", "SIRT3", "SOD2", "GPX4"], "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NAPRT", "SIRT1", "SIRT3", "PARP1", "CD38", "SOD1", "SOD2", "CAT", "GPX1", "GPX4", "PRDX1", "PRDX3", "TXN2", "TXNRD2", "GSR", "NFE2L2"]},
    "X06": {"family": "D_Alternative", "origin": "091J", "name": "Microglial and inflammatory expression", "anchors": ["P2RY12", "CX3CR1", "AIF1", "C1QA"], "genes": ["P2RY12", "CX3CR1", "AIF1", "TMEM119", "C1QA", "C1QB", "C1QC", "CSF1R", "ITGAM", "PTPRC", "TYROBP", "TREM2", "CD68", "CD74", "IL1B", "TNF", "CCL2", "NFKB1"]},
}

# 24 New 091L Modules (Families E, F, G, H — CGR + enter-conjectures resilience backbone)
NEW_091L_24_MODULES: dict[str, dict[str, Any]] = {
    # Family E — Glutamate, Chloride & Excitability
    "E01": {"family": "E_Glutamate_Excitability", "origin": "091L", "name": "Astrocytic glutamate uptake", "anchors": ["SLC1A2", "SLC1A3", "GLUL"], "genes": ["SLC1A2", "SLC1A3", "GLUL", "SLC1A1", "SLC1A6", "SLC7A11", "ATP1A2", "ATP1B2", "KCNJ10", "GJA1", "GJB6"]},
    "E02": {"family": "E_Glutamate_Excitability", "origin": "091L", "name": "Glutamine transport", "anchors": ["SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5"], "genes": ["SLC38A1", "SLC38A2", "SLC38A3", "SLC38A5", "SLC38A6", "SLC38A7", "SLC1A5", "SLC7A5", "SLC7A8", "SLC43A2"]},
    "E03": {"family": "E_Glutamate_Excitability", "origin": "091L", "name": "Glutamate recycling", "anchors": ["GLS", "GLS2", "GLUL", "GLUD1"], "genes": ["GLS", "GLS2", "GLUL", "GLUD1", "GLUD2", "GOT1", "GOT2", "GPT", "GPT2", "ABAT", "ALDH5A1", "GAD1", "GAD2"]},
    "E04": {"family": "E_Glutamate_Excitability", "origin": "091L", "name": "Chloride regulation", "anchors": ["SLC12A5", "SLC12A2", "WNK1", "STK39"], "genes": ["SLC12A5", "SLC12A2", "SLC12A4", "SLC12A6", "SLC12A7", "WNK1", "WNK2", "WNK3", "WNK4", "STK39", "OXSR1", "CLCN2", "CLCN3"]},
    "E05": {"family": "E_Glutamate_Excitability", "origin": "091L", "name": "GABA-associated organisation", "anchors": ["GAD1", "GAD2", "SLC32A1", "GABRA1"], "genes": ["GAD1", "GAD2", "SLC32A1", "SLC6A1", "SLC6A11", "GABRA1", "GABRA2", "GABRA5", "GABRB1", "GABRB2", "GABRB3", "GABRG2", "GPHN", "ARHGEF9"]},
    "E06": {"family": "E_Glutamate_Excitability", "origin": "091L", "name": "Membrane excitability", "anchors": ["KCNQ2", "KCNQ3", "SCN8A", "CACNA1G"], "genes": ["KCNQ2", "KCNQ3", "KCNQ5", "SCN1A", "SCN2A", "SCN8A", "CACNA1G", "CACNA1H", "CACNA1I", "HCN1", "HCN2", "KCNA1", "KCNA2", "ANK3"]},
    # Family F — Bioenergetics, NAD & Mitochondrial Maintenance
    "F01": {"family": "F_Bioenergetics_NAD", "origin": "091L", "name": "NAD salvage", "anchors": ["NAMPT", "NMNAT1", "NMNAT2"], "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NAPRT", "NADSYN1", "NMRK1", "NMRK2", "QPRT", "IDO1", "KMO", "KYNU"]},
    "F02": {"family": "F_Bioenergetics_NAD", "origin": "091L", "name": "NAD consumption", "anchors": ["CD38", "PARP1", "SIRT1", "SIRT3"], "genes": ["CD38", "BST1", "SARM1", "PARP1", "PARP2", "PARP9", "PARP14", "SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"]},
    "F03": {"family": "F_Bioenergetics_NAD", "origin": "091L", "name": "Antioxidant defence", "anchors": ["SOD2", "GPX4", "GSR", "TXNRD2"], "genes": ["SOD1", "SOD2", "SOD3", "CAT", "GPX1", "GPX4", "GSR", "GCLC", "GCLM", "GSS", "TXN", "TXN2", "TXNRD1", "TXNRD2", "PRDX1", "PRDX3", "IDH2", "NFE2L2"]},
    "F04": {"family": "F_Bioenergetics_NAD", "origin": "091L", "name": "Mitochondrial dynamics", "anchors": ["MFN1", "MFN2", "OPA1", "DNM1L"], "genes": ["MFN1", "MFN2", "OPA1", "DNM1L", "FIS1", "MFF", "MIEF1", "MIEF2", "OMA1", "YME1L1", "RHOT1", "RHOT2", "TRAK1", "TRAK2"]},
    "F05": {"family": "F_Bioenergetics_NAD", "origin": "091L", "name": "Mitochondrial quality control", "anchors": ["PINK1", "PRKN", "BNIP3"], "genes": ["PINK1", "PRKN", "BNIP3", "BNIP3L", "FUNDC1", "OPTN", "CALCOCO2", "SQSTM1", "TBK1", "LONP1", "CLPP", "HSPA9", "HSPD1", "PPARGC1A", "NRF1"]},
    "F06": {"family": "F_Bioenergetics_NAD", "origin": "091L", "name": "Metabolic substrate transport", "anchors": ["SLC25A3", "SLC16A1", "SLC16A7"], "genes": ["SLC25A3", "SLC25A4", "SLC25A5", "SLC25A6", "SLC25A12", "SLC25A13", "SLC25A22", "SLC16A1", "SLC16A3", "SLC16A7", "MPC1", "MPC2", "SLC2A1", "SLC2A3"]},
    # Family G — Polyamines, Proteostasis & Genome Maintenance
    "G01": {"family": "G_Proteostasis_Genome", "origin": "091L", "name": "Polyamine synthesis", "anchors": ["ODC1", "SRM", "SMS", "AMD1"], "genes": ["ODC1", "SRM", "SMS", "AMD1", "AZIN1", "OAZ1", "OAZ2", "SAT1", "SMOX", "PAOX", "ARG1", "ARG2", "AGMAT"]},
    "G02": {"family": "G_Proteostasis_Genome", "origin": "091L", "name": "Hypusination", "anchors": ["EIF5A", "DHPS", "DOHH"], "genes": ["EIF5A", "EIF5A2", "DHPS", "DOHH", "EIF5", "EIF5B", "EEF2", "RPL10A", "RPS6", "EIF4A1"]},
    "G03": {"family": "G_Proteostasis_Genome", "origin": "091L", "name": "Chaperonin coordination", "anchors": ["TCP1", "CCT2", "CCT3", "CCT4"], "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8", "PFDN1", "PFDN2", "PFDN4", "PFDN5", "PFDN6", "HSPA8", "HSP90AA1"]},
    "G04": {"family": "G_Proteostasis_Genome", "origin": "091L", "name": "Autophagy", "anchors": ["BECN1", "ATG5", "ATG7", "MAP1LC3B"], "genes": ["BECN1", "ATG3", "ATG5", "ATG7", "ATG12", "ATG14", "ATG16L1", "ULK1", "ULK2", "MAP1LC3A", "MAP1LC3B", "GABARAP", "GABARAPL1", "TFEB", "LAMP1", "LAMP2"]},
    "G05": {"family": "G_Proteostasis_Genome", "origin": "091L", "name": "DNA repair", "anchors": ["OGG1", "APEX1", "XRCC1", "RAD51"], "genes": ["OGG1", "APEX1", "XRCC1", "LIG3", "XPA", "ERCC1", "ERCC2", "ERCC6", "ATM", "ATR", "CHEK1", "CHEK2", "BRCA1", "BRCA2", "RAD51", "WRN", "BLM", "RECQL4"]},
    "G06": {"family": "G_Proteostasis_Genome", "origin": "091L", "name": "Telomere maintenance", "anchors": ["TERF1", "TERF2", "POT1", "TINF2"], "genes": ["TERF1", "TERF2", "TERF2IP", "POT1", "TINF2", "ACD", "TERT", "DKC1", "NHP2", "NOP10", "GAR1", "RTEL1", "CTC1", "STN1", "TEN1"]},
    # Family H — Glia, Neurovascular, Immune & Circadian
    "H01": {"family": "H_Glia_Neuroimmune_Clock", "origin": "091L", "name": "Astrocyte support", "anchors": ["AQP4", "ALDH1L1", "S100B"], "genes": ["AQP4", "ALDH1L1", "S100B", "GFAP", "SOX9", "NDRG2", "ALDOC", "CLU", "APOE", "SPARCL1", "FABP7", "HEPACAM", "MLC1"]},
    "H02": {"family": "H_Glia_Neuroimmune_Clock", "origin": "091L", "name": "OPC identity", "anchors": ["PDGFRA", "CSPG4", "OLIG2"], "genes": ["PDGFRA", "CSPG4", "OLIG1", "OLIG2", "SOX10", "GPR17", "VCAN", "PCDH15", "LHFPL3", "NKX2-2", "BCAN", "MYRF"]},
    "H03": {"family": "H_Glia_Neuroimmune_Clock", "origin": "091L", "name": "Myelin maintenance", "anchors": ["MBP", "MAG", "PLP1", "MOG"], "genes": ["MBP", "MAG", "PLP1", "MOG", "MOBP", "CNP", "CLDN11", "ERMN", "OPALIN", "FA2H", "UGT8", "MAL", "FTH1", "FTL", "TFRC"]},
    "H04": {"family": "H_Glia_Neuroimmune_Clock", "origin": "091L", "name": "Neurovascular integrity", "anchors": ["CLDN5", "PECAM1", "OCLN", "VWF"], "genes": ["CLDN5", "PECAM1", "OCLN", "TJP1", "VWF", "KDR", "FLT1", "CDH5", "ERG", "PDGFRB", "RGS5", "NOTCH3", "ABCB1", "MFSD2A"]},
    "H05": {"family": "H_Glia_Neuroimmune_Clock", "origin": "091L", "name": "Immune communication", "anchors": ["CD40", "CD40LG", "EGFR", "AREG"], "genes": ["CD40", "CD40LG", "EGFR", "AREG", "EREG", "HBEGF", "NR2F2", "CSF1", "CSF1R", "CCL2", "CCR2", "CX3CL1", "CX3CR1", "IL6", "IL1B", "TNF"]},
    "H06": {"family": "H_Glia_Neuroimmune_Clock", "origin": "091L", "name": "Circadian regulation", "anchors": ["CLOCK", "ARNTL", "PER1", "PER2", "CRY1"], "genes": ["CLOCK", "ARNTL", "NPAS2", "PER1", "PER2", "PER3", "CRY1", "CRY2", "NR1D1", "NR1D2", "RORA", "DBP", "TEF", "HLF", "BHLHE40", "BHLHE41"]},
}

FROZEN_48_MODULES: dict[str, dict[str, Any]] = {**IMMUTABLE_091J_24_MODULES, **NEW_091L_24_MODULES}

CANDIDATE_15_LOCI_091L: list[str] = [
    "ERBB4", "PLEKHG3", "SPATA13", "TNR", "TENM2",
    "KCNQ2", "GCH1", "CD40", "MAPK3", "SLC12A5",
    "SLC1A2", "SLC38A3", "CACNA1C", "NTRK2", "GRIN2A",
]

# 48 Preregistered Claims L-H01..L-H48 (Section 5 of Suite 091L v1.0)
PREREGISTERED_48_CLAIMS_091L: list[dict[str, str]] = [
    {"claim_id": "L-H01", "study": "091LvA", "hypothesis": "Psilocybin-associated transcriptional responses differ between early and delayed phases"},
    {"claim_id": "L-H02", "study": "091LvA", "hypothesis": "These temporal differences are cell-type-specific after animal-level inference"},
    {"claim_id": "L-H03", "study": "091LvB", "hypothesis": "Psilocybin and ketamine share a delayed neuronal plasticity-associated transcriptional component"},
    {"claim_id": "L-H04", "study": "091LvB", "hypothesis": "Compound-specific components remain after accounting for general activity and stress signatures"},
    {"claim_id": "L-H05", "study": "091LvC", "hypothesis": "The reported mitochondrial and actin-associated module responses are reproducible using the original human RNA-seq data"},
    {"claim_id": "L-H06", "study": "091LvC", "hypothesis": "Transcriptomic responses are directionally compatible with independently measured cellular phenotypes"},
    {"claim_id": "L-H07", "study": "091LvD", "hypothesis": "Delayed synaptic transcriptional responses covary with mitochondrial energy-maintenance signatures"},
    {"claim_id": "L-H08", "study": "091LvD", "hypothesis": "A plasticity-specific component remains after mitochondrial adjustment"},
    {"claim_id": "L-H09", "study": "091LvE", "hypothesis": "NAD biosynthesis and NAD-consuming transcriptional programmes show different temporal responses"},
    {"claim_id": "L-H10", "study": "091LvE", "hypothesis": "Redox-associated responses differ between neurons and glial populations"},
    {"claim_id": "L-H11", "study": "091LvF", "hypothesis": "Psychedelic-associated neuronal transcription includes coordinated polyamine and translation-maintenance responses"},
    {"claim_id": "L-H12", "study": "091LvF", "hypothesis": "These associations are distinguishable from general senescence and cellular stress"},
    {"claim_id": "L-H13", "study": "091LvG", "hypothesis": "Delayed neuronal plasticity-associated transcription is accompanied by changes in astrocytic glutamate-homeostasis programmes"},
    {"claim_id": "L-H14", "study": "091LvG", "hypothesis": "These associations exceed those expected from generic astrocytic identity or changing cell proportions"},
    {"claim_id": "L-H15", "study": "091LvH", "hypothesis": "Chloride-regulation programmes respond differently across excitatory and inhibitory neuronal populations"},
    {"claim_id": "L-H16", "study": "091LvH", "hypothesis": "These differences remain after neuronal identity and general activity adjustment"},
    {"claim_id": "L-H17", "study": "091LvI", "hypothesis": "Plasticity-associated modules and astrocytic support modules exhibit nonrandom spatial co-localisation"},
    {"claim_id": "L-H18", "study": "091LvI", "hypothesis": "Spatial associations recur across independent human donors and anatomical sections"},
    {"claim_id": "L-H19", "study": "091LvJ", "hypothesis": "Delayed treatment-associated responses differ between oligodendrocyte precursor cells and mature oligodendrocytes"},
    {"claim_id": "L-H20", "study": "091LvJ", "hypothesis": "OPC-associated transcription is linked to redox and mitochondrial programmes independently of lineage composition"},
    {"claim_id": "L-H21", "study": "091LvK", "hypothesis": "A proportion of apparent psychedelic-associated transcription is attributable to general sensory or immediate-early responses"},
    {"claim_id": "L-H22", "study": "091LvK", "hypothesis": "A delayed component remains after accounting for these alternative signatures"},
    {"claim_id": "L-H23", "study": "091LvL", "hypothesis": "Treatment-associated chromatin responses differ by sex"},
    {"claim_id": "L-H24", "study": "091LvL", "hypothesis": "Prior opioid exposure modifies treatment-associated chromatin responses"},
    {"claim_id": "L-H25", "study": "091LvM", "hypothesis": "Treatment-associated splice variation occurs independently of total gene expression"},
    {"claim_id": "L-H26", "study": "091LvM", "hypothesis": "Splicing-associated responses differ across genetically defined neuronal populations"},
    {"claim_id": "L-H27", "study": "091LvN", "hypothesis": "Some chromatin-associated differences persist after corresponding RNA effects become small"},
    {"claim_id": "L-H28", "study": "091LvN", "hypothesis": "The association remains above matched regulatory-region controls"},
    {"claim_id": "L-H29", "study": "091LvO", "hypothesis": "Human and mouse monocytes exhibit partially conserved treatment-associated immune transcription"},
    {"claim_id": "L-H30", "study": "091LvO", "hypothesis": "Stress-associated astrocytic transcription is compatible with independently observed peripheral immune changes"},
    {"claim_id": "L-H31", "study": "091LvP", "hypothesis": "CD40-associated expression has a distinguishable neurovascular and immune compartment distribution"},
    {"claim_id": "L-H32", "study": "091LvP", "hypothesis": "Endothelial-associated transcriptional responses are dependent on injury context"},
    {"claim_id": "L-H33", "study": "091LvQ", "hypothesis": "Prespecified treatment-associated transcriptional signatures are inversely associated with independently estimated human brain-ageing signatures"},
    {"claim_id": "L-H34", "study": "091LvQ", "hypothesis": "Any inverse association persists after mitochondrial, cellular-composition and general neuronal-expression controls"},
    {"claim_id": "L-H35", "study": "091LvR", "hypothesis": "Genome-maintenance transcriptional programmes show context-specific treatment associations"},
    {"claim_id": "L-H36", "study": "091LvR", "hypothesis": "Any subtelomeric expression enrichment survives chromosome-aware and expression-matched permutations"},
    {"claim_id": "L-H37", "study": "091LvS", "hypothesis": "Plasticity and maintenance modules exhibit psychiatric genetic enrichment beyond matched gene properties"},
    {"claim_id": "L-H38", "study": "091LvS", "hypothesis": "The enrichment remains after driver-gene and extended-LD-region removal"},
    {"claim_id": "L-H39", "study": "091LvT", "hypothesis": "Some nominated psychiatric genetic signals are compatible with shared brain regulatory signals"},
    {"claim_id": "L-H40", "study": "091LvT", "hypothesis": "Gene-expression and splicing associations identify distinguishable regulatory mechanisms"},
    {"claim_id": "L-H41", "study": "091LvU", "hypothesis": "Plasticity-maintenance modules show unusual evolutionary retention relative to matched neuronal genes"},
    {"claim_id": "L-H42", "study": "091LvU", "hypothesis": "Cross-species expression conservation, where measurable, is associated with longevity beyond body-size and phylogenetic effects"},
    {"claim_id": "L-H43", "study": "091LvV", "hypothesis": "Some proposed molecular responses are shared with conventional antidepressant-associated transcription"},
    {"claim_id": "L-H44", "study": "091LvV", "hypothesis": "A smaller set of responses remains distinguishable from broader pharmacological perturbation backgrounds"},
    {"claim_id": "L-H45", "study": "091LvW", "hypothesis": "Prespecified context-aware molecular associations replicate in genuinely independent datasets"},
    {"claim_id": "L-H46", "study": "091LvW", "hypothesis": "Replication remains after matched controls, driver removal and sensitivity analyses"},
    {"claim_id": "L-H47", "study": "091LvX", "hypothesis": "A context-specific molecular model explains independent response patterns better than a universal plasticity-only model"},
    {"claim_id": "L-H48", "study": "091LvX", "hypothesis": "The principal conclusions remain defensible after systematic evidence downgrading"},
]

# 36 Forensic Audits W01..W36 (Section 11 of Suite 091L v1.0)
FORENSIC_AUDITS_36: list[dict[str, str]] = [
    {"audit_id": "W01", "purpose": "Dataset accession identity"},
    {"audit_id": "W02", "purpose": "Organism and genome assembly"},
    {"audit_id": "W03", "purpose": "Gene symbols and aliases"},
    {"audit_id": "W04", "purpose": "Treatment polarity"},
    {"audit_id": "W05", "purpose": "Technical replicate detection"},
    {"audit_id": "W06", "purpose": "Biological donor or animal identity"},
    {"audit_id": "W07", "purpose": "Repeated-region dependence"},
    {"audit_id": "W08", "purpose": "Sex and age composition"},
    {"audit_id": "W09", "purpose": "Acute versus delayed exposure"},
    {"audit_id": "W10", "purpose": "Immediate-early gene confounding"},
    {"audit_id": "W11", "purpose": "Glucocorticoid response"},
    {"audit_id": "W12", "purpose": "OXPHOS residualization validity"},
    {"audit_id": "W13", "purpose": "Cellular composition"},
    {"audit_id": "W14", "purpose": "Gene-property matching"},
    {"audit_id": "W15", "purpose": "Regulatory-window sensitivity"},
    {"audit_id": "W16", "purpose": "Ortholog completeness"},
    {"audit_id": "W17", "purpose": "Leave-one-gene-out"},
    {"audit_id": "W18", "purpose": "Leave-one-locus-out"},
    {"audit_id": "W19", "purpose": "Dense-LD exclusion"},
    {"audit_id": "W20", "purpose": "Colocalization prior sensitivity"},
    {"audit_id": "W21", "purpose": "Prediction leakage"},
    {"audit_id": "W22", "purpose": "Compound identity"},
    {"audit_id": "W23", "purpose": "Molecular versus clinical evidence"},
    {"audit_id": "W24", "purpose": "Data provenance"},
    {"audit_id": "W25", "purpose": "Public file retrieval and content validation"},
    {"audit_id": "W26", "purpose": "Correct RNA-seq matrix provenance"},
    {"audit_id": "W27", "purpose": "Cohort and publication overlap"},
    {"audit_id": "W28", "purpose": "Gene-set overlap and circularity"},
    {"audit_id": "W29", "purpose": "Alternative gene-set statistic"},
    {"audit_id": "W30", "purpose": "Shared-control covariance"},
    {"audit_id": "W31", "purpose": "Circadian and sensory confounding"},
    {"audit_id": "W32", "purpose": "Sequencing-platform and batch confounding"},
    {"audit_id": "W33", "purpose": "Residualization overlap and rank checks"},
    {"audit_id": "W34", "purpose": "Independent biological replication"},
    {"audit_id": "W35", "purpose": "Verify prespecified analysis against executed analysis"},
    {"audit_id": "W36", "purpose": "Final manifest and execution-witness reconciliation"},
]

VALID_FINAL_CLASSIFICATIONS_091L = frozenset({
    # 091J retained vocabulary
    "SUPPORTED_REPLICATED", "SUPPORTED_SINGLE_COHORT", "SUPPORTED_CONTEXT_SPECIFIC",
    "SUPPORTED_HUMAN_IN_VITRO", "DIRECTIONAL_CONFLICT", "PRIOR_SENSITIVE",
    "DRIVER_DEPENDENT", "DENSE_LD_SENSITIVE", "COMPOSITION_SENSITIVE",
    "METABOLICALLY_CONFOUNDED", "PROXY_ONLY", "EQUIVALENCE_SUPPORTED",
    "NOT_SUPPORTED", "UNDERPOWERED", "NOT_IDENTIFIABLE", "bot_MISS",
    # 091L extended vocabulary (Section 10.2)
    "SUPPORTED_INDEPENDENT_REPLICATION", "SUPPORTED_TEMPORAL_SPECIFIC",
    "SUPPORTED_CELL_TYPE_SPECIFIC", "SUPPORTED_CROSS_CONTEXT",
    "SUPPORTED_COMPUTATIONAL_REPRODUCTION", "GENERAL_ACTIVITY_ASSOCIATED",
    "METABOLIC_CONFOUNDING_SENSITIVE", "CELL_COMPOSITION_SENSITIVE",
    "GENE_PROPERTY_MATCHING_SENSITIVE", "SENSORY_CONTEXT_SENSITIVE",
    "SHARED_CONTROL_DEPENDENCE", "NON_IDENTIFIABLE",
})

PUBLIC_DATASET_REGISTRY_091L: list[dict[str, str]] = [
    {"id": "L01", "accession": "PRJNA1204073_Zenodo19666128", "pillar": "I", "tier": "Tier2_3_Colab", "url": "https://zenodo.org/api/records/19666128", "context": "Liao et al. 322,232 nuclei mouse dmFC psilocybin/ketamine 1-72h"},
    {"id": "L02", "accession": "Schmidt_et_al_2025_GitHub", "pillar": "I", "tier": "Tier1_VM", "url": "https://api.github.com/repos/ahoffrichter/Schmidt_et_al_2025/contents", "context": "Human iPSC cortical neurons psilocin RNA-seq & scripts"},
    {"id": "L03", "accession": "Dryad_xsj3tx9w3", "pillar": "I", "tier": "Tier1_VM", "url": "https://datadryad.org/api/v2/datasets/doi%3A10.5061%2Fdryad.xsj3tx9w3", "context": "Schmidt et al. phenotypic/electrophysiological measurements"},
    {"id": "L04", "accession": "Zenodo_22849800", "pillar": "I", "tier": "Tier1_VM", "url": "https://zenodo.org/api/records/22849800", "context": "Independent computational reanalysis of Schmidt et al."},
    {"id": "L05", "accession": "GSE283929", "pillar": "I", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283929/suppl/", "context": "Female mouse mPFC scRNA-seq (39,435 cells, 9 mice)"},
    {"id": "L06", "accession": "GSE246451", "pillar": "I", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246451/soft/GSE246451_family.soft.gz", "context": "Mouse OFC snRNA-seq (2 GSMs descriptive)"},
    {"id": "L07", "accession": "GSE286904", "pillar": "II", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE286nnn/GSE286904/suppl/", "context": "Persistent neuronal RiboTag RNA (118 samples, 3 Cre lines)"},
    {"id": "L08", "accession": "GSE285605", "pillar": "IV", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE285nnn/GSE285605/suppl/GSE285605_countsMatrix.tsv.gz", "context": "2x2 Psilocybin x Light sensory context"},
    {"id": "L09", "accession": "GSE284065", "pillar": "IV", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284065/suppl/", "context": "Five rat brain regions psilocybin (24 male Wistar rats)"},
    {"id": "L10", "accession": "GSE235175", "pillar": "VI", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235175/suppl/", "context": "Psilocybin/ketanserin rat PFC"},
    {"id": "L11", "accession": "GSE179379", "pillar": "I", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE179nnn/GSE179379/suppl/GSE179379_Raw_gene_counts_matrix.txt.gz", "context": "Chronic LSD rat mPFC"},
    {"id": "L12", "accession": "GSE326966", "pillar": "V", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326966/suppl/GSE326966_salmon.merged.gene_counts.tsv.gz", "context": "LSD x Amyloid-beta cortical transcriptomics"},
    {"id": "L13", "accession": "GSE194289", "pillar": "VI", "tier": "Tier2_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194289/suppl/", "context": "Fluoxetine 27 rat brain regions comparator"},
    {"id": "L14", "accession": "GSE161626", "pillar": "IV", "tier": "Tier4_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161626/soft/GSE161626_family.soft.gz", "context": "Mouse DOI H3K27ac ChIP + RNA (84 GSMs)"},
    {"id": "L15", "accession": "GSE281878", "pillar": "IV", "tier": "Tier4_Colab", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281878/soft/GSE281878_family.soft.gz", "context": "Sex x Region x Opioid H3K27ac (90 GSMs, 22.9 GB RAW)"},
    {"id": "L16", "accession": "GSE262982", "pillar": "IV", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262982/suppl/", "context": "Human monocyte psilocybin/psychedelic RNA-seq"},
    {"id": "L17", "accession": "GSE262983", "pillar": "IV", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262983/suppl/GSE262983_raw_counts_MouseMonocyteRNAseq.txt.gz", "context": "Mouse chronic stress monocyte RNA-seq"},
    {"id": "L18", "accession": "GSE262979", "pillar": "III", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE262nnn/GSE262979/soft/GSE262979_family.soft.gz", "context": "Stress-associated astrocyte scRNA-seq (SuperSeries GSE262989)"},
    {"id": "L19", "accession": "GSE287518", "pillar": "IV", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE287nnn/GSE287518/suppl/GSE287518_raw_allsamples.xlsx", "context": "Rat endothelial injury-response RNA-seq"},
    {"id": "L20", "accession": "GSE71620", "pillar": "V", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE71nnn/GSE71620/suppl/GSE71620_Phenotype_GEO.txt.gz", "context": "Human PFC ageing & circadian expression"},
    {"id": "L21", "accession": "GSE1572", "pillar": "V", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE1nnn/GSE1572/matrix/GSE1572_series_matrix.txt.gz", "context": "Human frontal cortex ageing (ages 26-106)"},
    {"id": "L22", "accession": "GSE53890", "pillar": "V", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE53nnn/GSE53890/matrix/GSE53890_series_matrix.txt.gz", "context": "Human frontal cortex ageing (ages 24-106)"},
    {"id": "L23", "accession": "GSE113957", "pillar": "II", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE113nnn/GSE113957/suppl/", "context": "Human fibroblast ageing specificity control"},
    {"id": "L24", "accession": "GSE268487", "pillar": "II", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268487/suppl/", "context": "Senescence vs quiescence transcriptomics"},
    {"id": "L25", "accession": "GTEx_v10_median_TPM", "pillar": "III", "tier": "Tier1_VM", "url": "https://storage.googleapis.com/adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RNASeQCv2.4.2_gene_median_tpm.gct.gz", "context": "GTEx v10 54-tissue / 13-brain-region median TPM"},
    {"id": "L26", "accession": "MitoCarta_3_0", "pillar": "II", "tier": "Tier1_VM", "url": "https://personal.broadinstitute.org/scalvo/MitoCarta3.0/Human.MitoPathways3.0.gmx", "context": "Broad MitoPathways 3.0 (149 mitochondrial pathways)"},
    {"id": "L27", "accession": "eQTL_Catalogue_R8_meta", "pillar": "V", "tier": "Tier1_VM", "url": "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/dataset_metadata_r8.tsv", "context": "eQTL Catalogue R8 metadata (1,210 datasets)"},
    {"id": "L28", "accession": "UCSC_hg38_chrom_sizes", "pillar": "V", "tier": "Tier1_VM", "url": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes", "context": "GRCh38 chromosome lengths for subtelomeric bands"},
    {"id": "L29", "accession": "NCBI_gene_orthologs", "pillar": "V", "tier": "Tier1_VM", "url": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_orthologs.gz", "context": "NCBI vertebrate ortholog groups"},
    {"id": "L30", "accession": "AnAge_longevity", "pillar": "V", "tier": "Tier1_VM", "url": "https://genomics.senescence.info/species/dataset.zip", "context": "AnAge species lifespan and body mass"},
]
