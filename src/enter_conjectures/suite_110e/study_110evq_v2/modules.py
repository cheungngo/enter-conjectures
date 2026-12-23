"""Frozen ALS01-ALS20 modules, CGR (cgr-v2.grok.me) Synapse Ledger modules, cell controls, and 35 priority targets."""

from __future__ import annotations

from typing import Any, Dict, List

# 20 Frozen ALS Modules from Programme EC-2026 Suite 110E
ALS_MODULES: Dict[str, Dict[str, Any]] = {
    "ALS01": {"name": "Axonal maintenance", "genes": ["SARM1", "NMNAT2", "MAP3K12", "NEFL", "NEFM", "NEFH", "STMN2"]},
    "ALS02": {"name": "NAD+ metabolism", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "NADSYN1", "NAPRT", "CD38", "PARP1"]},
    "ALS03": {"name": "Sirtuin-associated metabolism", "genes": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"]},
    "ALS04": {"name": "ER-mitochondrial communication", "genes": ["SIGMAR1", "ITPR3", "VDAC1", "HSPA9", "MFN2", "VAPB", "RMDN3"]},
    "ALS05": {"name": "ER stress and protein folding", "genes": ["HSPA5", "XBP1", "ATF6", "EIF2AK3", "DDIT3", "ATF4", "ERN1", "DNAJB9"]},
    "ALS06": {"name": "Astrocyte glutamate recycling", "genes": ["SLC1A2", "SLC1A3", "GLUL", "SLC38A3", "SLC38A5", "AQP4", "ALDH1L1"]},
    "ALS07": {"name": "Glutamatergic signaling", "genes": ["GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "GRM5", "DLG4", "SHANK3"]},
    "ALS08": {"name": "Chloride and inhibitory balance", "genes": ["SLC12A5", "SLC12A2", "WNK1", "STK39", "GABRA1", "GABRB2", "GAD1", "GAD2"]},
    "ALS09": {"name": "TDP-43-associated RNA processing", "genes": ["TARDBP", "STMN2", "UNC13A", "POLDIP3", "KALRN", "RANBP1", "KCNQ2", "ACTL6B"]},
    "ALS10": {"name": "ALS-associated RNA-binding proteins", "genes": ["FUS", "HNRNPA1", "HNRNPA2B1", "MATR3", "TIA1", "TAF15", "EWSR1"]},
    "ALS11": {"name": "Autophagy and proteostasis", "genes": ["TBK1", "OPTN", "SQSTM1", "VCP", "UBQLN2", "BECN1", "MAP1LC3B", "ATG5"]},
    "ALS12": {"name": "Lysosomal trafficking", "genes": ["C9orf72", "SMCR8", "WDR41", "GRN", "LAMP1", "LAMP2", "CTSD", "TFEB"]},
    "ALS13": {"name": "Chaperonin coordination", "genes": ["TCP1", "CCT2", "CCT3", "CCT4", "CCT5", "CCT6A", "CCT7", "CCT8"]},
    "ALS14": {"name": "Glutathione and redox", "genes": ["GCLC", "GCLM", "GSS", "GSR", "GPX4", "SLC7A11", "SOD1", "NFE2L2"]},
    "ALS15": {"name": "Oligodendrocyte maintenance", "genes": ["MBP", "PLP1", "MOG", "MAG", "CNP", "MOBP", "OLIG2"]},
    "ALS16": {"name": "Axonal metabolic support", "genes": ["SLC16A1", "SLC16A7", "LDHA", "LDHB", "SLC25A3", "SLC2A1", "BSG"]},
    "ALS17": {"name": "Microglial state", "genes": ["TREM2", "CX3CR1", "P2RY12", "AIF1", "APOE", "TYROBP", "CD68", "C1QA"]},
    "ALS18": {"name": "Complement and innate immunity", "genes": ["C1QA", "C1QB", "C1QC", "C3", "C4A", "C4B", "OAS1", "OAS2", "OAS3", "RNASEL", "RTCB"]},
    "ALS19": {"name": "Neurovascular signaling", "genes": ["CD40", "CLDN5", "PECAM1", "VWF", "RGS5", "FLT1", "KDR"]},
    "ALS20": {"name": "cAMP and EPAC signaling", "genes": ["RAPGEF3", "RAPGEF4", "RAP1A", "RAP1B", "PRKACA", "PRKACB", "PDE4D", "CREB1"]},
}

# 12 CGR (cgr-v2.grok.me Synapse Ledger) Synaptogenesis, Glial-Redox & Pharmacological Pillar Modules
CGR_MODULES: Dict[str, Dict[str, Any]] = {
    "CGR01": {"name": "01_LTP_Initiation", "genes": ["GRIN1", "GRIN2A", "GRIN2B", "CAMK2A", "CAMK2B", "PRKCA", "GRIA1", "GRIA2", "CREB1", "BDNF"]},
    "CGR02": {"name": "02_TrkB_mTOR_LocalTransl", "genes": ["NTRK2", "MTOR", "RPTOR", "RICTOR", "AKT1", "AKT3", "PIK3CA", "TSC1", "TSC2", "RPS6KB1", "EIF4EBP1", "EEF2"]},
    "CGR03": {"name": "03_Actin_Spine_Remodeling", "genes": ["RHOA", "RAC1", "CDC42", "LIMK1", "CFL1", "ARPC2", "ARPC3", "ACTB", "DBN1", "PAK1"]},
    "CGR04": {"name": "04_Adhesion_PSD_Scaffold", "genes": ["DLG4", "SHANK1", "SHANK2", "SHANK3", "HOMER1", "NLGN1", "NRXN1", "NRXN3", "LRFN5", "SYNGAP1"]},
    "CGR05": {"name": "05_Synaptic_Vesicle_Cycle", "genes": ["SYN1", "SYT1", "SNAP25", "VAMP2", "STX1A", "SYP", "UNC13A", "SV2A", "SLC17A7", "RAB3A"]},
    "CGR06": {"name": "06_Astro_Glutamate_Cycle", "genes": ["GLUL", "SLC1A2", "SLC1A3", "SLC38A3", "SLC38A5", "AQP4", "ALDH1L1", "GLS", "GLS2"]},
    "CGR07": {"name": "07_NAC_Redox_GSH_Core", "genes": ["SLC7A11", "GCLC", "GCLM", "GSS", "GPX4", "GSR", "NFE2L2", "HMOX1", "NQO1", "SOD1", "SOD2"]},
    "CGR08": {"name": "08_Bioenergetic_NMN_NAD", "genes": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3", "SIRT1", "SIRT3", "SIRT5", "PARP1", "CD38", "PPARGC1A"]},
    "CGR09": {"name": "09_CDP_Choline_Kennedy", "genes": ["CHKA", "CHKB", "PCYT1A", "PCYT1B", "CEPT1", "CHPT1", "SLC44A1", "CHAT", "ACHE", "CHRNA7"]},
    "CGR10": {"name": "10_Core_DXM_SIGMAR1_ER", "genes": ["SIGMAR1", "GRIN1", "GRIN2A", "GRIN2B", "SLC6A4", "SLC6A2", "ITPR3", "HSPA5", "VAPB"]},
    "CGR11": {"name": "11_Core_Piracetam_AMPA", "genes": ["GRIA1", "GRIA2", "GRIA3", "GRIA4", "CACNG2", "CACNG8", "SHISA6", "CNIH2"]},
    "CGR12": {"name": "12_cAMP_PDE4_HAT_Axis", "genes": ["PDE4A", "PDE4B", "PDE4D", "ADCY1", "ADCY8", "PRKACA", "PRKACB", "CREB1", "EP300", "CREBBP"]},
}

CELL_CONTROLS: Dict[str, List[str]] = {
    "MOTOR_NEURON": ["CHAT", "MNX1", "ISL1", "SLC18A3", "ACHE", "PRPH"],
    "NEURON_GENERAL": ["RBFOX3", "SNAP25", "SYT1", "STMN1", "TUBB3", "MAP2"],
    "ASTROCYTE": ["GFAP", "S100B", "SOX9", "GJA1", "FGFR3"],
    "MICROGLIA": ["CSF1R", "ITGAM", "PTPRC", "HEXB", "GPR34", "TMEM119"],
    "OLIGODENDROCYTE": ["SOX10", "OPALIN", "ERMN", "KLK6", "CLDN11"],
    "ENDOTHELIAL": ["CDH5", "TIE1", "ENG", "ESAM", "ABCB1"],
}

# Ambient neuronal RNA "soup" marker panel (inspired by 102BvD_Av4 / 102BvD v7.1)
AMBIENT_NEURONAL_SOUP_MARKERS: List[str] = [
    "SYT1", "SNAP25", "NEFL", "NEFM", "STMN2", "RBFOX3", "SYN1", "MAP2",
]

PRIORITY_TARGETS_35: List[str] = [
    "SARM1", "NMNAT2", "NEFL", "NEFM",
    "SIRT5", "SIRT3", "NAMPT", "SLC25A3",
    "SIGMAR1", "ITPR3", "VDAC1",
    "SLC1A2", "SLC1A3", "GLUL", "GRIN1", "SLC12A5",
    "C9orf72", "SOD1", "FUS", "TARDBP",
    "STMN2", "UNC13A", "KALRN",
    "TBK1", "OPTN", "SQSTM1", "VCP",
    "CD40", "TREM2", "CX3CR1", "C4A",
    "RAPGEF3", "MAPK3",
    "MTHFR", "ASAP1",
]

# 15 prespecified driver genes for Leave-One-Driver-Out (LODO) sensitivity (inspired by 110EvZ)
LODO_DRIVERS_15: List[tuple[str, str]] = [
    ("ALS01", "NEFL"),
    ("ALS01", "STMN2"),
    ("ALS06", "SLC1A2"),
    ("ALS06", "GLUL"),
    ("ALS06", "AQP4"),
    ("ALS07", "GRIN1"),
    ("ALS14", "SLC7A11"),
    ("ALS14", "SOD1"),
    ("ALS15", "MBP"),
    ("ALS15", "PLP1"),
    ("ALS17", "TREM2"),
    ("ALS17", "APOE"),
    ("ALS17", "C1QA"),
    ("ALS18", "C3"),
    ("CGR06", "SLC1A2"),
]


def get_all_panel_genes() -> List[str]:
    """Return sorted unique union of all genes across ALS20, CGR12, controls, soup, and 35 targets."""
    genes: set[str] = set(PRIORITY_TARGETS_35) | set(AMBIENT_NEURONAL_SOUP_MARKERS)
    for mod in ALS_MODULES.values():
        genes.update(mod["genes"])
    for mod in CGR_MODULES.values():
        genes.update(mod["genes"])
    for g_list in CELL_CONTROLS.values():
        genes.update(g_list)
    return sorted(genes)

ALL_MODULES = {**ALS_MODULES, **CGR_MODULES}
LODO_15_DRIVERS = LODO_DRIVERS_15
