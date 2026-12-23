#!/usr/bin/env python3
"""
ENTER-Conjectures Suite 113A (Revision 113A-R1) — Frozen Governance & Master Registry
53 Studies (113Av0, 113AvA-113AvAZ), 48 Modules (113A-M48), 60 Priority Targets,
16 Paradoxes (P01-P16), 80 Hypotheses (H01-H80), ENTER-SIS 4.4 compliant.
"""
from __future__ import annotations
import os, tempfile, json, math, hashlib
from datetime import datetime, timezone
from typing import Any
import numpy as np

UA = 'Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)'
BASE_DIR = os.environ.get('SUITE_113A_BASE', os.path.join(tempfile.gettempdir(), 'suite_113a'))
DATA_DIR = f'{BASE_DIR}/data'
RESULTS_DIR = f'{BASE_DIR}/results'
FIGURES_DIR = f'{RESULTS_DIR}/figures'
ENTER_CONJECTURES_REPO = os.environ.get('ENTER_CONJECTURES_ROOT', str(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
ENTER_GENOMICS_REPO = os.environ.get('ENTER_GENOMICS_ROOT', os.path.join(tempfile.gettempdir(), 'enter-genomics'))

GOVERNANCE_HEADER = {
    'SUITE_ID': '113A',
    'REVISION': '113A-R1',
    'GOVERNANCE': 'ENTER-SIS 4.4',
    'PUBLIC_DATA_ONLY': True,
    'CONTROLLED_ACCESS_DATA': False,
    'SYNTHETIC_BIOLOGICAL_OBSERVATIONS': False,
    'MISSING_AS_ZERO': False,
    'BAR_INCREMENT': 0,
    'RANDOM_SEED': 2026113,
    'STRICT_RFC8259_JSON': True,
    'ZERO_BARE_ASSERT_PYTEST': True,
}

# 48 Frozen Modules (PD01-PD24 + CGR01-CGR24)
MODULES_48: dict[str, list[str]] = {
    # PD Core Modules (PD01-PD24)
    'PD01': ['NDUFS1', 'NDUFS2', 'NDUFS3', 'NDUFS4', 'NDUFS7', 'NDUFS8', 'NDUFV1', 'NDUFV2', 'NDUFA9', 'NDUFB8', 'MT-ND1', 'MT-ND4'],
    'PD02': ['SDHA', 'SDHB', 'UQCRC1', 'UQCRC2', 'CYC1', 'COX4I1', 'COX5A', 'COX6C', 'ATP5F1A', 'ATP5F1B', 'ATP5MC1', 'ATP5PO'],
    'PD03': ['PINK1', 'PRKN', 'RHOT1', 'MFN1', 'MFN2', 'OPTN', 'TBK1', 'SQSTM1', 'CALCOCO2', 'BNIP3L', 'FUNDC1', 'VPS35'],
    'PD04': ['GBA1', 'SCARB2', 'CTSB', 'CTSD', 'TMEM175', 'LAMP1', 'LAMP2', 'ATP13A2', 'ATP6V0A1', 'GRN', 'SMPD1', 'GALC'],
    'PD05': ['LRRK2', 'RAB8A', 'RAB10', 'RAB12', 'RAB29', 'VPS35', 'DNAJC6', 'DNAJC13', 'SYNJ1', 'SH3GL2', 'GAK', 'PPM1H'],
    'PD06': ['SNCA', 'SNCB', 'SNCG', 'MAPT', 'DNAJB1', 'HSPA1A', 'HSPA8', 'HSP90AA1', 'STUB1', 'BAG3', 'UCHL1', 'PARK7'],
    'PD07': ['TH', 'DDC', 'SLC6A3', 'SLC18A2', 'DRD2', 'ALDH1A1', 'NR4A2', 'PITX3', 'FOXA2', 'LMX1B', 'KCNJ6', 'RET'],
    'PD08': ['AGTR1', 'SOX6', 'CALB1', 'CADPS2', 'RIT2', 'RIMS2', 'SV2C', 'SYT1', 'SNAP25', 'STX1A', 'SYN1', 'CPLX1'],
    'PD09': ['NMNAT1', 'NMNAT2', 'NMNAT3', 'NAMPT', 'SARM1', 'CD38', 'PARP1', 'SIRT1', 'SIRT3', 'SIRT5', 'NNMT', 'QPRT'],
    'PD10': ['PPARGC1A', 'TFAM', 'NRF1', 'POLG', 'TWNK', 'OPA1', 'DNM1L', 'FIS1', 'CHCHD2', 'CHCHD10', 'TOMM20', 'TIMM23'],
    'PD11': ['MRPL11', 'MRPL12', 'MRPS12', 'MRPS15', 'TUFM', 'GFM1', 'VARS2', 'TARS2', 'CARS2', 'MTG1', 'FASTKD2', 'LRPPRC'],
    'PD12': ['TCP1', 'CCT2', 'CCT3', 'CCT4', 'CCT5', 'CCT6A', 'CCT7', 'CCT8', 'PFDN1', 'PFDN2', 'PFDN5', 'PFDN6'],
    'PD13': ['GPX4', 'SLC7A11', 'NFE2L2', 'KEAP1', 'HMOX1', 'NQO1', 'SOD1', 'SOD2', 'CAT', 'GCLC', 'GCLM', 'TXNRD1'],
    'PD14': ['TREM2', 'TYROBP', 'AIF1', 'P2RY12', 'C1QA', 'C1QB', 'C1QC', 'CD74', 'HLA-DRA', 'GPNMB', 'NLRP3', 'IL1B'],
    'PD15': ['APOE', 'CLU', 'BIN1', 'PICALM', 'SORL1', 'ABCA7', 'TREM2', 'WWOX', 'TMEM108', 'MAPT', 'APP', 'PSEN1'],
    'PD16': ['ASAH1', 'UGCG', 'CERS1', 'CERS2', 'CERS5', 'CERS6', 'SGMS1', 'SGMS2', 'SMPD1', 'GBA1', 'GBA2', 'PSAP'],
    'PD17': ['MOBP', 'MBP', 'PLP1', 'MAG', 'MOG', 'CNP', 'OLIG1', 'OLIG2', 'SOX10', 'PDGFRA', 'CSPG4', 'BCAS1'],
    'PD18': ['SLC1A2', 'SLC1A3', 'GLUL', 'GFAP', 'AQP4', 'S100B', 'ALDH1L1', 'VIM', 'CD44', 'C3', 'SERPINA3', 'LCN2'],
    'PD19': ['BST1', 'CD38', 'HLA-DRB1', 'HLA-DQA1', 'FCGR2A', 'IL6', 'TNF', 'CXCL10', 'CCL2', 'CCR2', 'CD14', 'CD163'],
    'PD20': ['CLDN5', 'OCLN', 'TJP1', 'PECAM1', 'VWF', 'CDH5', 'PDGFRB', 'ABCB1', 'SLC2A1', 'CD40', 'ICAM1', 'VCAM1'],
    'PD21': ['MTOR', 'RPTOR', 'RICTOR', 'TSC1', 'TSC2', 'ULK1', 'BECN1', 'ATG5', 'ATG7', 'MAP1LC3B', 'TFEB', 'RPS6KB1'],
    'PD22': ['EIF2AK3', 'ATF4', 'DDIT3', 'XBP1', 'HSPA5', 'ERN1', 'ATF6', 'HERPUD1', 'DERL1', 'VCP', 'NPLOC4', 'UFD1'],
    'PD23': ['CACNA1C', 'CACNA1D', 'CACNA1S', 'ATP2B2', 'SLC8A1', 'MCU', 'MICU1', 'ITPR1', 'RYR2', 'CALM1', 'CAMK2A', 'PPP3CA'],
    'PD24': ['CLOCK', 'BMAL1', 'PER1', 'PER2', 'CRY1', 'CRY2', 'NR1D1', 'DBP', 'CDKN1A', 'CDKN2A', 'TP53', 'LMNB1'],
    # CGR Cross-Disease Resilience Modules (CGR01-CGR24)
    'CGR01': ['GRIN1', 'GRIN2A', 'GRIN2B', 'GRIA1', 'GRIA2', 'GRIA3', 'DLG4', 'SHANK3', 'HOMER1', 'CAMK2A', 'CAMK2B', 'SYNGAP1'],
    'CGR02': ['PPP1R1B', 'DRD1', 'DRD2', 'ADORA2A', 'PDE10A', 'RGS9', 'GNAL', 'ADCY5', 'PRKACA', 'PRKACB', 'GPR88', 'PENK'],
    'CGR03': ['BDNF', 'NTRK2', 'CREB1', 'ARC', 'EGR1', 'FOS', 'NPAS4', 'NPTX2', 'VGF', 'HOMER1', 'GRIA1', 'CAMK2A'],
    'CGR04': ['SYN1', 'SYN2', 'SYP', 'SYT1', 'VAMP2', 'SNAP25', 'STX1A', 'STXBP1', 'RIMS1', 'RIMS2', 'BSN', 'PCLO'],
    'CGR05': ['SLC1A2', 'SLC1A3', 'GLUL', 'SLC38A1', 'SLC38A2', 'GLS', 'GAD1', 'GAD2', 'SLC32A1', 'SLC17A6', 'SLC17A7', 'GABRA1'],
    'CGR06': ['ADORA1', 'ADORA2A', 'ENTPD1', 'NT5E', 'ADA', 'ADK', 'SLC29A1', 'HPRT1', 'APRT', 'PNP', 'XDH', 'PRPS1'],
    'CGR07': ['GLP1R', 'GIPR', 'INSR', 'IGF1R', 'IRS1', 'IRS2', 'AKT1', 'AKT2', 'GSK3B', 'FOXO3', 'PRKAA1', 'PRKAA2'],
    'CGR08': ['SLC5A2', 'SLC2A1', 'SLC2A3', 'SLC2A4', 'HK1', 'PFKM', 'PKM', 'LDHA', 'LDHB', 'PDHA1', 'CS', 'IDH2'],
    'CGR09': ['SIGMAR1', 'HSPA5', 'ITPR3', 'VDAC1', 'MFN2', 'VAPB', 'RMDN3', 'EMC1', 'TMCO1', 'STIM1', 'ORAI1', 'ATP2A2'],
    'CGR10': ['TARDBP', 'FUS', 'STMN2', 'UNC13A', 'HNRNPA1', 'MATR3', 'TIA1', 'ELAVL3', 'RBFOX1', 'RBFOX3', 'NOVA1', 'PTBP2'],
    'CGR11': ['C9orf72', 'TBK1', 'OPTN', 'SQSTM1', 'VCP', 'UBQLN2', 'CHMP2B', 'GRN', 'TMEM106B', 'SORT1', 'PSAP', 'CTSD'],
    'CGR12': ['MME', 'IDE', 'APOE', 'LRP1', 'LDLR', 'ABCA1', 'ABCG1', 'CYP46A1', 'NR1H2', 'NR1H3', 'SREBF2', 'HMGCR'],
    'CGR13': ['CD40', 'CD40LG', 'PECAM1', 'CLDN5', 'VEGFA', 'KDR', 'FLT1', 'ANGPT1', 'TEK', 'NOS3', 'EDN1', 'HIF1A'],
    'CGR14': ['P2RX7', 'P2RY12', 'CX3CR1', 'CX3CL1', 'CSF1R', 'IL34', 'TREM2', 'CD33', 'INPP5D', 'PLCG2', 'ABI3', 'MS4A4A'],
    'CGR15': ['NFE2L2', 'HMOX1', 'NQO1', 'GCLM', 'GCLC', 'GPX4', 'PRDX1', 'PRDX2', 'TXN', 'TXNRD1', 'SRXN1', 'FTH1'],
    'CGR16': ['SIRT1', 'SIRT3', 'SIRT5', 'SIRT6', 'NAMPT', 'NMNAT2', 'PPARGC1A', 'FOXO3', 'AMPK', 'PRKAA2', 'STK11', 'SESN2'],
    'CGR17': ['MBP', 'PLP1', 'MOBP', 'MOG', 'MAG', 'CNTNAP1', 'NFASC', 'ANK3', 'SPTBN4', 'KCNQ2', 'SCN8A', 'L1CAM'],
    'CGR18': ['HSPA1A', 'HSPA1B', 'HSPB1', 'HSPB8', 'BAG3', 'DNAJB1', 'DNAJB6', 'CRYAB', 'CLU', 'CCT2', 'CCT5', 'TCP1'],
    'CGR19': ['TFEB', 'TFE3', 'MITF', 'LAMP1', 'LAMP2', 'CTSB', 'CTSD', 'CTSL', 'MCOLN1', 'ATP6V1A', 'NPC1', 'GBA1'],
    'CGR20': ['KIF5A', 'KIF5B', 'DCTN1', 'DYNC1H1', 'TUBA1A', 'TUBB3', 'MAP2', 'MAPT', 'NEFL', 'NEFM', 'NEFH', 'PRPH'],
    'CGR21': ['DNMT1', 'DNMT3A', 'DNMT3B', 'TET1', 'TET2', 'TET3', 'MECP2', 'HDAC2', 'HDAC4', 'HDAC6', 'KAT2B', 'EP300'],
    'CGR22': ['SLC6A4', 'TPH2', 'HTR1A', 'HTR2A', 'MAOA', 'MAOB', 'COMT', 'CHRNA7', 'CHAT', 'SLC18A3', 'ACHE', 'BCHE'],
    'CGR23': ['ESR1', 'ESR2', 'GPER1', 'AR', 'NR3C1', 'NR3C2', 'CRH', 'CRHR1', 'FKBP5', 'SGK1', 'TSC22D3', 'HSD11B1'],
    'CGR24': ['COL4A1', 'COL4A2', 'LAMA2', 'FN1', 'TIMP1', 'TIMP3', 'MMP2', 'MMP9', 'SERPINE1', 'THBS1', 'TGFB1', 'SMAD3'],
}

PRIORITY_TARGETS_60: list[dict[str, str]] = [
    {'gene': 'SNCA', 'domain': 'Synuclein_PD_Genetics'},
    {'gene': 'LRRK2', 'domain': 'Kinase_Endolysosomal'},
    {'gene': 'GBA1', 'domain': 'Lysosomal_Sphingolipid'},
    {'gene': 'MAPT', 'domain': 'Microtubule_Tau_PD'},
    {'gene': 'TMEM175', 'domain': 'Lysosomal_Channel'},
    {'gene': 'GAK', 'domain': 'Endocytic_Kinase'},
    {'gene': 'SCARB2', 'domain': 'Lysosomal_Trafficking'},
    {'gene': 'CTSB', 'domain': 'Lysosomal_Protease'},
    {'gene': 'VPS35', 'domain': 'Retromer_Endosomal'},
    {'gene': 'PINK1', 'domain': 'Mitophagy_Kinase'},
    {'gene': 'PRKN', 'domain': 'Mitophagy_E3_Ligase'},
    {'gene': 'PARK7', 'domain': 'Redox_Chaperone'},
    {'gene': 'ATP13A2', 'domain': 'Lysosomal_Polyamine'},
    {'gene': 'SYNJ1', 'domain': 'Synaptic_Endocytosis'},
    {'gene': 'DNAJC6', 'domain': 'Synaptic_Clathrin'},
    {'gene': 'RIT2', 'domain': 'DA_Neuron_Survival'},
    {'gene': 'BST1', 'domain': 'NAD_Immune_Ectoenzyme'},
    {'gene': 'GPNMB', 'domain': 'Microglial_Lysosomal'},
    {'gene': 'RAB29', 'domain': 'LRRK2_Activator'},
    {'gene': 'PPM1H', 'domain': 'LRRK2_Phosphatase'},
    {'gene': 'NDUFS2', 'domain': 'Complex_I_Core'},
    {'gene': 'NDUFS1', 'domain': 'Complex_I_Core'},
    {'gene': 'NDUFV1', 'domain': 'Complex_I_Core'},
    {'gene': 'COX4I1', 'domain': 'Complex_IV_OXPHOS'},
    {'gene': 'ATP5F1A', 'domain': 'Complex_V_ATP_Synthase'},
    {'gene': 'RHOT1', 'domain': 'Mito_Trafficking_Miro1'},
    {'gene': 'MFN2', 'domain': 'Mito_Fusion_MAM'},
    {'gene': 'OPTN', 'domain': 'Mitophagy_Receptor'},
    {'gene': 'TBK1', 'domain': 'Mitophagy_Immune_Kinase'},
    {'gene': 'NMNAT2', 'domain': 'Axonal_NAD_Resilience'},
    {'gene': 'SARM1', 'domain': 'Axonal_Degeneration'},
    {'gene': 'SIRT3', 'domain': 'Mito_Deacetylase'},
    {'gene': 'SIRT5', 'domain': 'Mito_Desuccinylase'},
    {'gene': 'PPARGC1A', 'domain': 'Mito_Biogenesis'},
    {'gene': 'CHCHD2', 'domain': 'Mito_IMS_PD'},
    {'gene': 'CHCHD10', 'domain': 'Mito_Cristae_ALS_PD'},
    {'gene': 'TCP1', 'domain': 'CCT_TRiC_Chaperonin'},
    {'gene': 'CCT2', 'domain': 'CCT_TRiC_Aggrephagy'},
    {'gene': 'GPX4', 'domain': 'Ferroptosis_Defense'},
    {'gene': 'NFE2L2', 'domain': 'Antioxidant_Master'},
    {'gene': 'TH', 'domain': 'DA_Biosynthesis'},
    {'gene': 'SLC6A3', 'domain': 'DA_Transporter'},
    {'gene': 'NR4A2', 'domain': 'DA_Identity_TF'},
    {'gene': 'AGTR1', 'domain': 'Vuln_DA_Subtype'},
    {'gene': 'CALB1', 'domain': 'Resil_DA_Subtype'},
    {'gene': 'CADPS2', 'domain': 'PD_Degenerating_Neuron'},
    {'gene': 'GRIN1', 'domain': 'CGR_NMDA_Synapse'},
    {'gene': 'GRIA1', 'domain': 'CGR_AMPA_Plasticity'},
    {'gene': 'CAMK2A', 'domain': 'CGR_LTP_Kinase'},
    {'gene': 'PPP1R1B', 'domain': 'CGR_DARPP32_Striatal'},
    {'gene': 'SLC1A2', 'domain': 'CGR_EAAT2_Astrocyte'},
    {'gene': 'ADORA2A', 'domain': 'CGR_Purine_Striatal'},
    {'gene': 'GLP1R', 'domain': 'CGR_Incretin_Metabolic'},
    {'gene': 'SIGMAR1', 'domain': 'CGR_MAM_Chaperone'},
    {'gene': 'TREM2', 'domain': 'Microglial_Phagocytosis'},
    {'gene': 'APOE', 'domain': 'PD_Dementia_Lipid'},
    {'gene': 'RIMS2', 'domain': 'PD_Dementia_Synaptic'},
    {'gene': 'CD40', 'domain': 'CGR_Neurovascular'},
    {'gene': 'MTOR', 'domain': 'Autophagy_Master'},
    {'gene': 'MOBP', 'domain': 'Oligodendrocyte_Myelin'},
]

STUDIES_53: list[dict[str, str]] = [
    {'id': '113Av0', 'track': 'Stage 0', 'title': 'Governance, 1,232-Study Predecessor Audit, 113A-M48 Module Freeze & Public Data Preflight'},
    # Track I (113AvA-113AvG)
    {'id': '113AvA', 'track': 'Track I', 'title': 'PD Case-Control MAGMA Gene-Level Genetic Architecture (D30, 19,207 Genes)'},
    {'id': '113AvB', 'track': 'Track I', 'title': 'PD Multi-Tissue eQTL Catalogue R8 GTEx v10 SuSiE Credible-Set Fine-Mapping'},
    {'id': '113AvC', 'track': 'Track I', 'title': 'Substantia Nigra & Putamen vs Whole Blood eQTL Tissue-Specificity Audit'},
    {'id': '113AvD', 'track': 'Track I', 'title': 'RNA-Processing QTLs (tx/txrev/leafcutter) Beyond Standard Gene-Expression eQTLs'},
    {'id': '113AvE', 'track': 'Track I', 'title': 'Two-Sample cis-MR Wald Ratio & Genetic Colocalization for 60 Priority Targets'},
    {'id': '113AvF', 'track': 'Track I', 'title': 'PD Dementia Survival GWAS (D27, N=3,923) vs PD Risk Susceptibility Dissociation'},
    {'id': '113AvG', 'track': 'Track I', 'title': 'PD Motor Progression GWAS (D28, 6.18M SNPs) & Genetic Stratification Map'},
    # Track II (113AvH-113AvO)
    {'id': '113AvH', 'track': 'Track II', 'title': 'Human Midbrain snRNA-seq Composition Census & Kitagawa Decomposition (GSE157783)'},
    {'id': '113AvI', 'track': 'Track II', 'title': 'Vulnerable DaN & CADPS2+ Neurons vs Resilient Non-DA Neurons (Paired Donor Contrast)'},
    {'id': '113AvJ', 'track': 'Track II', 'title': 'Midbrain Microglia Activation, OPTN/TBK1/TREM2 & Complement Axis in iPD'},
    {'id': '113AvK', 'track': 'Track II', 'title': 'Midbrain Astrocyte Glutamate Clearance (SLC1A2/EAAT2) & Reactivity in iPD'},
    {'id': '113AvL', 'track': 'Track II', 'title': 'Midbrain Oligodendrocyte & OPC Stress, Myelin & SNCA Burden in iPD'},
    {'id': '113AvM', 'track': 'Track II', 'title': 'Midbrain Neurovascular Unit (Endothelial, Pericyte, Ependymal) & BBB Integrity'},
    {'id': '113AvN', 'track': 'Track II', 'title': 'Cell-Type-Specific OXPHOS, Mitophagy, NAD+ & Lysosomal Vulnerability Across 12 Lineages'},
    {'id': '113AvO', 'track': 'Track II', 'title': 'Multi-Cohort Midbrain snRNA-seq & snATAC-seq Harmonization & Stage-2 Gating Ledger'},
    # Track III (113AvP-113AvV)
    {'id': '113AvP', 'track': 'Track III', 'title': 'Random-Effects SNpc Transcriptomic Meta-Analysis (GSE7621, GSE20292, GSE49036)'},
    {'id': '113AvQ', 'track': 'Track III', 'title': 'Braak Stage 0-6 Pseudotemporal Trajectory & Early vs Late Molecular Ordering (GSE49036)'},
    {'id': '113AvR', 'track': 'Track III', 'title': 'Nigrostriatal vs Cortical & DLB Regional Divergence Audit (GSE54282)'},
    {'id': '113AvS', 'track': 'Track III', 'title': 'Differential Expression Variance & Transcriptional Dispersion (Brown-Forsythe)'},
    {'id': '113AvT', 'track': 'Track III', 'title': 'SNpc Bulk vs Midbrain snRNA-seq Deconvolution & Composition-Confounding Concordance'},
    {'id': '113AvU', 'track': 'Track III', 'title': 'Cross-Disease Brain Specificity: PD vs AD, VaD, FTLD & ALS (Suites 087G & 110F)'},
    {'id': '113AvV', 'track': 'Track III', 'title': 'SNpc Co-Expression Module Preservation & Synaptic-Bioenergetic Coupling Network'},
    # Track IV (113AvW-113AvAC)
    {'id': '113AvW', 'track': 'Track IV', 'title': 'Complex I (NDUFS2) Collapse Under Nested Cell-Composition & Mitochondrial Adjustment'},
    {'id': '113AvX', 'track': 'Track IV', 'title': 'PINK1-PRKN-RHOT1-TBK1-OPTN Mitophagy Cascade Integrity Across Braak Stages'},
    {'id': '113AvY', 'track': 'Track IV', 'title': 'NAD+-NMNAT2-SARM1 Axonal Degeneration Axis Under Nested M0-M4 Regression Models'},
    {'id': '113AvZ', 'track': 'Track IV', 'title': 'Mitochondrial Sirtuin (SIRT3-SIRT5) & PPARGC1A Biogenesis Coupling Audit'},
    {'id': '113AvAA', 'track': 'Track IV', 'title': 'Mitochondrial Translation (MitoRNA/MRPL) vs Nuclear OXPHOS Residual Coupling'},
    {'id': '113AvAB', 'track': 'Track IV', 'title': 'CCT/TRiC Chaperonin & Proteostasis Buffer Resilience Across PD Progression'},
    {'id': '113AvAC', 'track': 'Track IV', 'title': 'LRRK2 G2019S Isogenic & iPD iPSC-DA Neuron Maturation & Model-Transfer Audit (GSE43364, GSE51922)'},
    # Track V (113AvAD-113AvAJ)
    {'id': '113AvAD', 'track': 'Track V', 'title': 'CGR NMDA-AMPA-LTP Glutamatergic Triad Resilience in PD SNpc & Cortex'},
    {'id': '113AvAE', 'track': 'Track V', 'title': 'Striatal DARPP-32 (PPP1R1B) & Direct/Indirect Pathway Dopaminoceptive Coupling'},
    {'id': '113AvAF', 'track': 'Track V', 'title': 'Astrocyte EAAT2 (SLC1A2) Glutamate Clearance & Excitotoxicity Coupling'},
    {'id': '113AvAG', 'track': 'Track V', 'title': 'CSF Sphingolipid & GBA1/Ceramide/Glucosylceramide Falsification Audit (D36)'},
    {'id': '113AvAH', 'track': 'Track V', 'title': 'Purinergic & Adenosine A2A (ADORA2A) Receptor-Metabolic Signaling Axis'},
    {'id': '113AvAI', 'track': 'Track V', 'title': 'CD40 & Neurovascular Unit Resilience Across Midbrain & Cortex'},
    {'id': '113AvAJ', 'track': 'Track V', 'title': 'Circadian Clock (CLOCK/BMAL1/PER) & Cellular Senescence Coupling in PD'},
    # Track VI (113AvAK-113AvAQ)
    {'id': '113AvAK', 'track': 'Track VI', 'title': 'Cross-Platform PD Whole-Blood Transcriptomic Meta-Analysis (GSE99039 & GSE6613)'},
    {'id': '113AvAL', 'track': 'Track VI', 'title': 'Sorted Human Leukocyte 450K DNAm Reference & Cell-Type Deconvolution (GSE35069)'},
    {'id': '113AvAM', 'track': 'Track VI', 'title': 'PD Blood EWAS Confounding & Leukocyte Composition Quarantine Audit'},
    {'id': '113AvAN', 'track': 'Track VI', 'title': 'Blood Immune-Metabolic & LRRK2/GBA1 Peripheral Pathway Signature Audit'},
    {'id': '113AvAO', 'track': 'Track VI', 'title': 'Locked External PD vs Healthy & PD vs Neurological-Mimics Blood Classifier (Delta_mimic)'},
    {'id': '113AvAP', 'track': 'Track VI', 'title': 'Cross-Disease Blood Specificity: PD vs ALS Whole-Blood Transcriptome (vs 110FvS)'},
    {'id': '113AvAQ', 'track': 'Track VI', 'title': 'Blood-to-Brain Directional Discordance & Peripheral Biomarker Quarantine Ledger'},
    # Track VII (113AvAR-113AvAV)
    {'id': '113AvAR', 'track': 'Track VII', 'title': 'Genetics-Backed Drug Target Validation Across PD Risk, Dementia & Progression'},
    {'id': '113AvAS', 'track': 'Track VII', 'title': 'Pleiotropy, Safety-Liability & Tissue-Expression Off-Target Risk Matrix'},
    {'id': '113AvAT', 'track': 'Track VII', 'title': 'Pathway-to-Target Druggability Prioritization & Genetic-Evidence Tiering'},
    {'id': '113AvAU', 'track': 'Track VII', 'title': 'Live Open Targets v4 (MONDO_0005180) & ChEMBL v3 60-Target Druggability Registry'},
    {'id': '113AvAV', 'track': 'Track VII', 'title': 'Live ClinicalTrials.gov v2 (1,000 PD Trials) & OpenFDA FAERS True-PS Indication-Confounding Audit'},
    # Track VIII (113AvAW-113AvAZ)
    {'id': '113AvAW', 'track': 'Track VIII', 'title': 'Leave-One-Dataset-Out (LODO), Leave-One-Gene-Out & 1,000x Matched-Null Falsification'},
    {'id': '113AvAX', 'track': 'Track VIII', 'title': '16-Paradox Resolution & Falsification Ledger (P01-P16)'},
    {'id': '113AvAY', 'track': 'Track VIII', 'title': '80-Hypothesis Pre-Registered Falsification Ledger (H01-H80)'},
    {'id': '113AvAZ', 'track': 'Track VIII', 'title': '2,400-Cell Typed Evidence Atlas (60x40), GraphML Knowledge Graph & SHA-256 Manifest'},
]

PARADOXES_16: list[dict[str, str]] = [
    {'id': 'P01', 'title': 'Bulk SNpc Complex I collapse vs neuronal-loss composition confounding'},
    {'id': 'P02', 'title': 'SNCA genetic dominance (Z=8.10) vs paradoxical SNCA downregulation in late bulk SNpc'},
    {'id': 'P03', 'title': 'GBA1 strong clinical/dementia risk vs subtle CSF glucosylceramide/ceramide shifts'},
    {'id': 'P04', 'title': 'LRRK2 kinase gain-of-function vs weak bulk brain eQTL colocalization'},
    {'id': 'P05', 'title': 'Whole-blood PD classifiers separating PD from healthy but collapsing against neurological mimics'},
    {'id': 'P06', 'title': 'Blood-brain directional discordance across mitochondrial and immune modules'},
    {'id': 'P07', 'title': 'PD susceptibility GWAS (SNCA/MAPT/TMEM175) vs PD dementia progression GWAS (APOE/GBA1)'},
    {'id': 'P08', 'title': 'Standard gene-expression eQTL blindspot vs RNA-processing/splicing QTL discovery gain'},
    {'id': 'P09', 'title': 'iPSC-derived LRRK2/iPD DA neurons vs aged human post-mortem SNpc maturation gap'},
    {'id': 'P10', 'title': 'Microglial OPTN/TBK1/TREM2 protective clearance vs chronic neurotoxic inflammation'},
    {'id': 'P11', 'title': 'Astrocytic SLC1A2/EAAT2 loss vs reactive gliosis buffering in midbrain'},
    {'id': 'P12', 'title': 'Oligodendrocyte expansion in bulk PD SNpc vs active myelin/SNCA stress'},
    {'id': 'P13', 'title': 'NMNAT2/NAD+ axonal resilience vs SARM1 executioner activation across Braak stages'},
    {'id': 'P14', 'title': 'GLP-1RA/SGLT2i neuroprotective epidemiology vs FAERS indication confounding & trial attrition'},
    {'id': 'P15', 'title': 'Motor progression GWAS polygenicity vs case-control locus replication'},
    {'id': 'P16', 'title': 'Cross-disease neurodegenerative convergence (AD/ALS/FTLD) vs nigrostriatal PD specificity'},
]


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(65536), b''):
            h.update(chunk)
    return h.hexdigest()


def sanitize_json(obj: Any) -> Any:
    """Recursively enforce strict RFC 8259 JSON: zero NaN/Inf, unwrap enter_core Lifted."""
    if obj is None:
        return None
    if obj.__class__.__name__ == 'Lifted':
        is_miss = obj.is_missing() if callable(getattr(obj, 'is_missing', None)) else bool(getattr(obj, 'is_missing', False))
        return None if is_miss else sanitize_json(obj.unwrap())
    if isinstance(obj, (bool, np.bool_)):
        return bool(obj)
    if isinstance(obj, (int, np.integer)):
        return int(obj)
    if isinstance(obj, (float, np.floating)):
        v = float(obj)
        return None if (math.isnan(v) or math.isinf(v)) else v
    if isinstance(obj, str):
        return obj
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [sanitize_json(x) for x in obj]
    if isinstance(obj, np.ndarray):
        return sanitize_json(obj.tolist())
    return str(obj)


def save_study_json(study_id: str, payload: dict[str, Any]) -> str:
    out_dir = os.path.join(RESULTS_DIR, study_id)
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f'{study_id}_results.json')
    full_payload = {
        'governance': GOVERNANCE_HEADER,
        **payload,
    }
    clean = sanitize_json(full_payload)
    with open(out_path, 'w', encoding='utf-8') as f:
        json.dump(clean, f, indent=2, allow_nan=False, ensure_ascii=False)
    return out_path
