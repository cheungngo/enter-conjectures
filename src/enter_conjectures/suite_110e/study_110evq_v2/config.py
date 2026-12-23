"""Configuration, 24 eQTL Catalogue R8 datasets, ALS GWAS GCST90027164, and ENTER-SIS 4.4 constants."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

STUDY_ID = "110EvQ"
VERSION = "2.0.0"
SUITE_ID = "110E"
SUITE_REVISION = "110E-R3"
ENTER_SIS = "4.4"
SCHEMA = "ENTER-110E-STUDY/2.0"

GOVERNANCE = {
    "public_data_only": True,
    "synthetic_biological_observations": False,
    "zero_missing_as_zero_imputation": True,
    "strict_rfc8259_json": True,
    "bar_increment": 0,
    "dual_mode_pytest_required": True,
    "release": "eQTL_Catalogue_R8_GTEx_v10_plus_GCST90027164_GRCh38",
    "coloc_claim_ceiling": (
        "CS-scoped ABF colocalization uses 95% SuSiE credible-set variants rather than full 1 Mb dense "
        "sQTL summary statistics; treat PP.H4 as a credible-set-scoped colocalization screen, not a dense-locus proof."
    ),
}

REPO_ROOT = Path(os.environ.get("EC2026_REPO_ROOT", str(Path(__file__).resolve().parents[4])))
DEFAULT_DATA_DIR = Path(os.environ.get("ENTER_110EVQ_DATA_DIR", str(Path(tempfile.gettempdir()) / "data_110evq")))
DEFAULT_ENTER_GENOMICS_ROOT = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(Path(tempfile.gettempdir()) / "enter-genomics")))
DEFAULT_GSE116622_SIG = Path(
    os.environ.get("ENTER_110EVM_SIG_JUNCTIONS", str(Path(tempfile.gettempdir()) / "data_110evm" / "GSE116622_sig.junctions.txt.gz"))
)
RESULTS_DIR = REPO_ROOT / "results" / "110E" / "110EvQ_v2"
FIGURES_DIR = RESULTS_DIR / "figures"

# 15 CNS sQTL / exon / txrev datasets (expanded from 9 in 110E-R2)
CNS_SQTL_QTDS = [
    ("QTD000202", "GTEx_v10", "brain_spinal_cord", "exon", 126, True),
    ("QTD000204", "GTEx_v10", "brain_spinal_cord", "txrev", 126, True),
    ("QTD000205", "GTEx_v10", "brain_spinal_cord", "leafcutter", 126, True),
    ("QTD000172", "GTEx_v10", "brain_cortex", "exon", 205, False),
    ("QTD000174", "GTEx_v10", "brain_cortex", "txrev", 205, False),
    ("QTD000175", "GTEx_v10", "brain_cortex", "leafcutter", 205, True),
    ("QTD000167", "GTEx_v10", "brain_cerebellum", "exon", 209, False),
    ("QTD000169", "GTEx_v10", "brain_cerebellum", "txrev", 209, False),
    ("QTD000170", "GTEx_v10", "brain_cerebellum", "leafcutter", 209, True),
    ("QTD000560", "Young_2019", "microglia_naive", "exon", 104, False),
    ("QTD000562", "Young_2019", "microglia_naive", "txrev", 104, True),
    ("QTD000563", "Young_2019", "microglia_naive", "leafcutter", 104, False),
    ("QTD000055", "BrainSeq", "brain", "leafcutter", 479, True),
    ("QTD000079", "CommonMind", "DLPFC_naive", "leafcutter", 586, True),
    ("QTD000438", "ROSMAP", "brain_naive", "leafcutter", 560, True),
]

# 7 Matched CNS eQTL (ge) datasets
CNS_GE_QTDS = [
    ("QTD000201", "GTEx_v10", "brain_spinal_cord", "ge", 126),
    ("QTD000171", "GTEx_v10", "brain_cortex", "ge", 205),
    ("QTD000166", "GTEx_v10", "brain_cerebellum", "ge", 209),
    ("QTD000559", "Young_2019", "microglia_naive", "ge", 104),
    ("QTD000051", "BrainSeq", "brain", "ge", 479),
    ("QTD000075", "CommonMind", "DLPFC_naive", "ge", 586),
    ("QTD000434", "ROSMAP", "brain_naive", "ge", 560),
]

# 2 Peripheral Blood Specificity Controls
BLOOD_QTDS = [
    ("QTD000360", "GTEx_v10", "blood", "leafcutter", 670),
    ("QTD000356", "GTEx_v10", "blood", "ge", 670),
]

ALS_GWAS_URL = (
    "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
    "GCST90027001-GCST90028000/GCST90027164/harmonised/"
    "34873335-GCST90027164-MONDO_0004976.h.tsv.gz"
)
ALS_GWAS_N_CASES = 29612
ALS_GWAS_N_CONTROLS = 122656
ALS_GWAS_N_TOTAL = ALS_GWAS_N_CASES + ALS_GWAS_N_CONTROLS
