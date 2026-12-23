"""Configuration, dataset URLs, SHA-256 witnesses, and ENTER-SIS 4.4 constants for Study 110EvM v2.0.0."""

from pathlib import Path
import os
import tempfile

STUDY_ID = "110EvM"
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
    "nygc_superseries_overlap_flag": (
        "GSE116622 shares NYGC SuperSeries GSE137810 with GSE153960 and GSE308462; "
        "do not pool as independent replication cohorts."
    ),
    "measurement_classes": {
        "GSE116622": "RNA1_DIRECT_SPLICE_JUNCTION",
        "GSE67196": "RNA2_PAIRED_BRAIN_BULK_EXPRESSION",
    },
}

DEFAULT_DATA_DIR = Path(os.environ.get("ENTER_110EVM_DATA_DIR", str(Path(tempfile.gettempdir()) / "data_110evm")))
DEFAULT_ENTER_GENOMICS_ROOT = Path(os.environ.get("ENTER_GENOMICS_ROOT", str(Path(tempfile.gettempdir()) / "enter-genomics")))
REPO_ROOT = Path(__file__).resolve().parents[4]
RESULTS_DIR = REPO_ROOT / "results" / "110E" / "110EvM_v2"
FIGURES_DIR = RESULTS_DIR / "figures"

DATASET_URLS = {
    "GSE116622_sig.junctions.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116622/suppl/"
        "GSE116622_sig.junctions.padj01.sorted_by_max_deltapsi_Conlon_et_al_2018.txt.gz"
    ),
    "GSE116622_DS_leafcutter.ratios.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116622/suppl/"
        "GSE116622_DS_leafcutter.ratios_Conlon_et_al_2018.txt.gz"
    ),
    "GSE116622_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116622/matrix/"
        "GSE116622_series_matrix.txt.gz"
    ),
    "GSE67196_rawcount.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/suppl/"
        "GSE67196_Petrucelli2015_ALS_genes.rawcount.txt.gz"
    ),
    "GSE67196_series_matrix.txt.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE67nnn/GSE67196/matrix/"
        "GSE67196_series_matrix.txt.gz"
    ),
}

EXPECTED_INPUT_SHA256 = {
    "GSE116622_sig.junctions.txt.gz": "756c6e5eaed8db2caa24f8e80d2dd7531fdd16fdbd77a7712841b6373ab17bb6",
    "GSE116622_DS_leafcutter.ratios.txt.gz": "ebec091b5007f3d09ad17e6a21df8ed6101182493333ecdd547ce0789fc6894c",
    "GSE116622_series_matrix.txt.gz": "2ad7a1c549a93a5532f5ad44197072bb6ed7b801dce2a41c474a9cb0dab43d11",
    "GSE67196_rawcount.txt.gz": "585af2a3cf28bc43dd6785199922e5e928841029353837a0fdfd9516cad0a61a",
    "GSE67196_series_matrix.txt.gz": "96f0b2f6bccf158c6577914ee414ae5c42bf2ac5f3d4c6d5688f2f80c8b38690",
}

RANDOM_SEED = 1102026
N_BOOTSTRAP = 500
MIN_COVERAGE_THRESHOLD = 0.50
