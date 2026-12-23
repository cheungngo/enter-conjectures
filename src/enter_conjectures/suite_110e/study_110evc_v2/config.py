"""Configuration, URLs, and governance constants for Study 110EvC v2.0."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

USER_AGENT = (
    "Mozilla/5.0 (compatible; Google-Agent; "
    "+https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"
)

GSE330130_H5AD_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/suppl/"
    "GSE330130_LSC_SNRNASEQ_COUNTS.h5ad"
)
GSE330130_MATRIX_URL = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330130/matrix/"
    "GSE330130_series_matrix.txt.gz"
)

EXPECTED_H5AD_SHA256 = "8a7ea6dfac678fbfade62ea46fe76f5b148a94ed050660f4ff7c7a84fd57743f"

GOVERNANCE_FLAGS = {
    "public_data_only": True,
    "controlled_access_data": False,
    "synthetic_biological_observations": False,
    "zero_missing_as_zero_imputation": True,
    "anatomical_region": "LUMBAR_SPINAL_CORD",
    "anatomical_quarantine_enforced": True,
    "donor_unit_of_inference": True,
    "strict_rfc8259_json": True,
    "bar_increment": 0,
}

# Minimum nuclei per donor-cell_type pseudobulk profile to enter expression modeling
MIN_NUCLEI_PSEUDOBULK = 10
MIN_DONORS_PER_GROUP = 3
DONOR_DOMINANCE_THRESHOLD = 0.35
KITAGAWA_CONFOUND_THRESHOLD = 0.50
RANDOM_SEED = 42

DEFAULT_DATA_DIR = Path(os.environ.get("SUITE_110EVC_V2_DATA_DIR", str(Path(tempfile.gettempdir()) / "data_110evc_v2")))
DEFAULT_REPO_ROOT = Path(__file__).resolve().parents[4]
DEFAULT_RESULTS_DIR = DEFAULT_REPO_ROOT / "results" / "110E" / "110EvC_v2"
DEFAULT_FIGURES_DIR = DEFAULT_RESULTS_DIR / "figures"
