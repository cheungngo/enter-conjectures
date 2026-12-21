"""Programme EC-2026 Suite 103B (v5.0.0, ENTER-SIS 4.4) — Montelukast & Atopic Dermatitis Endotyping / Stratum Circuit Package."""

from .core_103b import (
    GOVERNANCE_103B,
    NON_PATIENT_OBS_COLS,
    resolve_true_patient_donor_col_v32,
    sha256_file,
    write_strict_json,
)
from .registry_103b import STUDY_SPECS, run_103b_preflight_and_seal

__version__ = "5.0.0"
__all__ = [
    "__version__",
    "GOVERNANCE_103B",
    "NON_PATIENT_OBS_COLS",
    "resolve_true_patient_donor_col_v32",
    "sha256_file",
    "write_strict_json",
    "STUDY_SPECS",
    "run_103b_preflight_and_seal",
]
