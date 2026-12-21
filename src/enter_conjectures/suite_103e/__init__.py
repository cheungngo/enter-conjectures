"""Suite 103E vNext (103EvA v9.0 - 103EvG v4.0) — Atopic Dermatitis & Montelukast Multi-Omic & Pharmacovigilance Suite (ENTER-SIS 4.4)."""

SUITE_ID = "103E"
SUITE_VERSION = "vNext (v34.0.0)"
ENTER_SIS_VERSION = "4.4"
ENTER_GENOMICS_VERSION = "0.10.0"

ARM_MODULES = (
    "arm_103eva_v9",
    "arm_103evb_v4",
    "arm_103evc_v7",
    "arm_103evd_v10",
    "arm_103eve_v5",
    "arm_103evf_v4",
    "arm_103evg_v4",
)

__all__ = [
    "SUITE_ID",
    "SUITE_VERSION",
    "ENTER_SIS_VERSION",
    "ENTER_GENOMICS_VERSION",
    "ARM_MODULES",
]
