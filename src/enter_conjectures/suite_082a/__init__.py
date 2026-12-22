"""Suite 082A vNext (082AvB v10.0 - 082AvG v5.0) — Hexa-Arm MDD Symptom Multi-Omics & Live Pharmacovigilance Suite (ENTER-SIS 4.4)."""

SUITE_ID = "082A"
SUITE_VERSION = "vNext (v35.0.0)"
ENTER_SIS_VERSION = "4.4"
ENTER_GENOMICS_VERSION = "0.10.0"

ARM_MODULES = (
    "arm_082avb_v10",
    "arm_082avc_v5",
    "arm_082avd_v6",
    "arm_082ave_v8",
    "arm_082avf_v6",
    "arm_082avg_v5",
)

__all__ = [
    "SUITE_ID",
    "SUITE_VERSION",
    "ENTER_SIS_VERSION",
    "ENTER_GENOMICS_VERSION",
    "ARM_MODULES",
]
