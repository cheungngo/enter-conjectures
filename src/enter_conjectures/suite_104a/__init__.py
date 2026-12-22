"""Suite 104A vNext (104AvA v9.0 - 104AvE v6.0) — Maca (Lepidium meyenii) Fatigue & Avolition Multi-Arm Validation (ENTER-SIS 4.4)."""

SUITE_ID = "104A"
SUITE_VERSION = "vNext (v37.0.0)"
ENTER_SIS_VERSION = "4.4"
ENTER_GENOMICS_VERSION = "0.10.0"

ARM_MODULES = (
    "arm_104ava_v9",
    "arm_104avb_v6",
    "arm_104avc_v6",
    "arm_104avd_v6",
    "arm_104ave_v6",
)

__all__ = [
    "SUITE_ID",
    "SUITE_VERSION",
    "ENTER_SIS_VERSION",
    "ENTER_GENOMICS_VERSION",
    "ARM_MODULES",
]
