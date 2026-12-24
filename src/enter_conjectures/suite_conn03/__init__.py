"""Suite CONN03 (Revision CONN03-R1): 9 Live Public-Data CD40 Cross-Organ Splicing & NVU Deconvolution Studies.

Tests enter-connections BRIDGE-011 (CD40 across 9 suites: 084E, 086S, 087G, 091L, 094I,
106B, 111D, 113A, 113C), resolves Neurovascular Unit (NVU) endothelium vs. myeloid
deconvolution, bounds pan-psychiatric generalization (CONN03vD REFUTED), audits
peripheral leukocyte 450K DNAm confounding, and classifies CGR-v2 synapse ledger role
as NVU_VASCULAR_AMPLIFIER.
"""

__all__ = ["SUITE_ID", "SUITE_VERSION", "STUDY_IDS", "STAGE_MODULES"]

SUITE_ID = "CONN03"
SUITE_VERSION = "1.0.0"
STUDY_IDS = (
    "CONN03v0", "CONN03vA", "CONN03vB", "CONN03vC", "CONN03vD",
    "CONN03vE", "CONN03vF", "CONN03vG", "CONN03vH",
)
STAGE_MODULES = (
    "stage1_cd40_gtex_bryois",
    "stage2_visium_pd_aorta",
    "stage3_dnam_safety_kg",
)
