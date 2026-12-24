"""Suite CONN04 (Revision CONN04-R1): 9 Live Public-Data Joint ALS-PD Bioenergetic & Axonal Degeneration Studies.

Jointly adjudicates enter-connections anchors BRIDGE-012 (SIRT5), BRIDGE-013 (SARM1),
113CvZ (NMNAT2-SARM1 composition artifact), TENS-0010 (C9orf72 maturation boundary),
TENS-0015 (SIRT5 covariate + cis-signal), TENS-0018 (STMN2 power), and TENS-0019 (UNC13A power)
under ENTER-SIS 4.4 + ENTER-KIS 1.1.
"""

__all__ = ["SUITE_ID", "SUITE_VERSION", "STUDY_IDS", "STAGE_MODULES"]

SUITE_ID = "CONN04"
SUITE_VERSION = "1.0.0"
STUDY_IDS = (
    "CONN04v0", "CONN04vA", "CONN04vB", "CONN04vC", "CONN04vD",
    "CONN04vE", "CONN04vF", "CONN04vG", "CONN04vH",
)
STAGE_MODULES = (
    "stage1_nmnat2_kitagawa_power",
    "stage2_sirt5_cct_c9orf72",
    "stage3_ncrna_faers_kg",
)
