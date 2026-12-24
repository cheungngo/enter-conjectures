"""Suite CONN02 (Revision CONN02-R1): 9 Live Public-Data Cardiac-Neuro-Metabolic Ca2+ Dyad Studies.

Tests SRL-JPH2-ATP2A2-LMNA & GLP1R-ORAI1 isoform architecture, formally adjudicates
enter-connections tensions TENS-0017 (SRL) and TENS-0006 (ATP2A2), and patches
Atlas v9 SRL tier to TIER_1_SPLICING_DOMINANT_STRIATED_HUB.
"""

__all__ = ["SUITE_ID", "SUITE_VERSION", "STUDY_IDS", "STAGE_MODULES"]

SUITE_ID = "CONN02"
SUITE_VERSION = "1.0.0"
STUDY_IDS = (
    "CONN02v0", "CONN02vA", "CONN02vB", "CONN02vC", "CONN02vD",
    "CONN02vE", "CONN02vF", "CONN02vG", "CONN02vH",
)
STAGE_MODULES = (
    "stage1_srl_gtex_hf",
    "stage2_coloc_mps_simpson",
    "stage3_ribo_faers_kg",
)
