"""Suite CONN01 (Revision CONN01-R1): 9 Live Public-Data LINK-19 Studies.

Tests the enter-connections LINK-19 causal axis:
Polyamine -> eIF5A Hypusination (ODC1/DHPS/DOHH/EIF5A) -> Store-Operated Ca2+ Entry
(ORAI1/STIM1) & Nuclear Pore Integrity (NUP93/NUP153) -> NAD+/SARM1 Bioenergetic Resilience.

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1, PUBLIC_DATA_ONLY=True, MISSING_AS_ZERO=False,
BAR_INCREMENT=0, strict RFC-8259 JSON (allow_nan=False).
"""

__all__ = [
    "SUITE_ID",
    "SUITE_VERSION",
    "STUDY_IDS",
    "STAGE_MODULES",
]

SUITE_ID = "CONN01"
SUITE_VERSION = "1.0.0"
STUDY_IDS = (
    "CONN01v0",
    "CONN01vA",
    "CONN01vB",
    "CONN01vC",
    "CONN01vD",
    "CONN01vE",
    "CONN01vF",
    "CONN01vG",
    "CONN01vH",
)
STAGE_MODULES = (
    "stage1_ribo_senescence",
    "stage2_gtex_coloc_brain",
    "stage3_nmn_translation_kg",
)
