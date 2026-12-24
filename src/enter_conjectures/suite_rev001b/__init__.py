"""Suite REV001B (REV001B-R1 v1.0.0) — Multilevel N-Nitroso Compound Toxicogenomics,
Molecular Resilience & Cross-System Carcinogenesis Atlas (33 Studies: REV001Bv0 + REV001BvA-REV001BvAF).

ENTER-SIS 4.4 + ENTER-KIS 1.1 compliant package (PUBLIC_DATA_ONLY=True, MISSING_AS_ZERO=False, BAR_INCREMENT=0).
"""
from __future__ import annotations

SUITE_ID = "REV001B"
SUITE_REVISION = "REV001B-R1"
SUITE_VERSION = "1.0.0"
GOVERNANCE = "ENTER-SIS 4.4 + ENTER-KIS 1.1"
PUBLIC_DATA_ONLY = True
MISSING_AS_ZERO = False
BAR_INCREMENT = 0
STUDY_IDS = (
    ["REV001Bv0"]
    + [f"REV001Bv{chr(ord('A') + i)}" for i in range(26)]
    + [f"REV001BvA{chr(ord('A') + i)}" for i in range(6)]
)
