"""Suite 084C v2.0.0 (084CvA - 084CvT) — 20-Study Breast Cancer, Ageing, Cellular Maintenance & Neuropsychiatric Genomics Suite (ENTER-SIS 4.4)."""

SUITE_ID = "084C"
SUITE_VERSION = "2.0.0 (v38.0.0)"
ENTER_SIS_VERSION = "4.4"
STUDY_IDS = tuple(f"084Cv{chr(c)}" for c in range(ord("A"), ord("T") + 1))

__all__ = [
    "SUITE_ID",
    "SUITE_VERSION",
    "ENTER_SIS_VERSION",
    "STUDY_IDS",
]
