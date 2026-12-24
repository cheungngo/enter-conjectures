"""Suite REV002A (Revision REV002A-R1): 9 Live Open-Access Immunometabolic Biotype Genomics Studies.

Independently replicates, mechanistically dissects, and translationally extends
Lin, Liou, Chen et al. (J. Psychiatr. Res. JPSYCHIATRRES-D-26-04027) HIMS/LIMS
immunometabolic biotypes across CDC NHANES, GTEx v2/v8, GEO (GSE98793, GSE19738,
GSE53987), Shorter 2025 EO/LO-MDD GWAS, OpenFDA FAERS True-PS, Open Targets v4,
and ClinicalTrials.gov v2 under ENTER-SIS 4.4 + ENTER-KIS 1.1.
"""

__all__ = ["SUITE_ID", "SUITE_VERSION", "STUDY_IDS", "STAGE_MODULES"]

SUITE_ID = "REV002A"
SUITE_VERSION = "1.0.0"
STUDY_IDS = (
    "REV002Av0", "REV002AvA", "REV002AvB", "REV002AvC", "REV002AvD",
    "REV002AvE", "REV002AvF", "REV002AvG", "REV002AvH",
)
STAGE_MODULES = (
    "stage1_v0_vA_vB",
    "stage2_vC_vD_vE",
    "stage3_vF_vG_vH",
)
