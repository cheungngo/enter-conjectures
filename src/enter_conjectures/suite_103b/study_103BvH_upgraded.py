"""Study 103BvH (103H v4 -> v5) Preflight Specification & Registry Wrapper.

Note (DRIFT-28): The raw Programme_103B_Upgraded_Results_v5.0.zip archive packaged
standalone execution scripts for 6 of the 7 Suite 103B studies (103BvA, 103BvD,
103BvE, 103BvF, 103BvG, 103BvI) and registered 103BvH in 103B_suite_registry_v5.json
and results/103BvH/103BvH_summary.json without bundling study_103BvH_upgraded.py.
This module provides the canonical preflight specification and metadata accessor
under ENTER-SIS 4.4 without fabricating empirical execution outputs.
"""

from __future__ import annotations

from typing import Any, Dict

STUDY_103BVH_SPEC: Dict[str, Any] = {
    "study_id": "103BvH",
    "legacy_name": "103H v4 -> v5",
    "title": "Standardized GOBP, Reactome & KEGG External Validation of Stratum 6-Gene Classifier",
    "cohorts": ["GSE121212", "GSE157194", "GSE193309"],
    "expected_outputs": [
        "results_103H_v4_meta_auc.csv",
        "study_103H_v4_master_summary.txt",
    ],
    "bot_miss_codes": [
        "bot_MISS[MICROARRAY_WEIGHTS_APPLIED_ZERO_SHOT_TO_RNASEQ_REQUIRES_PLATT_CALIBRATION]"
    ],
    "status": "PREFLIGHT_READY_FOR_COLAB_EXECUTION",
    "script_bundled_in_v5_zip": False,
}


def get_103bvh_spec() -> Dict[str, Any]:
    """Return a copy of the Study 103BvH preflight specification."""
    return dict(STUDY_103BVH_SPEC)
