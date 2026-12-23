"""Evidence independence & circular-lineage auditor (KIS-04, KIS-05, KIS-20, KIS-30)."""

from __future__ import annotations

from typing import Any


def assess_independence(
    study_ids: list[str],
    study_to_suite: dict[str, str],
    study_to_datasets: dict[str, set[str]],
    study_to_cohorts: dict[str, set[str]],
) -> dict[str, Any]:
    suites = sorted({study_to_suite.get(s, "UNKNOWN") for s in study_ids})
    ds_sets = [study_to_datasets.get(s, set()) for s in study_ids]
    coh_sets = [study_to_cohorts.get(s, set()) for s in study_ids]

    shared_ds: set[str] = set()
    for i in range(len(ds_sets)):
        for j in range(i + 1, len(ds_sets)):
            shared_ds.update(ds_sets[i].intersection(ds_sets[j]))

    shared_coh: set[str] = set()
    for i in range(len(coh_sets)):
        for j in range(i + 1, len(coh_sets)):
            shared_coh.update(coh_sets[i].intersection(coh_sets[j]))

    flags: list[str] = []
    if shared_ds:
        flags.append("SHARED_DATASET")
    if shared_coh and len(suites) <= 2:
        flags.append("SHARED_DONORS")
    if not any(ds_sets) and not any(coh_sets):
        flags.append("UNKNOWN_INDEPENDENCE")

    # Independence score (0-100)
    base = min(100.0, 35.0 + 18.0 * len(suites))
    if shared_ds:
        base -= min(30.0, 10.0 * len(shared_ds))
    if "UNKNOWN_INDEPENDENCE" in flags:
        base = min(base, 55.0)
    return {
        "n_studies": len(study_ids),
        "n_suites": len(suites),
        "shared_datasets": sorted(shared_ds),
        "shared_cohorts": sorted(shared_coh),
        "flags": flags,
        "independence_score": round(max(10.0, base), 2),
    }
