"""Evidence independence & circular-lineage auditor (KIS-04, KIS-05, KIS-20, KIS-30)."""

from __future__ import annotations

from typing import Any

import re

_SUITE_PREFIX_RE = re.compile(
    r"^(rOnc|rNutr|rDrugN|rSup|rBH|CONN0[1-9][A-Z]?|REV00[1-9][A-Z]?|ENTERGENO3|CROSSWALK_ENTERGENO|ENTERGENO|[0-9]{3}[A-Z][a-z]?)"
)


def resolve_suite_id(study_id: str, study_to_suite: dict[str, str]) -> str:
    """Deterministically heal suite IDs per CONN06BvE (0 silent UNKNOWN tags)."""
    sid = str(study_id or "").strip()
    if sid in study_to_suite and study_to_suite[sid] and study_to_suite[sid] != "UNKNOWN":
        return study_to_suite[sid]
    su = sid.upper()
    if su.startswith("ATLAS_") or su == "ATLAS_V9" or su.startswith("TARGET:"):
        return "ATLAS_V9"
    if su.startswith("SRC-DISC") or su.startswith("DRIFT-"):
        return "GRADER_AUDIT"
    m = _SUITE_PREFIX_RE.match(sid)
    if m:
        return m.group(1)
    return "bot_MISS[UNMAPPED_ID]"



def assess_independence(
    study_ids: list[str],
    study_to_suite: dict[str, str],
    study_to_datasets: dict[str, set[str]],
    study_to_cohorts: dict[str, set[str]],
) -> dict[str, Any]:
    suites = sorted({resolve_suite_id(s, study_to_suite) for s in study_ids})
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
