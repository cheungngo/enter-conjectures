"""Entity normalization preserving original aliases, reference version, and quarantine status."""

from __future__ import annotations

import collections
from typing import Any

from enter_connections.ontology.registry import OntologyRegistry


def normalize_entity_table(
    study_mentions: dict[str, list[dict[str, Any]]],
    study_to_suite: dict[str, str],
    registry: OntologyRegistry,
) -> list[dict[str, Any]]:
    by_eid: dict[str, dict[str, Any]] = {}
    eid_studies: dict[str, set[str]] = collections.defaultdict(set)
    eid_suites: dict[str, set[str]] = collections.defaultdict(set)
    eid_aliases: dict[str, set[str]] = collections.defaultdict(set)

    for sid, mentions in study_mentions.items():
        suite = study_to_suite.get(sid, "UNKNOWN")
        for m in mentions:
            etype = m["entity_type"]
            cname = m["canonical_name"]
            eid = f"{etype}:{cname}"
            if eid not in by_eid:
                by_eid[eid] = {
                    "entity_id": eid,
                    "entity_type": etype,
                    "canonical_name": cname,
                    "reference_version": registry.reference_version,
                    "quarantined": bool(m.get("quarantined", False)),
                }
            eid_studies[eid].add(sid)
            eid_suites[eid].add(suite)
            eid_aliases[eid].add(m.get("raw_name", cname))

    out: list[dict[str, Any]] = []
    for eid in sorted(by_eid):
        rec = dict(by_eid[eid])
        rec["aliases"] = sorted(eid_aliases[eid])
        rec["study_count"] = len(eid_studies[eid])
        rec["suite_count"] = len(eid_suites[eid])
        rec["studies"] = sorted(eid_studies[eid])
        rec["suites"] = sorted(eid_suites[eid])
        out.append(rec)
    return out
