"""ENTER-TENSION: Systematic contradiction, tension & numerical inconsistency engine."""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from ..config import get_repo_root
from ..provenance.io import dump_json_strict, load_json_strict, read_jsonl, write_jsonl


def detect_contradictions(repo_root: Path | None = None) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    kdir = root / "knowledge"

    studies = read_jsonl(kdir / "studies.jsonl")
    claims = read_jsonl(kdir / "claims.jsonl")
    entities = read_jsonl(kdir / "entities.jsonl")
    atlas_targets = read_jsonl(kdir / "registries" / "atlas_targets.jsonl")
    entity_map = {e["entity_id"]: e for e in entities}
    study_map = {s["study_id"]: s for s in studies}

    tensions: list[dict[str, Any]] = []
    seq = 1

    def add_tension(
        entity: str,
        claim_a: str,
        claim_b: str,
        classification: str,
        description: str,
        explanations: list[str],
        resolution_status: str = "UNRESOLVED",
    ) -> None:
        nonlocal seq
        tensions.append(
            {
                "tension_id": f"TENS-{seq:04d}",
                "entity": entity,
                "claim_a": claim_a,
                "claim_b": claim_b,
                "classification": classification,
                "description": description,
                "resolution_status": resolution_status,
                "possible_explanations": explanations,
                "automatic_resolution": False,
            }
        )
        seq += 1

    # 1. Ingest source discrepancies from sync provenance as METADATA_CONFLICT / NUMERICAL_INCONSISTENCY
    prov_path = kdir / "provenance.json"
    if prov_path.exists():
        prov = load_json_strict(prov_path)
        for disc in prov.get("discrepancies", []):
            did = disc.get("id", "SRC-DISC")
            cls = (
                "NUMERICAL_INCONSISTENCY"
                if "COLOC" in did or "ATLAS" in did or "COUNT" in did
                else "METADATA_CONFLICT"
            )
            add_tension(
                entity=disc.get("entity", did),
                claim_a=disc.get("source_a", "upstream_metadata"),
                claim_b=disc.get("source_b", "grader_json"),
                classification=cls,
                description=disc.get("description", "Upstream source discrepancy detected."),
                explanations=[
                    "Upstream README or summary report lags behind live grader JSON artifact",
                    "Multi-loci or multi-phenotype colocalization summaries reported side-by-side rather than single-locus sum",
                ],
            )

    # 2. Atlas target tier-sum verification (check internal consistency)
    if atlas_targets:
        tier_counts = Counter(str(t.get("tier") or t.get("grade") or "UNKNOWN") for t in atlas_targets)
        total_at = len(atlas_targets)
        if sum(tier_counts.values()) != total_at:
            add_tension(
                entity="ATLAS_V9",
                claim_a="atlas_v9_target_grades_29.json:total",
                claim_b="atlas_v9_target_grades_29.json:tier_sum",
                classification="NUMERICAL_INCONSISTENCY",
                description=f"Atlas tier count sum ({sum(tier_counts.values())}) != total rows ({total_at}).",
                explanations=["Tier classification parsing or missing tier field"],
            )

    # 3. Entity-level positive (A+/A/B) vs refuted (D/X) or null (C/M) tensions across studies
    claims_by_study: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for clm in claims:
        claims_by_study[clm["source_study"]].append(clm)

    by_entity: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for ent in entities:
        eid = ent["entity_id"]
        if eid.startswith(("GENE:", "PATHWAY:", "DRUG:", "DISEASE:")) and not ent.get("quarantined"):
            for sid in ent.get("studies", []):
                by_entity[eid].extend(claims_by_study.get(sid, [])[:1])

    for eid, clms in sorted(by_entity.items()):
        pos = [c for c in clms if c.get("evidence_grade") in {"A+", "A", "B"} or c.get("effect_direction") == "positive"]
        ref = [c for c in clms if c.get("evidence_grade") in {"D", "X"} or c.get("effect_direction") in {"refuted", "negative"}]
        nulls = [c for c in clms if c.get("evidence_grade") in {"C", "M"} or c.get("effect_direction") == "null"]

        ename = entity_map.get(eid, {}).get("canonical_name", eid)

        if pos and ref:
            ca, cb = pos[0], ref[0]
            sa, sb = ca["source_suite"], cb["source_suite"]
            cls = "CONTEXT_DEPENDENCE" if sa != sb else "DIRECT_CONTRADICTION"
            add_tension(
                entity=eid,
                claim_a=ca["claim_id"],
                claim_b=cb["claim_id"],
                classification=cls,
                description=(
                    f"{ename} shows positive support in {ca['source_study']} ({sa}, grade {ca.get('evidence_grade')}) "
                    f"but refuted/negative outcome in {cb['source_study']} ({sb}, grade {cb.get('evidence_grade')})."
                ),
                explanations=[
                    "Tissue, isoform, or ancestry context-dependence across suites",
                    "LD confounding or cell-type composition attenuation in one cohort",
                    "Differences in study rigor or statistical power",
                ],
            )
        elif pos and nulls and len(tensions) < 120:
            ca, cb = pos[0], nulls[0]
            s_null = study_map.get(cb["source_study"], {})
            cls = "INSUFFICIENT_POWER" if s_null.get("bot_miss_count", 0) > 0 else "FAILED_REPLICATION"
            add_tension(
                entity=eid,
                claim_a=ca["claim_id"],
                claim_b=cb["claim_id"],
                classification=cls,
                description=(
                    f"{ename} is positive in {ca['source_study']} ({ca['source_suite']}) "
                    f"but null/indeterminate in {cb['source_study']} ({cb['source_suite']})."
                ),
                explanations=[
                    "Insufficient sample size or missing primary artifacts (bot_MISS)",
                    "Cohort-specific effect heterogeneity",
                ],
            )

    # 4. Confounder attenuation tensions from studies flagged with confounders
    for s in studies:
        title_u = (s.get("title") or "").upper()
        if any(k in title_u for k in ("CONFOUND", "LD ", "COMPOSITION", "ATTENUAT", "COLLIDER")):
            if len(tensions) < 160:
                add_tension(
                    entity=f"STUDY:{s['study_id']}",
                    claim_a=f"{s['study_id']}:unadjusted_signal",
                    claim_b=f"{s['study_id']}:confounder_audit",
                    classification="CONFOUNDER_ATTENUATION",
                    description=f"Study {s['study_id']} ({s['suite']}) documents confounder/attenuation dynamics: {s['title'][:140]}",
                    explanations=[
                        "Linkage disequilibrium (LD) proxy or neighboring gene colocalization",
                        "Bulk-tissue cell-type composition confounding",
                    ],
                )

    write_jsonl(kdir / "contradictions.jsonl", tensions)
    summary = {
        "total_contradictions": len(tensions),
        "by_classification": dict(sorted(Counter(t["classification"] for t in tensions).items())),
        "unresolved_count": sum(1 for t in tensions if t["resolution_status"] == "UNRESOLVED"),
    }
    dump_json_strict(kdir / "contradictions_summary.json", summary)
    return summary
