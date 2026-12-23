"""Engine 3: Atomic scientific claim decomposition (claim-level granularity)."""

from __future__ import annotations

import re
from typing import Any


def _infer_direction(text: str, tier: str) -> str:
    low = text.lower()
    if tier == "D" or "null" in low or "refuted" in low or "falsified" in low or "contradicted" in low:
        return "NULL_OR_REFUTED"
    if "flip" in low or "invert" in low or "opposing" in low or "antagonis" in low or "discordant" in low:
        return "OPPOSITE_OR_DISCORDANT"
    if "attenuat" in low or "collaps" in low or "confound" in low:
        return "ATTENUATED"
    if "downregulat" in low or "deplet" in low or "decreas" in low or "suppress" in low:
        return "DECREASED"
    if "upregulat" in low or "elevat" in low or "increas" in low or "enrich" in low or "revers" in low:
        return "INCREASED_OR_REVERSED"
    return "DIRECTION_UNSPECIFIED"


def _causal_ceiling_for_finding(finding: dict[str, Any]) -> str:
    mc = finding.get("mechanistic_ceiling")
    if mc:
        return str(mc)
    cg = finding.get("causal_genetic_flag")
    if cg == "COLOC_H4_CONFIRMED":
        return "GENETIC_COLOCALIZED_CAUSAL_CANDIDATE"
    if cg == "MR_FDR_ONLY":
        return "MR_FDR_ONLY_WITHOUT_COLOC"
    if cg == "LD_BYSTANDER_H3":
        return "LD_CONFOUNDED_NON_CAUSAL"
    return "OBSERVATIONAL_OR_COMPUTATIONAL_ONLY"


def build_atomic_claims(
    studies: list[dict[str, Any]],
    findings: list[dict[str, Any]],
    conjectures: list[dict[str, Any]],
    atlas_targets: list[dict[str, Any]],
    study_mentions: dict[str, list[dict[str, Any]]],
    source_manifest: dict[str, Any],
) -> list[dict[str, Any]]:
    f_by_sid = {f["study_id"]: f for f in findings}
    s_by_sid = {s["study_id"]: s for s in studies}
    src_rel = source_manifest.get("source_release", "UNKNOWN")
    src_sha = source_manifest.get("source_commit", "UNKNOWN")

    claims: list[dict[str, Any]] = []

    # 1. Primary study-level finding claims + per-entity contextual atomic claims
    for s in studies:
        sid = s["study_id"]
        suite = s["suite"]
        f = f_by_sid.get(sid, {})
        summary = f.get("claim_summary") or s.get("title", "")
        tier = f.get("finding_tier", "U")
        direction = _infer_direction(summary + " " + s.get("title", ""), tier)
        mentions = study_mentions.get(sid, [])
        tissues = [m["canonical_name"] for m in mentions if m["entity_type"] == "TISSUE"]
        datasets = [m["canonical_name"] for m in mentions if m["entity_type"] == "DATASET"]
        cohorts = [m["canonical_name"] for m in mentions if m["entity_type"] == "COHORT"]
        methods = [m["canonical_name"] for m in mentions if m["entity_type"] == "METHOD"]
        diseases = [m["canonical_name"] for m in mentions if m["entity_type"] == "DISEASE_OR_PHENOTYPE"]

        ctx = {
            "tissues": tissues,
            "datasets": datasets,
            "cohorts": cohorts,
            "methods": methods,
            "diseases": diseases,
            "confounder_flag": f.get("confounder_flag"),
            "causal_genetic_flag": f.get("causal_genetic_flag"),
            "intervention_flag": f.get("intervention_flag"),
        }

        claims.append({
            "claim_id": f"CLM-{sid}-000",
            "source_study": sid,
            "source_suite": suite,
            "subject": f"STUDY:{sid}",
            "predicate": "REPORTS_PRIMARY_FINDING",
            "object": {"summary": summary, "title": s.get("title", "")},
            "context": ctx,
            "effect_direction": direction,
            "evidence_grade": tier,
            "rigor_tier": s.get("rigor_tier"),
            "rigor_score": s.get("rigor_score"),
            "composite_priority_score": f.get("composite_priority_score"),
            "causal_ceiling": _causal_ceiling_for_finding(f),
            "verification_status": "VERIFIED_GRADER_ARTIFACT",
            "provenance": {
                "source_release": src_rel,
                "source_commit": src_sha,
                "source_artifact": f.get("source_file") or s.get("source_file"),
                "authority_rank": 3,
            },
        })

        # Decompose into entity-level atomic claims for genes, pathways, interventions
        idx = 1
        for m in mentions:
            if m["entity_type"] in ("GENE", "PATHWAY", "INTERVENTION"):
                claims.append({
                    "claim_id": f"CLM-{sid}-{idx:03d}",
                    "source_study": sid,
                    "source_suite": suite,
                    "subject": f"{m['entity_type']}:{m['canonical_name']}",
                    "predicate": "IMPLICATED_IN_STUDY_FINDING",
                    "object": {"study_id": sid, "summary": summary[:220]},
                    "context": ctx,
                    "effect_direction": direction,
                    "evidence_grade": tier,
                    "rigor_tier": s.get("rigor_tier"),
                    "rigor_score": s.get("rigor_score"),
                    "composite_priority_score": f.get("composite_priority_score"),
                    "causal_ceiling": _causal_ceiling_for_finding(f),
                    "verification_status": "VERIFIED_GRADER_ARTIFACT",
                    "provenance": {
                        "source_release": src_rel,
                        "source_commit": src_sha,
                        "source_artifact": f.get("source_file") or s.get("source_file"),
                        "authority_rank": 3,
                    },
                })
                idx += 1

    # 2. Formal sub-study conjecture claims (342+)
    for i, c in enumerate(conjectures, 1):
        cid = c.get("conjecture_id", f"CONJ-{i:04d}")
        suite = c.get("suite", "UNKNOWN")
        linked = str(c.get("linked_studies", ""))
        stmt = c.get("statement", "")
        ev_sum = c.get("evidence_summary", "")
        tier = c.get("finding_tier", "U")
        claims.append({
            "claim_id": f"CLM-CONJ-{cid}",
            "source_study": f"{suite}({linked})" if linked else suite,
            "source_suite": suite,
            "subject": f"CONJECTURE:{cid}",
            "predicate": "ADJUDICATES_CONJECTURE",
            "object": {"statement": stmt, "raw_status": c.get("raw_status"), "evidence_summary": ev_sum[:240]},
            "context": {"confounder_flag": c.get("confounder_flag"), "linked_studies": linked},
            "effect_direction": _infer_direction(f"{stmt} {ev_sum} {c.get('raw_status','')}", tier),
            "evidence_grade": tier,
            "rigor_tier": "S1_GOLD",
            "rigor_score": None,
            "composite_priority_score": c.get("composite_priority_score"),
            "causal_ceiling": "CONJECTURE_ADJUDICATION",
            "verification_status": "VERIFIED_GRADER_ARTIFACT",
            "provenance": {
                "source_release": src_rel,
                "source_commit": src_sha,
                "source_artifact": c.get("source_file"),
                "authority_rank": 3,
            },
        })

    # 3. Canonical Atlas v9 target claims (29+) with explicit colocalization context preservation (KIS-13)
    for t in atlas_targets:
        tgt = t.get("target", "UNKNOWN")
        tier = t.get("finding_tier_v9", "U")
        h4 = t.get("max_coloc_pp_h4")
        h3 = t.get("max_coloc_pp_h3")
        claims.append({
            "claim_id": f"CLM-ATLAS-{tgt}",
            "source_study": "ATLAS_V9",
            "source_suite": "108I",
            "subject": f"GENE:{tgt}" if re.match(r"^[A-Z0-9]+$", tgt) else f"PATHWAY:{tgt}",
            "predicate": "ATLAS_V9_CANONICAL_GRADE",
            "object": {
                "axis": t.get("axis"),
                "di_dp_class": t.get("di_dp_class"),
                "max_coloc_pp_h4": h4,
                "max_coloc_pp_h3": h3,
                "coloc_context_note": "Maxima aggregated across distinct tissue/outcome tests (not single posterior)" if (isinstance(h4, (int, float)) and isinstance(h3, (int, float)) and h4 + h3 > 1.005) else "Standard summary",
                "rationale": t.get("adjudication_rationale"),
            },
            "context": {
                "causal_genetic_flag": t.get("causal_genetic_flag"),
                "confounder_flag": t.get("confounder_flag"),
                "intervention_flag": t.get("intervention_flag"),
            },
            "effect_direction": _infer_direction(str(t.get("adjudication_rationale", "")), tier),
            "evidence_grade": tier,
            "rigor_tier": "S1_GOLD",
            "rigor_score": 95.0,
            "composite_priority_score": t.get("composite_priority_score_v9"),
            "causal_ceiling": str(t.get("mechanistic_ceiling", "OBSERVATIONAL")),
            "verification_status": "VERIFIED_GRADER_ARTIFACT",
            "provenance": {
                "source_release": src_rel,
                "source_commit": src_sha,
                "source_artifact": "results/grader/atlas_v9_target_grades_29.json",
                "authority_rank": 3,
            },
        })

    return claims
