"""Engine 2: Master extractor converting upstream enter-conjectures artifacts into canonical JSONL."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from enter_connections.extraction.claims.atomic import build_atomic_claims
from enter_connections.ingestion.sync import discover_upstream_artifacts, inventory_source
from enter_connections.normalization.normalizer import normalize_entity_table
from enter_connections.ontology.registry import OntologyRegistry
from enter_connections.provenance.io import load_json_strict, write_jsonl


def extract_all_from_source(source_dir: Path, repo_root: Path) -> dict[str, Any]:
    src = Path(source_dir).resolve()
    root = Path(repo_root).resolve()
    know = root / "knowledge"
    know.mkdir(parents=True, exist_ok=True)

    manifest = inventory_source(src, out_manifest=know / "provenance" / "source_manifest.json")
    arts = discover_upstream_artifacts(src)

    sg_data = load_json_strict(arts["study_grades"]) if arts["study_grades"] else {"studies": []}
    fg_data = load_json_strict(arts["finding_grades"]) if arts["finding_grades"] else {"findings": []}
    ch_data = load_json_strict(arts["conjectures"]) if arts["conjectures"] else {"conjectures": []}
    at_data = load_json_strict(arts["atlas_targets"]) if arts["atlas_targets"] else {"targets": []}
    da_data = load_json_strict(arts["drift_audit"]) if arts["drift_audit"] else {"issues": []}

    studies_raw = sg_data.get("studies", [])
    findings_raw = fg_data.get("findings", [])
    conjectures_raw = ch_data.get("conjectures", [])
    atlas_raw = at_data.get("targets", [])
    drifts_raw = da_data.get("issues", [])

    f_by_sid = {f["study_id"]: f for f in findings_raw}
    registry = OntologyRegistry(root)

    # Canonical studies, evidence, missingness, and entity mentions
    studies_out: list[dict[str, Any]] = []
    evidence_out: list[dict[str, Any]] = []
    missingness_out: list[dict[str, Any]] = []
    study_mentions: dict[str, list[dict[str, Any]]] = {}
    study_to_suite: dict[str, str] = {}

    for s in studies_raw:
        sid = s["study_id"]
        suite = s["suite"]
        study_to_suite[sid] = suite
        f = f_by_sid.get(sid, {})
        text_blob = f"{s.get('title', '')} {f.get('claim_summary', '')} {f.get('rationale', '')}"
        mentions = registry.extract_mentions(text_blob, suite=suite)
        study_mentions[sid] = mentions

        studies_out.append({
            "study_id": sid,
            "suite": suite,
            "cohort_wave": s.get("cohort_wave", "UNKNOWN"),
            "title": s.get("title", ""),
            "execution_status": s.get("execution_status", "UNKNOWN"),
            "audit_status": s.get("audit_status", "UNKNOWN"),
            "rigor_tier": s.get("rigor_tier", "UNKNOWN"),
            "rigor_score": s.get("rigor_score"),
            "finding_tier": f.get("finding_tier", "U"),
            "composite_priority_score": f.get("composite_priority_score"),
            "bot_miss_count": int(s.get("bot_miss_count") or 0),
            "conflation_fixed": bool(s.get("conflation_fixed", False)),
            "source_file": s.get("source_file", ""),
        })

        evidence_out.append({
            "evidence_id": f"EV-{sid}",
            "study_id": sid,
            "suite": suite,
            "finding_tier": f.get("finding_tier", "U"),
            "finding_tier_label": f.get("finding_tier_label", ""),
            "rigor_tier": s.get("rigor_tier", "UNKNOWN"),
            "rigor_score": s.get("rigor_score"),
            "composite_priority_score": f.get("composite_priority_score"),
            "causal_genetic_flag": f.get("causal_genetic_flag"),
            "confounder_flag": f.get("confounder_flag"),
            "intervention_flag": f.get("intervention_flag"),
            "mechanistic_ceiling": f.get("mechanistic_ceiling"),
            "claim_summary": f.get("claim_summary", ""),
            "source_file": f.get("source_file") or s.get("source_file", ""),
        })

        bm = int(s.get("bot_miss_count") or 0)
        if bm > 0 or s.get("execution_status") in ("PARTIAL_BOT_MISS", "STAGED_COLAB"):
            missingness_out.append({
                "missingness_id": f"MISS-{sid}",
                "study_id": sid,
                "suite": suite,
                "bot_miss_count": bm,
                "execution_status": s.get("execution_status"),
                "zero_imputed": False,
                "reason": "Typed bot_MISS or staged preflight witness preserved from upstream grader (KIS-02).",
            })

    entities_out = normalize_entity_table(study_mentions, study_to_suite, registry)
    claims_out = build_atomic_claims(studies_raw, findings_raw, conjectures_raw, atlas_raw, study_mentions, manifest)

    # Write canonical JSONL tables
    write_jsonl(know / "studies.jsonl", studies_out)
    write_jsonl(know / "evidence.jsonl", evidence_out)
    write_jsonl(know / "entities.jsonl", entities_out)
    write_jsonl(know / "claims.jsonl", claims_out)
    write_jsonl(know / "missingness.jsonl", missingness_out)
    write_jsonl(know / "provenance.jsonl", [manifest])
    write_jsonl(know / "registries" / "conjectures.jsonl", conjectures_raw)
    write_jsonl(know / "registries" / "atlas_targets.jsonl", atlas_raw)
    write_jsonl(know / "registries" / "drift_audits.jsonl", drifts_raw)

    return {
        "source_release": manifest["source_release"],
        "source_commit": manifest["source_commit"],
        "n_studies": len(studies_out),
        "n_suites": len({s["suite"] for s in studies_out}),
        "n_entities": len(entities_out),
        "n_claims": len(claims_out),
        "n_conjectures": len(conjectures_raw),
        "n_atlas_targets": len(atlas_raw),
        "n_missingness_records": len(missingness_out),
        "n_drift_audits": len(drifts_raw),
        "n_source_discrepancies": len(manifest["discrepancies"]),
    }


def extract_all_knowledge(repo_root: Path | None = None, source_dir: Path | None = None) -> dict[str, Any]:
    """Run full extraction using source_dir or the last synced source_dir in knowledge/sync_state.json."""
    from ..config import get_repo_root
    from ..provenance.io import load_json_strict
    root = get_repo_root(repo_root)
    if source_dir is None:
        state_p = root / "knowledge" / "sync_state.json"
        if not state_p.exists():
            raise FileNotFoundError("No sync_state.json found; run sync_upstream_source first.")
        raw_sd = Path(load_json_strict(state_p)["source_dir"])
        source_dir = (root / raw_sd).resolve() if not raw_sd.is_absolute() else raw_sd
    return extract_all_from_source(Path(source_dir), root)
