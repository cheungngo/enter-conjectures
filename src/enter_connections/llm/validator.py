"""Strict validator for LLM candidate outputs (KIS-18, KIS-19, llm_output.schema.json)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import jsonschema

from ..config import get_repo_root
from ..provenance.io import load_json_strict, read_jsonl


def validate_llm_candidate_output(
    payload: dict[str, Any],
    repo_root: Path | None = None,
) -> dict[str, Any]:
    root = get_repo_root(repo_root)
    schema = load_json_strict(root / "schemas" / "llm_output.schema.json")
    errors: list[str] = []

    try:
        jsonschema.validate(instance=payload, schema=schema)
    except jsonschema.ValidationError as exc:
        errors.append(f"SCHEMA_ERROR: {exc.message}")

    # KIS-19: LLM output cannot self-promote into canonical graph
    if payload.get("accepted_into_canonical_graph") is True:
        errors.append("KIS-19_VIOLATION: LLM candidate cannot set accepted_into_canonical_graph=true")
    if payload.get("requires_human_review") is not True:
        errors.append("KIS-19_VIOLATION: LLM candidate must set requires_human_review=true")

    # Verify every cited claim_id exists in knowledge/claims.jsonl
    claims_path = root / "knowledge" / "claims.jsonl"
    if claims_path.exists():
        known_claims = {c["claim_id"] for c in read_jsonl(claims_path)}
        for cid in payload.get("supporting_claim_ids", []):
            if cid not in known_claims:
                errors.append(f"KIS-01_UNKNOWN_CLAIM_ID: {cid}")
        for cid in payload.get("contradictory_claim_ids", []):
            if cid not in known_claims:
                errors.append(f"KIS-01_UNKNOWN_CONTRADICTORY_CLAIM_ID: {cid}")

    return {"valid": len(errors) == 0, "errors": errors}
