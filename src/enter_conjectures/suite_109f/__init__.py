"""Hardened verification wrapper for Programme EC-2026 Suite 109F-R2 (v2.0.0, 25 live HIV host epigenetic recovery & multi-organ single-cell resilience studies)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict

SUITE_ID = "109F"
SUITE_REVISION = "109F-R2"
SUITE_VERSION = "2.0.0"
EXPECTED_STUDIES = ["109Fv0"] + [f"109Fv{chr(c)}" for c in range(ord("A"), ord("X") + 1)]


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def verify_artifacts(repo_root: Path | None = None) -> Dict[str, Any]:
    root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[3]
    res_dir = root / "results" / "109F"
    manifest_path = res_dir / "SHA256_MANIFEST_109F.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"Missing manifest: {manifest_path}")

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"), parse_constant=_reject_constant)
    if manifest.get("schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise ValueError(f"Unexpected manifest schema: {manifest.get('schema')}")

    sha_map = manifest["sha256_by_path"]
    for rel, expected in sha_map.items():
        fp = res_dir / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed artifact: {fp}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f"SHA-256 mismatch for {rel}: expected {expected}, got {actual}")

    live_count = 0
    partial_count = 0
    for sid in EXPECTED_STUDIES:
        sp = res_dir / "study_results" / f"{sid}.json"
        if not sp.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sp}")
        data = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        if data.get("study_id") != sid:
            raise ValueError(f"study_id mismatch in {sp}: {data.get('study_id')} != {sid}")
        st = data.get("status") or data.get("execution_status")
        if st == "LIVE_COMPLETED":
            live_count += 1
        elif st == "PARTIAL_LIVE_WITH_BOT_MISS":
            partial_count += 1

    if live_count != 22 or partial_count != 3:
        raise ValueError(f"Expected 22 LIVE_COMPLETED + 3 PARTIAL_LIVE_WITH_BOT_MISS, got {live_count} + {partial_count}")

    return {
        "suite_id": SUITE_ID,
        "revision": SUITE_REVISION,
        "version": SUITE_VERSION,
        "n_studies": len(EXPECTED_STUDIES),
        "n_live_completed": live_count,
        "n_partial_live_with_bot_miss": partial_count,
        "n_manifest_entries": len(sha_map),
        "schema": manifest["schema"],
        "status": "VERIFIED",
    }
