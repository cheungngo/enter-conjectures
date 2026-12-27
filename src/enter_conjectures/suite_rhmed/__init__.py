"""Hardened verification wrapper for Programme EC-2026 Suite rHMed (rHMed_W3_Unified_300, v3.0.0, 300 live herbal-medicine genomics studies: rHMed001-rHMed300)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict

SUITE_ID = "rHMed"
SUITE_REVISION = "rHMed_W3_Unified_300"
SUITE_VERSION = "3.0.0"
EXPECTED_STUDIES = [f"rHMed{i:03d}" for i in range(1, 301)]


def _reject_constant(val: str) -> None:
    raise ValueError(f"Non-RFC8259 JSON constant encountered: {val!r}")


def verify_artifacts(repo_root: Path | None = None) -> Dict[str, Any]:
    root = Path(repo_root) if repo_root else Path(__file__).resolve().parents[3]
    if not (root / "results" / "rHMed").is_dir():
        root = Path(__file__).resolve().parents[2]
    res_dir = root / "results" / "rHMed"
    manifest_path = res_dir / "SHA256_MANIFEST_rHMed_W3.json"
    if not manifest_path.is_file():
        manifest_path = res_dir / "SHA256_MANIFEST_rHMed.json"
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

    for sid in EXPECTED_STUDIES:
        sp = res_dir / "studies" / f"{sid}.json"
        if not sp.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sp}")
        data = json.loads(sp.read_text(encoding="utf-8"), parse_constant=_reject_constant)
        if data.get("study_id") != sid:
            raise ValueError(f"study_id mismatch in {sp}: {data.get('study_id')} != {sid}")

    return {
        "status": "VERIFIED",
        "suite_id": SUITE_ID,
        "suite_revision": SUITE_REVISION,
        "suite_version": SUITE_VERSION,
        "schema": manifest["schema"],
        "n_studies": len(EXPECTED_STUDIES),
        "n_manifest_entries": len(sha_map),
        "merkle_root_sha256": manifest["merkle_root_sha256"],
    }
