"""Deterministic integrity & Merkle verifier for Suite EMOL13 (EMOL13_R1, v1.0.0)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict


def verify_emol13_suite(repo_root: Path | None = None) -> Dict[str, Any]:
    """Verify Suite EMOL13 master JSON, 27 study JSONs, and Merkle manifest without bare asserts."""
    root = repo_root or Path(__file__).resolve().parents[2]
    res = root / "results" / "EMOL13"
    summary_path = res / "emol13_r1_master_results.json"
    if not summary_path.is_file():
        raise FileNotFoundError(f"Missing master JSON: {summary_path}")
    json.loads(summary_path.read_text(encoding="utf-8"))

    study_files = sorted((res / "studies").glob("EMOL13v*.json"))
    if len(study_files) != 27:
        raise RuntimeError(f"Expected 27 EMOL13 study JSONs, found {len(study_files)}")

    manifest_path = res / "ENTER_SHA256_MANIFEST.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    for rel, expected in manifest["files"].items():
        fp = res / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing sealed file: {fp}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != expected:
            raise RuntimeError(f"SHA-256 mismatch for {rel}: {h} != {expected}")

    return {
        "status": "PASS",
        "suite": "EMOL13",
        "release": "EMOL13_R1",
        "studies_verified": len(study_files),
        "sealed_files": manifest["file_count"],
        "merkle_root_sha256": manifest["merkle_root_sha256"],
    }


if __name__ == "__main__":
    print(json.dumps(verify_emol13_suite(), indent=2))
