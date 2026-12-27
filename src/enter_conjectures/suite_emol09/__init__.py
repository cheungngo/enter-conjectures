"""Capstone Suite EMOL09 (EMOL09_R1, v132.0.0, DRIFT-126) verification wrapper."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

SUITE_ID = "EMOL09"
REVISION = "EMOL09_R1"
VERSION = "1.0.0"
EXPECTED_STUDIES = [
    "EMOL09v0", "EMOL09vA", "EMOL09vB", "EMOL09vC", "EMOL09vD", "EMOL09vE",
    "EMOL09vF", "EMOL09vG", "EMOL09vH", "EMOL09vI", "EMOL09vJ", "EMOL09vK",
    "EMOL09vL", "EMOL09vM", "EMOL09vN", "EMOL09vO", "EMOL09vP", "EMOL09vQ",
    "EMOL09vR", "EMOL09vS", "EMOL09vT", "EMOL09vU", "EMOL09vV", "EMOL09vW",
    "EMOL09vX", "EMOL09vY", "EMOL09vZ",
]


def verify_artifacts(repo_root: Path) -> dict:
    res_dir = Path(repo_root) / "results" / "EMOL09"
    manifest = json.loads((res_dir / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        fp = res_dir / entry["path"]
        if not fp.exists():
            raise FileNotFoundError(f"Missing sealed EMOL09 artifact: {entry['path']}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != entry["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {entry['path']}")
    studies = sorted((res_dir / "studies").glob("EMOL09v*.json"))
    claims = [
        ln for ln in (res_dir / "EMOL09_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    return {
        "suite_id": SUITE_ID,
        "revision": REVISION,
        "version": VERSION,
        "n_studies": len(studies),
        "n_claims": len(claims),
        "n_sealed_files": len(manifest["files"]),
        "merkle_root_sha256": manifest["merkle_root_sha256"],
        "schema": manifest["schema"],
        "status": "VERIFIED",
    }
