"""Suite EMOL08 (EMOL08_R1, v131.0.0, DRIFT-125) verification wrapper."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

SUITE_ID = "EMOL08"
REVISION = "EMOL08_R1"
VERSION = "1.0.0"
EXPECTED_STUDIES = [
    "EMOL08v0", "EMOL08vA", "EMOL08vB", "EMOL08vC", "EMOL08vD", "EMOL08vE",
    "EMOL08vF", "EMOL08vG", "EMOL08vH", "EMOL08vI", "EMOL08vJ", "EMOL08vK",
    "EMOL08vL", "EMOL08vM", "EMOL08vN", "EMOL08vO", "EMOL08vP", "EMOL08vQ",
    "EMOL08vR", "EMOL08vS", "EMOL08vT", "EMOL08vU", "EMOL08vV", "EMOL08vW",
    "EMOL08vX", "EMOL08vY", "EMOL08vZ",
]


def verify_artifacts(repo_root: Path) -> dict:
    res_dir = Path(repo_root) / "results" / "EMOL08"
    manifest = json.loads((res_dir / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        fp = res_dir / entry["path"]
        if not fp.exists():
            raise FileNotFoundError(f"Missing sealed EMOL08 artifact: {entry['path']}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != entry["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {entry['path']}")
    studies = sorted((res_dir / "studies").glob("EMOL08v*.json"))
    claims = [
        ln for ln in (res_dir / "EMOL08_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()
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
