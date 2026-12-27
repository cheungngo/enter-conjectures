"""Suites CONN08-CONN15 (56 studies, v133.0.0, DRIFT-127) verification wrapper."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

SUITES = ("CONN08", "CONN09", "CONN10", "CONN11", "CONN12", "CONN13", "CONN14", "CONN15")
EXPECTED_STUDIES = [f"{s}v{l}" for s in SUITES for l in "ABCDEFG"]


def verify_artifacts(repo_root: Path) -> dict:
    res_dir = Path(repo_root) / "results" / "CONN08_CONN15"
    manifest = json.loads((res_dir / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
    for entry in manifest["files"]:
        fp = res_dir / entry["path"]
        if not fp.exists():
            raise FileNotFoundError(f"Missing sealed CONN08-CONN15 artifact: {entry['path']}")
        h = hashlib.sha256(fp.read_bytes()).hexdigest()
        if h != entry["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {entry['path']}")
    studies = sorted((res_dir / "studies").glob("CONN*.json"))
    claims = [
        ln for ln in (res_dir / "CONN08_CONN15_enter_connections_claims.jsonl").read_text(encoding="utf-8").splitlines() if ln.strip()
    ]
    return {
        "suites": list(SUITES),
        "n_suites": len(SUITES),
        "n_studies": len(studies),
        "n_claims": len(claims),
        "n_sealed_files": len(manifest["files"]),
        "merkle_root_sha256": manifest["merkle_root_sha256"],
        "schema": manifest["schema"],
        "status": "VERIFIED",
    }
