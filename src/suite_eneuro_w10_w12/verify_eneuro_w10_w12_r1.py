"""Zero-assert forensic verifier for Suite ENeuro W10-W12 (ENeuro71..ENeuro100, v156.0.0, DRIFT-152)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_eneuro_w10_w12_suite(repo_root: Path | None = None) -> Dict[str, Any]:
    repo = Path(repo_root) if repo_root is not None else Path(__file__).resolve().parents[2]
    res_dir = repo / "results" / "ENeuro_W10_W12"
    if not res_dir.is_dir():
        raise FileNotFoundError(f"Missing ENeuro_W10_W12 results directory: {res_dir}")

    mpath = res_dir / "ENTER_SHA256_MANIFEST.json"
    if not mpath.is_file():
        raise FileNotFoundError(f"Missing manifest: {mpath}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    files_map = manifest.get("files", {})
    if not isinstance(files_map, dict) or len(files_map) < 50:
        raise ValueError(f"Unexpected manifest file count: {len(files_map)}")

    mismatches = []
    for rel, expected_sha in files_map.items():
        fp = res_dir / rel
        if not fp.is_file():
            mismatches.append(f"MISSING:{rel}")
            continue
        actual_sha = _sha256_file(fp)
        if actual_sha != expected_sha:
            mismatches.append(f"SHA_MISMATCH:{rel}")
    if mismatches:
        raise ValueError(f"Merkle verification failed: {mismatches[:5]}")

    leaves = sorted(f"{rel}:{sha}" for rel, sha in files_map.items())
    root_sha = hashlib.sha256("\n".join(leaves).encode("utf-8")).hexdigest()
    if root_sha != manifest.get("merkle_root_sha256"):
        raise ValueError("Merkle root mismatch")

    studies_dir = res_dir / "studies"
    verified = 0
    for i in range(71, 101):
        sf = studies_dir / f"ENeuro{i}.json"
        if not sf.is_file():
            raise FileNotFoundError(f"Missing study JSON: {sf}")
        json.loads(sf.read_text(encoding="utf-8"))
        verified += 1

    return {
        "status": "PASS",
        "suite": "ENeuro",
        "release": "ENeuro_W10_W12_71_100_R1",
        "studies_verified": verified,
        "sealed_files": len(files_map),
        "merkle_root_sha256": root_sha,
    }


if __name__ == "__main__":
    print(json.dumps(verify_eneuro_w10_w12_suite(), indent=2))
