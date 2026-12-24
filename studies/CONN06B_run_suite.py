#!/usr/bin/env python3
"""Suite CONN06B (CONN06B-R1, v99.0.0) verifier & metadata CLI (ENTER-SIS 4.4 + ENTER-KIS 2.0)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "CONN06B"


def verify_suite() -> dict:
    mf_path = RES_DIR / "SHA256_MANIFEST_CONN06B.json"
    if not mf_path.is_file():
        raise FileNotFoundError(f"Missing manifest: {mf_path}")
    mf = json.loads(mf_path.read_text(encoding="utf-8"))
    if mf.get("manifest_schema") != "ENTER-SHA256-MANIFEST/2.0":
        raise ValueError(f"Unexpected manifest_schema: {mf.get('manifest_schema')}")
    entries = mf.get("entries", [])
    if len(entries) != 42:
        raise ValueError(f"Expected 42 manifest entries, got {len(entries)}")

    mismatches = 0
    for ent in entries:
        fp = RES_DIR / ent["path"]
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest target: {ent['path']}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != ent["sha256"]:
            mismatches += 1
    if mismatches:
        raise ValueError(f"SHA-256 verification failed with {mismatches} mismatches")

    study_files = sorted((RES_DIR / "studies").glob("CONN06Bv*.json"))
    if len(study_files) != 9:
        raise ValueError(f"Expected 9 study JSONs, got {len(study_files)}")

    return {
        "suite": "CONN06B",
        "revision": "CONN06B-R1",
        "n_studies": len(study_files),
        "n_manifest_entries": len(entries),
        "mismatches": mismatches,
        "status": "VERIFIED",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify Suite CONN06B (9 studies, 42 sealed files).")
    parser.add_argument("--verify", action="store_true", help="Verify all 9 studies and 42 SHA-256 entries.")
    parser.parse_args()
    res = verify_suite()
    print(
        f"Verified {res['n_studies']} studies and {res['n_manifest_entries']} "
        f"SHA-256 manifest entries (suite={res['suite']}, status={res['status']})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
