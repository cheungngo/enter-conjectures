#!/usr/bin/env python3
"""Suite REV002C (REV002C-R1 v1.0.0) CLI verifier and summary reporter."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "REV002C"


def verify_suite() -> tuple[int, int, int, list[tuple[str, str, str]]]:
    manifest = json.loads((RES_DIR / "SHA256_MANIFEST_REV002C.json").read_text(encoding="utf-8"))
    by_path = manifest.get("sha256_by_path", {})
    checksums = manifest.get("checksums", {})
    if by_path != checksums:
        raise RuntimeError("Dual-schema manifest mismatch in SHA256_MANIFEST_REV002C.json")
    for rel, expected in by_path.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch on {rel}")

    study_ids = (
        ["REV002Cv0"]
        + [f"REV002Cv{chr(c)}" for c in range(ord("A"), ord("Z") + 1)]
        + [f"REV002CvA{chr(c)}" for c in range(ord("A"), ord("N") + 1)]
    )
    rows = []
    for sid in study_ids:
        d = json.loads((RES_DIR / "results" / f"{sid}_summary.json").read_text(encoding="utf-8"))
        rows.append((sid, str(d.get("execution_grade", "")), str(d.get("scientific_verdict", ""))))

    miss = [
        json.loads(l)
        for l in (RES_DIR / "results" / "REV002C_missing_evidence_ledger.jsonl").read_text(encoding="utf-8").splitlines()
        if l.strip()
    ]
    return len(rows), len(by_path), len(miss), rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Suite REV002C (REV002C-R1 v1.0.0) verifier")
    ap.add_argument("--verify", action="store_true", help="Verify all 41 study JSONs and SHA-256 entries")
    ap.add_argument("--summary", action="store_true", help="Print per-study verdicts")
    args = ap.parse_args()
    n_studies, n_files, n_miss, rows = verify_suite()
    if args.verify or not args.summary:
        print(f"[REV002C v1.0.0] Verified {n_studies} studies and {n_files} SHA-256 manifest entries (missing_evidence_records={n_miss})")
    if args.summary:
        for sid, grade, verdict in rows:
            print(f"  {sid}: {grade} / {verdict}")


if __name__ == "__main__":
    main()
