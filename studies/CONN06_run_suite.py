#!/usr/bin/env python3
"""Suite CONN06 (CONN06-R1 v1.0.0) CLI verifier and summary reporter."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "CONN06"


def verify_suite() -> tuple[int, int, int, list[tuple[str, str, int]]]:
    manifest = json.loads((RES_DIR / "SHA256_MANIFEST_CONN06.json").read_text(encoding="utf-8"))
    by_path = manifest.get("sha256_by_path", {})
    checksums = manifest.get("checksums", {})
    if by_path != checksums:
        raise RuntimeError("Dual-schema manifest mismatch in SHA256_MANIFEST_CONN06.json")
    for rel, expected in by_path.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch on {rel}")

    study_ids = ["CONN06v0", "CONN06vA", "CONN06vB", "CONN06vC", "CONN06vD", "CONN06vE", "CONN06vF", "CONN06vG", "CONN06vH"]
    rows = []
    for sid in study_ids:
        d = json.loads((RES_DIR / "studies" / f"{sid}.json").read_text(encoding="utf-8"))
        bm = int(d.get("bot_MISS_count", 0) or 0)
        rows.append((sid, str(d.get("status", "")), bm))
    vh = json.loads((RES_DIR / "studies" / "CONN06vH.json").read_text(encoding="utf-8"))
    total_bm = int(vh.get("bot_MISS_count", 0) or 0)
    return len(rows), len(by_path), total_bm, rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Suite CONN06 (CONN06-R1 v1.0.0) verifier")
    ap.add_argument("--verify", action="store_true", help="Verify all 9 study JSONs and 43 SHA-256 entries")
    ap.add_argument("--summary", action="store_true", help="Print per-study statuses")
    args = ap.parse_args()
    n_studies, n_files, total_bm, rows = verify_suite()
    if args.verify or not args.summary:
        print(f"[CONN06 v1.0.0] Verified {n_studies} studies and {n_files} SHA-256 manifest entries (total bot_MISS={total_bm})")
    if args.summary:
        for sid, status, bm in rows:
            print(f"  {sid}: {status} (bot_MISS={bm})")


if __name__ == "__main__":
    main()
