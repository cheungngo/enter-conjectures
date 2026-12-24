#!/usr/bin/env python3
"""Suite CONN05 (CONN05-R1 v1.0.0) CLI verifier and summary reporter."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "CONN05"


def verify_suite() -> tuple[int, int, int, list[tuple[str, str, int]]]:
    manifest = json.loads((RES_DIR / "SHA256_MANIFEST_CONN05.json").read_text(encoding="utf-8"))
    by_path = manifest.get("sha256_by_path", {})
    checksums = manifest.get("checksums", {})
    if by_path != checksums:
        raise RuntimeError("Dual-schema manifest mismatch in SHA256_MANIFEST_CONN05.json")
    for rel, expected in by_path.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            raise FileNotFoundError(f"Missing manifest file: {rel}")
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            raise RuntimeError(f"SHA-256 mismatch on {rel}")

    study_ids = ["CONN05v0", "CONN05vA", "CONN05vB", "CONN05vC", "CONN05vD", "CONN05vE", "CONN05vF", "CONN05vG"]
    rows = []
    for sid in study_ids:
        d = json.loads((RES_DIR / "studies" / f"{sid}.json").read_text(encoding="utf-8"))
        bm = len(d.get("bot_miss_tokens", [])) if isinstance(d.get("bot_miss_tokens"), list) else 0
        rows.append((sid, str(d.get("verdict", "")), bm))
    vg = json.loads((RES_DIR / "studies" / "CONN05vG.json").read_text(encoding="utf-8"))
    total_bm = int(vg.get("n_bot_miss_total", 0))
    return len(rows), len(by_path), total_bm, rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Suite CONN05 (CONN05-R1 v1.0.0) verifier")
    ap.add_argument("--verify", action="store_true", help="Verify all 8 study JSONs and 31 SHA-256 entries")
    ap.add_argument("--summary", action="store_true", help="Print per-study verdicts")
    args = ap.parse_args()
    n_studies, n_files, total_bm, rows = verify_suite()
    if args.verify or not args.summary:
        print(f"[CONN05 v1.0.0] Verified {n_studies} studies and {n_files} SHA-256 manifest entries (total bot_MISS={total_bm})")
    if args.summary:
        for sid, verdict, bm in rows:
            print(f"  {sid}: {verdict} (bot_MISS={bm})")


if __name__ == "__main__":
    main()
