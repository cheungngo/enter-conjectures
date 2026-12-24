#!/usr/bin/env python3
"""Verification & summary CLI for Programme EC-2026 Series REV001 (6-Dataset NOC Multilevel Toxicogenomics, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "REV001"
MANIFEST = RES_DIR / "SHA256_MANIFEST_REV001.json"
ALL_12 = [f"REV001v{chr(ord('A') + i)}" for i in range(12)]


def verify_suite() -> dict:
    if not MANIFEST.is_file():
        raise FileNotFoundError(f"Missing manifest: {MANIFEST}")
    mf = json.loads(MANIFEST.read_text(encoding="utf-8"))
    verified = 0
    for item in mf.get("entries", []):
        p = RES_DIR / item["path"]
        if not p.is_file():
            raise FileNotFoundError(f"Missing manifest artifact: {item['path']}")
        if hashlib.sha256(p.read_bytes()).hexdigest() != item["sha256"]:
            raise ValueError(f"SHA-256 mismatch: {item['path']}")
        verified += 1

    json_files = sorted(RES_DIR.rglob("*.json"))
    for jf in json_files:
        json.dumps(json.loads(jf.read_text(encoding="utf-8")), allow_nan=False)

    verdicts = {}
    for sid in ALL_12:
        d = json.loads((RES_DIR / sid / f"{sid}_results.json").read_text(encoding="utf-8"))
        v = d.get("verdict", "UNKNOWN")
        verdicts[v] = verdicts.get(v, 0) + 1

    return {
        "suite": "REV001",
        "status": "PASS",
        "sha256_verified": verified,
        "strict_json_count": len(json_files),
        "n_studies": len(ALL_12),
        "n_tables_csv": len(list((RES_DIR / "tables").glob("*.csv"))),
        "n_figures_png": len(list((RES_DIR / "figures").glob("*.png"))),
        "verdict_counts": verdicts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify and summarize Series REV001.")
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--summary", action="store_true")
    args = parser.parse_args()
    out = verify_suite()
    if args.summary or not args.verify:
        print(json.dumps(out, indent=2, allow_nan=False))
    else:
        print(f"Series REV001 PASS: {out['sha256_verified']} SHA-256 verified, {out['n_studies']} studies")
    return 0


if __name__ == "__main__":
    sys.exit(main())
