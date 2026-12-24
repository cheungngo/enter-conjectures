#!/usr/bin/env python3
"""CLI wrapper for Suite REV001B (REV001B-R1 v1.0.0, 33 live NOC studies)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "REV001B"
MANIFEST = RES_DIR / "SHA256_MANIFEST_REV001B.json"


def verify_manifest() -> int:
    if not MANIFEST.is_file():
        print(f"ERROR: missing manifest {MANIFEST}", file=sys.stderr)
        return 1
    data = json.loads(MANIFEST.read_text(encoding="utf-8"))
    if data.get("manifest_schema") != "ENTER-SHA256-MANIFEST/2.0":
        print("ERROR: unexpected manifest schema", file=sys.stderr)
        return 1
    entries = data.get("entries", [])
    bad = 0
    for item in entries:
        fp = REPO_ROOT / item["path"]
        if not fp.is_file():
            print(f"MISSING: {item['path']}", file=sys.stderr)
            bad += 1
            continue
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != item["sha256"]:
            print(f"MISMATCH: {item['path']}", file=sys.stderr)
            bad += 1
    if bad:
        print(f"FAIL: {bad}/{len(entries)} files failed SHA-256 verification", file=sys.stderr)
        return 1
    print(f"OK: {len(entries)}/{len(entries)} Suite REV001B files verified (ENTER-SHA256-MANIFEST/2.0)")
    return 0


def print_summary() -> int:
    t5 = json.loads((RES_DIR / "track5_summary.json").read_text(encoding="utf-8"))
    print("Suite REV001B (REV001B-R1 v1.0.0) — 33 Studies (REV001Bv0 + REV001BvA-REV001BvAF)")
    print(f"  864-Slot Atlas: {t5['vAF_atlas_observed_slots']}/{t5['vAF_atlas_total_slots']} observed | "
          f"{t5['vAF_atlas_bot_miss_not_profiled']} bot_MISS [NOT_PROFILED] | {t5['vAF_atlas_bot_miss_unmapped']} unmapped")
    print(f"  48 Hypotheses: {t5['vAF_48_hypotheses_verdicts']}")
    print(f"  Knowledge Graph: {t5['vAD_kg_nodes']} nodes, {t5['vAD_kg_edges']} empirical edges | Figures: {t5['vAF_n_figures']}")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite REV001B verification and summary CLI")
    parser.add_argument("--verify", action="store_true", help="Verify dual-schema SHA-256 manifest")
    parser.add_argument("--summary", action="store_true", help="Print live empirical summary")
    args = parser.parse_args()
    rc = 0
    if args.verify or not args.summary:
        rc |= verify_manifest()
    if args.summary or not args.verify:
        rc |= print_summary()
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
