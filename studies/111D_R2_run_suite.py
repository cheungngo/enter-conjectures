#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 111D-R2 (--summary / --verify)."""
from __future__ import annotations
import argparse, hashlib, json, sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "111D_R2"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_111D_R2.json"

def verify_manifest() -> int:
    data = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    bad = 0
    for rel, expected in data["sha256"].items():
        fp = REPO_ROOT / rel
        if not fp.exists():
            print(f"MISSING: {rel}")
            bad += 1
            continue
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != expected:
            print(f"MISMATCH: {rel}")
            bad += 1
    if bad == 0:
        print(f"PASS: {len(data['sha256'])}/{len(data['sha256'])} SHA-256 files verified for 111D-R2.")
        return 0
    print(f"FAIL: {bad} file(s) failed SHA-256 verification.")
    return 1

def show_summary() -> int:
    master = sorted(RESULTS_DIR.glob("*master*.json"))[0]
    d = json.loads(master.read_text(encoding="utf-8"))
    print(f"Suite: {d.get('suite_id')} | Version: {d.get('version')} | Studies: {d.get('n_studies')} | Claims: {d.get('n_claims')}")
    print(f"enter-genomics verified: {d.get('n_enter_genomics_packages')}/11")
    return 0

def main() -> int:
    ap = argparse.ArgumentParser(description="CLI for 111D-R2")
    ap.add_argument("--verify", action="store_true", help="Verify dual-schema SHA-256 manifest")
    ap.add_argument("--summary", action="store_true", help="Print suite summary")
    args = ap.parse_args()
    if args.verify:
        return verify_manifest()
    return show_summary()

if __name__ == "__main__":
    raise SystemExit(main())
