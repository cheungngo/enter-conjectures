#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 087G v2.0.0 (087Gv0 + 087GvA - 087GvL, 13 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "087G"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_087G.json"
SUMMARY_PATH = RESULTS_DIR / "087G_MASTER_SUMMARY.json"


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _reject_const(val: str) -> None:
    raise ValueError(f"Non-RFC8259 constant: {val}")


def cmd_verify() -> int:
    if not MANIFEST_PATH.is_file():
        print(f"FAIL: missing manifest {MANIFEST_PATH}", file=sys.stderr)
        return 1
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    entries = manifest.get("entries", [])
    if not entries:
        print("FAIL: manifest has no entries", file=sys.stderr)
        return 1
    mismatches = 0
    for ent in entries:
        target = RESULTS_DIR / ent["path"]
        if not target.is_file():
            print(f"MISSING: {ent['path']}", file=sys.stderr)
            mismatches += 1
            continue
        if _sha256(target) != ent["sha256"]:
            print(f"MISMATCH: {ent['path']}", file=sys.stderr)
            mismatches += 1
        if target.suffix == ".json":
            try:
                json.loads(target.read_text(encoding="utf-8"), parse_constant=_reject_const)
            except Exception as exc:
                print(f"STRICT JSON FAIL ({ent['path']}): {exc}", file=sys.stderr)
                mismatches += 1
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    if ms.get("n_studies_passed") != 13:
        print(f"FAIL: expected 13 passed studies, got {ms.get('n_studies_passed')}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 087G verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 087G verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"13/13 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    print("Suite 087G v2.0.0 (087Gv0 + 087GvA - 087GvL, 13 Studies, ENTER-SIS 4.4)")
    print("-" * 88)
    print(f"  Studies passed: {ms['n_studies_passed']}/13 | Figures: {ms['n_figures_generated']} | M42 genes: {ms['key_metrics']['m42_unique_genes']}")
    print(f"  Adjudications (24 hypotheses): {ms['adjudication_counts']}")
    return 0


def cmd_run() -> int:
    src_dir = REPO_ROOT / "src"
    if str(src_dir) not in sys.path:
        sys.path.insert(0, str(src_dir))
    from enter_conjectures.suite_087g.pipeline_087g import run_full_suite

    root = os.environ.get("EC2026_087G_ROOT", str(RESULTS_DIR))
    cache = os.environ.get("EC2026_087G_CACHE_DIR", str(RESULTS_DIR / "cache"))
    run_full_suite(repo_root=root, cache_dir=cache)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 087G v2.0.0 CLI (verify | summary | run)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify all SHA-256 digests, strict RFC-8259 JSONs & 13 studies offline")
    sub.add_parser("summary", help="Print structured summary of Suite 087G v2.0.0")
    sub.add_parser("run", help="Execute the Suite 087G pipeline")
    args = parser.parse_args()
    if args.cmd == "verify":
        return cmd_verify()
    if args.cmd == "summary":
        return cmd_summary()
    if args.cmd == "run":
        return cmd_run()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
