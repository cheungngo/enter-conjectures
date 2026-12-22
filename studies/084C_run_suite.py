#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 084C v2.0.0 (084CvA - 084CvT, 20 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "084C"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_084C.json"
LEDGER_PATH = RESULTS_DIR / "084C_EVIDENCE_LEDGER.csv"
SUITE_PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_084c"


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
    ev = pd.read_csv(LEDGER_PATH)
    if len(ev) != 20:
        print(f"FAIL: expected 20 studies in ledger, got {len(ev)}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 084C verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 084C verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"20/20 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    print("Suite 084C v2.0.0 (084CvA - 084CvT, 20 Studies, ENTER-SIS 4.4, enter-genomics)")
    print("-" * 92)
    ev = pd.read_csv(LEDGER_PATH)
    for _, row in ev.iterrows():
        print(f"  {row['study_id']:<8} | {row['grade']:<3} | {row['status']:<34} | {str(row['title'])[:44]}")
    return 0


def cmd_run() -> int:
    script = SUITE_PKG_DIR / "run_all_084c.py"
    print(f"[084C] Running {script.name} ...")
    subprocess.run([sys.executable, str(script)], check=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 084C v2.0.0 CLI (verify | summary | run)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify all SHA-256 digests, strict RFC-8259 JSONs & 20-study ledger offline")
    sub.add_parser("summary", help="Print structured summary of all 20 Suite 084C studies")
    sub.add_parser("run", help="Execute the Suite 084C master orchestrator")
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
