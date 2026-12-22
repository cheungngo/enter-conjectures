#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 082A vNext (082AvB v10.0 - 082AvG v5.0, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "082A"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_082A.json"
SUITE_PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_082a"

ARMS = (
    ("082AvB", "082AvB_witness.json", "arm_082avb_v10.py"),
    ("082AvC", "082AvC_witness.json", "arm_082avc_v5.py"),
    ("082AvD", "082AvD_witness.json", "arm_082avd_v6.py"),
    ("082AvE", "082AvE_witness.json", "arm_082ave_v8.py"),
    ("082AvF", "082AvF_witness.json", "arm_082avf_v6.py"),
    ("082AvG", "082AvG_witness.json", "arm_082avg_v5.py"),
)


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def cmd_verify() -> int:
    if not MANIFEST_PATH.is_file():
        print(f"FAIL: missing manifest {MANIFEST_PATH}", file=sys.stderr)
        return 1
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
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
    witnesses_ok = 0
    for arm_id, wname, _ in ARMS:
        wf = RESULTS_DIR / wname
        if not wf.is_file():
            print(f"MISSING WITNESS: {arm_id}", file=sys.stderr)
            mismatches += 1
            continue
        w = json.loads(wf.read_text(encoding="utf-8"))
        locks = w.get("epistemic_locks", {})
        gates = w.get("gates", {})
        if (
            w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0"
            and locks.get("PUBLIC_DATA_ONLY") is True
            and locks.get("BAR_INCREMENT") == 0
            and locks.get("bot_MISS_neq_zero") is True
            and bool(gates)
            and all(bool(v) for v in gates.values())
        ):
            witnesses_ok += 1
        else:
            print(f"INVALID WITNESS: {arm_id}", file=sys.stderr)
            mismatches += 1
    if mismatches:
        print(f"Suite 082A verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 082A verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"{witnesses_ok}/6 ENTER-EXECUTION-WITNESS/1.0 witnesses (4/4 gates) PASS."
    )
    return 0


def cmd_summary() -> int:
    print("Suite 082A vNext (082AvB v10.0 - 082AvG v5.0, ENTER-SIS 4.4, enter-genomics v0.10.0)")
    print("-" * 88)
    for arm_id, wname, _ in ARMS:
        w = json.loads((RESULTS_DIR / wname).read_text(encoding="utf-8"))
        gates = w.get("gates", {})
        passed = sum(1 for v in gates.values() if v)
        print(f"  {arm_id:<8} | {w.get('version',''):<22} | gates={passed}/{len(gates)} | outputs={len(w.get('outputs',[]))}")
    return 0


def cmd_run(arm: str | None) -> int:
    targets = ARMS if arm is None else [a for a in ARMS if a[0].lower() == arm.lower()]
    if not targets:
        print(f"Unknown arm: {arm}. Choose one of: {[a[0] for a in ARMS]}", file=sys.stderr)
        return 2
    for arm_id, _, script_name in targets:
        script = SUITE_PKG_DIR / script_name
        print(f"[082A] Running {arm_id} ({script.name}) ...")
        subprocess.run([sys.executable, str(script)], check=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 082A vNext CLI (verify | summary | run)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify all 34 SHA-256 digests and 6 execution witnesses offline")
    sub.add_parser("summary", help="Print structured summary of all 6 Suite 082A vNext arms")
    p_run = sub.add_parser("run", help="Execute one or all Suite 082A arm scripts")
    p_run.add_argument("--arm", default=None, help="Optional arm ID (082AvB..082AvG)")
    args = parser.parse_args()
    if args.cmd == "verify":
        return cmd_verify()
    if args.cmd == "summary":
        return cmd_summary()
    if args.cmd == "run":
        return cmd_run(args.arm)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
