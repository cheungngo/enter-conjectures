#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 104A vNext (104AvA v9.0 - 104AvE v6.0, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "104A"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_104A.json"
SUITE_PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_104a"

ARMS = (
    ("104AvA", "104AvA/104AvA_v9.0_execution_witness.json", "104AvA/104AvA_v9_summary.json", "arm_104ava_v9.py"),
    ("104AvB", "104AvB/104AvB_v6.0_execution_witness.json", "104AvB/104AvB_v6_summary.json", "arm_104avb_v6.py"),
    ("104AvC", "104AvC/104AvC_v6.0_execution_witness.json", "104AvC/104AvC_v6_summary.json", "arm_104avc_v6.py"),
    ("104AvD", "104AvD/104AvD_v6.0_execution_witness.json", "104AvD/104AvD_v6_summary.json", "arm_104avd_v6.py"),
    ("104AvE", "104AvE/104AvE_v6.0_execution_witness.json", "104AvE/104AvE_v6_summary.json", "arm_104ave_v6.py"),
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
    for arm_id, rel_w, _, _ in ARMS:
        wf = RESULTS_DIR / rel_w
        if not wf.is_file():
            print(f"MISSING WITNESS: {arm_id}", file=sys.stderr)
            mismatches += 1
            continue
        w = json.loads(wf.read_text(encoding="utf-8"))
        wt = w.get("witness", {})
        if (
            w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0"
            and w.get("enter_sis_target") == "4.4"
            and w.get("bar_increment") == 0
            and w.get("public_data_only") is True
            and wt.get("execution_status") == "COMPLETED"
            and wt.get("validation_status") == "VALIDATED"
            and wt.get("eligible_for_evidence_integration") is True
        ):
            witnesses_ok += 1
        else:
            print(f"INVALID WITNESS: {arm_id}", file=sys.stderr)
            mismatches += 1
    if mismatches:
        print(f"Suite 104A verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 104A verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"{witnesses_ok}/5 ENTER-EXECUTION-WITNESS/1.0 witnesses PASS."
    )
    return 0


def cmd_summary() -> int:
    print("Suite 104A vNext (104AvA v9.0 - 104AvE v6.0, ENTER-SIS 4.4, enter-genomics v0.10.0)")
    print("-" * 88)
    for arm_id, rel_w, rel_s, _ in ARMS:
        w = json.loads((RESULTS_DIR / rel_w).read_text(encoding="utf-8"))
        s = json.loads((RESULTS_DIR / rel_s).read_text(encoding="utf-8"))
        wt = w.get("witness", {})
        print(
            f"  {arm_id:<8} | {w.get('arm_version',''):<6} | {wt.get('validation_status',''):<10} "
            f"| keys={len(s)}"
        )
    return 0


def cmd_run(arm: str | None) -> int:
    targets = ARMS if arm is None else [a for a in ARMS if a[0].lower() == arm.lower()]
    if not targets:
        print(f"Unknown arm: {arm}. Choose one of: {[a[0] for a in ARMS]}", file=sys.stderr)
        return 2
    for arm_id, _, _, script_name in targets:
        script = SUITE_PKG_DIR / script_name
        print(f"[104A] Running {arm_id} ({script.name}) ...")
        subprocess.run([sys.executable, str(script)], check=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 104A vNext CLI (verify | summary | run)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify all 44 SHA-256 digests and 5 execution witnesses offline")
    sub.add_parser("summary", help="Print structured summary of all 5 Suite 104A vNext arms")
    p_run = sub.add_parser("run", help="Execute one or all Suite 104A arm scripts")
    p_run.add_argument("--arm", default=None, help="Optional arm ID (104AvA..104AvE)")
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
