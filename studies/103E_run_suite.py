#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 103E vNext (103EvA v9.0 - 103EvG v4.0, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "103E"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_103E.json"
SUITE_PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_103e"

ARM_DIRS = (
    ("103EvA", "103EvA_v9", "arm_103eva_v9.py"),
    ("103EvB", "103EvB_v4", "arm_103evb_v4.py"),
    ("103EvC", "103EvC_v7", "arm_103evc_v7.py"),
    ("103EvD", "103EvD_v10", "arm_103evd_v10.py"),
    ("103EvE", "103EvE_v5", "arm_103eve_v5.py"),
    ("103EvF", "103EvF_v4", "arm_103evf_v4.py"),
    ("103EvG", "103EvG_v4", "arm_103evg_v4.py"),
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
        actual = _sha256(target)
        if actual != ent["sha256"]:
            print(f"MISMATCH: {ent['path']}", file=sys.stderr)
            mismatches += 1
    # Verify all 7 witnesses
    witnesses_ok = 0
    for arm_id, arm_folder, _ in ARM_DIRS:
        wfiles = list((RESULTS_DIR / arm_folder).glob("*_execution_witness.json"))
        if not wfiles:
            print(f"MISSING WITNESS: {arm_id}", file=sys.stderr)
            mismatches += 1
            continue
        w = json.loads(wfiles[0].read_text(encoding="utf-8"))
        wbody = w.get("witness", {})
        if (
            w.get("schema") == "ENTER-EXECUTION-WITNESS/1.0"
            and w.get("bar_increment") == 0
            and w.get("public_data_only") is True
            and wbody.get("execution_status") == "COMPLETED"
            and wbody.get("validation_status") == "VALIDATED"
            and wbody.get("eligible_for_evidence_integration") is True
        ):
            witnesses_ok += 1
        else:
            print(f"INVALID WITNESS: {arm_id}", file=sys.stderr)
            mismatches += 1
    if mismatches:
        print(f"Suite 103E verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 103E verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"{witnesses_ok}/7 ENTER-EXECUTION-WITNESS/1.0 witnesses COMPLETED & VALIDATED."
    )
    return 0


def cmd_summary() -> int:
    print("Suite 103E vNext (103EvA v9.0 - 103EvG v4.0, ENTER-SIS 4.4, enter-genomics v0.10.0)")
    print("-" * 88)
    for arm_id, arm_folder, _ in ARM_DIRS:
        sfile = next((RESULTS_DIR / arm_folder).glob("*_summary.json"))
        s = json.loads(sfile.read_text(encoding="utf-8"))
        arm_label = s.get("arm", arm_id)
        bar = s.get("bar_increment", 0)
        print(f"  {arm_label:<14} | bar_increment={bar} | keys={len(s)}")
    return 0


def cmd_run(arm: str | None) -> int:
    targets = ARM_DIRS if arm is None else [a for a in ARM_DIRS if a[0].lower() == arm.lower()]
    if not targets:
        print(f"Unknown arm: {arm}. Choose one of: {[a[0] for a in ARM_DIRS]}", file=sys.stderr)
        return 2
    for arm_id, _, script_name in targets:
        script = SUITE_PKG_DIR / script_name
        print(f"[103E] Running {arm_id} ({script.name}) ...")
        subprocess.run([sys.executable, str(script)], check=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 103E vNext CLI (verify | summary | run)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify all 58 SHA-256 digests and 7 execution witnesses offline")
    sub.add_parser("summary", help="Print structured summary of all 7 Suite 103E vNext arms")
    p_run = sub.add_parser("run", help="Execute one or all Suite 103E arm scripts")
    p_run.add_argument("--arm", default=None, help="Optional arm ID (103EvA..103EvG)")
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
