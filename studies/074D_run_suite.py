#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 074D v5.0 (074DvB - 074DvF, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "074D"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_074D.json"
SUITE_PKG_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_074d"

ARMS = (
    ("074DvB", "074DvB_data/output_v5/074DvB_v5_synapse_ledger_export.json", "arm_074dvb_v5.py"),
    ("074DvC", "074DvC_data/output_v5/074DvC_v5_synapse_ledger_export.json", "arm_074dvc_v5.py"),
    ("074DvD", "074DvD_data/output_v5/074DvD_v5_synapse_ledger_export.json", "arm_074dvd_v5.py"),
    ("074DvE", "074DvE_data/output_v5/074DvE_v5_synapse_ledger_export.json", "arm_074dve_v5.py"),
    ("074DvF", "074DvF_data/output_v5/074DvF_v5_synapse_ledger_export.json", "arm_074dvf_v5.py"),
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
    ledgers_ok = 0
    for arm_id, rel_ledger, _ in ARMS:
        lf = RESULTS_DIR / rel_ledger
        if not lf.is_file():
            print(f"MISSING LEDGER: {arm_id}", file=sys.stderr)
            mismatches += 1
            continue
        d = json.loads(lf.read_text(encoding="utf-8"))
        gov = d.get("governance", {})
        grade = d.get("two_axis_grade", {})
        if (
            d.get("enter_sis_version") == "4.4"
            and gov.get("bar_increment") == 0
            and gov.get("strict_rfc8259_json") is True
            and gov.get("missing_as_zero") is False
            and grade.get("composite_grade") == "S1 / A+"
        ):
            ledgers_ok += 1
        else:
            print(f"INVALID LEDGER: {arm_id}", file=sys.stderr)
            mismatches += 1
    if mismatches:
        print(f"Suite 074D verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 074D verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"{ledgers_ok}/5 ENTER-SIS 4.4 synapse ledgers (S1 / A+) PASS."
    )
    return 0


def cmd_summary() -> int:
    print("Suite 074D v5.0 (074DvB - 074DvF, ENTER-SIS 4.4, enter-genomics)")
    print("-" * 88)
    for arm_id, rel_ledger, _ in ARMS:
        d = json.loads((RESULTS_DIR / rel_ledger).read_text(encoding="utf-8"))
        g = d.get("two_axis_grade", {})
        print(f"  {arm_id:<8} | {d.get('version',''):<6} | {g.get('composite_grade',''):<8} | {g.get('key_statistic','')[:64]}")
    return 0


def cmd_run(arm: str | None) -> int:
    targets = ARMS if arm is None else [a for a in ARMS if a[0].lower() == arm.lower()]
    if not targets:
        print(f"Unknown arm: {arm}. Choose one of: {[a[0] for a in ARMS]}", file=sys.stderr)
        return 2
    for arm_id, _, script_name in targets:
        script = SUITE_PKG_DIR / script_name
        print(f"[074D] Running {arm_id} ({script.name}) ...")
        subprocess.run([sys.executable, str(script)], check=True)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 074D v5.0 CLI (verify | summary | run)")
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("verify", help="Verify all SHA-256 digests and 5 synapse ledgers offline")
    sub.add_parser("summary", help="Print structured summary of all 5 Suite 074D v5.0 arms")
    p_run = sub.add_parser("run", help="Execute one or all Suite 074D arm scripts")
    p_run.add_argument("--arm", default=None, help="Optional arm ID (074DvB..074DvF)")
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
