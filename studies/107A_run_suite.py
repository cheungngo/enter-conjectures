#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 107A vNext (107AvA v8.0 - 107AvF v5.0, 6 Arms, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "107A"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_107A.json"
MASTER_PATH = RESULTS_DIR / "107A_vNext_master_manifest.json"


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
    master = json.loads(MASTER_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    arms = master.get("arms", {})
    if len(arms) != 6 or not all(v.get("status") == "PASS" for v in arms.values()):
        print(f"FAIL: expected 6 PASS arms in master manifest, got {arms}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 107A verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 107A verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"6/6 arms & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    master = json.loads(MASTER_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    arms = master.get("arms", {})
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 107A vNext (107AvA v8.0 - 107AvF v5.0, 6 Arms, ENTER-SIS 4.4)")
    print("-" * 88)
    print(f"  Arms passed: {sum(1 for v in arms.values() if v.get('status') == 'PASS')}/6 | Figures: {len(figs)}")
    for sid, info in sorted(arms.items()):
        print(f"  {sid}: {info.get('version')} | {info.get('status')}")
    return 0


def cmd_run() -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_107a.pipeline_107a import main as run_pipeline

    run_pipeline()
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Suite 107A vNext CLI (ENTER-SIS 4.4)")
    p.add_argument("command", choices=["verify", "summary", "run"], default="verify", nargs="?")
    args = p.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
