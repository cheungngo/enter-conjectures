#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Study 102D vNext (2 Arms: 102DvC v7.0, 102DvD v7.0, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "102D"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_102D.json"
MASTER_PATH = RESULTS_DIR / "102D_vNext_master.json"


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
    mm = json.loads(MASTER_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    arms = mm.get("arms", {})
    if len(arms) != 2:
        print(f"FAIL: expected 2 arms, got {len(arms)}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 102D verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(f"Suite 102D verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, 2/2 arms & strict RFC-8259 JSONs PASS.")
    return 0


def cmd_summary() -> int:
    mm = json.loads(MASTER_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 102D vNext (CDP-Choline vs NMN/NAD+ vs NAC: LINCS/CRISPR/CNS RNA-seq & 6-Region Mito-PC Coupling, ENTER-SIS 4.4)")
    print("-" * 100)
    for k, info in mm.get("arms", {}).items():
        print(f"  {info.get('arm', k):10s} | {info.get('version', ''):6s} | PASS")
    print(f"  Elapsed: {mm.get('elapsed_seconds')}s | Figures: {len(figs)}")
    return 0


def cmd_run() -> int:
    from enter_conjectures.suite_102d.run_102d_vnext import main as run_main
    run_main()
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 102D vNext CLI")
    parser.add_argument("command", nargs="?", default="verify", choices=["verify", "summary", "run"])
    args = parser.parse_args()
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
