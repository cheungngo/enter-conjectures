#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 104B v2.0 (104Bv0 + 104BvA - 104BvX, 25 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "104B"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_104B.json"
SUMMARY_PATH = RESULTS_DIR / "104B_MASTER_SUMMARY.json"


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
    if ms.get("studies_completed") != 25:
        print(f"FAIL: expected 25 studies_completed, got {ms.get('studies_completed')}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 104B verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 104B verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"25/25 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 104B v2.0.0 (104Bv0 + 104BvA - 104BvX, 25 Studies, ENTER-SIS 4.4)")
    print("-" * 88)
    print(
        f"  Studies completed: {ms.get('studies_completed')}/25 | "
        f"Atlas targets: {ms.get('atlas_targets_graded')} | "
        f"bot_MISS: {ms.get('bot_miss_count')} | Figures: {len(figs)}"
    )
    print(f"  Biological grade distribution: {ms.get('biological_grade_distribution')}")
    return 0


def cmd_run() -> int:
    os.environ.setdefault("SUITE_104B_WORK", str(RESULTS_DIR))
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_104b import (
        study_v0,
        track1_genetics,
        track2_fatigue,
        track3_brain,
        track4_pharma_clinical,
        track5_cgr_mechanisms,
        track6_integration,
        figures,
    )

    study_v0.run_104bv0()
    track1_genetics.run_all()
    track2_fatigue.run_all()
    track3_brain.run_all()
    track4_pharma_clinical.run_all()
    track5_cgr_mechanisms.run_all()
    track6_integration.run_all()
    figures.generate_all_figures()
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Suite 104B v2.0 CLI (ENTER-SIS 4.4)")
    p.add_argument("command", choices=["verify", "summary", "run"], default="verify", nargs="?")
    args = p.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
