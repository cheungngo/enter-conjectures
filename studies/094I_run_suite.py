#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 094I v2.0.0 (094Iv0 + 094IvA - 094IvL, 13 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "094I"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_094I.json"
WITNESS_PATH = RESULTS_DIR / "094I_EXECUTION_WITNESS.json"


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
    witness = json.loads(WITNESS_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    grades = witness.get("study_grades", {})
    if len(grades) != 13:
        print(f"FAIL: expected 13 study grades in witness, got {len(grades)}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 094I verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 094I verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"13/13 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    witness = json.loads(WITNESS_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    grades = witness.get("study_grades", {})
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 094I v2.0.0 (094Iv0 + 094IvA - 094IvL, 13 Studies, ENTER-SIS 4.4)")
    print("-" * 88)
    print(f"  Studies graded: {len(grades)}/13 | Figures: {len(figs)}")
    for sid, g in sorted(grades.items()):
        print(f"  {sid}: {g.get('execution_grade')} / {g.get('evidence_grade')}")
    return 0


def cmd_run(enable_stage2: bool = False) -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_094i.pipeline_094I import run_programme_094i

    cache_dir = os.environ.get("EC2026_094I_CACHE_DIR", str(RESULTS_DIR / "cache"))
    out_dir = os.environ.get("EC2026_094I_OUT_DIR", str(RESULTS_DIR))
    run_programme_094i(
        repo_root=RESULTS_DIR,
        cache_dir=cache_dir,
        out_dir=out_dir,
        enable_stage2=enable_stage2,
        mount_drive=False,
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Suite 094I v2.0.0 CLI (ENTER-SIS 4.4)")
    p.add_argument("command", choices=["verify", "summary", "run"], default="verify", nargs="?")
    p.add_argument("--enable-stage2", action="store_true", help="Enable multi-GB Stage-2 heavy archive execution")
    args = p.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run(enable_stage2=args.enable_stage2)


if __name__ == "__main__":
    raise SystemExit(main())
