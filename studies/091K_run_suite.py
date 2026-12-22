#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 091K v2.0 (091Kv0 + 091KvA - 091KvX, 25 Studies, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "091K"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_091K.json"
SUMMARY_PATH = RESULTS_DIR / "091K_MASTER_SUMMARY.json"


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
    if ms.get("studies_completed") != "25 / 25":
        print(f"FAIL: expected '25 / 25' studies_completed, got {ms.get('studies_completed')}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 091K verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(
        f"Suite 091K verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, "
        f"25/25 studies & strict RFC-8259 JSONs PASS."
    )
    return 0


def cmd_summary() -> int:
    ms = json.loads(SUMMARY_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 091K v2.0.0 (091Kv0 + 091KvA - 091KvX, 25 Studies, ENTER-SIS 4.4)")
    print("-" * 88)
    print(
        f"  Studies completed: {ms.get('studies_completed')} | "
        f"Claims: {ms.get('claims_adjudicated')} | "
        f"bot_MISS: {ms.get('total_bot_miss_sentinels')} | Figures: {len(figs)}"
    )
    print(f"  Evidence Atlas: {ms.get('evidence_atlas')}")
    return 0


def cmd_run(studies: list[str] | None = None) -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    import importlib

    all_ids = ["091Kv0"] + [f"091Kv{chr(c)}" for c in range(ord("A"), ord("Y"))]
    selected = studies if studies else all_ids
    for sid in selected:
        suffix = sid.replace("091Kv", "").lower()
        mod = importlib.import_module(f"enter_conjectures.suite_091k.study_v{suffix}")
        fn = getattr(mod, f"run_091kv{suffix}")
        env = fn()
        print(f"  {sid}: status={env.get('status')}")
    return 0


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="Suite 091K v2.0 CLI (ENTER-SIS 4.4)")
    p.add_argument("command", choices=["verify", "summary", "run"], default="verify", nargs="?")
    p.add_argument("--studies", nargs="*", default=None, help="Optional subset of study IDs for run")
    args = p.parse_args(argv)
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run(args.studies)


if __name__ == "__main__":
    raise SystemExit(main())
