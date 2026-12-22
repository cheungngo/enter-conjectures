#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 107B-R2 (36 Live Studies: 107Bv0 + 107BvA-107BvAI, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

RESULTS_DIR = REPO_ROOT / "results" / "107B"
MANIFEST_PATH = RESULTS_DIR / "SHA256_MANIFEST_107B.json"
ATLAS_PATH = RESULTS_DIR / "107B_evidence_atlas.json"
WITNESS_PATH = RESULTS_DIR / "EXECUTION_WITNESS_107B.json"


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
    atlas = json.loads(ATLAS_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    scorecard = atlas.get("arm_scorecard", [])
    if len(scorecard) != 36:
        print(f"FAIL: expected 36 arms, got {len(scorecard)}", file=sys.stderr)
        mismatches += 1
    if mismatches:
        print(f"Suite 107B verification FAILED ({mismatches} issues).", file=sys.stderr)
        return 1
    print(f"Suite 107B verification PASSED: {len(entries)}/{len(entries)} SHA-256 digests verified, 36/36 arms & strict RFC-8259 JSONs PASS.")
    return 0


def cmd_summary() -> int:
    atlas = json.loads(ATLAS_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    witness = json.loads(WITNESS_PATH.read_text(encoding="utf-8"), parse_constant=_reject_const)
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print("Suite 107B-R2 (36 Live Studies: Neurosteroid Withdrawal, Valproate Mechanism & HDAC-Sparing Atlas, ENTER-SIS 4.4)")
    print("-" * 100)
    for row in atlas.get("arm_scorecard", []):
        print(f"  {row.get('arm_id', ''):8s} | {row.get('status', ''):4s} | exec={row.get('execution_grade', ''):2s} | finding={row.get('finding_grade', '')}")
    print(f"  Status: {witness.get('status')} | Arms Passed: {witness.get('n_arms_passed')}/36 | Figures: {len(figs)}")
    return 0


def cmd_run(tracks: list[str]) -> int:
    from enter_conjectures.suite_107b.track0_backbone import run_track0
    from enter_conjectures.suite_107b.track1_genetics import run_track1
    from enter_conjectures.suite_107b.track2_human_expr import run_track2
    from enter_conjectures.suite_107b.track3_neurosteroid import run_track3
    from enter_conjectures.suite_107b.track4_developmental import run_track4
    from enter_conjectures.suite_107b.track5_pharmacology_lincs import run_track5
    from enter_conjectures.suite_107b.track6_safety_repurposing import run_track6
    from enter_conjectures.suite_107b.track7_8_atlas_publish import run_tracks_7_8

    dispatch = {
        "0": run_track0,
        "1": run_track1,
        "2": run_track2,
        "3": run_track3,
        "4": run_track4,
        "5": run_track5,
        "6": run_track6,
        "78": run_tracks_7_8,
    }
    out = {}
    for t in tracks:
        out[f"track_{t}"] = dispatch[t]()
    print(json.dumps({"status": "COMPLETED", "tracks": list(out.keys())}, indent=2, allow_nan=False))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 107B-R2 CLI")
    parser.add_argument("command", nargs="?", default="verify", choices=["verify", "summary", "run"])
    parser.add_argument(
        "--tracks",
        nargs="+",
        default=["0", "2", "3", "4", "1", "5", "6", "78"],
        choices=["0", "1", "2", "3", "4", "5", "6", "78"],
        help="Tracks to execute when command is run",
    )
    args = parser.parse_args()
    if args.command == "verify":
        return cmd_verify()
    if args.command == "summary":
        return cmd_summary()
    return cmd_run(args.tracks)


if __name__ == "__main__":
    raise SystemExit(main())
