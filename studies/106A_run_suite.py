#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 106A vNext (106AvA v8.0 - 106AvF v5.0, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "106A"
ARMS = [
    ("106AvA_v8", "106AvA_v8.0"),
    ("106AvB_v4", "106AvB_v4.0"),
    ("106AvC_v4", "106AvC_v4.0"),
    ("106AvD_v4", "106AvD_v4.0"),
    ("106AvE_v4", "106AvE_v4.0"),
    ("106AvF_v5", "106AvF_v5.0"),
]


def cmd_summary() -> int:
    figs = sorted((RESULTS_DIR / "figures").glob("*.png"))
    print(f"Suite 106A vNext (ENTER-SIS 4.4) — {len(ARMS)} studies (106AvA v8.0 - 106AvF v5.0), {len(figs)} figures")
    for arm_dir, prefix in ARMS:
        w = json.loads((RESULTS_DIR / arm_dir / f"{prefix}_execution_witness.json").read_text(encoding="utf-8"))
        print(f"  {w['study_id']:6s} {w['version']:4s} | {w['validation']:6s} | {w['execution_mode']} | outputs={w['n_outputs_hashed']}")
    return 0


def cmd_verify() -> int:
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_106A.json").read_text(encoding="utf-8"))
    files = man.get("files", [])
    ok, bad = 0, 0
    for rec in files:
        rel = rec["relative_path"]
        p = RESULTS_DIR / rel
        if not p.is_file():
            print(f"MISSING: {rel}")
            bad += 1
            continue
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != rec["sha256"]:
            print(f"MISMATCH: {rel}")
            bad += 1
        else:
            ok += 1
    print(f"SHA-256 verification: {ok} OK, {bad} FAILED (total={len(files)})")
    return 0 if bad == 0 else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 106A vNext CLI")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
