#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 110B (110Bv0 + 110BvA-110BvL, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "110B"


def cmd_summary() -> int:
    ms_path = RESULTS_DIR / "110B_MASTER_SUMMARY.json"
    ms = json.loads(ms_path.read_text(encoding="utf-8"))
    rows = ms.get("evidence_matrix", [])
    print(f"Suite 110B (ENTER-SIS 4.4) — {len(rows)} studies completed")
    for r in rows:
        print(
            f"  {r['study_id']:6s} | Track {str(r.get('track', '-')):3s} | "
            f"{r.get('status', ''):26s} | E={r.get('evidence_score', 0):6.2f} | "
            f"Grade={r.get('evidence_grade', ''):10s} | {r.get('verdict', '')}"
        )
    return 0


def cmd_verify() -> int:
    man_path = RESULTS_DIR / "SHA256_MANIFEST_110B.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
    files_map = man.get("files", {})
    ok, bad = 0, 0
    for rel, expected in files_map.items():
        p = RESULTS_DIR / rel
        if not p.is_file():
            print(f"MISSING: {rel}")
            bad += 1
            continue
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        if actual != expected:
            print(f"MISMATCH: {rel}")
            bad += 1
        else:
            ok += 1
    print(f"SHA-256 verification: {ok} OK, {bad} FAILED (total={len(files_map)})")
    return 0 if bad == 0 else 1


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 110B CLI")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
