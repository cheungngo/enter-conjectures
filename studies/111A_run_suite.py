#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 111A (111Av0 + 111AvA-111AvL, Revision 111A-R2, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "111A"


def cmd_summary() -> int:
    cl = pd.read_csv(RESULTS_DIR / "111A_CLAIM_CLOSURE.csv")
    bm = json.loads((RESULTS_DIR / "111A_BOT_MISS_LEDGER.json").read_text(encoding="utf-8"))
    print(f"Suite 111A (Revision 111A-R2, ENTER-SIS 4.4) — 13 studies, {len(cl)} claims, {bm.get('n_entries', 0)} bot_MISS witnesses")
    for _, r in cl.iterrows():
        print(f"  {str(r['claim_id']):6s} | {str(r['two_axis_grade']):5s} | E={float(r['E_score_100']):5.1f} | {r['adjudication_status']}")
    return 0


def cmd_verify() -> int:
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_111A.json").read_text(encoding="utf-8"))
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
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 111A CLI")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
