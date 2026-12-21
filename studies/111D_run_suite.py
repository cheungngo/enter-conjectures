#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 111D (111DvA-111DvX, Revision 111D-R1, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "111D"


def cmd_summary() -> int:
    ms = json.loads((RESULTS_DIR / "111D_master_summary.json").read_text(encoding="utf-8"))
    df_c = pd.read_csv(RESULTS_DIR / "111D_48_claims_adjudication.csv")
    df_bm = pd.read_csv(RESULTS_DIR / "111D_BOT_MISS.csv")
    print(f"Suite 111D (Revision 111D-R1, ENTER-SIS 4.4) — {ms['n_studies_completed']} studies, {ms['n_figures_generated']} figures, {len(df_c)} claims, {len(df_bm)} bot_MISS boundaries")
    print("  Claim outcomes:", ms["claims_outcome_counts"])
    return 0


def cmd_verify() -> int:
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST_111D.json").read_text(encoding="utf-8"))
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
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 111D CLI (111D-R1)")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
