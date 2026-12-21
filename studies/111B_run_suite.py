#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 111B (111BvA-111BvL, v2.2.0, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "111B"


def cmd_summary() -> int:
    ev = pd.read_csv(RESULTS_DIR / "111B_EVIDENCE_LEDGER.csv")
    bm = pd.read_csv(RESULTS_DIR / "111B_BOT_MISS_LEDGER.csv")
    figs = sorted((RESULTS_DIR / "figures").glob("fig*.png"))
    e2_n = int((ev["evidence_grade"] == "E2").sum())
    e1_n = int((ev["evidence_grade"] == "E1").sum())
    print(f"Suite 111B (v2.2.0, ENTER-SIS 4.4) — 12 studies (111BvA-111BvL), {len(ev)} claims ({e2_n} E2, {e1_n} E1), {len(figs)} figures, {len(bm)} bot_MISS witnesses")
    for _, r in ev.iterrows():
        print(f"  {str(r['claim_id']):6s} | {str(r['evidence_grade']):3s} | {str(r['status']):26s} | {r['primary_studies']}")
    return 0


def cmd_verify() -> int:
    man = json.loads((RESULTS_DIR / "SHA256_MANIFEST.json").read_text(encoding="utf-8"))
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
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 111B CLI (v2.2.0)")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
