#!/usr/bin/env python3
"""Unified CLI entrypoint for Programme EC-2026 Suite 110D (110Dv0 + 110DvA-110DvL, Revision 110D-R2, ENTER-SIS 4.4)."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "110D"


def cmd_summary() -> int:
    ev_path = RESULTS_DIR / "110D_MASTER_EVIDENCE_MATRIX.csv"
    df = pd.read_csv(ev_path)
    print(f"Suite 110D (Revision 110D-R2, ENTER-SIS 4.4) — {len(df)} studies completed")
    for _, r in df.iterrows():
        print(
            f"  {str(r['study_id']):6s} | Rigor={str(r['axis1_study_rigor_grade']):2s} | "
            f"Finding={str(r['axis2_finding_evidence_grade']):44s} | bot_MISS={int(r['n_bot_misses'])}"
        )
    return 0


def cmd_verify() -> int:
    man_path = RESULTS_DIR / "SHA256_MANIFEST_110D.json"
    man = json.loads(man_path.read_text(encoding="utf-8"))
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
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 110D CLI")
    parser.add_argument("action", nargs="?", default="summary", choices=["summary", "verify"])
    args = parser.parse_args(argv)
    if args.action == "verify":
        return cmd_verify()
    return cmd_summary()


if __name__ == "__main__":
    raise SystemExit(main())
