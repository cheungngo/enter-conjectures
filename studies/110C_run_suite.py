#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 110C (110Cv0 + 110CvA-110CvL, 110C-R2)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "110C"


def cmd_summary() -> int:
    ms = json.loads((RES_DIR / "110C_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    print(f"Suite 110C ({ms.get('revision')} | ENTER-SIS 4.4)")
    print(f"  Studies: {ms.get('n_studies')} (110Cv0 preflight + 110CvA-110CvL)")
    print(f"  Mean 5-dim E score: {ms.get('mean_E_score')} | bot_MISS witnesses: {ms.get('n_bot_miss_witnesses')}")
    return 0


def cmd_verify() -> int:
    mf = json.loads((RES_DIR / "SHA256_MANIFEST_110C.json").read_text(encoding="utf-8"))
    ok = 0
    for rel, meta in mf["files"].items():
        fp = RES_DIR / rel
        if not fp.is_file():
            print(f"MISSING: {rel}", file=sys.stderr)
            return 1
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        if actual != meta["sha256"]:
            print(f"MISMATCH: {rel}", file=sys.stderr)
            return 1
        ok += 1
    print(f"Verified {ok}/{mf['n_files']} SHA-256 hashes in results/110C/SHA256_MANIFEST_110C.json")
    return 0


def cmd_run() -> int:
    from enter_conjectures.suite_110c.track0_preflight import run_110Cv0
    from enter_conjectures.suite_110c.track1_neurogenomics import run_110CvA, run_110CvB, run_110CvC
    from enter_conjectures.suite_110c.track2_genetics_immunology import run_110CvD, run_110CvE, run_110CvF
    from enter_conjectures.suite_110c.track3_evolution_cancer import run_110CvG, run_110CvH, run_110CvI
    from enter_conjectures.suite_110c.track4_isoforms_pharma_atlas import run_110CvJ, run_110CvK, run_110CvL

    for fn in (
        run_110Cv0, run_110CvA, run_110CvB, run_110CvC,
        run_110CvD, run_110CvE, run_110CvF,
        run_110CvG, run_110CvH, run_110CvI,
        run_110CvJ, run_110CvK, run_110CvL,
    ):
        fn()
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 110C CLI")
    parser.add_argument("action", choices=["summary", "verify", "run"], default="summary", nargs="?")
    args = parser.parse_args()
    if args.action == "summary":
        return cmd_summary()
    if args.action == "verify":
        return cmd_verify()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
