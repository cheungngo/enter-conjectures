#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 110A (110Av0 + 110AvA-110AvL, 110A-R2)."""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RES_DIR = REPO_ROOT / "results" / "110A"


def cmd_summary() -> int:
    ms = json.loads((RES_DIR / "110A_MASTER_SUMMARY.json").read_text(encoding="utf-8"))
    s = ms.get("summary", {})
    print(f"Suite 110A ({ms.get('version')} | {ms.get('governance')})")
    print(f"  Studies: {s.get('n_studies_total')} core + {s.get('n_preflight_studies')} preflight = 13 JSONs")
    print(f"  Live completed: {s.get('n_live_completed')} | Partial with bot_MISS: {s.get('n_partial_live_with_bot_miss')}")
    print(f"  bot_MISS witnesses: {s.get('n_bot_miss_witnesses_total')} | Mean 5-dim score E: {s.get('mean_5dim_score_E')}")
    return 0


def cmd_verify() -> int:
    mf = json.loads((RES_DIR / "SHA256_MANIFEST_110A.json").read_text(encoding="utf-8"))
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
    print(f"Verified {ok}/{mf['n_files']} SHA-256 hashes in results/110A/SHA256_MANIFEST_110A.json")
    return 0


def cmd_run() -> int:
    from enter_conjectures.suite_110a.track1_linc03112 import run_110Av0, run_110AvA, run_110AvB, run_110AvC
    from enter_conjectures.suite_110a.track2_eeg_fmri import run_110AvD, run_110AvE
    from enter_conjectures.suite_110a.track3_receptors_epilepsy_habenula import run_110AvF, run_110AvG, run_110AvH
    from enter_conjectures.suite_110a.track4_neuroimmune_biologics_atlas import run_110AvI, run_110AvJ, run_110AvK, run_110AvL

    runners = [
        ("110Av0", run_110Av0),
        ("110AvA", run_110AvA), ("110AvB", run_110AvB), ("110AvC", run_110AvC),
        ("110AvD", run_110AvD), ("110AvE", run_110AvE),
        ("110AvF", run_110AvF), ("110AvG", run_110AvG), ("110AvH", run_110AvH),
        ("110AvI", run_110AvI), ("110AvJ", run_110AvJ), ("110AvK", run_110AvK),
    ]
    all_res = {}
    for sid, fn in runners:
        all_res[sid] = fn()
    run_110AvL(all_res)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 110A CLI")
    parser.add_argument("action", choices=["summary", "verify", "run"], default="summary", nargs="?")
    args = parser.parse_args()
    if args.action == "summary":
        return cmd_summary()
    if args.action == "verify":
        return cmd_verify()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
