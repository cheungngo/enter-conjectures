#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite ENTERGENO3 (61 -entergeno studies, v19.0.0)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "entergeno3"


def _reject_const(tok: str):
    raise ValueError(f"Non-RFC8259 JSON constant: {tok}")


def cmd_summary() -> int:
    ms = json.loads((RESULTS_DIR / "ENTERGENO3_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
    print(
        f"Suite ENTERGENO3 (enter-genomics v{ms['enter_genomics_version']}) — "
        f"{ms['n_studies_total']} studies "
        f"(Track A={ms['n_track_a']}, Track B={ms['n_track_b']}, Track C={ms['n_track_c']}; "
        f"Full Replay={ms['n_full_empirical_replay']}, Hybrid bot_MISS={ms['n_hybrid_with_typed_bot_miss']})"
    )
    with (RESULTS_DIR / "ENTERGENO3_STUDY_REGISTRY.csv").open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows[:10]:
        print(f"  {r['study_id']:30s} | {r['reproducibility_maturity']} | bot_MISS={r['bot_miss_count']} | {r['title'][:75]}")
    if len(rows) > 10:
        print(f"  ... ({len(rows) - 10} additional studies in ENTERGENO3_STUDY_REGISTRY.csv)")
    return 0


def cmd_verify() -> int:
    mf = json.loads((RESULTS_DIR / "SHA256_MANIFEST_ENTERGENO3.json").read_text(encoding="utf-8"), parse_constant=_reject_const)
    sha_map = mf["sha256"]
    ok = 0
    for rel, exp in sha_map.items():
        fp = REPO_ROOT / rel
        if not fp.is_file():
            print(f"FAIL: missing {rel}", file=sys.stderr)
            return 1
        if hashlib.sha256(fp.read_bytes()).hexdigest() != exp:
            print(f"FAIL: SHA-256 mismatch for {rel}", file=sys.stderr)
            return 1
        if rel.endswith(".json"):
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_const)
        ok += 1
    print(f"Suite ENTERGENO3 verification PASS: {ok}/{len(sha_map)} files verified (strict RFC 8259 + SHA-256).")
    return 0


def cmd_run() -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_entergeno3 import runner
    if hasattr(runner, "main"):
        runner.main()
    return cmd_verify()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite ENTERGENO3 CLI")
    parser.add_argument("command", choices=["summary", "verify", "run"], default="summary", nargs="?")
    args = parser.parse_args(argv)
    if args.command == "summary":
        return cmd_summary()
    if args.command == "verify":
        return cmd_verify()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
