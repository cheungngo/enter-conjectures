#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 Suite 109D (109DvA-109DvL, v2.0 / EC v18.0.0)."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "109D"


def _reject_const(tok: str):
    raise ValueError(f"Non-RFC8259 JSON constant: {tok}")


def cmd_summary() -> int:
    ev_path = RESULTS_DIR / "ledgers" / "109D_MASTER_EVIDENCE_MATRIX.csv"
    with ev_path.open("r", encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    print(f"Suite 109D (ENTER-SIS 4.4) — {len(rows)} studies:")
    for r in rows:
        print(
            f"  {r['study_id']} | {r['status']:26s} | {r['outcome_class']:17s} | "
            f"Grade {r['evidence_grade']} | bot_MISS={r['n_bot_miss']} | {r['title']}"
        )
    return 0


def cmd_verify() -> int:
    mf_path = RESULTS_DIR / "SHA256_MANIFEST_109D.json"
    mf = json.loads(mf_path.read_text(encoding="utf-8"), parse_constant=_reject_const)
    files = mf["files"]
    ok = 0
    for rel, meta in files.items():
        fp = RESULTS_DIR / rel
        if not fp.is_file():
            print(f"FAIL: missing file {rel}", file=sys.stderr)
            return 1
        digest = hashlib.sha256(fp.read_bytes()).hexdigest()
        if digest != meta["sha256"]:
            print(f"FAIL: SHA-256 mismatch for {rel}", file=sys.stderr)
            return 1
        if rel.endswith(".json"):
            json.loads(fp.read_text(encoding="utf-8"), parse_constant=_reject_const)
        ok += 1
    print(f"Suite 109D verification PASS: {ok}/{mf['n_files']} files verified (strict RFC 8259 + SHA-256).")
    return 0


def cmd_run() -> int:
    sys.path.insert(0, str(REPO_ROOT / "src"))
    from enter_conjectures.suite_109d import (
        core_109d,
        figures_109d,
        track1_evolution_cancer,
        track2_splicing_proteomics,
        track3_epigenetics_senescence,
        track4_coordination_genetics_atlas,
    )

    paths = core_109d.Paths109D.from_root(RESULTS_DIR)
    for mod in (
        track1_evolution_cancer,
        track2_splicing_proteomics,
        track3_epigenetics_senescence,
        track4_coordination_genetics_atlas,
    ):
        if hasattr(mod, "run_all"):
            mod.run_all(paths)
    if hasattr(figures_109d, "render_all_figures"):
        figures_109d.render_all_figures(paths)
    return cmd_verify()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 109D CLI")
    parser.add_argument("command", choices=["summary", "verify", "run"], default="summary", nargs="?")
    args = parser.parse_args(argv)
    if args.command == "summary":
        return cmd_summary()
    if args.command == "verify":
        return cmd_verify()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
