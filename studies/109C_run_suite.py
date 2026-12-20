#!/usr/bin/env python3
"""Unified CLI for Programme EC-2026 — Suite 109C (109CvA-109CvX, ENTER-SIS 4.4).

Usage:
    python3 studies/109C_run_suite.py summary
    python3 studies/109C_run_suite.py verify
    python3 studies/109C_run_suite.py run
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enter_conjectures.suite_109c.core_109c import RES_DIR, ensure_output_dirs  # noqa: E402


def _reject_nan(tok: str) -> None:
    raise ValueError(f"Non-RFC8259 token encountered: {tok}")


def cmd_summary() -> int:
    ms = json.loads((RES_DIR / "109C_MASTER_SUMMARY.json").read_text(encoding="utf-8"), parse_constant=_reject_nan)
    print(f"Programme: {ms.get('programme')} | Version: {ms.get('version')} | Modules SHA-256: {ms.get('modules_sha256', '')[:16]}...")
    for sid, info in sorted(ms.get("studies", {}).items()):
        print(f"  {sid}: {info.get('status')} | {info.get('outcome_class')} | Grade {info.get('evidence_grade', '?')}")
    return 0


def cmd_verify() -> int:
    mpath = RES_DIR / "SHA256_MANIFEST_109C.json"
    manifest = json.loads(mpath.read_text(encoding="utf-8"), parse_constant=_reject_nan)
    files = manifest.get("files", {})
    for rel, meta in files.items():
        fp = RES_DIR / rel
        if not fp.is_file():
            raise RuntimeError(f"Missing manifest file: {rel}")
        raw = fp.read_bytes()
        if len(raw) != meta["bytes"]:
            raise RuntimeError(f"Size mismatch for {rel}: {len(raw)} != {meta['bytes']}")
        if hashlib.sha256(raw).hexdigest() != meta["sha256"]:
            raise RuntimeError(f"SHA-256 mismatch for {rel}")
        if rel.endswith(".json"):
            json.loads(raw.decode("utf-8"), parse_constant=_reject_nan)
    print(f"[109C verify] PASS: {len(files)}/{len(files)} files verified (strict RFC 8259 + SHA-256).")
    return 0


def cmd_run() -> int:
    from enter_conjectures.suite_109c.axes1_2_longitudinal_muscle import (
        run_109CvA, run_109CvB, run_109CvC, run_109CvD, run_109CvE, run_109CvF,
    )
    from enter_conjectures.suite_109c.axes3_4_senescence_cancer import (
        run_109CvG, run_109CvH, run_109CvI, run_109CvJ, run_109CvK, run_109CvL,
    )
    from enter_conjectures.suite_109c.axes5_6_tme_epigenetics import (
        run_109CvM, run_109CvN, run_109CvO, run_109CvP, run_109CvQ, run_109CvR,
    )
    from enter_conjectures.suite_109c.axes7_8_comparative_atlas import (
        run_109CvS, run_109CvT, run_109CvU, run_109CvV, run_109CvW, run_109CvX,
    )

    ensure_output_dirs()
    t0 = time.time()
    runners = [
        ("109CvA", run_109CvA), ("109CvB", run_109CvB), ("109CvC", run_109CvC),
        ("109CvD", run_109CvD), ("109CvE", run_109CvE), ("109CvF", run_109CvF),
        ("109CvG", run_109CvG), ("109CvH", run_109CvH), ("109CvI", run_109CvI),
        ("109CvJ", run_109CvJ), ("109CvK", run_109CvK), ("109CvL", run_109CvL),
        ("109CvM", run_109CvM), ("109CvN", run_109CvN), ("109CvO", run_109CvO),
        ("109CvP", run_109CvP), ("109CvQ", run_109CvQ), ("109CvR", run_109CvR),
        ("109CvS", run_109CvS), ("109CvT", run_109CvT), ("109CvU", run_109CvU),
        ("109CvV", run_109CvV), ("109CvW", run_109CvW),
    ]
    all_res = {}
    for sid, fn in runners:
        ts = time.time()
        res = fn()
        all_res[sid] = res
        print(f"[{sid}] {res['status']} | {res['outcome_class']} ({time.time()-ts:.1f}s)")
    vx = run_109CvX(all_res)
    print(f"[109CvX] {vx['status']} | {vx['n_studies_total']} studies ({time.time()-t0:.1f}s total)")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Programme EC-2026 Suite 109C CLI (109CvA-109CvX).")
    parser.add_argument("command", nargs="?", default="summary", choices=("summary", "verify", "run"))
    args = parser.parse_args(argv)
    if args.command == "summary":
        return cmd_summary()
    if args.command == "verify":
        return cmd_verify()
    return cmd_run()


if __name__ == "__main__":
    raise SystemExit(main())
