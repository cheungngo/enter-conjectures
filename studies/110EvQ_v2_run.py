#!/usr/bin/env python3
"""CLI entrypoint for Programme EC-2026 Study 110EvQ v2.0.0 (110E-R3)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enter_conjectures.suite_110e.study_110evq_v2.pipeline import run_pipeline, verify_artifacts
from enter_conjectures.suite_110e.study_110evq_v2.config import RESULTS_DIR


def main() -> int:
    parser = argparse.ArgumentParser(description="Run and verify 110EvQ v2.0.0 CNS sQTL & causal genetics pipeline.")
    parser.add_argument("--run", action="store_true", help="Execute full live 110EvQ v2.0.0 pipeline.")
    parser.add_argument("--verify", action="store_true", help="Verify SHA-256 manifest and RFC 8259 invariants.")
    parser.add_argument("--summary", action="store_true", help="Print headline metrics and falsification ledger.")
    parser.add_argument("--data-dir", type=Path, default=None, help="Override raw data directory.")
    parser.add_argument("--results-dir", type=Path, default=None, help="Override results output directory.")
    args = parser.parse_args()

    if not (args.run or args.verify or args.summary):
        args.run = True
        args.verify = True
        args.summary = True

    res = None
    if args.run:
        res = run_pipeline(data_dir=args.data_dir, results_dir=args.results_dir)
        print("[110EvQ v2.0.0] Pipeline run complete.")

    if args.verify:
        v = verify_artifacts(results_dir=args.results_dir)
        print("[110EvQ v2.0.0] Verification:", json.dumps(v))
        if not v["ok"]:
            return 1

    if args.summary:
        r_dir = args.results_dir or RESULTS_DIR
        if res is None:
            res = json.loads((r_dir / "110EvQ_v2_result.json").read_text(encoding="utf-8"))
        print("\n=== HEADLINE METRICS ===")
        print(json.dumps(res["headline_metrics"], indent=2))
        print("\n=== 110E-R2 vs 110EvQ v2.0.0 BASELINE COMPARISON ===")
        print(json.dumps(res["baseline_r2_comparison"], indent=2))
        print("\n=== CNS vs BLOOD POLARITY AUDIT ===")
        print(json.dumps(res["cns_vs_blood_polarity_audit"], indent=2))
        print("\n=== FALSIFICATION LEDGER ===")
        for h in res["falsification_ledger"]:
            print(f"  {h['id']} [{h['status']}]: {h['evidence']}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
