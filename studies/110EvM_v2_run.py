#!/usr/bin/env python3
"""CLI runner for Study 110EvM v2.0.0 (Suite 110E-R3, ENTER-SIS 4.4)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enter_conjectures.suite_110e.study_110evm_v2.config import DEFAULT_DATA_DIR, DEFAULT_ENTER_GENOMICS_ROOT, RESULTS_DIR
from enter_conjectures.suite_110e.study_110evm_v2.pipeline import run_pipeline, verify_sha256_manifest


def main() -> int:
    parser = argparse.ArgumentParser(description="Study 110EvM v2.0.0 CLI")
    parser.add_argument("--run", action="store_true", help="Run full live pipeline on GSE116622 + GSE67196")
    parser.add_argument("--verify", action="store_true", help="Verify SHA-256 manifest of sealed artifacts")
    parser.add_argument("--summary", action="store_true", help="Print key JSON summary metrics")
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR, help="Directory holding GEO files")
    parser.add_argument("--enter-genomics", type=Path, default=DEFAULT_ENTER_GENOMICS_ROOT, help="Path to enter-genomics")
    parser.add_argument("--results-dir", type=Path, default=RESULTS_DIR, help="Output results directory")
    args = parser.parse_args()

    if not (args.run or args.verify or args.summary):
        parser.print_help()
        return 0

    if args.run:
        res = run_pipeline(args.data_dir, args.enter_genomics, args.results_dir)
        print(f"Completed {res['study_id']} v{res['version']} ({res['suite_revision']}) at {res['timestamp_utc']}")
        print("Verdicts:", res["verdict_distribution"])

    if args.verify:
        ok, failed = verify_sha256_manifest(args.results_dir)
        print(f"SHA-256 verification (110EvM v2.0): {ok} OK, {failed} FAILED (total={ok + failed})")
        if failed > 0:
            return 1

    if args.summary:
        res = json.loads((args.results_dir / "110EvM_v2_result.json").read_text(encoding="utf-8"))
        print(json.dumps({
            "study_id": res["study_id"],
            "version": res["version"],
            "enter_genomics_wiring": res["enter_genomics_wiring"],
            "gse116622_samples": res["gse116622_summary"]["n_samples"],
            "gse67196_samples": res["gse67196_summary"]["n_samples"],
            "gse67196_paired_donors": res["gse67196_summary"]["n_paired_donors"],
            "verdict_distribution": res["verdict_distribution"],
        }, indent=2))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
