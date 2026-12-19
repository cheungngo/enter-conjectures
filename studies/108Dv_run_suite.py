#!/usr/bin/env python3
"""CLI entrypoint for Programme EC-2026 Suite 108Dv (108DvA-108DvT)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "enter_conjectures" / "suite_108dv"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect or run Suite 108Dv (108DvA-108DvT).")
    parser.add_argument("--summary", action="store_true", help="Print verified 20-study 108Dv ledger.")
    parser.add_argument("--phase", choices=["part1", "part2", "finalize"], help="Execute a 108Dv pipeline phase.")
    args = parser.parse_args()

    if args.summary or not args.phase:
        summary_path = ROOT / "results" / "108Dv" / "EC2026_108Dv_VERIFIED_SUMMARY.json"
        data = json.loads(summary_path.read_text())
        for sid, info in data.items():
            status = info.get("status", "UNKNOWN") if isinstance(info, dict) else str(info)
            hl = info.get("headline", "") if isinstance(info, dict) else ""
            print(f"{sid}: {status} | {hl}")
        return

    if args.phase == "part1":
        import run_part1_108dv
        run_part1_108dv.main()
    elif args.phase == "part2":
        import run_part2_108dv
        run_part2_108dv.main()
    elif args.phase == "finalize":
        import finalize_108dv
        finalize_108dv.main()


if __name__ == "__main__":
    main()
