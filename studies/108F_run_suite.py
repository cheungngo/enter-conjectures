#!/usr/bin/env python3
"""CLI entrypoint for Programme EC-2026 Suite 108F (108FvA-108FvT)."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "enter_conjectures" / "suite_108f"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect or run Suite 108F (108FvA-108FvT).")
    parser.add_argument("--summary", action="store_true", help="Print 108F final adjudication grades.")
    parser.add_argument(
        "--phase",
        choices=["download", "phase1", "phase2", "phase2_3", "phase4", "all"],
        help="Execute a Suite 108F pipeline phase (set EC108F_BASE to customize workspace).",
    )
    args = parser.parse_args()

    if args.summary or not args.phase:
        import pandas as pd
        adj = pd.read_csv(
            ROOT / "results" / "108F" / "108FvT_final_evidence_ranking" / "108FvT_final_adjudication.csv"
        )
        print(adj[["hypothesis", "final_grade", "therapeutic_direction", "adjudication"]].to_string(index=False))
        return

    if args.phase in ("download", "all"):
        import download_108F_public
        download_108F_public.main()
    if args.phase in ("phase1", "all"):
        import run_phase1
        run_phase1.main()
    if args.phase in ("phase2", "phase2_3", "all"):
        import run_phase2
        run_phase2.main()
    if args.phase in ("phase4", "all"):
        import run_phase4_and_package
        run_phase4_and_package.main()


if __name__ == "__main__":
    main()
