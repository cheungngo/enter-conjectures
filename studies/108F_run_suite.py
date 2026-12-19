#!/usr/bin/env python3
"""CLI entrypoint for Programme EC-2026 Suite 108F (108FvA-108FvT)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src" / "enter_conjectures" / "suite_108f"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect or run Suite 108F (108FvA-108FvT).")
    parser.add_argument("--summary", action="store_true", help="Print 108F final adjudication grades.")
    parser.add_argument("--phase", choices=["phase1", "phase2", "phase3", "phase4"], help="Execute a 108F phase.")
    args = parser.parse_args()

    if args.summary or not args.phase:
        import pandas as pd
        adj = pd.read_csv(ROOT / "results" / "108F" / "108FvT_final_evidence_ranking" / "108FvT_final_adjudication.csv")
        print(adj[["axis", "grade", "verdict"]].to_string(index=False))
        return

    if args.phase == "phase1":
        import run_phase1  # noqa: F401
    elif args.phase == "phase2":
        import run_phase2  # noqa: F401
    elif args.phase == "phase3":
        import run_phase3  # noqa: F401
    elif args.phase == "phase4":
        import run_phase4_and_package  # noqa: F401


if __name__ == "__main__":
    main()
