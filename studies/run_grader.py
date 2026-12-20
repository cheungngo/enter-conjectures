#!/usr/bin/env python3
"""Unified CLI wrapper for the integrated enter-conjectures-grader v2.0.0 engine.

Defaults to grading this repository (`REPO_ROOT`) and writing all 14 deterministic
two-axis grading artifacts + SHA-256 manifest to `results/grader/`.

Usage:
    python3 studies/run_grader.py run
    python3 studies/run_grader.py audit
    python3 studies/run_grader.py run --out results/grader
"""

from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import List

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enter_conjectures_grader.cli import main as grader_main  # noqa: E402


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="run_grader.py",
        description="Run integrated enter-conjectures-grader v2.0.0 against this repository.",
    )
    parser.add_argument(
        "command",
        nargs="?",
        default="run",
        choices=("run", "audit"),
        help="Subcommand to execute (default: run).",
    )
    parser.add_argument(
        "--repo",
        type=Path,
        default=REPO_ROOT,
        help="Path to enter-conjectures repository root (default: this repo).",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=REPO_ROOT / "results" / "grader",
        help="Output directory for graded CSV/JSON/MD artifacts (default: results/grader).",
    )
    args = parser.parse_args(argv)

    forwarded = [args.command, "--repo", str(args.repo)]
    if args.command == "run":
        forwarded.extend(["--out", str(args.out)])
    return grader_main(forwarded)


if __name__ == "__main__":
    raise SystemExit(main())
