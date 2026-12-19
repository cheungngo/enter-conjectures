#!/usr/bin/env python3
"""Portable CLI runner for Suite 083D (083DvA-083DvH) under ENTER-SIS 4.2."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src" / "enter_conjectures" / "suite_083d"
RES_DIR = REPO_ROOT / "results" / "083D"
STUDIES = ("083DvA", "083DvB", "083DvC", "083DvD", "083DvE", "083DvF", "083DvG", "083DvH")


def main() -> int:
    parser = argparse.ArgumentParser(description="Suite 083D (083DvA-083DvH) runner & verifier")
    parser.add_argument("action", nargs="?", default="summary", choices=("summary", "test"))
    parser.add_argument("--study", choices=STUDIES, default=None, help="Run a single 083D study")
    args = parser.parse_args()

    if args.action == "summary":
        ms = RES_DIR / "083D_MASTER_SUMMARY.json"
        if ms.exists():
            d = json.loads(ms.read_text())
            print(f"Suite 083D v7.0.0 ({d['n_studies']} studies, {d['unit_tests_total']} unit tests, ENTER-SIS 4.2)")
            for sid, info in d["studies"].items():
                print(f"  {sid} ({info['version']}): {info['headline']}")
            return 0
        print("083D_MASTER_SUMMARY.json not found.")
        return 1

    targets = (args.study,) if args.study else STUDIES
    for sid in targets:
        script = SRC_DIR / f"study_{sid}.py"
        proc = subprocess.run([sys.executable, str(script), "test"], check=True)
        if proc.returncode != 0:
            return proc.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
