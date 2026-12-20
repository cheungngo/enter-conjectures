#!/usr/bin/env python3
"""Run Programme EC-2026 Suite ENTERGENO (34 -entergeno upgrades via enter-genomics v0.5.0)."""

from __future__ import annotations

import argparse
from pathlib import Path

from enter_conjectures.suite_entergeno import run_entergeno_suite


def main() -> int:
    parser = argparse.ArgumentParser(description="Run Suite ENTERGENO upgrades.")
    parser.add_argument(
        "--repo-root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="Path to enter-conjectures repository root.",
    )
    args = parser.parse_args()
    master = run_entergeno_suite(args.repo_root)
    print(
        f"Suite ENTERGENO complete: {master['entergeno_studies_added']} upgraded studies "
        f"(total={master['total_studies_in_repo']}, enter-genomics={master['enter_genomics_version']})."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
