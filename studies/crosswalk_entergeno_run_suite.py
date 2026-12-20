#!/usr/bin/env python3
"""CLI runner for Programme EC-2026 Suite CROSSWALK_ENTERGENO (v9.0.0, 59 -entergeno studies)."""

from __future__ import annotations

import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from enter_conjectures.suite_crosswalk_entergeno import run_crosswalk_entergeno_suite


def main() -> None:
    master = run_crosswalk_entergeno_suite(REPO_ROOT)
    print(
        f"Suite CROSSWALK_ENTERGENO v{master['enter_conjectures_version']} complete: "
        f"{master['v9_crosswalk_entergeno_studies_added']} studies "
        f"({master['v9_upgraded_existing_count']} upgraded + {master['v9_new_egc_studies_count']} new EGC-S*), "
        f"total repo studies = {master['total_studies_in_repo']}."
    )


if __name__ == "__main__":
    main()
