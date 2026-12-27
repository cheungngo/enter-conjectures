#!/usr/bin/env python3
"""CLI verification and summary entrypoint for Programme EC-2026 Suite rHMed (rHMed_W3_Unified_300, v3.0.0, 300 studies rHMed001-rHMed300 across 30 tracks)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "src"))

from enter_conjectures.suite_rhmed import verify_artifacts


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify and summarize Suite rHMed (rHMed_W3_Unified_300) artifacts.")
    parser.add_argument("--verify", action="store_true", help="Verify all 300 study JSONs and SHA-256 manifest entries.")
    parser.add_argument("--summary", action="store_true", help="Print JSON summary.")
    args = parser.parse_args()

    res = verify_artifacts(REPO_ROOT)
    print(
        f"Verified {res['n_studies']} studies and {res['n_manifest_entries']} "
        f"SHA-256 manifest entries ({res['schema']})."
    )
    if args.summary:
        print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
