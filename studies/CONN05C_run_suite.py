#!/usr/bin/env python3
"""Unified CLI runner & offline verifier for Suite CONN05C-R1 (5-Ancestry LD Rescue & Tension Closure v1.0.0)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from enter_conjectures.suite_conn05c import verify_artifacts  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run or verify Programme EC-2026 Wave-3 Suite CONN05C-R1 (v1.0.0)"
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify all 9 strict RFC-8259 study JSONs and 43 SHA-256 manifest entries offline.",
    )
    parser.add_argument(
        "--summary",
        action="store_true",
        help="Print a concise summary of CONN05C-R1 results.",
    )
    args = parser.parse_args()

    if args.verify or not args.summary:
        res = verify_artifacts(ROOT)
        print(
            f"Verified {res['studies_verified']} studies and "
            f"{res['manifest_files_verified']} SHA-256 manifest entries "
            f"({res['schema']})."
        )

    if args.summary:
        syn_p = ROOT / "results" / "CONN05C" / "studies" / "CONN05CvH.json"
        syn = json.loads(syn_p.read_text(encoding="utf-8"))
        print(
            json.dumps(
                {
                    "suite": "CONN05C",
                    "study_id": syn.get("study_id"),
                    "verdict": syn.get("verdict"),
                    "title": syn.get("title"),
                },
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
