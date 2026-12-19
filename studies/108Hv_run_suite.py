#!/usr/bin/env python3
"""Entry-point runner for Programme EC-2026 Suite 108Hv (26 studies, 108HvA-108HvZ)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser(description="Inspect or run Suite 108Hv (v5.0.0, ENTER-SIS 4.2).")
    ap.add_argument("--results-dir", type=Path, default=Path("results/108Hv"))
    ap.add_argument("--summary", action="store_true", help="Print all 26 empirical study verdicts.")
    args = ap.parse_args()
    summary_path = args.results_dir / "MASTER_SUMMARY_108Hv.json"
    if not summary_path.exists():
        raise FileNotFoundError(f"Missing {summary_path}")
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    print(f"Suite {data['suite']} v{data['version']} ({data['governance']}) — {data['n_studies_executed']} studies")
    if args.summary:
        for sid, verdict in sorted(data["study_verdicts"].items()):
            print(f"  [{sid}] {verdict}")


if __name__ == "__main__":
    main()
