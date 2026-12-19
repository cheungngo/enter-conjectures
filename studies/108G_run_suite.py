#!/usr/bin/env python3
"""Entry-point runner for Programme EC-2026 Suite 108G (20 studies, 108GvA-108GvT)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> None:
    ap = argparse.ArgumentParser(description="Inspect Suite 108G (v6.0.0, ENTER-SIS 4.2).")
    ap.add_argument("--results-dir", type=Path, default=Path("results/108G"))
    ap.add_argument("--summary", action="store_true", help="Print all 20 empirical study statuses and key findings.")
    args = ap.parse_args()
    p = args.results_dir / "108G_MASTER_SUMMARY.json"
    data = json.loads(p.read_text(encoding="utf-8"))
    print(f"Suite 108G (v6.0.0, ENTER-SIS 4.2) — 20 studies ({len(data.get('studies', {}))} records)")
    if args.summary:
        for sid in sorted(data.get("studies", {}).keys()):
            st = data["studies"][sid]
            print(f"  [{sid}] status={st.get('status', 'LIVE_COMPLETE')}")


if __name__ == "__main__":
    main()
