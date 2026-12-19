#!/usr/bin/env python3
"""CLI entry point for Programme EC-2026 Suite 108Ev (Molecular Resilience Atlas 4.0)."""
import argparse
import json
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = REPO_ROOT / "results" / "108Ev"


def print_summary():
    master = json.loads((RESULTS_DIR / "MASTER_SUMMARY_108Ev.json").read_text())
    print(f"Programme EC-2026 — Suite {master['suite']} v{master['version']} ({master['governance']})")
    print(f"Studies: {master['n_studies_108Ev']} (Total Programme: {master['n_total_programme_studies']}) | bot_MISS: {master['bot_miss_count']}")
    print("-" * 96)
    for sid, s in sorted(master["studies"].items()):
        print(f"{sid:<8} [{s['grade']:<2}] {s['title']}")
    print("-" * 96)
    print(f"Master report: {RESULTS_DIR / 'MASTER_REPORT_108Ev.md'}")


def main():
    ap = argparse.ArgumentParser(description="Run or inspect Suite 108Ev (20 studies, ENTER-SIS 4.2).")
    ap.add_argument("--summary", action="store_true", help="Print the 20-study adjudication summary from verified results.")
    ap.add_argument("--phase", choices=["1", "2", "3", "4", "5", "all"], help="Execute a specific pipeline phase.")
    args = ap.parse_args()
    if args.summary or not args.phase:
        print_summary()
        return
    sys.path.insert(0, str(REPO_ROOT / "src" / "enter_conjectures" / "suite_108ev"))
    phase_map = {
        "1": "phase1_muscle_bulk",
        "2": "phase2_cellular_spatial",
        "3": "phase3_epigenomics",
        "4": "phase4_senescence_chromatin",
        "5": "phase5_prediction_atlas_and_package",
    }
    to_run = ["1", "2", "3", "4", "5"] if args.phase == "all" else [args.phase]
    for p in to_run:
        mod = __import__(phase_map[p])
        mod.main()


if __name__ == "__main__":
    main()
