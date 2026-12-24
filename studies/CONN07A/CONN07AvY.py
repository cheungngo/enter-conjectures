#!/usr/bin/env python3
"""Standalone CLI entrypoint for Capstone Study CONN07AvY (Prospective ENTER-KIS 2.0 Calibration)."""
from __future__ import annotations
import json
import sys
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[2]
if str(SUITE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(SUITE_ROOT / "src"))

from enter_conn07a.stats_core import RES_ROOT
from enter_conn07a.studies_axes_4_to_6 import run_conn07avy

def main() -> dict:
    prior = {}
    for L in "ABCDEFGHIJKLMNOPQRSTUVWX":
        sid = f"CONN07Av{L}"
        prior[sid] = json.loads((RES_ROOT / f"individual_studies/{sid}.json").read_text(encoding="utf-8"))
    return run_conn07avy(prior)

if __name__ == "__main__":
    res = main()
    print(f"[CONN07AvY] Completed -> {res.get('empirical_outcome_label')}")
