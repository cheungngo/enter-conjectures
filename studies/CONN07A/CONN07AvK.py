#!/usr/bin/env python3
"""Standalone CLI entrypoint for Study CONN07AvK (Programme EC-2026 Suite CONN07A)."""
from __future__ import annotations
import sys
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[2]
if str(SUITE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(SUITE_ROOT / "src"))

from enter_conn07a.stats_core import load_pseudobulk
from enter_conn07a.studies_axes_1_to_3 import run_conn07avk

def main() -> dict:
    pbs = load_pseudobulk()
    return run_conn07avk(pbs)

if __name__ == "__main__":
    res = main()
    print(f"[CONN07AvK] Completed -> {res.get('empirical_outcome_label')}")
