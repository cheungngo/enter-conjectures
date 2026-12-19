#!/usr/bin/env python3
"""Standalone CLI entrypoint for 108BvL_integrated_maintenance_atlas_cv (enter-conjectures v2.0)."""
import json, os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from enter_conjectures.pipeline_108B import load_core_expression_cohorts, run_108BvJ_and_108BvL

def main():
    data_dir = Path(os.environ.get("EC_DATA_DIR", ROOT / "data"))
    res_dir = Path(os.environ.get("EC_RES_DIR", ROOT / "results"))
    cohorts = load_core_expression_cohorts(data_dir)
    out = run_108BvJ_and_108BvL(cohorts, res_dir)
    print(json.dumps(out, indent=2, default=str))

if __name__ == "__main__":
    main()
