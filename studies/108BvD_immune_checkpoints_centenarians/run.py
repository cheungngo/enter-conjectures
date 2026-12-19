#!/usr/bin/env python3
"""Standalone CLI entrypoint for 108BvD_immune_checkpoints_centenarians (enter-conjectures v2.0)."""
import json, os, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
from enter_conjectures.pipeline_108B import load_core_expression_cohorts, run_108BvD

def main():
    data_dir = Path(os.environ.get("EC_DATA_DIR", ROOT / "data"))
    res_dir = Path(os.environ.get("EC_RES_DIR", ROOT / "results"))
    cohorts = load_core_expression_cohorts(data_dir)
    epic_map = pd.read_csv(data_dir / 'EPIC_gencode_v36.tsv.gz', sep='\t', usecols=['probeID', 'CpG_chrm', 'CpG_beg', 'genesUniq'])
    out = run_108BvD(cohorts, epic_map, data_dir, res_dir)
    print(json.dumps(out, indent=2, default=str))

if __name__ == "__main__":
    main()
