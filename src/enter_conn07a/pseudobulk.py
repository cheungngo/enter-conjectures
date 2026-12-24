"""Donor-level pseudobulk loading and donor-independence verification (Section 12.2)."""
from __future__ import annotations
from typing import Dict
import pandas as pd
from .stats_core import load_pseudobulk

REQUIRED_PSEUDOBULK_META = ("donor_id", "dataset_id", "diagnosis", "cell_type", "n_cells", "library_size")

def verify_donor_independence(pbs: Dict[str, pd.DataFrame]) -> Dict[str, Dict[str, int]]:
    summary = {}
    for key, df in pbs.items():
        donor_col = "donor_id" if "donor_id" in df.columns else "section_id"
        ct_col = "cell_type" if "cell_type" in df.columns else ("cortical_domain" if "cortical_domain" in df.columns else donor_col)
        dups = int(df.duplicated(subset=[donor_col, ct_col]).sum()) if donor_col != ct_col else int(df.duplicated(subset=[donor_col]).sum())
        summary[key] = {
            "n_rows": int(len(df)),
            "n_unique_donors": int(df[donor_col].nunique()),
            "duplicate_donor_stratum_rows": dups,
        }
    return summary
