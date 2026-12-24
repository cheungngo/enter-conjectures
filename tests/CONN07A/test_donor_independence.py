"""Verifies donor-level pseudobulk aggregation, SuperSeries deduplication, and zero duplicate donor-lineage rows."""
from __future__ import annotations
import sys
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[2]
if str(SUITE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(SUITE_ROOT / "src"))

import pytest
from enter_conn07a.stats_core import PB_CACHE, load_pseudobulk
from enter_conn07a.pseudobulk import verify_donor_independence


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_donor_pseudobulk_uniqueness_and_counts() -> None:
    if not PB_CACHE.is_dir():
        pytest.skip('Raw pseudobulk parquet cache not present in standalone repo checkout')
    pbs = load_pseudobulk()
    summary = verify_donor_independence(pbs)
    for k, info in summary.items():
        _check(info["duplicate_donor_stratum_rows"] == 0, f"Duplicate donor-stratum rows in {k}: {info}")

    # Verify exact deduplicated human donor counts
    _check(summary["D01_GSE143921"]["n_unique_donors"] == 6, "D01 must have 6 human aorta donors")
    _check(summary["D02_GSE253904"]["n_unique_donors"] == 18, "D02 SuperSeries must deduplicate to 18 carotid donors")
    _check(summary["D03_GSE183852"]["n_unique_donors"] == 45, "D03 must map all 45 human heart donors")
    _check(summary["D04_VASC"]["n_unique_donors"] == 20, "D04 vascular must have 20 donors")
    _check(summary["D04_GLOBAL"]["n_unique_donors"] == 18, "D04 global cortical multi-region samples must collapse to 18 donors")
    _check(summary["D05_GSE174367"]["n_unique_donors"] == 18, "D05 must have 18 PFC donors")
    _check(summary["D06_DOMAINS"]["n_unique_donors"] == 63, "D06 must have 63 Visium dlPFC donor sections")
    _check(summary["D07_GSE45596"]["n_unique_donors"] == 20, "D07 must have 20 microvessel donors")
    _check(summary["D08_GSE224273"]["n_unique_donors"] == 6, "D08 Sample3+Sample3A must collapse to 6 unique plaque donors")
