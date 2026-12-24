"""Verifies 1-hop Visium spatial neighborhood counts, layer-constrained permutations, and matched-layer non-neighbor controls."""
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd

SUITE_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = SUITE_ROOT / "results/CONN07A"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_visium_63_sections_and_spatial_null_controls() -> None:
    vl = json.loads((RES_DIR / "individual_studies/CONN07AvL.json").read_text(encoding="utf-8"))
    _check(vl["n_sections"] == 63, f"Expected 63 Visium sections, got {vl['n_sections']}")
    _check(vl["total_spots_analyzed"] > 250000, f"Unexpected spot count: {vl['total_spots_analyzed']}")
    _check(vl["total_hex_edges"] > 1500000, f"Unexpected hex edge count: {vl['total_hex_edges']}")

    dfl = pd.read_csv(RES_DIR / "tables/CONN07AvL_visium_1hop_neurovascular_astrocytic.csv")
    _check(len(dfl) == 63, "CONN07AvL table must have 63 rows")
    _check(dfl["layer_perm_p"].notna().all(), "All 63 sections must have enter_spatial layer-restricted permutation p-values")
    _check(vl["negative_controls"]["paired_p_1hop_vs_nonneighbor"] < 1e-6, "1-hop coupling must exceed matched-layer non-neighbor control")
