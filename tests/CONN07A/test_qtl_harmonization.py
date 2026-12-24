"""Verifies GRCh38 Ensembl gene harmonization, 9-tissue x 13-locus eQTL/sQTL coverage, and Wakefield ABF prior sweep."""
from __future__ import annotations
import json
from pathlib import Path
import pandas as pd

SUITE_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = SUITE_ROOT / "results/CONN07A"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_eqtl_catalogue_r8_9tissues_13loci_and_prior_grid() -> None:
    dfw = pd.read_csv(RES_DIR / "tables/CONN07AvW_cross_organ_9tissue_13loci_qtl_matrix.csv")
    _check(dfw["tissue"].nunique() == 9, f"Expected 9 GTEx v10 tissues, got {dfw['tissue'].nunique()}")
    _check(dfw["gene"].nunique() == 13, f"Expected 13 resilience loci, got {dfw['gene'].nunique()}")
    _check(len(dfw) == 117, f"Expected 117 locus-tissue rows, got {len(dfw)}")
    _check(dfw["ensg"].str.startswith("ENSG00000").all(), "All loci must map to canonical Ensembl GRCh38 IDs")

    vw = json.loads((RES_DIR / "individual_studies/CONN07AvW.json").read_text(encoding="utf-8"))
    for gene, col in vw["targeted_cross_organ_colocalization"].items():
        grid = col["pp_h4_grid"]
        _check(set(grid.keys()) == {"1e-06", "1e-05", "0.0001"}, f"Incomplete p12 sensitivity grid for {gene}: {grid}")
        for pv in grid.values():
            _check(0.0 <= float(pv) <= 1.0, f"Invalid PP.H4 probability for {gene}: {pv}")
