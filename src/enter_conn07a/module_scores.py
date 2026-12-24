"""Non-overlapping gene module scoring backed by enter_cell.compute_gene_universe_certificate."""
from __future__ import annotations
from typing import Sequence, Set, Tuple
from .stats_core import compute_module_score, driver_removal_sensitivity

def verify_disjoint_modules(mod_a: Sequence[str], mod_b: Sequence[str]) -> Tuple[bool, Set[str]]:
    overlap = set(mod_a) & set(mod_b)
    return (len(overlap) == 0, overlap)
