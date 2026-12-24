"""Donor-clustered CR2 interaction and dependent/independent Fisher-z contrasts."""
from __future__ import annotations
import math
from scipy import stats
from .stats_core import donor_interaction_cr2

def independent_fisher_z(r1: float, n1: int, r2: float, n2: int) -> dict:
    z1 = math.atanh(max(-0.999999, min(0.999999, r1)))
    z2 = math.atanh(max(-0.999999, min(0.999999, r2)))
    se = math.sqrt(1.0 / max(1, n1 - 3) + 1.0 / max(1, n2 - 3))
    z_diff = (z1 - z2) / se
    p_val = float(2.0 * stats.norm.sf(abs(z_diff)))
    return {"fisher_z": float(z_diff), "p_value": p_val}
