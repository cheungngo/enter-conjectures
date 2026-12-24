"""eQTL Catalogue R8 GTEx v10 harmonization and Wakefield ABF prior-sensitivity sweep."""
from __future__ import annotations
from typing import Any, Dict, Sequence
import numpy as np
import enter_coloc
from .studies_axes_1_to_3 import _lifted_float, _load_eqtl_r8_permuted_and_cs

def wakefield_prior_sweep(
    beta1: np.ndarray,
    var1: np.ndarray,
    beta2: np.ndarray,
    var2: np.ndarray,
    p12_grid: Sequence[float] = (1e-6, 1e-5, 1e-4),
) -> Dict[str, Any]:
    grid_out: Dict[str, float] = {}
    for p12 in p12_grid:
        res = enter_coloc.coloc_abf_wakefield(
            beta1=beta1, varbeta1=var1, beta2=beta2, varbeta2=var2, p1=1e-4, p2=1e-4, p12=float(p12)
        )
        grid_out[str(p12)] = float(_lifted_float(res.pp_h4))
    vals = list(grid_out.values())
    span = float(max(vals) - min(vals)) if vals else 0.0
    return {
        "pp_h4_p12_1e5": grid_out.get("1e-05", 0.0),
        "pp_h4_grid": grid_out,
        "max_delta_pp_h4": span,
        "prior_sensitive_hyp_ec_0009": bool(span > 0.25),
    }
