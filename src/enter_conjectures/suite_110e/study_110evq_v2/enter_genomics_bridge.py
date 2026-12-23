"""Live bridge to cheungngo/enter-genomics (enter_core, enter_mr, enter_coloc)."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any, Dict

import numpy as np
from statsmodels.stats.multitest import multipletests

from .config import DEFAULT_ENTER_GENOMICS_ROOT, REPO_ROOT


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan, dtype=float)
    fin = np.isfinite(arr)
    if fin.any():
        _, q, _, _ = multipletests(arr[fin], method="fdr_bh")
        out[fin] = q
    return out


def wire_enter_genomics(root: Path | None = None) -> Dict[str, Any]:
    """Attach enter-core, enter-mr, and enter-coloc from cheungngo/enter-genomics."""
    eg_root = Path(root) if root is not None else DEFAULT_ENTER_GENOMICS_ROOT
    if not eg_root.exists():
        cand = REPO_ROOT.parents[1] / 'eg_v050' / 'enter-genomics-main'
        if cand.exists():
            eg_root = cand
    pkg_dirs = [
        eg_root / "packages" / "enter-core" / "src",
        eg_root / "packages" / "enter-mr" / "src",
        eg_root / "packages" / "enter-coloc" / "src",
    ]
    for p in pkg_dirs:
        p_str = str(p)
        if p.exists() and p_str not in sys.path:
            sys.path.insert(0, p_str)

    import enter_core
    import enter_mr
    import enter_coloc
    from enter_core import Lifted, acat, simes
    from enter_mr.classical import wald_ratio, anderson_rubin_test, ivw_estimate
    from enter_mr.contracts import EstimandContract, EstimandKind
    from enter_coloc.pipeline import (
        TraitSummary,
        compute_coloc_abf,
        wakefield_log_abf_from_z,
        evaluate_coloc_gate,
    )

    return {
        "versions": {
            "enter_core": str(getattr(enter_core, "__version__", "unknown")),
            "enter_mr": str(getattr(enter_mr, "__version__", "unknown")),
            "enter_coloc": str(getattr(enter_coloc, "__version__", "unknown")),
        },
        "enter_genomics_root": str(eg_root),
        "functions": {
            "bh_fdr": bh_fdr,
            "Lifted": Lifted,
            "acat": acat,
            "simes": simes,
            "wald_ratio": wald_ratio,
            "anderson_rubin_test": anderson_rubin_test,
            "ivw_estimate": ivw_estimate,
            "EstimandContract": EstimandContract,
            "EstimandKind": EstimandKind,
            "TraitSummary": TraitSummary,
            "compute_coloc_abf": compute_coloc_abf,
            "wakefield_log_abf_from_z": wakefield_log_abf_from_z,
            "evaluate_coloc_gate": evaluate_coloc_gate,
        },
    }
