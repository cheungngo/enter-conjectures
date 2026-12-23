"""Live bridge to cheungngo/enter-genomics (enter_core, enter_cell, cgr_enter)."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Dict, Any

import numpy as np
from statsmodels.stats.multitest import multipletests

from .config import DEFAULT_ENTER_GENOMICS_ROOT


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment preserving NaNs."""
    arr = np.asarray(pvals, dtype=float)
    out = np.full_like(arr, np.nan, dtype=float)
    fin = np.isfinite(arr)
    if fin.any():
        _, q, _, _ = multipletests(arr[fin], method="fdr_bh")
        out[fin] = q
    return out


def wire_enter_genomics(root: Path | None = None) -> Dict[str, Any]:
    """Attach enter-core, enter-cell, and cgr-enter from cheungngo/enter-genomics."""
    eg_root = Path(root) if root is not None else DEFAULT_ENTER_GENOMICS_ROOT
    pkg_dirs = [
        eg_root / "packages" / "enter-core" / "src",
        eg_root / "packages" / "enter-cell" / "src",
        eg_root / "packages" / "cgr-enter",
    ]
    for p in pkg_dirs:
        p_str = str(p)
        if p.exists() and p_str not in sys.path:
            sys.path.insert(0, p_str)

    import enter_core
    import enter_cell
    import cgr_enter
    from enter_cell.inference import ClusterVarianceKind, donor_clustered_ols, paired_donor_contrast
    from enter_cell.scoring import compute_gene_universe_certificate, CellScoringMethod
    from cgr_enter.singlecell_audit import audit_expression_scale
    from cgr_enter.donor_inference import exact_donor_signflip_test, donor_cluster_interval

    return {
        "versions": {
            "enter_core": str(getattr(enter_core, "__version__", "unknown")),
            "enter_cell": str(getattr(enter_cell, "__version__", "unknown")),
            "cgr_enter": str(getattr(cgr_enter, "__version__", "unknown")),
        },
        "enter_genomics_root": str(eg_root),
        "functions": {
            "bh_fdr": bh_fdr,
            "donor_clustered_ols": donor_clustered_ols,
            "ClusterVarianceKind": ClusterVarianceKind,
            "paired_donor_contrast": paired_donor_contrast,
            "compute_gene_universe_certificate": compute_gene_universe_certificate,
            "CellScoringMethod": CellScoringMethod,
            "audit_expression_scale": audit_expression_scale,
            "exact_donor_signflip_test": exact_donor_signflip_test,
            "donor_cluster_interval": donor_cluster_interval,
        },
    }
