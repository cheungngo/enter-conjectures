"""Wired bridge to cheungngo/enter-genomics (enter_core, enter_cell, cgr_enter).

Follows ENTER-SIS 4.4 narrow ImportError-only delegation: never catches broad
Exception so runtime or API bugs surface immediately.
"""

from __future__ import annotations

import os
import tempfile
import sys
from pathlib import Path
from typing import Any, Dict

# Allow local checkout of cheungngo/enter-genomics via env var or tempfile default
_CANDIDATE_ROOTS = [
    os.environ.get("ENTER_GENOMICS_ROOT", ""),
    str(Path(tempfile.gettempdir()) / "enter-genomics"),
]
for _root_str in _CANDIDATE_ROOTS:
    if not _root_str:
        continue
    _root = Path(_root_str)
    if _root.is_dir():
        for _sub in (
            _root / "packages" / "enter-core" / "src",
            _root / "packages" / "enter-cell" / "src",
            _root / "packages" / "cgr-enter",
        ):
            if _sub.is_dir() and str(_sub) not in sys.path:
                sys.path.insert(0, str(_sub))

ENTER_GENOMICS_WIRED = False
ENTER_VERSIONS: Dict[str, str] = {}

try:
    import enter_core
    import enter_cell
    from enter_cell.decomposition import (
        build_cell_claim_ceiling_card,
        kitagawa_composition_decomposition,
    )
    from enter_cell.inference import (
        ClusterVarianceKind,
        donor_clustered_ols,
        paired_donor_contrast,
    )
    from enter_cell.scoring import (
        CellScoringMethod,
        compute_gene_universe_certificate,
    )
    from cgr_enter.donor_inference import (
        donor_cluster_interval,
        donor_influence_diagnostics,
        effective_cluster_count,
        exact_donor_signflip_test,
    )
    from cgr_enter.singlecell_audit import audit_expression_scale

    ENTER_GENOMICS_WIRED = True
    ENTER_VERSIONS = {
        "enter_core": str(getattr(enter_core, "__version__", "unknown")),
        "enter_cell": str(getattr(enter_cell, "__version__", "unknown")),
        "cgr_enter": str(getattr(__import__("cgr_enter"), "__version__", "wired")),
    }
except ImportError as exc:
    raise ImportError(
        "cheungngo/enter-genomics (enter-core, enter-cell, cgr-enter) is required "
        "for 110EvC v2.0 wired execution. Clone https://github.com/cheungngo/enter-genomics "
        "and set ENTER_GENOMICS_ROOT or install packages/enter-core, packages/enter-cell, "
        "and packages/cgr-enter."
    ) from exc


def get_wiring_metadata() -> Dict[str, Any]:
    """Return audit metadata confirming live enter-genomics algorithm wiring."""
    return {
        "enter_genomics_wired": ENTER_GENOMICS_WIRED,
        "versions": dict(ENTER_VERSIONS),
        "algorithms_invoked": [
            "cgr_enter.singlecell_audit.audit_expression_scale",
            "enter_cell.scoring.compute_gene_universe_certificate",
            "enter_cell.decomposition.kitagawa_composition_decomposition",
            "enter_cell.decomposition.build_cell_claim_ceiling_card",
            "enter_cell.inference.donor_clustered_ols (CR2)",
            "enter_cell.inference.paired_donor_contrast",
            "cgr_enter.donor_inference.donor_influence_diagnostics",
            "cgr_enter.donor_inference.donor_cluster_interval",
            "cgr_enter.donor_inference.exact_donor_signflip_test",
            "cgr_enter.donor_inference.effective_cluster_count",
        ],
    }
