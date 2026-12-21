"""Programme EC-2026 — Suite 105B (105Bv0 + 105BvA–105BvX, Revision 105B-R2, v2.0.0, ENTER-SIS 4.4)."""

__version__ = "2.0.0"
__revision__ = "105B-R2"
__governance__ = "ENTER-SIS 4.4"

from .common import (
    AXES_24,
    CONFIG_DIR,
    ENTER_GENOMICS_MODULES,
    FIG_DIR,
    FROZEN_MODULES_96,
    GOVERNANCE,
    HYPOTHESES_48,
    RESULTS_DIR,
    ensure_workspace_dirs,
)

__all__ = [
    "__version__",
    "__revision__",
    "__governance__",
    "AXES_24",
    "CONFIG_DIR",
    "ENTER_GENOMICS_MODULES",
    "FIG_DIR",
    "FROZEN_MODULES_96",
    "GOVERNANCE",
    "HYPOTHESES_48",
    "RESULTS_DIR",
    "ensure_workspace_dirs",
]
