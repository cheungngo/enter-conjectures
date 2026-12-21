"""Programme EC-2026 — Suite 106B (106Bv0 + 106BvA–106BvX, Revision 106B-R2, v2.0.0, ENTER-SIS 4.4)."""

__version__ = "2.0.0"
__revision__ = "106B-R2"
__governance__ = "ENTER-SIS 4.4"

from .common import (
    FIG_DIR,
    GOVERNANCE,
    RES_DIR,
    WORK_DIR,
    ensure_workspace_dirs,
)

__all__ = [
    "__version__",
    "__revision__",
    "__governance__",
    "FIG_DIR",
    "GOVERNANCE",
    "RES_DIR",
    "WORK_DIR",
    "ensure_workspace_dirs",
]
