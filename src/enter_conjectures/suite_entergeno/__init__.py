"""Programme EC-2026 Suite ENTERGENO: enter-genomics v0.5.0 Upgrades (ENTER-SIS 4.2).

Preserves all 146 legacy studies untouched and adds 34 upgraded ``*-entergeno``
studies powered by ``enter-genomics`` v0.5.0 (ENTER-RESILIENCE RSL-R01..RSL-R20,
enter-cell, enter-spatial, enter-prs, enter-mr, enter-coloc, and cgr-enter).
"""

from __future__ import annotations

from enter_conjectures.suite_entergeno.runner import (
    ENTERGENO_STUDY_IDS,
    run_entergeno_suite,
)

__all__ = [
    "ENTERGENO_STUDY_IDS",
    "run_entergeno_suite",
]
