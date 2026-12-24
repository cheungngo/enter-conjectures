"""Cross-cohort and cross-platform directional replication utilities."""
from __future__ import annotations
import numpy as np
from typing import Dict, Sequence

def directional_replication_summary(effects: Sequence[float], pvals: Sequence[float], alpha: float = 0.05) -> Dict[str, object]:
    eff = [float(e) for e in effects if e is not None and np.isfinite(e)]
    pvs = [float(p) for p in pvals if p is not None and np.isfinite(p)]
    if len(eff) < 2:
        return {"replicated": False, "reason": "bot_MISS[INSUFFICIENT_REPLICATION]"}
    same_sign = all(np.sign(e) == np.sign(eff[0]) for e in eff[1:] if abs(e) > 1e-8)
    both_sig = len(pvs) >= 2 and all(p < alpha for p in pvs[:2])
    return {"same_sign": bool(same_sign), "both_nominal_sig": bool(both_sig), "replicated": bool(same_sign and both_sig)}
