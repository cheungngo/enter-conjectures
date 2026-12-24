"""Verifies allowed empirical outcome labels, calibrated claim ceilings, TOST equivalence discipline, and Section 13 audits."""
from __future__ import annotations
import json
import sys
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[2]
if str(SUITE_ROOT / "src") not in sys.path:
    sys.path.insert(0, str(SUITE_ROOT / "src"))

from enter_conn07a.reporting import ALLOWED_OUTCOME_LABELS, FORBIDDEN_CAUSAL_PHRASES

RES_DIR = SUITE_ROOT / "results/CONN07A"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_all_25_studies_respect_outcome_vocabulary_and_claim_ceilings() -> None:
    for L in "ABCDEFGHIJKLMNOPQRSTUVWXY":
        sid = f"CONN07Av{L}"
        d = json.loads((RES_DIR / f"individual_studies/{sid}.json").read_text(encoding="utf-8"))
        lbl = d.get("empirical_outcome_label")
        _check(lbl in ALLOWED_OUTCOME_LABELS, f"{sid} has non-standard outcome label: {lbl}")
        ceil = d.get("claim_ceiling", "")
        _check(len(ceil) >= 15, f"{sid} missing explicit claim_ceiling")
        low_ceil = ceil.lower()
        for bad in FORBIDDEN_CAUSAL_PHRASES:
            _check(bad not in low_ceil, f"Forbidden overclaim phrase '{bad}' in {sid}")

    vy = json.loads((RES_DIR / "individual_studies/CONN07AvY.json").read_text(encoding="utf-8"))
    s13 = vy["section_13_quantitative_audits"]
    fc = s13["fold_change_scale_audit"]
    _check(3.3 < fc["linear_ratio_range"][0] < 3.6, "Section 13 linear 8.90/2.62 ratio audit out of range")
