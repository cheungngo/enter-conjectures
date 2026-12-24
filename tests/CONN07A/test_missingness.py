"""Verifies explicit bot_MISS[...] tokens, zero NaN/Infinity JSON compliance, and D09 species quarantine."""
from __future__ import annotations
import json
from pathlib import Path

SUITE_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = SUITE_ROOT / "results/CONN07A"


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


def test_all_json_outputs_strict_rfc8259_and_bar_zero() -> None:
    jsons = list(RES_DIR.rglob("*.json"))
    _check(len(jsons) >= 27, f"Expected >=27 JSON files, found {len(jsons)}")
    for jp in jsons:
        raw = jp.read_text(encoding="utf-8")
        _check("NaN" not in raw and "Infinity" not in raw, f"Non-RFC-8259 token in {jp}")
        parsed = json.loads(raw)
        if "bar_increment" in parsed:
            _check(parsed["bar_increment"] == 0, f"Non-zero bar_increment in {jp}")


def test_explicit_missingness_ledger_and_quarantines() -> None:
    ledger_p = RES_DIR / "CONN07A_MISSINGNESS_LEDGER.jsonl"
    _check(ledger_p.exists(), "Missing CONN07A_MISSINGNESS_LEDGER.jsonl")
    rows = [json.loads(line) for line in ledger_p.read_text(encoding="utf-8").splitlines() if line.strip()]
    tokens = {r["token"] for r in rows}
    _check("bot_MISS[SPECIES_MISMATCH_MUS_MUSCULUS_ONLY]" in tokens, "Missing D09 mouse quarantine token")
    _check("bot_MISS[SPLICE_JUNCTION_NOT_RETAINED]" in tokens, "Missing 3-prime splice junction token")
    _check("bot_MISS[PUBLIC_MATCHED_METABOLOMICS_NOT_ESTABLISHED]" in tokens, "Missing 6-BrTrp metabolomics token")

    va = json.loads((RES_DIR / "individual_studies/CONN07AvA.json").read_text(encoding="utf-8"))
    _check("bot_MISS[SPECIES_MISMATCH_MUS_MUSCULUS_ONLY]" in va["d09_gse260656_quarantine"], "CONN07AvA missing D09 quarantine")
