# Contributing to `cheungngo/enter-connections`

All contributions must comply with `ENTER-KIS 1.0` (`configs/governance.yaml` and `docs/ENTER_KIS_1.0.md`):

1. **Strict RFC-8259 JSON:** Never emit `NaN`, `Infinity`, or `-Infinity` in JSON/JSONL artifacts (`allow_nan=False`).
2. **Typed Missingness (`KIS-02`):** Missing scores, unassayed endpoints, or unavailable upstream artifacts must remain `null` or typed `bot_MISS` witnesses—never cast to `0.0`.
3. **Dual-Mode Testing:** Every pull request must pass both `python3 -m pytest -q` and `python3 -O -m pytest -q` (no bare `assert` statements in verification gates or tests).
4. **Canonical vs. LLM Separation (`KIS-15`–`KIS-17`):** LLM-generated candidate insights must land in `llm_exports/pending/` and pass `enter_connections.llm.validator` before human review; they never mutate canonical `knowledge/` records directly.
5. **No Hardcoded Upstream Counts:** All parsers dynamically inspect upstream `enter-conjectures` artifacts.
