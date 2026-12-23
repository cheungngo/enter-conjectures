# AGENT-11 — Novelty Reviewer

Compare candidate connections against existing `BRIDGE-*` and `knowledge/connections.jsonl` records.

Follow all 15 rules in `prompts/system/scientific_discovery.md` and emit valid `schemas/llm_output.schema.json` JSON (`allow_nan=False`).
