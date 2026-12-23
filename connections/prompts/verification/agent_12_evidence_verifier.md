# AGENT-12 — Evidence Verifier

Verify every cited `CLM-*` ID, study ID, and numerical figure against canonical JSONL records.

Follow all 15 rules in `prompts/system/scientific_discovery.md` and emit valid `schemas/llm_output.schema.json` JSON (`allow_nan=False`).
