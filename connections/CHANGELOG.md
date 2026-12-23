# Changelog

All notable changes to `cheungngo/enter-connections` are documented in this file.

## [1.0.0] - 2026-12-23
- Initial release implementing the complete 12-engine `ENTER-KG` / `ENTER-LINK` / `ENTER-TENSION` / `ENTER-SYNTH` / `ENTER-HYP` / `ENTER-REASON` / `ENTER-MEMORY` architecture under `ENTER-KIS 1.0` (`KIS-01`–`KIS-30`).
- Live dynamic ingestion of `cheungngo/enter-conjectures` with zero hardcoded upstream counts, strict RFC-8259 JSON (`allow_nan=False`), typed missingness (`bot_MISS != 0.0`), 25 deterministic discovery algorithms (`LINK-01`–`LINK-25`), 10 scientific bridge seeds + automated discovery, contradiction classification, 7-axis decoupled evidence vs. priority scoring, offline LLM context-pack generation, interactive dashboard, `BENCH-01`–`BENCH-10` recovery benchmarks, and dual-mode `pytest` verification.
