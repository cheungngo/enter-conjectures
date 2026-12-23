# `ENTER-KIS 1.0` — Knowledge & Inference Standard

`ENTER-KIS 1.0` governs `cheungngo/enter-connections` across 30 executable rules (`KIS-01`–`KIS-30`) stored in `configs/governance.yaml` and enforced programmatically by `enter_connections.validation.kis_validator`.

Key pillars:
- **Provenance & Authority (`KIS-01`, `KIS-14`, `KIS-29`, `KIS-30`):** Every claim traces to a pinned upstream commit and primary artifact; syntheses never cite themselves.
- **Typed Missingness & Statistical Discipline (`KIS-02`, `KIS-06`, `KIS-12`, `KIS-13`, `KIS-25`–`KIS-27`):** `bot_MISS != 0.0`; `p > 0.05` is never equivalence without TOST; colocalization posterior sums must respect normalized probability bounds; generic hubs are IDF-penalized.
- **Decoupled Grading (`KIS-03`, `KIS-21`):** Evidence strength (`E`, tiers `K1`–`K6`/`KX`/`KD`/`KU`/`KM`) and Research Priority (`P`) are computed and stored independently.
- **LLM Governance (`KIS-15`–`KIS-17`, `KIS-28`):** LLM outputs are quarantined in `llm_exports/pending/`, require human review, never create empirical observations, and never mutate canonical `knowledge/` files.
