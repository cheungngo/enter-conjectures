# Integration & Live Discovery Report — `enter-connections v1.0.0` (`enter-conjectures v68.0.0`, `ENTER-KIS 1.0`)

- **Integration**: Natively integrated `cheungngo/enter-connections v1.0.0` into `cheungngo/enter-conjectures v68.0.0` (`src/enter_connections/`, `connections/`, `studies/run_connections.py`, console script `enter-connect`, `docs/ENTER_KIS_1.0.md`, `tests/test_enter_connections_integrated.py`).
- **Governance**: `ENTER-KIS 1.0` (**30/30 PASS**), strict RFC-8259 JSON (`allow_nan=False`), zero bare `assert`s, zero hardcoded container paths (relative `sync_state.json = ".."`), dual-schema `ENTER-SHA256-MANIFEST/2.0` (`55/55` verified).
- **Live Run Against `enter-conjectures v68.0.0` (`1232` studies across `63` suites)**:
  - **Knowledge Graph (`ENTER-KG`)**: `1,674` nodes / `3,061` edges (`connections/databases/build/enter_kg.sqlite` & `enter_kg.graphml`).
  - **Cross-Suite Connections (`ENTER-LINK`)**: `301` discovered connections (`connections/knowledge/connections.jsonl`).
  - **Preserved Contradictions (`ENTER-TENSION`)**: `100` tensions (0 auto-resolved).
  - **Scientific Bridges & Insights (`ENTER-SYNTH`)**: `20` syntheses (`connections/knowledge/scientific_bridges/`).
  - **Falsifiable Hypotheses (`ENTER-HYP`)**: `53` hypotheses (`connections/knowledge/hypotheses.jsonl`).
  - **Interactive Dashboard & LLM Context Packs**: Rebuilt `connections/dashboard/index.html`, `connections/reports/MASTER_SYNTHESIS.md`, `connections/reports/NOVEL_INSIGHTS.md`, and `connections/llm_exports/`.
