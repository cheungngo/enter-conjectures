# enter-connections (`cheungngo/enter-connections`)

**Epistemically Governed Cross-Study Knowledge Graph, Connection Discovery, Contradiction Preservation & Hypothesis Synthesis Companion to [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures).**

- **Package Version:** `1.0.0` (`enter-connect` CLI)
- **Governance Standard:** `ENTER-KIS 1.0` (`KIS-01`–`KIS-30`: **30/30 PASS**)
- **Pinned Upstream Source:** `cheungngo/enter-conjectures` release `v57.0.0` (commit `1df8dfe62c10`, grader `v2.42.0`)
- **Integrity Seal:** `ENTER-SHA256-MANIFEST/2.0` (55 sealed artifacts)

## Live Verified Knowledge Base Snapshot

| Metric | Live Verified Count |
|---|---:|
| Graded Studies Indexed | 1067 (57 suites) |
| Atomic Claims (`CLM-*`) | 1770 |
| Canonical Entities | 354 |
| Graded Conjectures | 342 |
| Atlas v9 Targets | 29 |
| Knowledge Graph (`ENTER-KG`) | 1478 nodes / 2751 edges |
| Discovered Connections (`ENTER-LINK`) | 287 (16/25 algorithms fired) |
| Contradictions & Tensions (`ENTER-TENSION`) | 87 (0 auto-resolved) |
| Scientific Bridges & Insights (`ENTER-SYNTH`) | 20 (10 seeded + 10 data-driven) |
| Falsifiable Hypotheses (`ENTER-HYP`) | 50 |
| Typed Missingness (`bot_MISS != 0.0`) | 445 studies |
| Upstream Source Discrepancies Audited | 6 |

## Quickstart

```bash
pip install -e .
python3 scripts/15_run_complete_pipeline.py --source /path/to/enter-conjectures
enter-connect verify --all
enter-connect explore gene SRL
enter-connect ask "SRL splicing cardiac isoform"
python3 -m pytest -q && python3 -O -m pytest -q
python3 benchmarks/run_benchmarks.py
```

## Key Directories

- `src/enter_connections/`: 16 modular engines (`ingestion`, `extraction`, `normalization`, `ontology`, `graph`, `discovery`, `evidence`, `contradictions`, `synthesis`, `hypotheses`, `scoring`, `memory`, `llm`, `provenance`, `validation`, `reporting`, `visualization`, `cli`).
- `scripts/`: 15 reproducible pipeline scripts (`01_sync_source.py`–`15_run_complete_pipeline.py`).
- `knowledge/`: Canonical JSONL tables, scientific bridge dossiers (`BRIDGE-001`–`BRIDGE-020`), provenance, and `ENTER-MEMORY` revision ledger.
- `reports/` & `research/`: Automated Markdown encyclopedia (`MASTER_SYNTHESIS.md`, `CONNECTIONS_INDEX.md`, `CONTRADICTION_REPORT.md`, `EVIDENCE_GAPS.md`, `RESEARCH_PRIORITIES.md`, `SOURCE_DISCREPANCIES.md`, and entity dossiers).
- `llm_exports/` & `prompts/`: Offline Markdown + JSON LLM context packs and `AGENT-01`–`AGENT-14` grounded prompt library.
- `dashboard/index.html`: Self-contained interactive HTML knowledge discovery dashboard.
- `configs/`, `schemas/`, `.github/workflows/`, `benchmarks/`, `tests/`, `manifests/`.
