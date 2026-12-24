```
schema: ENTER-AGENT-README/2.0
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 99.0.0
atlas_edition: "Molecular Resilience Atlas 41.0"
governance_spec: "ENTER-SIS 4.2 / 4.3 / 4.4 + ENTER-KIS 1.0 / 1.1 / 2.0"
total_studies: 1902
total_suites: 90
core_studies_v1_v10: 259
new_studies_v11_v99: 1643
pytest_count: 958
pytest_modes: ["python3 -m pytest", "python3 -O -m pytest"]
public_data_only: true
controlled_access_data: false
synthetic_biological_observations: false
missing_as_zero: false
bar_increment: 0
strict_rfc8259_json: true
companion_repos:
  grader: "https://github.com/cheungngo/enter-conjectures-grader"
  grader_version: "2.83.0"
  methods_engine: "https://github.com/cheungngo/enter-genomics"
lockfile: "integration/enter_ec.lock.json"
integrated_grader:
  package: "enter_conjectures_grader"
  version: "2.83.0"
  source_dir: "src/enter_conjectures_grader/"
  results_dir: "results/grader/"
  study_grades_csv: "results/grader/study_grades_1902.csv"
  finding_grades_csv: "results/grader/finding_grades_all_1902_studies.csv"
  master_report: "results/grader/GRADING_MASTER_REPORT.md"
  cli_wrapper: "studies/run_grader.py"
  console_script: "enter-grade"
  docs: "docs/GRADER_v2.md"
integrated_connections:
  package: "enter_connections"
  version: "2.0.0"
  governance: "ENTER-KIS 2.0"
  source_dir: "src/enter_connections/"
  workspace_dir: "connections/"
  sqlite_kg: "connections/databases/build/enter_kg.sqlite"
  graphml_kg: "connections/databases/build/enter_kg.graphml"
  llm_bundle_json: "connections/llm_exports/json/programme_context_bundle.json"
  cli_wrapper: "studies/run_connections.py"
  console_script: "enter-connect"
  dashboard: "connections/dashboard/index.html"
  docs: "docs/ENTER_KIS_1.0.md"

```

# `cheungngo/enter-conjectures` (`v99.0.0`) — LLM & Autonomous Agent Specification

> **Programme EC-2026 · Molecular Resilience Atlas 41.0 · 1,902 Live Computational Studies · 90 Suites · 107-Study CONN Programme Capstone · 100% Open-Access Public Data**
> **Grader:** `enter-conjectures-grader v2.83.0` (`DRIFT-93`) · **Knowledge Synthesis:** `enter-connections v2.0.0` (`30/30` `ENTER-KIS 2.0`, `10/10` benchmarks) · **Verification:** `958/958` dual-mode `pytest` (`python3` & `python3 -O`)

## 1. Quick-Start Guide for LLMs & Autonomous Agents

This repository is structured for deterministic, zero-hallucination ingestion by LLMs and autonomous research agents. Start from the typed machine-readable entry points below before reading narrative prose.

### 1.1 Canonical Machine-Readable Entry Points

| Purpose | File Path | Format | Notes | 
| ----- | ----- | ----- | ----- | 
| **Single-File LLM Context Bundle** | [connections/llm_exports/json/programme_context_bundle.json](connections/llm_exports/json/programme_context_bundle.json) | JSON | Corpus counts, bridges, hypotheses, contradictions, top entities | 
| **Per-Study Rigor Grades (1,902 rows)** | [results/grader/study_grades_1902.csv](results/grader/study_grades_1902.csv) | CSV | `study_id`, `suite`, `rigor_tier` (`S1`–`S5`), `rigor_score`, `bot_miss_count`, `audit_flags` | 
| **Per-Study Finding Grades (1,902 rows)** | [results/grader/finding_grades_all_1902_studies.csv](results/grader/finding_grades_all_1902_studies.csv) | CSV | `finding_tier` (`A+`–`X`), `composite_priority_score`, `mechanistic_ceiling`, `claim_summary` | 
| **Master Grading & Drift Report** | [results/grader/GRADING_MASTER_REPORT.md](results/grader/GRADING_MASTER_REPORT.md) | Markdown | Suite-by-suite grading breakdown + `DRIFT-01` through `DRIFT-93` audit ledger | 
| **Knowledge Graph (SQLite / GraphML)** | [connections/databases/build/enter_kg.sqlite](connections/databases/build/enter_kg.sqlite) · [connections/databases/build/enter_kg.graphml](connections/databases/build/enter_kg.graphml) | SQLite / GraphML | `2,478` nodes, `5,282` edges, `2,843` atomic claims, `410` discovered cross-suite connections (`0` silent `UNKNOWN`s, `ENTER-KIS 2.0`) | 
| **Pre-Built LLM Context Packs** | [connections/llm_exports/ALL_SCIENTIFIC_BRIDGES.md](connections/llm_exports/ALL_SCIENTIFIC_BRIDGES.md) · [connections/llm_exports/ALL_HIGH_PRIORITY_HYPOTHESES.md](connections/llm_exports/ALL_HIGH_PRIORITY_HYPOTHESES.md) · [connections/llm_exports/ALL_UNRESOLVED_CONTRADICTIONS.md](connections/llm_exports/ALL_UNRESOLVED_CONTRADICTIONS.md) · [connections/llm_exports/ALL_MISSING_EVIDENCE.md](connections/llm_exports/ALL_MISSING_EVIDENCE.md) · [connections/llm_exports/ALL_NEGATIVE_FINDINGS.md](connections/llm_exports/ALL_NEGATIVE_FINDINGS.md) | Markdown | Ready-to-inject context packs plus per-gene (`connections/llm_exports/genes/`) & per-pathway (`connections/llm_exports/pathways/`) briefs | 
| **Agent Operating Rules** | [connections/AGENTS.md](connections/AGENTS.md) · [docs/ENTER_KIS_1.0.md](docs/ENTER_KIS_1.0.md) | Markdown | `KIS-01`–`KIS-30` anti-hallucination, claim-ID citation, and `bot_MISS` rules | 
| **Version & Dependency Lockfile** | [integration/enter_ec.lock.json](integration/enter_ec.lock.json) | JSON | Exact repo/suite versions, `enter-genomics` pins, study totals | 

### 1.2 Repository Layout

```
enter-conjectures/
├── README.md                          # This LLM-first specification & master index (v99.0.0)
├── pyproject.toml                     # Package metadata, entry points (enter-grade, enter-connect)
├── integration/enter_ec.lock.json     # Cross-repo version & suite lockfile
├── src/
│   ├── enter_conjectures/             # Hardened Python pipelines per suite (zero bare asserts)
│   ├── enter_conjectures_grader/      # Integrated automated grader (v2.83.0, DRIFT-01..DRIFT-93)
│   └── enter_connections/             # Integrated KG & cross-suite synthesis engine (v2.0.0, ENTER-KIS 2.0)
├── results/
│   ├── <SUITE>/                       # Strict RFC-8259 per-study JSONs + dual-schema SHA-256 manifests
│   └── grader/                        # Live graded tables (1,902 studies, 1,643 new) & master report
├── connections/
│   ├── databases/build/               # enter_kg.sqlite & enter_kg.graphml (2,478 nodes, 5,282 edges)
│   ├── knowledge/                     # 20 scientific bridges, memory ledger, KIS-30 validation report
│   ├── llm_exports/                   # Single-file JSON bundle + gene/pathway/bridge/contradiction packs
│   ├── reports/                       # MASTER_SYNTHESIS, NOVEL_INSIGHTS, CONTRADICTION_REPORT, EVIDENCE_GAPS
│   ├── schemas/                       # 11 JSON schemas (claim, connection, contradiction, missingness, ...)
│   └── benchmarks/                    # BENCH-01..BENCH-10 live verification suite
├── studies/                           # Per-suite CLI runners (*_run_suite.py), run_grader.py, run_connections.py
├── notebooks/                         # Scrubbed reproducible Jupyter notebooks (zero hardcoded paths)
├── figures/                           # 300-DPI publication figures across suites
├── docs/                              # Per-suite master summaries & forensic AUDIT_*_v*.md reports
└── tests/                             # 958+ dual-mode tests (zero bare asserts; pass under python3 & python3 -O)

```

### 1.3 Epistemic & Engineering Invariants (Mandatory for Automated Parsing)

1. **`PUBLIC_DATA_ONLY = True`**: Every study uses 100% open-access public repositories (GEO, GTEx v8/v10, HPA, TCGA PanCancer Atlas, eQTL Catalogue R8, GWAS Catalog, DepMap/CCLE, Open Targets, ChEMBL, ClinicalTrials.gov v2, openFDA FAERS, AnAge, PDB, UniProt, ENA). Zero controlled-access or synthetic biological observations.

2. **`MISSING_AS_ZERO = False` (`bot_MISS`)**: Unprofiled, unavailable, or underpowered data slots are encoded as explicit typed `bot_MISS[...]` tokens and **never** coerced to `0.0`. Across the corpus, `552` studies record `1,036` typed `bot_MISS` tokens with **`0` zero-imputation violations**.

3. **Strict Causal Ceilings**: Every finding carries an explicit mechanistic ceiling (`L1_EXPLORATORY` < `L2_OBSERVATIONAL_ASSOCIATION` < `L3_GENETIC_CAUSAL` < `L4_INTERVENTIONAL_CAUSAL`) and is penalized for confounding, LD proxy divergence, or composition artifacts.

4. **Strict RFC-8259 JSON & Dual-Schema SHA-256 Sealing**: Zero `NaN`/`Infinity` literals (`allow_nan=False`); manifests follow `ENTER-SHA256-MANIFEST/2.0`.

5. **Reproducible CLI Commands**:

   ```
   PYTHONPATH=src python3 studies/run_grader.py --repo-root . --out-dir results/grader
   PYTHONPATH=src python3 studies/run_connections.py rebuild && PYTHONPATH=src python3 studies/run_connections.py verify
   PYTHONPATH=src python3 connections/benchmarks/run_benchmarks.py
   PYTHONPATH=src python3 -m pytest -q && PYTHONPATH=src python3 -O -m pytest -q
   
   ```

## 2. Matrix of Studies vs. Gradings (`enter-conjectures-grader v2.76.0`)

Every study is scored independently on **Methodological Rigor** (`S1_GOLD`–`S5_STAGED_ONLY`) and **Scientific Finding Tier** (`A+` high-impact replicated positive, `A` strong positive, `B` moderate/partial, `C` preliminary/narrow, `D` explicit falsification/refutation, `M` typed missingness/underpowered boundary, `U` unresolved/ambiguous, `X` confounded/invalidated).

### 2.1 Corpus Cross-Tabulation: Rigor Tier × Finding Tier (`N = 1,893` Studies)

| Rigor Tier \\ Finding Tier | A+ | A | B | C | D | M | U | X | Total | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| `S1_GOLD` | 935 | 184 | 335 | 67 | 142 | 22 | 34 | 20 | **1739** | 
| `S2_HIGH` | 15 | 18 | 33 | 38 | 7 | 17 | 3 | 0 | **131** | 
| `S3_STANDARD` | 0 | 0 | 0 | 2 | 1 | 1 | 1 | 0 | **5** | 
| `S4_EXPLORATORY` | 0 | 0 | 0 | 0 | 0 | 7 | 1 | 0 | **8** | 
| `S5_STAGED_ONLY` | 0 | 0 | 0 | 0 | 0 | 10 | 0 | 0 | **10** | 
| **Total (All 89 Suites)** | **950** | **202** | **368** | **107** | **150** | **57** | **39** | **20** | **1893** | 

### 2.2 Complete 89-Suite × Grading Matrix (`1,893` Studies: `259` Core `v1`–`v10` + `1,634` New `v11`–`v98`)

| \# | Suite | Wave | Studies | S1 | S2 | S3–S5 | A+ | A | B | C | D | M | U | X | Mean Rigor | Mean Priority | Top Study (P) | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| 1 | `108B` | `CORE_V1_TO_V10` | 12 | 5 | 7 | 0 | 2 | 0 | 2 | 8 | 0 | 0 | 0 | 0 | 86.8 | 66.4 | `108BvF` (87.4) | 
| 2 | `108Cv` | `CORE_V1_TO_V10` | 20 | 17 | 3 | 0 | 1 | 11 | 0 | 7 | 0 | 0 | 0 | 1 | 89.7 | 72.7 | `108CvH` (87.5) | 
| 3 | `108Dv` | `CORE_V1_TO_V10` | 20 | 17 | 3 | 0 | 3 | 2 | 4 | 11 | 0 | 0 | 0 | 0 | 92.1 | 69.5 | `108DvT` (89.9) | 
| 4 | `108F` | `CORE_V1_TO_V10` | 20 | 15 | 5 | 0 | 6 | 2 | 0 | 8 | 2 | 0 | 2 | 0 | 91.7 | 72.8 | `108FvR` (91.6) | 
| 5 | `108Ev` | `CORE_V1_TO_V10` | 20 | 18 | 2 | 0 | 0 | 4 | 7 | 6 | 2 | 0 | 1 | 0 | 90.9 | 70.4 | `108EvD` (80.0) | 
| 6 | `108Hv` | `CORE_V1_TO_V10` | 26 | 14 | 12 | 0 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 0 | 86.5 | 66.8 | `108HvJ` (78.4) | 
| 7 | `108G` | `CORE_V1_TO_V10` | 20 | 20 | 0 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | 0 | 0 | 93.7 | 77.6 | `108GvI` (88.9) | 
| 8 | `083D` | `CORE_V1_TO_V10` | 8 | 7 | 0 | 1 | 4 | 3 | 0 | 0 | 0 | 1 | 0 | 0 | 96.4 | 81.7 | `083DvG` (88.9) | 
| 9 | `ENTERGENO` | `CORE_V1_TO_V10` | 34 | 34 | 0 | 0 | 1 | 23 | 3 | 3 | 0 | 0 | 1 | 3 | 96.1 | 76.9 | `108EvC-entergeno` (87.8) | 
| 10 | `CROSSWALK_ENTERGENO` | `CORE_V1_TO_V10` | 59 | 59 | 0 | 0 | 23 | 17 | 0 | 0 | 6 | 0 | 1 | 12 | 95.9 | 82.1 | `108HvU-entergeno` (89.6) | 
| 11 | `108I` | `CORE_V1_TO_V10` | 20 | 17 | 3 | 0 | 4 | 5 | 3 | 5 | 1 | 0 | 1 | 1 | 90.0 | 75.3 | `108IvS` (93.9) | 
| 12 | `083E` | `NEW_V11_TO_V16` | 12 | 7 | 3 | 2 | 2 | 2 | 0 | 0 | 4 | 3 | 1 | 0 | 89.2 | 72.2 | `083EvK` (88.9) | 
| 13 | `083F` | `NEW_V11_TO_V16` | 20 | 20 | 0 | 0 | 10 | 0 | 1 | 4 | 3 | 0 | 2 | 0 | 95.2 | 82.4 | `083FvS` (94.4) | 
| 14 | `083G` | `NEW_V11_TO_V16` | 20 | 20 | 0 | 0 | 4 | 0 | 6 | 3 | 0 | 2 | 5 | 0 | 94.3 | 70.9 | `083GvN` (92.0) | 
| 15 | `083H` | `NEW_V11_TO_V16` | 24 | 19 | 5 | 0 | 5 | 8 | 1 | 6 | 1 | 0 | 0 | 3 | 89.1 | 77.3 | `083HvU` (90.9) | 
| 16 | `109A` | `NEW_V11_TO_V16` | 24 | 24 | 0 | 0 | 2 | 5 | 9 | 7 | 0 | 0 | 1 | 0 | 93.4 | 72.1 | `109AvX` (87.8) | 
| 17 | `109B` | `NEW_V11_TO_V16` | 12 | 12 | 0 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 94.2 | 80.6 | `109BvD` (90.9) | 
| 18 | `109C` | `NEW_V11_TO_V16` | 24 | 24 | 0 | 0 | 6 | 8 | 7 | 3 | 0 | 0 | 0 | 0 | 95.1 | 78.4 | `109CvP` (91.6) | 
| 19 | `109D` | `NEW_V11_TO_V16` | 12 | 12 | 0 | 0 | 5 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 95.0 | 84.2 | `109DvL` (91.9) | 
| 20 | `ENTERGENO3` | `NEW_V11_TO_V16` | 61 | 61 | 0 | 0 | 28 | 33 | 0 | 0 | 0 | 0 | 0 | 0 | 97.3 | 83.5 | `EGC-sci-v17X-18-entergeno` (91.9) | 
| 21 | `110A` | `NEW_V11_TO_V16` | 13 | 3 | 5 | 5 | 4 | 1 | 0 | 3 | 1 | 3 | 1 | 0 | 81.4 | 67.0 | `110AvL` (87.8) | 
| 22 | `110C` | `NEW_V11_TO_V16` | 13 | 6 | 7 | 0 | 5 | 6 | 0 | 0 | 1 | 1 | 0 | 0 | 87.5 | 78.6 | `110CvH` (87.5) | 
| 23 | `110B` | `NEW_V11_TO_V16` | 13 | 6 | 7 | 0 | 2 | 2 | 2 | 1 | 5 | 1 | 0 | 0 | 85.2 | 73.8 | `110BvA` (87.5) | 
| 24 | `110D` | `NEW_V11_TO_V16` | 13 | 6 | 7 | 0 | 5 | 0 | 3 | 4 | 1 | 0 | 0 | 0 | 86.5 | 74.0 | `110DvC` (87.5) | 
| 25 | `111A` | `NEW_V11_TO_V16` | 13 | 7 | 6 | 0 | 7 | 0 | 5 | 0 | 1 | 0 | 0 | 0 | 89.1 | 79.4 | `111AvL` (87.8) | 
| 26 | `111B` | `NEW_V11_TO_V16` | 12 | 2 | 10 | 0 | 4 | 1 | 0 | 6 | 0 | 1 | 0 | 0 | 83.3 | 68.2 | `111BvL` (87.8) | 
| 27 | `111C` | `NEW_V11_TO_V16` | 17 | 17 | 0 | 0 | 9 | 0 | 4 | 0 | 2 | 1 | 1 | 0 | 99.2 | 80.4 | `111CvM` (90.0) | 
| 28 | `111D` | `NEW_V11_TO_V16` | 24 | 24 | 0 | 0 | 14 | 0 | 9 | 0 | 0 | 1 | 0 | 0 | 98.2 | 81.8 | `111DvQ` (90.0) | 
| 29 | `106A` | `NEW_V11_TO_V16` | 6 | 6 | 0 | 0 | 4 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 94.0 | 84.7 | `106AvE` (87.8) | 
| 30 | `105A` | `NEW_V11_TO_V16` | 5 | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93.0 | 87.5 | `105AvA` (87.5) | 
| 31 | `105B` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 14 | 0 | 10 | 0 | 1 | 0 | 0 | 0 | 97.5 | 82.1 | `105BvB` (87.8) | 
| 32 | `106B` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 8 | 0 | 16 | 0 | 1 | 0 | 0 | 0 | 98.0 | 79.0 | `106BvH` (87.8) | 
| 33 | `086S` | `NEW_V11_TO_V16` | 5 | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.6 | 87.7 | `086SvB` (87.8) | 
| 34 | `103B` | `NEW_V11_TO_V16` | 7 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 74.0 | 46.7 | `103BvA` (46.7) | 
| 35 | `103E` | `NEW_V11_TO_V16` | 7 | 7 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 97.0 | 87.7 | `103EvA` (87.8) | 
| 36 | `082A` | `NEW_V11_TO_V16` | 6 | 6 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `082AvB` (87.8) | 
| 37 | `074D` | `NEW_V11_TO_V16` | 5 | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `074DvB` (87.8) | 
| 38 | `104A` | `NEW_V11_TO_V16` | 5 | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `104AvA` (87.8) | 
| 39 | `084C` | `NEW_V11_TO_V16` | 20 | 20 | 0 | 0 | 15 | 0 | 2 | 0 | 2 | 1 | 0 | 0 | 97.9 | 83.9 | `084CvJ` (87.8) | 
| 40 | `087G` | `NEW_V11_TO_V16` | 13 | 13 | 0 | 0 | 9 | 0 | 3 | 0 | 1 | 0 | 0 | 0 | 98.9 | 84.2 | `087Gv0` (87.8) | 
| 41 | `094I` | `NEW_V11_TO_V16` | 13 | 13 | 0 | 0 | 4 | 0 | 6 | 0 | 1 | 2 | 0 | 0 | 96.4 | 75.6 | `094Iv0` (87.8) | 
| 42 | `107A` | `NEW_V11_TO_V16` | 6 | 6 | 0 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 97.7 | 87.7 | `107AvD` (87.8) | 
| 43 | `104B` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 14 | 0 | 7 | 0 | 4 | 0 | 0 | 0 | 96.4 | 82.8 | `104BvB` (87.8) | 
| 44 | `011C` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 16 | 0 | 6 | 0 | 3 | 0 | 0 | 0 | 97.8 | 83.6 | `011CvB` (87.8) | 
| 45 | `091J` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 15 | 0 | 7 | 0 | 3 | 0 | 0 | 0 | 98.6 | 83.3 | `091Jv0` (87.8) | 
| 46 | `104C` | `NEW_V11_TO_V16` | 27 | 27 | 0 | 0 | 9 | 0 | 10 | 0 | 5 | 3 | 0 | 0 | 97.2 | 77.7 | `104Cv0` (87.8) | 
| 47 | `091L` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 14 | 0 | 9 | 0 | 2 | 0 | 0 | 0 | 98.0 | 82.4 | `091Lv0` (87.8) | 
| 48 | `091K` | `NEW_V11_TO_V16` | 25 | 25 | 0 | 0 | 15 | 0 | 6 | 0 | 1 | 3 | 0 | 0 | 98.3 | 80.2 | `091Kv0` (87.8) | 
| 49 | `104D` | `NEW_V11_TO_V16` | 27 | 27 | 0 | 0 | 11 | 0 | 7 | 0 | 7 | 2 | 0 | 0 | 95.4 | 79.8 | `104DvI` (87.8) | 
| 50 | `102B` | `NEW_V11_TO_V16` | 5 | 5 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 94.4 | 87.6 | `102BvC` (87.8) | 
| 51 | `102C` | `NEW_V11_TO_V16` | 3 | 3 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 95.3 | 87.6 | `102CvG` (87.8) | 
| 52 | `107B` | `NEW_V11_TO_V16` | 36 | 36 | 0 | 0 | 32 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 93.0 | 86.3 | `107Bv0` (87.5) | 
| 53 | `102D` | `NEW_V11_TO_V16` | 2 | 2 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.5 | 87.7 | `102DvD` (87.8) | 
| 54 | `084D` | `NEW_V11_TO_V16` | 40 | 40 | 0 | 0 | 35 | 0 | 1 | 0 | 0 | 4 | 0 | 0 | 98.8 | 83.9 | `084Dv0` (87.8) | 
| 55 | `102E` | `NEW_V11_TO_V16` | 2 | 2 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93.0 | 87.5 | `102EvA` (87.5) | 
| 56 | `110E` | `NEW_V11_TO_V16` | 33 | 28 | 5 | 0 | 11 | 0 | 10 | 0 | 8 | 3 | 1 | 0 | 92.4 | 75.1 | `110EvF` (87.8) | 
| 57 | `108J` | `NEW_V11_TO_V16` | 33 | 33 | 0 | 0 | 9 | 11 | 8 | 0 | 4 | 1 | 0 | 0 | 92.9 | 77.7 | `108JvA` (87.8) | 
| 58 | `110G` | `NEW_V11_TO_V16` | 13 | 8 | 5 | 0 | 3 | 0 | 10 | 0 | 0 | 0 | 0 | 0 | 92.1 | 75.3 | `110GvD` (87.8) | 
| 59 | `110H` | `NEW_V11_TO_V16` | 36 | 29 | 7 | 0 | 10 | 3 | 22 | 0 | 0 | 1 | 0 | 0 | 92.4 | 75.3 | `110HvAG` (87.8) | 
| 60 | `112A` | `NEW_V11_TO_V16` | 33 | 30 | 3 | 0 | 11 | 5 | 11 | 0 | 5 | 1 | 0 | 0 | 93.3 | 77.8 | `112AvL` (87.8) | 
| 61 | `110F` | `NEW_V11_TO_V16` | 33 | 29 | 4 | 0 | 19 | 3 | 7 | 0 | 0 | 3 | 1 | 0 | 94.4 | 78.9 | `110FvB` (87.8) | 
| 62 | `112B` | `NEW_V11_TO_V16` | 17 | 17 | 0 | 0 | 7 | 0 | 8 | 0 | 2 | 0 | 0 | 0 | 96.4 | 79.7 | `112BvF` (87.8) | 
| 63 | `112C` | `NEW_V11_TO_V16` | 33 | 31 | 1 | 1 | 9 | 1 | 21 | 0 | 1 | 0 | 1 | 0 | 92.7 | 75.5 | `112CvC` (87.8) | 
| 64 | `011D` | `NEW_V11_TO_V16` | 33 | 29 | 4 | 0 | 15 | 0 | 14 | 0 | 4 | 0 | 0 | 0 | 94.8 | 80.1 | `011DvA` (87.8) | 
| 65 | `112D` | `NEW_V11_TO_V16` | 33 | 31 | 2 | 0 | 9 | 3 | 20 | 0 | 0 | 1 | 0 | 0 | 95.3 | 76.4 | `112DvA` (87.8) | 
| 66 | `011E` | `NEW_V11_TO_V16` | 60 | 58 | 2 | 0 | 28 | 0 | 24 | 0 | 8 | 0 | 0 | 0 | 94.4 | 80.1 | `011EvA` (87.8) | 
| 67 | `113A` | `NEW_V11_TO_V16` | 53 | 51 | 2 | 0 | 27 | 0 | 21 | 0 | 4 | 1 | 0 | 0 | 94.1 | 79.2 | `113AvA` (87.8) | 
| 68 | `084E` | `NEW_V11_TO_V16` | 40 | 36 | 4 | 0 | 20 | 9 | 9 | 0 | 2 | 0 | 0 | 0 | 94.3 | 81.1 | `084EvB` (87.8) | 
| 69 | `109E` | `NEW_V11_TO_V16` | 24 | 18 | 6 | 0 | 5 | 14 | 3 | 0 | 1 | 1 | 0 | 0 | 91.2 | 78.1 | `109EvW` (87.8) | 
| 70 | `113B` | `NEW_V11_TO_V16` | 13 | 13 | 0 | 0 | 7 | 3 | 1 | 0 | 2 | 0 | 0 | 0 | 95.5 | 82.9 | `113BvA` (87.8) | 
| 71 | `113C` | `NEW_V11_TO_V16` | 53 | 53 | 0 | 0 | 41 | 0 | 0 | 6 | 2 | 2 | 2 | 0 | 98.5 | 82.7 | `113CvY` (90.3) | 
| 72 | `REV001` | `NEW_V11_TO_V16` | 12 | 12 | 0 | 0 | 9 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 98.2 | 86.4 | `REV001vI` (89.5) | 
| 73 | `CONN01` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 96.9 | 86.6 | `CONN01vD` (90.0) | 
| 74 | `CONN02` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 96.9 | 86.3 | `CONN02vC` (90.0) | 
| 75 | `REV001B` | `NEW_V11_TO_V16` | 33 | 32 | 1 | 0 | 28 | 0 | 0 | 0 | 4 | 0 | 1 | 0 | 98.8 | 86.3 | `REV001BvT` (92.3) | 
| 76 | `CONN03` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 96.9 | 87.0 | `CONN03vC` (90.3) | 
| 77 | `REV002A` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 87.5 | `REV002AvC` (90.0) | 
| 78 | `CONN04` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 97.7 | 86.5 | `CONN04vC` (90.0) | 
| 79 | `CONN05` | `NEW_V11_TO_V16` | 8 | 8 | 0 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.2 | 87.8 | `CONN05vA` (90.3) | 
| 80 | `REV002B` | `NEW_V11_TO_V16` | 27 | 26 | 0 | 1 | 16 | 0 | 5 | 0 | 5 | 1 | 0 | 0 | 96.3 | 83.1 | `REV002BvF` (90.3) | 
| 81 | `CONN06` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.5 | `CONN06vD` (90.3) | 
| 82 | `REV001C` | `NEW_V11_TO_V16` | 53 | 51 | 0 | 2 | 49 | 0 | 0 | 0 | 2 | 2 | 0 | 0 | 97.7 | 86.2 | `REV001CvQ` (90.3) |
| 83 | `CONN01B` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 96.9 | 87.0 | `CONN01BvE` (90.0) |
| 84 | `CONN02B` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | `CONN02BvC` (90.0) |
| 85 | `CONN03B` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 98.4 | 87.1 | `CONN03BvE` (90.0) |
| 86 | `CONN04B` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | `CONN04BvE` (90.0) |
| 87 | `REV002C` | `NEW_V11_TO_V16` | 41 | 40 | 0 | 1 | 22 | 0 | 0 | 0 | 11 | 1 | 7 | 0 | 97.8 | 80.7 | `REV002CvM` (90.3) |
| 88 | `REV001D` | `NEW_V11_TO_V16` | 79 | 76 | 0 | 3 | 64 | 0 | 0 | 0 | 3 | 3 | 9 | 0 | 97.9 | 83.2 | `REV001DvAU` (90.3) |
| 89 | `CONN05B` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | `CONN05BvF` (90.3) |
| 90 | `CONN06B` | `NEW_V11_TO_V16` | 9 | 9 | 0 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 88.0 | `CONN06BvB` (92.3) |
| — | **ALL 90 SUITES** | `CORE+NEW` | **1902** | **1752** | **131** | **19** | **983** | **202** | **368** | **107** | **142** | **53** | **27** | **20** | **95.1** | **80.3** | `083FvS` / `083FvQ` (94.4) |

## 3. Most Promising Findings (Top `S1_GOLD` + `A+` Live Adjudications)

The table below highlights the highest-priority, rigorously adjudicated findings across the corpus (all `S1_GOLD` rigor, `A+` finding tier, live public cohorts, verified in [results/grader/finding_grades_all_1902_studies.csv](results/grader/finding_grades_all_1902_studies.csv)).

### 3.1 Top-Priority Positive Discoveries & Mechanistic Bridges

| Domain | Study ID (Suite) | Priority | Key Empirical Result & Public Cohort Grounding | 
| ----- | ----- | ----- | ----- | 
| **Vascular & Senolytic Intervention** | `083FvS` (`083F`) | **94.4** | Human randomized arterial quercetin trial (`GSE278420`, exact 924-permutation randomization) reconciled against GTEx v8 3-artery baseline, isolating vascular senescence-modulating response signatures. | 
| **Metformin Context-Specificity** | `083FvQ` (`083F`) | **94.4** | Cross-trial human metformin atlas spanning MILES (`GSE107894`), MASTERS, bed-rest, 7-day recovery, and decoupled organ-chip (`GSE330098`), proving metformin's transcriptional direction depends strictly on baseline metabolic/disuse state. | 
| **Splicing & Isoform Causality** | `083FvA` (`083F`) · `CONN02vC` (`CONN02`) | **94.1** / **90.0** | Cardiac/skeletal sarcalumenin (`SRL`) isoform switching (`ENST00000399609` / `537996` / `572111`) coupled to `ATP2A2` ER $\text{Ca}^{2+}$ handling (`M11`) across aging and resistance training (`BRIDGE-001`, `L3_GENETIC_CAUSAL`). | 
| **Cross-Modal Resilience Score** | `108IvS` (`108I`) · `083HvQ` (`083H`) | **93.9** / **90.7** | Platform-invariant `Molecular_Resilience_Score_v2` combining A08 proteomics and A16 chromatin/transcriptomic axes, externally validated across independent aging and intervention cohorts. | 
| **Multi-Cohort Muscle Geometry** | `083FvT` (`083F`) · `083GvA` (`083G`) | **92.4** / **91.9** | 10-vector skeletal muscle resilience geometry across 11 human cohorts plus replicated disuse molecular memory (`GSE310344` `B -> A1 -> R -> A2` $\rho = 0.846$; `GSE224900` bed rest $\rho = 0.903$). | 
| **DNA-Damage Memory & Carcinogenesis** | `REV001BvT` (`REV001B`) · `REV001CvR` (`REV001C`) | **92.3** / **90.3** | In `GSE332646` ($n=213$ mice, `14,451` orthologs), wild-type livers resolve NDMA stress (`1,013 -> 0` DEGs by Wk10/Mo10) whereas `Mgmt-/-` retains `956` (Wk10) / `503` (Mo10) persistent DEGs; Rat DEN HCC (`GSE182860`) translates to Human HCC (`GSE6764`, $r=+0.510$) and `TCGA-LIHC` top-200 ($\text{OR}=1.812, p=5.61\times 10^{-4}$). | 
| **Comparative Mammalian Longevity** | `083FvN` (`083F`) · `083HvU` (`083H`) | **92.0** / **90.9** | Phylogenetic GLS (`PGLS`) + body-mass-adjusted mammalian longevity transcriptomics (`GSE227359`, `GSE190756`) confirming evolutionarily conserved intervention-associated resilience modules. | 
| **Cancer–HIV Host Immunogenomics** | `109DvL` (`109D`) · `109CvP` (`109C`) · `109BvD` (`109B`) | **91.9** / **91.6** / **90.9** | Integrated immunotherapy provenance & toxicity atlas linking natural `PD-1` loss (`109BvD`), longitudinal host epigenetic recovery (`109CvP`), and cancer–HIV compensatory resilience (`BRIDGE-007`). | 
| **Parkinson's CGR-v2 & ALS/FTLD** | `113CvX`–`113CvY` (`113C`) · `110EvAF` (`110E`) | **90.3** / **87.8** | Live GTEx v2 colocalization + Cochran-Q triangulation separating Parkinson's Initiator vs. Amplifier axes (`113C-R2`, 53 studies) and ALS/FTLD `C9orf72`–`STMN2`–`UNC13A` splicing/resilience architecture (`110E-R2`). | 
| **7q22.3 Vascular Effector & NVU CD40** | `CONN05vA` (`CONN05`) · `CONN03vC` (`CONN03`) | **90.3** / **90.3** | Resolves `7q22.3` vascular effector architecture (`CONN05`, `8/8 A+`) and cross-organ `CD40` splicing / neurovascular unit (NVU) endothelium-vs-myeloid deconvolution (`CONN03`). | 
| **Immunometabolic Psychiatry Biotypes** | `REV002BvI` / `REV002BvF` (`REV002B`) · `REV002AvC` (`REV002A`) | **90.3** / **90.0** | Single-nucleus, spatial neurobiology, and immunometabolic biotype stratification across major affective disorders (`REV002A`, `REV002B`), separating neuroimmune inflammation from metabolic fatigue. | 
| **Post-Mitotic `BRCA1`–`BARD1` Resilience** | `CONN06vD` / `CONN06vE` (`CONN06`) | **90.3** | Despite strong mitotic enrichment (`2.48x` `BRCA1`, `5.73x` `BARD1`), post-mitotic DNA-repair resilience persists after proliferation PC adjustment while bounding `107BvX` `HDAC1`/`ABAT` refutations. | 
| **Sex-Dependent Psychiatric Bioenergetics** | `111CvM` (`111C`) · `111DvS` (`111D`) | **90.0** / **90.0** | Live BA9 eQTL colocalization (`111C-R2`) and XCI/estrogen receptor bioenergetic divergence (`111D-R2`) establishing sex-stratified synaptic and ER $\text{Ca}^{2+}$ vulnerability (`BRIDGE-005`). |
| **Tri-Axis Polyamine–OXPHOS–`ORAI1`** | `CONN01BvE` / `CONN01BvC` (`CONN01B`) | **90.0** / **87.8** | Resolves `TENS-0019` via dual-haplotype `ORAI1` cis-eQTL colocalization (`Whole_Blood` $\leftrightarrow$ `Artery_Aorta` $\text{PP.H4}=0.9233$, `Muscle_Skeletal` $\text{PP.H4}=0.8739$), confirms composition-independent `CCDC71L`–`ORAI1` (`CONN-00328`), proves universal MitoCarta 3.0 OXPHOS Complexes I–V translational collapse under `EIF5A`/`DOHH` KO ($z=-9.047, p=0.001$), and prioritizes `ORAI1` (`Zegocractin`) over contraindicated `DHPS`/`DOHH` inhibitors. | 

### 3.2 High-Value Falsifications, Refutations & Epistemic Boundaries (`D` / `M` / `X`)

Equally important to the programme's scientific reliability are explicit negative results (`135 D`, `53 M`, `20 X` studies) that prevent downstream overclaiming:

| Boundary / Trap | Anchor Study | Verdict | Mechanism Proven | 
| ----- | ----- | ----- | ----- | 
| **Single-Nucleus Composition Artifact** | `CONN04vA` (`113CvZ`) | `REFUTED` (`D`) | Kitagawa decomposition of `83,484` midbrain nuclei (`29` donors, `GSE243639`) proves apparent bulk-tissue ALS–PD `SARM1`/`NMNAT2` signal is a cell-proportion artifact. | 
| **Proliferation Confounding Boundary** | `CONN06vA` (`CONN-00056`) | `SUPPORTED` Boundary | Across `5` live GEO cohorts ($N=298$), proliferation PC adjustment sharply attenuates `SENESCENCE` $\leftrightarrow$ `CCT_TRIC` coupling, defining a mandatory mitotic-vs-post-mitotic covariate guard. | 
| **Scalar-Leverage 3'DGE Inflation** | `REV001CvA` (`REV001C`) | `FALSIFIED` (`D`) | Replacing scalar leverage with exact multivariate $(X^T W_g X)^{-1}$ in `limma-voom` collapses 3'DGE NNK DEGs from `1,812 -> 9` (SFL `36 -> 8`) and drops `DDIT4` LOBO to `0/6`. | 
| **Proteomics & `n=1` Spatial Firewalls** | `REV001CvAB` · `REV001CvAI`–`AJ` | `INVALIDATED_PROVENANCE` / `EXPLORATORY` | Audits `PXD021142` as `RELATED_STUDY` (`bot_MISS`, zero imputation) and quarantines `GSE332601` (`n=1`/arm) to `WITHIN_SECTION_DESCRIPTIVE_ONLY`. | 
| **Pan-Psychiatric Splicing Boundary** | `CONN03vD` (`CONN03`) | `REFUTED` (`D`) | Falsifies naive pan-psychiatric generalization of `CD40` cross-organ splicing outside specific myeloid/NVU contexts. | 
| **Between- vs. Within-Tissue Paradox** | `083GvJ` (`083G`) | `CONTEXT_DEPENDENT` | GTEx v8 ($n=17,382$) OXPHOS–GSH coupling is null between tissues ($r=0.184, p=0.183$) but strongly coupled within tissues, warning against Simpson's paradox in bulk pan-tissue scans. |
| **`TENS-0018` (`ODC1`) Confounding Null** | `CONN01BvD` (`CONN01B`) | `REFUTED` (`D`) | Proliferation PC1 + macrophage CR2 adjustment collapses apparent `ODC1` directionality splits to a uniform null across `GSE43292`, `GSE113957`, and `GSE68719` (Cochran $Q=0.10, I^2=0.0\%, p_{\text{het}}=0.953$; TOST-equivalent in aging and PD cortex). | 

## 4. Most Remarkable `enter-connections v1.0.0` Results

The integrated `enter-connections v1.0.0` engine continuously ingests all `1,884` studies (`88` suites) into a unified, provenance-sealed Knowledge Graph under `ENTER-KIS 1.0` (`30/30` governance rules PASS, `10/10` benchmarks PASS).

### 4.1 Live Knowledge Graph Telemetry

| Metric | Live Value | Source Artifact | 
| ----- | ----- | ----- | 
| **Indexed Corpus** | `1,884` studies · `88` suites · `2,805` atomic claims · `486` entities | [connections/reports/MASTER_SYNTHESIS.md](connections/reports/MASTER_SYNTHESIS.md) | 
| **Knowledge Graph Topology** | `2,458` nodes · `5,175` edges · `773` dataset-overlap pairs | [connections/knowledge/graph_summary.json](connections/knowledge/graph_summary.json) | 
| **Cross-Suite Connections** | `393` total across `16` fired algorithms (`54 K1_ESTABLISHED`, `275 K2_REPLICATED`, `32 K3_CONVERGENT`, `10 KD_REFUTED`, `21 KM_MISSING`, `1 KX_CONFOUNDED`) | [connections/knowledge/connections_summary.json](connections/knowledge/connections_summary.json) | 
| **Preserved Contradictions** | `155` tracked (`120` confounder attenuation, `21` context dependence, `5` insufficient power, `5` direct contradictions, `3` metadata conflicts, `1` failed replication) | [connections/reports/CONTRADICTION_REPORT.md](connections/reports/CONTRADICTION_REPORT.md) | 
| **Falsifiable Hypotheses** | `51` active (`36 PRIORITIZED`, `15 PROPOSED`; `10 K1_CANONICAL_CONVERGENT`, `10 K1_ESTABLISHED`, `16 KX_CONFLICTING`, `15 K4_SPECULATIVE_EXPLORATORY`) | [connections/research/EXECUTIVE_RESEARCH_AGENDA.md](connections/research/EXECUTIVE_RESEARCH_AGENDA.md) | 
| **Typed Missingness (`bot_MISS`)** | `552` studies · `1,036` tokens · **`0` zero-imputations** | [connections/reports/EVIDENCE_GAPS.md](connections/reports/EVIDENCE_GAPS.md) | 

### 4.2 Top Canonical Convergent Scientific Bridges (`BRIDGE-001`–`BRIDGE-010`)

| Bridge ID | Cross-Suite Mechanistic Axis | Tier | Priority | Ceiling | Matched Studies | Brief | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| `BRIDGE-001` | Splicing & Isoform Architecture (`SRL`, `MAPT`, `BIN1`, `OAS1`) | `K1_CANONICAL_CONVERGENT` | `98.0` | `L3_GENETIC_CAUSAL` | 30 | [BRIDGE-001.md](connections/knowledge/scientific_bridges/BRIDGE-001.md) | 
| `BRIDGE-002` | Bioenergetic & Mitochondrial Translation Resilience (Brain, Heart, Aging) | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-002.md](connections/knowledge/scientific_bridges/BRIDGE-002.md) | 
| `BRIDGE-003` | Innate Immunity, `OAS`–`RNase L`–`RTCB` RNA Repair & Neuro-Systemic Inflammation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L3_GENETIC_CAUSAL` | 25 | [BRIDGE-003.md](connections/knowledge/scientific_bridges/BRIDGE-003.md) | 
| `BRIDGE-004` | Glutamatergic Excitotoxicity, ER $\text{Ca}^{2+}$ Homeostasis & Synaptic Resilience | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-004.md](connections/knowledge/scientific_bridges/BRIDGE-004.md) | 
| `BRIDGE-005` | Sex-Dependent Bioenergetics, XCI & Estrogen Signaling | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-005.md](connections/knowledge/scientific_bridges/BRIDGE-005.md) | 
| `BRIDGE-007` | Host Immunogenomics, Viral Restriction & Cancer–HIV Compensation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-007.md](connections/knowledge/scientific_bridges/BRIDGE-007.md) | 
| `BRIDGE-008` | Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap | `K1_CANONICAL_CONVERGENT` | `98.0` | `L1_EXPLORATORY` | 30 | [BRIDGE-008.md](connections/knowledge/scientific_bridges/BRIDGE-008.md) | 
| `BRIDGE-009` | LD Proxy & Horizontal Pleiotropy Boundaries in MR/Coloc Triangulation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L3_GENETIC_CAUSAL` | 30 | [BRIDGE-009.md](connections/knowledge/scientific_bridges/BRIDGE-009.md) | 
| `BRIDGE-010` | Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-010.md](connections/knowledge/scientific_bridges/BRIDGE-010.md) | 
| `BRIDGE-006` | ER Protein Quality Control (`FOXRED2`/`TXNDC16`) & 6-BrTrp Metabolic Stress | `K1_CANONICAL_CONVERGENT` | `78.0` | `L3_GENETIC_CAUSAL` | 7 | [BRIDGE-006.md](connections/knowledge/scientific_bridges/BRIDGE-006.md) | 

### 4.3 Most Remarkable Novel Data-Driven Bridges & Link Predictions (`BRIDGE-011`–`BRIDGE-020`)

Automatically discovered by the 16 active graph-mining algorithms (`LINK-01`, `LINK-19`, `LINK-20`, `LINK-25`, etc.) in [connections/reports/NOVEL_INSIGHTS.md](connections/reports/NOVEL_INSIGHTS.md):

| Bridge ID | Algorithm | Discovered Cross-Suite Connection | Priority | Suites / Studies | Brief |
| ----- | ----- | ----- | ----- | ----- | ----- |
| `BRIDGE-012` / `018` | `LINK-20` (Atlas Triangulation) | **`NAMPT`** and **`DOHH`** Atlas v9 targets triangulated across metabolic, cardiac, ALS, and polyamine-hypusination suites | **79.55** | 5 suites / 5–7 studies | [BRIDGE-012.md](connections/knowledge/scientific_bridges/BRIDGE-012.md) · [BRIDGE-018.md](connections/knowledge/scientific_bridges/BRIDGE-018.md) |
| `BRIDGE-013` / `016` / `019` | `LINK-25` (Causal-Obs Triangulation) | **`NAMPT`**, **`ORAI1`**, and **`DOHH`** joint genetic-causal and observational evidence convergence (promoted by `CONN01B`) | **78.95** | 4–5 suites / 5–12 studies | [BRIDGE-013.md](connections/knowledge/scientific_bridges/BRIDGE-013.md) · [BRIDGE-016.md](connections/knowledge/scientific_bridges/BRIDGE-016.md) · [BRIDGE-019.md](connections/knowledge/scientific_bridges/BRIDGE-019.md) |
| `BRIDGE-011` / `017` / `020` | `LINK-01` (Shared Gene) | **`NAMPT`**, **`DOHH`**, and **`SIRT5`** cross-suite convergence (`5`–`6` suites each) | **78.25** | 5–6 suites / 5–8 studies | [BRIDGE-011.md](connections/knowledge/scientific_bridges/BRIDGE-011.md) · [BRIDGE-017.md](connections/knowledge/scientific_bridges/BRIDGE-017.md) · [BRIDGE-020.md](connections/knowledge/scientific_bridges/BRIDGE-020.md) |
| `BRIDGE-015` | `LINK-20` (Atlas Triangulation) | **`ORAI1`** SOCE calcium-channel target triangulated across `12` studies (`CONN01`, `CONN01B`, vascular & muscle QTLs) | **76.55** | 4 suites / 12 studies | [BRIDGE-015.md](connections/knowledge/scientific_bridges/BRIDGE-015.md) |
| `BRIDGE-014` | `LINK-01` (Shared Gene) | **`ORAI1`** cross-suite convergence linking `CCDC71L` vascular bridge (`CONN-00328`) and dual-haplotype eQTLs (`TENS-0019`) | **75.25** | 4 suites / 12 studies | [BRIDGE-014.md](connections/knowledge/scientific_bridges/BRIDGE-014.md) | 

## Suite `REV001D` (`REV001D-R1`, v1.0.0 — Added in `v97.0.0`, `DRIFT-91`)

* **Scope:** 79 live public-data studies (`REV001Dv0` + `REV001DvA`–`REV001DvBZ`) across 12 Research Tracks, 72 frozen modules (`NOC-PUBLIC72-v1.0`), 72 anchor genes (`NOC-ANCHOR72-v1.0`), 64 evidence dimensions (9,216-slot Unified Atlas), 160 prospectively registered hypotheses (`REV001D-H001`–`H160`), 40-paradox ledger (`P01`–`P40`), and `ENTER-NOC-CONNECTIONS` KG (`169` nodes / `197` edges / `343` atomic claims / `25` NOC-LINK algorithms / `25` scientific bridge dossiers).
* **Grader (`v2.81.0`):** `76 S1_GOLD` + `3 S4_EXPLORATORY` (`REV001DvJ`, `REV001DvAT`, `REV001DvAY`), `64 A+` / `3 D` / `9 U` / `3 M`, mean rigor **`97.92`**, mean priority **`83.18`** (top study `REV001DvAU` at `90.3`).
* **Key Empirical Findings:** (1) `GSE6764` GSM reconciliation confirms exactly 75 mutually exclusive samples and TCGA-LIHC unified join recovers `Cand48 = ['LOXL2']` / `Anchor72 = ['ATF6', 'LOXL2']`; (2) NHANES 2013–2014 `TSNA_H` (`n = 7,909`, 63.33% NNAL detection) links urinary NNAL to WBC ($\beta = +0.0107, p = 3.42 \times 10^{-5}$) and GGT ($\beta = +0.0180, p = 0.0084$) while ALT attenuates to null ($p = 0.283$), and `GSE23919` is classified `HE3_TRANSCRIPTOMICS_UNLINKED_EXPOSURE` (`HE4` preserved as `bot_MISS`); (3) formal TOST ($\pm \log_2 1.5$) in `GSE332646` (213 mice) overturns naive WT recovery (only 402/1,045 = 38.47% equivalent at Month 10); (4) independent HCC replication holds in `GSE25097` ($r = +0.832$) and `GSE45114` ($r = +0.804$), with MASLD (`GSE135251`) partialing Rat DEN→Human continuity from $r = +0.553$ to $+0.359$; (5) `GSE60753` 450K primary HCC identifies 134/452 promoter DM genes ($r = -0.240$ vs RNA); (6) `GSE149614` (71,915 cells) reveals `COL1A1` $10.82\times$ NPC/hepatocyte induction and `PHGDH` is confirmed as a `REPLICATED_SPECIES_REVERSAL` (Rat `+2.683` vs Human 3-cohort mean `-1.998`).
* **Hardening (`DRIFT-91`):** Replaced 6 bare `assert`s across `rev001d_core.py` and `run_tracks_11_to_12_and_figures.py` with explicit `ValueError` checks, scrubbed 2 hardcoded container paths in `build_rev001d_deliverables.py`, materialized 79 strict RFC-8259 study JSONs + 343 `ENTER-KIS 1.1` claims + dual-schema `ENTER-SHA256-MANIFEST/2.0` (`152` sealed files).
* **Artifacts:** [docs/Suite_REV001D_Master_Summary.md](docs/Suite_REV001D_Master_Summary.md) · [docs/AUDIT_REV001D_v97.md](docs/AUDIT_REV001D_v97.md) · [results/REV001D/SHA256_MANIFEST_REV001D.json](results/REV001D/SHA256_MANIFEST_REV001D.json) · [studies/REV001D_run_suite.py](studies/REV001D_run_suite.py) · [notebooks/Programme_REV001D_79Studies.ipynb](notebooks/Programme_REV001D_79Studies.ipynb)

## Suite `CONN06B` (`CONN06B-R1`, v1.0.0 — Added in `v99.0.0`, `DRIFT-93` · 107-Study Programme Capstone)

* **Scope:** 9 live public-data capstone studies (`CONN06Bv0` + `CONN06BvA`–`CONN06BvH`) completing all **12 `CONN` suites (`CONN01`–`CONN06` + `CONN01B`–`CONN06B`; 107 empirical studies)** under `ENTER-SIS 4.4 + ENTER-KIS 2.0`:
  1. **Corpus & 11-Suite Archive Lock (`CONN06Bv0`):** Audited all 11 prior completed `CONN` archives (`98` verified prior studies, `11/11` ZIP integrity PASS, `0` malformed RFC-8259 JSON tokens).
  2. **`HYP-EC-0009` Prior-Sensitivity & Fieller Firewall (`CONN06BvA`):** Across 7 flagship `CONN` loci via live GTEx v8 per-tissue eQTLs and `enter_coloc` cancellation-free Wakefield ABF sweeps ($p_{12} \in \{10^{-6}, 10^{-5}, 10^{-4}\}$), **`C4A`** (`Brain_Cortex` vs `Whole_Blood`, $n=114$ SNPs) flipped by $\Delta\text{PP.H4} = 0.679$ ($0.298 \to 0.809 \to 0.977$) and was **`DOWNGRADED_PRIOR_SENSITIVE`**; **`CD40`** (`PP.H4 = 0.904–0.999`, $F = 56.7$) and **`SRL`** (`PP.H4 = 0.943–0.999`, $F = 41.8$) passed robustly; **`PRKAR2B`** (`Artery_Aorta` vs `Artery_Tibial`, `PP.H4 = 0.000`) independently confirmed the `CONN05B` arterial split.
  3. **3-Ancestry (1000G EUR vs EAS & AFR) LD Portability (`CONN06BvB`):** Live Ensembl REST 1000G Phase 3 LD queries across 5 flagship lead SNPs showed **5/5 EUR→EAS portability** (`median EAS r² = 0.804–1.000`), but **2/5 catastrophic EUR→AFR LD collapse (`ANCESTRY_LD_FRAGILE`)**: **`OAS1` `rs10774671`** (`EAS 0.979` vs **`AFR 0.000`**, Neanderthal splice-acceptor haplotype) and **`SRL` `rs6500589`** (`EAS 0.804` vs **`AFR 0.223`**). **`PRKAR2B` `rs12705390`** (`7q22.3`) remained universally portable (`EAS 1.000`, `AFR 0.919`).
  4. **Closure of `TENS-0014` (`GPR139`) & `TENS-0016` (`LINC03112`) (`CONN06BvC` & `CONN06BvD`):** `GPR139` resolved as **`ANATOMICAL_COMPARTMENT_RESTRICTION`** (GTEx v8 striatal/cortical enrichment **`213,319.3x`**, `PDE10A` `45.9x`, `PPP1R1B` `21.4x` in `GSE53987`) + **`bot_MISS[GPL570_PROBE_ABSENT]`**; `LINC03112` (`ENSG00000292360`, chrY lncRNA) resolved as **`ASSAY_CAPTURE_AND_ANNOTATION_DRIFT`** (`bot_MISS[LNCRNA_NOT_CAPTURED]` across GTEx v8/v10, `GSE68719` PCG, and `GPL570`).
  5. **Automated Metadata Healing (`CONN06BvE`) & `ENTER-KIS 2.0` Engine (`CONN06BvF`):** Healed **95/99 (96.0%)** `UNKNOWN`-suite tags (`0` silent residual `UNKNOWN`s), resolved **3/3 `SRC-DISC` tensions (`TENS-0001`–`0003`)** via grader-JSON precedence, and orthogonalized **160/160 (100.0%)** corpus contradictions (`0` false `DIRECT_CONTRADICTION` flags).
  6. **Live `LINK-19` Precision Benchmark (`CONN06BvG`) & 107-Study Master KG (`CONN06BvH`):** Auditing `217/402` connections across `104` studies lifted 5-fold CV AUROC from `0.478` (v1.0 `priority_score`) to **`0.633`** (`PR-AUC = 0.608`, `+0.155`) via the L2-regularized **`enter-connections v2.0`** composite; unified all 12 `CONN` suites (`107` studies) into `CONN06B_107Study_Master_KG.graphml` (`453` nodes, `436` edges).
* **Grader (`v2.83.0`) & Connections (`v2.0.0`):** `9/9 S1_GOLD` + `9/9 A+` (mean rigor **`96.9`**, mean priority **`88.0`**, top study `CONN06BvB` at `92.3`); `DRIFT-93` RESOLVED (`23` hardcoded container/tmp paths scrubbed across 6 extracted modules + notebook, restored missing `v93`–`v98` grader extractors `CONN02B`–`CONN05B`/`REV002C`/`REV001D` + `DRIFT-87`–`DRIFT-93` for `1,902` studies / `90` suites, upgraded `enter-connections` to `v2.0.0` / `ENTER-KIS 2.0` with `2,478` nodes, `5,282` edges, `410` connections, `0` silent `UNKNOWN`s, `0` false `DIRECT_CONTRADICTION`s, and `30/30` KIS PASS).
* **Artifacts:** [docs/Suite_CONN06B_Master_Summary.md](docs/Suite_CONN06B_Master_Summary.md) · [docs/AUDIT_CONN06B_v99.md](docs/AUDIT_CONN06B_v99.md) · [notebooks/Programme_CONN06B_9Studies.ipynb](notebooks/Programme_CONN06B_9Studies.ipynb) · [studies/CONN06B_run_suite.py](studies/CONN06B_run_suite.py) · [results/CONN06B/SHA256_MANIFEST_CONN06B.json](results/CONN06B/SHA256_MANIFEST_CONN06B.json) · [results/CONN06B/ENTER_KIS_2_0_spec.json](results/CONN06B/ENTER_KIS_2_0_spec.json) · [results/CONN06B/CONN06B_107Study_Master_KG.graphml](results/CONN06B/CONN06B_107Study_Master_KG.graphml) · [results/CONN06B/CONN06B_enter_connections_claims.jsonl](results/CONN06B/CONN06B_enter_connections_claims.jsonl)

## Suite `CONN05B` (`CONN05B-R1`, v1.0.0 — Added in `v98.0.0`, `DRIFT-92`)

* **Scope:** 9 live public-data studies (`CONN05Bv0` + `CONN05BvA`–`CONN05BvH`) testing 7q22.3 (`PRKAR2B`/`CCDC71L`/`PIK3CG`) in paired carotid atheroma (`GSE43292`, N=64), `TENS-0017` (`NFKB1` epithelial-intrinsic vs myeloid/microglia-driven), `HYP-EC-0005` (sex-stratified brain OXPHOS aging in `GSE11882`/`GSE80655` and universal 7/7 PFC snRNA-seq female `XCI` escapee elevation in `GSE174367`, 61,468 nuclei), `TENS-0035` (`TPE_OLD` `ISG15` survival vs 6,395 TOST-null interior controls in `GSE113957`), GTEx v8 Wakefield ABF `PRKAR2B` conduit vs muscular artery colocalization split (`PP.H4=0.0000`, `DISTINCT_CAUSAL`), and ChEMBL v34 / CT.gov v2 / OpenFDA FAERS True-PS vascular safety (`Colchicine` 3.364x, `Canakinumab` 1.399x bystander inflation; `2` explicit `bot_MISS` tokens) under `ENTER-SIS 4.4 + ENTER-KIS 1.1`.
* **Grader (`v2.82.0`):** `9/9 S1_GOLD` + `9/9 A+` (mean rigor `98.4`, mean priority `87.6`, top study `CONN05BvF` at `90.3`); `DRIFT-92` RESOLVED (`13` hardcoded `/tmp/conn05b_*` paths scrubbed across 4 scripts and notebook to env-configurable `CONN05B_CACHE_DIR`/`CONN05B_RESULTS_DIR` + `tempfile.gettempdir()`, `0` bare asserts, `8` `ENTER-KIS 1.1` claims, `45` files sealed in dual-schema `ENTER-SHA256-MANIFEST/2.0`).
* **Artifacts:** [docs/Suite_CONN05B_Master_Summary.md](docs/Suite_CONN05B_Master_Summary.md) · [docs/AUDIT_CONN05B_v98.md](docs/AUDIT_CONN05B_v98.md) · [notebooks/Programme_CONN05B_9Studies.ipynb](notebooks/Programme_CONN05B_9Studies.ipynb) · [studies/CONN05B_run_suite.py](studies/CONN05B_run_suite.py) · [results/CONN05B/SHA256_MANIFEST_CONN05B.json](results/CONN05B/SHA256_MANIFEST_CONN05B.json) · [results/CONN05B/CONN05B_enter_connections_claims.jsonl](results/CONN05B/CONN05B_enter_connections_claims.jsonl)

## Suite `REV002C` (`REV002C-R1`, v1.0.0 — Added in `v96.0.0`, `DRIFT-90`)

**Immunometabolic Biotype Falsification, 3p21.31 Dense Cross-Tissue Colocalization, Purified Single-Nucleus & 2D Spatial Transcriptomics (`GSE214138`), Mechanistic Resilience Firewalls, Randomized Lithium RCT (`GSE45484`), External Blood Validation, Open Targets / OpenFDA FAERS True-PS Audit & Non-Causal `ENTER-KIS 1.1` Atlas (`REV002C-R1 v1.0.0` — 41 Live Studies: `REV002Cv0` + `REV002CvA`–`REV002CvAN` across 10 Tracks, 24-Item Falsification Matrix `F01`–`F24`).**

* **Grader `v2.81.0` Verdict:** `40 S1_GOLD`, `1 S4_EXPLORATORY` (`REV002CvT` `NOT_TESTABLE`); `22 A+`, `11 D` (rigorous falsifications), `7 U` (`PARTIAL`), `1 M`; mean rigor **`97.76`**, mean composite priority **`80.67`** (`REV002CvH` & `REV002CvM` **`90.3`**, `REV002CvJ` **`90.0`**); `24` explicit `bot_MISS` records (`23` ledger + `1` `REV002CvT`, `0` zero-imputations).

* **Key Empirical Findings (Survived vs. Falsified):** (1) Continuous `IM_burden` beats discrete GMM-2 HIMS (`F01` falsified, 5-fold $R^2=0.03420$ vs $0.02502$), leave-item-out appetite (`DPQ050` $\beta=+0.0787, p=7.26\times 10^{-5}$) and weight polarity ($\text{OR}=1.133, p=7.34\times 10^{-8}$) survive, while 2-cycle pooled NHANES 2011–2014 DSST attenuates to null ($p=0.1289$); (2) At 3p21.31, `LIMD1` (`PP.H4=0.9806`) and `LARS2` (`PP.H4=0.9837`) are distinct Adipose$\leftrightarrow$BA9 eQTLs (`LIMD1` vs `LARS2` `PP.H4=0.0028`) yet decouple from Nordic MDD GWAS (`max PP.H4=0.0074`), and EO- vs LO-MDD divergence collapses to winner's curse (`2.29%` $p_{\text{het}}<0.05$); (3) Purified snRNA-seq (`GSE213982`, 71 donors) confirms Astrocytic Glu-Redox ($\beta=+0.423, p=3.38\times 10^{-8}$) and Excitatory TrkB-mTOR ($+0.183, p=0.041$), and **13/13** human cortical 2D spatial sections (`GSE214138`, 32,500 spots) survive spatially blocked permutations ($r=+0.309$ to $+0.599, p_{\text{block}}=0.01$); (4) `NAD+` salvage / `SARM1`-`STMN2`-`SIRT3-5` and Kennedy phospholipid axes replicate across 2/3 brain cohorts, while mitochondrial translation (`0/6`) and ER $\text{Ca}^{2+}$ gene pairs (`0/6`) fail matched firewalls; (5) Randomized lithium (`GSE45484`, $N=120$) shows significant `Treatment × Time` interaction, whereas frozen external blood MDD classifiers fail (`AUROC=0.554`/`0.656`, CIs cross `0.50`); (6) **6/6** empirically supported REV002C cross-axis edges match preregistered `ENTER-CONNECTIONS` bridges ($p=0.0020$), and FAERS True-PS exposes `51.2%` mean bystander inflation across 8 agents.

* **`enter-connections` Impact:** `83` connections directly involve `REV002C` (pushing the KG past **5,009 edges** and **402 connections** across `1,884` studies / `88` suites), expanding **`NAMPT`** (`BRIDGE-015`, `BRIDGE-018`, `BRIDGE-019`) to **7 suites / 7 studies**.

* **Artifacts (`141` SHA-256 sealed files, `90` triple-format figures):** [results/REV002C/SHA256_MANIFEST_REV002C.json](results/REV002C/SHA256_MANIFEST_REV002C.json) · [results/REV002C/REV002C_knowledge_graph.graphml](results/REV002C/REV002C_knowledge_graph.graphml) · [results/REV002C/REV002C_enter_connections_claims.jsonl](results/REV002C/REV002C_enter_connections_claims.jsonl) · [studies/REV002C_run_suite.py](studies/REV002C_run_suite.py) · [notebooks/Programme_REV002C_41Studies.ipynb](notebooks/Programme_REV002C_41Studies.ipynb) · [docs/Suite_REV002C_Master_Summary.md](docs/Suite_REV002C_Master_Summary.md) · [docs/AUDIT_REV002C_v96.md](docs/AUDIT_REV002C_v96.md) · [tests/test_suite_rev002c.py](tests/test_suite_rev002c.py)

## Suite `CONN04B` (`CONN04B-R1`, v1.0.0 — Added in `v95.0.0`, `DRIFT-89`)

**TDP-43 Cryptic-Exon Splicing Power Curves (`STMN2`/`UNC13A`), Confirmation of `HYP-EC-0004` & `TENS-0029` (`CGR01_NMDA_AMPA` $\to$ ER $\text{Ca}^{2+}$), Closure of `TENS-0022` (`SLC7A11` Astrocytic `SLC1A2` Buffering vs `GPX4`), `SIRT5`–`CCT/TRiC` Post-Mitotic Proteostasis & Brain cis-eQTL Wakefield ABF Colocalization, `cgr-v2` Backfire Screen, and `ChEMBL v34` / `ClinicalTrials.gov v2` / OpenFDA FAERS True-PS Safety Audit (`CONN04B-R1 v1.0.0` — 9 Live Studies: `CONN04Bv0` + `CONN04BvA`–`CONN04BvH`).**

* **Grader `v2.79.0` Verdict:** `9/9 S1_GOLD` (mean rigor **`98.44`**); `9/9 A+`; mean composite priority **`87.57`** (`CONN04BvE` **`90.0`**); `19` explicit `bot_MISS` tokens (`CONN04BvE` `18`, `CONN04BvG` `1`, `0` zero-imputations).

* **Key Empirical Findings:** (1) Live TDP-43 depletion shatters the bulk mRNA power wall (`N=279` / `N=1,602` per arm): `STMN2` drops to `N=3`/arm in sorted ALS/FTD nuclei (`GSE126542`, $d=-2.554, p=4.44\times 10^{-4}$, 93× reduction) and `N=1`/arm in `siTDP-43` KD (`GSE122069`, $d=-23.576$), while `UNC13A` drops to `N=4`/arm (400× reduction); (2) `HYP-EC-0004` & `TENS-0029` (`CGR01_NMDA_AMPA` $\leftrightarrow$ ER $\text{Ca}^{2+}$) survive CR2 neuronal adjustment and top-3 driver removal in 3/4 brain cohorts (`GSE80655` $\beta=+0.774, p=1.87\times 10^{-22}$; `GSE101521` $+1.075, p=2.53\times 10^{-8}$; `GSE68719` $+0.797, p=1.41\times 10^{-6}$), while uncoupling in late-stage AD excitatory snRNA (`GSE174367` `EX`, $\rho=-0.071$); (3) `TENS-0022` closes definitively: across 3 brain cohorts ($N=413$), `SLC7A11` tracks astrocytic `SLC1A2` ($\rho=0.65\text{–}0.89$) over `GPX4` (Steiger $p\le 5.49\times 10^{-7}$) and is >60× astrocyte/NVU-enriched (`ASC=8.90`, `PER.END=8.27` vs `EX=2.62`); (4) `SIRT5`–`CCT/TRiC` couples to `CGR01_NMDA_AMPA` (`GSE80655` $\rho=+0.602$, `noTop3 +0.542`; `GSE68719` $+0.512$) and exact Wakefield ABF confirms shared `SIRT5` brain cis-eQTL across `BA9 <-> Cortex` ($\text{PP.H4}=0.9938$; cons `0.9410`) and `Cortex <-> Hippocampus` (`0.9890`; cons `0.9001`); (5) ChEMBL v34 confirms 3,383 `SIRT5` and 365 `SLC7A11` hits ($\text{pChEMBL}\ge 6.0$), while OpenFDA FAERS element-wise True-PS exposes 2.002×–2.516× bystander inflation across **Sulfasalazine**, **Acetylcysteine**, and **Riluzole**.

* **`enter-connections` Impact:** `27` connections directly involve `CONN04B`, elevating `K1_ESTABLISHED` connections from 57 → 61 and promoting **`SIRT5`** (`BRIDGE-014` `LINK-01`, 7 suites / 17 studies) into the Top-10 data-driven bridges.

* **Artifacts (`46` SHA-256 sealed files):** [results/CONN04B/SHA256_MANIFEST_CONN04B.json](results/CONN04B/SHA256_MANIFEST_CONN04B.json) · [results/CONN04B/CONN04B_knowledge_graph.graphml](results/CONN04B/CONN04B_knowledge_graph.graphml) · [results/CONN04B/CONN04B_enter_connections_claims.jsonl](results/CONN04B/CONN04B_enter_connections_claims.jsonl) · [studies/CONN04B_run_suite.py](studies/CONN04B_run_suite.py) · [notebooks/Programme_CONN04B_9Studies.ipynb](notebooks/Programme_CONN04B_9Studies.ipynb) · [docs/Suite_CONN04B_Master_Summary.md](docs/Suite_CONN04B_Master_Summary.md) · [docs/AUDIT_CONN04B_v95.md](docs/AUDIT_CONN04B_v95.md) · [tests/test_suite_conn04b.py](tests/test_suite_conn04b.py)

## Suite `CONN03B` (`CONN03B-R1`, v1.0.0 — Added in `v94.0.0`, `DRIFT-88`)

**`CD40` Neurovascular Unit (`NVU_VASCULAR_AMPLIFIER`) Amplification in AD Prefrontal Cortex snRNA-seq (`GSE174367`), Paired Carotid Atheroma Myeloid Deconvolution (`GSE43292`), Adjudication of `HYP-EC-0003` (`OAS1`–`OAS3` / `RNASEL` / `RTCB`) & `TENS-0008` (`C4A` Astrogliosis Confounding), GTEx v8 Wakefield ABF Colocalization, Leukocyte DNAm Peripheral Firewall (`GSE35069`), and `ClinicalTrials.gov v2` / OpenFDA FAERS True-PS Safety Audit (`CONN03B-R1 v1.0.0` — 9 Live Studies: `CONN03Bv0` + `CONN03BvA`–`CONN03BvH`).**

* **Grader `v2.78.0` Verdict:** `9/9 S1_GOLD` (mean rigor **`98.44`**); `8 A+`, `1 D` (`CONN03BvD` closing `TENS-0008` `C4A` as reactive astrogliosis confounding); mean composite priority **`87.07`** (`CONN03BvE` **`90.0`**); `5` explicit `bot_MISS` tokens (`CONN03BvE` `3`, `CONN03BvG` `2`, `0` zero-imputations).

* **Key Empirical Findings:** (1) Across 61,468 AD PFC nuclei (`GSE174367`), `CD40` peaks in NVU pericytes/endothelium (`PER.END` `9.79%+`, `0.275`) alongside microglia (`MG` `8.10%+`, `0.298`; `PER.END/MG = 0.925`), with 100% cell-type segregation of `C4A` (astrocytes) vs `C1QA` (microglia); (2) In paired carotid atheroma (`GSE43292`, $N=64$), bulk plaque `CD40` attenuates `97.9%` under macrophage control ($p=0.912$, TOST null $p=0.0026$), whereas `OAS1` ($\beta_{\text{mac-adj}}=+0.403, p=1.37\times 10^{-3}$) and `OAS2` ($+0.498, p=1.63\times 10^{-3}$) persist; (3) `HYP-EC-0003` shows strong viral `OAS`–`RNASEL` ($
ho=+0.491, p=8.73\times 10^{-31}$) and `OAS`–`RTCB` ($
ho=+0.403, p=2.81\times 10^{-20}$) coupling (`GSE152075`, $N=484$) that inverts to negative `OAS`–`RTCB` ($
ho=-0.285, p=0.0146$) in PD BA9 (`GSE68719`, $N=73$); (4) `TENS-0008` (`C4A`) collapses to null in SCZ (`GSE53987`, $\beta=+0.470 \to +0.147, p=0.097$) and PD (`GSE68719`, $\beta=+0.571 \to -0.121, p=0.479$) after astrocyte (`GFAP`/`AQP4`) + `C1QA` control; (5) Exact Wakefield ABF confirms universal `OAS1` sQTL ($\text{PP.H4}=1.0000$, 4/4 pairs) and `CD40` eQTL ($\text{PP.H4}=0.985\text{–}0.991$), while `C4A` splits cleanly between `Artery_Aorta` and `Brain_Cortex` ($\text{PP.H4}=0.1970$); (6) OpenFDA FAERS True-PS records `0.0%` thromboembolic share for Fc-silenced **Iscalimab** (`CD40`, 23 PS) and **Sutimlimab** (`C1S`, 286 PS) vs **Eculizumab** (`1.253%`), with premarket **Frexalimab** and **Dazodalibep** preserved as explicit `bot_MISS`.

* **`enter-connections` Impact:** `30` connections directly involve `CONN03B`, reinforcing `BRIDGE-003` (*Innate Immunity, OAS-RNase L-RTCB RNA Repair, and Neuro-Systemic Inflammation*) across `1,755` studies and `85` suites.

* **Artifacts (`45` SHA-256 sealed files):** [results/CONN03B/SHA256_MANIFEST_CONN03B.json](results/CONN03B/SHA256_MANIFEST_CONN03B.json) · [results/CONN03B/CONN03B_knowledge_graph.graphml](results/CONN03B/CONN03B_knowledge_graph.graphml) · [results/CONN03B/CONN03B_enter_connections_claims.jsonl](results/CONN03B/CONN03B_enter_connections_claims.jsonl) · [studies/CONN03B_run_suite.py](studies/CONN03B_run_suite.py) · [notebooks/Programme_CONN03B_9Studies.ipynb](notebooks/Programme_CONN03B_9Studies.ipynb) · [docs/Suite_CONN03B_Master_Summary.md](docs/Suite_CONN03B_Master_Summary.md) · [docs/AUDIT_CONN03B_v94.md](docs/AUDIT_CONN03B_v94.md) · [tests/test_suite_conn03b.py](tests/test_suite_conn03b.py)

## Suite `CONN02B` (`CONN02B-R1`, v1.0.0 — Added in `v93.0.0`, `DRIFT-87`)

**The `ATP2A2`–Nuclear Lamina–Nuclear Pore Super-Cluster (`LMNA`, `LMNB1`, `NAMPT`, `NDUFS1`, `NFKB1`, `NUP153`, `NUP93`), Striated-Muscle Splicing Dominance (`SRL`, `ATP2A2`, `LMNA`), Resolution of `TENS-0013` (`GLP1R`) & `TENS-0030` (`NUCLEAR_LAMINA`), Post-Mitotic Brain vs. Heart Cross-Organ Check, and `ChEMBL v34` / `ClinicalTrials.gov v2` / OpenFDA FAERS True-PS Audit (`CONN02B-R1 v1.0.0` — 9 Live Studies: `CONN02Bv0` + `CONN02BvA`–`CONN02BvH`).**

* **Grader `v2.77.0` Verdict:** `9/9 S1_GOLD` (mean rigor **`98.44`**); `9/9 A+`; mean composite priority **`87.57`** (`CONN02BvC` **`90.0`**); `7` explicit `bot_MISS` tokens (`CONN02BvC` `4`, `CONN02BvG` `3`, `0` zero-imputations).

* **Key Empirical Findings:** (1) Across $N=407$ failing human LVs (`GSE57338`, `GSE116250`, `GSE135055`), fibroblast + T-cell composition control eliminates 6/7 `ATP2A2` super-cluster edges—only **`ATP2A2` $\leftrightarrow$ `NAMPT`** survives (RE $
ho=+0.305, p=3.50\times 10^{-3}$), reinforced by human DCM (`GSE120836`) co-collapse of `ZMPSTE24` ($\text{logFC}=-1.328, \text{FDR}=6.65\times 10^{-4}$), `NAMPT` ($-1.296, \text{FDR}=0.0110$), and `ATP2A2` ($-0.792, \text{FDR}=0.00468$); (2) Post-mitotic brain BA9 (`GSE68719`, $N=73$) vs. failing LV ($N=407$) shows an exact **6-vs-1 orthogonal split** (`ATP2A2` $\leftrightarrow$ `NAMPT` is `CARDIAC_MYOCARDIAL_SPECIFIC`, whereas `NDUFS1`/`LMNA`/`NFKB1`/`NUP93`/`NUP153`/`LMNB1` are `CNS_POST_MITOTIC_SPECIFIC`); (3) GTEx v8 Wakefield ABF colocalization confirms striated-muscle sQTL dominance for `SRL` (72 vs 27 in LV, 105 vs 1 in SkM; cross-tissue $\text{PP.H4}=0.9983$–$0.9994$) and `LMNA` (22/31 sQTLs vs 0 eQTLs; LV–AA $\text{PP.H4}=1.0000$); (4) `TENS-0013` (`GLP1R`) resolves via `ENTER-KIS 1.1` predicate separation—chronic T2D human islets (`GSE164416`, $N=133$) show severe `GLP1R` loss ($\beta=-0.969, p=6.73\times 10^{-5}$) and `GLP1R`–`ATP2A2` coupling ($
ho=+0.375$), while GTEx `Artery_Aorta` is `0.00 TPM`; (5) OpenFDA FAERS True-PS across `328,887` GLP-1RA reports confirms ultra-low cardiac share (`Tirzepatide` `0.057%`, `Semaglutide` `0.306%`, `Liraglutide` `0.500%`), with premarket `Istaroxime`/`Daporinad`/`P7C3` preserved as explicit `bot_MISS`.

* **`enter-connections` Impact:** `55` connections directly involve `CONN02B`, promoting **`GLP1R`** (`BRIDGE-011`–`BRIDGE-013`, 4 suites / 5 studies) and **`NAMPT`** (`BRIDGE-017`–`BRIDGE-019`, 6 suites / 6 studies) into the Top-10 data-driven bridges and reducing `DIRECT_CONTRADICTION` from 5 → 4.

* **Artifacts (`47` SHA-256 sealed files):** [results/CONN02B/SHA256_MANIFEST_CONN02B.json](results/CONN02B/SHA256_MANIFEST_CONN02B.json) · [results/CONN02B/CONN02B_knowledge_graph.graphml](results/CONN02B/CONN02B_knowledge_graph.graphml) · [results/CONN02B/CONN02B_enter_connections_claims.jsonl](results/CONN02B/CONN02B_enter_connections_claims.jsonl) · [studies/CONN02B_run_suite.py](studies/CONN02B_run_suite.py) · [notebooks/Programme_CONN02B_9Studies.ipynb](notebooks/Programme_CONN02B_9Studies.ipynb) · [docs/Suite_CONN02B_Master_Summary.md](docs/Suite_CONN02B_Master_Summary.md) · [docs/AUDIT_CONN02B_v93.md](docs/AUDIT_CONN02B_v93.md) · [tests/test_suite_conn02b.py](tests/test_suite_conn02b.py)

## Suite `CONN01B` (`CONN01B-R1`, v1.0.0 — Added in `v92.0.0`, `DRIFT-86`)

**Tri-Axis Vascular–Cardiac–Polyamine Integration (`CONN-00328`, `CONN-00325`, `CONN-00330`), MitoCarta 3.0 OXPHOS Sub-Complex Translational Backfire Dissection, Tension Resolution (`TENS-0018` `ODC1` & `TENS-0019` `ORAI1`), and `CGR-v2` / `ChEMBL v34` / `ClinicalTrials.gov v2` / OpenFDA FAERS True-PS Safety Audit (`CONN01B-R1 v1.0.0` — 9 Live Studies: `CONN01Bv0` + `CONN01BvA`–`CONN01BvH`).**

* **Grader `v2.76.0` Verdict:** `9/9 S1_GOLD` (mean rigor **`96.9`**); `8 A+`, `1 D` (`CONN01BvD` resolving `TENS-0018` `ODC1` as uniform proliferation/macrophage confounding null); mean composite priority **`87.0`** (`CONN01BvE` **`90.0`**).

* **Key Empirical Findings:** (1) `CONN-00328` (`CCDC71L` $\leftrightarrow$ `ORAI1`) survives macrophage control in paired human carotid atheroma (`GSE43292`, $N=64$, $\rho_{\text{mac-adj}}=+0.491, p=3.83\times 10^{-5}$) and GTEx 54-tissue ($\rho_{\text{mac-adj}}=+0.405, p=2.38\times 10^{-3}$); (2) `CONN-00325` (`SRL` $\leftrightarrow$ `DOHH`) and `CONN-00330` (`SRL` $\leftrightarrow$ `CCDC71L`) exhibit Simpson's reversal inside failing human LV (`GSE57338`, $N=313$, comp-adj $\rho=-0.230$ vs GTEx $+0.521$); (3) `EIF5A` and `DOHH` KO ($N=7,924$ genes, `GSE132007`/`GSE132008`, $r=0.8164$) collapse all five MitoCarta 3.0 OXPHOS complexes (`OXPHOS_ALL` $z=-9.047, p=0.001$) and mito-ribosome ($z=-4.17$) while upregulating `TCA_Cycle` ($+0.392$); (4) `TENS-0018` (`ODC1`) collapses to a uniform null ($Q=0.10, I^2=0.0\%, p_{\text{het}}=0.953$) and `TENS-0019` (`ORAI1`) resolves via a dual-haplotype cis-eQTL bridge (`Whole_Blood` $\leftrightarrow$ `Artery_Aorta` $\text{PP.H4}=0.9233$ & `Muscle_Skeletal` $\text{PP.H4}=0.8739$; Aorta–Muscle disjoint); (5) **`ORAI1` (`Zegocractin` / `CM4620`)** is prioritized as the sole OXPHOS-sparing lead (max $\text{pChEMBL}=7.72$, 8 Phase 2 trials, Brain/Aorta TPM `0.32`), while `DHPS`/`DOHH` inhibitors (`GC7`, `Ciclopirox` 32 True-PS, `Deferiprone` 9 True-PS) are contraindicated.

* **Artifacts (`47` SHA-256 sealed files):** [results/CONN01B/SHA256_MANIFEST_CONN01B.json](results/CONN01B/SHA256_MANIFEST_CONN01B.json) · [results/CONN01B/CONN01B_knowledge_graph.graphml](results/CONN01B/CONN01B_knowledge_graph.graphml) · [results/CONN01B/CONN01B_enter_connections_claims.jsonl](results/CONN01B/CONN01B_enter_connections_claims.jsonl) · [studies/CONN01B_run_suite.py](studies/CONN01B_run_suite.py) · [notebooks/Programme_CONN01B_9Studies.ipynb](notebooks/Programme_CONN01B_9Studies.ipynb) · [docs/Suite_CONN01B_Master_Summary.md](docs/Suite_CONN01B_Master_Summary.md) · [docs/AUDIT_CONN01B_v92.md](docs/AUDIT_CONN01B_v92.md) · [tests/test_suite_conn01b.py](tests/test_suite_conn01b.py)

## Suite `REV001C` (`REV001C-R1`, v1.0.0 — Added in `v91.0.0`, `DRIFT-85`)

**N-Nitroso Compound (NOC) Molecular Resilience, DNA Damage Memory, Somatic Evolution & Human Carcinogenesis Atlas (`REV001C-R1 v1.0.0` — 53 Live Studies: `REV001Cv0` + `REV001CvA`–`REV001CvAZ` across 10 Tracks, 100 Hypotheses, 3,840-Slot Unified Atlas).**

* **Grader `v2.75.0` Verdict:** `51 S1_GOLD`, `2 S4_EXPLORATORY` (`REV001CvAI`, `REV001CvAJ` single-replicate spatial firewall); `49 A+`, `2 D`, `2 M`; mean priority **`86.2`**.

* **Hypothesis Ledger (`100` registered):** `75 SUPPORTED`, `11 FALSIFIED`, `4 INCONCLUSIVE_BOT_MISS`, `4 EXPLORATORY_ONLY`, `3 PARTIALLY_SUPPORTED`, `2 INVALIDATED_PROVENANCE`, `1 INCONCLUSIVE_LOW_POWER`.

* **Unified Atlas (`3,840` slots):** `3,089/3,840` (`80.44%`) `OBSERVED`; explicit `bot_MISS`: `NOT_PROFILED=559`, `UNAVAILABLE_PUBLIC_FILE=96`, `NO_DIRECT_HUMAN_EXPOSURE_COHORT=96` (`0` zero-imputations).

* **Artifacts (`110` SHA-256 sealed files):** [results/REV001C/SHA256_MANIFEST_REV001C.json](results/REV001C/SHA256_MANIFEST_REV001C.json) · [results/REV001C/results/grader/REV001CvAZ_100_hypothesis_ledger.csv](results/REV001C/results/grader/REV001CvAZ_100_hypothesis_ledger.csv) · [results/REV001C/results/atlas/REV001CvAZ_evidence_atlas_3840.csv](results/REV001C/results/atlas/REV001CvAZ_evidence_atlas_3840.csv) · [results/REV001C/results/knowledge_graph/REV001CvAY_knowledge_graph.graphml](results/REV001C/results/knowledge_graph/REV001CvAY_knowledge_graph.graphml) · [studies/REV001C_run_suite.py](studies/REV001C_run_suite.py) · [notebooks/REV001C_NOC_Molecular_Resilience_Atlas_ENTER_SIS44.ipynb](notebooks/REV001C_NOC_Molecular_Resilience_Atlas_ENTER_SIS44.ipynb) · [docs/Suite_REV001C_Master_Summary.md](docs/Suite_REV001C_Master_Summary.md) · [docs/AUDIT_REV001C_v91.md](docs/AUDIT_REV001C_v91.md) · [tests/test_suite_rev001c.py](tests/test_suite_rev001c.py)

## Suite `CONN06` (CONN06-R1, v1.0.0 — Added in `v90.0.0`, `DRIFT-84`)

Programme-Wide Proliferation Confounding Meta-Audit (`CONN-00056`), `SENESCENCE-CCT_TRIC` Disentanglement, `QUIESCENCE` `TENS-0027`, `BRCA1-BARD1` Post-Mitotic Audit & `enter-connections` KIS-1.1 Benchmark.

* **Grader `v2.76.0` Verdict (9 studies):** `9 S1_GOLD`; `9 A+`; mean priority **`87.5`** (`CONN06vD` `90.3`).

* **Artifacts:** [results/CONN06/SHA256_MANIFEST_CONN06.json](results/CONN06/SHA256_MANIFEST_CONN06.json) · [studies/CONN06_run_suite.py](studies/CONN06_run_suite.py) · [docs/Suite_CONN06_Master_Summary.md](docs/Suite_CONN06_Master_Summary.md) · [docs/AUDIT_CONN06_v90.md](docs/AUDIT_CONN06_v90.md) · [tests/test_suite_conn06.py](tests/test_suite_conn06.py)

## Suite `REV002B` (REV002B-R1, v1.0.0 — Added in `v89.0.0`, `DRIFT-83`)

Immunometabolic Biotype Genomics, Single-Nucleus Resilience, Spatial Neurobiology & Falsification Atlas (27 Live Studies across 9 Tracks).

* **Grader `v2.76.0` Verdict (27 studies):** `26 S1_GOLD`, `1 S4_EXPLORATORY`; `16 A+`, `5 B`, `5 D`, `1 M`; mean priority **`83.1`** (`REV002BvF` `90.3`).

* **Artifacts:** [results/REV002B/SHA256_MANIFEST_REV002B.json](results/REV002B/SHA256_MANIFEST_REV002B.json) · [studies/REV002B_run_suite.py](studies/REV002B_run_suite.py) · [docs/Suite_REV002B_Master_Summary.md](docs/Suite_REV002B_Master_Summary.md) · [docs/AUDIT_REV002B_v89.md](docs/AUDIT_REV002B_v89.md) · [tests/test_suite_rev002b.py](tests/test_suite_rev002b.py)

## Suite `CONN05` (CONN05-R1, v1.0.0 — Added in `v88.0.0`, `DRIFT-82`)

Cross-Suite `enter-connections` Hypothesis & Contradiction Resolution Suite (8 Live Studies: `CONN05v0` + `CONN05vA`–`CONN05vG`).

* **Grader `v2.76.0` Verdict (8 studies):** `8 S1_GOLD`; `8 A+`; mean priority **`87.8`** (`CONN05vA` `90.3`).

* **Artifacts:** [results/CONN05/SHA256_MANIFEST_CONN05.json](results/CONN05/SHA256_MANIFEST_CONN05.json) · [studies/CONN05_run_suite.py](studies/CONN05_run_suite.py) · [docs/Suite_CONN05_Master_Summary.md](docs/Suite_CONN05_Master_Summary.md) · [docs/AUDIT_CONN05_v88.md](docs/AUDIT_CONN05_v88.md) · [tests/test_suite_conn05.py](tests/test_suite_conn05.py)

## Suite `CONN04` (CONN04-R1, v1.0.0 — Added in `v87.0.0`, `DRIFT-81`)

Cross-Suite `enter-connections` ALS–PD `NMNAT2`–`SARM1`–`SIRT5`–`NAMPT`–`C9orf72`–`STMN2`/`UNC13A` Tension Resolution Suite (9 Live Studies: `CONN04v0` + `CONN04vA`–`CONN04vH`).

* **Grader `v2.76.0` Verdict (9 studies):** `9 S1_GOLD`; `9 A+`; mean priority **`87.5`** (`CONN06vD` `90.3`).

* **Artifacts:** [results/CONN04/SHA256_MANIFEST_CONN04.json](results/CONN04/SHA256_MANIFEST_CONN04.json) · [studies/CONN04_run_suite.py](studies/CONN04_run_suite.py) · [docs/Suite_CONN04_Master_Summary.md](docs/Suite_CONN04_Master_Summary.md) · [docs/AUDIT_CONN04_v87.md](docs/AUDIT_CONN04_v87.md) · [tests/test_suite_conn04.py](tests/test_suite_conn04.py)

## 6. Release History, Core Suite Anchors & Verified Figure Index

### 6.1 Core Foundation Suites (`v1`–`v3`)

| Suite | Studies | Scope | 
| ----- | ----- | ----- | 
| **108B** (`108BvA`–`108BvL`) | 12 | Core resilience, SRL isoform & multi-omic baseline | 
| **108Cv** (`108CvA`–`108CvT`) | 20 | Cardiac, neuropsychiatric & metabolic conjecture battery | 
| **108Dv** (`108DvA`–`108DvT`) | 20 | Extended cross-tissue colocalization & perturbation battery | 

### 6.2 Programme Release Milestones (`v4.0.0`–`v98.0.0`)

| Release | Atlas Edition | Scale | Suite(s) Added | Audit & Key Artifacts | 
| ----- | ----- | ----- | ----- | ----- | 
| `v4.0.0` | Molecular Resilience Atlas 4.0 | 92 studies across 5 suites | `108Ev` | [results/108Ev/SHA256_MANIFEST_108Ev.json](results/108Ev/SHA256_MANIFEST_108Ev.json) | 
| `v5.0.0` | Molecular Resilience Atlas 5.0 | 118 studies across 6 suites | `108Hv` | [results/108Hv/SHA256_MANIFEST_108Hv.json](results/108Hv/SHA256_MANIFEST_108Hv.json) | 
| `v6.0.0` | Molecular Resilience Atlas 6.0 | 138 studies across 7 suites | `108G` | [docs/AUDIT_108G_v6.md](docs/AUDIT_108G_v6.md) | 
| `v7.0.0` | Molecular Resilience Atlas 7.0 | 146 studies across 8 suites | `083D` | [docs/AUDIT_083D_v7.md](docs/AUDIT_083D_v7.md) | 
| `v8.0.0` | Molecular Resilience Atlas 8.0 | 180 studies across 9 suites | `ENTERGENO` | [docs/AUDIT_entergeno_v8.md](docs/AUDIT_entergeno_v8.md) | 
| `v9.0.0` | Molecular Resilience Atlas 9.0 | 239 studies across 10 suites | `CROSSWALK_ENTERGENO` | [docs/AUDIT_crosswalk_entergeno_v9.md](docs/AUDIT_crosswalk_entergeno_v9.md) | 
| `v10.0.0` | Molecular Resilience Atlas 10.0 | 259 studies across 11 suites | `108I` | [docs/AUDIT_108I_v10.md](docs/AUDIT_108I_v10.md) | 
| `v11.0.0` | Molecular Resilience Atlas 11.0 | 271 studies across 12 suites | `083E` | [docs/AUDIT_083E_v11.md](docs/AUDIT_083E_v11.md) | 
| `v12.0.0` | Molecular Resilience Atlas 12.0 | 291 studies across 13 suites | `083F` | [docs/AUDIT_083F_v12.md](docs/AUDIT_083F_v12.md) | 
| `v13.0.0` | Molecular Resilience Atlas 13.0 | 311 studies across 14 suites | `083G` | [docs/AUDIT_083G_v13.md](docs/AUDIT_083G_v13.md) · [docs/Programme_083G_Master_Results_Summary.md](docs/Programme_083G_Master_Results_Summary.md) | 
| `v14.0.0` | Molecular Resilience Atlas 14.0 | 335 studies across 15 suites | `083H` | [docs/AUDIT_083H_v14.md](docs/AUDIT_083H_v14.md) · [docs/Programme_083H_Master_Summary.md](docs/Programme_083H_Master_Summary.md) | 
| `v15.1.0` | Molecular Resilience Atlas 15.1 | 359 studies across 16 suites | `109A` | [docs/AUDIT_109A_v15.md](docs/AUDIT_109A_v15.md) · [docs/Programme_109A_Master_Summary.md](docs/Programme_109A_Master_Summary.md) | 
| `v17.0.0` | Molecular Resilience Atlas 17.0 | 395 studies across 18 suites | `109C` | [studies/109C_run_suite.py](studies/109C_run_suite.py) · [docs/AUDIT_109C_v17.md](docs/AUDIT_109C_v17.md) · [docs/Programme_109C_Master_Summary.md](docs/Programme_109C_Master_Summary.md) | 
| `v34.0.0`–`v54.0.0` | Atlas 18.0–25.0 | 407–1,069 studies | `103E` (`v34.0.0`), `082A` (`v35.0.0`), `074D` (`v36.0.0`), `104A` (`v37.0.0`), `084C` (`v38.0.0`), `087G` (`v39.0.0`), `094I` (`v40.0.0`), `107A` (`v41.0.0`), `104B` (`v42.0.0`), `011C` (`v43.0.0`), `091J` (`v44.0.0`), `104C` (`v45.0.0`), `091L` (`v46.0.0`), `091K` (`v47.0.0`), `104D` (`v48.0.0`), `102B` (`v49.0.0`), `102C` (`v50.0.0`), `107B` (`v51.0.0`), `102D` (`v52.0.0`), `084D` (`v53.0.0`), `102E` (`v54.0.0`) | [results/grader/GRADING_MASTER_REPORT.md](results/grader/GRADING_MASTER_REPORT.md) | 
| `v84.0.0`–`v91.0.0` | Molecular Resilience Atlas 33.0 | 1,598–1,728 studies across 82 suites | `REV001B` (`v84.0.0`), `CONN03` (`v85.0.0`), `REV002A` (`v86.0.0`), `CONN04` (`v87.0.0`), `CONN05` (`v88.0.0`), `REV002B` (`v89.0.0`), `CONN06` (`v90.0.0`), `REV001C` (`v91.0.0`) | [docs/Suite_REV001C_Master_Summary.md](docs/Suite_REV001C_Master_Summary.md) · [docs/AUDIT_REV001C_v91.md](docs/AUDIT_REV001C_v91.md) |
| `v92.0.0`–`v95.0.0` | Molecular Resilience Atlas 34.0–37.0 | 1,737–1,764 studies across 83–86 suites | `CONN01B` (`v92.0.0`, `DRIFT-86`), `CONN02B` (`v93.0.0`, `DRIFT-87`), `CONN03B` (`v94.0.0`, `DRIFT-88`), `CONN04B` (`v95.0.0`, `DRIFT-89`) | [docs/Suite_CONN04B_Master_Summary.md](docs/Suite_CONN04B_Master_Summary.md) · [docs/AUDIT_CONN04B_v95.md](docs/AUDIT_CONN04B_v95.md) |
| `v96.0.0` | Molecular Resilience Atlas 38.0 | 1,805 studies across 87 suites | `REV002C` (`v96.0.0`, `DRIFT-90`) | [docs/Suite_REV002C_Master_Summary.md](docs/Suite_REV002C_Master_Summary.md) · [docs/AUDIT_REV002C_v96.md](docs/AUDIT_REV002C_v96.md) |
| `v97.0.0` | Molecular Resilience Atlas 39.0 | 1,884 studies across 88 suites | `REV001D` (`v97.0.0`, `DRIFT-91`) | [docs/Suite_REV001D_Master_Summary.md](docs/Suite_REV001D_Master_Summary.md) · [docs/AUDIT_REV001D_v97.md](docs/AUDIT_REV001D_v97.md) | 
| `v98.0.0` | Molecular Resilience Atlas 40.0 | 1,893 studies across 89 suites | `CONN05B` (`v98.0.0`, `DRIFT-92`) | [docs/Suite_CONN05B_Master_Summary.md](docs/Suite_CONN05B_Master_Summary.md) · [docs/AUDIT_CONN05B_v98.md](docs/AUDIT_CONN05B_v98.md) |

### 6.3 Grader & Connections Key Files

* Grader source & CLI: `src/enter_conjectures_grader/` · [studies/run_grader.py](studies/run_grader.py) · [docs/GRADER_v2.md](docs/GRADER_v2.md) · legacy snapshot alias `results/grader/study_grades_1541.json` (superseded by live [results/grader/study_grades_1902.csv](results/grader/study_grades_1902.csv) and [results/grader/study_grades_1902.json](results/grader/study_grades_1902.json))

* Connections source & CLI: `src/enter_connections/` · [studies/run_connections.py](studies/run_connections.py) · [connections/dashboard/index.html](connections/dashboard/index.html)

### 6.4 Verified Benchmark Figures Index

All `66` canonical benchmark figures checked by `tests/test_enter_conjectures.py` (verified on disk):

| Suite | Figures | 
| ----- | ----- | 
| `083D` | [Fig1_083DvF_MitoCarta_SenMayo_Flux_And_Pareto.png](results/083D/figures/Fig1_083DvF_MitoCarta_SenMayo_Flux_And_Pareto.png) · [Fig2_083DvG_Pharmacovigilance_DDI_And_CTgov_Safety.png](results/083D/figures/Fig2_083DvG_Pharmacovigilance_DDI_And_CTgov_Safety.png) | 
| `083E` | [Fig_083EvD_Confounding_Attenuation_Atlas.png](results/083E/figures/Fig_083EvD_Confounding_Attenuation_Atlas.png) · [Fig_083EvF_Calibrated_HedgesG_TOST.png](results/083E/figures/Fig_083EvF_Calibrated_HedgesG_TOST.png) · [Fig_083EvG_CrossBatch_SharedRef_Audit.png](results/083E/figures/Fig_083EvG_CrossBatch_SharedRef_Audit.png) · [Fig_083EvI_Visium_AD_vs_Control_Laminar.png](results/083E/figures/Fig_083EvI_Visium_AD_vs_Control_Laminar.png) | 
| `083F` | [fig1_083FvE_nad_paradox_nr_nmn.png](results/083F/figures/fig1_083FvE_nad_paradox_nr_nmn.png) · [fig2_083FvF_mitorna_oxphos_m0_m1_m2.png](results/083F/figures/fig2_083FvF_mitorna_oxphos_m0_m1_m2.png) · [fig3_083FvI_gtex_49tissue_heatmap.png](results/083F/figures/fig3_083FvI_gtex_49tissue_heatmap.png) · [fig4_083FvG_cct_tric_coordination.png](results/083F/figures/fig4_083FvG_cct_tric_coordination.png) · [fig5_083FvK_nested_cv_transfer.png](results/083F/figures/fig5_083FvK_nested_cv_transfer.png) · [fig6_083FvT_5vector_resilience_orthogonality.png](results/083F/figures/fig6_083FvT_5vector_resilience_orthogonality.png) · [fig7_083FvS_quercetin_exact_randomization.png](results/083F/figures/fig7_083FvS_quercetin_exact_randomization.png) | 
| `083G` | [fig01_083GvA_repeated_disuse_trajectories.png](results/083G/figures/fig01_083GvA_repeated_disuse_trajectories.png) · [fig02_083GvB_recovery_memory_taxonomy.png](results/083G/figures/fig02_083GvB_recovery_memory_taxonomy.png) · [fig03_083GvC_chronological_vs_biological_aging.png](results/083G/figures/fig03_083GvC_chronological_vs_biological_aging.png) · [fig04_083GvD_cross_population_sarcopenia.png](results/083G/figures/fig04_083GvD_cross_population_sarcopenia.png) · [fig05_083GvI_nad_metabolic_state_interaction.png](results/083G/figures/fig05_083GvI_nad_metabolic_state_interaction.png) · [fig06_083GvJ_mitochondrial_redox_coordination.png](results/083G/figures/fig06_083GvJ_mitochondrial_redox_coordination.png) · [fig07_083GvK_brain_composition_decomposition.png](results/083G/figures/fig07_083GvK_brain_composition_decomposition.png) · [fig08_083GvQ_evolutionary_conservation.png](results/083G/figures/fig08_083GvQ_evolutionary_conservation.png) · [fig09_083GvR_human_intervention_specificity.png](results/083G/figures/fig09_083GvR_human_intervention_specificity.png) · [fig10_083GvT_12vector_dynamic_resilience_atlas.png](results/083G/figures/fig10_083GvT_12vector_dynamic_resilience_atlas.png) | 
| `083H` | [Fig1_083HvA_HvC_Glial_Redox_Circadian.png](results/083H/figures/Fig1_083HvA_HvC_Glial_Redox_Circadian.png) · [Fig2_083HvD_HvF_Translational_Buffering_Stoichiometry.png](results/083H/figures/Fig2_083HvD_HvF_Translational_Buffering_Stoichiometry.png) · [Fig3_083HvI_HvJ_Subtelomeric_Senescence_Specificity.png](results/083H/figures/Fig3_083HvI_HvJ_Subtelomeric_Senescence_Specificity.png) · [Fig4_083HvM_Evolutionary_Aging_Longevity_Opposition.png](results/083H/figures/Fig4_083HvM_Evolutionary_Aging_Longevity_Opposition.png) · [Fig5_083HvQ_HvR_Locked_MRS_Validation_and_RNA_Protein.png](results/083H/figures/Fig5_083HvQ_HvR_Locked_MRS_Validation_and_RNA_Protein.png) · [Fig6_083HvV_HvW_Coordination_Breakdown_and_Latent_States.png](results/083H/figures/Fig6_083HvV_HvW_Coordination_Breakdown_and_Latent_States.png) | 
| `108Ev` | [Fig1_Nuclear_Envelope_Bulk_Cellular_Spatial.png](results/108Ev/figures/Fig1_Nuclear_Envelope_Bulk_Cellular_Spatial.png) · [Fig2_Ageing_Disuse_Exercise_Triangulation.png](results/108Ev/figures/Fig2_Ageing_Disuse_Exercise_Triangulation.png) · [Fig3_Calcium_Methylation_Epigenetic_Memory.png](results/108Ev/figures/Fig3_Calcium_Methylation_Epigenetic_Memory.png) · [Fig4_Senescence_Heterogeneity_3D_Chromatin.png](results/108Ev/figures/Fig4_Senescence_Heterogeneity_3D_Chromatin.png) · [Fig5_Longitudinal_Composition_Proteostasis.png](results/108Ev/figures/Fig5_Longitudinal_Composition_Proteostasis.png) · [Fig6_Resilience_Prediction_Atlas_v4.png](results/108Ev/figures/Fig6_Resilience_Prediction_Atlas_v4.png) | 
| `108F` | [Fig01_108FvB_G_Proteomics_Validation.png](results/108F/figures/Fig01_108FvB_G_Proteomics_Validation.png) · [Fig02_108FvE_F_Metformin_RCT_Falsification.png](results/108F/figures/Fig02_108FvE_F_Metformin_RCT_Falsification.png) · [Fig03_108FvM_R_RiboSeq_and_PhysicalFunctionCV.png](results/108F/figures/Fig03_108FvM_R_RiboSeq_and_PhysicalFunctionCV.png) | 
| `108G` | [Fig1_108G_Proteomics_and_MACA_A08_Resolution.png](results/108G/figures/Fig1_108G_Proteomics_and_MACA_A08_Resolution.png) · [Fig2_108G_Causal_Genetics_MR_and_Coloc.png](results/108G/figures/Fig2_108G_Causal_Genetics_MR_and_Coloc.png) · [Fig3_108G_Interventions_NMN_Metformin_RT_CR.png](results/108G/figures/Fig3_108G_Interventions_NMN_Metformin_RT_CR.png) · [Fig4_108G_Clocks_and_Vertebrate_Conservation.png](results/108G/figures/Fig4_108G_Clocks_and_Vertebrate_Conservation.png) | 
| `108Hv` | [Fig1_108Hv_Muscle_Proteome_RNA_Concordance.png](results/108Hv/figures/Fig1_108Hv_Muscle_Proteome_RNA_Concordance.png) · [Fig2_108Hv_Sarcopenia_5Cohort_And_MasterAthletes.png](results/108Hv/figures/Fig2_108Hv_Sarcopenia_5Cohort_And_MasterAthletes.png) · [Fig3_108Hv_Senescence_TPEOLD_HiC_And_RiboSeq.png](results/108Hv/figures/Fig3_108Hv_Senescence_TPEOLD_HiC_And_RiboSeq.png) · [Fig4_108Hv_Clocks_Longitudinal_And_MetforminTOST.png](results/108Hv/figures/Fig4_108Hv_Clocks_Longitudinal_And_MetforminTOST.png) · [Fig5_108Hv_SingleCell_CrossSpecies_And_OpenTargets.png](results/108Hv/figures/Fig5_108Hv_SingleCell_CrossSpecies_And_OpenTargets.png) · [Fig6_108Hv_Programme_EC2026_118Study_Atlas.png](results/108Hv/figures/Fig6_108Hv_Programme_EC2026_118Study_Atlas.png) | 
| `109A` | [fig01_109AvA_mc38_provenance_census.png](results/109A/figures/fig01_109AvA_mc38_provenance_census.png) · [fig02_109AvBC_mc38_tme_effects.png](results/109A/figures/fig02_109AvBC_mc38_tme_effects.png) · [fig03_109AvDE_amphibian_brca1_bard1.png](results/109A/figures/fig03_109AvDE_amphibian_brca1_bard1.png) · [fig04_109AvF_brca1_dependencies.png](results/109A/figures/fig04_109AvF_brca1_dependencies.png) · [fig05_109AvG_hrd_genomic_memory.png](results/109A/figures/fig05_109AvG_hrd_genomic_memory.png) · [fig06_109AvH_pole_vs_mmr.png](results/109A/figures/fig06_109AvH_pole_vs_mmr.png) · [fig07_109AvN_b2m_discordance.png](results/109A/figures/fig07_109AvN_b2m_discordance.png) · [fig08_109AvO_cross_disease_meta.png](results/109A/figures/fig08_109AvO_cross_disease_meta.png) · [fig09_109AvT_linc01278_sex_cancer.png](results/109A/figures/fig09_109AvT_linc01278_sex_cancer.png) · [fig10_109AvX_programme_evidence_atlas.png](results/109A/figures/fig10_109AvX_programme_evidence_atlas.png) | 
| `crosswalk_entergeno` | [Fig_CW01_Crosswalk_59Study_Algorithm_Matrix.png](results/crosswalk_entergeno/figures/Fig_CW01_Crosswalk_59Study_Algorithm_Matrix.png) · [Fig_CW02_083DvH_CFA_Cholesky_and_LINCS_Backfire.png](results/crosswalk_entergeno/figures/Fig_CW02_083DvH_CFA_Cholesky_and_LINCS_Backfire.png) · [Fig_CW03_ClockTransport_TOST_and_CrossModal.png](results/crosswalk_entergeno/figures/Fig_CW03_ClockTransport_TOST_and_CrossModal.png) · [Fig_CW04_Atlas_v9_EightAxis_and_Suite_Growth.png](results/crosswalk_entergeno/figures/Fig_CW04_Atlas_v9_EightAxis_and_Suite_Growth.png) | 
| `entergeno` | [Fig_EG01_108B_Resilience_Audit_Matrix.png](results/entergeno/figures/Fig_EG01_108B_Resilience_Audit_Matrix.png) · [Fig_EG02_SignPath_ComplexGeometry_Quadrant.png](results/entergeno/figures/Fig_EG02_SignPath_ComplexGeometry_Quadrant.png) · [Fig_EG03_CrossSuite_Pillar1_Upgrades.png](results/entergeno/figures/Fig_EG03_CrossSuite_Pillar1_Upgrades.png) · [Fig_EG04_ReuseBudget_and_Atlas_v8.png](results/entergeno/figures/Fig_EG04_ReuseBudget_and_Atlas_v8.png) | 
