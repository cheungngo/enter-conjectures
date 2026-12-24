```
schema: ENTER-AGENT-README/2.0
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 91.0.0
atlas_edition: "Molecular Resilience Atlas 33.0"
governance_spec: "ENTER-SIS 4.2 / 4.3 / 4.4 + ENTER-KIS 1.0 / 1.1"
total_studies: 1728
total_suites: 82
core_studies_v1_v10: 259
new_studies_v11_v91: 1469
pytest_count: 903
pytest_modes: ["python3 -m pytest", "python3 -O -m pytest"]
public_data_only: true
controlled_access_data: false
synthetic_biological_observations: false
missing_as_zero: false
bar_increment: 0
strict_rfc8259_json: true
companion_repos:
  grader: "https://github.com/cheungngo/enter-conjectures-grader"
  grader_version: "2.75.0"
  methods_engine: "https://github.com/cheungngo/enter-genomics"
lockfile: "integration/enter_ec.lock.json"
integrated_grader:
  package: "enter_conjectures_grader"
  version: "2.75.0"
  source_dir: "src/enter_conjectures_grader/"
  results_dir: "results/grader/"
  study_grades_csv: "results/grader/study_grades_1728.csv"
  finding_grades_csv: "results/grader/finding_grades_all_1728_studies.csv"
  master_report: "results/grader/GRADING_MASTER_REPORT.md"
  cli_wrapper: "studies/run_grader.py"
  console_script: "enter-grade"
  docs: "docs/GRADER_v2.md"
integrated_connections:
  package: "enter_connections"
  version: "1.0.0"
  governance: "ENTER-KIS 1.0"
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

# `cheungngo/enter-conjectures` (`v91.0.0`) — LLM & Autonomous Agent Specification

> **Programme EC-2026 · Molecular Resilience Atlas 33.0 · 1,728 Live Computational Studies · 82 Suites · 100% Open-Access Public Data**
> **Grader:** `enter-conjectures-grader v2.75.0` (`DRIFT-85`) · **Knowledge Synthesis:** `enter-connections v1.0.0` (`30/30` `ENTER-KIS 1.0`, `10/10` benchmarks) · **Verification:** `903/903` dual-mode `pytest` (`python3` & `python3 -O`)

## 1. Quick-Start Guide for LLMs & Autonomous Agents

This repository is structured for deterministic, zero-hallucination ingestion by LLMs and autonomous research agents. Start from the typed machine-readable entry points below before reading narrative prose.

### 1.1 Canonical Machine-Readable Entry Points

| Purpose | File Path | Format | Notes | 
| ----- | ----- | ----- | ----- | 
| **Single-File LLM Context Bundle** | [connections/llm_exports/json/programme_context_bundle.json](https://www.google.com/search?q=connections%2Fllm_exports%2Fjson%2Fprogramme_context_bundle.json) | JSON | Corpus counts, bridges, hypotheses, contradictions, top entities | 
| **Per-Study Rigor Grades (1,728 rows)** | [results/grader/study_grades_1728.csv](https://www.google.com/search?q=results%2Fgrader%2Fstudy_grades_1728.csv) | CSV | `study_id`, `suite`, `rigor_tier` (`S1`–`S5`), `rigor_score`, `bot_miss_count`, `audit_flags` | 
| **Per-Study Finding Grades (1,728 rows)** | [results/grader/finding_grades_all_1728_studies.csv](https://www.google.com/search?q=results%2Fgrader%2Ffinding_grades_all_1728_studies.csv) | CSV | `finding_tier` (`A+`–`X`), `composite_priority_score`, `mechanistic_ceiling`, `claim_summary` | 
| **Master Grading & Drift Report** | [results/grader/GRADING_MASTER_REPORT.md](https://www.google.com/search?q=results%2Fgrader%2FGRADING_MASTER_REPORT.md) | Markdown | Suite-by-suite grading breakdown + `DRIFT-01` through `DRIFT-85` audit ledger | 
| **Knowledge Graph (SQLite / GraphML)** | [connections/databases/build/enter_kg.sqlite](https://www.google.com/search?q=connections%2Fdatabases%2Fbuild%2Fenter_kg.sqlite) · [connections/databases/build/enter_kg.graphml](https://www.google.com/search?q=connections%2Fdatabases%2Fbuild%2Fenter_kg.graphml) | SQLite / GraphML | `2,272` nodes, `4,653` edges, `2,552` atomic claims, `394` discovered cross-suite connections | 
| **Pre-Built LLM Context Packs** | [connections/llm_exports/ALL_SCIENTIFIC_BRIDGES.md](https://www.google.com/search?q=connections%2Fllm_exports%2FALL_SCIENTIFIC_BRIDGES.md) · [connections/llm_exports/ALL_HIGH_PRIORITY_HYPOTHESES.md](https://www.google.com/search?q=connections%2Fllm_exports%2FALL_HIGH_PRIORITY_HYPOTHESES.md) · [connections/llm_exports/ALL_UNRESOLVED_CONTRADICTIONS.md](https://www.google.com/search?q=connections%2Fllm_exports%2FALL_UNRESOLVED_CONTRADICTIONS.md) · [connections/llm_exports/ALL_MISSING_EVIDENCE.md](https://www.google.com/search?q=connections%2Fllm_exports%2FALL_MISSING_EVIDENCE.md) · [connections/llm_exports/ALL_NEGATIVE_FINDINGS.md](https://www.google.com/search?q=connections%2Fllm_exports%2FALL_NEGATIVE_FINDINGS.md) | Markdown | Ready-to-inject context packs plus per-gene (`connections/llm_exports/genes/`) & per-pathway (`connections/llm_exports/pathways/`) briefs | 
| **Agent Operating Rules** | [connections/AGENTS.md](https://www.google.com/search?q=connections%2FAGENTS.md) · [docs/ENTER_KIS_1.0.md](https://www.google.com/search?q=docs%2FENTER_KIS_1.0.md) | Markdown | `KIS-01`–`KIS-30` anti-hallucination, claim-ID citation, and `bot_MISS` rules | 
| **Version & Dependency Lockfile** | [integration/enter_ec.lock.json](https://www.google.com/search?q=integration%2Fenter_ec.lock.json) | JSON | Exact repo/suite versions, `enter-genomics` pins, study totals | 

### 1.2 Repository Layout

```
enter-conjectures/
├── README.md                          # This LLM-first specification & master index (v91.0.0)
├── pyproject.toml                     # Package metadata, entry points (enter-grade, enter-connect)
├── integration/enter_ec.lock.json     # Cross-repo version & suite lockfile
├── src/
│   ├── enter_conjectures/             # Hardened Python pipelines per suite (zero bare asserts)
│   ├── enter_conjectures_grader/      # Integrated automated grader (v2.75.0, DRIFT-01..DRIFT-85)
│   └── enter_connections/             # Integrated KG & cross-suite synthesis engine (v1.0.0)
├── results/
│   ├── <SUITE>/                       # Strict RFC-8259 per-study JSONs + dual-schema SHA-256 manifests
│   └── grader/                        # Live graded tables (1,728 studies, 1,469 new) & master report
├── connections/
│   ├── databases/build/               # enter_kg.sqlite & enter_kg.graphml (2,272 nodes, 4,653 edges)
│   ├── knowledge/                     # 20 scientific bridges, memory ledger, KIS-30 validation report
│   ├── llm_exports/                   # Single-file JSON bundle + gene/pathway/bridge/contradiction packs
│   ├── reports/                       # MASTER_SYNTHESIS, NOVEL_INSIGHTS, CONTRADICTION_REPORT, EVIDENCE_GAPS
│   ├── schemas/                       # 11 JSON schemas (claim, connection, contradiction, missingness, ...)
│   └── benchmarks/                    # BENCH-01..BENCH-10 live verification suite
├── studies/                           # Per-suite CLI runners (*_run_suite.py), run_grader.py, run_connections.py
├── notebooks/                         # Scrubbed reproducible Jupyter notebooks (zero hardcoded paths)
├── figures/                           # 300-DPI publication figures across suites
├── docs/                              # Per-suite master summaries & forensic AUDIT_*_v*.md reports
└── tests/                             # 903 dual-mode tests (zero bare asserts; pass under python3 & python3 -O)

```

### 1.3 Epistemic & Engineering Invariants (Mandatory for Automated Parsing)

1. **`PUBLIC_DATA_ONLY = True`**: Every study uses 100% open-access public repositories (GEO, GTEx v8/v10, HPA, TCGA PanCancer Atlas, eQTL Catalogue R8, GWAS Catalog, DepMap/CCLE, Open Targets, ChEMBL, ClinicalTrials.gov v2, openFDA FAERS, AnAge, PDB, UniProt, ENA). Zero controlled-access or synthetic biological observations.

2. **`MISSING_AS_ZERO = False` (`bot_MISS`)**: Unprofiled, unavailable, or underpowered data slots are encoded as explicit typed `bot_MISS[...]` tokens and **never** coerced to `0.0`. Across the corpus, `548` studies record `1,029` typed `bot_MISS` tokens with **`0` zero-imputation violations**.

3. **Strict Causal Ceilings**: Every finding carries an explicit mechanistic ceiling (`L1_EXPLORATORY` < `L2_OBSERVATIONAL_ASSOCIATION` < `L3_GENETIC_CAUSAL` < `L4_INTERVENTIONAL_CAUSAL`) and is penalized for confounding, LD proxy divergence, or composition artifacts.

4. **Strict RFC-8259 JSON & Dual-Schema SHA-256 Sealing**: Zero `NaN`/`Infinity` literals (`allow_nan=False`); manifests follow `ENTER-SHA256-MANIFEST/2.0`.

5. **Reproducible CLI Commands**:

   ```
   PYTHONPATH=src python3 studies/run_grader.py --repo-root . --out-dir results/grader
   PYTHONPATH=src python3 studies/run_connections.py rebuild && PYTHONPATH=src python3 studies/run_connections.py verify
   PYTHONPATH=src python3 connections/benchmarks/run_benchmarks.py
   PYTHONPATH=src python3 -m pytest -q && PYTHONPATH=src python3 -O -m pytest -q
   
   ```

## 2. Matrix of Studies vs. Gradings (`enter-conjectures-grader v2.75.0`)

Every study is scored independently on **Methodological Rigor** (`S1_GOLD`–`S5_STAGED_ONLY`) and **Scientific Finding Tier** (`A+` high-impact replicated positive, `A` strong positive, `B` moderate/partial, `C` preliminary/narrow, `D` explicit falsification/refutation, `M` typed missingness/underpowered boundary, `U` unresolved/ambiguous, `X` confounded/invalidated).

### 2.1 Corpus Cross-Tabulation: Rigor Tier × Finding Tier (`N = 1,728` Studies)

| Rigor Tier \\ Finding Tier | A+ | A | B | C | D | M | U | X | Total | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| `S1_GOLD` | 806 | 184 | 335 | 67 | 126 | 22 | 18 | 20 | **1578** | 
| `S2_HIGH` | 15 | 18 | 33 | 38 | 7 | 17 | 3 | 0 | **131** | 
| `S3_STANDARD` | 0 | 0 | 0 | 2 | 1 | 1 | 1 | 0 | **5** | 
| `S4_EXPLORATORY` | 0 | 0 | 0 | 0 | 0 | 3 | 1 | 0 | **4** | 
| `S5_STAGED_ONLY` | 0 | 0 | 0 | 0 | 0 | 10 | 0 | 0 | **10** | 
| **Total (All 82 Suites)** | **821** | **202** | **368** | **107** | **134** | **53** | **23** | **20** | **1728** | 

### 2.2 Complete 82-Suite × Grading Matrix (`1,728` Studies: `259` Core `v1`–`v10` + `1,469` New `v11`–`v91`)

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
| — | **ALL 82 SUITES** | `CORE+NEW` | **1728** | **1578** | **131** | **19** | **821** | **202** | **368** | **107** | **134** | **53** | **23** | **20** | **94.7** | **79.6** | `083FvS` / `083FvQ` (94.4) | 

## 3. Most Promising Findings (Top `S1_GOLD` + `A+` Live Adjudications)

The table below highlights the highest-priority, rigorously adjudicated findings across the corpus (all `S1_GOLD` rigor, `A+` finding tier, live public cohorts, verified in [results/grader/finding_grades_all_1728_studies.csv](https://www.google.com/search?q=results%2Fgrader%2Ffinding_grades_all_1728_studies.csv)).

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

### 3.2 High-Value Falsifications, Refutations & Epistemic Boundaries (`D` / `M` / `X`)

Equally important to the programme's scientific reliability are explicit negative results (`134 D`, `53 M`, `20 X` studies) that prevent downstream overclaiming:

| Boundary / Trap | Anchor Study | Verdict | Mechanism Proven | 
| ----- | ----- | ----- | ----- | 
| **Single-Nucleus Composition Artifact** | `CONN04vA` (`113CvZ`) | `REFUTED` (`D`) | Kitagawa decomposition of `83,484` midbrain nuclei (`29` donors, `GSE243639`) proves apparent bulk-tissue ALS–PD `SARM1`/`NMNAT2` signal is a cell-proportion artifact. | 
| **Proliferation Confounding Boundary** | `CONN06vA` (`CONN-00056`) | `SUPPORTED` Boundary | Across `5` live GEO cohorts ($N=298$), proliferation PC adjustment sharply attenuates `SENESCENCE` $\leftrightarrow$ `CCT_TRIC` coupling, defining a mandatory mitotic-vs-post-mitotic covariate guard. | 
| **Scalar-Leverage 3'DGE Inflation** | `REV001CvA` (`REV001C`) | `FALSIFIED` (`D`) | Replacing scalar leverage with exact multivariate $(X^T W_g X)^{-1}$ in `limma-voom` collapses 3'DGE NNK DEGs from `1,812 -> 9` (SFL `36 -> 8`) and drops `DDIT4` LOBO to `0/6`. | 
| **Proteomics & `n=1` Spatial Firewalls** | `REV001CvAB` · `REV001CvAI`–`AJ` | `INVALIDATED_PROVENANCE` / `EXPLORATORY` | Audits `PXD021142` as `RELATED_STUDY` (`bot_MISS`, zero imputation) and quarantines `GSE332601` (`n=1`/arm) to `WITHIN_SECTION_DESCRIPTIVE_ONLY`. | 
| **Pan-Psychiatric Splicing Boundary** | `CONN03vD` (`CONN03`) | `REFUTED` (`D`) | Falsifies naive pan-psychiatric generalization of `CD40` cross-organ splicing outside specific myeloid/NVU contexts. | 
| **Between- vs. Within-Tissue Paradox** | `083GvJ` (`083G`) | `CONTEXT_DEPENDENT` | GTEx v8 ($n=17,382$) OXPHOS–GSH coupling is null between tissues ($r=0.184, p=0.183$) but strongly coupled within tissues, warning against Simpson's paradox in bulk pan-tissue scans. | 

## 4. Most Remarkable `enter-connections v1.0.0` Results

The integrated `enter-connections v1.0.0` engine continuously ingests all `1,728` studies (`82` suites) into a unified, provenance-sealed Knowledge Graph under `ENTER-KIS 1.0` (`30/30` governance rules PASS, `10/10` benchmarks PASS).

### 4.1 Live Knowledge Graph Telemetry

| Metric | Live Value | Source Artifact | 
| ----- | ----- | ----- | 
| **Indexed Corpus** | `1,728` studies · `82` suites · `2,552` atomic claims · `462` entities | [connections/reports/MASTER_SYNTHESIS.md](https://www.google.com/search?q=connections%2Freports%2FMASTER_SYNTHESIS.md) | 
| **Knowledge Graph Topology** | `2,272` nodes · `4,653` edges · `773` dataset-overlap pairs | [connections/knowledge/graph_summary.json](https://www.google.com/search?q=connections%2Fknowledge%2Fgraph_summary.json) | 
| **Cross-Suite Connections** | `394` total across `16` fired algorithms (`52 K1_ESTABLISHED`, `278 K2_REPLICATED`, `32 K3_CONVERGENT`, `10 KD_REFUTED`, `21 KM_MISSING`, `1 KX_CONFOUNDED`) | [connections/knowledge/connections_summary.json](https://www.google.com/search?q=connections%2Fknowledge%2Fconnections_summary.json) | 
| **Preserved Contradictions** | `153` tracked (`118` confounder attenuation, `22` context dependence, `5` insufficient power, `3` direct contradictions, `3` metadata conflicts, `2` failed replications) | [connections/reports/CONTRADICTION_REPORT.md](https://www.google.com/search?q=connections%2Freports%2FCONTRADICTION_REPORT.md) | 
| **Falsifiable Hypotheses** | `53` active (`38 PRIORITIZED`, `15 PROPOSED`; `10 K1_CANONICAL_CONVERGENT`, `10 K1_ESTABLISHED`, `18 KX_CONFLICTING`, `15 K4_SPECULATIVE_EXPLORATORY`) | [connections/research/EXECUTIVE_RESEARCH_AGENDA.md](https://www.google.com/search?q=connections%2Fresearch%2FEXECUTIVE_RESEARCH_AGENDA.md) | 
| **Typed Missingness (`bot_MISS`)** | `548` studies · `1,029` tokens · **`0` zero-imputations** | [connections/reports/EVIDENCE_GAPS.md](https://www.google.com/search?q=connections%2Freports%2FEVIDENCE_GAPS.md) | 

### 4.2 Top Canonical Convergent Scientific Bridges (`BRIDGE-001`–`BRIDGE-010`)

| Bridge ID | Cross-Suite Mechanistic Axis | Tier | Priority | Ceiling | Matched Studies | Brief | 
| ----- | ----- | ----- | ----- | ----- | ----- | ----- | 
| `BRIDGE-001` | Splicing & Isoform Architecture (`SRL`, `MAPT`, `BIN1`, `OAS1`) | `K1_CANONICAL_CONVERGENT` | `98.0` | `L3_GENETIC_CAUSAL` | 30 | [BRIDGE-001.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-001.md) | 
| `BRIDGE-002` | Bioenergetic & Mitochondrial Translation Resilience (Brain, Heart, Aging) | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-002.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-002.md) | 
| `BRIDGE-003` | Innate Immunity, `OAS`–`RNase L`–`RTCB` RNA Repair & Neuro-Systemic Inflammation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L3_GENETIC_CAUSAL` | 25 | [BRIDGE-003.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-003.md) | 
| `BRIDGE-004` | Glutamatergic Excitotoxicity, ER $\text{Ca}^{2+}$ Homeostasis & Synaptic Resilience | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-004.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-004.md) | 
| `BRIDGE-005` | Sex-Dependent Bioenergetics, XCI & Estrogen Signaling | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-005.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-005.md) | 
| `BRIDGE-007` | Host Immunogenomics, Viral Restriction & Cancer–HIV Compensation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-007.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-007.md) | 
| `BRIDGE-008` | Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap | `K1_CANONICAL_CONVERGENT` | `98.0` | `L1_EXPLORATORY` | 30 | [BRIDGE-008.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-008.md) | 
| `BRIDGE-009` | LD Proxy & Horizontal Pleiotropy Boundaries in MR/Coloc Triangulation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L3_GENETIC_CAUSAL` | 30 | [BRIDGE-009.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-009.md) | 
| `BRIDGE-010` | Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation | `K1_CANONICAL_CONVERGENT` | `98.0` | `L2_OBSERVATIONAL` | 30 | [BRIDGE-010.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-010.md) | 
| `BRIDGE-006` | ER Protein Quality Control (`FOXRED2`/`TXNDC16`) & 6-BrTrp Metabolic Stress | `K1_CANONICAL_CONVERGENT` | `78.0` | `L3_GENETIC_CAUSAL` | 7 | [BRIDGE-006.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-006.md) | 

### 4.3 Most Remarkable Novel Data-Driven Bridges & Link Predictions (`BRIDGE-011`–`BRIDGE-020`)

Automatically discovered by the 16 active graph-mining algorithms (`LINK-01`, `LINK-19`, `LINK-20`, `LINK-25`, etc.) in [connections/reports/NOVEL_INSIGHTS.md](https://www.google.com/search?q=connections%2Freports%2FNOVEL_INSIGHTS.md):

| Bridge ID | Algorithm | Discovered Cross-Suite Connection | Priority | Suites / Studies | Brief | 
| ----- | ----- | ----- | ----- | ----- | ----- | 
| `BRIDGE-017` | `LINK-19` (Link Prediction) | **Predicted Unexplored Bridge: `CCDC71L`** $\leftrightarrow$ **`ORAI1`** (Adamic-Adar = `4.60`; hypothesis-only) | **82.3** | 7 suites / 9 studies | [BRIDGE-017.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-017.md) | 
| `BRIDGE-018` | `LINK-19` (Link Prediction) | **Predicted Unexplored Bridge: `DOHH`** $\leftrightarrow$ **`ODC1`** (Adamic-Adar = `4.60`; polyamine-hypusination axis) | **82.3** | 5 suites / 6 studies | [BRIDGE-018.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-018.md) | 
| `BRIDGE-012` | `LINK-20` (Atlas Triangulation) | **`NAMPT`** Atlas v9 target triangulated across metabolic, ALS, and psychiatric cohorts | **79.55** | 5 suites / 5 studies | [BRIDGE-012.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-012.md) | 
| `BRIDGE-013` | `LINK-25` (Causal-Obs Triangulation) | **`NAMPT`** joint genetic-causal and observational evidence convergence | **78.95** | 5 suites / 5 studies | [BRIDGE-013.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-013.md) | 
| `BRIDGE-016` | `LINK-01` (Shared Gene) | **`BRCA1`** converges across cancer, aging, longevity, and post-mitotic resilience suites | **78.25** | 9 suites / 13 studies | [BRIDGE-016.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-016.md) | 
| `BRIDGE-015` | `LINK-01` (Shared Gene) | **`SARM1`** axon-degeneration axis converging across ALS, PD, and NAD+ suites | **78.25** | 7 suites / 8 studies | [BRIDGE-015.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-015.md) | 
| `BRIDGE-014` | `LINK-01` (Shared Gene) | **`SIRT5`** mitochondrial desuccinylation convergence across 6 suites | **78.25** | 6 suites / 8 studies | [BRIDGE-014.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-014.md) | 
| `BRIDGE-020` | `LINK-01` (Shared Gene) | **`C9orf72`** cross-suite ALS/FTLD convergence (also flagged in `HYP-EC-0027`, `P=84.0`, `DIRECT_CONTRADICTION`) | **78.25** | 6 suites / 12 studies | [BRIDGE-020.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-020.md) | 
| `BRIDGE-011` / `019` | `LINK-01` (Shared Gene) | **`NAMPT`** and **`STMN2`** cross-suite convergence (`5` suites each) | **78.25** | 5 suites / 5 studies | [BRIDGE-011.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-011.md) · [BRIDGE-019.md](https://www.google.com/search?q=connections%2Fknowledge%2Fscientific_bridges%2FBRIDGE-019.md) | 

## Suite `REV001C` (`REV001C-R1`, v1.0.0 — Added in `v91.0.0`, `DRIFT-85`)

**N-Nitroso Compound (NOC) Molecular Resilience, DNA Damage Memory, Somatic Evolution & Human Carcinogenesis Atlas (`REV001C-R1 v1.0.0` — 53 Live Studies: `REV001Cv0` + `REV001CvA`–`REV001CvAZ` across 10 Tracks, 100 Hypotheses, 3,840-Slot Unified Atlas).**

* **Grader `v2.75.0` Verdict:** `51 S1_GOLD`, `2 S4_EXPLORATORY` (`REV001CvAI`, `REV001CvAJ` single-replicate spatial firewall); `49 A+`, `2 D`, `2 M`; mean priority **`86.2`**.

* **Hypothesis Ledger (`100` registered):** `75 SUPPORTED`, `11 FALSIFIED`, `4 INCONCLUSIVE_BOT_MISS`, `4 EXPLORATORY_ONLY`, `3 PARTIALLY_SUPPORTED`, `2 INVALIDATED_PROVENANCE`, `1 INCONCLUSIVE_LOW_POWER`.

* **Unified Atlas (`3,840` slots):** `3,089/3,840` (`80.44%`) `OBSERVED`; explicit `bot_MISS`: `NOT_PROFILED=559`, `UNAVAILABLE_PUBLIC_FILE=96`, `NO_DIRECT_HUMAN_EXPOSURE_COHORT=96` (`0` zero-imputations).

* **Artifacts (`110` SHA-256 sealed files):** [results/REV001C/SHA256_MANIFEST_REV001C.json](https://www.google.com/search?q=results%2FREV001C%2FSHA256_MANIFEST_REV001C.json) · [results/REV001C/results/grader/REV001CvAZ_100_hypothesis_ledger.csv](https://www.google.com/search?q=results%2FREV001C%2Fresults%2Fgrader%2FREV001CvAZ_100_hypothesis_ledger.csv) · [results/REV001C/results/atlas/REV001CvAZ_evidence_atlas_3840.csv](https://www.google.com/search?q=results%2FREV001C%2Fresults%2Fatlas%2FREV001CvAZ_evidence_atlas_3840.csv) · [results/REV001C/results/knowledge_graph/REV001CvAY_knowledge_graph.graphml](https://www.google.com/search?q=results%2FREV001C%2Fresults%2Fknowledge_graph%2FREV001CvAY_knowledge_graph.graphml) · [studies/REV001C_run_suite.py](https://www.google.com/search?q=studies%2FREV001C_run_suite.py) · [notebooks/REV001C_NOC_Molecular_Resilience_Atlas_ENTER_SIS44.ipynb](https://www.google.com/search?q=notebooks%2FREV001C_NOC_Molecular_Resilience_Atlas_ENTER_SIS44.ipynb) · [docs/Suite_REV001C_Master_Summary.md](https://www.google.com/search?q=docs%2FSuite_REV001C_Master_Summary.md) · [docs/AUDIT_REV001C_v91.md](https://www.google.com/search?q=docs%2FAUDIT_REV001C_v91.md) · [tests/test_suite_rev001c.py](https://www.google.com/search?q=tests%2Ftest_suite_rev001c.py)

## Suite `CONN06` (CONN06-R1, v1.0.0 — Added in `v90.0.0`, `DRIFT-84`)

Programme-Wide Proliferation Confounding Meta-Audit (`CONN-00056`), `SENESCENCE-CCT_TRIC` Disentanglement, `QUIESCENCE` `TENS-0027`, `BRCA1-BARD1` Post-Mitotic Audit & `enter-connections` KIS-1.1 Benchmark.

* **Grader `v2.75.0` Verdict (9 studies):** `9 S1_GOLD`; `9 U`; mean priority **`0.0`**.

* **Artifacts:** [results/CONN06/SHA256_MANIFEST_CONN06.json](https://www.google.com/search?q=results%2FCONN06%2FSHA256_MANIFEST_CONN06.json) · [studies/CONN06_run_suite.py](https://www.google.com/search?q=studies%2FCONN06_run_suite.py) · [docs/Suite_CONN06_Master_Summary.md](https://www.google.com/search?q=docs%2FSuite_CONN06_Master_Summary.md) · [docs/AUDIT_CONN06_v90.md](https://www.google.com/search?q=docs%2FAUDIT_CONN06_v90.md) · [tests/test_suite_conn06.py](https://www.google.com/search?q=tests%2Ftest_suite_conn06.py)

## Suite `REV002B` (REV002B-R1, v1.0.0 — Added in `v89.0.0`, `DRIFT-83`)

Immunometabolic Biotype Genomics, Single-Nucleus Resilience, Spatial Neurobiology & Falsification Atlas (27 Live Studies across 9 Tracks).

* **Grader `v2.75.0` Verdict (27 studies):** `26 S1_GOLD`, `1 S4_EXPLORATORY`; `27 U`; mean priority **`0.0`**.

* **Artifacts:** [results/REV002B/SHA256_MANIFEST_REV002B.json](https://www.google.com/search?q=results%2FREV002B%2FSHA256_MANIFEST_REV002B.json) · [studies/REV002B_run_suite.py](https://www.google.com/search?q=studies%2FREV002B_run_suite.py) · [docs/Suite_REV002B_Master_Summary.md](https://www.google.com/search?q=docs%2FSuite_REV002B_Master_Summary.md) · [docs/AUDIT_REV002B_v89.md](https://www.google.com/search?q=docs%2FAUDIT_REV002B_v89.md) · [tests/test_suite_rev002b.py](https://www.google.com/search?q=tests%2Ftest_suite_rev002b.py)

## Suite `CONN05` (CONN05-R1, v1.0.0 — Added in `v88.0.0`, `DRIFT-82`)

Cross-Suite `enter-connections` Hypothesis & Contradiction Resolution Suite (8 Live Studies: `CONN05v0` + `CONN05vA`–`CONN05vG`).

* **Grader `v2.75.0` Verdict (8 studies):** `8 S1_GOLD`; `8 U`; mean priority **`0.0`**.

* **Artifacts:** [results/CONN05/SHA256_MANIFEST_CONN05.json](https://www.google.com/search?q=results%2FCONN05%2FSHA256_MANIFEST_CONN05.json) · [studies/CONN05_run_suite.py](https://www.google.com/search?q=studies%2FCONN05_run_suite.py) · [docs/Suite_CONN05_Master_Summary.md](https://www.google.com/search?q=docs%2FSuite_CONN05_Master_Summary.md) · [docs/AUDIT_CONN05_v88.md](https://www.google.com/search?q=docs%2FAUDIT_CONN05_v88.md) · [tests/test_suite_conn05.py](https://www.google.com/search?q=tests%2Ftest_suite_conn05.py)

## Suite `CONN04` (CONN04-R1, v1.0.0 — Added in `v87.0.0`, `DRIFT-81`)

Cross-Suite `enter-connections` ALS–PD `NMNAT2`–`SARM1`–`SIRT5`–`NAMPT`–`C9orf72`–`STMN2`/`UNC13A` Tension Resolution Suite (9 Live Studies: `CONN04v0` + `CONN04vA`–`CONN04vH`).

* **Grader `v2.75.0` Verdict (9 studies):** `9 S1_GOLD`; `9 U`; mean priority **`0.0`**.

* **Artifacts:** [results/CONN04/SHA256_MANIFEST_CONN04.json](https://www.google.com/search?q=results%2FCONN04%2FSHA256_MANIFEST_CONN04.json) · [studies/CONN04_run_suite.py](https://www.google.com/search?q=studies%2FCONN04_run_suite.py) · [docs/Suite_CONN04_Master_Summary.md](https://www.google.com/search?q=docs%2FSuite_CONN04_Master_Summary.md) · [docs/AUDIT_CONN04_v87.md](https://www.google.com/search?q=docs%2FAUDIT_CONN04_v87.md) · [tests/test_suite_conn04.py](https://www.google.com/search?q=tests%2Ftest_suite_conn04.py)

## 6. Release History, Core Suite Anchors & Verified Figure Index

### 6.1 Core Foundation Suites (`v1`–`v3`)

| Suite | Studies | Scope | 
| ----- | ----- | ----- | 
| **108B** (`108BvA`–`108BvL`) | 12 | Core resilience, SRL isoform & multi-omic baseline | 
| **108Cv** (`108CvA`–`108CvT`) | 20 | Cardiac, neuropsychiatric & metabolic conjecture battery | 
| **108Dv** (`108DvA`–`108DvT`) | 20 | Extended cross-tissue colocalization & perturbation battery | 

### 6.2 Programme Release Milestones (`v4.0.0`–`v91.0.0`)

| Release | Atlas Edition | Scale | Suite(s) Added | Audit & Key Artifacts | 
| ----- | ----- | ----- | ----- | ----- | 
| `v4.0.0` | Molecular Resilience Atlas 4.0 | 92 studies across 5 suites | `108Ev` | [results/108Ev/SHA256_MANIFEST_108Ev.json](https://www.google.com/search?q=results%2F108Ev%2FSHA256_MANIFEST_108Ev.json) | 
| `v5.0.0` | Molecular Resilience Atlas 5.0 | 118 studies across 6 suites | `108Hv` | [results/108Hv/SHA256_MANIFEST_108Hv.json](https://www.google.com/search?q=results%2F108Hv%2FSHA256_MANIFEST_108Hv.json) | 
| `v6.0.0` | Molecular Resilience Atlas 6.0 | 138 studies across 7 suites | `108G` | [docs/AUDIT_108G_v6.md](https://www.google.com/search?q=docs%2FAUDIT_108G_v6.md) | 
| `v7.0.0` | Molecular Resilience Atlas 7.0 | 146 studies across 8 suites | `083D` | [docs/AUDIT_083D_v7.md](https://www.google.com/search?q=docs%2FAUDIT_083D_v7.md) | 
| `v8.0.0` | Molecular Resilience Atlas 8.0 | 180 studies across 9 suites | `ENTERGENO` | [docs/AUDIT_entergeno_v8.md](https://www.google.com/search?q=docs%2FAUDIT_entergeno_v8.md) | 
| `v9.0.0` | Molecular Resilience Atlas 9.0 | 239 studies across 10 suites | `CROSSWALK_ENTERGENO` | [docs/AUDIT_crosswalk_entergeno_v9.md](https://www.google.com/search?q=docs%2FAUDIT_crosswalk_entergeno_v9.md) | 
| `v10.0.0` | Molecular Resilience Atlas 10.0 | 259 studies across 11 suites | `108I` | [docs/AUDIT_108I_v10.md](https://www.google.com/search?q=docs%2FAUDIT_108I_v10.md) | 
| `v11.0.0` | Molecular Resilience Atlas 11.0 | 271 studies across 12 suites | `083E` | [docs/AUDIT_083E_v11.md](https://www.google.com/search?q=docs%2FAUDIT_083E_v11.md) | 
| `v12.0.0` | Molecular Resilience Atlas 12.0 | 291 studies across 13 suites | `083F` | [docs/AUDIT_083F_v12.md](https://www.google.com/search?q=docs%2FAUDIT_083F_v12.md) | 
| `v13.0.0` | Molecular Resilience Atlas 13.0 | 311 studies across 14 suites | `083G` | [docs/AUDIT_083G_v13.md](https://www.google.com/search?q=docs%2FAUDIT_083G_v13.md) · [docs/Programme_083G_Master_Results_Summary.md](https://www.google.com/search?q=docs%2FProgramme_083G_Master_Results_Summary.md) | 
| `v14.0.0` | Molecular Resilience Atlas 14.0 | 335 studies across 15 suites | `083H` | [docs/AUDIT_083H_v14.md](https://www.google.com/search?q=docs%2FAUDIT_083H_v14.md) · [docs/Programme_083H_Master_Summary.md](https://www.google.com/search?q=docs%2FProgramme_083H_Master_Summary.md) | 
| `v15.1.0` | Molecular Resilience Atlas 15.1 | 359 studies across 16 suites | `109A` | [docs/AUDIT_109A_v15.md](https://www.google.com/search?q=docs%2FAUDIT_109A_v15.md) · [docs/Programme_109A_Master_Summary.md](https://www.google.com/search?q=docs%2FProgramme_109A_Master_Summary.md) | 
| `v17.0.0` | Molecular Resilience Atlas 17.0 | 395 studies across 18 suites | `109C` | [studies/109C_run_suite.py](https://www.google.com/search?q=studies%2F109C_run_suite.py) · [docs/AUDIT_109C_v17.md](https://www.google.com/search?q=docs%2FAUDIT_109C_v17.md) · [docs/Programme_109C_Master_Summary.md](https://www.google.com/search?q=docs%2FProgramme_109C_Master_Summary.md) | 
| `v34.0.0`–`v54.0.0` | Atlas 18.0–25.0 | 407–1,069 studies | `103E` (`v34.0.0`), `082A` (`v35.0.0`), `074D` (`v36.0.0`), `104A` (`v37.0.0`), `084C` (`v38.0.0`), `087G` (`v39.0.0`), `094I` (`v40.0.0`), `107A` (`v41.0.0`), `104B` (`v42.0.0`), `011C` (`v43.0.0`), `091J` (`v44.0.0`), `104C` (`v45.0.0`), `091L` (`v46.0.0`), `091K` (`v47.0.0`), `104D` (`v48.0.0`), `102B` (`v49.0.0`), `102C` (`v50.0.0`), `107B` (`v51.0.0`), `102D` (`v52.0.0`), `084D` (`v53.0.0`), `102E` (`v54.0.0`) | [results/grader/GRADING_MASTER_REPORT.md](https://www.google.com/search?q=results%2Fgrader%2FGRADING_MASTER_REPORT.md) | 
| `v84.0.0`–`v91.0.0` | Molecular Resilience Atlas 33.0 | 1,598–1,728 studies across 82 suites | `REV001B` (`v84.0.0`), `CONN03` (`v85.0.0`), `REV002A` (`v86.0.0`), `CONN04` (`v87.0.0`), `CONN05` (`v88.0.0`), `REV002B` (`v89.0.0`), `CONN06` (`v90.0.0`), `REV001C` (`v91.0.0`) | [docs/Suite_REV001C_Master_Summary.md](https://www.google.com/search?q=docs%2FSuite_REV001C_Master_Summary.md) · [docs/AUDIT_REV001C_v91.md](https://www.google.com/search?q=docs%2FAUDIT_REV001C_v91.md) | 

### 6.3 Grader & Connections Key Files

* Grader source & CLI: `src/enter_conjectures_grader/` · [studies/run_grader.py](https://www.google.com/search?q=studies%2Frun_grader.py) · [docs/GRADER_v2.md](https://www.google.com/search?q=docs%2FGRADER_v2.md) · legacy snapshot alias `results/grader/study_grades_1541.json` (superseded by live [results/grader/study_grades_1728.csv](https://www.google.com/search?q=results%2Fgrader%2Fstudy_grades_1728.csv) and [results/grader/study_grades_1728.json](https://www.google.com/search?q=results%2Fgrader%2Fstudy_grades_1728.json))

* Connections source & CLI: `src/enter_connections/` · [studies/run_connections.py](https://www.google.com/search?q=studies%2Frun_connections.py) · [connections/dashboard/index.html](https://www.google.com/search?q=connections%2Fdashboard%2Findex.html)

### 6.4 Verified Benchmark Figures Index

All `66` canonical benchmark figures checked by `tests/test_enter_conjectures.py` (verified on disk):

| Suite | Figures | 
| ----- | ----- | 
| `083D` | [Fig1_083DvF_MitoCarta_SenMayo_Flux_And_Pareto.png](https://www.google.com/search?q=results%2F083D%2Ffigures%2FFig1_083DvF_MitoCarta_SenMayo_Flux_And_Pareto.png) · [Fig2_083DvG_Pharmacovigilance_DDI_And_CTgov_Safety.png](https://www.google.com/search?q=results%2F083D%2Ffigures%2FFig2_083DvG_Pharmacovigilance_DDI_And_CTgov_Safety.png) | 
| `083E` | [Fig_083EvD_Confounding_Attenuation_Atlas.png](https://www.google.com/search?q=results%2F083E%2Ffigures%2FFig_083EvD_Confounding_Attenuation_Atlas.png) · [Fig_083EvF_Calibrated_HedgesG_TOST.png](https://www.google.com/search?q=results%2F083E%2Ffigures%2FFig_083EvF_Calibrated_HedgesG_TOST.png) · [Fig_083EvG_CrossBatch_SharedRef_Audit.png](https://www.google.com/search?q=results%2F083E%2Ffigures%2FFig_083EvG_CrossBatch_SharedRef_Audit.png) · [Fig_083EvI_Visium_AD_vs_Control_Laminar.png](https://www.google.com/search?q=results%2F083E%2Ffigures%2FFig_083EvI_Visium_AD_vs_Control_Laminar.png) | 
| `083F` | [fig1_083FvE_nad_paradox_nr_nmn.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig1_083FvE_nad_paradox_nr_nmn.png) · [fig2_083FvF_mitorna_oxphos_m0_m1_m2.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig2_083FvF_mitorna_oxphos_m0_m1_m2.png) · [fig3_083FvI_gtex_49tissue_heatmap.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig3_083FvI_gtex_49tissue_heatmap.png) · [fig4_083FvG_cct_tric_coordination.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig4_083FvG_cct_tric_coordination.png) · [fig5_083FvK_nested_cv_transfer.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig5_083FvK_nested_cv_transfer.png) · [fig6_083FvT_5vector_resilience_orthogonality.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig6_083FvT_5vector_resilience_orthogonality.png) · [fig7_083FvS_quercetin_exact_randomization.png](https://www.google.com/search?q=results%2F083F%2Ffigures%2Ffig7_083FvS_quercetin_exact_randomization.png) | 
| `083G` | [fig01_083GvA_repeated_disuse_trajectories.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig01_083GvA_repeated_disuse_trajectories.png) · [fig02_083GvB_recovery_memory_taxonomy.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig02_083GvB_recovery_memory_taxonomy.png) · [fig03_083GvC_chronological_vs_biological_aging.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig03_083GvC_chronological_vs_biological_aging.png) · [fig04_083GvD_cross_population_sarcopenia.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig04_083GvD_cross_population_sarcopenia.png) · [fig05_083GvI_nad_metabolic_state_interaction.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig05_083GvI_nad_metabolic_state_interaction.png) · [fig06_083GvJ_mitochondrial_redox_coordination.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig06_083GvJ_mitochondrial_redox_coordination.png) · [fig07_083GvK_brain_composition_decomposition.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig07_083GvK_brain_composition_decomposition.png) · [fig08_083GvQ_evolutionary_conservation.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig08_083GvQ_evolutionary_conservation.png) · [fig09_083GvR_human_intervention_specificity.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig09_083GvR_human_intervention_specificity.png) · [fig10_083GvT_12vector_dynamic_resilience_atlas.png](https://www.google.com/search?q=results%2F083G%2Ffigures%2Ffig10_083GvT_12vector_dynamic_resilience_atlas.png) | 
| `083H` | [Fig1_083HvA_HvC_Glial_Redox_Circadian.png](https://www.google.com/search?q=results%2F083H%2Ffigures%2FFig1_083HvA_HvC_Glial_Redox_Circadian.png) · [Fig2_083HvD_HvF_Translational_Buffering_Stoichiometry.png](https://www.google.com/search?q=results%2F083H%2Ffigures%2FFig2_083HvD_HvF_Translational_Buffering_Stoichiometry.png) · [Fig3_083HvI_HvJ_Subtelomeric_Senescence_Specificity.png](https://www.google.com/search?q=results%2F083H%2Ffigures%2FFig3_083HvI_HvJ_Subtelomeric_Senescence_Specificity.png) · [Fig4_083HvM_Evolutionary_Aging_Longevity_Opposition.png](https://www.google.com/search?q=results%2F083H%2Ffigures%2FFig4_083HvM_Evolutionary_Aging_Longevity_Opposition.png) · [Fig5_083HvQ_HvR_Locked_MRS_Validation_and_RNA_Protein.png](https://www.google.com/search?q=results%2F083H%2Ffigures%2FFig5_083HvQ_HvR_Locked_MRS_Validation_and_RNA_Protein.png) · [Fig6_083HvV_HvW_Coordination_Breakdown_and_Latent_States.png](https://www.google.com/search?q=results%2F083H%2Ffigures%2FFig6_083HvV_HvW_Coordination_Breakdown_and_Latent_States.png) | 
| `108Ev` | [Fig1_Nuclear_Envelope_Bulk_Cellular_Spatial.png](https://www.google.com/search?q=results%2F108Ev%2Ffigures%2FFig1_Nuclear_Envelope_Bulk_Cellular_Spatial.png) · [Fig2_Ageing_Disuse_Exercise_Triangulation.png](https://www.google.com/search?q=results%2F108Ev%2Ffigures%2FFig2_Ageing_Disuse_Exercise_Triangulation.png) · [Fig3_Calcium_Methylation_Epigenetic_Memory.png](https://www.google.com/search?q=results%2F108Ev%2Ffigures%2FFig3_Calcium_Methylation_Epigenetic_Memory.png) · [Fig4_Senescence_Heterogeneity_3D_Chromatin.png](https://www.google.com/search?q=results%2F108Ev%2Ffigures%2FFig4_Senescence_Heterogeneity_3D_Chromatin.png) · [Fig5_Longitudinal_Composition_Proteostasis.png](https://www.google.com/search?q=results%2F108Ev%2Ffigures%2FFig5_Longitudinal_Composition_Proteostasis.png) · [Fig6_Resilience_Prediction_Atlas_v4.png](https://www.google.com/search?q=results%2F108Ev%2Ffigures%2FFig6_Resilience_Prediction_Atlas_v4.png) | 
| `108F` | [Fig01_108FvB_G_Proteomics_Validation.png](https://www.google.com/search?q=results%2F108F%2Ffigures%2FFig01_108FvB_G_Proteomics_Validation.png) · [Fig02_108FvE_F_Metformin_RCT_Falsification.png](https://www.google.com/search?q=results%2F108F%2Ffigures%2FFig02_108FvE_F_Metformin_RCT_Falsification.png) · [Fig03_108FvM_R_RiboSeq_and_PhysicalFunctionCV.png](https://www.google.com/search?q=results%2F108F%2Ffigures%2FFig03_108FvM_R_RiboSeq_and_PhysicalFunctionCV.png) | 
| `108G` | [Fig1_108G_Proteomics_and_MACA_A08_Resolution.png](https://www.google.com/search?q=results%2F108G%2Ffigures%2FFig1_108G_Proteomics_and_MACA_A08_Resolution.png) · [Fig2_108G_Causal_Genetics_MR_and_Coloc.png](https://www.google.com/search?q=results%2F108G%2Ffigures%2FFig2_108G_Causal_Genetics_MR_and_Coloc.png) · [Fig3_108G_Interventions_NMN_Metformin_RT_CR.png](https://www.google.com/search?q=results%2F108G%2Ffigures%2FFig3_108G_Interventions_NMN_Metformin_RT_CR.png) · [Fig4_108G_Clocks_and_Vertebrate_Conservation.png](https://www.google.com/search?q=results%2F108G%2Ffigures%2FFig4_108G_Clocks_and_Vertebrate_Conservation.png) | 
| `108Hv` | [Fig1_108Hv_Muscle_Proteome_RNA_Concordance.png](https://www.google.com/search?q=results%2F108Hv%2Ffigures%2FFig1_108Hv_Muscle_Proteome_RNA_Concordance.png) · [Fig2_108Hv_Sarcopenia_5Cohort_And_MasterAthletes.png](https://www.google.com/search?q=results%2F108Hv%2Ffigures%2FFig2_108Hv_Sarcopenia_5Cohort_And_MasterAthletes.png) · [Fig3_108Hv_Senescence_TPEOLD_HiC_And_RiboSeq.png](https://www.google.com/search?q=results%2F108Hv%2Ffigures%2FFig3_108Hv_Senescence_TPEOLD_HiC_And_RiboSeq.png) · [Fig4_108Hv_Clocks_Longitudinal_And_MetforminTOST.png](https://www.google.com/search?q=results%2F108Hv%2Ffigures%2FFig4_108Hv_Clocks_Longitudinal_And_MetforminTOST.png) · [Fig5_108Hv_SingleCell_CrossSpecies_And_OpenTargets.png](https://www.google.com/search?q=results%2F108Hv%2Ffigures%2FFig5_108Hv_SingleCell_CrossSpecies_And_OpenTargets.png) · [Fig6_108Hv_Programme_EC2026_118Study_Atlas.png](https://www.google.com/search?q=results%2F108Hv%2Ffigures%2FFig6_108Hv_Programme_EC2026_118Study_Atlas.png) | 
| `109A` | [fig01_109AvA_mc38_provenance_census.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig01_109AvA_mc38_provenance_census.png) · [fig02_109AvBC_mc38_tme_effects.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig02_109AvBC_mc38_tme_effects.png) · [fig03_109AvDE_amphibian_brca1_bard1.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig03_109AvDE_amphibian_brca1_bard1.png) · [fig04_109AvF_brca1_dependencies.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig04_109AvF_brca1_dependencies.png) · [fig05_109AvG_hrd_genomic_memory.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig05_109AvG_hrd_genomic_memory.png) · [fig06_109AvH_pole_vs_mmr.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig06_109AvH_pole_vs_mmr.png) · [fig07_109AvN_b2m_discordance.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig07_109AvN_b2m_discordance.png) · [fig08_109AvO_cross_disease_meta.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig08_109AvO_cross_disease_meta.png) · [fig09_109AvT_linc01278_sex_cancer.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig09_109AvT_linc01278_sex_cancer.png) · [fig10_109AvX_programme_evidence_atlas.png](https://www.google.com/search?q=results%2F109A%2Ffigures%2Ffig10_109AvX_programme_evidence_atlas.png) | 
| `crosswalk_entergeno` | [Fig_CW01_Crosswalk_59Study_Algorithm_Matrix.png](https://www.google.com/search?q=results%2Fcrosswalk_entergeno%2Ffigures%2FFig_CW01_Crosswalk_59Study_Algorithm_Matrix.png) · [Fig_CW02_083DvH_CFA_Cholesky_and_LINCS_Backfire.png](https://www.google.com/search?q=results%2Fcrosswalk_entergeno%2Ffigures%2FFig_CW02_083DvH_CFA_Cholesky_and_LINCS_Backfire.png) · [Fig_CW03_ClockTransport_TOST_and_CrossModal.png](https://www.google.com/search?q=results%2Fcrosswalk_entergeno%2Ffigures%2FFig_CW03_ClockTransport_TOST_and_CrossModal.png) · [Fig_CW04_Atlas_v9_EightAxis_and_Suite_Growth.png](https://www.google.com/search?q=results%2Fcrosswalk_entergeno%2Ffigures%2FFig_CW04_Atlas_v9_EightAxis_and_Suite_Growth.png) | 
| `entergeno` | [Fig_EG01_108B_Resilience_Audit_Matrix.png](https://www.google.com/search?q=results%2Fentergeno%2Ffigures%2FFig_EG01_108B_Resilience_Audit_Matrix.png) · [Fig_EG02_SignPath_ComplexGeometry_Quadrant.png](https://www.google.com/search?q=results%2Fentergeno%2Ffigures%2FFig_EG02_SignPath_ComplexGeometry_Quadrant.png) · [Fig_EG03_CrossSuite_Pillar1_Upgrades.png](https://www.google.com/search?q=results%2Fentergeno%2Ffigures%2FFig_EG03_CrossSuite_Pillar1_Upgrades.png) · [Fig_EG04_ReuseBudget_and_Atlas_v8.png](https://www.google.com/search?q=results%2Fentergeno%2Ffigures%2FFig_EG04_ReuseBudget_and_Atlas_v8.png) | 
