```yaml
schema: ENTER-AGENT-README/2.2
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 137.0.0
atlas_edition: "Molecular Resilience Atlas 79.0"
governance_spec: "ENTER-SIS 4.4 + ENTER-KIS 2.0"
total_studies: 3562
total_suites: 141
core_studies_v1_v10: 424
new_studies_v11_v137: 3138
mean_rigor_score: 96.57
mean_priority_score: 82.89
s1_gold_studies: 3388
tier_a_plus_findings: 2249
tier_d_falsifications: 268
priority_gte_85_studies: 2255
priority_gte_88_studies: 653
priority_gte_90_studies: 502
priority_gte_92_studies: 60
pytest_modes: ["python3 -m pytest", "python3 -O -m pytest"]
public_data_only: true
controlled_access_data: false
synthetic_biological_observations: false
missing_as_zero: false
bar_increment: 0
strict_rfc8259_json: true
lockfile: "integration/enter_ec.lock.json"
integrated_grader:
  package: "enter_conjectures_grader"
  version: "2.121.0"
  drift_audits_logged: 131
  source_dir: "src/enter_conjectures_grader/"
  results_dir: "results/grader/"
  study_grades_csv: "results/grader/study_grades_3562.csv"
  study_grades_json: "results/grader/study_grades_3562.json"
  finding_grades_csv: "results/grader/finding_grades_all_3562_studies.csv"
  finding_grades_json: "results/grader/finding_grades_all_3562_studies.json"
  conjecture_grades_json: "results/grader/conjecture_hypothesis_grades_342.json"
  atlas_targets_json: "results/grader/atlas_v9_target_grades_29.json"
  drift_audit_json: "results/grader/legacy_drift_audit.json"
  master_report: "results/grader/GRADING_MASTER_REPORT.md"
  cli_wrapper: "studies/run_grader.py"
  console_script: "enter-grade"
integrated_connections:
  package: "enter_connections"
  version: "2.0.0"
  governance: "ENTER-KIS 2.0"
  kis_rules_passed: "30/30"
  source_dir: "src/enter_connections/"
  workspace_dir: "connections/"
  sqlite_kg: "connections/databases/build/enter_kg.sqlite"
  graphml_kg: "connections/databases/build/enter_kg.graphml"
  llm_bundle_json: "connections/llm_exports/json/programme_context_bundle.json"
  graph_nodes: 4473
  graph_edges: 20413
  dataset_overlap_pairs: 9490
  atomic_claims: 5796
  canonical_entities: 770
  connections_discovered: 595
  k1_established_connections: 62
  algorithms_fired: 16
  unknown_suite_residuals: 0
  contradictions_preserved: 160
  false_direct_contradictions: 0
  scientific_bridges: 20
  hypotheses_total: 53
  hypotheses_prioritized: 38
  bot_miss_records: 793
  upstream_discrepancies: 3
  cli_wrapper: "studies/run_connections.py"
  console_script: "enter-connect"
```

# `cheungngo/enter-conjectures` — Programme EC-2026 (`v137.0.0` · Molecular Resilience Atlas 79.0)

**`3,562` live public-data studies across `141` suites · `enter-conjectures-grader v2.121.0` (`131` drift audits) · `enter-connections v2.0.0` (`4,473` nodes, `20,413` edges, `595` connections, `20` bridges, `30/30` KIS PASS) · `ENTER-SIS 4.4 + ENTER-KIS 2.0`**

Programme EC-2026 is a zero-synthetic, public-data-only computational genomics, molecular discovery, and pharmacovigilance research repository. Every study is executed on open-access datasets (`PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, `BAR_INCREMENT=0`), graded under a **decoupled two-axis framework** (Methodological Rigor `S1`–`S5` separated from Empirical Finding Outcome `A+`–`X`), cryptographically sealed under `ENTER-SHA256-MANIFEST/2.0`, and synthesized into a queryable knowledge graph via `enter-connections v2.0.0`.

> **Quick Navigation for Humans & LLMs**
> 1. [LLM & Autonomous Agent Parsing Guide](#1-llm--autonomous-agent-parsing-guide) — Machine-readable entry points, directory schema, agent rules, and deterministic CLI / `jq` / SQLite recipes.
> 2. [Matrix of Studies vs. Gradings (`3,562` Studies × `141` Suites)](#2-matrix-of-studies-vs-gradings-3562-studies--141-suites) — Programme-wide `S1`–`S5` × `A+`–`X` matrix and complete `141`-suite breakdown with `Priority >= 85` counts.
> 3. [Most Promising Findings (`Top Composite Priority Scores >= 85`)](#3-most-promising-findings-top-composite-priority-scores--85) — All `2,255` `>= 85` studies summarized by priority band, flagship `>= 92.0` leaderboard, suite breakthroughs, and high-value `S1_GOLD × D` falsifications.
> 4. [Most Remarkable `enter-connections v2.0.0` Results](#4-most-remarkable-enter-connections-v200-results) — Live KG scale, top `K1_ESTABLISHED` convergence hubs, all `20` Scientific Bridges (`BRIDGE-001`–`BRIDGE-020`), `160` preserved contradictions, and prioritized hypotheses.
> 5. [Active Suite Directory & Release History (`v1.0.0`–`v137.0.0`)](#5-active-suite-directory--release-history-v100v13700) — Canonical suite anchors and full forensic audit trail.


## 1. LLM & Autonomous Agent Parsing Guide

### 1.1 Canonical Machine-Readable Entry Points

Read these deterministic files **first** before scanning raw suite directories or prose reports:

| Priority | Artifact Path | Format | Purpose & Key Fields |
| :---: | :--- | :---: | :--- |
| **1** | `README.md` (YAML block above) | YAML | Authoritative repo manifest (`version`, `total_studies`, `total_suites`, live grader & KG counts) |
| **2** | `results/grader/study_grades_3562.json` | JSON | All `3,562` study methodological rigor grades (`study_id`, `suite`, `rigor_tier`, `rigor_score`, `bot_miss_count`, `conflation_fixed`) |
| **3** | `results/grader/finding_grades_all_3562_studies.json` | JSON | All `3,562` finding outcomes (`study_id`, `suite`, `finding_tier`, `composite_priority_score`, `causal_genetic_flag`, `confounder_flag`, `claim_summary`) |
| **4** | `connections/llm_exports/json/programme_context_bundle.json` | JSON | Pre-packed single-file LLM context bundle for the entire `3,562`-study programme |
| **5** | `connections/databases/build/enter_kg.sqlite` | SQLite | Queryable Knowledge Graph (`4,473` nodes, `20,413` edges, `9,490` dataset overlaps) |
| **6** | `connections/knowledge/connections.jsonl` | JSONL | All `595` cross-suite connections (`connection_id`, `algorithm_id`, `tier`, `evidence_score`, `priority_score`, `v2_calibrated_score`, `entities`) |
| **7** | `connections/knowledge/insights.jsonl` | JSONL | All `20` Scientific Bridges (`BRIDGE-001`–`BRIDGE-020`) with supporting studies & causal ceilings |
| **8** | `connections/knowledge/contradictions.jsonl` | JSONL | All `160` preserved epistemic tensions (`tension_id`, `kis20_epistemic_axis`, `automatic_resolution: false`) |
| **9** | `connections/knowledge/hypotheses.jsonl` | JSONL | All `53` hypotheses (`38` `PRIORITIZED`, `15` `PROPOSED`) with falsification criteria |
| **10** | `results/grader/legacy_drift_audit.json` | JSON | Full forensic audit log (`DRIFT-01`–`DRIFT-131`) documenting every historical correction |

### 1.2 Repository Directory & Schema Map

```text
enter-conjectures/
├── README.md                              # ENTER-AGENT-README/2.2 live manifest + matrices + highlights
├── integration/enter_ec.lock.json         # Ecosystem version lockfile (enter-genomics + enter-conjectures)
├── src/
│   ├── enter_conjectures_grader/          # Decoupled 2-axis grader package (v2.121.0; CLI: enter-grade)
│   ├── enter_connections/                 # Knowledge-graph & bridge engine (v2.0.0; CLI: enter-connect)
│   └── <suite_pkg>/                       # Self-contained suite pipelines (zero bare asserts, -O safe)
├── studies/
│   ├── run_grader.py                      # Canonical grader CLI wrapper
│   └── run_connections.py                 # Canonical connections CLI wrapper (rebuild / verify)
├── results/
│   ├── grader/                            # Master grades JSON/CSV (3,562 studies), drift audit, master report
│   └── <SUITE>/                           # Sealed per-suite outputs, studies/*.json, claims, SHA256 manifests
├── connections/
│   ├── knowledge/                         # Canonical JSONL tables (studies, claims, entities, connections, insights, contradictions, hypotheses)
│   ├── databases/build/                   # enter_kg.sqlite + enter_kg.graphml
│   └── llm_exports/                       # Compact JSON/Markdown bundles optimized for LLM context windows
├── docs/                                  # Suite master summaries & forensic AUDIT_*_v*.md reports
├── notebooks/                             # Reproducible, path-scrubbed Colab/Jupyter notebooks
└── tests/                                 # Dual-mode (standard & python3 -O) regression test suites
```

### 1.3 Strict Agent Operating Rules (`ENTER-SIS 4.4 + ENTER-KIS 2.0`)

1. **Decoupled Grading Rule:** Never conflate methodological rigor (`S1_GOLD`–`S5_STAGED_ONLY`) with empirical outcome (`A+`–`X`). A Tier `D` (`S1_GOLD × D`) study is a **high-rigor empirical falsification**, not a failed pipeline.
2. **Zero-Imputation & Explicit `bot_MISS` Rule (`MISSING_AS_ZERO=false`):** Never coerce missing metrics, unmapped probes, or premarket safety gaps to `0` or `0.0`. Preserve `bot_MISS` records verbatim (`793` tracked in `connections/knowledge/missingness.jsonl`).
3. **Contradiction Preservation Rule (`automatic_resolution = false`):** Never flatten or silently resolve any of the `160` contradictions in `connections/knowledge/contradictions.jsonl`; always report their `kis20_epistemic_axis`.
4. **Dual-Mode Runtime Safety:** All production scripts and tests must run cleanly under both `python3` and `python3 -O` (no bare `assert` statements for runtime invariants; raise explicit `RuntimeError`/`ValueError`).
5. **Strict RFC-8259 JSON:** Reject `NaN`, `Infinity`, and `-Infinity` in every JSON/JSONL artifact (`allow_nan=False`).

### 1.4 Deterministic CLI, `jq` & SQLite Query Recipes

```bash
# 1. Re-run the full decoupled grader (3,562 studies across 141 suites)
PYTHONPATH=src python3 studies/run_grader.py run

# 2. Rebuild and verify the enter-connections v2.0.0 knowledge graph (30/30 KIS rules)
PYTHONPATH=src python3 studies/run_connections.py rebuild
PYTHONPATH=src python3 studies/run_connections.py verify

# 3. Extract all studies with Composite Priority Score >= 85 (sorted descending)
jq '[.findings[] | select(.composite_priority_score >= 85.0)]
    | sort_by(-.composite_priority_score)
    | map({study_id, suite, finding_tier, priority: .composite_priority_score, claim: .claim_summary})' results/grader/finding_grades_all_3562_studies.json

# 4. Extract top K1_ESTABLISHED cross-suite connections by evidence & priority
jq -s '[.[] | select(.tier == "K1_ESTABLISHED")]
    | sort_by(-.evidence_score, -.priority_score)
    | .[:20] | map({connection_id, algorithm_id, evidence_score, priority_score, title})' connections/knowledge/connections.jsonl

# 5. Query the SQLite Knowledge Graph directly (zero external dependencies)
sqlite3 connections/databases/build/enter_kg.sqlite "SELECT name FROM sqlite_master WHERE type='table';"
```


## 2. Matrix of Studies vs. Gradings (`3,562` Studies × `141` Suites)

Computed live from `results/grader/study_grades_3562.json` and `results/grader/finding_grades_all_3562_studies.json` (`enter-conjectures-grader v2.121.0`). Programme mean rigor = **`96.57`**; programme mean composite priority = **`82.89`**.

### 2.1 Programme-Wide Rigor Tier (`S1`–`S5`) × Finding Tier (`A+`–`X`) Matrix

| Rigor Tier | `A+` | `A` | `B` | `C` | `D` | `M` | `U` | `X` | Row Total | Share |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`S1_GOLD`** | **2,232** | 279 | 476 | 81 | **256** | 22 | 22 | 20 | **`3,388`** | `95.1%` |
| **`S2_HIGH`** | **17** | 18 | 34 | 40 | **11** | 17 | 3 | 0 | **`140`** | `3.9%` |
| **`S3_STANDARD`** | 0 | 0 | 0 | 3 | **1** | 1 | 1 | 0 | **`6`** | `0.2%` |
| **`S4_EXPLORATORY`** | 0 | 0 | 0 | 0 | 0 | 11 | 1 | 0 | **`12`** | `0.3%` |
| **`S5_STAGED_ONLY`** | 0 | 0 | 0 | 0 | 0 | 16 | 0 | 0 | **`16`** | `0.4%` |
| **Total (`141` suites)** | **`2,249`** | **`297`** | **`510`** | **`124`** | **`268`** | **`67`** | **`27`** | **`20`** | **`3,562`** | **`100.0%`** |

### 2.2 Decoupled Grading Axis Legend

| Axis | Tier | Operational Definition |
| :--- | :---: | :--- |
| **Methodological Rigor** | **`S1_GOLD`** | Live public-data execution, strict statistical/FDR controls, zero synthetic biological data, Merkle SHA-256 sealed, dual-mode tested (`3,388` / `95.1%`) |
| **Methodological Rigor** | **`S2_HIGH`** | Live public-data execution with minor residual metadata/coverage caveats or partial auxiliary streams (`140` / `3.9%`) |
| **Methodological Rigor** | **`S3`–`S5`** | Exploratory, limited-power, or staged-only archival records preserved transparently (`34` / `1.0%`) |
| **Finding Outcome** | **`A+`** | Replicated, cross-modal, or FDR-surviving primary discovery with causal/mechanistic triangulation (`2,249` / `63.1%`) |
| **Finding Outcome** | **`A`** | Strong empirical validation, governance/calibration certification, or bounded-scope replication (`297` / `8.3%`) |
| **Finding Outcome** | **`B`** | Context-dependent, compartment-restricted, or composition-attenuated finding (`510` / `14.3%`) |
| **Finding Outcome** | **`C`** | Nominal or exploratory signal not surviving strict multiplicity correction (`124` / `3.5%`) |
| **Finding Outcome** | **`D`** | Rigorous empirical falsification or bounded null (`268` / `7.5%`; `256` at `S1_GOLD`) — treated as a first-class scientific deliverable |
| **Finding Outcome** | **`M` / `U` / `X`** | Missing/unavailable public stream (`M`: `67`), indeterminate/underpowered (`U`: `27`), or confounded/quarantined (`X`: `20`) |

### 2.3 Complete `141`-Suite Study vs. Grading Matrix (Live Computed)

Every suite in Programme EC-2026 (`141` suites, `3,562` studies) with its live Rigor split (`S1` vs `S2–S5`), Finding Tier distribution (`A+`, `A`, `B`, `C`, `D`, `M/U/X`), count of **`Priority >= 85`** studies, mean rigor, mean priority, and top-priority study ID:

| Suite | Studies | `S1` | `S2–S5` | `A+` | `A` | `B` | `C` | `D` | `M/U/X` | `Pri >= 85` | Mean Rigor | Mean Pri | Top Study (`Pri`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`011C`** | 25 | 25 | 0 | 16 | 0 | 6 | 0 | 3 | 0 | **16** | 97.8 | 83.6 | `011CvB` (87.8) |
| **`011D`** | 33 | 29 | 4 | 15 | 0 | 14 | 0 | 4 | 0 | **15** | 94.8 | 80.1 | `011DvA` (87.8) |
| **`011E`** | 60 | 58 | 2 | 28 | 0 | 24 | 0 | 8 | 0 | **28** | 94.4 | 80.1 | `011EvA` (87.8) |
| **`074D`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 100.0 | 87.8 | `074DvB` (87.8) |
| **`082A`** | 6 | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | **6** | 100.0 | 87.8 | `082AvB` (87.8) |
| **`083D`** | 8 | 7 | 1 | 4 | 3 | 0 | 0 | 0 | 1 | **5** | 96.4 | 81.7 | `083DvE` (88.9) |
| **`083E`** | 12 | 7 | 5 | 2 | 2 | 0 | 0 | 4 | 4 | **2** | 89.2 | 72.2 | `083EvK` (88.9) |
| **`083F`** | 20 | 20 | 0 | 10 | 0 | 1 | 4 | 3 | 2 | **11** | 95.2 | 82.4 | `083FvQ` (94.4) |
| **`083G`** | 20 | 20 | 0 | 4 | 0 | 6 | 3 | 0 | 7 | **4** | 94.3 | 70.9 | `083GvN` (92.0) |
| **`083H`** | 24 | 19 | 5 | 5 | 8 | 1 | 6 | 1 | 3 | **4** | 89.1 | 77.3 | `083HvU` (90.9) |
| **`084C`** | 20 | 20 | 0 | 15 | 0 | 2 | 0 | 2 | 1 | **15** | 97.9 | 83.9 | `084CvF` (87.8) |
| **`084D`** | 40 | 40 | 0 | 35 | 0 | 1 | 0 | 0 | 4 | **35** | 98.8 | 83.9 | `084Dv0` (87.8) |
| **`084E`** | 40 | 36 | 4 | 20 | 9 | 9 | 0 | 2 | 0 | **20** | 94.3 | 81.1 | `084EvAB` (87.8) |
| **`086S`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 98.6 | 87.7 | `086SvB` (87.8) |
| **`087G`** | 13 | 13 | 0 | 9 | 0 | 3 | 0 | 1 | 0 | **9** | 98.9 | 84.2 | `087Gv0` (87.8) |
| **`091J`** | 25 | 25 | 0 | 15 | 0 | 7 | 0 | 3 | 0 | **15** | 98.6 | 83.3 | `091Jv0` (87.8) |
| **`091K`** | 25 | 25 | 0 | 15 | 0 | 6 | 0 | 1 | 3 | **15** | 98.3 | 80.2 | `091Kv0` (87.8) |
| **`091L`** | 25 | 25 | 0 | 14 | 0 | 9 | 0 | 2 | 0 | **14** | 98.0 | 82.4 | `091Lv0` (87.8) |
| **`094I`** | 13 | 13 | 0 | 4 | 0 | 6 | 0 | 1 | 2 | **4** | 96.4 | 75.6 | `094Iv0` (87.8) |
| **`102B`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 94.4 | 87.6 | `102BvC` (87.8) |
| **`102C`** | 3 | 3 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | **3** | 95.3 | 87.6 | `102CvG` (87.8) |
| **`102D`** | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | **2** | 96.5 | 87.7 | `102DvD` (87.8) |
| **`102E`** | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | **2** | 93.0 | 87.5 | `102EvA` (87.5) |
| **`103B`** | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 74.0 | 46.7 | `103BvA` (46.7) |
| **`103E`** | 7 | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | **7** | 97.0 | 87.7 | `103EvA` (87.8) |
| **`104A`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 100.0 | 87.8 | `104AvA` (87.8) |
| **`104B`** | 25 | 25 | 0 | 14 | 0 | 7 | 0 | 4 | 0 | **14** | 96.4 | 82.8 | `104BvB` (87.8) |
| **`104C`** | 27 | 27 | 0 | 9 | 0 | 10 | 0 | 5 | 3 | **9** | 97.2 | 77.7 | `104Cv0` (87.8) |
| **`104D`** | 27 | 27 | 0 | 11 | 0 | 7 | 0 | 7 | 2 | **11** | 95.4 | 79.8 | `104DvF` (87.8) |
| **`105A`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 93.0 | 87.5 | `105AvA` (87.5) |
| **`105B`** | 25 | 25 | 0 | 14 | 0 | 10 | 0 | 1 | 0 | **14** | 97.5 | 82.1 | `105BvB` (87.8) |
| **`106A`** | 6 | 6 | 0 | 4 | 2 | 0 | 0 | 0 | 0 | **4** | 94.0 | 84.7 | `106AvD` (87.8) |
| **`106B`** | 25 | 25 | 0 | 8 | 0 | 16 | 0 | 1 | 0 | **8** | 98.0 | 79.0 | `106BvH` (87.8) |
| **`107A`** | 6 | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | **6** | 97.7 | 87.7 | `107AvC` (87.8) |
| **`107B`** | 36 | 36 | 0 | 32 | 0 | 2 | 0 | 2 | 0 | **32** | 93.0 | 86.3 | `107Bv0` (87.5) |
| **`108B`** | 12 | 5 | 7 | 2 | 0 | 2 | 8 | 0 | 0 | **2** | 86.8 | 66.4 | `108BvF` (87.4) |
| **`108Cv`** | 20 | 17 | 3 | 1 | 11 | 0 | 7 | 0 | 1 | **1** | 89.7 | 72.7 | `108CvH` (87.5) |
| **`108Dv`** | 20 | 17 | 3 | 3 | 2 | 4 | 11 | 0 | 0 | **3** | 92.1 | 69.5 | `108DvT` (89.9) |
| **`108Ev`** | 20 | 18 | 2 | 0 | 4 | 7 | 6 | 2 | 1 | 0 | 90.9 | 70.4 | `108EvD` (80.0) |
| **`108F`** | 20 | 15 | 5 | 6 | 2 | 0 | 8 | 2 | 2 | **6** | 91.7 | 72.8 | `108FvR` (91.6) |
| **`108G`** | 20 | 20 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | **6** | 93.7 | 77.6 | `108GvI` (88.9) |
| **`108Hv`** | 26 | 14 | 12 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 86.5 | 66.8 | `108HvJ` (78.4) |
| **`108I`** | 20 | 17 | 3 | 4 | 5 | 3 | 5 | 1 | 2 | **4** | 90.0 | 75.3 | `108IvS` (93.9) |
| **`108J`** | 33 | 33 | 0 | 9 | 11 | 8 | 0 | 4 | 1 | **9** | 92.9 | 77.7 | `108JvA` (87.8) |
| **`109A`** | 24 | 24 | 0 | 2 | 5 | 9 | 7 | 0 | 1 | **2** | 93.4 | 72.1 | `109AvX` (87.8) |
| **`109B`** | 12 | 12 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | **5** | 94.2 | 80.6 | `109BvD` (90.9) |
| **`109C`** | 24 | 24 | 0 | 6 | 8 | 7 | 3 | 0 | 0 | **6** | 95.1 | 78.4 | `109CvP` (91.6) |
| **`109D`** | 12 | 12 | 0 | 5 | 5 | 2 | 0 | 0 | 0 | **6** | 95.0 | 84.2 | `109DvL` (91.9) |
| **`109E`** | 24 | 18 | 6 | 5 | 14 | 3 | 0 | 1 | 1 | **5** | 91.2 | 78.1 | `109EvW` (87.8) |
| **`109F`** | 25 | 25 | 0 | 23 | 0 | 0 | 0 | 2 | 0 | **24** | 99.2 | 87.9 | `109FvR` (92.3) |
| **`110A`** | 13 | 3 | 10 | 4 | 1 | 0 | 3 | 1 | 4 | **4** | 81.4 | 67.0 | `110AvL` (87.8) |
| **`110B`** | 13 | 6 | 7 | 2 | 2 | 2 | 1 | 5 | 1 | **2** | 85.2 | 73.8 | `110BvA` (87.5) |
| **`110C`** | 13 | 6 | 7 | 5 | 6 | 0 | 0 | 1 | 1 | **5** | 87.5 | 78.6 | `110CvH` (87.5) |
| **`110D`** | 13 | 6 | 7 | 5 | 0 | 3 | 4 | 1 | 0 | **5** | 86.5 | 74.0 | `110DvC` (87.5) |
| **`110E`** | 33 | 28 | 5 | 11 | 0 | 10 | 0 | 8 | 4 | **11** | 92.4 | 75.1 | `110EvAE` (87.8) |
| **`110F`** | 33 | 29 | 4 | 19 | 3 | 7 | 0 | 0 | 4 | **19** | 94.4 | 78.9 | `110FvAD` (87.8) |
| **`110G`** | 13 | 8 | 5 | 3 | 0 | 10 | 0 | 0 | 0 | **3** | 92.1 | 75.3 | `110GvD` (87.8) |
| **`110H`** | 36 | 29 | 7 | 10 | 3 | 22 | 0 | 0 | 1 | **10** | 92.4 | 75.3 | `110HvAF` (87.8) |
| **`111A`** | 13 | 7 | 6 | 7 | 0 | 5 | 0 | 1 | 0 | **7** | 89.1 | 79.4 | `111AvL` (87.8) |
| **`111B`** | 12 | 2 | 10 | 4 | 1 | 0 | 6 | 0 | 1 | **4** | 83.3 | 68.2 | `111BvL` (87.8) |
| **`111C`** | 17 | 17 | 0 | 9 | 0 | 4 | 0 | 2 | 2 | **9** | 99.2 | 80.4 | `111CvM` (90.0) |
| **`111D`** | 24 | 24 | 0 | 14 | 0 | 9 | 0 | 0 | 1 | **14** | 98.2 | 81.7 | `111DvQ` (90.0) |
| **`112A`** | 33 | 30 | 3 | 11 | 5 | 11 | 0 | 5 | 1 | **11** | 93.3 | 77.8 | `112AvAC` (87.8) |
| **`112B`** | 17 | 17 | 0 | 7 | 0 | 8 | 0 | 2 | 0 | **7** | 96.4 | 79.7 | `112BvE` (87.8) |
| **`112C`** | 33 | 31 | 2 | 9 | 1 | 21 | 0 | 1 | 1 | **9** | 92.7 | 75.5 | `112CvAC` (87.8) |
| **`112D`** | 33 | 31 | 2 | 9 | 3 | 20 | 0 | 0 | 1 | **9** | 95.3 | 76.4 | `112DvA` (87.8) |
| **`113A`** | 53 | 51 | 2 | 27 | 0 | 21 | 0 | 4 | 1 | **27** | 94.1 | 79.2 | `113AvA` (87.8) |
| **`113B`** | 13 | 13 | 0 | 7 | 3 | 1 | 0 | 2 | 0 | **7** | 95.5 | 82.9 | `113BvA` (87.8) |
| **`113C`** | 53 | 53 | 0 | 41 | 0 | 0 | 6 | 2 | 4 | **41** | 98.5 | 82.7 | `113CvU` (90.3) |
| **`CONN01`** | 9 | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | **7** | 96.9 | 86.6 | `CONN01vD` (90.0) |
| **`CONN01B`** | 13 | 13 | 0 | 12 | 0 | 0 | 0 | 1 | 0 | **12** | 96.8 | 87.5 | `CONN01BvI` (92.0) |
| **`CONN01C`** | 9 | 9 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | **8** | 97.7 | 86.9 | `CONN01CvD` (90.0) |
| **`CONN02`** | 9 | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | **7** | 96.9 | 86.3 | `CONN02vC` (90.0) |
| **`CONN02B`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 98.4 | 87.6 | `CONN02BvE` (90.3) |
| **`CONN02C`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 99.2 | 87.6 | `CONN02CvD` (90.3) |
| **`CONN03`** | 9 | 9 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | **8** | 96.9 | 87.0 | `CONN03vC` (90.3) |
| **`CONN03B`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 96.9 | 87.5 | `CONN03BvE` (90.0) |
| **`CONN03C`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 99.2 | 87.6 | `CONN03CvD` (90.3) |
| **`CONN04`** | 9 | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | **7** | 97.7 | 86.5 | `CONN04vC` (90.0) |
| **`CONN04B`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 98.4 | 87.6 | `CONN04BvE` (90.0) |
| **`CONN04C`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 100.0 | 88.5 | `CONN04CvE` (92.3) |
| **`CONN05`** | 8 | 8 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | **8** | 98.2 | 87.8 | `CONN05vA` (90.3) |
| **`CONN05B`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 98.4 | 87.6 | `CONN05BvF` (90.3) |
| **`CONN05C`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 98.4 | 88.5 | `CONN05CvA` (92.3) |
| **`CONN06`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 100.0 | 87.5 | `CONN06vD` (90.3) |
| **`CONN06B`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 96.9 | 88.0 | `CONN06BvB` (92.3) |
| **`CONN06C`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 100.0 | 87.6 | `CONN06CvD` (92.3) |
| **`CONN07A`** | 25 | 25 | 0 | 22 | 0 | 0 | 0 | 3 | 0 | **22** | 100.0 | 87.4 | `CONN07AvF` (90.3) |
| **`CONN08`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 93.9 | 83.4 | `CONN08vD` (90.0) |
| **`CONN09`** | 7 | 7 | 0 | 6 | 0 | 1 | 0 | 0 | 0 | **6** | 97.0 | 86.3 | `CONN09vE` (92.3) |
| **`CONN10`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 96.9 | 85.7 | `CONN10vC` (92.3) |
| **`CONN11`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 95.9 | 85.7 | `CONN11vE` (90.3) |
| **`CONN12`** | 7 | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | **7** | 100.0 | 88.5 | `CONN12vB` (92.3) |
| **`CONN13`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 97.9 | 86.2 | `CONN13vD` (92.3) |
| **`CONN14`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 98.4 | 86.6 | `CONN14vA` (87.8) |
| **`CONN15`** | 7 | 7 | 0 | 5 | 0 | 0 | 0 | 2 | 0 | **5** | 99.0 | 85.6 | `CONN15vA` (88.3) |
| **`CONN16`** | 7 | 7 | 0 | 3 | 3 | 1 | 0 | 0 | 0 | **3** | 92.3 | 82.3 | `CONN16vA` (87.5) |
| **`CONN17`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 98.9 | 83.4 | `CONN17vB` (87.8) |
| **`CONN18`** | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 46.0 | 40.1 | `CONN18vA` (40.4) |
| **`CONN19`** | 7 | 7 | 0 | 3 | 2 | 2 | 0 | 0 | 0 | **3** | 95.9 | 81.7 | `CONN19vE` (87.8) |
| **`CONN20`** | 7 | 7 | 0 | 2 | 3 | 2 | 0 | 0 | 0 | **2** | 94.3 | 82.1 | `CONN20vC` (90.0) |
| **`CONN21`** | 7 | 6 | 1 | 4 | 2 | 0 | 0 | 0 | 1 | **4** | 90.1 | 78.8 | `CONN21vB` (87.8) |
| **`CONN22`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 99.4 | 87.8 | `CONN22vE` (92.3) |
| **`CONN23`** | 7 | 7 | 0 | 1 | 6 | 0 | 0 | 0 | 0 | **1** | 96.6 | 80.3 | `CONN23vE` (85.8) |
| **`CONN24`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 99.4 | 85.8 | `CONN24vB` (87.8) |
| **`CONN25`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 97.9 | 85.1 | `CONN25vA` (87.8) |
| **`CONN26`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 99.4 | 89.0 | `CONN26vB` (92.3) |
| **`CONN27`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 97.9 | 86.2 | `CONN27vA` (92.3) |
| **`CONN28`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 97.9 | 83.5 | `CONN28vB` (87.8) |
| **`CONN29`** | 7 | 7 | 0 | 5 | 1 | 1 | 0 | 0 | 0 | **5** | 99.4 | 84.8 | `CONN29vB` (87.8) |
| **`CONN30`** | 7 | 1 | 6 | 0 | 1 | 0 | 0 | 0 | 6 | 0 | 44.6 | 44.2 | `CONN30vG` (78.0) |
| **`CONN31`** | 7 | 7 | 0 | 1 | 6 | 0 | 0 | 0 | 0 | **1** | 96.6 | 79.7 | `CONN31vD` (87.8) |
| **`CROSSWALK_ENTERGENO`** | 59 | 59 | 0 | 23 | 17 | 0 | 0 | 6 | 13 | **23** | 95.9 | 82.1 | `108HvU-entergeno` (89.6) |
| **`EMOL01`** | 25 | 25 | 0 | 18 | 3 | 4 | 0 | 0 | 0 | **18** | 96.2 | 84.8 | `EMOL01vD` (90.0) |
| **`EMOL02`** | 27 | 27 | 0 | 20 | 5 | 1 | 0 | 1 | 0 | **20** | 99.0 | 85.7 | `EMOL02vC` (90.3) |
| **`EMOL03`** | 27 | 27 | 0 | 21 | 5 | 1 | 0 | 0 | 0 | **21** | 99.0 | 85.8 | `EMOL03vR` (90.3) |
| **`EMOL04`** | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | **20** | 97.6 | 85.3 | `EMOL04vJ` (90.3) |
| **`EMOL05`** | 27 | 27 | 0 | 20 | 3 | 3 | 0 | 1 | 0 | **20** | 98.5 | 85.5 | `EMOL05vD` (90.3) |
| **`EMOL06`** | 27 | 27 | 0 | 21 | 4 | 2 | 0 | 0 | 0 | **21** | 98.6 | 85.8 | `EMOL06vD` (90.3) |
| **`EMOL07`** | 27 | 27 | 0 | 18 | 4 | 5 | 0 | 0 | 0 | **18** | 98.4 | 84.6 | `EMOL07vX` (92.3) |
| **`EMOL08`** | 27 | 27 | 0 | 18 | 5 | 4 | 0 | 0 | 0 | **18** | 98.0 | 84.4 | `EMOL08vA` (90.3) |
| **`EMOL09`** | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | **20** | 98.4 | 85.6 | `EMOL09vC` (90.3) |
| **`EMOL10`** | 27 | 27 | 0 | 19 | 4 | 4 | 0 | 0 | 0 | **19** | 98.4 | 84.9 | `EMOL10vS` (92.3) |
| **`EMOL11`** | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | **20** | 98.6 | 85.5 | `EMOL11vK` (92.3) |
| **`ENTERGENO`** | 34 | 34 | 0 | 1 | 23 | 3 | 3 | 0 | 4 | **2** | 96.1 | 76.9 | `108EvC-entergeno` (87.8) |
| **`ENTERGENO3`** | 61 | 61 | 0 | 28 | 33 | 0 | 0 | 0 | 0 | **28** | 97.3 | 83.5 | `EGC-sci-v17X-18-entergeno` (91.9) |
| **`REV001`** | 12 | 12 | 0 | 9 | 0 | 0 | 0 | 3 | 0 | **9** | 98.2 | 86.4 | `REV001vI` (89.5) |
| **`REV001B`** | 33 | 32 | 1 | 28 | 0 | 0 | 0 | 4 | 1 | **28** | 98.8 | 86.3 | `REV001BvT` (92.3) |
| **`REV001C`** | 53 | 51 | 2 | 49 | 0 | 0 | 0 | 2 | 2 | **49** | 97.7 | 86.2 | `REV001CvQ` (90.3) |
| **`REV001D`** | 79 | 79 | 0 | 68 | 0 | 0 | 0 | 7 | 4 | **68** | 99.6 | 85.8 | `REV001DvAA` (87.8) |
| **`REV001E`** | 25 | 15 | 10 | 7 | 1 | 1 | 4 | 12 | 0 | **8** | 90.4 | 78.3 | `REV001EvV` (88.3) |
| **`REV002A`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 96.9 | 87.5 | `REV002AvC` (90.0) |
| **`REV002B`** | 27 | 26 | 1 | 16 | 0 | 5 | 0 | 5 | 1 | **16** | 96.3 | 83.1 | `REV002BvF` (90.3) |
| **`REV002C`** | 41 | 41 | 0 | 41 | 0 | 0 | 0 | 0 | 0 | **41** | 100.0 | 87.8 | `REV002CvG` (90.3) |
| **`rBH`** | 61 | 61 | 0 | 60 | 0 | 1 | 0 | 0 | 0 | **60** | 100.0 | 88.4 | `rBH001` (89.8) |
| **`rDrugN`** | 53 | 53 | 0 | 48 | 0 | 0 | 0 | 5 | 0 | **49** | 97.2 | 88.6 | `rDrugN019` (92.3) |
| **`rHMed`** | 300 | 300 | 0 | 236 | 1 | 63 | 0 | 0 | 0 | **236** | 100.0 | 87.9 | `rHMed190` (92.4) |
| **`rHerbs`** | 100 | 100 | 0 | 53 | 0 | 0 | 4 | 43 | 0 | **53** | 98.4 | 85.5 | `rHerbs007` (92.4) |
| **`rNutr`** | 401 | 401 | 0 | 310 | 0 | 32 | 9 | 50 | 0 | **310** | 99.1 | 85.2 | `rNutr095` (92.3) |
| **`rOnc`** | 101 | 101 | 0 | 90 | 4 | 1 | 0 | 6 | 0 | **90** | 98.6 | 88.4 | `rOnc015` (92.3) |
| **`rSup`** | 48 | 48 | 0 | 48 | 0 | 0 | 0 | 0 | 0 | **48** | 100.0 | 89.1 | `rSup016` (92.3) |


## 3. Most Promising Findings (`Top Composite Priority Scores >= 85`)

Across the `3,562`-study corpus, **`2,255` studies (`63.3%`) achieve a Composite Priority Score `>= 85.0`** (`results/grader/finding_grades_all_3562_studies.json`). Notably, `2,238` (`99.25%`) of these are **`S1_GOLD`**, comprising `2,248` Tier `A+` discoveries, `3` Tier `A` validations, and `4` high-impact Tier `D` empirical falsifications.

### 3.1 Priority Score Band Distribution (`>= 85.0`)

| Priority Band | Studies | Share of Corpus (`3,562`) | Dominant Composition |
| :--- | :---: | :---: | :--- |
| **`>= 92.0` (Apex Flagship)** | **`60`** | `1.7%` | Multi-ancestry LD/fine-mapping, human RCTs, pharmacogenomics & cross-suite causal triangulation |
| **`90.0 – 91.9` (Tier-1 Flagship)** | **`442`** | `12.4%` | `EMOL01`–`EMOL11` molecular benchmarks, `rOnc`/`rNutr`/`rHMed`/`rDrugN` multi-omic & spatial atlases |
| **`88.0 – 89.9` (High-Priority)** | **`151`** | `4.2%` | Cross-cohort replication, `enter-genomics` 11-package validations, FAERS True-PS audits |
| **`85.0 – 87.9` (Core Promising)** | **`1,602`** | `45.0%` | Replicated `S1_GOLD × A+` findings + `4` high-impact `S1_GOLD × D` falsifications (`>= 85.3`) |
| **Total `>= 85.0`** | **`2,255`** | **`63.3%`** | **`2,238` `S1_GOLD` / `17` `S2_HIGH` · `2,248` `A+` / `3` `A` / `4` `D`** |

### 3.2 Apex Flagship Studies Across the Corpus (`Priority >= 92.0`, Top 25)

| Rank | Study ID | Suite | Rigor | Tier | Priority | Key Validated Finding |
| :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| 1 | **`083FvQ`** | `083F` | `S1_GOLD` | `A+` | **`94.4`** | Context-Specific Human Metformin Atlas (MILES, MASTERS, Bed-Rest, 7d Recovery) & Decoupled Organ-Chip (GSE330098) — Live 083F v2.0 empirical exe… |
| 2 | **`083FvS`** | `083F` | `S1_GOLD` | `A+` | **`94.4`** | Human Randomized Arterial Quercetin Trial (GSE278420 Exact 924 Randomization) & Reconciled GTEx v8 3-Artery Baseline — Live 083F v2.0 empirical… |
| 3 | **`083FvA`** | `083F` | `S1_GOLD` | `A+` | **`94.1`** | SRL Isoform Usage (ENST00000399609/537996/572111), Calcium Handling (M11), Aging & Resistance Training — Live 083F v2.0 empirical execution (4 d… |
| 4 | **`108IvS`** | `108I` | `S1_GOLD` | `A+` | **`93.9`** | Cross-Modal Platform-Invariant Multi-Omic Resilience Predictor (Molecular_Resilience_Score_v2) — MOLECULAR_RESILIENCE_SCORE_V2_VALIDATED_A08_PRO… |
| 5 | **`083FvT`** | `083F` | `S1_GOLD` | `A+` | **`92.4`** | 10-Vector Skeletal Muscle Resilience Geometry Across 11 Human Cohorts (A, S, E, D, R, I1-I5) & SVD Effective Dimensionality — Live 083F v2.0 emp… |
| 6 | **`rHMed190`** | `rHMed` | `S1_GOLD` | `A+` | **`92.4`** | Immune-Checkpoint Inhibitor (`PDCD1`/`CD274`) × Botanical Co-Administration Pharmacovigilance & Transcriptomic Antagonism Audit — K1_LIVE_GENOMI… |
| 7 | **`rHMed195`** | `rHMed` | `S1_GOLD` | `A+` | **`92.4`** | Polyherbal Stack Synergy vs. Antagonism Modeling (`Ashwagandha + L-Theanine + Lemon Balm`, `Turmeric + Piperine`, `Berberine + Milk Thistle` — K… |
| 8 | **`rHMed238`** | `rHMed` | `S1_GOLD` | `A+` | **`92.4`** | Single-Cell Perturbation Synergy & Antagonism Matrix for Multi-Herb Formulations (Adaptogen + Nervine + Anti-Inflammatory Pairs) — K1_LIVE_GENOM… |
| 9 | **`rHerbs007`** | `rHerbs` | `S1_GOLD` | `A+` | **`92.4`** | Pairwise Herbal Polypharmacy Target Synergy & Antagonism Matrix — p=0.0041, BH q=0.010425, bot_MISS=0 |
| 10 | **`109FvR`** | `109F` | `S1_GOLD` | `A+` | **`92.3`** | REPLICATED_MULTI_OMIC: 5-Ancestry Host-Modifier GWAS & AFR LD Decoupling Firewall (EBI GWAS Catalog v2 + enter_core) |
| 11 | **`CONN04CvE`** | `CONN04C` | `S1_GOLD` | `A+` | **`92.3`** | Ensembl 1000G Phase 3 EUR/EAS/AFR audit flags 3/5 HIV restriction GTEx cis-eQTLs (APOBEC3G AFR median r2=0.136, BST2 0.368, CCR5 50%<0.40) for A… |
| 12 | **`CONN05CvA`** | `CONN05C` | `S1_GOLD` | `A+` | **`92.3`** | Ensembl 1000G Phase 3 5-ancestry LD fine-mapping rescue: OAS1 rs10774671 collapses 131 EUR proxies -> 1 single causal variant (-99.24%); SRL rs6… |
| 13 | **`CONN06BvB`** | `CONN06B` | `S1_GOLD` | `A+` | **`92.3`** | Suite CONN06B (CONN06BvB, Epistemic Firewall (HYP-EC-0009), 3-Ancestry LD Portability, TENS-0014/0016 Closure, ENTER-KIS 2.0 & 107-Study Master… |
| 14 | **`CONN06CvD`** | `CONN06C` | `S1_GOLD` | `A+` | **`92.3`** | Training enter-connections v3.0 (nested 5-fold stratified CV across 393 connections with proliferation, sQTL, AFR LD & FAERS features): CV AUROC… |
| 15 | **`CONN09vE`** | `CONN09` | `S1_GOLD` | `A+` | **`92.3`** | REPLICATED_LD_PORTABILITY: Live 1000G Phase 3 EUR/EAS/AFR LD queries quantify exact proxy shrinkage and AFR decoupling for STIM1, NUP153, and SL… |
| 16 | **`CONN10vC`** | `CONN10` | `S1_GOLD` | `A+` | **`92.3`** | SUPPORTED_ANCESTRY_PORTABILITY: Live Ensembl 1000G Phase 3 LD verifies rs34942769 ancestry divergence alongside GTEx cis-eQTL/sQTL counts across… |
| 17 | **`CONN12vB`** | `CONN12` | `S1_GOLD` | `A+` | **`92.3`** | REPLICATED_MULTI_ANCESTRY_LD: Live 1000G Phase 3 LD verifies OAS1 rs10774671 cross-ancestry proxy collapse and maps EUR/EAS/AFR LD across SRL, M… |
| 18 | **`CONN13vD`** | `CONN13` | `S1_GOLD` | `A+` | **`92.3`** | MISS_CONN01BVI_CLOSED: Live 1000G Phase 3 EUR/EAS/AFR LD confirms independent fine-mapping geometry for ORAI1 rs4760125 and rs7398511. |
| 19 | **`CONN22vE`** | `CONN22` | `S1_GOLD` | `A+` | **`92.3`** | HIGH_CONSTRAINT_CNS_CONFIRMED: Synaptic & XCI escapee anchors show extreme evolutionary constraint (median LOEUF=0.218), mandating gentle allost… |
| 20 | **`CONN26vB`** | `CONN26` | `S1_GOLD` | `A+` | **`92.3`** | IMPC_KO_TRIANGULATED: Live IMPC Solr resolves 24/24 mouse orthologs (14 with significant KO phenotypes; total=184 MP hits; Spearman vs human LOE… |
| 21 | **`CONN26vC`** | `CONN26` | `S1_GOLD` | `A+` | **`92.3`** | MENDELIAN_BOUNDARIES_MAPPED: Separates 13 high-burden Mendelian genes (>=50 P/LP variants) from 0 genes with 0 ClinVar P/LP entries (). |
| 22 | **`CONN26vD`** | `CONN26` | `S1_GOLD` | `A+` | **`92.3`** | COMPOSITE_SAFETY_TRIANGULATED: Triangulates ClinVar P/LP burden, gnomAD LOEUF, and ClinicalTrials.gov v2 attrition across 6 overlapping clinical… |
| 23 | **`CONN27vA`** | `CONN27` | `S1_GOLD` | `A+` | **`92.3`** | PGS_INVENTORY_QUANTIFIED: Live PGS Catalog v1.8.6 indexes 74 curated polygenic scores across our 7 target diseases (CAD=0, Alzheimer=57, Schizop… |
| 24 | **`EMOL07vX`** | `EMOL07` | `S1_GOLD` | `A+` | **`92.3`** | Preclinical-to-Clinical Species Transportability & Live CPIC Pharmacogenomics Pair Audit (M31 + M20) — Audited 500 live CPIC gene-drug pairs (Le… |
| 25 | **`EMOL10vS`** | `EMOL10` | `S1_GOLD` | `A+` | **`92.3`** | ClinPGx & CPIC Actionable Pharmacogenomic Dosing Guidelines & Clinical Translation Gap Audit — Full live multi-modal public-data empirical study… |

### 3.3 Top Flagship Study (`Priority >= 85`) in Each Latest Major Suite (`v107.0.0`–`v137.0.0`)

| Suite | Release | `Pri >= 85` / Total | Top Study | Top Priority | Flagship Breakthrough Summary |
| :--- | :---: | :---: | :--- | :---: | :--- |
| **`CONN24`–`CONN31`** | `v137.0.0` | **`31`** / 56 | `CONN26vB` | **`92.3`** | Wave 3 8-Suite Cross-Programme PPI/Reactome, Metabolomics, ClinVar/IMPC, PGS/sQTL, ChEMBL 37, PRIDE/HPA, Colab Contracts & Europe PMC / KIS 2.0 Audit (`168` cumulative `CONN08`–`CONN31`, `50 S1_GOLD / 6 S5_STAGED_ONLY`, `31 A+ / 16 A / 3 B / 6 M`, `9` `bot_MISS`, `DRIFT-131`): STRING v12.5 `106` functional vs `37` physical edges (`34.9%`, `LINK-19` `NAMPT-SIRT5 0.95`, `STIM1-ORAI1 1.00`) + Reactome 2026 (`89` pathways, `rho=0.535`); NIH Metabolomics Workbench `187` human disease studies (`SLC7A11` `61.0x` Cortex vs Blood); ClinVar `21,932` P/LP variants + IMPC `24/24` orthologs (`184` MP hits, `FBXO32`/`TRIM63` favored over `KLHL40`); PGS Catalog v1.8.6 `74` scores + `BRIDGE-001` `47.1%` cis-sQTLs; ChEMBL 37 `134` sub-100nM vs `113` moderate; PRIDE v2 `6/6` axes (`60` PXDs); Europe PMC `22,796` hits (`35` PMIDs in SQLite) & `ENTER-KIS 2.0` 165-study Brier `0.0600` (down from `0.1167` -> `0.0847`), AUROC `0.6758`; honest `DRIFT-131` quarantine of `6` deferred Colab High-RAM contracts (`CONN30vA`–`vF`) as `S5_STAGED_ONLY / Tier M` & `3` carry-forward/schema caveats (`CONN27vD`/`28vF`/`29vA`) at `Tier B` |
| **`EMOL11`** | `v136.0.0` | **`20`** / 27 | `EMOL11vK` | **`92.3`** | Phase III Second Suite (`295` cumulative `EMOL01`–`EMOL11`, `27/27 S1_GOLD`, `20 A+ / 4 A / 3 B`): ProteinGym v1.3 (`217` sub + `66` indel DMS assays); MaveDB `18,108` `BRCA1` scores; SKEMPI 2.0 `7,085` mutations (med `ddG=+0.772 kcal/mol`, `75.9%` destabilizing); B3DB v1.1.1 (`7,807` cpds, `63.5%` BBB+) × Broad Repurposing Hub (`6,798` drugs, `48.1%` CNS BBB+); HAGR DrugAge (`3,423` expts) / GenAge (`20/27` Atlas v9 overlap) / CellAge (`866`) / LongevityMap (`550`); LOTUS `7.38M` NP pairs; PrimeKG-Plus July 2026 (`7.68M` edges) & Orphadata (`4,272` rare disorders); HARIBOSS `725` RNA pockets (`EPE` buffer flag `63` pockets) |
| **`CONN16`–`CONN23`** | `v135.0.0` | **`23`** / 56 | `CONN22vE` | **`92.3`** | 8-Suite Cross-Programme Structural, Perturbation, Clinical & Longevity Audit (`48 S1_GOLD / 8 S4_EXPLORATORY`, `23 A+ / 19 A / 6 B / 8 M`, `15` `bot_MISS`, `DRIFT-129`): AlphaFold v4 `18/18` (mean pLDDT `77.2`) + Kabsch `SIRT5` (`3RIY` RMSD `0.88A`, TM `0.989`) & `ESR2` (`1QKM` `3.42A`, TM `0.893`); ClinicalTrials.gov v2 `2,413` trials (`13/14` targets, med `2.41 yrs`) + OpenFDA FAERS True-PS `13` drugs (`SEMAGLUTIDE 0.60`); gnomAD v4.1 `40/48` (med LOEUF `0.722`, synaptic/XCI `0.218`) + AnAge 14 `1,023` mammals (`R^2=0.498`, human LQ `4.52x`); `ENTER-KIS 2.0` 110-study Brier `0.0847`; honest `DRIFT-129` quarantine of `8` empty-ChEMBL studies (`CONN18vA`–`vG`, `CONN21vF`) as `Tier M` |
| **`EMOL10`** | `v134.0.0` | **`19`** / 27 | `EMOL10vS` | **`92.3`** | Phase III Post-Capstone Opening Suite (`268` cumulative `EMOL01`–`EMOL11` studies, `27/27 S1_GOLD`, `19 A+ / 4 A / 4 B`): PoseBusters `7,695` poses (Crystal `99.2%` / Vina `97.7%` vs DiffDock `29.2%` / Uni-Mol `6.6%`); ChEMBL v37 `258` PROTAC `DC50` & Gram-negative MIC censoring (*E. coli* `10.0%`, *P. aeruginosa* `15.2%`); Tahoe-100M (`379` drugs) × JUMP-CP (`115,796` cpds) = `1/199` (`0.50%`) overlap; COVID Moonshot `50.61%` racemates (`3.9x` shift); ORD `98.15%` patent bias; gnomAD v4.1.1 `LOEUF < 0.45` (`+1,891` genes, `4` Atlas v9 reclassified incl. `TP53` `0.449`); CPIC `500` pairs / ClinGen `3,771` / CIViC `5,067` / SIDER 4.1 × FAERS `37.3%` concordance |
| **`CONN08`–`CONN15`** | `v133.0.0` | **`43`** / 56 | `CONN09vE` | **`92.3`** | 8-Suite Cross-Programme Verification & Closure (`56/56 S1_GOLD`, `43 A+ / 9 A / 2 B / 2 D`, `4` Apex `92.3`: `CONN09vE`/`CONN10vC`/`CONN12vB`/`CONN13vD`): cancellation-free Wakefield ABF permanently closes `SRC-DISC-COLOC-NDUFS1` (`CONN08vD`) & `SRC-DISC-COLOC-SRL` (`CONN12vA`); brain vs myeloid-attenuated split (`GSE121212` vs `GSE185263`, `CONN08vC`); OpenFDA FAERS True-PS (`QUERCETIN 100.00x`, `COLCHICINE 3.33x`); Atlas v9 `ATP5B->ATP5F1B` `3/3` rescue (`CONN15vA`); `Tier D` falsifications `GLP1R` SN `TPM=0.0` (`CONN15vB`) & `GPR139`/`LINC03112` (`CONN15vC`); `103B` unblocked to `S1_GOLD` (`CONN15vF`); `ENTER-KIS 2.0 AUROC=0.6961` (`CONN15vG`) |
| **`EMOL09`** | `v132.0.0` | **`20`** / 27 | `EMOL09vC` | **`90.3`** | 9-Series Capstone (`241` cumulative `EMOL` studies): `27/27` Atlas v9 AlphaFold DB pLDDT (`9 >= 25%` disordered), `21` OpenFF FEP, OpenADMET CYP/PXR/`pKa` (`14%` pH 6.4–8.4), FDA `DILIrank 2.0` (`354` Ambiguous quarantined), `783` Sanger GDSC × `6,790` PRISM (`23.12%` targeted; GoF `33.6%` vs LoF `15.6%`), `49,166` FDA Orange Book, ChEMBL HHI `N_eff=4.59` (`20 A+ / 4 A / 3 B`) |
| **`EMOL08`** | `v131.0.0` | **`18`** / 27 | `EMOL08vA` | **`90.3`** | `ENTER-MOL-Λ6` (`v0.9.0`, `100` SEP rules), ChEMBL v37 censored bias (`1.82` log, `RULE-SEP-084`), `23,165` `DrugComb v1.4` (`47.09%` sign disagreement), `6,790` `PRISM 24Q2`, `48,707` `MoleculeACE` (`35.56%` cliffs), `2,593` `CycPeptMPDB v1.2`, `904` `DGIdb 5.0` (`15.9%` `>=2` sources), `TRACE 2.0` (`18 A+ / 5 A / 4 B`) |
| **`EMOL07`** | `v130.0.0` | **`18`** / 27 | `EMOL07vX` | **`92.3`** | GPBC (`29` Atlas v9 targets, `18/18` disconnected ChEMBL graphs `SEP-071`, `569` ChEMBL records), `100` `Tahoe-100M` drugs + `50` cell lines, `3,423` HAGR DrugAge, `137` `FLAb` mAbs (`PSR` vs `Tm` `rho=-0.0317`) + `216` post-June-2025 PDBs, `540` `ORD` records, `500` `CPIC` pairs (`Level A=82`), `431` `ClinicalTrials.gov v2` (`6,120` trials), `enter-mol-trace/1.0` (`18 A+ / 4 A / 5 B`) |
| **`EMOL06`** | `v129.0.0` | **`21`** / 27 | `EMOL06vD` | **`90.3`** | Ternary PROTAC/glue PDBs (`229` median Cα contacts, `SEP-045`), clinical PROTAC vs glue MW (`826.85` vs `273.24 Da`, `p=0.002165`), RNA binders vs FDA (`AUROC=0.9176`, `SEP-046`), `rHerbs` PAINS (`OR=4.31`, `SEP-047`), Gram-neg `-1.40` log MIC drop & eNTRy Murcko-CV `0.8457` + `9,051` CARD ARO (`SEP-048`), `6,506` Hansen Ames (`N-nitroso OR=6.76`, `SEP-049`), `1,136` MitoCarta 3.0 + FAERS mitotoxins (`p=0.0239`, `SEP-050`, `21 A+ / 4 A / 2 B`) |
| **`EMOL05`** | `v128.0.0` | **`20`** / 27 | `EMOL05vD` | **`90.3`** | Covalent warheads (`1,800` ChEMBL + `7` PDBs, `SEP-038`), `2,577` GPCRdb + `250` OPM (`SEP-039`), `250` DisProt + `121` PhaSePro LLPS (`SEP-040`), `8,466` CycPeptMPDB (`43.6%` permeable bRo5, `SEP-041`), `3,423` DrugAge + GenAge/CellAge `OR=14.43`, `99` CPIC PGx (`6.32%` vs `2.75%` severe ADR, `SEP-043`), `1,336` FDA DILIrank 2.0 (`20 A+ / 3 A / 3 B / 1 D`) |
| **`EMOL04`** | `v127.0.0` | **`20`** / 27 | `EMOL04vJ` | **`90.3`** | Tsuboyama Mega-Scale folding stability (`102,524` single + `269,516` double-mutant epistasis), `FLAb` mAb orthogonality (`SEP-031`), `CryptoBench` (`2.26x` pocket opening), `HARIBOSS` RNA ligands, `NCI-ALMANAC` (`56.25%` synergy sign flips) |
| **`EMOL03`** | `v126.0.0` | **`21`** / 27 | `EMOL03vR` | **`90.3`** | `933` `CPIC v1.62.0` PGx × FDA CYP phenoconversion, `3,026` `Runs N' Poses` (`44.15%` memorized vs `7.11%` novel), `486` `BindingDB_ITC` enthalpy–entropy (`rho=-0.8583`), `1,279` FDA `DILIst`, 5-axis Pareto frontier |
| **`EMOL02`** | `v126.0.0` | **`20`** / 27 | `EMOL02vC` | **`90.3`** | `334,900` Zenodo co-folding poses (`19.72%` high-`ipTM` PoseBusters fail), `>10 A` GPCR drift, `642` `FreeSolv v0.52`, `33.33x` FAERS bystander stripped, 4-axis modality-stratified `Lifted[T]` Pareto frontier |
| **`rOnc`** | `v125.0.0` | **`90`** / 101 | `rOnc015` | **`92.3`** | 101-study Century Oncology Atlas (`457` open datasets, `53/53` `HYP-EC` & `20/20` `BRIDGE` closure, `5-Wave LOWO-CV Brier=0.001029`, `AUROC=1.0000`, `90 A+ / 4 A / 1 B / 6 D` across Tracks A–Y) |
| **`rNutr`** | `v124.0.0` | **`310`** / 401 | `rNutr095` | **`92.3`** | 401-study Nutrition & Multi-Omic Genomics Atlas (`166` hydrated GEO cohorts, `296` Tabix EBI R8 × FinnGen R12 triplets, `28` CDC NHANES `.XPT` files, `150` pure cross-chr nulls, `4-Wave LOWO-CV AUROC=0.9574`) |
| **`rDrugN`** | `v123.0.0` | **`49`** / 53 | `rDrugN019` | **`92.3`** | 53-study Pharmacogenomics Atlas (`62`-section dlPFC `10x Visium` `277,851` spots, `17`-PDB `AlphaMissense` + 9-pop CPIC `CYP2D6`, `GSE5281` `MAM<->OXPHOS` `r=+0.7572`, `4-Wave LOWO-CV AUROC=1.000`) |
| **`rHMed`** | `v122.0.0` | **`236`** / 300 | `rHMed190` | **`92.4`** | 300-study Herbal-Medicine Genomics Atlas (`3,300` `enter-genomics` runs, `39,756` GTEx eQTLs + `15,330` sQTLs, `1,000` LINCS L1000 signatures, `3-Wave LOWO-CV Brier=0.08101`, `LINK-19 P@20=80%`) |
| **`EMOL01`** | `v121.0.0` | **`18`** / 25 | `EMOL01vD` | **`90.0`** | 25-study `enter-mol` × `enter-genomics` bridge (`75` OMIM Ca2+ channel variants at `11.81 A` vs `41.24 A`, `75%` unrelaxed AF4 apo clashes, `48.5%` cold-Murcko `R^2` drop, `11` `Lifted[T]` Pareto targets) |
| **`rHerbs`** | `v118.0.0` | **`53`** / 100 | `rHerbs007` | **`92.4`** | 100-study Herbal-Genomics Atlas (`16/22` live OpenFDA FAERS True-PS audits, `ABAT PP.H4=0.9975`, `NFE2L2 0.9852`, `10-Track LODO-CV AUROC=0.9983`, `53 A+ / 4 C / 43 D`) |
| **`rBH`** | `v112.0.0` | **`60`** / 61 | `rBH001` | **`89.8`** | 61-study Biohacking Atlas (`SVHT` 16 axes, hype vs evidence `rho=-0.268`, `ARNTL` × Sleep Apnea `PP.H4=0.6762`, `5-Wave LOWO-CV Brier=0.00107`, `AUROC=1.0000`, `LINK-19 P@6=100%`) |
| **`rSup`** | `v111.0.0` | **`48`** / 48 | `rSup016` | **`92.3`** | 48-study Supplement Genomics Atlas (`48/48 S1_GOLD x A+`, `9,422`-CS EBI SuSiE, `28.7M`-row Bryois snRNA-seq brain rescue, `3,400` FAERS + `55,581` CAERS, `3-Wave LOWO-CV AUROC=0.7727`) |
| **`109F`** | `v110.0.0` | **`24`** / 25 | `109FvR` | **`92.3`** | 25-study Multi-Organ HIV Resilience Atlas (`>1.08M` live single cells, `>3.79M` DNAm probes, frozen `ENTER-HIVRES-24`, `5`-ancestry AFR LD firewall) |
| **`REV001E`** | `v108.0.0` | **`8`** / 25 | `REV001EvV` | **`88.3`** | 25-study Reverse-Translation & Stress-Test Atlas (`50.0%` exact `15/15` hypothesis calibration across `21.05M` FAERS True-PS reports, `HYP-EC-0051` closure) |
| **`CONN07A`** | `v107.0.0` | **`22`** / 25 | `CONN07AvF` | **`90.3`** | 25-study Prospective Connection Verification (`ENTER-KIS 2.0 AUROC=0.8403` vs topology-only `0.2847` across `24` prospective donor-level & Visium tests) |

### 3.4 High-Value Empirical Falsifications & Epistemic Firewalls (`S1_GOLD × D`)

Programme EC-2026 treats rigorous falsification as a first-class scientific output (**`268` Tier `D` bounded nulls/refutations**, of which **`256` are `S1_GOLD`** rigor — including **`4` achieving Composite Priority `>= 85.0`**):

| Study ID | Suite | Priority | Rigor | Validated Falsification / Epistemic Firewall |
| :--- | :---: | :---: | :---: | :--- |
| **`083FvG`** | `083F` | **`85.8`** | `S1_GOLD` | CCT/TRiC Chaperonin 28-Pair Fisher-z Coordination (Donor Bootstrap CIs, Permutation Test & LOSO) — Live 083F v2.0 empirical execution (3 dataset… |
| **`rDrugN017`** | `rDrugN` | **`85.8`** | `S1_GOLD` | TENS-RDN-01 / TENS-0013 triggered for RDN-29: Across human Substantia Nigra snRNA-seq (GSE184950), GLP1R is detected in only 0.02% of TH+/SLC18A… |
| **`109FvN`** | `109F` | **`85.3`** | `S1_GOLD` | BOUNDED_NULL_FALSIFICATION_CALIBRATED: Direct Falsification Calibration of Pure NAD+ Depletion on DNAm Clocks (GSE282353 Negative Control) |
| **`REV001EvQ`** | `REV001E` | **`85.3`** | `S1_GOLD` | [Track V] Human HCC Tumor-Margin Spatial Niche (GSE238264, 4 Donor Slides) — 0 SUPPORTED / 2 FALSIFIED (REV001E-H13, REV001E-H23) |

Key recurring programme-wide firewalls validated across suites:
- **Cell-Type Composition & Proliferation Confounding (`BRIDGE-008`):** Explains up to `83.72%` of apparent bulk DE (`109FvP`), inverts bulk vs. endothelial `ORAI1` correlation (`GTEx rho=+0.503` vs `GSE130727 rho=-0.864`, `CONN01C`), and flips carotid atheroma signals in `rNutr` (`32` studies grounded at `Tier B`).
- **OpenFDA FAERS Bystander Inflation (`BRIDGE-010`):** Unadjusted FAERS disproportionality inflates supplement/repurposing signals by `10.4x`–`103.3x` (e.g., quercetin `103.3x`, cranberry `100.1x`, curcumin `100.0x`, berberine `33.3x`), requiring True-PS filtering and `CAERS` triangulation.
- **Cross-Ancestry LD Portability Decay (`BRIDGE-009`):** EUR tagsets collapse in AFR/EAS populations across `OAS1`, `SRL`, `APOBEC3G`, `SIRT5` (`rs34942769`), `NUDT15*3` (`80.1%` EAS missed), and `UGT1A1*6` (`76.5%` missed).
- **Structural, Permeability & Toxicity Firewalls (`EMOL01`–`EMOL11`):** Whole-blood TPM fails as a brain target proxy (`gtex_v10 rho=0.100`, `EMOL02vP`); `19.72%` of high-`ipTM >= 0.80` co-folding poses fail PoseBusters (`EMOL02vA`); `56.25%` of `NCI-ALMANAC` drug pairs flip synergy sign across cell lines (`EMOL04vR`); Gram-negative envelope permeability drops bacterial enzyme potency by `-1.40` log units (`EMOL06vM`); and `N-nitroso` motifs carry `OR=6.76` Ames mutagenicity (`EMOL06vS`).


## 4. Most Remarkable `enter-connections v2.0.0` Results

`enter-connections v2.0.0` (`ENTER-KIS 2.0`, **`30/30` KIS rules PASS**, `0` unknown-suite residuals, `0` false direct contradictions) synthesizes all `3,562` studies across `141` suites into a single queryable Knowledge Graph (`connections/databases/build/enter_kg.sqlite` and `enter_kg.graphml`).

### 4.1 Live Knowledge Graph & Discovery Engine Scale (`v137.0.0`)

| Metric | Live Value (`v137.0.0`) | Artifact / Verification |
| :--- | :---: | :--- |
| **Knowledge Graph Nodes / Edges** | **`4,473`** / **`20,413`** | `connections/databases/build/enter_kg.sqlite` |
| **Dataset-Overlap Pairs** | **`9,490`** | Cross-suite shared public accession linkage |
| **Atomic Claims / Canonical Entities** | **`5,796`** / **`770`** | `connections/knowledge/claims.jsonl`, `entities.jsonl` |
| **Cross-Suite Connections Discovered** | **`595`** (`16/25` algos) | `62 K1` · `443 K2` · `64 K3` · `1 K4` · `10 KD` · `12 KM` · `3 KX` |
| **Preserved Contradictions (`ENTER-KIS 2.0`)** | **`160`** (`0` auto-resolved) | `4` epistemic axes (`connections/knowledge/contradictions.jsonl`) |
| **Scientific Bridges (`BRIDGE-001`–`020`)** | **`20`** (`10` seed + `10` novel) | `connections/knowledge/insights.jsonl` |
| **Testable Hypotheses (`HYP-EC-*`)** | **`53`** (`38` prioritized / `15` proposed) | `connections/knowledge/hypotheses.jsonl` |
| **Explicit `bot_MISS` Records** | **`793`** (`0` zero-imputations) | `connections/knowledge/missingness.jsonl` |
| **KIS Governance Validation** | **`30/30` PASS** | `connections/knowledge/kis_validation_report.json` (`3 upstream discrepancies`) |

### 4.2 Top `K1_ESTABLISHED` Cross-Suite Convergence Hubs (Live Ranked)

| Connection ID | Algo | Evidence | Priority | `v2` Calib | Studies / Suites | Discovered Cross-Suite Connection |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`CONN-00509`** | `LINK-17` | **`97.75`** | `83.0` | `68.2` | 7 / 5 | Knowledge-graph community #4 (*Artemisia annua* (Artemisinin) & Withaferin A Pro-Ferroptotic `SLC7A11`/`GPX4` Selectivity: Cancer vs.… |
| **`CONN-00485`** | `LINK-16` | **`97.75`** | `75.5` | `77.6` | 7 / 5 | Co-implicated gene pair: NAMPT & SIRT5 across 5 suites |
| **`CONN-00488`** | `LINK-11` | **`97.75`** | `75.5` | `91.0` | 7 / 7 | Mechanism chain: SIRT5 <-> CCT_TRIC across 7 suites |
| **`CONN-00494`** | `LINK-11` | **`97.75`** | `74.9` | `68.3` | 5 / 4 | Mechanism chain: LMNA <-> NUCLEAR_LAMINA across 4 suites |
| **`CONN-00473`** | `LINK-16` | **`97.55`** | `80.0` | `95.4` | 14 / 9 | Co-implicated gene pair: EIF5A & ODC1 across 9 suites |
| **`CONN-00507`** | `LINK-17` | **`97.53`** | `87.5` | `81.4` | 8 / 7 | Knowledge-graph community #2 (12-locus x 5-ancestry portability & Fst atlas: 5/11 eQTL-mapped loci flagged AFR_LD_PORTABILITY_DECAY_FL… |
| **`CONN-00483`** | `LINK-16` | **`97.53`** | `80.0` | `78.4` | 8 / 5 | Co-implicated gene pair: EIF5A & ORAI1 across 5 suites |
| **`CONN-00510`** | `LINK-17` | **`97.51`** | `87.5` | `87.4` | 40 / 8 | Knowledge-graph community #5 (10-YEAR POST-BREAST-CANCER MUSCLE METHYLOME EXERCISE REJUVENATION & 106A/106B CHEMO-BLOOD FIREWALL ESTAB… |
| **`CONN-00470`** | `LINK-16` | **`97.49`** | `80.0` | `96.4` | 17 / 9 | Co-implicated gene pair: ESR1 & ESR2 across 9 suites |
| **`CONN-00484`** | `LINK-16` | **`97.46`** | `80.0` | `76.8` | 7 / 5 | Co-implicated gene pair: ODC1 & ORAI1 across 5 suites |
| **`CONN-00063`** | `LINK-02` | **`97.45`** | `73.2` | `100.0` | 22 / 21 | Pathway CCT_TRIC recurs across 21 suites (22 studies) |
| **`CONN-00060`** | `LINK-01` | **`97.40`** | `78.2` | `96.4` | 10 / 9 | Shared gene VHL converges across 9 suites (10 studies) |
| **`CONN-00481`** | `LINK-16` | **`97.36`** | `80.0` | `87.7` | 8 / 7 | Co-implicated gene pair: NAMPT & ODC1 across 7 suites |
| **`CONN-00467`** | `LINK-16` | **`97.31`** | `80.0` | `99.3` | 22 / 12 | Co-implicated gene pair: LMNA & SRL across 12 suites |
| **`CONN-00479`** | `LINK-16` | **`97.31`** | `80.0` | `92.7` | 9 / 8 | Co-implicated gene pair: ORAI1 & STIM1 across 8 suites |

### 4.3 All `20` Cross-Suite Scientific Bridges (`BRIDGE-001`–`BRIDGE-020`)

| Bridge ID | Category | Evidence Tier | Priority | Studies | Mechanistic / Methodological Synthesis |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **`BRIDGE-001`** | `MECHANISTIC_SYNTHESIS` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Splicing & Isoform Architecture as a Cross-Organ Genetic Mechanism (SRL, MAPT, BIN1, OAS1) |
| **`BRIDGE-002`** | `MECHANISTIC_SYNTHESIS` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Bioenergetic & Mitochondrial Translation Resilience Across Brain, Heart, and Aging |
| **`BRIDGE-003`** | `CROSS_DISEASE_BRIDGE` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Innate Immunity, OAS-RNase L-RTCB RNA Repair, and Neuro-Systemic Inflammation |
| **`BRIDGE-004`** | `MECHANISTIC_SYNTHESIS` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Glutamatergic Excitotoxicity, ER Ca2+ Homeostasis, and Synaptic Resilience |
| **`BRIDGE-005`** | `CONTEXT_DEPENDENT_MECHANISM` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Sex-Dependent Bioenergetics, X-Chromosome Inactivation (XCI), and Estrogen Signaling |
| **`BRIDGE-006`** | `MECHANISTIC_SYNTHESIS` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | ER Protein Quality Control, FOXRED2/TXNDC16, and 6-BrTrp Metabolic Stress |
| **`BRIDGE-007`** | `CROSS_DISEASE_BRIDGE` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Host Immunogenomics, Viral Restriction, and Cancer-HIV Molecular Compensation |
| **`BRIDGE-008`** | `METHODOLOGICAL_PATTERN` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap |
| **`BRIDGE-009`** | `METHODOLOGICAL_PATTERN` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | LD Proxy & Horizontal Pleiotropy Boundaries in MR/Colocalization Triangulation |
| **`BRIDGE-010`** | `TRANSLATIONAL_BRIDGE` | `K1_CANONICAL_CONVERGENT` | **`98.0`** | 30 | Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation |
| **`BRIDGE-011`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 10 | Data-Driven Bridge (LINK-01): Shared gene VHL converges across 9 suites (10 studies) |
| **`BRIDGE-012`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 10 | Data-Driven Bridge (LINK-01): Shared gene LIMD1 converges across 7 suites (10 studies) |
| **`BRIDGE-013`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 12 | Data-Driven Bridge (LINK-01): Shared gene NUP153 converges across 10 suites (12 studies) |
| **`BRIDGE-014`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`79.5`** | 12 | Data-Driven Bridge (LINK-20): Atlas v9 target NUP153 (tier UNKNOWN) triangulated across 12 studies |
| **`BRIDGE-015`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`79.0`** | 12 | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for NUP153 |
| **`BRIDGE-016`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 20 | Data-Driven Bridge (LINK-01): Shared gene ESR2 converges across 11 suites (23 studies) |
| **`BRIDGE-017`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 20 | Data-Driven Bridge (LINK-01): Shared gene BARD1 converges across 16 suites (22 studies) |
| **`BRIDGE-018`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`75.2`** | 5 | Data-Driven Bridge (LINK-01): Shared gene POLE converges across 4 suites (5 studies) |
| **`BRIDGE-019`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 15 | Data-Driven Bridge (LINK-01): Shared gene STIM1 converges across 13 suites (15 studies) |
| **`BRIDGE-020`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`79.5`** | 15 | Data-Driven Bridge (LINK-20): Atlas v9 target STIM1 (tier UNKNOWN) triangulated across 15 studies |

### 4.4 Preserved Contradictions Across `4` `ENTER-KIS 2.0` Epistemic Axes (`160` Tensions)

Every contradiction is preserved verbatim (`automatic_resolution = false`, `0` false direct contradictions):

| `ENTER-KIS 2.0` Epistemic Axis | Count | Representative Preserved Tensions |
| :--- | :---: | :--- |
| **`CONFOUNDER_OR_COMPARTMENT_ATTENUATION`** | **`147`** | `TENS-0004` (MULTI): ABAT shows positive support in 107AvA (107A, grade A+) but refuted/negative outcome…; `TENS-0005` (MULTI): ATP2A2 shows positive support in 084DvT (084D, grade A+) but refuted/negative outcom… |
| **`ISOFORM_SPLICING_VS_TOTAL_MRNA`** | **`7`** | `TENS-0031` (MULTI): SRL shows positive support in 083FvA (083F, grade A+) but refuted/negative outcome i…; `TENS-0032` (MULTI): STMN2 shows positive support in 110DvC (110D, grade A+) but refuted/negative outcome… |
| **`ASSAY_CAPTURE_ASYMMETRY`** | **`3`** | `TENS-0019` (MULTI): LINC03112 shows positive support in 110BvA (110B, grade A+) but refuted/negative out…; `TENS-0053` (MULTI): Study 083EvL (083E) documents confounder/attenuation dynamics: Suite 083E Empirical… |
| **`METADATA_PRECEDENCE_ARTIFACT`** | **`3`** | `TENS-0001` (MULTI): Upstream source discrepancy detected.; `TENS-0002` (MULTI): Upstream source discrepancy detected. |

### 4.5 Top Prioritized Testable Hypotheses (`38` of `53`)

| Hypothesis ID | Evidence Tier | Causal Status | Priority | Hypothesis Statement |
| :--- | :---: | :--- | :---: | :--- |
| **`HYP-EC-0001`** | `K1_CANONICAL_CONVERGENT` | `L3_GENETIC_CAUSAL` | **`98.0`** | Test cross-suite mechanistic bridge: Splicing & Isoform Architecture as a Cross-Organ Genetic Mechanism (SRL, MAPT, BIN1, OAS1) |
| **`HYP-EC-0002`** | `K1_CANONICAL_CONVERGENT` | `L2_OBSERVATIONAL_ASSOCIATION` | **`98.0`** | Test cross-suite mechanistic bridge: Bioenergetic & Mitochondrial Translation Resilience Across Brain, Heart, and Aging |
| **`HYP-EC-0003`** | `K1_CANONICAL_CONVERGENT` | `L3_GENETIC_CAUSAL` | **`98.0`** | Test cross-suite mechanistic bridge: Innate Immunity, OAS-RNase L-RTCB RNA Repair, and Neuro-Systemic Inflammation |
| **`HYP-EC-0004`** | `K1_CANONICAL_CONVERGENT` | `L2_OBSERVATIONAL_ASSOCIATION` | **`98.0`** | Test cross-suite mechanistic bridge: Glutamatergic Excitotoxicity, ER Ca2+ Homeostasis, and Synaptic Resilience |
| **`HYP-EC-0005`** | `K1_CANONICAL_CONVERGENT` | `L2_OBSERVATIONAL_ASSOCIATION` | **`98.0`** | Test cross-suite mechanistic bridge: Sex-Dependent Bioenergetics, X-Chromosome Inactivation (XCI), and Estrogen Signaling |
| **`HYP-EC-0006`** | `K1_CANONICAL_CONVERGENT` | `L3_GENETIC_CAUSAL` | **`98.0`** | Test cross-suite mechanistic bridge: ER Protein Quality Control, FOXRED2/TXNDC16, and 6-BrTrp Metabolic Stress |
| **`HYP-EC-0007`** | `K1_CANONICAL_CONVERGENT` | `L2_OBSERVATIONAL_ASSOCIATION` | **`98.0`** | Test cross-suite mechanistic bridge: Host Immunogenomics, Viral Restriction, and Cancer-HIV Molecular Compensation |
| **`HYP-EC-0008`** | `K1_CANONICAL_CONVERGENT` | `L1_EXPLORATORY` | **`98.0`** | Test cross-suite mechanistic bridge: Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap |
| **`HYP-EC-0009`** | `K1_CANONICAL_CONVERGENT` | `L3_GENETIC_CAUSAL` | **`98.0`** | Test cross-suite mechanistic bridge: LD Proxy & Horizontal Pleiotropy Boundaries in MR/Colocalization Triangulation |
| **`HYP-EC-0010`** | `K1_CANONICAL_CONVERGENT` | `L2_OBSERVATIONAL_ASSOCIATION` | **`98.0`** | Test cross-suite mechanistic bridge: Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation |
| **`HYP-EC-0014`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`79.5`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-20): Atlas v9 target NUP153 (tier UNKNOWN) triangulated across 12 studies |
| **`HYP-EC-0020`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`79.5`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-20): Atlas v9 target STIM1 (tier UNKNOWN) triangulated across 15 studies |
| **`HYP-EC-0015`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`79.0`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for NUP1… |
| **`HYP-EC-0011`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`78.2`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-01): Shared gene VHL converges across 9 suites (10 studies) |
| **`HYP-EC-0012`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`78.2`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-01): Shared gene LIMD1 converges across 7 suites (10 studies) |

## 5. Active Suite Directory & Release History (`v1.0.0`–`v137.0.0`)

### 5.1 Flagship & Test-Anchored Suite Summaries

## Suite `CONN24`–`CONN31` (`v137.0.0`, `DRIFT-131` · Wave 3 8-Suite, 56-Study STRING v12.5/Reactome, Metabolomics Workbench, ClinVar/IMPC, PGS/sQTL, ChEMBL 37, PRIDE/HPA, Colab High-RAM Contracts & Europe PMC / ENTER-KIS 2.0 Audit)
- **Scope & Grading:** `56` studies (`CONN24vA`–`CONN31vG` across `8` suites `CONN24`–`CONN31`, `168` cumulative `CONN08`–`CONN31` studies, `76` Merkle-sealed files, `35` Europe PMC PMIDs in SQLite, `33`-node Cytoscape KG, `9` typed `bot_MISS[...]` tokens preserved). Graded **`50 S1_GOLD / 6 S5_STAGED_ONLY`** (`31 A+ / 16 A / 3 B / 6 M`, `31` `Priority >= 85`, top **`CONN26vB`/`vC`/`vD`/`CONN27vA` 92.3**; `6` deferred Colab High-RAM contracts `CONN30vA`–`vF` quarantined as `S5_STAGED_ONLY / Tier M` and `3` carry-forward/schema-mismatch studies `CONN27vD`/`CONN28vF`/`CONN29vA` capped at `Tier B` under `DRIFT-131`).

## Suite `EMOL11` (`EMOL11_R1`, `v136.0.0`, `DRIFT-130` · Phase III Second Suite: 27 DMS/ProteinGym, MaveDB, SKEMPI 2.0, B3DB/CiPA, HAGR Longevity, LOTUS NP, PrimeKG-Plus, Orphadata, HARIBOSS & TRACE 2.0 Studies)
- **Scope & Grading:** `27` live studies (`EMOL11v0`–`EMOL11vZ`, `295` cumulative `EMOL01`–`EMOL11` studies, `37` Merkle-sealed files, `enter-mol v0.9.0` + `11/11 enter-genomics`). Graded **`27/27 S1_GOLD`** (`20 A+ / 4 A / 3 B`, `20` `Priority >= 85`, top **`EMOL11vK` 92.3**, `EMOL11vJ`/`vR` `90.3`; governance `v0`/`vX`/`vY`/`vZ` decoupled to `Tier A`; open-obstruction pivots `vB`/`vE`/`vG` grounded at `Tier B`).

## Suite `CONN16`–`CONN23` (`v135.0.0`, `DRIFT-129` · 8-Suite, 56-Study Structural Proteomics, Perturbation, 5-Ancestry LD, ClinicalTrials.gov v2, FAERS True-PS, gnomAD v4.1, AnAge 14 & TRACE 2.0 Audit)
- **Scope & Grading:** `56` studies (`CONN16vA`–`CONN23vG` across `8` suites `CONN16`–`CONN23`, `73` Merkle-sealed files, `15` typed `bot_MISS[...]` tokens preserved). Graded **`48 S1_GOLD / 8 S4_EXPLORATORY`** (`23 A+ / 19 A / 6 B / 8 M`, `23` `Priority >= 85`, top **`CONN22vE` 92.3**, `CONN22vA`/`vD` `90.3`, `CONN20vC` `90.0`; `8` empty-ChEMBL studies `CONN18vA`–`vG`/`CONN21vF` quarantined as `Tier M` and `6` partial-stream/cache-mismatch studies `CONN16vD`/`17vE`/`19vB`/`19vC`/`20vD`/`20vE` capped at `Tier B` under `DRIFT-129`).

## Suite `EMOL10` (`EMOL10_R1`, `v134.0.0`, `DRIFT-128` · Phase III Post-Capstone Opening Suite: 27 PLINDER, PoseBusters, PROTAC, Tahoe-100M, JUMP-CP, Moonshot, ORD, gnomAD v4.1.1, ClinGen, CPIC, CIViC, SIDER×FAERS & TRACE 2.0 Studies)
- **Scope & Grading:** `27` live studies (`EMOL10v0`–`EMOL10vZ`, `268` cumulative `EMOL01`–`EMOL11` studies, `37` Merkle-sealed files, `enter-mol v0.9.0` + `11/11 enter-genomics`). Graded **`27/27 S1_GOLD`** (`19 A+ / 4 A / 4 B`, `19` `Priority >= 85`, top **`EMOL10vS` 92.3**, `EMOL10vQ`/`vT`/`vW` `90.3`; governance `v0`/`vO`/`vY`/`vZ` decoupled to `Tier A`; open-obstruction/sparse-overlap `vC`/`vD`/`vG`/`vL` grounded at `Tier B`).

## Suite `CONN08`–`CONN15` (`v133.0.0`, `DRIFT-127` · 8-Suite, 56-Study Cross-Programme Verification, Coloc Closure, Synapse Ledger, FAERS True-PS & Atlas v9 Rescue)
- **Scope & Grading:** `56` live studies (`CONN08vA`–`CONN15vG` across `8` suites `CONN08`–`CONN15`, `74` Merkle-sealed files, `16` explicit `bot_MISS[...]` tokens preserved). Graded **`56/56 S1_GOLD`** (`43 A+ / 9 A / 2 B / 2 D`, `43` `Priority >= 85`, top **`CONN09vE`/`CONN10vC`/`CONN12vB`/`CONN13vD` 92.3**; `CONN08vB` & `CONN09vD` grounded at `Tier B`; `CONN15vB` `GLP1R` SN `TPM=0.0` & `CONN15vC` `GPR139`/`LINC03112` grounded at `Tier D`).

## Suite `EMOL09` (`EMOL09_R1` Capstone, `v132.0.0`, `DRIFT-126` · 27 AlphaFold DB, OpenFF FEP, OpenADMET, DILIrank 2.0, GDSC×PRISM, Orange Book & 9-Series TRACE 2.0 Studies)
- **Scope & Grading:** `27` studies (`EMOL09v0`–`EMOL09vZ`, `241` cumulative `EMOL01`–`EMOL11` studies, `84` sealed public files / `14.00 MB`, `enter-mol v0.9.0`). Graded **`27/27 S1_GOLD`** (`20 A+ / 4 A / 3 B`, `20` `Priority >= 85`, top **`EMOL09vC`/`vN`/`vO`/`vW` 90.3**; `EMOL09vA`/`vK`/`vL` grounded at `Tier B`).

## Suite `EMOL08` (`EMOL08_R1`, `v131.0.0`, `DRIFT-125` · 27 Censored Bioactivity, GPCRdb, PRISM 24Q2, MoleculeACE, DrugComb v1.4, CycPeptMPDB & TRACE 2.0 Studies)
- **Scope & Grading:** `27` studies (`EMOL08v0`–`EMOL08vZ`, `214` cumulative `EMOL` studies, `105` sealed public files / `18.37 MB`, `enter-mol v0.9.0` `RULE-SEP-081`–`100`). Graded **`27/27 S1_GOLD`** (`18 A+ / 5 A / 4 B`, `18` `Priority >= 85`, top **`EMOL08vA`/`vJ`/`vM`/`vQ`/`vV` 90.3**; `EMOL08vG`/`vN`/`vP`/`vX` grounded at `Tier B`).

## Suite `EMOL07` (`EMOL07_R1`, `v130.0.0`, `DRIFT-124` · 27 GPBC, STRING PPI, Tahoe-100M, DrugAge, 11-Modality MCES, ORD & CPIC/Trials Studies)
- **Scope & Grading:** `27` studies (`EMOL07v0`–`EMOL07vZ`, `187` cumulative `EMOL` studies, `107` sealed public files / `15.57 MB`, `enter-mol v0.8.0` `M01`–`M36`). Graded **`27/27 S1_GOLD`** (`18 A+ / 4 A / 5 B`, `18` `Priority >= 85`, top **`EMOL07vX` 92.3**; `EMOL07vC`/`vE`/`vM`/`vO`/`vQ` grounded at `Tier B`).

## Suite `EMOL06` (`EMOL06_R1`, `v129.0.0`, `DRIFT-123` · 27 PROTAC/Glue, RNA, Botanical PAINS, Antibiotic/CARD, Ames & MitoTox Studies)
- **Scope & Grading:** `27` studies (`EMOL06v0`–`EMOL06vZ`, `160` cumulative `EMOL` studies, `166` sealed public files / `56.78 MB`, `SEP-045`–`SEP-051`). Graded **`27/27 S1_GOLD`** (`21 A+ / 4 A / 2 B`, `21` `Priority >= 85`, top **`EMOL06vD`/`vO`/`vS`/`vX` 90.3**; `EMOL06vA` and `EMOL06vT` grounded at `Tier B`).

## Suite `EMOL05` (`EMOL05_R1`, `v128.0.0`, `DRIFT-122` · 27 Covalent, GPCR/Membrane, IDP/LLPS, Macrocycle, Longevity & PGx/DILIrank Studies)
- **Scope & Grading:** `27` studies (`EMOL05v0`–`EMOL05vZ`, `133` cumulative `EMOL` studies, `234` sealed public files / `65.87 MB`, `SEP-038`–`SEP-044`). Graded **`27/27 S1_GOLD`** (`20 A+ / 3 A / 3 B / 1 D`, `20` `Priority >= 85`, top **`EMOL05vD`/`vR`/`vU`/`vX` 90.3**; `EMOL05vQ` grounded as bounded null `Tier D`).

## Suite `EMOL04` (`EMOL04_R1`, `v127.0.0`, `DRIFT-121` · 27 Biologics, Cryptic/RNA/PROTAC, DMS Fitness & Safety Studies)
- **Scope & Grading:** `27` studies (`EMOL04v0`–`EMOL04vZ`, `106` cumulative `EMOL` studies, `210` sealed public files / `113.433 MB`, `SEP-031`–`SEP-037`). Graded **`27/27 S1_GOLD`** (`20 A+ / 4 A / 3 B`, `20` `Priority >= 85`, top **`EMOL04vJ` 90.3**).

## Suite `EMOL02` & `EMOL03` (`v126.0.0`, `DRIFT-120` · 54 Co-Folding, Calorimetry, bRo5 & Pharmacovigilance Studies)
- **Scope & Grading:** `EMOL02` (`27` studies, `334,900` Zenodo co-folding poses, `27/27 S1_GOLD`: `20 A+ / 5 A / 1 B / 1 D`, top **`EMOL02vC` 90.3**) + `EMOL03` (`27` studies, `3,026` `Runs N' Poses`, `486` `BindingDB_ITC`, `1,279` `DILIst`, `933` `CPIC v1.62.0`, `27/27 S1_GOLD`: `21 A+ / 5 A / 1 B`, top **`EMOL03vR` 90.3**).

## Suite `rOnc` (`rOnc_W5_Unified_101`, `v5.0.0` — `v125.0.0`, `DRIFT-119` · 101-Study Unified Century Oncology Atlas)
- **Scope & Grading:** `101` live studies (`rOnc000`–`rOnc100` across Tracks A–Y, `457` open datasets, `53/53` `HYP-EC` & `20/20` `BRIDGE` closure, `5-Wave LOWO-CV Brier=0.001029`). Graded **`101/101 S1_GOLD`** (`90 A+ / 4 A / 1 B / 6 D`, `90` `Priority >= 85`, top **`rOnc015` 92.3**).

## Suite `rNutr` (`rNutr_W4_Unified_401`, `v4.0.0` — `v124.0.0`, `DRIFT-118` · 401-Study Unified Nutrition & Multi-Omic Genomics Atlas)
- **Scope & Grading:** `401` live studies (`rNutr000`–`rNutr400` across Tracks 1–40, `166` hydrated GEO cohorts, `296` Tabix EBI R8 × FinnGen R12 triplets, `28` CDC NHANES `.XPT` files, `150` pure cross-chromosome nulls). Graded **`401/401 S1_GOLD`** (`310 A+ / 32 B / 9 C / 50 D`, `310` `Priority >= 85`, top **`rNutr095` 92.3**).

## Suite `rDrugN` (`rDrugN_W4`, `v4.0.0` — `v123.0.0`, `DRIFT-117` · 53-Study Unified Pharmacogenomics, Spatial, AlphaMissense & FAERS Atlas)
- **Scope & Grading:** `53` live studies (`rDrugN000`–`rDrugN052` across Waves 1–4, `47` open datasets, `62`-section dlPFC `10x Visium` `277,851` spots, `17`-PDB `AlphaMissense`, 9-population CPIC `CYP2D6`). Graded **`53/53 S1_GOLD`** (`48 A+ / 5 D`, `49` `Priority >= 85`, top **`rDrugN019` 92.3**).

## Suite `rHMed` (`rHMed_W3_Unified_300`, `v3.0.0` — `v122.0.0`, `DRIFT-116` · 300-Study Unified Herbal-Medicine Genomics Atlas)
- **Scope & Grading:** `300` live studies (`rHMed001`–`rHMed300`, `30` tracks, `3,300` `enter-genomics` runs, `39,756` GTEx eQTLs, `15,330` sQTLs, `1,000` LINCS L1000 signatures). Graded **`300/300 S1_GOLD`** (`236 A+ / 1 A / 63 B`, `236` `Priority >= 85`, top **`rHMed190` 92.4**).

## Suite `EMOL01` (`EMOL01_R1`, `v1.0.0` — `v121.0.0`, `DRIFT-115` · 25-Study `enter-mol` × `enter-genomics` Foundation)
- **Scope & Grading:** `25` live studies (`EMOL01v0`–`EMOL01vX`, `SEP-001`–`SEP-010`). Graded **`25/25 S1_GOLD`** (`18 A+ / 3 A / 4 B`, `18` `Priority >= 85`, top **`EMOL01vD` 90.0**).

## Suite `rHerbs` (`rHerbs_R2`, `v2.0.0` — `v118.0.0`, `DRIFT-112` · 100-Study Live Herbal-Genomics Atlas)
- **Scope & Grading:** `100` live studies (`rHerbs001`–`rHerbs100`, `16/22` FAERS True-PS audits, `10-Track LODO-CV AUROC=0.9983`). Graded **`100/100 S1_GOLD`** (`53 A+ / 4 C / 43 D`, `53` `Priority >= 85`, top **`rHerbs007` 92.4**).

## Suite `rBH` — 61-Study Unified Metabolic, Epigenetic & Proteomic Biohacking Suite (`v112.0.0`, `DRIFT-106`)
- **Scope & Grading:** `61/61 S1_GOLD` (`60 A+ / 1 B`, `60` `Priority >= 85`, `5-Wave LOWO-CV Brier=0.00107`, `LINK-19 P@6=100%`).

## Suite `rSup` — 48-Study Unified Supplement & Nutraceutical Translation Suite (`v111.0.0`, `DRIFT-105`)
- **Scope & Grading:** `48/48 S1_GOLD × A+` (`48` `Priority >= 85`, `9,422`-CS EBI SuSiE, `28.7M`-row Bryois snRNA-seq brain rescue).

## Suite `109F` — 25-Study Programme 109F Multi-Organ HIV Resilience Suite (`v110.0.0`, `DRIFT-104`)
- **Scope & Grading:** `25/25 S1_GOLD` (`23 A+ / 2 D`, `24` `Priority >= 85`, `>1.08M` single cells, `>3.79M` methylation probes).

## Suite `REV001E` — 25-Study Reverse-Translation & Stress-Test Suite (`v108.0.0`, `DRIFT-102`)
- **Scope & Grading:** `25/25 S1_GOLD` (`8` `Priority >= 85`, exact `15/15` hypothesis calibration across `21.05M` FAERS True-PS reports).

## Suite `CONN07A` — 25-Study Cross-Suite Connection Verification Suite (`v107.0.0`, `DRIFT-101`)
- **Scope & Grading:** `25/25 S1_GOLD` (`22` `Priority >= 85`, `ENTER-KIS 2.0 AUROC=0.8403` vs topology-only `0.2847`).

## Suite `CONN01C` — Connection Synthesis Wave 1C (`v101.0.0`, `DRIFT-95`)
- **Scope & Grading:** `ORAI1` bulk vs. endothelial inversion (`GSE130727 rho=-0.864`) and `103.3x` quercetin FAERS bystander firewall.

## Suite `REV002C` — Reverse-Translation Wave 2C (`v100.0.0`, `DRIFT-94`)
- **Scope & Grading:** Cross-organ reverse-translation stress tests and mechanistic boundary verification.

## Suite `CONN01B` — Connection Synthesis Wave 1B (`v96.0.0` / `v100.0.0`, `DRIFT-90` / `DRIFT-94`)
- **Scope & Grading:** `ORAI1` 49-tissue GTEx v8 conditional eQTL atlas (`20` independent signals) anchoring SOCE lead Zegocractin (`CM4620`).

### 5.2 Release History & Forensic Audit Trail (`v1.0.0`–`v137.0.0`)

| Release | Grader | Studies | Suites | Drift ID | Milestone Summary |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`v137.0.0`** | `2.121.0` | `3,562` | `141` | `DRIFT-131` | **Suites `CONN24`–`CONN31`** (Wave 3, `+8` suites, `+56` studies `CONN24vA`–`CONN31vG`, `168` cumulative `CONN08`–`CONN31`, `50 S1_GOLD / 6 S5_STAGED_ONLY`, `31 A+ / 16 A / 3 B / 6 M`, top `CONN26vB`/`vC`/`vD`/`CONN27vA` `92.3`, STRING v12.5/Reactome, Metabolomics Workbench, ClinVar `21,932` P/LP, IMPC `24/24`, PGS `74`, ChEMBL 37, PRIDE v2, Europe PMC `35` PMIDs SQLite, `ENTER-KIS 2.0` 165-study Brier `0.0600`, `6` Colab contracts quarantined `Tier M`, `15` path leaks scrubbed); KG `4,473` nodes / `20,413` edges / `595` connections / `30/30` KIS PASS |
| **`v136.0.0`** | `2.120.0` | `3,506` | `133` | `DRIFT-130` | **Suite `EMOL11`** (Phase III Second Suite, `+27` studies `EMOL11v0`–`vZ`, `295` cumulative `EMOL01`–`EMOL11`, `27/27 S1_GOLD`, `20 A+ / 4 A / 3 B`, top `EMOL11vK` `92.3`, `17` path leaks scrubbed, `3` open_obstructions preserved); KG `4,407` nodes / `20,258` edges / `595` connections / `30/30` KIS PASS |
| **`v135.0.0`** | `2.119.0` | `3,479` | `132` | `DRIFT-129` | **Suites `CONN16`–`CONN23`** (`+8` suites, `+56` studies `CONN16vA`–`CONN23vG`, `48 S1_GOLD / 8 S4_EXPLORATORY`, `23 A+ / 19 A / 6 B / 8 M`, top `CONN22vE` `92.3`, AlphaFold v4/Kabsch, CT.gov `2,413` trials, AnAge `1,023` mammals, `8` empty-ChEMBL studies quarantined `Tier M`, `14` path leaks & `29` bare asserts eliminated); KG `4,379` nodes / `20,222` edges / `595` connections / `30/30` KIS PASS |
| **`v134.0.0`** | `2.118.0` | `3,423` | `124` | `DRIFT-128` | **Suite `EMOL10`** (Phase III Opening, `+27` studies `EMOL10v0`–`vZ`, `268` cumulative `EMOL01`–`EMOL11`, `27/27 S1_GOLD`, `19 A+ / 4 A / 4 B`, top `EMOL10vS` `92.3`, `15` path leaks scrubbed, `4` open_obstructions preserved); KG `4,315` nodes / `20,022` edges / `595` connections / `30/30` KIS PASS |
| **`v133.0.0`** | `2.117.0` | `3,396` | `123` | `DRIFT-127` | **Suites `CONN08`–`CONN15`** (`+8` suites, `+56` studies `CONN08vA`–`CONN15vG`, `56/56 S1_GOLD`, `43 A+ / 9 A / 2 B / 2 D`, top `CONN09vE`/`CONN10vC`/`CONN12vB`/`CONN13vD` `92.3`, Wakefield ABF coloc closures, `ATP5B->ATP5F1B` rescue, `GLP1R`/`GPR139` `Tier D` falsifications, `103B` unblocked); KG `4,287` nodes / `19,991` edges / `595` connections / `30/30` KIS PASS |
| **`v132.0.0`** | `2.116.0` | `3,340` | `115` | `DRIFT-126` | **Capstone Suite `EMOL09`** (`+27` studies `EMOL09v0`–`vZ`, `241` cumulative `EMOL01`–`EMOL11`, `27/27 S1_GOLD`, `20 A+ / 4 A / 3 B`, top `EMOL09vC`/`vN`/`vO`/`vW` `90.3`); KG `4,219` nodes / `19,697` edges / `585` connections / `30/30` KIS PASS |
| **`v131.0.0`** | `2.115.0` | `3,313` | `114` | `DRIFT-125` | **Suite `EMOL08`** (`+27` studies `EMOL08v0`–`vZ`, `214` cumulative `EMOL`, `enter-mol v0.9.0` `RULE-SEP-081`–`100`, `27/27 S1_GOLD`, `18 A+ / 5 A / 4 B`); KG `4,191` nodes / `19,658` edges / `584` connections / `30/30` KIS PASS |
| **`v130.0.0`** | `2.114.0` | `3,286` | `113` | `DRIFT-124` | **Suite `EMOL07`** (`+27` studies `EMOL07v0`–`vZ`, `187` cumulative `EMOL`, `enter-mol v0.8.0` `M01`–`M36`, `27/27 S1_GOLD`, `18 A+ / 4 A / 5 B`, top `EMOL07vX` `92.3`); KG `4,163` nodes / `19,621` edges / `584` connections / `30/30` KIS PASS |
| **`v129.0.0`** | `2.113.0` | `3,259` | `112` | `DRIFT-123` | **Suite `EMOL06`** (`+27` studies `EMOL06v0`–`vZ`, `160` cumulative `EMOL`, `SEP-045`–`SEP-051`, `27/27 S1_GOLD`, `21 A+ / 4 A / 2 B`); KG `4,135` nodes / `19,564` edges / `585` connections / `30/30` KIS PASS |
| **`v128.0.0`** | `2.112.0` | `3,232` | `111` | `DRIFT-122` | **Suite `EMOL05`** (`+27` studies `EMOL05v0`–`vZ`, `133` cumulative `EMOL`, `SEP-038`–`SEP-044`, `27/27 S1_GOLD`, `20 A+ / 3 A / 3 B / 1 D`); KG `4,107` nodes / `19,528` edges / `585` connections / `30/30` KIS PASS |
| **`v127.0.0`** | `2.111.0` | `3,205` | `110` | `DRIFT-121` | **Suite `EMOL04`** (`+27` studies `EMOL04v0`–`vZ`, `106` cumulative `EMOL`, `SEP-031`–`SEP-037`, `27/27 S1_GOLD`, `20 A+ / 4 A / 3 B`) |
| **`v126.0.0`** | `2.110.0` | `3,178` | `109` | `DRIFT-120` | **Suites `EMOL02` & `EMOL03`** (`+54` studies `EMOL02v0`–`vZ` & `EMOL03v0`–`vZ`, `334,900` Zenodo poses, `3,026` `Runs N' Poses`, `486` `BindingDB_ITC`, `1,279` `DILIst`, `933` `CPIC v1.62.0`; `54/54 S1_GOLD`) |
| **`v125.0.0`** | `2.109.0` | `3,124` | `107` | `DRIFT-119` | **Suite `rOnc` Waves 3–5** (`+60` studies -> `101` unified `rOnc000`–`rOnc100`, `457` open datasets, `53/53` `HYP-EC` & `20/20` `BRIDGE` closure, `101/101 S1_GOLD`: `90 A+ / 4 A / 1 B / 6 D`) |
| **`v124.0.0`** | `2.108.0` | `3,064` | `107` | `DRIFT-118` | **Suite `rNutr` Waves 2–4** (`+300` studies -> `401` unified `rNutr000`–`rNutr400`, `166` GEO cohorts, `296` Tabix triplets, `28` NHANES `.XPT`, `401/401 S1_GOLD`: `310 A+ / 32 B / 9 C / 50 D`) |
| **`v123.0.0`** | `2.107.0` | `2,764` | `107` | `DRIFT-117` | **Suite `rDrugN` Wave-4** (`+12` studies -> `53` unified `rDrugN000`–`rDrugN052`, `277,851`-spot dlPFC Visium, `17`-PDB `AlphaMissense`, 9-pop CPIC `CYP2D6`, `53/53 S1_GOLD`: `48 A+ / 5 D`) |
| **`v122.0.0`** | `2.106.0` | `2,752` | `107` | `DRIFT-116` | **Suite `rHMed` Waves 2–3** (`+200` studies -> `300` unified `rHMed001`–`rHMed300`, `3,300` `enter-genomics` runs, `300/300 S1_GOLD`: `236 A+ / 1 A / 63 B`) |
| **`v121.0.0`** | `2.105.0` | `2,552` | `107` | `DRIFT-115` | **Suite `EMOL01`** (`+25` studies `EMOL01v0`–`vX`, `12/12` `enter-mol` × `11/11` `enter-genomics`, `SEP-001`–`SEP-010`, `25/25 S1_GOLD`) |
| **`v120.0.0`** | `2.104.0` | `2,527` | `106` | `DRIFT-114` | **Suite `rNutr_R2`** (`101` hydrated studies, `51/51` live Tabix eQTL R8 × FinnGen R12, `101/101 S1_GOLD`) |
| **`v119.0.0`** | `2.103.0` | `2,526` | `106` | `DRIFT-113` | **Suite `rOnc` Wave-2** (`41` unified studies `rOnc000`–`rOnc040`, `41/41 S1_GOLD`) |
| **`v118.0.0`** | `2.102.0` | `2,506` | `106` | `DRIFT-112` | **Suite `rHerbs_R2`** (`100` live herbal-genomics studies, `100/100 S1_GOLD`: `53 A+ / 4 C / 43 D`) |
| **`v117.0.0`** | `2.101.0` | `2,406` | `105` | `DRIFT-111` | **Suite `rHMed_ALL_R2`** (`100` live herbal-medicine genomics studies, `100/100 S1_GOLD`) |
| **`v116.0.0`** | `2.100.0` | `2,306` | `104` | `DRIFT-110` | **Suite `rDrugN` Wave-3** (`41` unified studies `rDrugN000`–`rDrugN040`, `41/41 S1_GOLD`) |
| **`v115.0.0`** | `2.99.0` | `2,294` | `104` | `DRIFT-109` | **Suite `rOnc_R1`** (`21` multi-omic oncology studies `rOnc000`–`rOnc020`, `21/21 S1_GOLD`) |
| **`v114.0.0`** | `2.98.0` | `2,273` | `103` | `DRIFT-108` | **Suite `rNutr_R1`** (`100` nutrition & genomics studies `rNutr001`–`rNutr100`, `100/100 S1_GOLD`) |
| **`v113.0.0`** | `2.97.0` | `2,173` | `102` | `DRIFT-107` | **Suite `rDrugN` Wave-2** (`29` unified studies `rDrugN000`–`rDrugN028`, `29/29 S1_GOLD`) |
| **`v112.0.0`** | `2.96.0` | `2,165` | `102` | `DRIFT-106` | **Suite `rBH` (`rBH-ALL-R3`)** (`61` unified biohacking studies, `61/61 S1_GOLD`) |
| **`v111.0.0`** | `2.95.0` | `2,104` | `101` | `DRIFT-105` | **Suite `rSup` (`rSup_ALL_R2`)** (`48` supplement genomics studies, `48/48 S1_GOLD × A+`) |
| **`v110.0.0`** | `2.94.0` | `2,056` | `100` | `DRIFT-104` | **Suite `109F` (`109F-R2`)** (`25` HIV multi-organ resilience studies crossing `100` suites) |
| **`v107.0.0`–`v109.0.0`** | `2.91`–`2.93` | `1,985`–`2,031` | `97`–`99` | `DRIFT-101`–`103` | **`CONN07A`**, **`REV001E`**, and **`rDrugN_R1`** |
| **`v99.0.0`–`v106.0.0`** | `2.83`–`2.90` | `1,893`–`1,960` | `89`–`96` | `DRIFT-93`–`100` | Wave-2 & Wave-3 `CONN` closure suites (`CONN06B`, `CONN01B-R2`, `CONN01C`–`CONN06C`) |
| **`v69.0.0`–`v98.0.0`** | `2.53`–`2.82` | `1,229`–`1,884` | `64`–`88` | `DRIFT-63`–`92` | `enter-connections v2.0.0` (`ENTER-KIS 2.0`), `011D`/`011E`, `112D-R2`, `109E`, `113B`/`113C`, `REV001`/`REV002`, `CONN01`–`CONN05B` |
| **`v1.0.0`–`v68.0.0`** | `1.0`–`2.52` | `146`–`1,196` | `8`–`63` | `DRIFT-01`–`62` | Core Programme EC-2026 (`108B`–`108J`, `083D`–`083H`, `ENTERGENO`/`CROSSWALK`/`ENTERGENO3`, `109A`–`109D`, `110A`–`110H`, `111A`–`111D`, `112A`–`112C`, `105A`–`106B`, `084C`–`084D`, `091J`–`091L`, `104A`–`104D`, `107A`–`107B`) |
