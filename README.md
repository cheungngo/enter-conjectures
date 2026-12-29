```yaml
schema: ENTER-AGENT-README/2.3
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 154.0.0
atlas_edition: "Molecular Resilience Atlas 96.0"
governance_spec: "ENTER-SIS 4.4 + ENTER-KIS 2.0"
total_studies: 10143
total_suites: 157
core_studies_v1_v10: 424
new_studies_v11_v154: 9719
mean_rigor_score: 97.90
mean_priority_score: 84.30
s1_gold_studies: 9969
tier_a_plus_findings: 6127
tier_d_falsifications: 1280
top_40_priority_range: [92.3, 94.4]
priority_gte_85_studies: 6225
priority_gte_88_studies: 1459
priority_gte_90_studies: 1145
priority_gte_92_studies: 88
invariants:
  public_data_only: true
  controlled_access_data: false
  synthetic_biological_observations: false
  missing_as_zero: false
  automatic_contradiction_resolution: false
  bar_increment: 0
  strict_rfc8259_json: true
  pytest_modes: ["python3 -m pytest", "python3 -O -m pytest"]
lockfile: "integration/enter_ec.lock.json"
integrated_grader:
  package: "enter_conjectures_grader"
  version: "2.138.0"
  drift_audits_logged: 150
  source_dir: "src/enter_conjectures_grader/"
  results_dir: "results/grader/"
  study_grades_csv: "results/grader/study_grades_10143.csv"
  study_grades_json: "results/grader/study_grades_10143.json"
  finding_grades_csv: "results/grader/finding_grades_all_10143_studies.csv"
  finding_grades_json: "results/grader/finding_grades_all_10143_studies.json"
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
  llm_overview_md: "connections/llm_exports/FULL_PROGRAMME_OVERVIEW.md"
  graph_nodes: 11250
  graph_edges: 46917
  dataset_overlap_pairs: 16101
  atomic_claims: 15676
  canonical_entities: 950
  connections_discovered: 812
  k1_established_connections: 107
  algorithms_fired: 16
  unknown_suite_residuals: 0
  contradictions_preserved: 160
  false_direct_contradictions: 0
  scientific_bridges: 20
  hypotheses_total: 53
  hypotheses_prioritized: 34
  bot_miss_records: 1359
  upstream_discrepancies: 3
  cli_wrapper: "studies/run_connections.py"
  console_script: "enter-connect"
llm_cold_start_order:
  - "README.md (YAML manifest)"
  - "connections/llm_exports/json/programme_context_bundle.json"
  - "results/grader/finding_grades_all_10143_studies.json"
  - "results/grader/study_grades_10143.json"
  - "connections/databases/build/enter_kg.sqlite"
  - "connections/knowledge/{connections,insights,contradictions,hypotheses}.jsonl"
```

# `cheungngo/enter-conjectures` — Programme EC-2026 (`v154.0.0` · Molecular Resilience Atlas 96.0 — 376-Study EMOL Expansion & 150-Drift Milestone)

**`10,143` public-data studies across `157` suites · `enter-conjectures-grader v2.138.0` (`150` drift audits, `DRIFT-150`) · `enter-connections v2.0.0` (`11,250` nodes, `46,917` edges, `812` connections, `20` bridges, `30/30` KIS PASS)**

Programme EC-2026 is a zero-synthetic, open-access genomics, molecular discovery, and pharmacovigilance repository. Every study runs on public datasets (`PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, `BAR_INCREMENT=0`), is audited under a **decoupled two-axis grader** (Methodological Rigor `S1`–`S5` separated from Empirical Finding Tier `A+`–`X`), Merkle-sealed under `ENTER-SHA256-MANIFEST/2.0`, and synthesized into a queryable knowledge graph via `enter-connections v2.0.0`.

> **Latest Release (`v154.0.0` · `DRIFT-148`–`DRIFT-150`):** Integrated **Suites `EMOL12`, `EMOL13`, and `EMOL14`** (`EMOL12_R1`, `EMOL13_R1`, `EMOL14_R1`, `+3` suites, `+81` `enter-mol v0.9.0` studies `v0`–`vZ`, bringing cumulative `EMOL01`–`EMOL14` to `376` studies and total repo scale to `10,143` studies across `157` suites & `150` drift audits). Scrubbed `43` `/tmp/` + `6` `/dev/shm/` path leaks, eliminated `41` bare asserts (`0`-assert `src/suite_emol(12, 13, 14)/` verifiers & `-O`-safe test suite, `KIS-26`), harmonized `81` strict RFC-8259 per-study JSONs & `81` `ENTER-KIS-CLAIM/2.0` claims, quad-alias Merkle-sealed `95` files (`35` + `30` + `30`), and decoupled `12` governance/closure studies (`v0`, `vX`, `vY`, `vZ` per suite) `A+ -> A` (`81/81 S1_GOLD`, `54 A+ / 15 A / 12 D`, `54` `Pri >= 85`, top `EMOL12vS` `92.3`).

| Section | Contents | Primary Audience |
| :---: | :--- | :--- |
| **1** | [LLM & Autonomous Agent Parsing Guide](#1-llm--autonomous-agent-parsing-guide) — Tiered cold-start protocol, directory tree, JSON/JSONL schemas, invariants, CLI/`jq`/SQLite recipes | LLMs, Agents, Tooling |
| **2** | [Matrix of Studies vs. Gradings (`10,143` Studies × `157` Suites)](#2-matrix-of-studies-vs-gradings-10143-studies--157-suites) — `S1`–`S5` × `A+`–`X` matrix, priority bands, complete `157`-suite table | Humans & LLMs |
| **3** | [Most Promising Findings (Top 40)](#3-most-promising-findings-top-40) — Deterministic Top 40 leaderboard (`92.3`–`94.4` across `22` suites), suite breakthroughs, `S1_GOLD × D` firewalls | Researchers & LLMs |
| **4** | [Most Remarkable `enter-connections v2.0.0` Results](#4-most-remarkable-enter-connections-v200-results) — KG scale, Top 20 `K1_ESTABLISHED` hubs, all `20` Bridges, `160` contradictions, Top 15 hypotheses | Synthesis & Discovery |
| **5** | [Suite Directory & Release Audit Trail (`v1.0.0`–`v154.0.0`)](#5-suite-directory--release-audit-trail-v100v15400) — Canonical suite anchors & `DRIFT-01`–`DRIFT-150` provenance | Audits & CI Tests |

## 1. LLM & Autonomous Agent Parsing Guide

### 1.1 Tiered Cold-Start Reading Protocol (Read in Order)

To minimize token cost and eliminate stale prose drift, autonomous agents should ingest the repository strictly in this order:

| Tier | Artifact Path | Format | Size | Records / Role |
| :---: | :--- | :---: | :---: | :--- |
| **T0** | `README.md` (YAML block) | YAML | ~3 KB | Authoritative live manifest (`version`, counts, paths, invariants) |
| **T0** | `connections/llm_exports/json/programme_context_bundle.json` | JSON | 85.3 KB | Single-file pre-packed LLM context bundle for the entire programme |
| **T0** | `connections/llm_exports/FULL_PROGRAMME_OVERVIEW.md` | MD | 870 B | Compact narrative + structured overview (`58` export files in `connections/llm_exports/`) |
| **T1** | `results/grader/finding_grades_all_10143_studies.json` | JSON | 6.62 MB | `10,143` findings with `finding_tier`, `composite_priority_score`, flags, `claim_summary` |
| **T1** | `results/grader/study_grades_10143.json` | JSON | 5.73 MB | `10,143` studies with `rigor_tier`, `rigor_score`, `bot_miss_count`, `conflation_fixed` |
| **T1** | `connections/databases/build/enter_kg.sqlite` | SQLite | 6.94 MB | Indexed KG (`7,600` nodes, `32,694` edges, `13,148` overlaps, FTS5 search) |
| **T1** | `connections/knowledge/connections.jsonl` | JSONL | 872.1 KB | `749` cross-suite links (`106 K1_ESTABLISHED`, decoupled `E` & `P` scores) |
| **T1** | `connections/knowledge/insights.jsonl` | JSONL | 33.7 KB | `20` Scientific Bridges (`BRIDGE-001`–`BRIDGE-020`) with causal ceilings |
| **T1** | `connections/knowledge/contradictions.jsonl` | JSONL | 98.2 KB | `160` preserved tensions (`automatic_resolution: false`, `4` KIS 2.0 axes) |
| **T1** | `connections/knowledge/hypotheses.jsonl` | JSONL | 46.1 KB | `53` testable hypotheses (`36` `PRIORITIZED`, `17` `PROPOSED`) |
| **T1** | `results/grader/legacy_drift_audit.json` | JSON | 211.8 KB | `140` forensic audit entries (`DRIFT-01`–`DRIFT-140`) |
| **T2** | `results/<SUITE>/studies/<STUDY_ID>.json` | JSON | varies | Full per-study metrics, datasets, `bot_miss_tokens`, and `audit_reconciliation` |
| **T2** | `results/<SUITE>/ENTER_SHA256_MANIFEST.json` | JSON | varies | `ENTER-SHA256-MANIFEST/2.0` Merkle root and file-level SHA-256 digests |

### 1.2 Repository Topology & Deterministic Naming Conventions

```text
enter-conjectures/
├── README.md                              # ENTER-AGENT-README/2.3 live manifest + matrices + Top 40 + KG highlights
├── integration/enter_ec.lock.json         # Ecosystem version & Merkle lockfile
├── src/
│   ├── enter_conjectures/                 # Package registry (__version__, __grader_version__, __suites__)
│   ├── enter_conjectures_grader/          # Decoupled 2-axis grader (v2.138.0; CLI: enter-grade)
│   ├── enter_connections/                 # Knowledge-graph & bridge engine (v2.0.0; CLI: enter-connect)
│   └── suite_<name>/                      # Self-contained suite pipelines (0 bare asserts, 0 path leaks)
├── studies/
│   ├── run_grader.py                      # Canonical grader runner (`PYTHONPATH=src python3 studies/run_grader.py run`)
│   └── run_connections.py                 # Canonical KG runner (`rebuild` / `verify`)
├── results/
│   ├── grader/                            # Master grades JSON/CSV (10,143 studies), drift audit, master report
│   └── <SUITE>/                           # Master ledger, studies/*.json, *_claims.jsonl, figures/, SHA256 manifests
├── connections/
│   ├── knowledge/                         # Canonical JSONL tables + kis_validation_report.json + sync_state.json
│   ├── databases/build/                   # enter_kg.sqlite + enter_kg.graphml
│   ├── llm_exports/                       # Pre-chunked Markdown + JSON packs (programme + per-gene files)
│   └── reports/                           # Human-readable synthesis & gene dossiers
├── docs/                                  # Suite master summaries & forensic AUDIT_<SUITE>_v<N>.md logs
├── notebooks/                             # Path-scrubbed Colab/Jupyter notebooks
└── tests/<SUITE>/                         # Dual-mode (-O safe) regression suites
```

**Canonical ID Grammar (Zero Guesswork for Parsers):**
- **Study IDs:** `<SUITE>v<SLOT>` (e.g., `CONN26vB`, `EMOL11vK`, `083FvQ`) or `<SUITE><NNN>` (e.g., `jMolPSY204`, `jMolPSY401`, `rHMed190`, `rNutr095`, `rOnc015`).
- **Claims / Bridges / Hypotheses / Audits:** `CLM-<STUDY_ID>-001` · `BRIDGE-001`–`BRIDGE-020` · `HYP-EC-0001`–`HYP-EC-0053` · `DRIFT-01`–`DRIFT-140` · `LINK-01`–`LINK-25`.
- **Missingness Tokens:** Typed `bot_MISS[<REASON_CODE>]` strings (never `0`, `0.0`, or `NaN`).

### 1.3 Live Schema Quick-Reference (Primary JSON & JSONL Keys)

| File | Root Container | Verified Core Fields |
| :--- | :---: | :--- |
| `results/grader/study_grades_10143.json` | `.studies[]` | `study_id`, `suite`, `cohort_wave`, `title`, `execution_status`, `audit_status`, `rigor_tier`, `rigor_score`, `rigor_breakdown`, `bot_miss_count` |
| `results/grader/finding_grades_all_10143_studies.json` | `.findings[]` | `finding_id`, `study_id`, `suite`, `cohort_wave`, `claim_summary`, `finding_tier`, `finding_tier_label`, `causal_genetic_flag`, `confounder_flag`, `intervention_flag` |
| `connections/knowledge/connections.jsonl` | JSONL row | `connection_id`, `algorithm_id`, `connection_type`, `title`, `entities`, `supporting_studies`, `supporting_suites`, `supporting_claims`, `evidence_score`, `priority_score` |
| `connections/knowledge/insights.jsonl` | JSONL row | `insight_id`, `title`, `category`, `summary`, `supporting_claims`, `supporting_studies`, `contradictory_findings`, `alternative_explanations`, `missing_evidence`, `evidence_tier` |
| `connections/knowledge/contradictions.jsonl` | JSONL row | `tension_id`, `entity`, `claim_a`, `claim_b`, `classification`, `kis20_epistemic_axis`, `description`, `resolution_status`, `possible_explanations`, `automatic_resolution` |
| `connections/knowledge/hypotheses.jsonl` | JSONL row | `hypothesis_id`, `title`, `status`, `origin`, `supporting_evidence`, `alternative_explanations`, `falsification_criteria`, `causal_status`, `evidence_tier`, `priority_score` |

### 1.4 Non-Negotiable Agent Invariants (`ENTER-SIS 4.4 + ENTER-KIS 2.0`)

1. **Decoupled Two-Axis Grading:** Never collapse Methodological Rigor (`S1_GOLD`–`S5_STAGED_ONLY`) into Empirical Outcome (`A+`–`X`). An `S1_GOLD × D` study is a high-rigor falsification, not a failed run.
2. **Zero-Imputation (`MISSING_AS_ZERO=false`):** Never coerce missing cohorts, unmapped probes, or deferred Colab contracts into `0`. Preserve all `1359` `bot_MISS` records verbatim.
3. **Contradiction Preservation (`automatic_resolution=false`):** Never silently average or resolve any of the `160` contradictions in `connections/knowledge/contradictions.jsonl`; always cite `kis20_epistemic_axis`.
4. **Dual-Mode `-O` Safety & Strict RFC-8259 JSON:** Zero bare `assert` invariants in production code/tests (`python3 -O` safe) and zero `NaN`/`Infinity` tokens in JSON (`allow_nan=False`).

### 1.5 Deterministic CLI, `jq` & SQLite Query Recipes

```bash
# 1. Re-run full decoupled grader (10,143 studies across 157 suites)
PYTHONPATH=src python3 studies/run_grader.py run

# 2. Rebuild and verify enter-connections v2.0.0 knowledge graph (30/30 KIS PASS)
PYTHONPATH=src python3 studies/run_connections.py rebuild && PYTHONPATH=src python3 studies/run_connections.py verify

# 3. Extract the Top 40 most promising findings as compact JSON
jq '[.findings[]] | sort_by(-.composite_priority_score, .study_id) | .[:40] | map({study_id, suite, finding_tier, priority: .composite_priority_score, claim: .claim_summary})' results/grader/finding_grades_all_10143_studies.json

# 4. Extract Top 20 K1_ESTABLISHED cross-suite connections
jq -s '[.[] | select(.tier == "K1_ESTABLISHED")] | sort_by(-.evidence_score, -.priority_score) | .[:20] | map({connection_id, algorithm_id, evidence_score, priority_score, title})' connections/knowledge/connections.jsonl

# 5. Query the SQLite Knowledge Graph directly (zero dependencies)
sqlite3 connections/databases/build/enter_kg.sqlite "SELECT name FROM sqlite_master WHERE type='table';"
```

## 2. Matrix of Studies vs. Gradings (`10,143` Studies × `157` Suites)

Computed live from `results/grader/study_grades_10143.json` and `results/grader/finding_grades_all_10143_studies.json` (`enter-conjectures-grader v2.138.0`). Programme mean rigor = **`97.90`**; mean composite priority = **`84.30`**.

### 2.1 Programme-Wide Methodological Rigor (`S1`–`S5`) × Finding Tier (`A+`–`X`) Matrix

| Rigor Tier | `A+` | `A` | `B` | `C` | `D` | `M` | `U` | `X` | Row Total | Share |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`S1_GOLD`** | **6,110** | 1,598 | 848 | 81 | **1,268** | 22 | 22 | 20 | **`9,969`** | `98.3%` |
| **`S2_HIGH`** | **17** | 18 | 34 | 40 | **11** | 17 | 3 | 0 | **`140`** | `1.4%` |
| **`S3_STANDARD`** | 0 | 0 | 0 | 3 | **1** | 1 | 1 | 0 | **`6`** | `0.1%` |
| **`S4_EXPLORATORY`** | 0 | 0 | 0 | 0 | 0 | 11 | 1 | 0 | **`12`** | `0.1%` |
| **`S5_STAGED_ONLY`** | 0 | 0 | 0 | 0 | 0 | 16 | 0 | 0 | **`16`** | `0.2%` |
| **Total (`157` suites)** | **`6,127`** | **`1,616`** | **`882`** | **`124`** | **`1,280`** | **`67`** | **`27`** | **`20`** | **`10,143`** | **`100.0%`** |

### 2.2 Decoupled Grading Axis Legend

| Axis | Tier | Operational Definition |
| :--- | :---: | :--- |
| **Methodological Rigor** | **`S1_GOLD`** | Live public-data execution, strict FDR/statistical controls, zero synthetic biological observations, Merkle SHA-256 sealed, dual-mode tested (`9,969` / `98.3%`) |
| **Methodological Rigor** | **`S2_HIGH`** | Live public-data execution with minor residual metadata/coverage caveats (`140` / `1.4%`) |
| **Methodological Rigor** | **`S3`–`S5`** | Standard, exploratory, or staged-only contracts preserved transparently (`34` / `0.3%`) |
| **Finding Outcome** | **`A+`** | Replicated, cross-modal, or FDR-surviving primary discovery with causal/mechanistic triangulation (`6,127` / `60.4%`) |
| **Finding Outcome** | **`A`** | Strong empirical validation, governance/calibration certification, or bounded-scope replication (`1,616` / `15.9%`) |
| **Finding Outcome** | **`B`** | Context-dependent, compartment-restricted, or composition-attenuated finding (`882` / `8.7%`) |
| **Finding Outcome** | **`C`** | Nominal or exploratory signal not surviving strict multiplicity correction (`124` / `1.2%`) |
| **Finding Outcome** | **`D`** | Rigorous empirical falsification or bounded null (`1,280` / `12.6%`; `1,268` at `S1_GOLD`) |
| **Finding Outcome** | **`M` / `U` / `X`** | Missing/deferred stream (`M`: `67`), underpowered/indeterminate (`U`: `27`), or confounded/quarantined (`X`: `20`) |

### 2.3 Composite Priority Score Band Distribution (`>= 85.0`)

| Priority Band | Studies | Share of Corpus (`10,143`) | Dominant Composition |
| :--- | :---: | :---: | :--- |
| **`>= 92.0` (Apex Flagship)** | **`88`** | `0.9%` | Multi-ancestry LD/fine-mapping, human RCTs, pharmacogenomics, `EMOL12`–`14`, `SymMap`, `pttChiMed`, `rAging`, `jGeroSci`, `jMolPSY` & ClinVar/IMPC triangulation |
| **`90.0 – 91.9` (Tier-1 Flagship)** | **`1,057`** | `10.4%` | `EMOL12`–`14`, `SymMap`, `pttChiMed`, `rAging`, `jGeroSci`, `jMolPSY`, `EMOL01`–`EMOL11`, `CONN08`–`CONN31` & `rOnc`/`rNutr`/`rHMed`/`rDrugN` |
| **`88.0 – 89.9` (High-Priority)** | **`314`** | `3.1%` | Cross-cohort replication, `enter-genomics` 11-package validations, FAERS True-PS & ethnopharmacology audits |
| **`85.0 – 87.9` (Core Promising)** | **`4,766`** | `47.0%` | Replicated `S1_GOLD × A+` findings + `91` high-impact `S1_GOLD × D` falsifications |
| **Total `>= 85.0`** | **`6,225`** | **`61.4%`** | **`6,208` `S1_GOLD` / `17` `S2_HIGH` · `6,126` `A+` / `8` `A` / `91` `D`** |

### 2.4 Master 157-Suite Machine-Indexable Registry (10,143 Studies)

| Suite | Studies | `S1_GOLD` | `S2`–`S5` | `A+` | `A` | `B` | `C` | `D` | `M/U/X` | `Pri>=85` | Mean Rigor | Mean Pri | Top Study (Pri) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`011C`** | 25 | 25 | 0 | 16 | 0 | 6 | 0 | 3 | 0 | **16** | 97.8 | 83.6 | `011CvW` (87.8) |
| **`011D`** | 33 | 29 | 4 | 15 | 0 | 14 | 0 | 4 | 0 | **15** | 94.8 | 80.1 | `011DvY` (87.8) |
| **`011E`** | 60 | 58 | 2 | 28 | 0 | 24 | 0 | 8 | 0 | **28** | 94.4 | 80.1 | `011EvT` (87.8) |
| **`074D`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 100.0 | 87.8 | `074DvF` (87.8) |
| **`082A`** | 6 | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | **6** | 100.0 | 87.8 | `082AvG` (87.8) |
| **`083D`** | 8 | 7 | 1 | 4 | 3 | 0 | 0 | 0 | 1 | **5** | 96.4 | 81.7 | `083DvG` (88.9) |
| **`083E`** | 12 | 7 | 5 | 2 | 2 | 0 | 0 | 4 | 4 | **2** | 89.2 | 72.2 | `083EvK` (88.9) |
| **`083F`** | 20 | 20 | 0 | 10 | 0 | 1 | 4 | 3 | 2 | **11** | 95.2 | 82.4 | `083FvS` (94.4) |
| **`083G`** | 20 | 20 | 0 | 4 | 0 | 6 | 3 | 0 | 7 | **4** | 94.3 | 70.9 | `083GvN` (92.0) |
| **`083H`** | 24 | 19 | 5 | 5 | 8 | 1 | 6 | 1 | 3 | **4** | 89.1 | 77.3 | `083HvU` (90.9) |
| **`084C`** | 20 | 20 | 0 | 15 | 0 | 2 | 0 | 2 | 1 | **15** | 97.9 | 83.9 | `084CvT` (87.8) |
| **`084D`** | 40 | 40 | 0 | 35 | 0 | 1 | 0 | 0 | 4 | **35** | 98.8 | 83.9 | `084DvZ` (87.8) |
| **`084E`** | 40 | 36 | 4 | 20 | 9 | 9 | 0 | 2 | 0 | **20** | 94.3 | 81.1 | `084EvP` (87.8) |
| **`086S`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 98.6 | 87.7 | `086SvE` (87.8) |
| **`087G`** | 13 | 13 | 0 | 9 | 0 | 3 | 0 | 1 | 0 | **9** | 98.9 | 84.2 | `087GvK` (87.8) |
| **`091J`** | 25 | 25 | 0 | 15 | 0 | 7 | 0 | 3 | 0 | **15** | 98.6 | 83.3 | `091JvV` (87.8) |
| **`091K`** | 25 | 25 | 0 | 15 | 0 | 6 | 0 | 1 | 3 | **15** | 98.3 | 80.2 | `091KvW` (87.8) |
| **`091L`** | 25 | 25 | 0 | 14 | 0 | 9 | 0 | 2 | 0 | **14** | 98.0 | 82.4 | `091LvW` (87.8) |
| **`094I`** | 13 | 13 | 0 | 4 | 0 | 6 | 0 | 1 | 2 | **4** | 96.4 | 75.6 | `094IvK` (87.8) |
| **`102B`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 94.4 | 87.6 | `102BvC` (87.8) |
| **`102C`** | 3 | 3 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | **3** | 95.3 | 87.6 | `102CvG` (87.8) |
| **`102D`** | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | **2** | 96.5 | 87.7 | `102DvD` (87.8) |
| **`102E`** | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | **2** | 93.0 | 87.5 | `102EvB` (87.5) |
| **`103B`** | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | **0** | 74.0 | 46.7 | `103BvI` (46.7) |
| **`103E`** | 7 | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | **7** | 97.0 | 87.7 | `103EvF` (87.8) |
| **`104A`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 100.0 | 87.8 | `104AvE` (87.8) |
| **`104B`** | 25 | 25 | 0 | 14 | 0 | 7 | 0 | 4 | 0 | **14** | 96.4 | 82.8 | `104BvU` (87.8) |
| **`104C`** | 27 | 27 | 0 | 9 | 0 | 10 | 0 | 5 | 3 | **9** | 97.2 | 77.7 | `104CvY` (87.8) |
| **`104D`** | 27 | 27 | 0 | 11 | 0 | 7 | 0 | 7 | 2 | **11** | 95.4 | 79.8 | `104DvZ` (87.8) |
| **`105A`** | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | **5** | 93.0 | 87.5 | `105AvE` (87.5) |
| **`105B`** | 25 | 25 | 0 | 14 | 0 | 10 | 0 | 1 | 0 | **14** | 97.5 | 82.1 | `105BvX` (87.8) |
| **`106A`** | 6 | 6 | 0 | 4 | 2 | 0 | 0 | 0 | 0 | **4** | 94.0 | 84.7 | `106AvE` (87.8) |
| **`106B`** | 25 | 25 | 0 | 8 | 0 | 16 | 0 | 1 | 0 | **8** | 98.0 | 79.0 | `106BvX` (87.8) |
| **`107A`** | 6 | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | **6** | 97.7 | 87.7 | `107AvF` (87.8) |
| **`107B`** | 36 | 36 | 0 | 32 | 0 | 2 | 0 | 2 | 0 | **32** | 93.0 | 86.3 | `107BvZ` (87.5) |
| **`108B`** | 12 | 5 | 7 | 2 | 0 | 2 | 8 | 0 | 0 | **2** | 86.8 | 66.4 | `108BvF` (87.4) |
| **`108Cv`** | 20 | 17 | 3 | 1 | 11 | 0 | 7 | 0 | 1 | **1** | 89.7 | 72.7 | `108CvH` (87.5) |
| **`108Dv`** | 20 | 17 | 3 | 3 | 2 | 4 | 11 | 0 | 0 | **3** | 92.1 | 69.5 | `108DvT` (89.9) |
| **`108Ev`** | 20 | 18 | 2 | 0 | 4 | 7 | 6 | 2 | 1 | **0** | 90.9 | 70.4 | `108EvD` (80.0) |
| **`108F`** | 20 | 15 | 5 | 6 | 2 | 0 | 8 | 2 | 2 | **6** | 91.7 | 72.8 | `108FvR` (91.6) |
| **`108G`** | 20 | 20 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | **6** | 93.7 | 77.6 | `108GvJ` (88.9) |
| **`108Hv`** | 26 | 14 | 12 | 0 | 1 | 10 | 10 | 5 | 0 | **0** | 86.5 | 66.8 | `108HvJ` (78.4) |
| **`108I`** | 20 | 17 | 3 | 4 | 5 | 3 | 5 | 1 | 2 | **4** | 90.0 | 75.3 | `108IvS` (93.9) |
| **`108J`** | 33 | 33 | 0 | 9 | 11 | 8 | 0 | 4 | 1 | **9** | 92.9 | 77.7 | `108JvZ` (87.8) |
| **`109A`** | 24 | 24 | 0 | 2 | 5 | 9 | 7 | 0 | 1 | **2** | 93.4 | 72.1 | `109AvX` (87.8) |
| **`109B`** | 12 | 12 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | **5** | 94.2 | 80.6 | `109BvD` (90.9) |
| **`109C`** | 24 | 24 | 0 | 6 | 8 | 7 | 3 | 0 | 0 | **6** | 95.1 | 78.4 | `109CvP` (91.6) |
| **`109D`** | 12 | 12 | 0 | 5 | 5 | 2 | 0 | 0 | 0 | **6** | 95.0 | 84.2 | `109DvL` (91.9) |
| **`109E`** | 24 | 18 | 6 | 5 | 14 | 3 | 0 | 1 | 1 | **5** | 91.2 | 78.1 | `109EvX` (87.8) |
| **`109F`** | 25 | 25 | 0 | 23 | 0 | 0 | 0 | 2 | 0 | **24** | 99.2 | 87.9 | `109FvR` (92.3) |
| **`110A`** | 13 | 3 | 10 | 4 | 1 | 0 | 3 | 1 | 4 | **4** | 81.4 | 67.0 | `110AvL` (87.8) |
| **`110B`** | 13 | 6 | 7 | 2 | 2 | 2 | 1 | 5 | 1 | **2** | 85.2 | 73.8 | `110BvL` (87.5) |
| **`110C`** | 13 | 6 | 7 | 5 | 6 | 0 | 0 | 1 | 1 | **5** | 87.5 | 78.6 | `110CvK` (87.5) |
| **`110D`** | 13 | 6 | 7 | 5 | 0 | 3 | 4 | 1 | 0 | **5** | 86.5 | 74.0 | `110DvL` (87.5) |
| **`110E`** | 33 | 28 | 5 | 11 | 0 | 10 | 0 | 8 | 4 | **11** | 92.4 | 75.1 | `110EvZ` (87.8) |
| **`110F`** | 33 | 29 | 4 | 19 | 3 | 7 | 0 | 0 | 4 | **19** | 94.4 | 78.9 | `110FvZ` (87.8) |
| **`110G`** | 13 | 8 | 5 | 3 | 0 | 10 | 0 | 0 | 0 | **3** | 92.1 | 75.3 | `110GvL` (87.8) |
| **`110H`** | 36 | 29 | 7 | 10 | 3 | 22 | 0 | 0 | 1 | **10** | 92.4 | 75.3 | `110HvY` (87.8) |
| **`111A`** | 13 | 7 | 6 | 7 | 0 | 5 | 0 | 1 | 0 | **7** | 89.1 | 79.4 | `111AvL` (87.8) |
| **`111B`** | 12 | 2 | 10 | 4 | 1 | 0 | 6 | 0 | 1 | **4** | 83.3 | 68.2 | `111BvL` (87.8) |
| **`111C`** | 17 | 17 | 0 | 9 | 0 | 4 | 0 | 2 | 2 | **9** | 99.2 | 80.4 | `111CvM` (90.0) |
| **`111D`** | 24 | 24 | 0 | 14 | 0 | 9 | 0 | 0 | 1 | **14** | 98.2 | 81.7 | `111DvS` (90.0) |
| **`112A`** | 33 | 30 | 3 | 11 | 5 | 11 | 0 | 5 | 1 | **11** | 93.3 | 77.8 | `112AvW` (87.8) |
| **`112B`** | 17 | 17 | 0 | 7 | 0 | 8 | 0 | 2 | 0 | **7** | 96.4 | 79.7 | `112BvO` (87.8) |
| **`112C`** | 33 | 31 | 2 | 9 | 1 | 21 | 0 | 1 | 1 | **9** | 92.7 | 75.5 | `112CvY` (87.8) |
| **`112D`** | 33 | 31 | 2 | 9 | 3 | 20 | 0 | 0 | 1 | **9** | 95.3 | 76.4 | `112DvY` (87.8) |
| **`113A`** | 53 | 51 | 2 | 27 | 0 | 21 | 0 | 4 | 1 | **27** | 94.1 | 79.2 | `113AvY` (87.8) |
| **`113B`** | 13 | 13 | 0 | 7 | 3 | 1 | 0 | 2 | 0 | **7** | 95.5 | 82.9 | `113BvL` (87.8) |
| **`113C`** | 53 | 53 | 0 | 41 | 0 | 0 | 6 | 2 | 4 | **41** | 98.5 | 82.7 | `113CvY` (90.3) |
| **`ASD`** | 500 | 500 | 0 | 459 | 15 | 18 | 0 | 8 | 0 | **460** | 99.7 | 87.2 | `ASD329` (90.3) |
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
| **`CONN06`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 100.0 | 87.5 | `CONN06vE` (90.3) |
| **`CONN06B`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 96.9 | 88.0 | `CONN06BvB` (92.3) |
| **`CONN06C`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 100.0 | 87.6 | `CONN06CvD` (92.3) |
| **`CONN07A`** | 25 | 25 | 0 | 22 | 0 | 0 | 0 | 3 | 0 | **22** | 100.0 | 87.4 | `CONN07AvW` (90.3) |
| **`CONN08`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 93.9 | 83.4 | `CONN08vD` (90.0) |
| **`CONN09`** | 7 | 7 | 0 | 6 | 0 | 1 | 0 | 0 | 0 | **6** | 97.0 | 86.3 | `CONN09vE` (92.3) |
| **`CONN10`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 96.9 | 85.7 | `CONN10vC` (92.3) |
| **`CONN11`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 95.9 | 85.7 | `CONN11vE` (90.3) |
| **`CONN12`** | 7 | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | **7** | 100.0 | 88.5 | `CONN12vB` (92.3) |
| **`CONN13`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 97.9 | 86.2 | `CONN13vD` (92.3) |
| **`CONN14`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 98.4 | 86.6 | `CONN14vF` (87.8) |
| **`CONN15`** | 7 | 7 | 0 | 5 | 0 | 0 | 0 | 2 | 0 | **5** | 99.0 | 85.6 | `CONN15vA` (88.3) |
| **`CONN16`** | 7 | 7 | 0 | 3 | 3 | 1 | 0 | 0 | 0 | **3** | 92.3 | 82.3 | `CONN16vC` (87.5) |
| **`CONN17`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 98.9 | 83.4 | `CONN17vD` (87.8) |
| **`CONN18`** | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | **0** | 46.0 | 40.1 | `CONN18vF` (40.4) |
| **`CONN19`** | 7 | 7 | 0 | 3 | 2 | 2 | 0 | 0 | 0 | **3** | 95.9 | 81.7 | `CONN19vF` (87.8) |
| **`CONN20`** | 7 | 7 | 0 | 2 | 3 | 2 | 0 | 0 | 0 | **2** | 94.3 | 82.1 | `CONN20vC` (90.0) |
| **`CONN21`** | 7 | 6 | 1 | 4 | 2 | 0 | 0 | 0 | 1 | **4** | 90.1 | 78.8 | `CONN21vD` (87.8) |
| **`CONN22`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 99.4 | 87.8 | `CONN22vE` (92.3) |
| **`CONN23`** | 7 | 7 | 0 | 1 | 6 | 0 | 0 | 0 | 0 | **1** | 96.6 | 80.3 | `CONN23vE` (85.8) |
| **`CONN24`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 99.4 | 85.8 | `CONN24vF` (87.8) |
| **`CONN25`** | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | **5** | 97.9 | 85.1 | `CONN25vF` (87.8) |
| **`CONN26`** | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | **6** | 99.4 | 89.0 | `CONN26vD` (92.3) |
| **`CONN27`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 97.9 | 86.2 | `CONN27vA` (92.3) |
| **`CONN28`** | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | **4** | 97.9 | 83.5 | `CONN28vE` (87.8) |
| **`CONN29`** | 7 | 7 | 0 | 5 | 1 | 1 | 0 | 0 | 0 | **5** | 99.4 | 84.8 | `CONN29vF` (87.8) |
| **`CONN30`** | 7 | 1 | 6 | 0 | 1 | 0 | 0 | 0 | 6 | **0** | 44.6 | 44.2 | `CONN30vG` (78.0) |
| **`CONN31`** | 7 | 7 | 0 | 1 | 6 | 0 | 0 | 0 | 0 | **1** | 96.6 | 79.7 | `CONN31vD` (87.8) |
| **`CROSSWALK_ENTERGENO`** | 59 | 59 | 0 | 23 | 17 | 0 | 0 | 6 | 13 | **23** | 95.9 | 82.1 | `EGC-S16-entergeno` (89.6) |
| **`EMOL01`** | 25 | 25 | 0 | 18 | 3 | 4 | 0 | 0 | 0 | **18** | 96.2 | 84.8 | `EMOL01vT` (90.0) |
| **`EMOL02`** | 27 | 27 | 0 | 20 | 5 | 1 | 0 | 1 | 0 | **20** | 99.0 | 85.7 | `EMOL02vT` (90.3) |
| **`EMOL03`** | 27 | 27 | 0 | 21 | 5 | 1 | 0 | 0 | 0 | **21** | 99.0 | 85.8 | `EMOL03vT` (90.3) |
| **`EMOL04`** | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | **20** | 97.6 | 85.3 | `EMOL04vT` (90.3) |
| **`EMOL05`** | 27 | 27 | 0 | 20 | 3 | 3 | 0 | 1 | 0 | **20** | 98.5 | 85.5 | `EMOL05vX` (90.3) |
| **`EMOL06`** | 27 | 27 | 0 | 21 | 4 | 2 | 0 | 0 | 0 | **21** | 98.6 | 85.8 | `EMOL06vX` (90.3) |
| **`EMOL07`** | 27 | 27 | 0 | 18 | 4 | 5 | 0 | 0 | 0 | **18** | 98.4 | 84.6 | `EMOL07vX` (92.3) |
| **`EMOL08`** | 27 | 27 | 0 | 18 | 5 | 4 | 0 | 0 | 0 | **18** | 98.0 | 84.4 | `EMOL08vV` (90.3) |
| **`EMOL09`** | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | **20** | 98.4 | 85.6 | `EMOL09vW` (90.3) |
| **`EMOL10`** | 27 | 27 | 0 | 19 | 4 | 4 | 0 | 0 | 0 | **19** | 98.4 | 84.9 | `EMOL10vS` (92.3) |
| **`EMOL11`** | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | **20** | 98.6 | 85.5 | `EMOL11vK` (92.3) |
| **`EMOL12`** | 27 | 27 | 0 | 17 | 6 | 0 | 0 | 4 | 0 | **17** | 99.1 | 85.4 | `EMOL12vS` (92.3) |
| **`EMOL13`** | 27 | 27 | 0 | 18 | 5 | 0 | 0 | 4 | 0 | **18** | 99.3 | 85.5 | `EMOL13vN` (90.3) |
| **`EMOL14`** | 27 | 27 | 0 | 19 | 4 | 0 | 0 | 4 | 0 | **19** | 99.6 | 86.0 | `EMOL14vN` (90.3) |
| **`ENTERGENO`** | 34 | 34 | 0 | 1 | 23 | 3 | 3 | 0 | 4 | **2** | 96.1 | 76.9 | `108EvC-entergeno` (87.8) |
| **`ENTERGENO3`** | 61 | 61 | 0 | 28 | 33 | 0 | 0 | 0 | 0 | **28** | 97.3 | 83.5 | `EGC-sci-v17X-18-entergeno` (91.9) |
| **`REV001`** | 12 | 12 | 0 | 9 | 0 | 0 | 0 | 3 | 0 | **9** | 98.2 | 86.4 | `REV001vI` (89.5) |
| **`REV001B`** | 33 | 32 | 1 | 28 | 0 | 0 | 0 | 4 | 1 | **28** | 98.8 | 86.3 | `REV001BvT` (92.3) |
| **`REV001C`** | 53 | 51 | 2 | 49 | 0 | 0 | 0 | 2 | 2 | **49** | 97.7 | 86.2 | `REV001CvU` (90.3) |
| **`REV001D`** | 79 | 79 | 0 | 68 | 0 | 0 | 0 | 7 | 4 | **68** | 99.6 | 85.8 | `REV001DvZ` (87.8) |
| **`REV001E`** | 25 | 15 | 10 | 7 | 1 | 1 | 4 | 12 | 0 | **8** | 90.4 | 78.3 | `REV001EvX` (88.3) |
| **`REV002A`** | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | **9** | 96.9 | 87.5 | `REV002AvC` (90.0) |
| **`REV002B`** | 27 | 26 | 1 | 16 | 0 | 5 | 0 | 5 | 1 | **16** | 96.3 | 83.1 | `REV002BvI` (90.3) |
| **`REV002C`** | 41 | 41 | 0 | 41 | 0 | 0 | 0 | 0 | 0 | **41** | 100.0 | 87.8 | `REV002CvK` (90.3) |
| **`EMOL12`–`EMOL14`** | `v154.0.0` | **`54`** / 81 | `EMOL12vS` | **`92.3`** | **Phase III–V `enter-mol v0.9.0` 81-Study Expansion** (`EMOL12_R1`, `EMOL13_R1`, `EMOL14_R1`, `376` cumulative `EMOL01`–`EMOL14` studies, **150-Drift Milestone**, `81/81 S1_GOLD`, `54 A+ / 15 A / 12 D`, `95` Merkle-sealed files, `DRIFT-148`–`150`): `EMOL12` (`17 A+ / 6 A / 4 D`, `4` figures: PLINDER-2026-09 leakage, PoseBusters physical validity, OMol25/OPoly26 MLIP, TorsionNet-500, ChEMBL `SEP-084` censoring, Tahoe-100M, Arc VCC-25, CPIC v1.62.0, FutureHouse `ether0`); `EMOL13` (`18 A+ / 5 A / 4 D`: OpenFE thermodynamic cycle hysteresis, PROTAC/bRo5, CycPeptMPDB, RNA/ASO bridge, FDA DILIrank 2.0, CIViC oncology combinations, SureChEMBL patent white-space, FDA Orange Book); `EMOL14` (`19 A+ / 4 A / 4 D`: covalent warhead selectivity, Diamond XChem PanDDA fragments, KLIFS cryptic pockets, COCONUT/LOTUS natural-product fibre collisions, GPCR/kinome/hERG/Nav1.5, JUMP Cell Painting, PrimeKG + SIDER 4.1 benefit-risk); and **`12` honest `Tier D` firewall falsifications (`4` per suite)** |
| **`SymMap`** | 500 | 500 | 0 | 403 | 35 | 0 | 0 | 62 | 0 | **409** | 99.7 | 87.0 | `symmap444` (92.3) |
| **`jBJCancer`** | 500 | 500 | 0 | 88 | 206 | 53 | 0 | 153 | 0 | **90** | 98.4 | 81.7 | `jBJCancer065` (90.3) |
| **`jGeroSci`** | 500 | 500 | 0 | 199 | 199 | 1 | 0 | 101 | 0 | **199** | 98.5 | 83.5 | `jGeroSci435` (90.3) |
| **`jMolPSY`** | 500 | 500 | 0 | 430 | 14 | 2 | 0 | 54 | 0 | **482** | 99.5 | 89.5 | `jMolPSY401` (92.4) |
| **`jTranslPSY`** | 500 | 500 | 0 | 245 | 110 | 71 | 0 | 74 | 0 | **245** | 92.1 | 83.2 | `jTranslPSY075` (92.0) |
| **`jnpjAging`** | 500 | 500 | 0 | 305 | 105 | 17 | 0 | 73 | 0 | **306** | 99.2 | 85.1 | `jnpjAging445` (92.3) |
| **`jnpjPONCO`** | 500 | 500 | 0 | 289 | 42 | 10 | 0 | 159 | 0 | **297** | 99.7 | 85.6 | `jnpjPONCO498` (90.3) |
| **`jnpjSCHZ`** | 500 | 500 | 0 | 462 | 16 | 0 | 0 | 22 | 0 | **473** | 99.6 | 87.5 | `jnpjSCHZ102` (92.3) |
| **`pttChiMed`** | 500 | 500 | 0 | 198 | 191 | 27 | 0 | 84 | 0 | **200** | 98.5 | 83.4 | `pttChiMed437` (90.3) |
| **`rAging`** | 500 | 500 | 0 | 140 | 174 | 139 | 0 | 47 | 0 | **146** | 98.6 | 81.7 | `rAging091` (92.3) |
| **`rBH`** | 61 | 61 | 0 | 60 | 0 | 1 | 0 | 0 | 0 | **60** | 100.0 | 88.4 | `rBH053` (89.8) |
| **`rChiMed`** | 500 | 500 | 0 | 404 | 42 | 0 | 0 | 54 | 0 | **404** | 99.7 | 86.8 | `rChiMed247` (92.3) |
| **`rDrugN`** | 53 | 53 | 0 | 48 | 0 | 0 | 0 | 5 | 0 | **49** | 97.2 | 88.6 | `rDrugN050` (92.3) |
| **`rHMed`** | 300 | 300 | 0 | 236 | 1 | 63 | 0 | 0 | 0 | **236** | 100.0 | 87.9 | `rHMed238` (92.4) |
| **`rHerbs`** | 100 | 100 | 0 | 53 | 0 | 0 | 4 | 43 | 0 | **53** | 98.4 | 85.5 | `rHerbs007` (92.4) |
| **`rNutr`** | 401 | 401 | 0 | 310 | 0 | 32 | 9 | 50 | 0 | **310** | 99.1 | 85.2 | `rNutr240` (92.3) |
| **`rOnc`** | 101 | 101 | 0 | 90 | 4 | 1 | 0 | 6 | 0 | **90** | 98.6 | 88.4 | `rOnc098` (92.3) |
| **`rSup`** | 48 | 48 | 0 | 48 | 0 | 0 | 0 | 0 | 0 | **48** | 100.0 | 89.1 | `rSup047` (92.3) |
| **`rTCM`** | 500 | 500 | 0 | 202 | 155 | 34 | 0 | 109 | 0 | **205** | 98.9 | 83.5 | `rTCM221` (92.3) |

## 3. Most Promising Findings (Top 40)

Deterministically ranked from `results/grader/finding_grades_all_10143_studies.json` by `(-composite_priority_score, -rigor_score, study_id)`. The **Top 40** span **`22` distinct suites** with Composite Priority Scores from **`94.4` down to `92.3`** (all `40/40` are `S1_GOLD × A+`).

### 3.1 Top 40 Most Promising Findings Leaderboard (Live Computed)

| Rank | Study ID | Suite | Rigor | Tier | Priority | Key Validated Finding |
| :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| 1 | **`083FvQ`** | `083F` | `S1_GOLD` | `A+` | **`94.4`** | Context-Specific Human Metformin Atlas (MILES, MASTERS, Bed-Rest, 7d Recovery) & Decoupled Organ-Chip (GSE330098) |
| 2 | **`083FvS`** | `083F` | `S1_GOLD` | `A+` | **`94.4`** | Human Randomized Arterial Quercetin Trial (GSE278420 Exact 924 Randomization) & Reconciled GTEx v8 3-Artery Baseline |
| 3 | **`083FvA`** | `083F` | `S1_GOLD` | `A+` | **`94.1`** | SRL Isoform Usage (ENST00000399609/537996/572111), Calcium Handling (M11), Aging & Resistance Training |
| 4 | **`108IvS`** | `108I` | `S1_GOLD` | `A+` | **`93.9`** | Cross-Modal Platform-Invariant Multi-Omic Resilience Predictor (Molecular_Resilience_Score_v2) |
| 5 | **`083FvT`** | `083F` | `S1_GOLD` | `A+` | **`92.4`** | 10-Vector Skeletal Muscle Resilience Geometry Across 11 Human Cohorts (A, S, E, D, R, I1-I5) & SVD Effective Dimensionality |
| 6 | **`jMolPSY204`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.4`** | Orexin (`HCRTR1`/`HCRTR2`/`HCRT`) Dual-Receptor Antagonist (`DORA`) Structural & Pharmacovigilance Audit |
| 7 | **`jMolPSY288`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.4`** | Antagonistic Pleiotropy Audit: Early-Life Fertility (`AFB`/`NEB`) vs. Late-Life Alzheimer's, CAD & Longevity (`enter_ldsc` & `enter_mr`) |
| 8 | **`jMolPSY401`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.4`** | Opioid Receptor Family (`OPRM1`, `OPRK1`, `OPRD1`, `OPRL1`) Biased Agonism, Respiratory Depression & Kappa-Antagonist Antidepressant Genetic |
| 9 | **`rHMed190`** | `rHMed` | `S1_GOLD` | `A+` | **`92.4`** | Immune-Checkpoint Inhibitor (`PDCD1`/`CD274`) × Botanical Co-Administration Pharmacovigilance & Transcriptomic Antagonism Audit |
| 10 | **`rHMed195`** | `rHMed` | `S1_GOLD` | `A+` | **`92.4`** | Polyherbal Stack Synergy vs. Antagonism Modeling (`Ashwagandha + L-Theanine + Lemon Balm`, `Turmeric + Piperine`, `Berberine + Milk Thistle` |
| 11 | **`rHMed238`** | `rHMed` | `S1_GOLD` | `A+` | **`92.4`** | Single-Cell Perturbation Synergy & Antagonism Matrix for Multi-Herb Formulations (Adaptogen + Nervine + Anti-Inflammatory Pairs) |
| 12 | **`rHerbs007`** | `rHerbs` | `S1_GOLD` | `A+` | **`92.4`** | Pairwise Herbal Polypharmacy Target Synergy & Antagonism Matrix |
| 13 | **`109FvR`** | `109F` | `S1_GOLD` | `A+` | **`92.3`** | 5-Ancestry Host-Modifier GWAS & AFR LD Decoupling Firewall (EBI GWAS Catalog v2 + enter_core) |
| 14 | **`CONN04CvE`** | `CONN04C` | `S1_GOLD` | `A+` | **`92.3`** | GTEx v8 Wakefield ABF + HYP-EC-0009 Prior Sweep & Ensembl 1000G Phase 3 (EUR/EAS/AFR) LD Portability Audit |
| 15 | **`CONN05CvA`** | `CONN05C` | `S1_GOLD` | `A+` | **`92.3`** | 5-Ancestry (EUR/EAS/AFR/AMR/SAS) LD Fine-Mapping Rescue of OAS1 (rs10774671) & SRL (rs6500589) |
| 16 | **`CONN06BvB`** | `CONN06B` | `S1_GOLD` | `A+` | **`92.3`** | Cross-Ancestry (1000G Phase 3 EUR vs EAS & AFR) LD Portability Audit of Flagship CONN Lead Variants |
| 17 | **`CONN06CvD`** | `CONN06C` | `S1_GOLD` | `A+` | **`92.3`** | Training enter-connections v3.0 (Proliferation Penalty, sQTL Flag, 5-Ancestry LD & FAERS Safety) via 5-Fold Stratified CV |
| 18 | **`CONN09vE`** | `CONN09` | `S1_GOLD` | `A+` | **`92.3`** | Multi-Ancestry (EUR/EAS/AFR) 1000G Phase 3 LD Fine-Mapping of STIM1/NUP153/SLC12A5 |
| 19 | **`CONN10vC`** | `CONN10` | `S1_GOLD` | `A+` | **`92.3`** | 5-Ancestry LD Portability of SIRT5 Indel (rs34942769) & Polyamine-Checkpoint QTLs |
| 20 | **`CONN12vB`** | `CONN12` | `S1_GOLD` | `A+` | **`92.3`** | Multi-Ancestry (EUR/EAS/AFR) 1000G LD Replication of BRIDGE-001 Splicing Loci |
| 21 | **`CONN13vD`** | `CONN13` | `S1_GOLD` | `A+` | **`92.3`** | ORAI1 Conditional Lead Signals (rs4760125 vs. rs7398511) 3-Ancestry LD Audit |
| 22 | **`CONN22vE`** | `CONN22` | `S1_GOLD` | `A+` | **`92.3`** | cgr-v2 Synaptic & XCI Escapee Constraint Audit (High-LOEUF-Penalty Firewall) |
| 23 | **`CONN26vB`** | `CONN26` | `S1_GOLD` | `A+` | **`92.3`** | Live IMPC Mammalian Knockout Phenotype Matrix (24 Orthologs) vs. Human gnomAD v4.1 LOEUF |
| 24 | **`CONN26vC`** | `CONN26` | `S1_GOLD` | `A+` | **`92.3`** | Mendelian Pathogenicity Stratification & Cross-Species Counterexample Audit |
| 25 | **`CONN26vD`** | `CONN26` | `S1_GOLD` | `A+` | **`92.3`** | Composite ClinVar + gnomAD LOEUF Safety Firewall vs. ClinicalTrials.gov v2 Attrition |
| 26 | **`CONN27vA`** | `CONN27` | `S1_GOLD` | `A+` | **`92.3`** | Live PGS Catalog v1.8.6 Polygenic Score Inventory Across 7 CONN Disease Domains |
| 27 | **`EMOL07vX`** | `EMOL07` | `S1_GOLD` | `A+` | **`92.3`** | Preclinical-to-Clinical Species Transportability & Live CPIC Pharmacogenomics Pair Audit (M31 + M20) |
| 28 | **`EMOL10vS`** | `EMOL10` | `S1_GOLD` | `A+` | **`92.3`** | ClinPGx & CPIC Actionable Pharmacogenomic Dosing Guidelines & Clinical Translation Gap Audit |
| 29 | **`EMOL11vK`** | `EMOL11` | `S1_GOLD` | `A+` | **`92.3`** | LongevityMap Human Genetic Association Replication vs DrugAge Pharmacological Perturbation Bridge |
| 30 | **`EMOL12vS`** | `EMOL12` | `S1_GOLD` | `A+` | **`92.3`** | CPIC v1.62.0 (ClinPGx, Dec 2026) Actionable Gene-Drug Pair Drift & Cross-Ancestry Context-of-Use Audit |
| 31 | **`REV001BvT`** | `REV001B` | `S1_GOLD` | `A+` | **`92.3`** | Mgmt-/- DNA-Repair Gating of Mouse Liver NDMA Response (GSE332646, 213 Mice) |
| 32 | **`jMolPSY042`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | Pan-Disorder XCI Escapee Elevation (KDM6A/DDX3X/XIST) & chrX Domain Audit |
| 33 | **`jMolPSY071`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | Dense 3p21.31 Multi-Trait Colocalization & LIMD1 (BRIDGE-020) Resolution Across SCZ/BD/MDD |
| 34 | **`jMolPSY072`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | 7q22.3 (CCDC71L/PRKAR2B/PIK3CG) Vascular-Longevity-Psychiatric Pleiotropy Audit |
| 35 | **`jMolPSY080`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | APOE e4 Lifespan Cognitive Trajectory vs Non-APOE Cognitive Resilience Anchors |
| 36 | **`jMolPSY258`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | Brain Cholesterol Biosynthesis & Efflux (`APOE`/`ABCA1`/`ABCG1`/`CYP46A1`/`HMGCR`/`DHCR24`) Across AD & Psychiatry |
| 37 | **`jMolPSY296`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | `hERG` (`KCNH2`) & `SCN5A` Cardiac QT-Prolongation Safety-Margin Audit Across 40 Psychotropic Drugs (`ChEMBL` × `FAERS`) |
| 38 | **`jMolPSY346`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | `MGMT` Promoter Methylation & Temozolomide DNA-Repair Gating (`REV001BvT` Translational Extension) |
| 39 | **`jMolPSY381`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | `PGS Catalog` Psychiatric Polygenic Score Inventory & Trans-Ancestry Relative-Performance Decay Audit (`CONN27vA` Extension) |
| 40 | **`jMolPSY453`** | `jMolPSY` | `S1_GOLD` | `A+` | **`92.3`** | Senolytic Drug Targets (`BCL2`, `BCL2L1`/Bcl-xL, `BCL2L2`/Bcl-w, `SRC`, `PIK3CD`, `HSP90AA1`) vs Platelet-Thrombocytopenia Safety Window (`D |

### 3.2 Latest Major Suite Breakthroughs (`v107.0.0`–`v149.0.0`)

| Suite | Release | `Pri >= 85` / Total | Top Study | Top Pri | Flagship Breakthrough Summary |
| :--- | :---: | :---: | :--- | :---: | :--- |
| **`jMolPSY` (R2)** | `v146.0.0` | **`482`** / 500 | `jMolPSY204` | **`92.4`** | Unified **500-Study Revision-2 Molecular Psychiatry Meta-Atlas** (`jMolPSY_ALL_500_R2`, `v2.0.0`, in-place upgrade of `jMolPSY001`–`500`, `5` waves / `50` tracks, `500/500 S1_GOLD`, `430 A+ / 14 A / 2 B / 54 D`, `543` Merkle-sealed files, `DRIFT-140`): homogeneous `R2_v2.0.0` schema across `1,013` genes (`1,012/1,013` Ensembl GRCh38, `1,011/1,013` Open Targets + gnomAD v4 `LOEUF`, `1,001/1,013` GTEx v8 54-tissue CNS-vs-peripheral, `4,026` STRING v12.5 PPI edges); uniform `11/11` `enter-genomics v0.10.0` (`0` `cgr_enter.lint_file` AST violations) + `enter-mol v0.9.0`; 8-cohort live human brain GEO DL meta-analysis (`206` genes); 500-pair cross-chr firewall `Raw 0.486 -> Tissue-PC6 0.014 -> Permuted Null 0.0`; `LINK-19` `P@5/@10 = 1.0`, `AUROC = 0.8825`; `5`-Wave `LOWO-CV` `AUROC 0.8559 / Brier 0.07336` & `50`-Track `LOTO-CV` `AUROC 0.8727 / Brier 0.07138`; SQLite FTS5 KG; and **`54` honest `Tier D` firewalls (`10.8%`)** |
| **`jBJCancer`** | `v145.0.0` | **`90`** / 500 | `jBJCancer065` | **`90.3`** | Unified **500-Study Revision-8 British Journal of Cancer Pan-Oncology Meta-Atlas** (`jBJCancer001`–`500`, `5` waves / `50` tracks, `500/500 S1_GOLD`, `88 A+ / 206 A / 53 B / 153 D`, `512` Merkle-sealed files, `22` live GEO cohorts [`2,210` patients: `1,508T/702N`, `281` matched pairs, `602`-gene DL atlas, `36` SHA-256 sources], `DRIFT-139`): direct native execution of all `11/11` `enter-genomics v0.10.0` packages (`0` official `cgr_enter.ast_guard` & `0` `enter_mr` AST violations, `500/500 COMPLETE` 110-obs `enter-coloc`, `CALIBRATED/CONSISTENT` `enter-ldsc`) + `enter-mol v0.9.0` (`21` drugs × OpenFDA FAERS); 500-pair cross-chr firewall `Raw 0.9520 -> Rank+PC8 0.0000` (`20/22` cohorts PASS); strictly disjoint-patient triple CV (`1,115`→`1,095` unseen patients: `LOWO 0.7989`, `LOTO 0.8026`, `LOCO 0.8092`) & Mondrian split-conformal **`90.80% PASS`**; non-circular `LINK-25 / LINK-19` `P@5/@10/@25 = 100.0%`; 12-table SQLite FTS5 KG; and **`153` honest `Tier D` falsifications (`30.6%`)** |
| **`jTranslPSY`** | `v144.0.0` | **`245`** / 500 | `jTranslPSY001` | **`92.0`** | Unified **500-Study Revision-3 Translational Psychiatry Meta-Atlas** (`jTranslPSY001`–`500`, `5` waves / `50` tracks, `500/500 S1_GOLD`, `245 A+ / 110 A / 71 B / 74 D`, `510` Merkle-sealed files, `28` live human GEO contrasts [`0` stubs], `DRIFT-138`): direct native execution of all `11/11` `enter-genomics` packages + `enter-mol v0.9.0`; rescued `GSE68719` BA9 RNA-seq ($N=73$) & `GSE104462` ferroptosis + `9` `GSE53987` brain contrasts ($N=205$); 10-contrast human brain DL RE meta-analysis (`903/916` genes, $N=278$); 500-pair cross-chr neg-control firewall (`Raw 0.5320 -> Rank+PC6 0.0180 -> PC14 0.0260 -> Spatial 0.0000`); leak-free `9`-feature `5`-Wave `LOWO-CV` AUROC `0.9042` / Brier `0.08483` & `50`-Track `LOTO-CV` AUROC `0.9053` / Brier `0.08592` (`Sel-Risk -23.08%` @ `80%` cov, `q90=0.4711`); non-circular `LINK-25` (`P@5=60%`, `P@10=70%`, `P@25=80%`, top `SCN1A`, `GFAP`, `SCN2A`, `CACNA1A`, `GABRG2`); `210` preserved `bot_MISS[...]` tokens; 10-table SQLite FTS5 KG; and **`74` honest `Tier D` falsifications (`14.8%`)** |
| **`jnpjSCHZ`** | `v143.0.0` | **`473`** / 500 | `jnpjSCHZ102` | **`92.3`** | Unified **500-Study Revision-3 Schizophrenia Genomics & Multi-Compartment Meta-Atlas** (`jnpjSCHZ001`–`500`, `5` waves / `50` tracks, `500/500 S1_GOLD`, `462 A+ / 16 A / 22 D`, `517` Merkle-sealed files, `18/18` live `HTTP 200` GEO cohorts, `DRIFT-137`): direct native execution of all `11/11` `enter-genomics` packages + `enter-mol v0.9.0`; 10-cohort SCZ human brain meta-analysis ($n=881$, `16` BH-FDR `<0.05` genes led by `GPX4`, `PVALB`, `MRPL40`, `SLC1A3`, `STMN2`, `GLUL`, `PARP1`, `GAD1`, `CLDN5`, `HTR2A`, `NUP93`, `TNF`); 36-pair `GSE93577` DLPFC PV interneuron paired contrast (`SV2A`, `PVALB`, `DRD3`, `ATP2A2`); 8-cohort coloc/MR firewalls (`GSE4036`, `GSE61380`, `GSE66277`, `GSE73129`, `GSE56931`, `GSE75214`, `GSE5281`, `GSE36980`); `0/50` `enter_twas` correlated-Stouffer neg-control FDR, 500-pair perm `FPR=0.0580`, `5`-Wave `LOWO-CV` AUROC `0.79641` / ECE `0.017325`, `50`-Track `LOTO-CV` AUROC `0.78842` / ECE `0.018176`, 13-table SQLite FTS5 KG, and **`22` honest `Tier D` firewall falsifications (`4.4%`)** |
| **`ASD`** | `v142.0.0` | **`460`** / 500 | `ASD329` | **`90.3`** | Unified **500-Study Native `enter-genomics` R3 ASD Genomics Meta-Atlas** (`ASD001`–`500`, `6` waves / `49` tracks, `500/500 S1_GOLD`, `459 A+ / 15 A / 18 B / 8 D`, `516` Merkle-sealed files, `29` open public files, `DRIFT-136`): direct native execution of all `11/11` `enter-genomics` packages + `enter-mol v0.9.0` (`CR2` donor-clustered OLS across `42` `BrainSpan` donors, Huber IRLS coding-length residualization across `17,932` `gnomAD v4.1` genes, `HYP-EC-0009` prior-sensitivity grid, `VPVNP-Bridge-0` pure-null `PP.H4=0.0428`), `28/29` (`96.6%`) live `bot_MISS` healing (CTD `3.15M` rows, `SynGO` `1,065` annotations, `MaveDB`, `Ensembl GRCh38` microexons, `EBI GWAS v2`, `OpenFDA FAERS`, `STRING v12`), 500-panel empirical null `FPR=0.0000`, `6`-Wave `LOWO-CV` Brier `0.047396` / AUROC `0.7748`, SQLite `ENTER-KIS 2.0` 500-KG (`1,416` nodes, `4,887` edges, `P@10=100%`), and Top 50 pre-clinical targets (`CHD8`, `TBR1`, `NRXN1`, `SHANK3`, `FOXP1`; `clinical_use=BLOCKED`) |
| **`jnpjPONCO`** | `v141.0.0` | **`297`** / 500 | `jnpjPONCO148` | **`90.3`** | Unified **500-Study Quint-Century R6 Precision Oncology Meta-Atlas** (`jnpjPONCO001`–`500`, `5` waves / `50` tracks, `500/500 S1_GOLD`, `289 A+ / 42 A / 10 B / 159 D`, `514` Merkle-sealed files, `91` open public files, `24` GEO cohorts, `DRIFT-135`): 5-table SQLite FTS5 KG + `25` `LINK-25` bridges (`MET`, `TP53`, `BRCA1`, `OXPHOS`, `KRAS`, `NFKB`, `Precision@10=100%`), leak-free L2 meta-calibration (`LOTO-CV` Brier `0.172657`, AUROC `0.7650`, `-24.9%` Brier reduction, `jnpjPONCO492`), `4/6` Wave-5 live stream recoveries (`miRTarBase_2017`, `OpenFDA_Drug_Shortages`), COSMIC v3.4 / CIViC / CPIC / FAERS / HPA audits, and **`159` honest `Tier D` falsifications (`31.8%`)** |
| **`jMolPSY`** | `v138`–`v140` | **`482`** / 500 | `jMolPSY204` | **`92.4`** | Complete **500-Study Grand Unified *Molecular Psychiatry* Multi-Omic & Structural Pharmacology Meta-Atlas** (`W1`–`W5` `jMolPSY001`–`500` complete, `500/500 S1_GOLD`, `430 A+ / 14 A / 2 B / 54 D`, `532` Merkle-sealed files, `DRIFT-132`/`133`/`134`): Orexin DORA (`jMolPSY204` `92.4`), Opioid Family (`jMolPSY401` `92.4`), `KDM6A`/`DDX3X` chrX (`jMolPSY042` `92.3`), `3p21.31` `LIMD1` (`jMolPSY071` `92.3`), Wave-2 GPCRdb `349` structures + live GEO (`GSE122063`/`98793`/`53987`/`43292`) + FAERS True-PS (`CLOZAPINE 1.02x`, `SEMAGLUTIDE 1.56x`) + 200-study LOTO-CV AUROC `0.9175` (`jMolPSY190`), 5-Wave LOWO-CV AUROC `0.8779` (`jMolPSY499`), and **`54` honest `Tier D` falsifications & epistemic firewalls** |
| **`CONN24`–`CONN31`** | `v137.0.0` | **`31`** / 56 | `CONN26vB` | **`92.3`** | Wave 3 8-Suite Audit (`168` cumulative `CONN08`–`CONN31`, `50 S1_GOLD / 6 S5_STAGED_ONLY`, `31 A+ / 16 A / 3 B / 6 M`, `DRIFT-131`): STRING v12.5 `37/106` direct physical edges (`NAMPT-SIRT5 0.95`, `STIM1-ORAI1 1.00`) + Reactome `89` pathways; NIH Metabolomics Workbench `187` human disease studies (`SLC7A11` `61.0x` Cortex vs Blood); ClinVar `21,932` P/LP + IMPC `24/24` orthologs (`FBXO32`/`TRIM63` favored over `KLHL40`); PGS `74` scores + `47.1%` cis-sQTLs; ChEMBL 37 `134` sub-100nM; PRIDE v2 `60` PXDs; Europe PMC `35` PMIDs SQLite & `ENTER-KIS 2.0` 165-study Brier `0.0600`; `6` Colab contracts (`CONN30vA`–`vF`) quarantined `Tier M` |
| **`EMOL11`** | `v136.0.0` | **`20`** / 27 | `EMOL11vK` | **`92.3`** | Phase III Second Suite (`295` cumulative `EMOL01`–`EMOL11`, `27/27 S1_GOLD`, `20 A+ / 4 A / 3 B`): ProteinGym v1.3 (`217` sub + `66` indel DMS); MaveDB `18,108` `BRCA1`; SKEMPI 2.0 `7,085` mutations (`75.9%` destabilizing); B3DB (`7,807` cpds) × Broad Hub (`6,798` drugs); HAGR DrugAge (`3,423`) / GenAge (`20/27` Atlas v9); LOTUS `7.38M` NP pairs; PrimeKG-Plus (`7.68M` edges); HARIBOSS `725` RNA pockets |
| **`CONN16`–`CONN23`** | `v135.0.0` | **`23`** / 56 | `CONN22vE` | **`92.3`** | Wave 2 8-Suite Structural, Clinical & Longevity Audit (`48 S1_GOLD / 8 S4_EXPLORATORY`, `23 A+ / 19 A / 6 B / 8 M`, `DRIFT-129`): AlphaFold v4 `18/18` + Kabsch `SIRT5`/`ESR2`; ClinicalTrials.gov v2 `2,413` trials; OpenFDA FAERS True-PS `13` drugs; gnomAD v4.1 `40/48`; AnAge 14 `1,023` mammals (`R^2=0.498`); `8` empty-ChEMBL studies quarantined `Tier M` |
| **`EMOL10`** | `v134.0.0` | **`19`** / 27 | `EMOL10vS` | **`92.3`** | Phase III Opening (`27/27 S1_GOLD`, `19 A+ / 4 A / 4 B`): PoseBusters `7,695` poses (Crystal `99.2%` vs DiffDock `29.2%`); ChEMBL v37 `258` PROTAC `DC50`; Tahoe-100M × JUMP-CP (`0.50%` overlap); COVID Moonshot `50.61%` racemates; gnomAD v4.1.1 `LOEUF < 0.45`; CPIC/ClinGen/CIViC/SIDER×FAERS |
| **`CONN08`–`CONN15`** | `v133.0.0` | **`43`** / 56 | `CONN09vE` | **`92.3`** | Wave 1 8-Suite Verification (`56/56 S1_GOLD`, `43 A+ / 9 A / 2 B / 2 D`): Wakefield ABF closes `NDUFS1` & `SRL` coloc; `ATP5B->ATP5F1B` `3/3` rescue; `Tier D` falsifications `GLP1R` SN `TPM=0.0` (`CONN15vB`) & `GPR139` (`CONN15vC`); `103B` unblocked to `S1_GOLD` |
| **`EMOL05`–`EMOL09`** | `v128`–`v132` | **`97`** / 135 | `EMOL07vX` | **`92.3`** | 5-Suite `ENTER-MOL-Λ6` (`v0.9.0`, `100` SEP rules): AlphaFold DB `27/27` Atlas v9, OpenFF FEP, FDA `DILIrank 2.0`, Sanger GDSC × PRISM `24Q2`, `DrugComb v1.4`, `MoleculeACE`, `CycPeptMPDB`, `PROTAC`/glue ternary PDBs, Hansen Ames (`N-nitroso OR=6.76`), MitoCarta 3.0, CPIC PGx |
| **`EMOL01`–`EMOL04`** | `v121`–`v127` | **`79`** / 106 | `EMOL04vJ` | **`90.3`** | Foundation `enter-mol` × `enter-genomics` suites: Tsuboyama Mega-Scale (`102,524` single + `269,516` double-mutant epistasis), `334,900` Zenodo co-folding poses (`19.72%` high-`ipTM` PoseBusters fail), `BindingDB_ITC`, `933` CPIC PGx, `NCI-ALMANAC` (`56.25%` synergy flips) |
| **`rOnc` / `rNutr` / `rDrugN` / `rHMed` / `rHerbs`** | `v118`–`v125` | **`738`** / 955 | `rHMed190` | **`92.4`** | Five massive unified atlases (`101` oncology, `401` nutrition, `53` pharmacogenomics + `277,851`-spot dlPFC Visium, `300` herbal-medicine, `100` herbal-genomics; `100% S1_GOLD`, LOWO-CV AUROC `0.957`–`1.000`) |
| **`CONN07A` / `REV001E` / `109F` / `rSup` / `rBH`** | `v107`–`v112` | **`162`** / 184 | `109FvR` | **`92.3`** | Prospective `ENTER-KIS 2.0` (`AUROC=0.8403`), `21.05M` FAERS True-PS reverse-translation, `>1.08M`-cell HIV resilience, `9,422`-CS supplement genomics, and `61`-study biohacking atlas |

### 3.3 High-Value Empirical Falsifications & Epistemic Firewalls (`S1_GOLD × D`, `Pri >= 85.0`)

Programme EC-2026 preserves **`738` Tier `D` bounded nulls/falsifications** (`726` at `S1_GOLD`, including **`78` achieving `Composite Priority >= 85.0`**; showing Top 15 below):

| Study ID | Suite | Priority | Rigor | Validated Falsification / Epistemic Firewall |
| :--- | :---: | :---: | :---: | :--- |
| **`jBJCancer194`** | `jBJCancer` | **`87.3`** | `S1_GOLD` | Multi-Ancestry Immune & Epithelial Cell-Type `eQTL` Colocalization (`EBI eQTL Catalogue`) Across 18 Site-Specific Cancer GWAS (W2; TIER_D_FALSIF… |
| **`jnpjSCHZ061`** | `jnpjSCHZ` | **`87.3`** | `S1_GOLD` | Resolving GLP1R Context Tension (HYP-EC-0032): GTEx Pancreas vs BA9 Expression & eQTL Firewall — HYP-EC-0032 GLP1R tissue firewall: Pancreas=4.6… |
| **`083FvG`** | `083F` | **`85.8`** | `S1_GOLD` | CCT/TRiC Chaperonin 28-Pair Fisher-z Coordination (Donor Bootstrap CIs, Permutation Test & LOSO) — Live 083F v2.0 empirical execution (3 dataset… |
| **`ASD085`** | `ASD` | **`85.8`** | `S1_GOLD` | Bidirectional Mendelian Randomization Between ASD and Cardio-Metabolic/Lipid/Immune Traits (Wave 2, Cross-Ancestry GWAS, Fine-Mapping, TWAS/Colo… |
| **`jMolPSY013`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE: HYP-EC-0041 Empirical Test: SLC7A11-NDUFS1 Redox-OXPHOS Coupling Across MDD, SCZ & AD (T02) |
| **`jMolPSY015`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE: HYP-EC-0048 Empirical Test: CD40 Immune Costimulation x NDUFS1 Mitochondrial Crosstalk in MDD & Psychos… |
| **`jMolPSY020`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE: HYP-EC-0045 Empirical Test: SIRT5-PDCD1 Bioenergetic-Immune Checkpoint Coupling in Ageing (T02) |
| **`jMolPSY021`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE: TENS-0017 NFKB1 Epistemic Audit Across Psychiatric Cortex, Microglia, Blood & Artery Controls (T03) |
| **`jMolPSY023`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE: Mendelian Randomization Audit of the 54-Cytokine ASD Meta-Analysis via Open Targets & eQTLs (T03) |
| **`jMolPSY026`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE: Immunometabolic Biotype Replication (REV002A-C) Against Developmental Depression Trajectories (T03) |
| **`jMolPSY052`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE: HYP-EC-0039 Empirical Test: NFKB1-FOXRED2 Inflammatory-ERAD Coupling Across Brain & Plaque (T06) |
| **`jMolPSY053`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE: HYP-EC-0043 & HYP-EC-0044 Empirical Test: FOXRED2 x NDUFS1 (OXPHOS) & PDCD1 (Checkpoint) (T06) |
| **`jMolPSY056`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE: PBMC ER Stress, Inflammasome & Mitochondrial Biogenesis Audit Under Whole-Blood Quarantine (T06) |
| **`jMolPSY081`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_WEAK_GENETIC_SUPPORT: LMNA / LMNB1 Nuclear Lamina & HYP-EC-0047 (LMNA-Quiescence) Audit in Brain Ageing (T09) |
| **`jMolPSY085`** | `jMolPSY` | **`85.8`** | `S1_GOLD` | FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE: Longitudinal DNAm Atlas & Alcohol EWAS Audited for Leukocyte & Smoking Confounding (T09) |

## 4. Most Remarkable `enter-connections v2.0.0` Results

`enter-connections v2.0.0` (`ENTER-KIS 2.0`, **`30/30` KIS rules PASS**, `0` unknown-suite residuals, `0` false direct contradictions) synthesizes all `10,143` studies across `157` suites into `connections/databases/build/enter_kg.sqlite` and `enter_kg.graphml`.

### 4.1 Live Knowledge Graph & Discovery Engine Scale (`v154.0.0` vs. `v153.0.0`)

| Metric | Live Value (`v154.0.0`) | Prior (`v153.0.0`) | Artifact / Verification |
| :--- | :---: | :---: | :--- |
| **Knowledge Graph Nodes / Edges** | **`11,250`** / **`46,917`** | `11,166` / `46,748` | `connections/databases/build/enter_kg.sqlite` |
| **Dataset-Overlap Pairs** | **`16,101`** | `16,101` | Cross-suite shared public accession linkage |
| **Atomic Claims / Canonical Entities** | **`15,676`** / **`950`** | `15,541` / `950` | `connections/knowledge/claims.jsonl`, `entities.jsonl` |
| **Cross-Suite Connections Discovered** | **`812`** (`16/25` algos) | `813` (`108 K1`) | `107 K1` · `585 K2` · `89 K3` · `10 KD` · `12 KM` · `6 KX` |
| **Preserved Contradictions (`ENTER-KIS 2.0`)** | **`160`** (`0` auto-resolved) | `160` | `4` epistemic axes (`connections/knowledge/contradictions.jsonl`) |
| **Scientific Bridges (`BRIDGE-001`–`020`)** | **`20`** (`10` seed + `10` novel) | `20` | `connections/knowledge/insights.jsonl` |
| **Testable Hypotheses (`HYP-EC-*`)** | **`53`** (`34` prioritized / `19` proposed) | `53` (`32` pri) | `connections/knowledge/hypotheses.jsonl` |
| **Explicit `bot_MISS` Records** | **`1,359`** (`0` zero-imputations) | `1,359` | `connections/knowledge/missingness.jsonl` |
| **KIS Governance Validation** | **`30/30` PASS** | `30/30` PASS | `connections/knowledge/kis_validation_report.json` (`3` upstream discrepancies) |

### 4.2 Top 20 `K1_ESTABLISHED` Cross-Suite Convergence Hubs (Live Ranked)

| Connection ID | Algo | Evidence | Priority | `v2` Calib | Studies / Suites | Discovered Cross-Suite Connection |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`CONN-00723`** | `` | **`97.75`** | `83.0` | `68.2` | 6 / 5 | Knowledge-graph community #3 (**Thyroid-Metabolic Coupling (`GSE29315` × `GSE2508`): Hypothyroid Dampness vs Hyperthyroid Heat-Yi… |
| **`CONN-00695`** | `` | **`97.75`** | `75.5` | `89.9` | 8 / 7 | Co-implicated gene pair: IL7R & STIM1 across 7 suites |
| **`CONN-00704`** | `` | **`97.75`** | `75.5` | `84.4` | 6 / 6 | Co-implicated gene pair: C4A & IL7R across 6 suites |
| **`CONN-00705`** | `` | **`97.75`** | `75.5` | `77.2` | 6 / 5 | Co-implicated gene pair: BARD1 & POLE across 5 suites |
| **`CONN-00708`** | `` | **`97.75`** | `75.5` | `81.8` | 6 / 5 | Mechanism chain: LMNB1 <-> QUIESCENCE across 5 suites |
| **`CONN-00714`** | `` | **`97.75`** | `75.5` | `80.5` | 5 / 5 | Mechanism chain: CCT3 <-> CCT_TRIC across 5 suites |
| **`CONN-00013`** | `` | **`97.62`** | `73.8` | `98.7` | 24 / 10 | Shared gene CCT3 converges across 10 suites (24 studies) |
| **`CONN-00039`** | `` | **`97.61`** | `73.8` | `99.8` | 40 / 13 | Shared gene MAPK3 converges across 13 suites (62 studies) |
| **`CONN-00018`** | `` | **`97.60`** | `78.2` | `94.6` | 32 / 7 | Shared gene EPHX2 converges across 7 suites (32 studies) |
| **`CONN-00759`** | `` | **`97.59`** | `79.5` | `100.0` | 40 / 16 | Atlas v9 target ATP5F1A (tier UNKNOWN) triangulated across 66 studies |
| **`CONN-00795`** | `` | **`97.59`** | `79.0` | `100.0` | 40 / 16 | Triangulation of genetic-causal and observational evidence for ATP5F1A |
| **`CONN-00004`** | `` | **`97.59`** | `78.2` | `100.0` | 40 / 16 | Shared gene ATP5F1A converges across 16 suites (66 studies) |
| **`CONN-00706`** | `` | **`97.58`** | `75.5` | `79.8` | 6 / 5 | Mechanism chain: CCT3 <-> PROTEOSTASIS across 5 suites |
| **`CONN-00767`** | `` | **`97.58`** | `75.0` | `93.6` | 7 / 7 | Atlas v9 target JPH2 (tier UNKNOWN) triangulated across 7 studies |
| **`CONN-00804`** | `` | **`97.58`** | `74.5` | `93.8` | 7 / 7 | Triangulation of genetic-causal and observational evidence for JPH2 |
| **`CONN-00032`** | `` | **`97.58`** | `73.8` | `93.9` | 7 / 7 | Shared gene JPH2 converges across 7 suites (7 studies) |
| **`CONN-00060`** | `` | **`97.57`** | `78.2` | `99.1` | 32 / 11 | Shared gene SYN1 converges across 11 suites (32 studies) |
| **`CONN-00712`** | `` | **`97.55`** | `75.5` | `76.9` | 5 / 5 | Mechanism chain: DOHH <-> POLYAMINE_HYPUSINATION across 5 suites |
| **`CONN-00713`** | `` | **`97.55`** | `75.5` | `76.9` | 5 / 5 | Mechanism chain: ODC1 <-> POLYAMINE_HYPUSINATION across 5 suites |
| **`CONN-00769`** | `` | **`97.55`** | `75.0` | `90.0` | 6 / 6 | Atlas v9 target ATP2A1 (tier UNKNOWN) triangulated across 6 studies |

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
| **`BRIDGE-011`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`73.8`** | 6 | Data-Driven Bridge (LINK-01): Shared gene CCT3 converges across 5 suites (6 studies) |
| **`BRIDGE-012`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 20 | Data-Driven Bridge (LINK-01): Shared gene B2M converges across 8 suites (22 studies) |
| **`BRIDGE-013`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 16 | Data-Driven Bridge (LINK-01): Shared gene KCNH2 converges across 5 suites (16 studies) |
| **`BRIDGE-014`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 13 | Data-Driven Bridge (LINK-01): Shared gene ATP5F1A converges across 8 suites (13 studies) |
| **`BRIDGE-015`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`75.2`** | 6 | Data-Driven Bridge (LINK-01): Shared gene EPHX2 converges across 4 suites (6 studies) |
| **`BRIDGE-016`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`79.5`** | 13 | Data-Driven Bridge (LINK-20): Atlas v9 target ATP5F1A (tier UNKNOWN) triangulated across 13 studies |
| **`BRIDGE-017`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`79.0`** | 13 | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for ATP5F1A |
| **`BRIDGE-018`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`78.2`** | 14 | Data-Driven Bridge (LINK-01): Shared gene LMNB1 converges across 8 suites (14 studies) |
| **`BRIDGE-019`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`73.8`** | 10 | Data-Driven Bridge (LINK-01): Shared gene MAPK3 converges across 5 suites (10 studies) |
| **`BRIDGE-020`** | `NOVEL_DISCOVERED_BRIDGE` | `K1_ESTABLISHED` | **`75.2`** | 5 | Data-Driven Bridge (LINK-01): Shared gene SYN1 converges across 4 suites (5 studies) |

### 4.4 Preserved Contradictions Across `4` `ENTER-KIS 2.0` Epistemic Axes (`160` Tensions)

| `ENTER-KIS 2.0` Epistemic Axis | Count | Representative Preserved Tensions (`automatic_resolution = false`) |
| :--- | :---: | :--- |
| **`CONFOUNDER_OR_COMPARTMENT_ATTENUATION`** | **`150`** | `TENS-0004` (GENE:ABAT): ABAT shows positive support in 107AvA (107A, grade A+) but refuted/negative outcome in 107BvX…; `TENS-0005` (GENE:ATP2A2): ATP2A2 shows positive support in 084DvT (084D, grade A+) but refuted/negative outcome in CONN0… |
| **`ISOFORM_SPLICING_VS_TOTAL_MRNA`** | **`5`** | `TENS-0048` (GENE:SRL): SRL shows positive support in 083FvA (083F, grade A+) but refuted/negative outcome in 104DvU (…; `TENS-0050` (GENE:STMN2): STMN2 shows positive support in 110DvC (110D, grade A+) but refuted/negative outcome in CONN04… |
| **`METADATA_PRECEDENCE_ARTIFACT`** | **`3`** | `TENS-0001` (SRC-DISC): Upstream source discrepancy detected.; `TENS-0002` (SRC-DISC): Upstream source discrepancy detected. |
| **`ASSAY_CAPTURE_ASYMMETRY`** | **`2`** | `TENS-0032` (GENE:LINC03112): LINC03112 shows positive support in 110BvA (110B, grade A+) but refuted/negative outcome in CO…; `TENS-0085` (STUDY:083EvL): Study 083EvL (083E) documents confounder/attenuation dynamics: Suite 083E Empirical Reconcilia… |

### 4.5 Top 15 Prioritized Testable Hypotheses (`36` of `53` Prioritized)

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
| **`HYP-EC-0016`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`79.5`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-20): Atlas v9 target ATP5F1A (tier UNKNOWN) triangulated across 13 studi… |
| **`HYP-EC-0017`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`79.0`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for ATP5… |
| **`HYP-EC-0012`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`78.2`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-01): Shared gene B2M converges across 8 suites (22 studies) |
| **`HYP-EC-0013`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`78.2`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-01): Shared gene KCNH2 converges across 5 suites (16 studies) |
| **`HYP-EC-0014`** | `K1_ESTABLISHED` | `L2_OBSERVATIONAL_ASSOCIATION` | **`78.2`** | Test cross-suite mechanistic bridge: Data-Driven Bridge (LINK-01): Shared gene ATP5F1A converges across 8 suites (13 studies) |

## 5. Suite Directory & Release Audit Trail (`v1.0.0`–`v154.0.0`)

### 5.1 Canonical Suite Anchors

## Suites `EMOL12`, `EMOL13`, `EMOL14` (`EMOL12_R1`, `EMOL13_R1`, `EMOL14_R1`, `v154.0.0`, `DRIFT-148`–`DRIFT-150` · 81-Study Phase III–V `enter-mol v0.9.0` Expansion — 376 Cumulative EMOL Studies & 150-Drift Milestone)
- **Artifacts:** `src/suite_emol12/`, `src/suite_emol13/`, `src/suite_emol14/` (`0` bare asserts, `0` `/tmp/` or `/dev/shm/` leaks), `notebooks/EMOL{12,13,14}_Master_Pipeline_R1.ipynb`, `docs/EMOL{13,14}_Detailed_Summary_Report_R1.md`, `docs/AUDIT_EMOL12_EMOL14_R1_v154.md`, `results/EMOL{12,13,14}/` (`81` harmonized study JSONs, `81` `ENTER-KIS-CLAIM/2.0` claims, `4` EMOL12 figures, `95` quad-alias Merkle-sealed files), `tests/EMOL12_EMOL14/test_emol12_emol14_suites.py`.

## Suite `SymMap` (`SymMap_ALL_500_R2`, `v153.0.0`, `DRIFT-147` · 500-Study Symptom-Herb-Gene Multi-Omic & 10-Gate `enter-mol v0.9.0` Meta-Atlas — 10,000+ Study Decamillennium Milestone)
- **Artifacts:** `src/suite_symmap/` (`verify_symmap_r2.py`; `0` bare asserts, `0` `/tmp/` or `/dev/shm/` leaks), `notebooks/SymMap_ALL_500_R2_Reproducible_Notebook.ipynb`, `docs/SymMap_ALL_500_R2_Detailed_Summary_Report.md`, `docs/AUDIT_SymMap_ALL_500_R2_v153.md`, `results/SymMap/` (`500` harmonized study JSONs `symmap001`–`500`, `symmap_all500_r2_summary.json`, `4` master CSVs, `symmap_all500_r2_unified_500_kg.sqlite` `25`-table FTS5 KG, `4` figures, `500` `ENTER-KIS-CLAIM/2.0` claims, `512` quad-alias Merkle-sealed files), `tests/SymMap/test_symmap_suite.py`.

## Suite `pttChiMed` (`pttChiMed_ALL_500_R2`, `v152.0.0`, `DRIFT-146` · 500-Study Chinese Medicine Multi-Organ & `enter-mol v0.9.0` Meta-Atlas — 9,500+ Study Milestone)
- **Artifacts:** `src/suite_pttchimed/` (`verify_pttchimed_r2.py`; `0` bare asserts, `0` `/tmp/` leaks), `notebooks/pttChiMed_ALL_500_R2_Unified_001_500.ipynb`, `docs/pttChiMed_ALL_500_R2_MASTER_SUMMARY.md`, `docs/AUDIT_pttChiMed_ALL_500_R2_v152.md`, `results/pttChiMed/` (`500` harmonized study JSONs, `pttChiMed_ALL_500_R2_master_summary.json`, `2` master CSV ledgers, `pttChiMed_ALL_500_R2_kg.sqlite` `15`-table FTS5 KG, `6` figures, `500` `ENTER-KIS-CLAIM/2.0` claims, `515` quad-alias Merkle-sealed files), `tests/pttChiMed/test_pttchimed_suite.py`.

## Suite `rAging` (`rAging_ALL_R4_001_500`, `v151.0.0`, `DRIFT-145` · 500-Study Human Multi-Organ Aging & `enter-mol v0.9.0` Meta-Atlas — 9,000+ Study Milestone)
- **Artifacts:** `src/suite_raging/` (`verify_raging_r4.py`; `0` bare asserts, `0` `/tmp/` leaks), `notebooks/rAging_ALL_R4_001_500_EnterGenomics_EnterMol.ipynb`, `docs/rAging_ALL_R4_001_500_Execution_Summary_Report.md`, `docs/AUDIT_rAging_ALL_R4_v151.md`, `results/rAging/` (`500` harmonized study JSONs, `rAging_ALL_R4_001_500_Master_Summary.json`, `2` master CSV ledgers, `rAging_ALL_R4_001_500_KnowledgeGraph.sqlite` `29`-table FTS5 KG, `500` `ENTER-KIS-CLAIM/2.0` claims, `505` quad-alias Merkle-sealed files), `tests/rAging/test_raging_suite.py`.

## Suite `jGeroSci` (`jGeroSci_ALL_500_R4`, `v150.0.0`, `DRIFT-144` · 500-Study *GeroScience* Forensic True-Probe GPL & 42-Primitive Multi-Omic Meta-Atlas — v150.0.0 & 8,500+ Study Milestone)
- **Artifacts:** `src/suite_jgerosci/` (`verify_jgerosci_r4.py`; `0` bare asserts, `0` `/tmp/` leaks), `notebooks/jGeroSci_ALL_500_R4_001_500.ipynb`, `docs/jGeroSci_ALL_500_R4_Summary_Report.md`, `docs/AUDIT_jGeroSci_ALL_500_R4_v150.md`, `results/jGeroSci/` (`500` harmonized study JSONs, `jGeroSci_ALL_500_R4_summary.json`, `7` master CSVs, `jGeroSci_ALL_500_R4_KG.sqlite` `18`-table FTS5 KG, `500` `ENTER-KIS-CLAIM/2.0` claims, `510` quad-alias Merkle-sealed files), `tests/jGeroSci/test_jgerosci_suite.py`.

## Suite `rTCM` (`rTCM_ALL_500_R2`, `v149.0.0`, `DRIFT-143` · 500-Study Traditional Chinese Medicine Multi-Omics & `enter-mol v0.9.0` Meta-Atlas — 8,000+ Study & 150-Suite Milestone)
- **Artifacts:** `src/suite_rtcm/` (`verify_rtcm_r2.py`; `0` bare asserts, `0` `/tmp/` leaks), `notebooks/rTCM_ALL_500_R2_Complete_Execution.ipynb`, `docs/rTCM_ALL_500_R2_Execution_Summary.md`, `docs/AUDIT_rTCM_ALL_500_R2_v149.md`, `results/rTCM/` (`500` harmonized study JSONs, `rTCM_ALL_500_R2_master_results.json`, `rTCM_ALL_500_R2_studies_master.csv`, `rtcm_all500_r2_kg.sqlite`, `4` figures, `500` `ENTER-KIS-CLAIM/2.0` claims, `509` quad-alias Merkle-sealed files), `tests/rTCM/test_rtcm_suite.py`.

## Suite `rChiMed` (`rChiMed_ALL_500_R2`, `v148.0.0`, `DRIFT-142` · 500-Study Traditional Chinese Medicine & Molecular Resilience Meta-Atlas — 7,500+ Study Milestone)
- **Artifacts:** `src/suite_rchimed/` (`prepare_all500_r2_data.py`, `run_rchimed_all_500_r2.py`, `build_all500_r2_deliverables.py`; `0` bare asserts, `0` `/tmp/` leaks), `notebooks/rChiMed_ALL_500_R2_Unified_Pipeline.ipynb`, `docs/rChiMed_ALL_500_R2_Summary_Report.md`, `docs/AUDIT_rChiMed_ALL_500_R2_v148.md`, `results/rChiMed/` (`500` harmonized study JSONs, `rChiMed_ALL_500_R2_suite_summary.json`, `rChiMed_ALL_500_R2_master_studies.csv`, `rChiMed_ALL_500_R2_kg.sqlite`, `5` figures, `46` data files, `500` `ENTER-KIS-CLAIM/2.0` claims, `555` quad-alias Merkle-sealed files), `tests/rChiMed/test_rchimed_suite.py`.

## Suite `jnpjAging` (`jnpjAging_ALL_R3_001_500`, `v147.0.0`, `DRIFT-141` · 500-Study *npj Aging* Geroscience & Longevity Meta-Atlas — 7,000+ Study Milestone)
- **Artifacts:** `src/suite_jnpjaging/` (`prepare_r3_expanded_corpus.py`, `run_jnpjaging_all_r3_500.py`, `build_r3_500_deliverables.py`; `0` bare asserts, `0` `/tmp/` leaks), `notebooks/jnpjAging_ALL_R3_001_500.ipynb`, `docs/jnpjAging_ALL_R3_001_500_execution_summary.md`, `docs/AUDIT_jnpjAging_ALL_R3_v147.md`, `results/jnpjAging/` (`500` harmonized study JSONs, `jnpjAging_ALL_R3_500_master_results.json`, `jnpjAging_ALL_R3_500_summary.csv`, `jnpjAging_ALL_R3_500_kg.sqlite`, `6` figures, `500` `ENTER-KIS-CLAIM/2.0` claims, `512` quad-alias Merkle-sealed files), `tests/jnpjAging/test_jnpjaging_suite.py`.

## Suite `jMolPSY` Revision-2 (`jMolPSY_ALL_500_R2`, `v146.0.0`, `DRIFT-140` · 500-Study Homogeneous R2 Molecular Psychiatry Meta-Atlas)
- **Scope & Grading:** In-place Revision-2 homogenization of all `500` Molecular Psychiatry studies (`jMolPSY001`–`500`, `5` waves / `50` tracks, `1,013` unique genes: `1,012/1,013` Ensembl GRCh38, `1,011/1,013` Open Targets + gnomAD v4 `LOEUF`, `1,001/1,013` 54-tissue GTEx v8 CNS-vs-peripheral, `4,026` STRING v12.5 PPI edges; uniform `11/11` `enter-genomics v0.10.0` [`0` `cgr_enter.lint_file` AST violations] + `enter-mol v0.9.0`; 8-cohort live GEO brain DL meta-analysis [`206` genes]; SQLite FTS5 KG `jMolPSY_ALL_500_R2_KG.sqlite`; `543` Merkle-sealed files, root `6fe02358c2068d222b4d27313acc524c0fa1a5c0c76e8c96780252cd9e92a0a0`; `16` `/tmp/` path leaks scrubbed, `0` bare asserts, `0` RFC-8259 errors). Graded **`500/500 S1_GOLD`** (`430 A+ / 14 A / 2 B / 54 D`, `482` `Pri >= 85`, top `jMolPSY204` `92.4`; `10` CV/KG/capstone studies `jMolPSY100/190/200/299/300/399/400/498/499/500` decoupled to `Tier A`, preserving all `54` honest `Tier D` firewalls [`10.8%`]; 500-pair cross-chr firewall `Raw 0.486 -> Tissue-PC6 0.014 -> Permuted Null 0.0`; `LINK-19` `P@5/@10=1.0`, `AUROC=0.8825`; `LOWO-CV` `AUROC 0.8559 / Brier 0.07336`, `LOTO-CV` `AUROC 0.8727 / Brier 0.07138`).

## Suite `jBJCancer` (`jBJCancer_ALL_R8`, `v145.0.0`, `DRIFT-139` · 500-Study Revision-8 British Journal of Cancer Pan-Oncology Meta-Atlas)
- **Scope & Grading:** `500` live Pan-Oncology *British Journal of Cancer* discovery studies across `5` waves / `50` tracks (`jBJCancer001`–`500`, `22` live RMA + Rank-INT GEO cohorts [`2,210` patients: `1,508T/702N`, `281` matched biopsy pairs across 6 paired cohorts, `602`-gene DL meta-atlas, `36` SHA-256 open-access sources], direct execution of all `11/11` `enter-genomics v0.10.0` packages [`0` `cgr_enter.ast_guard` & `0` `enter_mr` AST violations, `500/500 COMPLETE` 110-obs `enter-coloc`, `CALIBRATED/CONSISTENT` `enter-ldsc`] + `enter-mol v0.9.0` [`21` oncology drugs × OpenFDA FAERS], 12-table SQLite FTS5 KG, `512` Merkle-sealed files, root `12cb3179dc93c395b857e2cf9a04cfae012adba9aaeb2354d61e855e24a3ea6c`; `500` RFC-8259 `NaN` tokens sanitized, `13` `/tmp/` path leaks scrubbed, `0` bare asserts). Graded **`500/500 S1_GOLD`** (`88 A+ / 206 A / 53 B / 153 D`, `90` `Pri >= 85`, top `jBJCancer065` `90.3`; `3` meta-synthesis/meta-audit/capstone studies `jBJCancer396/492/500` decoupled to `Tier A`, preserving all `49` `Tier B` lineage-anchor studies and all `153` honest `Tier D` falsifications [`30.60%`]; 500-pair cross-chr firewall `Raw 0.9520 -> Rank+PC8 0.0000` [`20/22` PASS], disjoint-patient triple CV `LOWO 0.7989 / LOTO 0.8026 / LOCO 0.8092`, Mondrian split-conformal `90.80% PASS`, `LINK-25 / LINK-19` `P@25=100.0%`).

## Suite `jTranslPSY` (`jTranslPSY_ALL_500_R3`, `v144.0.0`, `DRIFT-138` · 500-Study Revision-3 Translational Psychiatry Meta-Atlas)
- **Scope & Grading:** `500` live Translational Psychiatry genomics & multi-compartment discovery studies across `5` waves / `50` tracks (`jTranslPSY001`–`500`, `28` live human GEO contrasts [`0` stubs], rescued `GSE68719` BA9 RNA-seq $N=73$ & `GSE104462` ferroptosis + `9` `GSE53987` brain contrasts $N=205$, direct execution of all `11/11` `enter-genomics` packages + `enter-mol v0.9.0`, 10-contrast human brain DL RE meta-analysis [`903/916` genes, $N=278$], 10-table SQLite FTS5 KG, `210` preserved `bot_MISS[...]` tokens, `510` Merkle-sealed files, root `ab90bbe4e243ad2326ba12b701e22cef66e714c651f06861f57f080885133be8`; `11` `/tmp/` path leaks scrubbed, `0` bare asserts, `cgr_enter.ast_guard` clean). Graded **`500/500 S1_GOLD`** (`245 A+ / 110 A / 71 B / 74 D`, `245` `Pri >= 85`, top `jTranslPSY001` `92.0`; `18` CV-calibration/pytest/KG-capstone studies decoupled to `Tier A`, and all `74` honest falsifications preserved in `Tier D`; 500-pair cross-chr firewall `Raw 0.5320 -> Rank+PC6 0.0180 -> PC14 0.0260 -> Spatial 0.0000`, `5`-Wave `LOWO-CV` AUROC `0.9042` / Brier `0.08483`, `50`-Track `LOTO-CV` AUROC `0.9053` / Brier `0.08592`, non-circular `LINK-25` `P@10=70%` / `P@25=80%`).

## Suite `jnpjSCHZ` (`jnpjSCHZ_ALL_R3_001_500`, `v143.0.0`, `DRIFT-137` · 500-Study Revision-3 Schizophrenia Genomics Meta-Atlas)
- **Scope & Grading:** `500` live Schizophrenia genomics & multi-compartment discovery studies across `5` waves / `50` tracks (`jnpjSCHZ001`–`500`, `18/18` live `HTTP 200` GEO cohorts, direct execution of all `11/11` `enter-genomics` packages + `enter-mol v0.9.0`, 10-cohort SCZ human brain meta-analysis $n=881$ [`16` BH-FDR `<0.05` genes led by `GPX4` & `PVALB`], 36-pair `GSE93577` PV interneuron contrast [`SV2A`, `PVALB`, `DRD3`, `ATP2A2`], 13-table SQLite FTS5 KG, `517` Merkle-sealed files, root `e30678d755065eda0cfbcaff7f13dae5d34ffa1cc3e0f01712ead1b9fa68f9d8`; `10` `/tmp/` path leaks scrubbed, `0` bare asserts, `cgr_enter.ast_guard` clean). Graded **`500/500 S1_GOLD`** (`462 A+ / 16 A / 22 D`, `473` `Pri >= 85`, top `jnpjSCHZ102` `92.3`; `16` CV-calibration/pytest/grand-synthesis capstones decoupled to `Tier A`, and all `22` honest structural-firewall falsifications preserved in `Tier D`; `0/50` correlated-Stouffer neg-control FDR, `5`-Wave `LOWO-CV` AUROC `0.79641` / ECE `0.017325`, `50`-Track `LOTO-CV` AUROC `0.78842` / ECE `0.018176`).

## Suite `ASD` (`ASD_Suite_2026_ALL_500_R3`, `v142.0.0`, `DRIFT-136` · 500-Study Native `enter-genomics` ASD Genomics Meta-Atlas)
- **Scope & Grading:** `500` live Autism Spectrum Disorder genomics & molecular discovery studies across `6` waves / `49` tracks (`ASD001`–`500`, 100% native execution of all `11/11` `enter-genomics` packages + `enter-mol v0.9.0`, `28/29` [`96.6%`] live open-access `bot_MISS` healed leaving `1` honest unstaged GWAS sumstats study `ASD089`, `29` sealed public files, SQLite `ENTER-KIS 2.0` 500-KG with `1,416` nodes & `4,887` edges, `516` Merkle-sealed files, root `8c2f0b6b1e414701913a99d1fee07efd5899fffbfced5c36a411f93c0e59980c`; `14` path leaks scrubbed, `0` bare asserts, `cgr_enter.ast_guard` clean). Graded **`500/500 S1_GOLD`** (`459 A+ / 15 A / 18 B / 8 D`, `460` `Pri >= 85`, top `ASD329` `90.3`; `15` meta-closure/calibration/firewall capstones decoupled to `Tier A`, `17` `PARTIAL_SUPPORT` + `1` `bot_MISS` in `Tier B`, and `8` empirical falsifications in `Tier D`; `0/500` empirical null `FPR=0.0000`, `6`-Wave `LOWO-CV` Brier `0.047396` / AUROC `0.7748`, `clinical_use=BLOCKED`).

## Suite `jnpjPONCO` (`jnpjPONCO_ALL_R6`, `v141.0.0`, `DRIFT-135` · 500-Study Quint-Century R6 Precision Oncology Meta-Atlas)
- **Scope & Grading:** `500` live precision oncology studies across `5` waves / `50` tracks (`jnpjPONCO001`–`500`, `0` `bot_MISS`, `91` cumulative SHA-256-sealed open public files, `24` independent GEO cohorts, 5-table SQLite FTS5 KG, `514` Merkle-sealed files, root `7e73fc1c1b09f7667a99af702d77e410742bf0149c576f8a8d6af664f124b142`; `10` path leaks scrubbed, `1` production bare `assert` hardened, Wave 2–5 `rigor_tier` harmonized). Graded **`500/500 S1_GOLD`** (`289 A+ / 42 A / 10 B / 159 D`, `297` `Pri >= 85`, top `jnpjPONCO148`/`168`/`202`/`205`/`207`/`209`/`303`/`311`/`315`/`318`/`319`/`320` `90.3`; `10` CV-calibration/capstone governance studies decoupled to `Tier A`, and all `159` `Tier D` falsifications preserved; 50-Track LOTO-CV AUROC `0.7650`, Brier `0.172657`, `LINK-25` `Precision@10=100%`).

## Suite `jMolPSY` (`jMolPSY_R1`–`R5`, `v138.0.0`–`v140.0.0`, `DRIFT-132`–`DRIFT-134` · Complete 500-Study Grand Unified Molecular Psychiatry, Structural Pharmacology & Functional Genomics Meta-Atlas)
- **Scope & Grading:** Complete `500` integrated live studies across all 5 waves (`W1`–`W5`, `jMolPSY001`–`500`, zero pending waves; `532` Merkle-sealed files, root `891c0d8ced0ae0969be1f5f613ecf3da87fd9c20622bc02340d355cef342642f`; `60` cumulative path leaks scrubbed and `4` production bare `assert`s replaced with `RuntimeError` guards). Graded **`500/500 S1_GOLD`** (`430 A+ / 14 A / 2 B / 54 D`, `482` `Pri >= 85`, top `jMolPSY204`/`jMolPSY401` `92.4`; `11` CV/capstone studies decoupled to `Tier A`, `jMolPSY322`/`447` capped `Tier B`, and all `54` `Tier D` falsifications & epistemic firewalls preserved; Wave 2 200-study LOTO-CV AUROC `0.9175` / 5-Wave LOWO-CV AUROC `0.8779`).

## Suite `CONN24`–`CONN31` (`v137.0.0`, `DRIFT-131` · Wave 3 8-Suite, 56-Study STRING v12.5/Reactome, Metabolomics Workbench, ClinVar/IMPC, PGS/sQTL, ChEMBL 37, PRIDE/HPA, Colab High-RAM Contracts & Europe PMC / ENTER-KIS 2.0 Audit)
- **Scope & Grading:** `56` studies (`CONN24vA`–`CONN31vG`, `168` cumulative `CONN08`–`CONN31`, `76` Merkle-sealed files, `35` Europe PMC PMIDs in SQLite, `33`-node Cytoscape KG, `9` typed `bot_MISS[...]` tokens). Graded **`50 S1_GOLD / 6 S5_STAGED_ONLY`** (`31 A+ / 16 A / 3 B / 6 M`, `31` `Pri >= 85`, top `CONN26vB`/`vC`/`vD`/`CONN27vA` `92.3`; `CONN30vA`–`vF` quarantined `S5_STAGED_ONLY / Tier M`; `CONN27vD`/`CONN28vF`/`CONN29vA` capped `Tier B`).

## Suite `EMOL11` (`EMOL11_R1`, `v136.0.0`, `DRIFT-130` · Phase III Second Suite: 27 DMS/ProteinGym, MaveDB, SKEMPI 2.0, B3DB/CiPA, HAGR Longevity, LOTUS NP, PrimeKG-Plus, Orphadata, HARIBOSS & TRACE 2.0 Studies)
- **Scope & Grading:** `27` live studies (`EMOL11v0`–`EMOL11vZ`, `295` cumulative `EMOL01`–`EMOL11`, `37` Merkle-sealed files). Graded **`27/27 S1_GOLD`** (`20 A+ / 4 A / 3 B`, `20` `Pri >= 85`, top `EMOL11vK` `92.3`).

## Suite `CONN16`–`CONN23` (`v135.0.0`, `DRIFT-129` · 8-Suite, 56-Study Structural Proteomics, Perturbation, 5-Ancestry LD, ClinicalTrials.gov v2, FAERS True-PS, gnomAD v4.1, AnAge 14 & TRACE 2.0 Audit)
- **Scope & Grading:** `56` studies (`CONN16vA`–`CONN23vG`, `73` Merkle-sealed files, `15` `bot_MISS[...]` tokens). Graded **`48 S1_GOLD / 8 S4_EXPLORATORY`** (`23 A+ / 19 A / 6 B / 8 M`, `23` `Pri >= 85`, top `CONN22vE` `92.3`; `8` empty-ChEMBL studies quarantined `Tier M`).

## Suite `EMOL10` (`EMOL10_R1`, `v134.0.0`, `DRIFT-128` · Phase III Opening: 27 PLINDER, PoseBusters, PROTAC, Tahoe-100M, JUMP-CP, Moonshot, ORD, gnomAD v4.1.1, ClinGen, CPIC, CIViC, SIDER×FAERS & TRACE 2.0 Studies)
- **Scope & Grading:** `27` live studies (`EMOL10v0`–`EMOL10vZ`, `37` Merkle-sealed files). Graded **`27/27 S1_GOLD`** (`19 A+ / 4 A / 4 B`, `19` `Pri >= 85`, top `EMOL10vS` `92.3`).

## Suite `CONN08`–`CONN15` (`v133.0.0`, `DRIFT-127` · 8-Suite, 56-Study Cross-Programme Verification, Coloc Closure, Synapse Ledger, FAERS True-PS & Atlas v9 Rescue)
- **Scope & Grading:** `56/56 S1_GOLD` (`43 A+ / 9 A / 2 B / 2 D`, `43` `Pri >= 85`, top `CONN09vE`/`CONN10vC`/`CONN12vB`/`CONN13vD` `92.3`).

## Suite `EMOL09` (`EMOL09_R1` Capstone, `v132.0.0`, `DRIFT-126`), `EMOL08` (`v131.0.0`), `EMOL07` (`v130.0.0`), `EMOL06` (`v129.0.0`), `EMOL05` (`v128.0.0`), `EMOL04` (`v127.0.0`), `EMOL02` & `EMOL03` (`v126.0.0`), `EMOL01` (`v121.0.0`)
- **Scope & Grading:** `241` cumulative `EMOL01`–`EMOL09` live studies (`241/241 S1_GOLD`, `enter-mol v0.9.0` `RULE-SEP-001`–`100` + `TRACE 2.0`, top `EMOL07vX` `92.3`).

## Suite `rOnc` (`v125.0.0`, `101/101 S1_GOLD`), `rNutr` (`v124.0.0`, `401/401 S1_GOLD`), `rDrugN` (`v123.0.0`, `53/53 S1_GOLD`), `rHMed` (`v122.0.0`, `300/300 S1_GOLD`), `rHerbs` (`v118.0.0`, `100/100 S1_GOLD`), `rBH` (`v112.0.0`, `61/61 S1_GOLD`), `rSup` (`v111.0.0`, `48/48 S1_GOLD`), `109F` (`v110.0.0`, `25/25 S1_GOLD`), `REV001E` (`v108.0.0`, `25/25 S1_GOLD`), `CONN07A` (`v107.0.0`, `25/25 S1_GOLD`)
- **Scope & Grading:** Core unified translational, pharmacogenomic, nutritional, herbal, biohacking, HIV resilience, and prospective verification atlases.

### 5.2 Release History & Forensic Audit Trail (`v1.0.0`–`v154.0.0`)

| Release | Grader | Studies | Suites | Drift ID | Milestone Summary |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`v154.0.0`** | `2.138.0` | `10,143` | `157` | `DRIFT-148`–`150` | **Suites `EMOL12`–`EMOL14`** (`EMOL12_R1`, `EMOL13_R1`, `EMOL14_R1`, `+3` suites, `+81` `enter-mol v0.9.0` studies `v0`–`vZ`, `376` cumulative `EMOL` studies, **150-Drift Milestone**, `81/81 S1_GOLD`, `54 A+ / 15 A / 12 D` [`EMOL12` `17/6/4`, `EMOL13` `18/5/4`, `EMOL14` `19/4/4`], `54` `Pri >= 85`, top `EMOL12vS` `92.3`, `41` bare asserts eliminated, `43` `/tmp/` + `6` `/dev/shm/` leaks scrubbed, `0` RFC-8259 errors, `12` governance/closure studies [`v0/vX/vY/vZ` × 3] decoupled `A+ -> A`, `95` Merkle-sealed files, `4` figures); KG `11,250` nodes / `46,917` edges / `812` connections (`107 K1`) / `30/30` KIS PASS |
| **`v153.0.0`** | `2.137.0` | `10,062` | `154` | `DRIFT-147` | **Suite `SymMap`** (`SymMap_ALL_500_R2`, `+1` suite, `+500` Symptom-Herb-Gene Multi-Omic & `10`-Gate `enter-mol v0.9.0` studies `symmap001`–`500`, `1,500` sub-claims, **10,000+ Study Decamillennium Milestone**, `500/500 S1_GOLD`, `403 A+ / 35 A / 62 D`, `409` `Pri >= 85`, top `symmap444` `92.3`, `0` prod bare asserts, `10` `/dev/shm/` leaks scrubbed, `0` RFC-8259 errors, `11` CV/BB2014/firewall/TRACE-2.0/KG/Merkle/capstone studies decoupled `A+ -> A`, `512` Merkle-sealed files, `6` live GEO cohorts `n=630`, `87`-phytochemical `10`-gate Pareto [`Formononetin`, `Ethyl ferulate`], `1,484` ClinTox / `1,427` SIDER / `569` ChEMBL / `635` CPIC, `BB2014` `50/50` families (`443` rej), `5,000`-pair pent-firewall `FPR=0.0453` PASS, quintuple CV `1.0` [honest `74.8%` conformal], `OOF LINK-19/25 P@50=100%`, `4` figures); KG `11,166` nodes / `46,748` edges / `813` connections (`108 K1`) / `30/30` KIS PASS |
| **`v152.0.0`** | `2.136.0` | `9,562` | `153` | `DRIFT-146` | **Suite `pttChiMed`** (`pttChiMed_ALL_500_R2`, `+1` suite, `+500` Chinese Medicine Multi-Organ & `enter-mol v0.9.0` studies `pttChiMed001`–`500`, `2,000` sub-claims, **9,500+ Study Milestone**, `500/500 S1_GOLD`, `198 A+ / 191 A / 27 B / 84 D`, `200` `Pri >= 85`, top `pttChiMed406` `90.3`, `0` prod bare asserts, `0` `/tmp/` leaks, `0` RFC-8259 errors, `17` CV/conformal/AST-guard/KG/Merkle/capstone studies decoupled `A+ -> A` + `pttChiMed408` `COMPOSITION_CONFOUNDED` `A -> B`, `515` Merkle-sealed files, `48` active GEO cohorts `n=5,213` [`3` healed RNA-seq, `1` `bot_MISS`, mean perm FPR `0.0485`], `90`-compound `enter-mol v0.9.0` [`5` Pareto winners, `25` quarantined], `45` structures, `26` FAERS comparators, triple CV `LOWO 0.9420 / LOTO 0.9507 / LODO 0.9543`, `93.6%` conformal PASS, `LINK-25 P@20=100%`, `6` figures); KG `10,664` nodes / `45,535` edges / `810` connections (`105 K1`) / `30/30` KIS PASS |
| **`v151.0.0`** | `2.135.0` | `9,062` | `152` | `DRIFT-145` | **Suite `rAging`** (`rAging_ALL_R4_001_500`, `+1` suite, `+500` Human Multi-Organ Aging & `enter-mol v0.9.0` studies `rAging001`–`500`, `2,000` sub-claims, **9,000+ Study Milestone**, `500/500 S1_GOLD`, `140 A+ / 174 A / 139 B / 47 D`, `146` `Pri >= 85`, top `rAging091` `92.3`, `0` prod bare asserts, `27` `/tmp/` path leaks scrubbed, `0` RFC-8259 errors, `14` CV/SEP-100/AST-guard/KG/Merkle/capstone studies decoupled `A+ -> A`, `505` Merkle-sealed files, `25` live GEO cohorts `n=2,594` [`12` organs], Deelen 2019 GWAS `Z=8.86`, `47` ChEMBL targets / `25` PDB crystals / `4` Pareto-3 drugs [`metformin`, `nicotinamide`, `resveratrol`, `spermidine`], `5,000`-pair 5-layer pent-firewall PASS, quintuple CV `LOTO 0.9256 / LOWO 0.9224 / LOSDO 0.9223 / Disjoint 0.6943 / Cross-Mod 0.9312`, `91.0%` Mondrian conformal PASS); KG `10,132` nodes / `41,572` edges / `783` connections (`100 K1`) / `30/30` KIS PASS |
| **`v150.0.0`** | `2.134.0` | `8,562` | `151` | `DRIFT-144` | **Suite `jGeroSci`** (`jGeroSci_ALL_500_R4`, `+1` suite, `+500` *GeroScience* Forensic True-Probe GPL & `42`-Primitive studies `jGeroSci001`–`500`, `2,000` sub-claims, **v150.0.0 & 8,500+ Study Milestone**, `500/500 S1_GOLD`, `199 A+ / 199 A / 1 B / 101 D`, `199` `Pri >= 85`, top `jGeroSci017` `90.3`, `0` prod bare asserts, `3` `/tmp/` path leaks scrubbed, `0` RFC-8259 errors, `11` CV/pytest/AST-guard/KG/capstone studies decoupled `A+ -> A` + `jGeroSci023` `DTHHRDY_ATTENUATED` `A -> B`, `510` Merkle-sealed files, `42` `enter-genomics` primitives + `44/44` `enter-mol v0.9.0` pkgs, `30` live GEO cohorts `n=3,556`, `5,000`-pair firewall `FPR=0.0404` PASS, quintuple CV `LOWO 0.8884 / LOTO 0.8977 / LODO 0.8957 / Disjoint 0.8917 / Cross-Part 0.8941`, `94.4%` Mondrian conformal PASS, `LINK-25 P@50=100%`); KG `9,626` nodes / `39,455` edges / `777` connections (`110 K1`) / `30/30` KIS PASS |
| **`v149.0.0`** | `2.133.0` | `8,062` | `150` | `DRIFT-143` | **Suite `rTCM`** (`rTCM_ALL_500_R2`, `+1` suite, `+500` TCM multi-omics & `enter-mol v0.9.0` studies `rTCM001`–`500`, **8,000+ Study & 150-Suite Milestone**, `500/500 S1_GOLD`, `202 A+ / 155 A / 34 B / 109 D`, `205` `Pri >= 85`, top `rTCM096` `92.3`, `0` prod bare asserts, `4` `/tmp/` path leaks scrubbed, `0` RFC-8259 errors, `23` CV/pytest/KG/Merkle/conformal/capstone studies decoupled `A+ -> A`, `509` Merkle-sealed files, `12`-package stack, `138` Ensembl/OT genes / `23,052` GTEx eQTLs / `10,969` sQTLs, `52`-compound `enter-mol v0.9.0` audit [`sinomenine` Pareto winner, `13` vetoed], `2,000`-pair dual firewall `0.0` PASS, triple CV `LOWO 0.8671 / LOTO 0.8664 / LODO 0.6493` [honest `0.844` conformal fail], `LINK-19 P@25=100%`); KG `9,117` nodes / `38,220` edges / `768` connections (`110 K1`) / `30/30` KIS PASS |
| **`v148.0.0`** | `2.132.0` | `7,562` | `149` | `DRIFT-142` | **Suite `rChiMed`** (`rChiMed_ALL_500_R2`, `+1` suite, `+500` TCM, ethnopharmacology & molecular resilience studies `rChiMed001`–`500`, **7,500+ Study Milestone**, `500/500 S1_GOLD`, `404 A+ / 42 A / 54 D`, `404` `Pri >= 85`, top `rChiMed031` `92.3`, `2` prod bare asserts hardened, `49` `/tmp/` path leaks scrubbed, `0` RFC-8259 errors, `17` CV/pytest/AST-guard/KG/Merkle/SEP/capstone studies decoupled `A+ -> A`, `555` Merkle-sealed files, `12`-package stack [`11/11 enter-genomics` + `enter-mol v0.9.0` lambda-6], `7` live GEO cohorts + `54`-tissue GTEx v8 + `9` coloc/MR loci [`FAAH PP.H4=0.95671`], `500`-pair firewall `0.46->0.0`, `B3DB 7,807` cmpds nested MRD `deficit=0.0`, triple zero-leakage CV `LOWO 0.9878 / LOTO 0.9910 / LODO 0.9785` [`90.0%` conformal PASS], 8-table SQLite FTS5 KG `1,753` edges); KG `8,611` nodes / `36,516` edges / `757` connections (`105 K1`) / `30/30` KIS PASS |
| **`v147.0.0`** | `2.131.0` | `7,062` | `148` | `DRIFT-141` | **Suite `jnpjAging`** (`jnpjAging_ALL_R3_001_500`, `+1` suite, `+500` *npj Aging* geroscience studies `jnpjAging001`–`500` & `1,500` sub-claims, **7,000+ Study Milestone**, `500/500 S1_GOLD`, `305 A+ / 105 A / 17 B / 73 D`, `306` `Pri >= 85`, top `jnpjAging442` `92.3`, `4` prod bare asserts hardened, `74` `/tmp/` path leaks scrubbed, `0` RFC-8259 errors, `14` CV/pytest/KG/capstone studies decoupled `A+ -> A`, `512` Merkle-sealed files, `27` live human aging GEO cohorts `n=3,622` [`Z_DL=10.54`, `p=5.608e-26`], `30` longevity loci, `353` `EnterTWAS v3` genes, `15` `enter-mol v0.9.0` subsystems, `49` FAERS geriatric drugs, `3,500`-pair firewall `0.0489`, quad zero-leakage CV `0.6678`–`0.6875` / `90.2%` conformal PASS, `LINK-19` `P@25=100%` / `LINK-25` `P@25=96%`); KG `8,108` nodes / `34,760` edges / `756` connections (`109 K1`) / `30/30` KIS PASS |
| **`v146.0.0`** | `2.130.0` | `6,562` | `147` | `DRIFT-140` | **Suite `jMolPSY` R2** (`jMolPSY_ALL_500_R2`, in-place Revision-2 upgrade of all `500` Molecular Psychiatry studies `jMolPSY001`–`500`, `500/500 S1_GOLD`, `430 A+ / 14 A / 2 B / 54 D`, `482` `Pri >= 85`, top `jMolPSY204` `92.4`, `16` path leaks scrubbed, `0` bare asserts, `0` RFC-8259 errors, `543` Merkle-sealed files, `1,013` genes / `54`-tissue GTEx v8 / `4,026` STRING PPI / `8`-cohort GEO DL meta / `11/11` `enter-genomics v0.10.0`, 500-pair firewall `0.486->0.014->0.0`, `LINK-19` `P@10=1.0`, `LOWO 0.8559 / LOTO 0.8727`, SQLite FTS5 KG); KG `7,600` nodes / `32,694` edges / `749` connections (`106 K1`) / `30/30` KIS PASS |
| **`v145.0.0`** | `2.129.0` | `6,562` | `147` | `DRIFT-139` | **Suite `jBJCancer`** (`jBJCancer_ALL_R8`, `+1` suite, `+500` live 22-cohort Pan-Oncology *British Journal of Cancer* studies `jBJCancer001`–`500`, `500/500 S1_GOLD`, `88 A+ / 206 A / 53 B / 153 D`, `90` `Pri >= 85`, top `jBJCancer065` `90.3`, `500` RFC-8259 `NaN` tokens sanitized, `13` path leaks scrubbed, `0` bare asserts, `512` Merkle-sealed files, `2,210` patients / `281` pairs / `602`-gene DL atlas, 12-table SQLite FTS5 KG, `Rank+PC8` firewall `0.9520->0.0000` [`20/22` PASS], disjoint-patient CV `0.7989/0.8026/0.8092`, Mondrian conformal `90.80% PASS`, `LINK-25/19` `P@25=100%`); KG `7,600` nodes / `33,002` edges / `748` connections (`105 K1`) / `30/30` KIS PASS |
| **`v144.0.0`** | `2.128.0` | `6,062` | `146` | `DRIFT-138` | **Suite `jTranslPSY`** (`jTranslPSY_ALL_500_R3`, `+1` suite, `+500` live Translational Psychiatry studies `jTranslPSY001`–`500`, **6,000+ Study Milestone**, `500/500 S1_GOLD`, `245 A+ / 110 A / 71 B / 74 D`, `245` `Pri >= 85`, top `jTranslPSY001` `92.0`, `11` path leaks scrubbed, `0` bare asserts, `510` Merkle-sealed files, `28` live GEO contrasts [`0` stubs], 10-table SQLite FTS5 KG, `LOWO-CV` AUROC `0.9042` / Brier `0.08483`, `LOTO-CV` AUROC `0.9053` / Brier `0.08592`, `210` `bot_MISS[...]` preserved); KG `7,079` nodes / `31,308` edges / `721` connections (`108 K1`) / `30/30` KIS PASS |
| **`v143.0.0`** | `2.127.0` | `5,562` | `145` | `DRIFT-137` | **Suite `jnpjSCHZ`** (`jnpjSCHZ_ALL_R3_001_500`, `+1` suite, `+500` live 18-cohort GEO Schizophrenia studies `jnpjSCHZ001`–`500`, `500/500 S1_GOLD`, `462 A+ / 16 A / 22 D`, `473` `Pri >= 85`, top `jnpjSCHZ102` `92.3`, `10` path leaks scrubbed, `0` bare asserts, `517` Merkle-sealed files, 13-table SQLite FTS5 KG, 10-cohort SCZ brain meta $n=881$ [`GPX4`, `PVALB`, `SV2A`], `LOWO-CV` AUROC `0.79641` / ECE `0.017325`); KG `6,564` nodes / `28,907` edges / `688` connections (`104 K1`) / `30/30` KIS PASS |
| **`v142.0.0`** | `2.126.0` | `5,062` | `144` | `DRIFT-136` | **Suite `ASD`** (`ASD_Suite_2026_ALL_500_R3`, `+1` suite, `+500` native `enter-genomics` ASD studies `ASD001`–`500`, `500/500 S1_GOLD`, `459 A+ / 15 A / 18 B / 8 D`, `460` `Pri >= 85`, top `ASD329` `90.3`, `14` path leaks scrubbed, `0` bare asserts, `28/29` `bot_MISS` healed, `500`-panel null `FPR=0.0000`, `516` Merkle-sealed files, SQLite 500-KG `1,416` nodes / `4,887` edges, `LOWO-CV` Brier `0.047396` / AUROC `0.7748`); KG `6,010` nodes / `25,032` edges / `658` connections (`102 K1`) / `30/30` KIS PASS |
| **`v141.0.0`** | `2.125.0` | `4,562` | `143` | `DRIFT-135` | **Suite `jnpjPONCO`** (`jnpjPONCO_ALL_R6`, `+1` suite, `+500` Precision Oncology studies `jnpjPONCO001`–`500`, `500/500 S1_GOLD`, `289 A+ / 42 A / 10 B / 159 D`, `297` `Pri >= 85`, top `jnpjPONCO148` `90.3`, `10` path leaks & `1` prod bare assert hardened, `514` Merkle-sealed files, 5-table SQLite FTS5 KG, LOTO-CV Brier `0.172657` / AUROC `0.7650`); KG `5,504` nodes / `23,500` edges / `659` connections (`99 K1`) / `30/30` KIS PASS |
| **`v140.0.0`** | `2.124.0` | `4,062` | `142` | `DRIFT-134` | **Suite `jMolPSY` Wave 2 Completion** (`jMolPSY_R2`, `+100` studies `jMolPSY101`–`200`, completing the **500-study Grand Unified `jMolPSY` Meta-Atlas** `W1`–`W5`; `100/100 S1_GOLD`, `73 A+ / 14 A / 1 B / 12 D`, `85` `Pri >= 85`; `500/500 S1_GOLD` unified `377 A+ / 63 A / 6 B / 54 D`; `12` path leaks & `1` prod bare assert hardened, `532` Merkle-sealed files); KG `4,977` nodes / `22,025` edges / `618` connections (`74 K1`) / `30/30` KIS PASS |
| **`v139.0.0`** | `2.123.0` | `3,962` | `142` | `DRIFT-133` | **Suite `jMolPSY` Waves 3–5** (`jMolPSY_R3`/`R4`/`R5`, `+300` studies `jMolPSY201`–`500`, `300/300 S1_GOLD`, `232 A+ / 35 A / 2 B / 31 D`, `261` `Pri >= 85`, top `jMolPSY204`/`401` `92.4`, `31` path leaks & `3` prod bare asserts hardened, `425` Merkle-sealed files); KG `4,877` nodes / `21,517` edges / `610` connections (`74 K1`) / `30/30` KIS PASS |
| **`v138.0.0`** | `2.122.0` | `3,662` | `142` | `DRIFT-132` | **Suite `jMolPSY`** (`jMolPSY_R1`, `+100` Molecular Psychiatry 2025–2026 studies `jMolPSY001`–`100`, `100/100 S1_GOLD`, `72 A+ / 14 A / 3 B / 11 D`, `75` `Pri >= 85`, top `jMolPSY042`/`071`/`072`/`080` `92.3`, `17` path leaks scrubbed, `11` honest `Tier D` falsifications); KG `4,574` nodes / `20,763` edges / `599` connections / `30/30` KIS PASS |
| **`v137.0.0`** | `2.121.0` | `3,562` | `141` | `DRIFT-131` | **Suites `CONN24`–`CONN31`** (Wave 3, `+8` suites, `+56` studies, `50 S1_GOLD / 6 S5_STAGED_ONLY`, `31 A+ / 16 A / 3 B / 6 M`, top `CONN26vB` `92.3`, `15` path leaks scrubbed); KG `4,473` nodes / `20,413` edges / `595` connections / `30/30` KIS PASS |
| **`v136.0.0`** | `2.120.0` | `3,506` | `133` | `DRIFT-130` | **Suite `EMOL11`** (`+27` studies, `295` cumulative `EMOL`, `27/27 S1_GOLD`, `20 A+ / 4 A / 3 B`, top `EMOL11vK` `92.3`); KG `4,407` nodes / `20,258` edges |
| **`v135.0.0`** | `2.119.0` | `3,479` | `132` | `DRIFT-129` | **Suites `CONN16`–`CONN23`** (`+8` suites, `+56` studies, `48 S1_GOLD / 8 S4_EXPLORATORY`, `23 A+ / 19 A / 6 B / 8 M`, top `CONN22vE` `92.3`) |
| **`v134.0.0`** | `2.118.0` | `3,423` | `124` | `DRIFT-128` | **Suite `EMOL10`** (`+27` studies, `27/27 S1_GOLD`, `19 A+ / 4 A / 4 B`, top `EMOL10vS` `92.3`) |
| **`v133.0.0`** | `2.117.0` | `3,396` | `123` | `DRIFT-127` | **Suites `CONN08`–`CONN15`** (`+8` suites, `+56` studies, `56/56 S1_GOLD`, `43 A+ / 9 A / 2 B / 2 D`, top `CONN09vE` `92.3`) |
| **`v126.0.0`–`v132.0.0`** | `2.110`–`2.116` | `3,178`–`3,340` | `109`–`115` | `DRIFT-120`–`126` | **Suites `EMOL02`–`EMOL09`** (`+216` live molecular studies, `216/216 S1_GOLD`, `enter-mol v0.9.0` `RULE-SEP-001`–`100`) |
| **`v118.0.0`–`v125.0.0`** | `2.102`–`2.109` | `2,506`–`3,124` | `106`–`107` | `DRIFT-112`–`119` | **Unified Atlases** (`rHerbs_R2`, `EMOL01`, `rHMed` `300`, `rDrugN` `53`, `rNutr` `401`, `rOnc` `101`) |
| **`v107.0.0`–`v117.0.0`** | `2.91`–`2.101` | `1,985`–`2,406` | `97`–`105` | `DRIFT-101`–`111` | **`CONN07A`**, **`REV001E`**, **`109F`**, **`rSup`**, **`rBH`**, and early Wave-1/2 `rDrugN`/`rNutr`/`rOnc`/`rHMed` |
| **`v69.0.0`–`v106.0.0`** | `2.53`–`2.90` | `1,229`–`1,960` | `64`–`96` | `DRIFT-63`–`100` | `enter-connections v2.0.0` (`ENTER-KIS 2.0`), `011D`/`011E`, `112D`, `109E`, `113B`/`113C`, `REV001`/`REV002`, `CONN01`–`CONN06C` |
| **`v1.0.0`–`v68.0.0`** | `1.0`–`2.52` | `146`–`1,196` | `8`–`63` | `DRIFT-01`–`62` | Core Programme EC-2026 (`108B`–`108J`, `083D`–`083H`, `ENTERGENO`, `109A`–`109D`, `110A`–`110H`, `111A`–`111D`, `112A`–`112C`, `105A`–`106B`, `084C`–`091L`, `104A`–`107B`) |
