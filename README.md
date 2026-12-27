```yaml
schema: ENTER-AGENT-README/2.2
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 124.0.0
atlas_edition: "Molecular Resilience Atlas 66.0"
governance_spec: "ENTER-SIS 4.4 + ENTER-KIS 2.0"
total_studies: 3064
total_suites: 107
core_studies_v1_v10: 424
new_studies_v11_v124: 2640
mean_rigor_score: 96.55
mean_priority_score: 82.65
s1_gold_studies: 2904
tier_a_plus_findings: 1898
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
  version: "2.108.0"
  drift_audits_logged: 118
  source_dir: "src/enter_conjectures_grader/"
  results_dir: "results/grader/"
  study_grades_csv: "results/grader/study_grades_3064.csv"
  study_grades_json: "results/grader/study_grades_3064.json"
  finding_grades_csv: "results/grader/finding_grades_all_3064_studies.csv"
  finding_grades_json: "results/grader/finding_grades_all_3064_studies.json"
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
  graph_nodes: 3908
  graph_edges: 19190
  dataset_overlap_pairs: 9406
  atomic_claims: 5020
  canonical_entities: 737
  connections_discovered: 581
  algorithms_fired: 16
  unknown_suite_residuals: 0
  contradictions_preserved: 160
  false_direct_contradictions: 0
  scientific_bridges: 20
  hypotheses_generated: 53
  missingness_records: 707
  upstream_discrepancies: 3
  cli_wrapper: "studies/run_connections.py"
  console_script: "enter-connect"
  dashboard: "connections/dashboard/index.html"
```

# `cheungngo/enter-conjectures` (`v124.0.0`) — Master Specification & LLM Parsing Guide

> **Programme EC-2026 · Molecular Resilience Atlas 66.0 · `3,064` Live Public-Data Studies · `107` Suites**
> **Grader:** `enter-conjectures-grader v2.108.0` (`DRIFT-01`–`DRIFT-118`, mean rigor `96.55`, mean priority `82.65`)
> **Knowledge Engine:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `3,908` nodes, `19,190` edges, `581` connections, `20` bridges, `53` hypotheses, `30/30` KIS PASS)
> **Governance:** `PUBLIC_DATA_ONLY = True` · `MISSING_AS_ZERO = False` · `BAR_INCREMENT = 0` · Strict RFC-8259 JSON · Dual-Mode `-O`-Safe `pytest`

## 1. LLM & Autonomous Agent Parsing Guide

This repository is engineered for deterministic, zero-hallucination ingestion by LLMs and autonomous scientific agents. **Always read machine-readable JSON, JSONL, CSV, and SQLite artifacts before narrative Markdown.**

### 1.1 Canonical Machine-Readable Entry Points

| Task / Query Need | Canonical File Path | Format | Live Scope (`v124.0.0`) |
| :--- | :--- | :--- | :--- |
| **Single-File LLM Context Bundle** | `connections/llm_exports/json/programme_context_bundle.json` | JSON | Corpus counts, `20` bridges, `53` hypotheses, `160` contradictions, top entities |
| **Per-Study Rigor Grades** | `results/grader/study_grades_3064.json` · `.csv` | JSON / CSV | `3,064` studies (`107` suites): `rigor_tier` (`S1`–`S5`), `rigor_score`, `bot_miss_count`, `execution_status` |
| **Per-Study Finding Grades** | `results/grader/finding_grades_all_3064_studies.json` · `.csv` | JSON / CSV | `3,064` findings: `finding_tier` (`A+`–`X`), `composite_priority_score`, `penalties_applied`, `mechanistic_ceiling` |
| **Conjecture & Atlas v9 Ledgers** | `results/grader/conjecture_hypothesis_grades_342.json` · `atlas_v9_target_grades_29.json` | JSON | `342` adjudicated hypotheses + `29` core Atlas v9 targets |
| **Forensic Drift Audit Ledger** | `results/grader/legacy_drift_audit.json` · `GRADING_MASTER_REPORT.md` | JSON / MD | `118` logged drift & hardening audits (`DRIFT-01`–`DRIFT-118`) |
| **Knowledge Graph (Queryable)** | `connections/databases/build/enter_kg.sqlite` · `enter_kg.graphml` | SQLite / GraphML | `3,908` nodes, `19,190` edges, `9,406` dataset-overlap pairs, SQLite FTS5 (`claims_fts`) |
| **Connections, Claims & Tensions** | `connections/knowledge/connections.jsonl` · `claims.jsonl` · `contradictions.jsonl` · `missingness.jsonl` | JSONL | `581` connections, `5,020` claims, `160` preserved tensions, `707` `bot_MISS` records |
| **Token-Budgeted LLM Briefs** | `connections/llm_exports/FULL_PROGRAMME_OVERVIEW.md` · `ALL_SCIENTIFIC_BRIDGES.md` · `ALL_HIGH_PRIORITY_HYPOTHESES.md` · `ALL_UNRESOLVED_CONTRADICTIONS.md` · `ALL_NEGATIVE_FINDINGS.md` · `ALL_MISSING_EVIDENCE.md` | Markdown | Pre-distilled cross-corpus packs plus per-gene (`genes/`) and per-pathway (`pathways/`) briefs |
| **Version & Integrity Lockfile** | `integration/enter_ec.lock.json` | JSON | Canonical release pins, study/suite counts, and per-suite SHA-256 manifest totals |
| **KIS Governance Validation** | `connections/knowledge/kis_validation_report.json` | JSON | Machine-verifiable `30/30` `ENTER-KIS` compliance audit |

### 1.2 Repository Directory & Schema Map

```text
enter-conjectures/
├── README.md                                  # ENTER-AGENT-README/2.2 master specification (this file)
├── pyproject.toml                             # Package metadata (enter-conjectures v124.0.0) & CLI scripts
├── integration/enter_ec.lock.json             # Canonical version, study-count, and manifest lockfile
├── src/
│   ├── enter_conjectures/                     # Top-level registry (__version__, __suites__[105]) & suite verifiers
│   ├── enter_conjectures_grader/              # Two-axis deterministic grading engine (v2.101.0)
│   ├── enter_connections/                     # Knowledge graph & 25-algorithm discovery engine (v2.0.0)
│   └── suite_<id>/                            # Hardened, -O-safe, path-scrubbed per-suite pipelines (e.g. suite_rbh/)
├── results/
│   ├── grader/                                # Master study/finding/conjecture/target grades & drift audit (DRIFT-01..111)
│   └── <SUITE>/                               # Per-suite sealed JSON/CSV/SQLite/GraphML/PNG + ENTER-SHA256-MANIFEST/2.0
├── connections/
│   ├── databases/build/                       # enter_kg.sqlite (FTS5) + enter_kg.graphml (3,131 nodes / 12,517 edges)
│   ├── knowledge/                             # JSONL tables (studies, claims, connections, contradictions, insights, hypotheses)
│   ├── llm_exports/                           # Pre-built Markdown & JSON LLM context packs (42 files)
│   ├── reports/                               # Master synthesis, gap, contradiction, and per-gene reports (34 files)
│   └── dashboard/index.html                   # Interactive offline HTML knowledge-graph explorer
├── studies/                                   # Deterministic CLI entrypoints (run_grader.py, run_connections.py, <SUITE>_run_suite.py)
├── notebooks/                                 # Path-scrubbed reproducible Jupyter notebooks per suite
├── docs/                                      # Master suite summaries & forensic audit logs (AUDIT_<SUITE>_v*.md)
└── tests/                                     # Dual-mode (-O-safe) pytest suites (tests/test_*.py + tests/<SUITE>/)
```

### 1.3 Agent Operating Rules (`ENTER-SIS 4.4 + ENTER-KIS 2.0`)

1. **Decoupled Two-Axis Grading:** Never conflate methodological rigor (`S1_GOLD`–`S5_STAGED_ONLY`) with biological finding tier (`A+`–`X`). A rigorously executed falsification earns `S1_GOLD` × `D`, not a low rigor score.
2. **Zero Silent Zero-Imputation (`MISSING_AS_ZERO = False`):** Any unassayed gene, absent probe, or unavailable modality is emitted explicitly as `bot_MISS[<REASON>]` (e.g., `bot_MISS[GPL570_PROBE_ABSENT]`, `bot_MISS[UNAUTHENTICATED_REDDIT_RAW_FIREHOSE_API]`). Never treat `bot_MISS` as `0.0` or biological nullity.
3. **Contradiction Preservation (`KIS-03`):** Every contradiction carries `automatic_resolution: false` alongside its `ENTER-KIS 2.0` epistemic axis (`CONFOUNDER_OR_COMPARTMENT_ATTENUATION`, `ISOFORM_SPLICING_VS_TOTAL_MRNA`, `ASSAY_CAPTURE_ASYMMETRY`, or `METADATA_PRECEDENCE_ARTIFACT`).
4. **Decoupled Connection Scoring (`KIS-02` / `KIS-21`):** Evidence strength (`E`) and translational priority (`P`) are stored separately on every connection; `LINK-19` link-prediction outputs are explicitly flagged `HYPOTHESIS_ONLY` (`KIS-30`).
5. **Metadata Precedence:** Machine-readable grader JSON (`results/grader/study_grades_2552.json`) and SHA-256-sealed per-suite JSONs supersede prose summaries on any numerical conflict.

### 1.4 Deterministic CLI & Verification Commands

```bash
# Re-run full two-axis grading (3,064 studies, 107 suites, DRIFT-01..118)
PYTHONPATH=src python3 studies/run_grader.py run

# Rebuild and verify enter-connections v2.0.0 knowledge graph & 30/30 KIS rules
PYTHONPATH=src python3 studies/run_connections.py rebuild
PYTHONPATH=src python3 studies/run_connections.py verify

# Verify unified Suite rDrugN (41 studies rDrugN000-rDrugN040, 202 SHA-256 manifest entries)
PYTHONPATH=src python3 studies/rDrugN_run_suite.py --verify --summary

# Run dual-mode (-O-safe) pytest across active repo & Suite rDrugN verification suites
PYTHONPATH=src python3 -m pytest -q tests/test_suite_rdrugn.py tests/rDrugN/
PYTHONPATH=src python3 -O -m pytest -q tests/test_suite_rdrugn.py tests/rDrugN/
```

## 2. Matrix of Studies vs. Gradings (`3,064` Studies × `107` Suites)

All figures below are computed live from `results/grader/study_grades_3064.json` and `results/grader/finding_grades_all_3064_studies.json` (`enter-conjectures-grader v2.108.0`; corpus mean rigor = **`96.55`**, mean priority = **`82.65`**).

### 2.1 Programme-Wide Rigor Tier (`S1`–`S5`) × Finding Tier (`A+`–`X`) Matrix

| Rigor Tier | `A+` | `A` | `B` | `C` | `D` | `M` | `U` | `X` | Total | Share |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`S1_GOLD`** | **1,881** | 193 | 436 | 81 | 249 | 22 | 22 | 20 | **2,904** | 94.8% |
| **`S2_HIGH`** | 17 | 18 | 34 | 40 | 11 | 17 | 3 | 0 | **140** | 4.6% |
| **`S3_STANDARD`** | 0 | 0 | 0 | 3 | 1 | 1 | 1 | 0 | **6** | 0.2% |
| **`S4_EXPLORATORY`** | 0 | 0 | 0 | 0 | 0 | 3 | 1 | 0 | **4** | 0.1% |
| **`S5_STAGED_ONLY`** | 0 | 0 | 0 | 0 | 0 | 10 | 0 | 0 | **10** | 0.3% |
| **Total** | **1,898** | **211** | **470** | **124** | **261** | **53** | **27** | **20** | **3,064** | **100.0%** |

### 2.2 Decoupled Two-Axis Grading Legend

| Axis | Tier | Meaning |
| :--- | :---: | :--- |
| **Methodological Rigor** | `S1_GOLD` / `S2_HIGH` | Live public data, donor-level inference, confounder & FDR control, negative controls/TOST, SHA-256 manifest (`S1` = `93.7%` of corpus) |
| **Methodological Rigor** | `S3_STANDARD` / `S4_EXPLORATORY` / `S5_STAGED_ONLY` | Partial live replication, exploratory/single-cohort, or staged-only (`bot_MISS` preserved without zero-imputation) |
| **Biological Finding** | `A+` / `A` | Multi-cohort replicated, genetically triangulated (MR/coloc/TWAS/SuSiE), or cross-species/multi-omic validated discovery (`65.6%` of corpus) |
| **Biological Finding** | `B` / `C` | Context-specific, single-axis, or confounder-attenuated (`B`, e.g. `COMPOSITION_CONFOUNDED`) / preliminary or weak-effect (`C`) |
| **Biological Finding** | `D` / `M` / `U` / `X` | Rigorous empirical falsification / bounded TOST null (`D`), explicit missing modality (`M`), underpowered/unresolved (`U`), or confounded/retracted (`X`) |

### 2.3 Complete 107-Suite Study-vs-Grading Matrix

| Suite | Studies | `S1_GOLD` | `A+` | `A` | `B` | `C` | `D` | `M` | `U` | `X` | Mean Rigor | Mean Priority | Top Study (Priority) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`011C`** | 25 | 25 | 16 | 0 | 6 | 0 | 3 | 0 | 0 | 0 | 97.8 | 83.6 | `011CvW` (87.8) |
| **`011D`** | 33 | 29 | 15 | 0 | 14 | 0 | 4 | 0 | 0 | 0 | 94.8 | 80.1 | `011DvY` (87.8) |
| **`011E`** | 60 | 58 | 28 | 0 | 24 | 0 | 8 | 0 | 0 | 0 | 94.4 | 80.1 | `011EvT` (87.8) |
| **`074D`** | 5 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `074DvF` (87.8) |
| **`082A`** | 6 | 6 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `082AvG` (87.8) |
| **`083D`** | 8 | 7 | 4 | 3 | 0 | 0 | 0 | 1 | 0 | 0 | 96.4 | 81.7 | `083DvG` (88.9) |
| **`083E`** | 12 | 7 | 2 | 2 | 0 | 0 | 4 | 3 | 1 | 0 | 89.2 | 72.2 | `083EvK` (88.9) |
| **`083F`** | 20 | 20 | 10 | 0 | 1 | 4 | 3 | 0 | 2 | 0 | 95.2 | 82.4 | `083FvS` (94.4) |
| **`083G`** | 20 | 20 | 4 | 0 | 6 | 3 | 0 | 2 | 5 | 0 | 94.3 | 70.9 | `083GvN` (92.0) |
| **`083H`** | 24 | 19 | 5 | 8 | 1 | 6 | 1 | 0 | 0 | 3 | 89.1 | 77.3 | `083HvU` (90.9) |
| **`084C`** | 20 | 20 | 15 | 0 | 2 | 0 | 2 | 1 | 0 | 0 | 97.9 | 83.9 | `084CvT` (87.8) |
| **`084D`** | 40 | 40 | 35 | 0 | 1 | 0 | 0 | 4 | 0 | 0 | 98.8 | 83.9 | `084DvZ` (87.8) |
| **`084E`** | 40 | 36 | 20 | 9 | 9 | 0 | 2 | 0 | 0 | 0 | 94.3 | 81.1 | `084EvP` (87.8) |
| **`086S`** | 5 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.6 | 87.7 | `086SvE` (87.8) |
| **`087G`** | 13 | 13 | 9 | 0 | 3 | 0 | 1 | 0 | 0 | 0 | 98.9 | 84.2 | `087GvK` (87.8) |
| **`091J`** | 25 | 25 | 15 | 0 | 7 | 0 | 3 | 0 | 0 | 0 | 98.6 | 83.3 | `091JvV` (87.8) |
| **`091K`** | 25 | 25 | 15 | 0 | 6 | 0 | 1 | 3 | 0 | 0 | 98.3 | 80.2 | `091KvW` (87.8) |
| **`091L`** | 25 | 25 | 14 | 0 | 9 | 0 | 2 | 0 | 0 | 0 | 98.0 | 82.4 | `091LvW` (87.8) |
| **`094I`** | 13 | 13 | 4 | 0 | 6 | 0 | 1 | 2 | 0 | 0 | 96.4 | 75.6 | `094IvK` (87.8) |
| **`102B`** | 5 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 94.4 | 87.6 | `102BvC` (87.8) |
| **`102C`** | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 95.3 | 87.6 | `102CvG` (87.8) |
| **`102D`** | 2 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.5 | 87.7 | `102DvD` (87.8) |
| **`102E`** | 2 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93.0 | 87.5 | `102EvB` (87.5) |
| **`103B`** | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 74.0 | 46.7 | `103BvI` (46.7) |
| **`103E`** | 7 | 7 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 97.0 | 87.7 | `103EvF` (87.8) |
| **`104A`** | 5 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `104AvE` (87.8) |
| **`104B`** | 25 | 25 | 14 | 0 | 7 | 0 | 4 | 0 | 0 | 0 | 96.4 | 82.8 | `104BvU` (87.8) |
| **`104C`** | 27 | 27 | 9 | 0 | 10 | 0 | 5 | 3 | 0 | 0 | 97.2 | 77.7 | `104CvY` (87.8) |
| **`104D`** | 27 | 27 | 11 | 0 | 7 | 0 | 7 | 2 | 0 | 0 | 95.4 | 79.8 | `104DvZ` (87.8) |
| **`105A`** | 5 | 5 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93.0 | 87.5 | `105AvE` (87.5) |
| **`105B`** | 25 | 25 | 14 | 0 | 10 | 0 | 1 | 0 | 0 | 0 | 97.5 | 82.1 | `105BvX` (87.8) |
| **`106A`** | 6 | 6 | 4 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 94.0 | 84.7 | `106AvE` (87.8) |
| **`106B`** | 25 | 25 | 8 | 0 | 16 | 0 | 1 | 0 | 0 | 0 | 98.0 | 79.0 | `106BvX` (87.8) |
| **`107A`** | 6 | 6 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 97.7 | 87.7 | `107AvF` (87.8) |
| **`107B`** | 36 | 36 | 32 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 93.0 | 86.3 | `107BvZ` (87.5) |
| **`108B`** | 12 | 5 | 2 | 0 | 2 | 8 | 0 | 0 | 0 | 0 | 86.8 | 66.4 | `108BvF` (87.4) |
| **`108Cv`** | 20 | 17 | 1 | 11 | 0 | 7 | 0 | 0 | 0 | 1 | 89.7 | 72.7 | `108CvH` (87.5) |
| **`108Dv`** | 20 | 17 | 3 | 2 | 4 | 11 | 0 | 0 | 0 | 0 | 92.1 | 69.5 | `108DvT` (89.9) |
| **`108Ev`** | 20 | 18 | 0 | 4 | 7 | 6 | 2 | 0 | 1 | 0 | 90.9 | 70.4 | `108EvD` (80.0) |
| **`108F`** | 20 | 15 | 6 | 2 | 0 | 8 | 2 | 0 | 2 | 0 | 91.7 | 72.8 | `108FvR` (91.6) |
| **`108G`** | 20 | 20 | 6 | 5 | 2 | 5 | 2 | 0 | 0 | 0 | 93.7 | 77.6 | `108GvJ` (88.9) |
| **`108Hv`** | 26 | 14 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 0 | 86.5 | 66.8 | `108HvJ` (78.4) |
| **`108I`** | 20 | 17 | 4 | 5 | 3 | 5 | 1 | 0 | 1 | 1 | 90.0 | 75.3 | `108IvS` (93.9) |
| **`108J`** | 33 | 33 | 9 | 11 | 8 | 0 | 4 | 1 | 0 | 0 | 92.9 | 77.7 | `108JvZ` (87.8) |
| **`109A`** | 24 | 24 | 2 | 5 | 9 | 7 | 0 | 0 | 1 | 0 | 93.4 | 72.1 | `109AvX` (87.8) |
| **`109B`** | 12 | 12 | 5 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 94.2 | 80.6 | `109BvD` (90.9) |
| **`109C`** | 24 | 24 | 6 | 8 | 7 | 3 | 0 | 0 | 0 | 0 | 95.1 | 78.4 | `109CvP` (91.6) |
| **`109D`** | 12 | 12 | 5 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 95.0 | 84.2 | `109DvL` (91.9) |
| **`109E`** | 24 | 18 | 5 | 14 | 3 | 0 | 1 | 1 | 0 | 0 | 91.2 | 78.1 | `109EvX` (87.8) |
| **`109F`** | 25 | 25 | 23 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 99.2 | 87.9 | `109FvR` (92.3) |
| **`110A`** | 13 | 3 | 4 | 1 | 0 | 3 | 1 | 3 | 1 | 0 | 81.4 | 67.0 | `110AvL` (87.8) |
| **`110B`** | 13 | 6 | 2 | 2 | 2 | 1 | 5 | 1 | 0 | 0 | 85.2 | 73.8 | `110BvL` (87.5) |
| **`110C`** | 13 | 6 | 5 | 6 | 0 | 0 | 1 | 1 | 0 | 0 | 87.5 | 78.6 | `110CvK` (87.5) |
| **`110D`** | 13 | 6 | 5 | 0 | 3 | 4 | 1 | 0 | 0 | 0 | 86.5 | 74.0 | `110DvL` (87.5) |
| **`110E`** | 33 | 28 | 11 | 0 | 10 | 0 | 8 | 3 | 1 | 0 | 92.4 | 75.1 | `110EvZ` (87.8) |
| **`110F`** | 33 | 29 | 19 | 3 | 7 | 0 | 0 | 3 | 1 | 0 | 94.4 | 78.9 | `110FvZ` (87.8) |
| **`110G`** | 13 | 8 | 3 | 0 | 10 | 0 | 0 | 0 | 0 | 0 | 92.1 | 75.3 | `110GvL` (87.8) |
| **`110H`** | 36 | 29 | 10 | 3 | 22 | 0 | 0 | 1 | 0 | 0 | 92.4 | 75.3 | `110HvY` (87.8) |
| **`111A`** | 13 | 7 | 7 | 0 | 5 | 0 | 1 | 0 | 0 | 0 | 89.1 | 79.4 | `111AvL` (87.8) |
| **`111B`** | 12 | 2 | 4 | 1 | 0 | 6 | 0 | 1 | 0 | 0 | 83.3 | 68.2 | `111BvL` (87.8) |
| **`111C`** | 17 | 17 | 9 | 0 | 4 | 0 | 2 | 1 | 1 | 0 | 99.2 | 80.4 | `111CvM` (90.0) |
| **`111D`** | 24 | 24 | 14 | 0 | 9 | 0 | 0 | 1 | 0 | 0 | 98.2 | 81.7 | `111DvS` (90.0) |
| **`112A`** | 33 | 30 | 11 | 5 | 11 | 0 | 5 | 1 | 0 | 0 | 93.3 | 77.8 | `112AvW` (87.8) |
| **`112B`** | 17 | 17 | 7 | 0 | 8 | 0 | 2 | 0 | 0 | 0 | 96.4 | 79.7 | `112BvO` (87.8) |
| **`112C`** | 33 | 31 | 9 | 1 | 21 | 0 | 1 | 0 | 1 | 0 | 92.7 | 75.5 | `112CvY` (87.8) |
| **`112D`** | 33 | 31 | 9 | 3 | 20 | 0 | 0 | 1 | 0 | 0 | 95.3 | 76.4 | `112DvY` (87.8) |
| **`113A`** | 53 | 51 | 27 | 0 | 21 | 0 | 4 | 1 | 0 | 0 | 94.1 | 79.2 | `113AvY` (87.8) |
| **`113B`** | 13 | 13 | 7 | 3 | 1 | 0 | 2 | 0 | 0 | 0 | 95.5 | 82.9 | `113BvL` (87.8) |
| **`113C`** | 53 | 53 | 41 | 0 | 0 | 6 | 2 | 2 | 2 | 0 | 98.5 | 82.7 | `113CvY` (90.3) |
| **`CONN01`** | 9 | 9 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 96.9 | 86.6 | `CONN01vD` (90.0) |
| **`CONN01B`** | 13 | 13 | 12 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 96.8 | 87.5 | `CONN01BvI` (92.0) |
| **`CONN01C`** | 9 | 9 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 97.7 | 86.9 | `CONN01CvD` (90.0) |
| **`CONN02`** | 9 | 9 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 96.9 | 86.3 | `CONN02vC` (90.0) |
| **`CONN02B`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | `CONN02BvE` (90.3) |
| **`CONN02C`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 99.2 | 87.6 | `CONN02CvD` (90.3) |
| **`CONN03`** | 9 | 9 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 96.9 | 87.0 | `CONN03vC` (90.3) |
| **`CONN03B`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 87.5 | `CONN03BvE` (90.0) |
| **`CONN03C`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 99.2 | 87.6 | `CONN03CvD` (90.3) |
| **`CONN04`** | 9 | 9 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 97.7 | 86.5 | `CONN04vC` (90.0) |
| **`CONN04B`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | `CONN04BvE` (90.0) |
| **`CONN04C`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 88.5 | `CONN04CvE` (92.3) |
| **`CONN05`** | 8 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.2 | 87.8 | `CONN05vA` (90.3) |
| **`CONN05B`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | `CONN05BvF` (90.3) |
| **`CONN05C`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 88.5 | `CONN05CvA` (92.3) |
| **`CONN06`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.5 | `CONN06vE` (90.3) |
| **`CONN06B`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 88.0 | `CONN06BvB` (92.3) |
| **`CONN06C`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.6 | `CONN06CvD` (92.3) |
| **`CONN07A`** | 25 | 25 | 22 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 100.0 | 87.4 | `CONN07AvW` (90.3) |
| **`CROSSWALK_ENTERGENO`** | 59 | 59 | 23 | 17 | 0 | 0 | 6 | 0 | 1 | 12 | 95.9 | 82.1 | `EGC-S16-entergeno` (89.6) |
| **`ENTERGENO`** | 34 | 34 | 1 | 23 | 3 | 3 | 0 | 0 | 1 | 3 | 96.1 | 76.9 | `108EvC-entergeno` (87.8) |
| **`ENTERGENO3`** | 61 | 61 | 28 | 33 | 0 | 0 | 0 | 0 | 0 | 0 | 97.3 | 83.5 | `EGC-sci-v17X-18-entergeno` (91.9) |
| **`REV001`** | 12 | 12 | 9 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 98.2 | 86.4 | `REV001vI` (89.5) |
| **`REV001B`** | 33 | 32 | 28 | 0 | 0 | 0 | 4 | 0 | 1 | 0 | 98.8 | 86.3 | `REV001BvT` (92.3) |
| **`REV001C`** | 53 | 51 | 49 | 0 | 0 | 0 | 2 | 2 | 0 | 0 | 97.7 | 86.2 | `REV001CvU` (90.3) |
| **`REV001D`** | 79 | 79 | 68 | 0 | 0 | 0 | 7 | 0 | 4 | 0 | 99.6 | 85.8 | `REV001DvZ` (87.8) |
| **`REV001E`** | 25 | 15 | 7 | 1 | 1 | 4 | 12 | 0 | 0 | 0 | 90.4 | 78.3 | `REV001EvX` (88.3) |
| **`REV002A`** | 9 | 9 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 87.5 | `REV002AvC` (90.0) |
| **`REV002B`** | 27 | 26 | 16 | 0 | 5 | 0 | 5 | 1 | 0 | 0 | 96.3 | 83.1 | `REV002BvI` (90.3) |
| **`REV002C`** | 41 | 41 | 41 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | `REV002CvK` (90.3) |
| **`rBH`** | 61 | 61 | 60 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 100.0 | 88.4 | `rBH053` (89.8) |
| **`rDrugN`** | 53 | 53 | 48 | 0 | 0 | 0 | 5 | 0 | 0 | 0 | 97.23 | 88.56 | `rDrugN019` (92.3) |
| **`EMOL01`** (`EMOL01_R1`, `v1.0.0`) | 25 | `25 S1` | `18 A+, 3 A, 4 B` | 96.16 | 84.76 | `EMOL01vD` (90.0) |
| **`rNutr`** | 401 | 401 | 310 | 0 | 32 | 9 | 50 | 0 | 0 | 0 | 99.1 | 85.2 | `rNutr240` (92.3) |
| **`rOnc`** | 41 | 41 | 33 | 4 | 1 | 0 | 3 | 0 | 0 | 0 | 97.0 | 87.2 | `rOnc015` (92.3) |
| **`rHMed`** | 300 | 300 | 236 | 1 | 63 | 0 | 0 | 0 | 0 | 0 | 99.96 | 87.93 | `rHMed190` (92.4) |
| **`rHerbs`** | 100 | 100 | 53 | 0 | 0 | 4 | 43 | 0 | 0 | 0 | 98.4 | 85.5 | `rHerbs007` (92.4) |
| **`rSup`** | 48 | 48 | 48 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 89.1 | `rSup047` (92.3) |

## 3. Most Promising Findings (`S1_GOLD` × `A+` Flagship Discoveries)

Every finding below is live-executed on open-access public data, graded **`S1_GOLD`** methodological rigor × **`A+`** finding tier (`results/grader/finding_grades_all_2406_studies.json`), and cryptographically sealed under `ENTER-SHA256-MANIFEST/2.0`.

### 3.1 Highest-Priority Studies Across the Corpus (`Top Composite Priority Scores`)

| Study ID | Suite | Priority | Key Validated Finding |
| :--- | :---: | :---: | :--- |
| **`083FvQ`** | `083F` | **`94.4`** | Context-specific human Metformin atlas (`MILES`, `MASTERS`, bed-rest, 7d recovery) & decoupled organ-chip (`GSE330054`) reconciling tissue-specific AMPK/mitochondrial resilience |
| **`083FvS`** | `083F` | **`94.4`** | Human randomized arterial Quercetin trial (`GSE278420`, exact 924 randomization) reconciled with GTEx v8 3-artery vascular baseline |
| **`083FvA`** | `083F` | **`94.1`** | `SRL` isoform architecture (`ENST00000399609` / `537996` / `572111`) driving skeletal muscle calcium handling (`M11`), aging, and resistance-training adaptation |
| **`108IvS`** | `108I` | **`93.9`** | Cross-modal platform-invariant multi-omic resilience predictor (`Molecular_Resilience_Score_v2`) validated across independent cohorts |
| **`083FvT`** | `083F` | **`92.4`** | 10-vector human skeletal muscle resilience geometry across 11 cohorts (`A`, `S`, `E`, `D`, `R`, `I1`–`I5`) with SVD effective dimensionality |
| **`109FvR`** | `109F` | **`92.3`** | 5-ancestry HIV host-modifier GWAS & AFR LD decoupling firewall (`EBI GWAS Catalog v2` + `enter_coloc`/`enter_mr`) across `>1.08M` live single cells |
| **`CONN05CvA`** | `CONN05C` | **`92.3`** | 5-ancestry 1000G Phase 3 LD fine-mapping rescue: `OAS1` `rs10774671` collapses `131` EUR proxies to `1` causal splice variant across AFR/EUR/EAS |
| **`CONN04CvE`** | `CONN04C` | **`92.3`** | 1000G Phase 3 EUR/EAS/AFR audit flagging `3/5` HIV restriction GTEx cis-eQTLs (`APOBEC3G` AFR median $r^2 = 0.136$) for cross-ancestry LD fragility |
| **`rDrugN019`** | `rDrugN` | **`92.3`** | 5-ancestry pharmacogenetic audit of `14` `rDrugN` loci (`EUR`/`EAS`/`AFR`/`AMR`/`SAS`), identifying `3/14` EUR tagsets with AFR portability collapse |
| **`rSup047`** | `rSup` | **`92.3`** | ROSMAP `SIRT5` causal indel `rs34942769` (`AAAA>AAA`, `PIP = 0.9999`) collapses from EUR `6.86%` to EAS `0.00%` (monomorphic ancestry boundary) |
| **`rSup016`** / **`023`** / **`031`** / **`043`** | `rSup` | **`92.3`** | EUR+EAS+AFR Empirical-Bayes SuSiE-RSS credible-set shrinkage (`rSup016`), `FOXRED2` 3-tissue exact $2^K$ `HyPrColoc` (`rSup023`), 5-ancestry PRS stacking (`rSup031`), and 3-locus `APOE`/`LPA` MVMR (`F = 2,012.7`, `rSup043`) |
| **`CONN01BvI`** | `CONN01B` | **`92.0`** | `ORAI1` 49-tissue GTEx v8 conditional eQTL atlas (`20` independent signals; `rs4760125` Whole Blood/Pancreas + `rs7398511` Heart), anchoring SOCE-targeted therapeutic lead Zegocractin (`CM4620`) |

### 3.2 Latest Flagship Suite Breakthroughs (`v107.0.0`–`v113.0.0`)

- **Suite `rBH` (`rBH-ALL-R3`, `v112.0.0`, `61` studies, `61/61 S1_GOLD`, `60 A+ / 1 B`):** Unifies 2-year biohacking discourse (`42 × 496` `SVHT` isolating `16` orthogonal biological axes; community hype inversely correlates with human evidence, `Spearman ρ = -0.268`, gray-market peptides `+0.82` hype gap) with `86` deduplicated public dataset groups and `11/11` `enter-genomics` packages. Highlights include Blood `ARNTL` × FinnGen R12 `G6_SLEEPAPNO` (`PP.H4 = 0.6762`, `cis-TWAS Z = -6.1637`, `95% CS = 6 SNPs`, `rBH008`), `LPA` Liver × `E4_HYPERCHOL` (`PP.H4 = 0.4664`, `Z = +7.4504`), `GLP1R` Adipose × `E4_OBESITY` (`Z = -3.5224`), `GSE113764` paired human BAT/WAT (`PRDM16 d = +1.280`, `rBH010`), `25,048`-spot `GSE220442` Visium (`rBH049`), `41,435`-nucleus `GSE157783` midbrain PD Kitagawa decomposition (`rBH054`), **122-claim 5-Wave `LOWO-CV` Brier = `0.00107` (`AUROC = 1.0000`)**, **Domain `LODO-CV` Brier = `0.00071`**, and **18-bridge `LINK-19` `Precision@6 = 100.0%`, `Precision@8 = 87.5%`** (`rBH060`).
- **Suite `rSup` (`rSup_ALL_R2`, `v111.0.0`, `48` studies, `48/48 S1_GOLD × A+`):** Applies all `11/11` `enter-genomics` packages across `48` live public streams: `22`-cohort `9,422`-CS EBI SuSiE fine-mapping, `28.7M`-row 4-chromosome Bryois snRNA-seq brain rescue, `3,611`-spot Maynard Visium hex Moran's I, `3,400`-report FAERS active-comparator + `55,581`-report CAERS pharmacovigilance, and 3-Wave `LOWO-CV` (`W1+W2 -> W3 AUROC = 0.7727`, paralog-family leakage delta = `0.0011`).
- **Suite `109F` (`109F-R2`, `v110.0.0`, `25` studies, `25/25 S1_GOLD`, `23 A+ / 2 D`):** Multi-organ HIV host epigenetic recovery & single-cell resilience across `>1.08M` live single cells/nuclei and `>3.79M` methylation probes using frozen `ENTER-HIVRES-24` (`24` modules, `247` genes, `49` sentinel CpGs), closing `109FvN` (`327K`-CpG NAD+ depletion bounded null) and `109FvP` (`83.72%` Huber-IRLS proliferation confounding).
- **Suite `rDrugN` (`rDrugN_R1`, `v109.0.0`, `21` studies, `21/21 S1_GOLD`, `18 A+ / 3 D`):** Pharmacogenetic & drug–nutrient interaction firewall applying `11/11` `enter-genomics` packages across `46` public data streams, validating `9` prospective `CONN-rDN` edges (mean `ENTER-KIS 2.0` $P = 0.9283$).
- **Suite `REV001E` (`REV001E-R1`, `v108.0.0`, `25` studies) & `CONN07A` (`CONN07A-R1`, `v107.0.0`, `25` studies):** `REV001E` achieves exact `50.0%` (`15 SUPPORTED / 15 FALSIFIED`) hypothesis calibration across `21.05M` FAERS True-PS reports (`8/12` compounds $\ge 2\times$ bystander inflation) and closes `HYP-EC-0051` (`OXPHOS` $\beta = -0.4133$); `CONN07A` proves `ENTER-KIS 2.0` prospective calibration (`AUROC = 0.8403` vs topology-only `0.2847`) on `24` prospective donor-level & 10x Visium tests (`12` replicated vs `12` falsified/refined).

### 3.3 High-Value Empirical Falsifications & Epistemic Firewalls (`S1_GOLD × D` / `B`)

Programme EC-2026 treats rigorous falsification as a core scientific deliverable (`163` Tier `D` bounded nulls/refutations, `151` at `S1_GOLD` rigor):
- **Proliferation & Cell-Type Composition Confounding (`BRIDGE-008`):** Across bulk brain, skin, and immune cohorts, cell-proportion and proliferation shifts explain up to `83.72%` of apparent bulk DE (`109FvP`), attenuate `rBH055` atopic dermatitis barrier signals (`COMPOSITION_CONFOUNDED(-10.0)` -> grounded `B`), and invert bulk vs. endothelial `ORAI1` correlations (`GTEx 54-tissue ρ = +0.503` vs `GSE130727 endothelial ρ = -0.864`, `CONN01C`).
- **FAERS Bystander Inflation Firewall (`BRIDGE-010`):** Raw OpenFDA FAERS disproportionality inflates supplement/repurposing signals by `50.3×` (ursodiol, `CONN03C`) to `103.3×` (quercetin, `CONN01C`), while True-PS auditing across `97,585` `rBH012` reports reveals `0.0%` True-PS purity for sampled `CoQ10`/`Curcumin` vs `13.0%` `Niacin` and `10.0%` `Pyridoxine`.
- **Cross-Ancestry LD Portability Firewall (`BRIDGE-009`):** EUR-derived GWAS/eQTL tagsets collapse in AFR/EAS populations for `OAS1`, `SRL`, `APOBEC3G`, `SIRT5` (`rs34942769`), and `3/14` `rDrugN` pharmacogenetic loci—requiring multi-ancestry fine-mapping before translational claim promotion.

### Suite `rNutr` Waves 2–4 (`rNutr_W4_Unified_401`, `v124.0.0`, `DRIFT-118` — 300 New Studies Unifying `rNutr000`–`rNutr400` Across Tracks 1–40)

- **401-Study Unified Open-Access Nutrition & Multi-Omic Genomics Atlas (`11/11` `enter-genomics` Packages):** Extends Suite `rNutr` in-place from `101` (`rNutr_R2`) to **`401` live studies (`rNutr000`–`rNutr400` across Tracks 1–40; `+300` new studies across Wave-2 `rNutr101`–`rNutr200`, Wave-3 `rNutr201`–`rNutr300`, and Wave-4 `rNutr301`–`rNutr400`)**, crossing the **`3,064`-study** repository milestone across `166` cumulative hydrated human GEO cohorts, `296` remote Tabix EBI eQTL Catalogue R8 × FinnGen R12 triplets, and `28` CDC NHANES 2017–2023 `.XPT` survey files under `PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, and `BAR_INCREMENT=0`.
- **Flagship Waves 2–4 Empirical Findings (`342/401` = `85.3%` BH `FDR < 0.05`):** **Wave-2 (`87/100` BH `FDR < 0.05`)**: `52` full-matrix cohorts (`N=6,681`), `78` Tabix triplets (`SORT1 PP.H4=0.9972`, `MCM6 0.9911`, `IL7R` splicing rescue `+0.1560`), `2,233`-methylome `RSL-R11` clock transport (`LOCO MSE=2591.94`), `3,506` paired BA9 RNA-vs-proteomics genes (`GSE68719`, $r=+0.3689$, OXPHOS $r=+0.2704$), `30`-agent (`2,600`-report) FAERS Woolf CIs, `25`-bridge `LINK-19` (`P@5=P@10=100%`), `402`-claim `2-Wave LOWO-CV` `Brier=0.08027` (`AUROC=0.9681`). **Wave-3 (`88/100` BH `FDR < 0.05`)**: `33` new cohorts (`106` cumulative `N=10,375`), `89` Tabix triplets across `14` organs × `20` endpoints, `8` AlphaFold v4 (`<=8 Å` cofactor pocket `+4.41` to `+25.56 pLDDT`, all 999-perm $p=0.001$) + `7` RCSB PDB co-structures, paired colon ATAC/RNA (`GSE349316`/`349317`), repeated muscle disuse memory (`GSE310344`/`310743`) + Metformin bed-rest RCT (`GSE224900`), `24h` circadian blood cosinor (`GSE113883`, `N=153`, `SIRT1 p=3.77e-4`), `40`-agent dual OpenFDA `CAERS` (`3,766` reports) vs `FAERS` exposing `+47` to `+89 pp` attribution blind spot, `50` cross-chromosome pure nulls (`FPR@0.80=0.0000`, median `PP.H4=0.00399`), `30`-bridge `LINK-19` (`P@5=P@10=100%`), `602`-claim `3-Wave LOWO-CV` `Brier=0.07149` (`AUROC=0.9744`). **Wave-4 (`78/100` BH `FDR < 0.05`)**: `60` hydrated cohorts (`166` cumulative), `28` CDC NHANES `.XPT` files (`biotypes_falsified=True` `max silhouette=0.3116`, Goldberg EI:BMR `<0.90` `+204.4%` sugar–HOMA-IR shift, 25(OH)D saturation at `75 nmol/L`, UMFA `1.212x` spike `>400 mcg/d`, BRINDA hsCRP `+6.35 pp` masked iron deficiency in obesity, menopausal urate `+0.772 mg/dL` $p=5.28\times 10^{-77}$, Iron×VitD `OR=1.818`), `78` Tabix triplets (`296` cumulative), `100` cross-chromosome pure nulls (`FPR@0.80=0.0100`, median `PP.H4=0.00263`), `16` AlphaFold v6 + `6` PDB co-structures (`TET2 ΔpLDDT=+52.10`, `TFEB +27.50`), Ensembl 1000G 5-ancestry selection (`HFE Fst=0.9208`, `ALDH2 0.8725`, `LCT/MCM6 0.5310`), `4` Dual-Backfire Pareto-optimal interventions (`VitaminC_TET2_CHIP +0.7725`), `802`-claim `4-Wave LOWO-CV` `Brier=0.07628` (`AUROC=0.9574`), `40-Track LOTO-CV` `Brier=0.07470` (`AUROC=0.9582`), unified `401`-study SQLite FTS5 + GraphML KG (`734` nodes, `1,140` edges, `0` collisions).
- **Hardening & Decoupled Grading (`enter-conjectures-grader v2.108.0`, `DRIFT-118`):** Scrubbed all `3` `/tmp/rnutr_w4/` path leaks in `src/suite_rnutr/run_rnutr_w4_301_400.py`, `notebooks/rNutr_W4_301_400_Pipeline.ipynb`, and `tests/rNutr/test_rnutr_w2_w3_w4_unified_401_suite.py` (`0` bare asserts, `0` path leaks), expanded normalized `ENTER-KIS 2.0` claims `101 -> 401`, sealed `495` unified files under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0`, and graded **`401/401 S1_GOLD`** (`310 A+` BH FDR<0.05 clean, `32 B` `BRIDGE-008` sign-inverted, `9 C` nominal-only, `50 D` grounded empirical nulls; mean rigor `99.14`, mean priority `85.15`, top **`rNutr240` (92.3)**).

### Suite `rDrugN` Wave-4 (`rDrugN_W4`, `v123.0.0`, `DRIFT-117` — 12 Live Multi-Omic & Structural Pharmacogenomics Studies Unifying `rDrugN000`–`rDrugN052`)

- **53-Study Unified Open-Access Pharmacogenomics Atlas (`11/11` `enter-genomics` Packages):** Extends Suite `rDrugN` in-place from `41` to `53` live studies (`rDrugN000`–`rDrugN052` across Waves 1–4; `+12` Wave-4 studies `rDrugN041`–`rDrugN052`, `47` deduplicated live public datasets, `12` new `CONN-RDN-030`–`041` edges, `12` `BRIDGE-RDN-25`–`36` bridges) under `PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, and `BAR_INCREMENT=0`.
- **Flagship Wave-4 Empirical Findings (`15/36` `REV001E` Hypotheses `SUPPORTED`, `21/36` `FALSIFIED_BOUNDARY`):** `7/7` primary microglia/glial loci prior-stable (`rDrugN041`); `5` secreted/shed Synapse Ledger proteins (`BDNF`, `NTRK2`, `NLGN1`, `BST1`, `IL7R`) reach $p < 10^{-5}$ in Plasma SomaScan `QTD000584` (`rDrugN042`); `(2S,6S)-HNK` (`GSE233226`) survives `102CvA` 4-gene cassette LOO (`retention=1.0`, TOST stress equiv `True`, `rDrugN043`); **62-section human dlPFC 10x Visium atlas** (`GSE307403`, **`277,851` spots**, **`1,630,158` edges**) proves donor-collapsed `HTR2A–GRM2` Moran's $I=+0.02866$ ($p=3.80 	imes 10^{-21}$) and 6-lineage NNLS-deconvolved `KCC2–OXPHOS` Moran's $I=+0.03945$ ($p=6.41 	imes 10^{-29}$, `rDrugN044`); `GSE5281` AD cortex (`N=161`) replicates `MAM <-> OXPHOS` dominance over `FOXRED2` ($r=+0.7572$ vs $+0.0361$, Steiger $p=2.012 	imes 10^{-16}$, `rDrugN046`); `GSE74193` (`N=675`, `232,871` pairs) identifies `7` DLPFC `cis-meQTL` Kennedy/Synapse genes (`rDrugN047`); `enter_ldsc` `CHR_X_NON_PAR` quarantines `4/4` non-PAR chrX loci (`rDrugN048`); `GSE11882` (`N=173`) confirms mitotic-residualized `NUP93/NUP153/LMNA <-> OXPHOS` coupling ($r=-0.2493$, $p=9.75 	imes 10^{-4}$, `rDrugN049`); **17 live RCSB PDB complexes** × DeepMind `AlphaMissense` (`pocket=0.632` vs `surface=0.538`, MW $p=6.037 	imes 10^{-3}$) + **CPIC 9-population `CYP2D6`** (`4.41x` IM+PM fold range, `SHIELD-INV-028` TV `0.12`–`0.41`, `rDrugN050`); GTEx v10 `112B` `TREH` Gut+Liver/Brain ratio `59.03x` + `7/7` `ClinicalTrials.gov` v2 SAE tables + `6/6` premarket FAERS `bot_MISS` (`rDrugN051`); **4-Wave `LOWO-CV` `AUROC=1.000` (`Brier=0.0955`)** & **4-Domain `LODO-CV` `AUROC=1.000` (`Brier=0.0742`)** (`rDrugN052`).
- **Hardening & Decoupled Grading (`enter-conjectures-grader v2.107.0`, `DRIFT-117`):** Scrubbed `/working_dir/` container paths in `src/rdrugn4_suite/core_w4.py` & tests (`0` bare asserts, `0` path leaks), reconciled `5` auto-formatted `NA`/`0` prose fields in `docs/Suite_rDrugN_W4_Master_Summary.md`, expanded normalized `ENTER-KIS 2.0` claims `61 -> 97`, sealed `245` unified files under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0`, and graded **`53/53 S1_GOLD`** (`48 A+ / 5 D`; Wave-4: **`11 A+ / 1 D`** with grounded Tier `D` on `rDrugN045` where `0/3` preregistered hypotheses were supported; mean rigor `97.23`, mean priority `88.56`, top **`rDrugN019` (92.3)**).

### Suite `rHMed` (`rHMed_W3_Unified_300`, `v122.0.0`, `DRIFT-116` — 300 Unified Live Herbal-Medicine Genomics Studies Across Waves 1–3)

- **Unified 300-Study, 11-Package `enter-genomics` Atlas (`rHMed001`–`rHMed300`):** Upgrades Suite `rHMed` in-place from `100` to `300` live studies across `30` tracks (`A`–`AD`; `W1_R3` `rHMed001`–`rHMed100`, `W2_R2` `rHMed101`–`rHMed200`, `W3_R1` `rHMed201`–`rHMed300`) invoking all `11/11` `enter-genomics` packages (`3,300` executions) and passing `30/30` `BB2014` hierarchical FDR track families ($q_1 = q_2 = 0.05$) under `PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, and `BAR_INCREMENT=0`.
- **Multi-Omic, Structural, Cheminformatics & Evolutionary Benchmarks:** `203` GRCh38 genes (`202/203` Open Targets + `LINC03112`), `39,756` live GTEx v8 cis-eQTL rows (`197` genes) & `15,330` sQTL rows (`135` genes), `299/300` real `variantId`-aligned exact ABF coloc (`292/300` `eQTL×sQTL`, zero `np.roll`; `rHMed255` explicit `bot_MISS` with `1` shared SNP), `200` `gnomAD v4.1` genes (`28` strict `LOEUF < 0.35`), `197` AlphaFold DB v4 structures (`97.0%`), `1,000` live SigCom LINCS L1000 signatures (Urolithin A Pareto-optimal `+5.4113` vs. Hyperforin backfire `-1.9715`), `16` ChEMBL gut-microbial secondary metabolites (`Dihydroberberine` CNS-MPO `5.775`, `Urolithin A` `5.250`, `Genistein` max `pChEMBL = 8.77`), `32` HPA secretome targets (`19` intracellular / `11` secreted / `2` shed), `41` PubChem 881-bit mimicry pairs (`Withaferin A ~ Cortisol` `0.7288`, `Resveratrol ~ Dopamine` `0.7281`, `Berberine ~ Melatonin` `0.7269`), `902` ENCODE `cCRE`s (`LMNA` `126`, `ISG15` `88`, `LIMD1` `83`), `PhyloP` homeostatic vs. xenobiotic divergence ($p = 0.002254$), `CYP2C19*2` `rs4244285` $F_{ST} = 0.3450$, `GenAge` (`OR = 15.707`, $p = 1.153 	imes 10^{-28}$) & `CellAge` (`OR = 5.667`, $p = 2.326 	imes 10^{-16}$), and `ORAI1` (`19.934`) & `TFEB` (`10.504`) poly-proline stalling triplets / 1,000 aa (`LINK-19` biophysical proof).
- **Falsification, Pharmacovigilance & Prospective Calibration:** `50`-pair negative-control falsification (`IVW FPR = 0.0400`, `0/50` coloc `PP.H4 >= 0.80`); `15`-herb OpenFDA FAERS True-PS audit exposing bystander inflation (`cranberry 100.13x`, `curcumin 100.0x`, `saw palmetto 96.0x`); 3-wave `LOWO-CV` `Brier = 0.08101`, `AUROC = 0.8581`, `ECE = 0.01381` (`3.26x` Brier drop vs. W1-R2 `0.26379`); `LINK-19` prospective `Precision@5 = 80.0%` & `Precision@20 = 80.0%`; `768`-edge zero-collision SQLite KG (`300 + 468`).
- **Hardening & Decoupled Grading (`enter-conjectures-grader v2.106.0`, `DRIFT-116`):** Replaced `3` bare `assert`s in `step2_run_rhmed_w2_r2_unified_200.py` with `RuntimeError` guards (`-O`-safe), scrubbed `39` hardcoded container/scratch paths across `4` scripts + `2` notebooks, generated `300` normalized `ENTER-KIS 2.0` claims, and sealed `365` files under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0`; graded **`300/300 S1_GOLD`** (`236 A+` cross-tissue `coloc PP.H4 >= 0.50` & composition-clean, `1 A` `rHMed255` `coloc_pph4 = bot_MISS`, `63 B` = `62` organ-restricted `coloc PP.H4 < 0.50` + `1` `COMPOSITION_CONFOUNDED` `rHMed082`; mean rigor `99.96`, mean priority `87.93`, top **`rHMed190` (92.4)**).

### Suite `rHerbs` (`rHerbs_R2`, `v118.0.0`, `DRIFT-112` — 100 Live Herbal-Genomics Studies Across 10 Tracks)

- **Uniform Live Public-Data Execution (`100/100` Studies):** All `100` studies (`rHerbs001`–`rHerbs100` across `10` tracks) run under `PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, and `BAR_INCREMENT=0`, cutting explicit `bot_MISS` records from `43` to `31` (`-27.9%`) with `0` zero-imputation violations.
- **Pharmacovigilance, GWAS, Full-Probe Transcriptomics & Genetic Triangulation:** `16/22` live OpenFDA FAERS True-PS audits separate genuine signals (`Kratom 92%` True-PS; `Kava 25%` with `7` hepatic reports) from bystander inflation (`Turmeric 0%`, `Valerian 50.0x`); `20/20` live GWAS Catalog v2 genes; full-probe `GSE43292` (`33,297` probes, `CR2` $\beta=+0.1376$, $p=10^{-6}$), `GSE67504` (`27,561` probes, `ACAT p=0.0018/0.0035`), and `GSE74000` (`54,613` probes, `39` DEGs); 4-method `enter_mr` × `enter_coloc` prior robustness × `enter_twas` correlated Stouffer across `15` targets (`ABAT` `PP.H4=0.9975`, `NFE2L2` `0.9852`, `LDLR` `0.8737`); OOF calibration `5-Wave LOWO-CV Brier=0.04447` and `10-Track LODO-CV Brier=0.04160` (`AUROC=0.9983`).
- **Hardening & Decoupled Grading (`enter-conjectures-grader v2.102.0`, `DRIFT-112`):** Scrubbed container/scratch/Colab paths across `src/rherbs_suite/` (`6` modules) and `notebooks/rHerbs_R2_001_100_Colab.ipynb`, fixed `<built-in function min>` doc typo, generated `100` normalized `ENTER-KIS 2.0` claims, and sealed `111` files under tri-schema + Merkle `ENTER-SHA256-MANIFEST/2.0`; graded **`100/100 S1_GOLD`** (`53 A+`, `4 C`, `43 D`; mean rigor `98.4`, mean priority `85.5`, top **`rHerbs007` (92.4)**).

### Suite `EMOL01` (`EMOL01_R1`, `v121.0.0`, `DRIFT-115` — 25 Live Molecular & Drug Discovery Studies Bridging `enter-mol` & `enter-genomics`)
- **Scope & Public Data:** `25` studies (`EMOL01v0` preflight + `EMOL01vA`–`EMOL01vX` across Tracks 0 & A–F) exercising `12/12` `enter-mol` subsystems, `11/11` `enter-genomics` packages, and `10/10` separation rules (`SEP-001`–`SEP-010`) across `12` open streams (`48` UniProt/Open Targets proteins, `40` experimental PDB + `28` AlphaFold DB v4 structures, `8,200+` ChEMBL v35 bioassays, `7` MoleculeNet/TDC ADMET datasets, `639` SAMPL/FreeSolv calorimetry molecules, `1,600` live OpenFDA FAERS reports, `8,224` ClinicalTrials.gov v2 trials, `171` Europe PMC publications).
- **Decoupled Grading (`enter-conjectures-grader v2.105.0`, `DRIFT-115`):** `25/25` **`S1_GOLD`** (mean rigor `96.16`, mean priority `84.76`, top `EMOL01vD` at `90.0`); decoupled **`18 A+` / `3 A` / `4 B`** (separating governance/bar-ledger/KIS-2.0 audits `EMOL01v0/vW/vX` -> `Tier A` and partial-gate/tension studies `EMOL01vB/vE/vO/vS` -> `Tier B` from the `18` cross-modal empirical studies).
- **Flagship Empirical Findings:** Global AF4 pLDDT fails to predict small-molecule druggability (`rho = 0.277, p = 0.0564`) vs experimental PDB density (`rho = 0.476, p = 6.37e-4`) (`EMOL01vA`); `6/8` (`75.0%`) unrelaxed high-confidence AF4 apo pockets trigger PoseBusters VdW clashes (`EMOL01vG`); `75` OMIM pathogenic Ca²⁺ channel/SERCA missense variants cluster at median `11.81 Å` vs `41.24 Å` background (`p = 9.48e-6`, `EMOL01vD`); cold Bemis-Murcko splits cut apparent affinity `R^2` by `48.50%` (`EMOL01vF`); `116` chirality-blind 2D fibre collisions (`2.35 pChEMBL` spread, `EMOL01vI`); `121` `5-HT2A`/`5-HT2B` valvulopathy cliffs (`EMOL01vJ`); `7/7` cold-Murcko split-conformal ADMET coverage (`92.73%`, `EMOL01vQ`); `4.742x` OpenFDA FAERS bystander inflation stripped + `12` True-PS ILD hits on Trastuzumab deruxtecan (`EMOL01vR`); `11` zero-imputation `Lifted[T]` Pareto-optimal targets (`EMOL01vV`); `6/6` open problem bars `EMPTY` (`BAR_INCREMENT = 0`, `EMOL01vW`).

### Suite `rNutr_R2` (`v2.0.0`, `v120.0.0`, `DRIFT-114` — 101-Study Nutrition, Discourse & Tabix Multi-Omic Genomics Upgrade)
- **Full Hydration & Live Tabix Coloc (`rNutr000`–`rNutr100`):** Upgraded Suite `rNutr` in-place to `101` live studies (`rNutr000` 2-year `r/nutrition` hype vs. evidence `Spearman rho = -0.7697`, TV overclaim bound `0.1445`, GTEx 54-tissue SVHT `10` axes = `91.99%` variance; `21` fully hydrated human GEO cohorts `N = 2,162` with `0` `METADATA_ONLY`; `10x Visium DLPFC 151673` `3,639` spots Moran's `I = 0.9547`; `51/51` live Tabix EBI eQTL Catalogue R8 × FinnGen R12 loci with `H2_FINEMAPPED` `SORT1` `PP.H4 = 0.9972` & `MCM6` `0.9911`, `MTHFR` `0.6932`, `FADS1` `0.6750`, and `PP.H3` firewall on `LPA`/`PDCD1`/`GLP1R`/`PCSK9`; `1,600` OpenFDA FAERS True-PS reports with Woolf 95% CIs; `202`-claim dual LOTO/LODO-CV `Brier = 0.08371` / `AUROC = 0.9749`; `20`-bridge `LINK-19` `Precision@10 = 100.0%`).
- **Decoupled Grading (`enter-conjectures-grader v2.104.0`, `DRIFT-114`):** `101/101` **`S1_GOLD`** (mean rigor `99.79`, mean priority `80.75`, top `rNutr095` `92.3`), honestly calibrated to **`57 A+`** (up from `29` in R1; `9` flagged `is_causal_genetics=True`), **`32 B`** (`BRIDGE-008` macrophage-composition sign flip in `GSE43292`), and **`12 D`** (`BH FDR >= 0.05` bounded nulls) rather than rubber-stamping `101/101 A+`.

### Suite `rOnc` Wave-2 (`rOnc_W2_R1`, `v119.0.0`, `DRIFT-113` — 20 Live Oncology Studies Unifying `rOnc000`–`rOnc040`)

- **Unified 41-Study Open-Access Oncology Atlas (`11/11` `enter-genomics` Packages):** Extends Suite `rOnc` in-place from `21` to `41` live studies (`rOnc000`–`rOnc040` across `10` tracks A–J and `152` deduplicated public dataset streams; `73` newly onboarded in Wave 2) under `PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, and `BAR_INCREMENT=0`.
- **Flagship Wave-2 Discoveries (`rOnc021`–`rOnc040`):** `BCMA×CD3` ER-Ca2+ overload (`r=+0.888`) & `MMRF-COMMPASS` `>=75y` mortality (`OR=3.91`, stripping `10.41x` FAERS bystander inflation, `rOnc021`); dual `PD-1/VEGF` `NVU`–`CD8+/IL7R` coupling (`partial r=+0.285`, `7q22.3 PP.H4=0.9930`, `rOnc022`); `PRISM 24Q2` (`901` lines) DDR-stratified ADC collateral hits (`rOnc023`); human `BNT162b2` mRNA (`p=5.81e-11`) & `HPV` vaccine `OAS1-MHC-I` priming (`rOnc024`); `FinaleDB` (`88` plasma WGS runs) fragmentomics + `5hmC` stacking (`Sens@99%Spec` `15.0%`→`52.6%`, `rOnc029`); `GTEx DTHHRDY` ischemia-filtered `SCAN-B` (`n=2,620`) / `METABRIC` (`C=0.6166`) breast de-escalation (`rOnc030`); `8`-section human `10x Xenium` brain-met vs glioma (`rOnc034`); `BeatAML2` Venetoclax Monocytic/`MCL1` escape (`partial r=+0.683`, `p=1.13e-51`, `rOnc035`); human `DRG` `10x Visium` + `234`-neuron `SARM1/NMNAT2` & `CTR1 >> OCT2` CIPN atlas (`rOnc037`); and `rOnc039` (`S1_GOLD × D`) falsifying `6/6` viral pan-cancer repurposing claims across `908` `PRISM 24Q2` lines and proving `26.1%` unadjusted random-panel false positives.
- **Hardening, Calibration & Decoupled Grading (`enter-conjectures-grader v2.103.0`, `DRIFT-113`):** Normalized all `41` unified `ENTER-KIS 2.0` claims (`36` `CONN-RONC-*` edges, `14` `TENS-RONC-*` contradictions), achieved `2-Wave LOWO-CV Brier = 0.00410` (`LINK-19 P@5=P@10=100%`), sealed `138` unified files under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0`, and graded **`41/41 S1_GOLD`** (`33 A+`, `4 A`, `1 B`, `3 D`; Wave 2: `18 A+`, `1 A`, `1 D`; mean rigor `97.0`, mean priority `87.2`, top **`rOnc015` (92.3)**).

## 4. Most Remarkable `enter-connections v2.0.0` Results

`enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS rules PASS) synthesizes all `3,064` studies across `107` suites into a single queryable knowledge graph (`connections/databases/build/enter_kg.sqlite` & `enter_kg.graphml`).

### 4.1 Knowledge Graph & Discovery Engine Scale (`v124.0.0`)

| Metric | Live Value (`v124.0.0`) | Delta vs. `v123.0.0` | Governance / Verification |
| :--- | :---: | :---: | :--- |
| **Knowledge Graph Nodes** | **`3,908`** | `+386` | `enter_kg.sqlite` + `enter_kg.graphml` |
| **Knowledge Graph Edges** | **`19,190`** | `+7,537` | Full study/entity/claim provenance |
| **Dataset-Overlap Pairs (`LINK-08`)** | **`9,406`** | `+5,867` | `149` shared-dataset connections explicitly flagged (`KIS-05`) |
| **Atomic Claims (`ENTER-KIS 2.0`)** | **`5,020`** | `+473` | `0` missing provenance (`KIS-01`), `0` auto-promotion |
| **Canonical Entities** | **`737`** | `+86` | `0` ambiguous quarantined (`KIS-11`) |
| **Discovered Connections** | **`581`** | `+51` | `55 K1`, `431 K2`, `65 K3`, `2 K4`, `10 KD`, `15 KM`, `3 KX` (`16` algorithms) |
| **Preserved Contradictions** | **`160`** | `0` | `0` auto-resolved (`KIS-03`); 4 KIS-2.0 axes |
| **Cross-Suite Scientific Bridges** | **`20`** | `0` | `10` seed + `10` novel (`KIS-15`) |
| **Falsifiable Hypotheses** | **`53`** | `0` | `36` prioritized + `17` proposed (`KIS-16`, `BAR_INCREMENT=0`) |
| **Explicit `bot_MISS` Records** | **`707`** | `+46` | `0` missing-as-zero violations (`KIS-02`) |
| **KIS Governance Validation** | **`30/30 PASS`** | `0` | `55` SHA-256-sealed files (`0` mismatches, `KIS-27`) |

### 4.2 Top `K1_ESTABLISHED` Multi-Suite Convergence Hubs

| Connection ID | Algorithm | `E` Score | `P` Score | Cross-Suite Convergence Finding |
| :--- | :---: | :---: | :---: | :--- |
| `CONN-00380` | `LINK-17` | `97.53` | `87.50` | Knowledge-graph community #2 (0/1/2/3-Hop Astrocyte-Neuron Spatial Coupling (enter_spatial Layer-Restr... |
| `CONN-00379` | `LINK-17` | `97.43` | `87.50` | Knowledge-graph community #1 (12-locus x 5-ancestry portability & Fst atlas: 5/11 eQTL-mapped loci fla... |
| `CONN-00420` | `LINK-20` | `97.43` | `75.05` | Atlas v9 target NFKB1 (tier UNKNOWN) triangulated across 8 studies |
| `CONN-00462` | `LINK-25` | `97.43` | `74.45` | Triangulation of genetic-causal and observational evidence for NFKB1 |
| `CONN-00031` | `LINK-01` | `97.43` | `73.75` | Shared gene NFKB1 converges across 7 suites (8 studies) |
| `CONN-00052` | `LINK-02` | `97.43` | `73.25` | Pathway CCT_TRIC recurs across 17 suites (17 studies) |
| `CONN-00042` | `LINK-01` | `97.38` | `78.25` | Shared gene SLC7A11 converges across 7 suites (12 studies) |
| `CONN-00437` | `LINK-20` | `97.35` | `79.55` | Atlas v9 target NAMPT (tier UNKNOWN) triangulated across 14 studies |
| `CONN-00460` | `LINK-25` | `97.35` | `78.95` | Triangulation of genetic-causal and observational evidence for NAMPT |
| `CONN-00029` | `LINK-01` | `97.35` | `78.25` | Shared gene NAMPT converges across 11 suites (14 studies) |
| `CONN-00065` | `LINK-02` | `97.23` | `77.75` | Pathway TPE_OLD recurs across 8 suites (16 studies) |
| `CONN-00349` | `LINK-16` | `97.21` | `80.00` | Co-implicated gene pair: LMNA & SRL across 6 suites |
| `CONN-00384` | `LINK-17` | `97.20` | `83.00` | Knowledge-graph community #6 (GSE121212, GSE32924, ATOPIC_DERMATITIS, ESR1) spanning 5 suites |
| `CONN-00436` | `LINK-20` | `97.17` | `79.55` | Atlas v9 target ODC1 (tier UNKNOWN) triangulated across 11 studies |
| `CONN-00465` | `LINK-25` | `97.17` | `78.95` | Triangulation of genetic-causal and observational evidence for ODC1 |
| `CONN-00034` | `LINK-01` | `97.17` | `78.25` | Shared gene ODC1 converges across 8 suites (11 studies) |

### 4.3 All `20` Cross-Suite Scientific Bridges (`BRIDGE-001`–`BRIDGE-020`)

| Bridge ID | Type | Title |
| :--- | :---: | :--- |
| **`BRIDGE-001`** | Seed (`K1_CANONICAL`) | Splicing & Isoform Architecture as a Cross-Organ Genetic Mechanism (SRL, MAPT, BIN1, OAS1) |
| **`BRIDGE-002`** | Seed (`K1_CANONICAL`) | Bioenergetic & Mitochondrial Translation Resilience Across Brain, Heart, and Aging |
| **`BRIDGE-003`** | Seed (`K1_CANONICAL`) | Innate Immunity, OAS-RNase L-RTCB RNA Repair, and Neuro-Systemic Inflammation |
| **`BRIDGE-004`** | Seed (`K1_CANONICAL`) | Glutamatergic Excitotoxicity, ER Ca2+ Homeostasis, and Synaptic Resilience |
| **`BRIDGE-005`** | Seed (`K1_CANONICAL`) | Sex-Dependent Bioenergetics, X-Chromosome Inactivation (XCI), and Estrogen Signaling |
| **`BRIDGE-006`** | Seed (`K1_CANONICAL`) | ER Protein Quality Control, FOXRED2/TXNDC16, and 6-BrTrp Metabolic Stress |
| **`BRIDGE-007`** | Seed (`K1_CANONICAL`) | Host Immunogenomics, Viral Restriction, and Cancer-HIV Molecular Compensation |
| **`BRIDGE-008`** | Seed (`K1_CANONICAL`) | Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap |
| **`BRIDGE-009`** | Seed (`K1_CANONICAL`) | LD Proxy & Horizontal Pleiotropy Boundaries in MR/Colocalization Triangulation |
| **`BRIDGE-010`** | Seed (`K1_CANONICAL`) | Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation |
| **`BRIDGE-011`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-01): Shared gene NFKB1 converges across 7 suites (8 studies) |
| **`BRIDGE-012`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-20): Atlas v9 target NFKB1 (tier UNKNOWN) triangulated across 8 studies |
| **`BRIDGE-013`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for NFKB1 |
| **`BRIDGE-014`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-01): Shared gene SLC7A11 converges across 7 suites (12 studies) |
| **`BRIDGE-015`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-01): Shared gene NAMPT converges across 11 suites (14 studies) |
| **`BRIDGE-016`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-20): Atlas v9 target NAMPT (tier UNKNOWN) triangulated across 14 studies |
| **`BRIDGE-017`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for NAMPT |
| **`BRIDGE-018`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-01): Shared gene ODC1 converges across 8 suites (11 studies) |
| **`BRIDGE-019`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-20): Atlas v9 target ODC1 (tier UNKNOWN) triangulated across 11 studies |
| **`BRIDGE-020`** | Data-Driven (`K1_ESTABLISHED`) | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for ODC1 |

### 4.4 Preserved Contradictions (`160` Tensions) & Top Prioritized Hypotheses (`51`)

- **Contradiction Taxonomy (`ENTER-KIS 2.0`, `160` unresolved, `automatic_resolution = false`):**
  - `CONFOUNDER_OR_COMPARTMENT_ATTENUATION`: **`144`** (`90.0%`) — bulk tissue composition, proliferation, or compartment-specific Simpson inversions.
  - `ISOFORM_SPLICING_VS_TOTAL_MRNA`: **`9`** (`5.6%`) — exon/intron sQTL mechanisms masked in gene-level bulk mRNA (`SRL`, `MAPT`, `OAS1`, `BRIDGE-001`).
  - `ASSAY_CAPTURE_ASYMMETRY`: **`4`** (`2.5%`) — platform probe absence or snRNA vs. bulk capture differences.
  - `METADATA_PRECEDENCE_ARTIFACT`: **`3`** (`1.9%`) — legacy release string or cross-tissue coloc maxima notation (`NDUFS1`, `SRL`, `KIS-13`).
- **Top Actionable Hypotheses (`36 PRIORITIZED`, `17 PROPOSED`):**
  - **`HYP-EC-0001`–`HYP-EC-0010` (`P = 98.0`, `PRIORITIZED`):** Mechanistic falsification protocols directly paired with `BRIDGE-001`–`BRIDGE-010` (splicing architecture, mitochondrial translation, `OAS–RNase L–RTCB`, ER Ca2+/`ORAI1`, XCI bioenergetics, `FOXRED2`/`TXNDC16`, HIV–cancer compensation, composition confounding, LD pleiotropy, and FAERS/CT.gov triangulation).
  - **`HYP-EC-0039` (`P = 82.3`, `LINK-19` `HYPOTHESIS_ONLY`):** Unexplored bridge **`ORAI1 <-> TPE_OLD`** (`Adamic-Adar = 2.88`) linking SOCE calcium signaling to telomere-position-effect aging.
  - **`HYP-EC-0040` (`P = 82.3`, `LINK-19` `HYPOTHESIS_ONLY`):** Unexplored bridge **`CCDC71L <-> PDCD1`** (`Adamic-Adar = 4.53`) linking metabolic/adipose GWAS risk to T-cell checkpoint exhaustion.

### 4.5 Latest Cross-Corpus Integration Impact (`Suite rBH` & `Suite rSup`)

- **Suite `rBH` (`v112.0.0`):** **`194`** cross-suite connections link `rBH` (`41.7%` of all `468` connections), expanding `K1_ESTABLISHED` convergence on `NAMPT` (`11` suites / `14` studies), `NFKB1` (`7` suites / `8` studies), `SLC7A11` (`7` suites / `12` studies), `ODC1` (`8` suites / `11` studies), `HDAC1` (`8` suites / `11` studies), `LMNA & SRL` (`6` suites), `TPE_OLD` (`8` suites / `16` studies), and `AnAge` (`10` suites).
- **Suite `rSup` (`v111.0.0`):** **`144`** cross-suite connections link `rSup` across nutritional, multi-ancestry SuSiE, Bryois snRNA, and FAERS/CAERS active-comparator axes.


## Suite `rOnc` (`rOnc_R1` + `rOnc_W2_R1`, v2.0.0 — `v119.0.0`, `DRIFT-113` · 41-Study Unified Multi-Omic Oncology & Molecular Resilience Suite)

- **Scope & Live Public Data:** `21` live open-access oncology & statistical-genomics studies (`rOnc000`–`rOnc020`, Preflight + Tracks A–E) translating `r/Oncology` clinical controversies (Dec 2024 – Dec 2026) across all `11/11` `cheungngo/enter-genomics` packages, `6` `10x Visium` solid-tumor sections (`21,987` spots), `GSE120575` (`7,334` CD8⁺ ICB cells), `GSE132465` (`63,689` CRC cells), `GSE176078` (`100,064` BRCA cells), `DepMap 24Q4` (`1,178`–`1,673` CRISPR lines), `6` `CPTAC` MS proteomes (`1,131` tumors), `GDSC2` (`3,470` PARPi curves), `8` `TCGA/GDC` WGS cohorts (`4,199` cases), `SU2C/PCF 2019` mCRPC (`444` clinical), `1000G Phase 3` (`5` ancestries), `gnomAD v4.1`, `ChEMBL v34`, `Open Targets v4`, `OpenFDA FAERS True-PS`, and `ClinicalTrials.gov v2` (`6,725` trials).
- **Decoupled Grading (`enter-conjectures-grader v2.99.0`, `DRIFT-109`):** `21/21` **`S1_GOLD`** rigor paired with **`15 A+`** (e.g., `rOnc001` CD8⁺ `CR2` blocking `44.16×` pseudoreplication inflation at `AUROC = 0.8426` vs bulk `0.5151`; `rOnc003` `25.5×` CAR-T vital-organ ceiling; `rOnc006` pan-lineage OXPHOS essentiality falsifying Warburg-only models; `rOnc010` ADC `2.7×` spatial Gini & `T-DXd` True-PS ILD `ROR = 17.20` stripping `20.0×` levothyroxine bystander inflation; `rOnc015` `15.38%`–`88.86%` WGS actionability skew & `0/11` 5-ancestry LD portability), **`3 A`** (`rOnc004`, `rOnc005`, `rOnc009`), **`1 B`** (`rOnc014` paired EOCRC confirmed / cross-patient MSI & sidedness attenuation boundary), and **`2 D`** rigorous falsifications (`rOnc008` tumor-intrinsic `GLP1R` expression wall + null cis-MR `p = 0.703`; `rOnc013` standalone Stage-I MCED cfDNA `<40%` sensitivity at `99%` specificity).
- **Knowledge Graph & Hardening (`DRIFT-109`):** Zero bare asserts and zero path leaks across `src/ronc_suite/` and all `48` notebook cells; upgraded `results/rOnc/ENTER_SHA256_MANIFEST.json` and `SHA256_MANIFEST_rOnc.json` to `74`-file tri-schema `ENTER-SHA256-MANIFEST/2.0`, emitted normalized `rOnc_enter_connections_claims.jsonl` (`21` `ENTER-KIS 2.0` claims), preserved `16` `CONN-RONC-*` edges (`LINK-19 Precision@10 = 100%`, `Brier = 0.0150`) + `6` `TENS-RONC-*` contradictions (`automatic_resolution = False`) in `ronc_master_kg.{graphml,sqlite}`, and wired repo-portable `tests/rOnc/test_ronc_suite.py` (`12/12` dual-mode PASS). See `docs/AUDIT_rOnc_R1_v115.md` and `docs/Suite_rOnc_R1_Master_Summary.md`.

## Suite `rNutr` (`rNutr_R2`, v2.0.0 — `v120.0.0`, `DRIFT-114` · 101-Study Nutrition, Discourse & Tabix Multi-Omic Genomics Atlas)

- **Scope & Live Public Data:** Upgraded in-place from `rNutr_R1` (`100` studies) to **`101` live open-access nutrition & genomics studies (`rNutr000`–`rNutr100`)** spanning foundational `rNutr000` (`r/nutrition` `131`-thread / `10`-cluster hype vs. evidence `Spearman rho = -0.7697`, TV overclaim bound `0.1445`, GTEx 54-tissue SVHT `tau = 7.40` -> `10` axes = `91.99%` variance) plus `10` exact blueprint tracks (`rNutr001`–`rNutr100`), applying all `11/11` `cheungngo/enter-genomics` packages across `21` fully hydrated human NCBI GEO cohorts (`N = 2,162` biopsies, `0` `METADATA_ONLY`), `10x Visium DLPFC 151673` (`3,639` spots, Moran's `I = 0.9547`), `51/51` live Tabix EBI eQTL Catalogue R8 (7 organs) × FinnGen R12 (8 clinical GWAS) exact `2^K` HyPrColoc loci (`SORT1` `PP.H4 = 0.9972`, `MCM6` `0.9911` `H2_FINEMAPPED`; `MTHFR` `0.6932`, `FADS1` `0.6750`; `PP.H3` firewall on `LPA` `0.9902`, `PDCD1` `0.9261`, `GLP1R` `0.9076`, `PCSK9` `0.7333`), `1,600` OpenFDA FAERS True-PS reports (`16` agents × `100` reports with analytical Woolf 95% CIs), `202`-claim dual `10-Track LOTO-CV` & `Organ-Domain LODO-CV` (`Brier = 0.08371`, `AUROC = 0.9749`), and `20`-bridge `LINK-19` benchmark (`Precision@10 = 100.0%`, `16/20 = 80.0%`).
- **Empirical Grading (`enter-conjectures-grader v2.104.0`, `DRIFT-114`):** `101/101` **`S1_GOLD`** rigor (mean rigor **`99.79`**, mean priority **`80.75`**, top `rNutr095` at `92.3`) paired with strict decoupled anti-inflation finding tiers: **`57 A+`** (up from `29` in R1; BH `FDR < 0.05` & `BRIDGE-008` clean, with `9` live Tabix colocalized studies flagged `is_causal_genetics=True`), **`32 B`** (`FDR < 0.05` but `BRIDGE-008` macrophage-composition sign inversion in paired human carotid atheroma `GSE43292`, e.g. `CD36` `99.2%` attenuation + sign flip, `APOE`/`PPARG`/`TREM2`/`ARNTL` flips), and **`12 D`** (bounded null, BH `FDR >= 0.05`) — superseding the raw notebook's uncalibrated `101/101 Tier A+` self-label.
- **Forensic Hardening (`DRIFT-114`):** Zero bare asserts and zero path leaks across `src/suite_rnutr/` (`fetch_live_data.py`, `fetch_rnutr_r2_upgrades.py`, `run_rnutr_r2_101.py`) and `notebooks/rNutr_R2_000_100_Pipeline.ipynb`; sealed `130` unified artifacts in `results/rNutr/` (`8` R2 + `6` R1 300-DPI figures, `5` R2 + `2` R1 CSV tables, `rNutr_R2_101Study_KG.{graphml,sqlite}`) under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0`, emitted normalized `101`-claim `results/rNutr/rNutr_enter_connections_claims.jsonl`, and verified `tests/rNutr/test_rnutr_r2_suite.py` (`10/10` dual-mode PASS). See `docs/AUDIT_rNutr_R2_v120.md` and `docs/Suite_rNutr_R2_Master_Summary.md`.
## Suite `rDrugN` (`rDrugN_R1` + `rDrugN_R2` + `rDrugN_W3` + `rDrugN_W4`, v4.0.0 — `v123.0.0`, `DRIFT-117` · 53-Study Unified Pharmacogenomics, Cell-Type/sQTL, Spatial, AlphaMissense & FAERS Atlas)
Unified 29-study live multi-omic programme (`rDrugN000`–`rDrugN028` in `results/rDrugN/`, `21` Wave-1 `rDrugN_R1` + `8` Wave-2 `rDrugN_R2` studies; `29/29 S1_GOLD`, `25 A+ / 4 D` with grounded `D` bounded nulls on `rDrugN009`, `rDrugN010`, `rDrugN017`, and `rDrugN022`; mean rigor `96.86`, mean priority `88.34`, top `92.3` on `rDrugN019`, `rDrugN024`, `rDrugN028`; `11/11` `enter-genomics` packages; `131` SHA-256-sealed artifacts under `ENTER-SHA256-MANIFEST/2.0`, `59` CSV tables, `32` PNG/SVG figures, `37` normalized `ENTER-KIS 2.0` claims):
- **Wave-3 Breakthroughs (`rDrugN029`–`rDrugN040`, `12/12 S1_GOLD × A+`, `11/11` `enter-genomics` packages, `12` collision-free `CONN-RDN-018`–`029` edges, `238`-node/`265`-edge unified Master KG):**
  - `rDrugN029`–`rDrugN031`: Bryois 2022 8-cell-type cis-eQTLs (`220,137` rows) expose `3/13` cross-lineage sign cancellations (`ADORA1` `0.8734`, `ATP2A2` `0.5157`, `BST1` `0.4006`), resolve `CR1` (Oligodendrocytes × AD `PP.H4 = 0.98993`) and `CD38` × IPDGC PD specifically to **Astrocytes** (`PP.H4 = 0.61918` / `0.94206`), certify `BRIDGE-001` `NT5E` `STRICT_SQTL_DOMINANCE` (`PP.H4_sQTL = 0.78679` vs `eQTL = 0.00236`, `TWAS Z = +7.0569`) alongside `GSE330130` ALS spinal `UNC13A`/`NMNAT2` depletion, and establish `CGR-Lite` ($k=3$: `86.27%` / `93.13%` `Synapse Ledger` retention, `X02` TOST pass $r = -0.03865$) + Citicoline `12/13` iPSC module rescue (`GSE299277`).
  - `rDrugN032`–`rDrugN034`: dlPFC Visium (`Br2719`, `4,986` spots) confirms `GABRA5`–`KCC2` spatial coupling (Moran's $I = +0.06865$, $p = 0.002$) and `KCC2`–`OXPHOS` ($r = +0.2546$); AD `GSE5281` isolates `TXNDC16` → `OXPHOS` paralog dominance over `FOXRED2` (Steiger $p = 1.93 \times 10^{-6}$) with `7/8` GTEx v10 kynurenine enzymes $\ge 5\times$ peripheral (`TDO2` `414.3x`); and `GSE184950` confirms only `0.02264%` human `TH+` SN DA neurons express `GLP1R` (`37.758x` higher in GTEx Hypothalamus) while nigral `CD40` colocalizes with MDD (`PP.H4 = 0.94851`).
  - `rDrugN035`–`rDrugN037`: 7-region cis-TWAS Mahalanobis biotype matrix spans `3` orthogonal axes (`MDD × SevereMood` $\phi = +0.8929$); `10` `chrX` non-PAR loci are quarantined while `13` non-MHC DNAm CpGs replicate across `N = 1,734` (`GSE152026 + GSE152027`); and polarity-harmonized (`-1.0` Zenin) Tri-Axis $\text{NAD}^+$/`eIF5A`/SOCE yields `enter_magma` ACAT $p = 3.102 \times 10^{-12}$ with `GSE157988` muscle NMN locked under `TISSUE_QUARANTINE` (`0/20` FDR `< 0.05`).
  - `rDrugN038`–`rDrugN040`: 5-ancestry 1000G LD intersection shrinks EUR proxy blocks by `73.82%` (`OAS1 -98.86%`) alongside `9/9` PDB pockets `< 5.0 Å`; OpenFDA FAERS True-PS (`21,054,159` reports) exposes `100.0x` bystander inflation (`Quercetin`), locks `6/6` premarket ligands as `bot_MISS[PREMARKET_NO_FAERS]`, and separates Auvelity (`0` QTc in `3,569`) from `DXM+quinidine` (`ROR = 32.71`); and the `30`-hypothesis `REV001E` capstone calibrates `17/30 SUPPORTED` (`56.7%`) vs `13/30 FALSIFIED_BOUNDARY` (`43.3%`) with 3-wave `LOWO-CV` `AUROC = 1.0000` / `Brier = 0.00048` across `67` items.
- **Wave-2 Breakthroughs (`rDrugN021`–`rDrugN028`, `30` deduplicated public streams, `8` new `CONN-RDN-010`..`017` edges at mean `ENTER-KIS 2.0` $P = 0.9240$):**
  - `rDrugN021`: `CONN-00056` deconvolution isolates a **`799`-gene Polycomb/H3K27me3 synaptic rescue regulon** co-upregulated by chronic LSD and `088EvA` NMN ($\rho = +0.1699, p = 3.61 \times 10^{-63}$), enriched for MDD (`ACAT` $p = 2.63 \times 10^{-5}$) and AD (`ACAT` $p = 1.53 \times 10^{-4}$).
  - `rDrugN022` (`S1_GOLD × D`): **`0/100` constitutive brain/liver adenosine cis-eQTL/sQTL pairs pass `PP.H4 >= 0.80`** and baseline caffeine IVW MR on MDD is null ($p = 0.245$), scoping `DN-04` adenosine surges to acute ketamine state transitions while isolating nominal `NT5E` DLPFC sQTL cis-MR ($p = 0.0286$).
  - `rDrugN023`–`rDrugN024`: `4,986`-spot human dlPFC Visium + CSTC RNA-seq partitions cortical `HTR2A–GRM2` (`OR = 2.325`, `AnCg` $\beta = +0.533$) from cortico-striatal `HTR7–NTRK2` (`OR = 6.173`, Striatum $r = +0.234$); trans-ancestral `080JvG` $K_i \times \text{TWAS}$ (`EUR`/`EAS`/`AFR`) confirms $\rho = 0.9737$ rank stability separating `NLX-101`, `2-Br-LSD`, `IHCH-7086` (`50x` `HTR2B/2A`), and `2-Br/Cl/I-DMT` from valvulopathic `HTR2B < 50 nM` agonists (`DOI`/`5-MeO-DMT` quarantined under `INV-001`).
  - `rDrugN025`–`rDrugN028`: `486`-brain PFC WGCNA + LINCS L1000 decouples the heritable synaptogenic/autophagy core (`Z_summary = 2.523`) from `5-HT2A` IEG stress; **`CD38` colocalizes with IPDGC Parkinson's Disease across `4` brain cohorts (`PP.H4 = 0.846`–`0.996`, MR $p = 1.20 \times 10^{-13}$)** (`rDrugN026`); ENCODE AP-1/H3K27me3 + `FOS` links Chronic Pain × MDD (`PP.H4 = 0.576`, `rDrugN027`); and `ADR-005`-quarantined Presynaptic Transport cis-PRS (`SLC6A4`/`SLC18A2`/`TPH2`) associates with Oxford BIG40 Brainstem Volume ($Z = +2.46, p = 0.0141$) and Severe Mood ($Z = -2.25$) alongside `110` PharmGKB serotonergic annotations (`rDrugN028`).

## Suite `rBH` — 61-Study Unified Metabolic, Epigenetic & Proteomic Biohacking Suite (`v112.0.0`, `DRIFT-106`)
- **Graded Inventory:** `61` studies (`61/61 S1_GOLD`, mean rigor `100.00`, `60 A+`, `1 B`, mean priority `88.44`).
- **Key Contribution:** Extends `rBH000`–`rBH060` across human single-cell, bulk, genetic, and proteomic streams under `ENTER-SIS 4.4` and `PUBLIC_DATA_ONLY = True`.

## Suite `rSup` — 48-Study Unified Supplement & Nutraceutical Translation Suite (`v111.0.0`, `DRIFT-105`)
- **Graded Inventory:** `48` studies (`48/48 S1_GOLD`, mean rigor `100.00`, `48 A+`, mean priority `89.06`).
- **Key Contribution:** Re-runs `rSup001`–`rSup048` on public human and cross-species cohorts enforcing `PUBLIC_DATA_ONLY = True` and grounded negative controls.

## Suite `109F` — 25-Study Programme 109F Systems Biology & Translational Suite (`v110.0.0`, `DRIFT-104`)
- **Graded Inventory:** `25` studies (`25/25 S1_GOLD`, mean rigor `99.16`, `23 A+`, `2 D`, mean priority `87.86`).
- **Key Contribution:** Delivers `25/25 S1_GOLD` studies spanning neurodegeneration, mitochondrial resilience, and multi-tissue colocalization.

## Suite `REV001E` — 25-Study Reverse-Translation & Stress-Test Suite (`v108.0.0`, `DRIFT-102`)
- **Graded Inventory:** `25` studies (`15/25 S1_GOLD`, mean rigor `90.44`, `1 A`, `7 A+`, `1 B`, `4 C`, `12 D`, mean priority `78.28`).
- **Key Contribution:** Stress-tests 25 translational hypotheses with full permutation controls and zero-imputation missingness sentinels.

## Suite `CONN07A` — 25-Study Cross-Suite Connection Verification Suite (`v107.0.0`, `DRIFT-101`)
- **Graded Inventory:** `25` studies (`25/25 S1_GOLD`, mean rigor `100.00`, `22 A+`, `3 D`, mean priority `87.38`).
- **Key Contribution:** Adjudicates 25 cross-suite mechanistic links under `ENTER-SIS 4.4` and `ENTER-KIS 2.0`.

## Suite `CONN06C` — 9-Study Targeted Connection Wave C (`v106.0.0`, `DRIFT-100`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `100.00`, `9 A+`, mean priority `87.63`).
- **Key Contribution:** Resolves 9 focused cross-suite pathways extending the `CONN06` lineage.

## Suite `CONN05C` — Connection Synthesis Wave 5C (`v105.0.0`, `DRIFT-99`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `98.44`, `9 A+`, mean priority `88.51`).
- **Key Contribution:** Extends the `CONN05` cross-suite synthesis wave with `S1_GOLD` multi-cohort replication and negative-control boundaries.

## Suite `CONN04C` — Connection Synthesis Wave 4C (`v104.0.0`, `DRIFT-98`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `100.00`, `9 A+`, mean priority `88.53`).
- **Key Contribution:** Extends `CONN04` with strict causal colocalization and cross-ancestry verification.

## Suite `CONN03C` — Connection Synthesis Wave 3C (`v103.0.0`, `DRIFT-97`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `99.22`, `9 A+`, mean priority `87.60`).
- **Key Contribution:** Extends `CONN03` with single-cell and bulk transcriptomic triangulation.

## Suite `CONN02C` — Connection Synthesis Wave 2C (`v102.0.0`, `DRIFT-96`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `99.22`, `9 A+`, mean priority `87.60`).
- **Key Contribution:** Extends `CONN02` with perturbation-response and genetic-instrument convergence.

## Suite `CONN01C` — Connection Synthesis Wave 1C (`v101.0.0`, `DRIFT-95`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `97.67`, `8 A+`, `1 D`, mean priority `86.93`).
- **Key Contribution:** Extends `CONN01` with multi-tissue QTL and proteomic verification.

## Suite `REV002C` — Reverse-Translation Wave 2C (`v100.0.0`, `DRIFT-94`)
- **Graded Inventory:** `41` studies (`41/41 S1_GOLD`, mean rigor `100.00`, `41 A+`, mean priority `87.82`).
- **Key Contribution:** Completes Wave 2C reverse-translation falsification and replication checks.

## Suite `CONN04B` — Connection Synthesis Wave 4B (`v99.0.0`, `DRIFT-93`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `98.44`, `9 A+`, mean priority `87.57`).
- **Key Contribution:** Second-wave expansion of `CONN04` multi-omic cross-suite connections.

## Suite `CONN03B` — Connection Synthesis Wave 3B (`v98.0.0`, `DRIFT-92`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `96.89`, `9 A+`, mean priority `87.50`).
- **Key Contribution:** Second-wave expansion of `CONN03` cross-suite mechanistic bridges.

## Suite `CONN02B` — Connection Synthesis Wave 2B (`v97.0.0`, `DRIFT-91`)
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `98.44`, `9 A+`, mean priority `87.57`).
- **Key Contribution:** Second-wave expansion of `CONN02` cross-suite perturbation connections.

## Suite `CONN01B` — Connection Synthesis Wave 1B (`v96.0.0`, `DRIFT-90`)
- **Graded Inventory:** `13` studies (`13/13 S1_GOLD`, mean rigor `96.77`, `12 A+`, `1 D`, mean priority `87.55`).
- **Key Contribution:** Second-wave expansion of `CONN01` foundational cross-suite synthesis.

## Suite `REV002B` — Reverse-Translation Wave 2B
- **Graded Inventory:** `27` studies (`26/27 S1_GOLD`, mean rigor `96.33`, `16 A+`, `5 B`, `5 D`, `1 M`, mean priority `83.09`).
- **Key Contribution:** Second-wave reverse-translation verification across multi-cohort human datasets.

## Suite `REV001C` — Reverse-Translation Wave 1C
- **Graded Inventory:** `53` studies (`51/53 S1_GOLD`, mean rigor `97.72`, `49 A+`, `2 D`, `2 M`, mean priority `86.16`).
- **Key Contribution:** Third-wave `REV001` adjudication and falsification benchmarks.

## Suite `CONN06` — Connection Synthesis Programme 06
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `100.00`, `9 A+`, mean priority `87.47`).
- **Key Contribution:** Core `CONN06` cross-suite discovery and evidence synthesis wave.

## Suite `CONN05` — Connection Synthesis Programme 05
- **Graded Inventory:** `8` studies (`8/8 S1_GOLD`, mean rigor `98.25`, `8 A+`, mean priority `87.85`).
- **Key Contribution:** Core `CONN05` cross-suite discovery and evidence synthesis wave.

## Suite `CONN04` — Connection Synthesis Programme 04
- **Graded Inventory:** `9` studies (`9/9 S1_GOLD`, mean rigor `97.67`, `7 A+`, `2 D`, mean priority `86.53`).
- **Key Contribution:** Core `CONN04` cross-suite discovery and evidence synthesis wave.

## 5. Release History & Forensic Audit Trail (`v1.0.0`–`v124.0.0`)

| Release | Grader | Studies | Suites | Drift ID | Milestone Summary |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`v124.0.0`** | `2.108.0` | `3,064` | `107` | `DRIFT-118` | **Suite `rNutr` Waves 2–4 (`rNutr_W4_Unified_401`, `v4.0.0`, `+300` studies `rNutr101`–`rNutr400` extending `rNutr` in-place to `401` unified studies `rNutr000`–`rNutr400` across Tracks 1–40)**: Crosses `3,064` total studies; `166` cumulative hydrated human cohorts, `296` Tabix EBI R8 × FinnGen R12 triplets, `28` CDC NHANES 2017–2023 `.XPT` files, `150` cross-chromosome empirical nulls, `24` AlphaFold + `13` PDB co-structures, `4-Wave LOWO-CV Brier=0.07628` (`AUROC=0.9574`), `734`-node/`1,140`-edge unified KG; scrubbed `3` `/tmp/` path leaks, expanded `ENTER-KIS 2.0` claims `101 -> 401`, sealed `495` files under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0`, graded **`401/401 S1_GOLD`** (`310 A+ / 32 B / 9 C / 50 D`); `enter-connections v2.0.0` rebuilt (`3,908` nodes, `19,190` edges, `5,020` claims, `581` connections, `53` hypotheses, `30/30` KIS PASS) |
| **`v123.0.0`** | `2.107.0` | `2,764` | `107` | `DRIFT-117` | **Suite `rDrugN` Wave-4 (`rDrugN_W4`, `v4.0.0`, `+12` studies `rDrugN041`–`rDrugN052` extending `rDrugN` in-place to `53` unified studies `rDrugN000`–`rDrugN052`)**: `47` deduplicated live public datasets, `11/11` `enter-genomics` packages, `36` preregistered `REV001E` hypotheses (`15` `SUPPORTED` / `21` `FALSIFIED_BOUNDARY`), `62`-section human dlPFC `10x Visium` (`277,851` spots, `HTR2A–GRM2` $I=+0.02866$, `KCC2–OXPHOS` $I=+0.03945$), `GSE5281` `MAM<->OXPHOS` ($r=+0.7572$, Steiger $p=2.012 \times 10^{-16}$), `GSE74193` `7`-gene DLPFC `cis-meQTL`s, `17`-PDB `AlphaMissense` (`p=0.0060`) + CPIC 9-pop `CYP2D6` (`4.41x`), GTEx v10 `TREH` `59.03x` barrier + `7/7` `ClinicalTrials.gov` v2 SAEs, 4-Wave `LOWO-CV` `AUROC=1.000` (`Brier=0.0955`) & 4-Domain `LODO-CV` `AUROC=1.000` (`Brier=0.0742`); scrubbed `/working_dir/` paths, reconciled prose summary, decoupled `53/53 S1_GOLD` (`48 A+ / 5 D`; Wave-4 `11 A+ / 1 D` with grounded `D` on `rDrugN045`), `245`-file Merkle manifest, `97` unified `ENTER-KIS 2.0` claims, `enter-connections v2.0.0` (`3,522` nodes, `11,653` edges, `530` connections, `30/30` KIS PASS). |
| **`v122.0.0`** | `2.106.0` | `2,752` | `107` | `DRIFT-116` | **Suite `rHMed` (`rHMed_W3_Unified_300`, `v3.0.0`, `300` studies `rHMed001`–`rHMed300` upgrading `rHMed` in-place across Waves 1–3, `30` Tracks `A`–`AD`)**: `300/300` 11-package `enter-genomics` (`3,300` executions), `30/30` `BB2014` families, `39,756` GTEx v8 eQTLs + `15,330` sQTLs, `299/300` exact `variantId`-aligned coloc (`rHMed255` `bot_MISS`), `1,000` SigCom LINCS L1000 signatures, `16` ChEMBL microbial metabolites, `41` PubChem mimicry pairs, `902` ENCODE cCREs, `50`-pair negative-control falsification (`IVW FPR=0.0400`), `15`-herb FAERS True-PS audit, 3-wave `LOWO-CV` `Brier=0.08101` (`AUROC=0.8581`, `ECE=0.01381`), `LINK-19 P@5=P@20=80%`, `768`-edge SQLite KG; replaced `3` bare `assert`s & scrubbed `39` path leaks; decoupled `300/300 S1_GOLD` (`236 A+ / 1 A / 63 B`, mean rigor `99.96`, mean priority `87.93`, top `rHMed190` `92.4`), `365`-file Merkle manifest, `300` `ENTER-KIS 2.0` claims, `enter-connections v2.0.0` (`3,507` nodes, `11,592` edges, `528` connections, `30/30` KIS PASS). |
| **`v121.0.0`** | `2.105.0` | `2,552` | `107` | `DRIFT-115` | **Suite `EMOL01` (`EMOL01_R1`, `v1.0.0`, `25` studies `EMOL01v0`–`EMOL01vX`)**: Molecular & drug discovery bridge (`12/12` `enter-mol` + `11/11` `enter-genomics` + `SEP-001`–`SEP-010`); scrubbed hardcoded paths in `5` scripts + `1` notebook; repaired `24 -> 25` KIS claims; decoupled `18 A+ / 3 A / 4 B` (`25/25 S1_GOLD`); rebuilt `enter-connections v2.0.0` (`30/30` KIS PASS). |
| **`v120.0.0`** | `2.104.0` | `2,527` | `106` | `DRIFT-114` | **Suite `rNutr` (`rNutr_R2`, `v2.0.0`, `101` studies `rNutr000`–`rNutr100` upgrading `rNutr_R1` in-place):** `21` hydrated human GEO cohorts (`N=2,162`, `0` `METADATA_ONLY`), `51/51` live Tabix eQTL R8 × FinnGen R12 (`SORT1`/`MCM6` `H2_FINEMAPPED`), `1,600` FAERS True-PS Woolf CIs, `202`-claim dual CV (`Brier=0.08371`, `AUROC=0.9749`), `LINK-19 P@10=100%`; `101/101 S1_GOLD`, decoupled `57 A+ / 32 B / 12 D`, `130` sealed files, `101` `ENTER-KIS 2.0` claims. |
| **`v119.0.0`** | `2.103.0` | `2,526` | `106` | `DRIFT-113` | **Suite `rOnc` Wave-2 (`rOnc_W2_R1`, `v2.0.0`, `20` studies `rOnc021`–`rOnc040` extending `rOnc` in-place to `41` unified studies `rOnc000`–`rOnc040`):** `20/20 S1_GOLD` (`18 A+ / 1 A / 1 D`; unified `41/41 S1_GOLD`: `33 A+ / 4 A / 1 B / 3 D`, mean rigor `97.0`, mean priority `87.2`, top `rOnc015` at `92.3`); `11/11` `enter-genomics` packages, `152` deduplicated public datasets (`73` new), `MMRF-COMMPASS` `>=75y` (`OR=3.91`) & `10.41x` FAERS bystander audit, `PRISM 24Q2` (`901` lines) collateral atlas & `6/6` viral cure falsification (`rOnc039`), `FinaleDB` (`88` plasma WGS) + `5hmC` stacking (`Sens@99%Spec=52.6%`), `SCAN-B` (`n=2,620`)/`METABRIC` `DTHHRDY`-filtered de-escalation, `8`-section human `10x Xenium` brain-met vs glioma, `BeatAML2` Venetoclax Monocytic/`MCL1` escape (`r=+0.683`), human `DRG` Visium+neuron `SARM1`/`CTR1>>OCT2`, `2-Wave LOWO-CV Brier=0.00410` (`LINK-19 P@5=P@10=100%`), `138`-file unified Merkle manifest, `41` unified claims, `docs/AUDIT_rOnc_W2_v119.md`, `enter-connections v2.0.0` (`3,273` nodes, `13,004` edges, `523` connections, `30/30` KIS PASS). |
| **`v118.0.0`** | `2.102.0` | `2,506` | `106` | `DRIFT-112` | **Suite `rHerbs` (`rHerbs_R2`, `v2.0.0`, `100` live herbal-genomics studies `rHerbs001`–`rHerbs100` across `10` tracks):** `100/100 S1_GOLD` (`53 A+ / 4 C / 43 D`, mean rigor `98.4`, mean priority `85.5`, top `rHerbs007` at `92.4`); `bot_MISS` cut `43`→`31` (`-27.9%`), `16/22` live OpenFDA FAERS True-PS (`Kratom 92%`, `Kava 25%` vs `Turmeric 0%`/`Valerian 50.0x`), `20/20` GWAS Catalog v2 genes, full-probe `GSE43292`/`GSE67504`/`GSE74000`, `enter_mr`×`enter_coloc`×`enter_twas` (`ABAT PP.H4=0.9975`, `NFE2L2 0.9852`, `LDLR 0.8737`), OOF `LOWO-CV Brier=0.04447` & `LODO-CV AUROC=0.9983`; `111`-file tri-schema+Merkle manifest, `100` normalized claims, `docs/AUDIT_rHerbs_R2_v118.md`, `enter-connections v2.0.0` (`3,233` nodes, `12,923` edges, `521` connections, `30/30` KIS PASS). |
| **`v117.0.0`** | `2.101.0` | `2,406` | `105` | `DRIFT-111` | **Suite `rHMed` (`rHMed_ALL_R2`, `v2.0.0`, `100` live herbal-medicine genomics studies `rHMed001`–`rHMed100` across `10` tracks):** `100/100 S1_GOLD` (`98 A+ / 1 A / 1 B`, mean rigor `100.0`, mean priority `90.0`, top `rHMed043` at `92.3`); `11/11` `enter-genomics` packages, `13,672` GTEx v8 eQTLs, `1,357` sQTLs, `136/136` Open Targets v4, `8` FAERS True-PS audits, MitoCarta 3.0 `NAD`/`Mitophagy` ($q=0.0333$), `artemisinin` Pareto frontier, `115`-file tri-schema+Merkle manifest, `100` claims, `docs/AUDIT_rHMed_R2_v117.md`, `enter-connections v2.0.0` (`3,131` nodes, `12,517` edges, `512` connections, `30/30` KIS PASS). |
| **`v116.0.0`** | `2.100.0` | `2,306` | `104` | `DRIFT-110` | **Suite `rDrugN` Wave-3 (`rDrugN_W3`, `v3.0.0`, `12` studies `rDrugN029`–`rDrugN040` extending `rDrugN` in-place to `41` unified studies `rDrugN000`–`rDrugN040`):** `12/12 S1_GOLD × A+` (`41/41 S1_GOLD`, `37 A+ / 4 D`); Bryois 8-cell-type sign cancellation & glial `CD38`/`CR1` coloc, `BRIDGE-001` `NT5E` `STRICT_SQTL_DOMINANCE`, `CGR-Lite` + Citicoline + `X02` TOST, dlPFC Visium `GABRA5`–`KCC2` coupling, AD `TXNDC16`→`OXPHOS` & `7/8` peripheral kynurenine firewall, `0.02264%` nigral `TH+` `GLP1R+`, `chrX` 10-locus quarantine & 13 replicated DNAm CpGs, Zenin `-1.0` Tri-Axis ACAT $p = 3.102 \times 10^{-12}$, 5-ancestry LD shrinkage (`-73.82%`) & `9/9` PDB pockets, OpenFDA FAERS True-PS `100.0x` bystander audit & `6/6` premarket `bot_MISS`, `30`-hypothesis `REV001E` (`17` supported / `13` falsified) & 3-wave `LOWO-CV` `AUROC = 1.0000`; `202`-file tri-schema+Merkle manifest, `61` unified claims, `docs/AUDIT_rDrugN_W3_v116.md`. |
| **`v115.0.0`** | `2.99.0` | `2,294` | `104` | `DRIFT-109` | **Suite `rOnc` (`rOnc_R1`, `v1.0.0`, `21` multi-omic oncology studies `rOnc000`–`rOnc020` across Preflight + Tracks A–E):** 11/11 `enter-genomics` packages, `6` `10x Visium` tumors (`21,987` spots), `DepMap 24Q4` + `CPTAC` Warburg falsification, `GSE120575` CD8⁺ `CR2` `44.16×` firewall, `ADC` spatial Gini & `T-DXd` True-PS `ROR=17.20`, `8`-TCGA WGS actionability & 5-ancestry LD, decoupled grading (`21 S1_GOLD`: `15 A+ / 3 A / 1 B / 2 D`), `74`-file tri-schema manifest, `16` `CONN-RONC-*` + `6` `TENS-RONC-*`, `enter-connections v2.0.0` (`3,013` nodes, `12,099` edges, `503` connections, `30/30` KIS PASS). |
| **`v114.0.0`** | `2.98.0` | `2,273` | `103` | `DRIFT-108` | **Suite `rNutr` (`rNutr_R1`, `v1.0.0`, `100` nutrition & genomics studies `rNutr001`–`rNutr100` across `10` tracks):** 9 human GEO cohorts (`N=897`), `2,052` GTEx v2 tissue profiles, `149` MitoCarta 3.0 pathways, `1,023` AnAge mammals (`r=0.7058`), `14` FAERS True-PS audits (`1,400` reports), `BRIDGE-008` carotid atheroma macrophage firewall; hardened `src/suite_rnutr/` (`0` bare asserts, fixed `_unlift` zero-imputation & `sanitize_json` underflow), honest empirical grading (`100 S1_GOLD`: `29 A+ / 15 B / 14 C / 42 D`), `enter-connections v2.0.0` (`2,976` nodes, `11,988` edges, `497` connections, `30/30` KIS PASS). |
| **`v113.0.0`** | `2.97.0` | `2,173` | `102` | `DRIFT-107` | **Suite `rDrugN` Wave-2 (`rDrugN_R2`, `v2.0.0`, `8` studies `rDrugN021`–`rDrugN028` extending `rDrugN` to `29` unified studies: `29/29 S1_GOLD`, `25 A+ / 4 D` with grounded `D` on `rDrugN022`, `11/11` `enter-genomics` packages, `4`-cohort `CD38` × PD coloc `PP.H4 = 0.846`–`0.996`, `080JvG` `EUR`/`EAS`/`AFR` $\rho = 0.9737$, `8` `CONN-RDN-010`..`017` edges; `.pytest_cache` stripped, notebook scrubbed, `131` sealed artifacts, `67` `rDrugN`-linked connections, `30/30` KIS PASS)** |
| **`v112.0.0`** | `2.96.0` | `2,165` | `102` | `DRIFT-106` | **Suite `rBH` (`rBH-ALL-R3`, `v3.0.0`, `61` Waves 0–4 studies `rBH000`–`rBH060` across `86` public dataset groups & `11/11` `enter-genomics` packages; `61/61 S1_GOLD`, `60 A+ / 1 B` grounded `rBH055`, `122`-claim `LOWO-CV AUROC = 1.0000`, `18`-bridge `LINK-19 P@6 = 100%`; `34` bare asserts + `11` path leaks fixed, `101` sealed artifacts, `194` `rBH`-linked connections, `30/30` KIS PASS)** |
| **`v111.0.0`** | `2.95.0` | `2,104` | `101` | `DRIFT-105` | Suite `rSup` (`rSup_ALL_R2`, `v2.0.0`, `48` unified Waves 1–3 nutritional & neuro-metabolic genomics studies; `48/48 S1_GOLD × A+`, `11/11` packages, `46` sealed artifacts, `144` `rSup`-linked connections) |
| **`v110.0.0`** | `2.94.0` | `2,056` | `100` | `DRIFT-104` | Suite `109F` (`109F-R2`, `v2.0.0`, `25` HIV multi-organ resilience studies crossing the 100-suite milestone; `25/25 S1_GOLD`, `23 A+ / 2 D`, `>1.08M` cells, `54` sealed artifacts) |
| **`v109.0.0`** | `2.93.0` | `2,031` | `99` | `DRIFT-103` | Suite `rDrugN` (`rDrugN_R1`, `v1.0.0`, `21` pharmacogenetic & DDI studies across `11/11` packages; `21/21 S1_GOLD`, `18 A+ / 3 D`, `80` sealed artifacts) |
| **`v108.0.0`** | `2.92.0` | `2,010` | `98` | `DRIFT-102` | Suite `REV001E` (`REV001E-R1`, `v1.0.0`, `25` redox/DNA-repair/FAERS studies; `15/15` calibrated scorecard, `21.05M` FAERS reports, `37` sealed artifacts) |
| **`v107.0.0`** | `2.91.0` | `1,985` | `97` | `DRIFT-101` | Suite `CONN07A` (`CONN07A-R1`, `v1.0.0`, `25` prospective donor-level & Visium studies; `ENTER-KIS 2.0 AUROC = 0.8403`, `89` sealed artifacts) |
| **`v99.0.0`–`v106.0.0`** | `2.83`–`2.90` | `1,893`–`1,960` | `89`–`96` | `DRIFT-93`–`100` | Wave-2 & Wave-3 `CONN` closure suites (`CONN06B`, `CONN01B-R2`, `CONN01C`–`CONN06C`, completing `18/18` `CONN` capstone suites = `161` studies) |
| **`v69.0.0`–`v98.0.0`** | `2.53`–`2.82` | `1,229`–`1,884` | `64`–`88` | `DRIFT-63`–`92` | `enter-connections v2.0.0` (`ENTER-KIS 2.0`), `011D`/`011E`, `112D-R2`, `109E`, `113B`/`113C`, `REV001`/`REV002`, and `CONN01`–`CONN05B` |
| **`v1.0.0`–`v68.0.0`** | `1.0`–`2.52` | `146`–`1,196` | `8`–`63` | `DRIFT-01`–`62` | Core Programme EC-2026 (`108B`–`108J`, `083D`–`083H`, `ENTERGENO`/`CROSSWALK`/`ENTERGENO3`, `109A`–`109D`, `110A`–`110H`, `111A`–`111D`, `112A`–`112C`, `105A`–`106B`, `084C`–`084D`, `091J`–`091L`, `104A`–`104D`, `107A`–`107B`) |
