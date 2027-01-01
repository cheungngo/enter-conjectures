```yaml
schema: ENTER-AGENT-README/2.4
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 159.0.0
atlas_edition: "Molecular Resilience Atlas 101.0"
governance_spec: "ENTER-SIS 4.4 + ENTER-KIS 2.0"
total_studies: 11893
total_suites: 159
core_studies_v1_v10: 424
new_studies_v11_v159: 11469
mean_rigor_score: 98.16
mean_priority_score: 84.67
s1_gold_studies: 11719
tier_a_plus_findings: 7515
tier_d_falsifications: 1467
top_40_priority_range: [92.3, 94.4]
priority_gte_85_studies: 7637
priority_gte_88_studies: 1672
priority_gte_90_studies: 1324
priority_gte_92_studies: 96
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
  version: "2.143.0"
  drift_audits_logged: 155
  source_dir: "src/enter_conjectures_grader/"
  results_dir: "results/grader/"
  study_grades_csv: "results/grader/study_grades_11893.csv"
  study_grades_json: "results/grader/study_grades_11893.json"
  finding_grades_csv: "results/grader/finding_grades_all_11893_studies.csv"
  finding_grades_json: "results/grader/finding_grades_all_11893_studies.json"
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
  graph_nodes: 13077
  graph_edges: 51354
  dataset_overlap_pairs: 16574
  atomic_claims: 17610
  canonical_entities: 964
  connections_discovered: 822
  k1_established_connections: 107
  algorithms_fired: 16
  unknown_suite_residuals: 0
  contradictions_preserved: 160
  false_direct_contradictions: 0
  scientific_bridges: 20
  hypotheses_total: 53
  hypotheses_prioritized: 33
  bot_miss_records: 1359
  upstream_discrepancies: 3
  cli_wrapper: "studies/run_connections.py"
  console_script: "enter-connect"
llm_cold_start_order:
  - "README.md (YAML manifest + Sections 1-4)"
  - "connections/llm_exports/json/programme_context_bundle.json"
  - "results/grader/finding_grades_all_11893_studies.json"
  - "results/grader/study_grades_11893.json"
  - "connections/databases/build/enter_kg.sqlite"
  - "connections/llm_exports/ALL_SCIENTIFIC_BRIDGES.md"
  - "connections/llm_exports/ALL_HIGH_PRIORITY_HYPOTHESES.md"
```

# `cheungngo/enter-conjectures` — Programme EC-2026 (`v159.0.0` · Molecular Resilience Atlas 101.0)

**`11,893` public-data studies across `159` suites · `enter-conjectures-grader v2.143.0` (`155` drift audits, `DRIFT-001`–`DRIFT-155`) · `enter-connections v2.0.0` (`13,077` nodes, `51,354` edges, `822` connections, `20` bridges, `30/30` KIS PASS)**

Programme EC-2026 is a zero-synthetic, public-data-only genomics, molecular discovery, and pharmacovigilance research repository (`PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, `BAR_INCREMENT=0`). Every study is audited under a **decoupled two-axis grader** (Methodological Rigor `S1`–`S5` separated from Empirical Finding Tier `A+`–`X`), cryptographically sealed under `ENTER-SHA256-MANIFEST/2.0`, and synthesized into a queryable knowledge graph via `enter-connections v2.0.0`.

> **Latest Release (`v159.0.0` · `DRIFT-155` · Quarter-Millennium 250-Study `ENeuro` Milestone):** Integrated **`ENeuro` 71–250 R3** (`ENeuro_ALL_71_250_R3`, `180` R3 studies upgrading `ENeuro71`–`ENeuro100` from R1 to R3 and adding `+150` new studies `ENeuro101`–`ENeuro250`, expanding Suite `ENeuro` to **`250/250 S1_GOLD` (`215 A+ / 21 A / 6 B / 8 D`)** and total repository scale to **`11,893` studies across `159` suites** / **`11,719 S1_GOLD`**). Remediated all `5` hardcoded container paths across `src/suite_eneuro_71_250/` and the Colab notebook, verified `0` bare asserts and `0` `/tmp/` or `/dev/shm/` leaks, quad-alias Merkle-sealed `202` artifacts (`720` R3 claims JSONL, `12` figures, SQLite/GraphML KG, `verify_eneuro_71_250_r3.py`), and decoupled `10` Master Atlas/governance/martingale capstone studies `A+ -> A` (`166 A+ / 10 A / 1 B / 3 D` across `71`–`250`, `0` live rubric diffs).

| Section | Title | Machine / Human Focus |
| :---: | :--- | :--- |
| **1** | [LLM & Autonomous Agent Parsing Guide](#1-llm--autonomous-agent-parsing-guide) | Cold-start order, repo map, JSON/SQLite schemas, deterministic CLI recipes |
| **2** | [Matrix of Studies vs. Gradings](#2-matrix-of-studies-vs-gradings-11893-studies--159-suites) | Decoupled rubric, Global Rigor × Finding matrix, full 159-suite grading matrix |
| **3** | [Most Promising Findings (Top 40)](#3-most-promising-findings-top-40) | Deterministically ranked Top 40 `S1_GOLD` + `Tier A+` findings across suites |
| **4** | [Most Remarkable `enter-connections v2.0.0` Results](#4-most-remarkable-enter-connections-v200-results) | KG scorecard, algorithm firing, all 20 bridges, top unexplored links, preserved contradictions |
| **5** | [Suite Directory & Release Audit Trail](#5-suite-directory--release-audit-trail-v100v15900) | Chronological release notes and drift audit records (`v1.0.0`–`v159.0.0`) |

---

## 1. LLM & Autonomous Agent Parsing Guide

This repository is structured for **zero-ambiguity, single-pass ingestion** by autonomous coding agents, RAG pipelines, and scientific synthesis LLMs.

### 1.1 Canonical Repository Layout & Artifact Map

| Path | Role | Primary Format | Parse Entrypoint |
| :--- | :--- | :--- | :--- |
| `README.md` | Top-level YAML manifest + live-computed matrices & highlights | YAML + Markdown | Lines 1–85 YAML block |
| `integration/enter_ec.lock.json` | Version lockfile pinning repo, grader, and connections state | Strict JSON | Top-level keys |
| `results/grader/study_grades_11893.json` | Per-study methodological rigor (`S1_GOLD`–`S5_STAGED_ONLY`) | Strict JSON | `studies[]` (`11,893` records) |
| `results/grader/finding_grades_all_11893_studies.json` | Per-study empirical finding tier (`A+`–`X`) & priority scores | Strict JSON | `findings[]` (`11,893` records) |
| `results/grader/conjecture_hypothesis_grades_342.json` | Graded programme-level conjectures & hypotheses | Strict JSON | `conjectures[]` (`342` records) |
| `results/grader/atlas_v9_target_grades_29.json` | Molecular Resilience Atlas core target ledger | Strict JSON | `targets[]` (`29` records) |
| `results/grader/legacy_drift_audit.json` | Full chronological forensic drift log (`DRIFT-001`–`DRIFT-155`) | Strict JSON | `issues[]` (`155` records) |
| `results/<SUITE>/` | Per-suite study JSONs, KIS claims, figures, & quad-alias Merkle manifests | JSON / PNG | `ENTER_SHA256_MANIFEST.json` |
| `connections/llm_exports/json/programme_context_bundle.json` | Pre-packaged single-file LLM context bundle | Strict JSON | Root object |
| `connections/llm_exports/` | Offline Markdown packs (bridges, hypotheses, contradictions, gene cards) | Markdown | `FULL_PROGRAMME_OVERVIEW.md` |
| `connections/databases/build/enter_kg.sqlite` | Queryable SQLite + FTS5 knowledge graph (`13,077` nodes, `51,354` edges) | SQLite 3 | Standard `sqlite3` CLI / Python |
| `connections/knowledge/kis_validation_report.json` | 30-rule `ENTER-KIS 1.0/2.0` automated governance audit | Strict JSON | `all_passed`, `results[]` |
| `src/enter_conjectures/` | Package registry (`__version__`, `__grader_version__`, `__suites__`) | Python 3.11 | `__init__.py` |
| `src/enter_conjectures_grader/` | Decoupled grader engine, extractors, and drift adjudicator | Python 3.11 | `studies/run_grader.py` |
| `src/enter_connections/` | 25-algorithm connection discovery, contradiction & synthesis engine | Python 3.11 | `studies/run_connections.py` |
| `src/suite_*/` | Zero-assert, zero-temp-path suite verifiers & pipelines | Python 3.11 | `verify_*_suite()` |
| `tests/*/*.py` | Dual-mode (`standard` & `-O`) regression & forensic test suites | Pytest | `PYTHONPATH=src pytest tests/*/*.py` |

### 1.2 Core Machine-Readable Schemas

- **`study_grades_11893.json` (`studies[]`):** `study_id`, `suite`, `cohort_wave`, `title`, `execution_status`, `audit_status`, `rigor_tier`, `rigor_score` (`0–100`), `rigor_breakdown`, `bot_miss_count`, `audit_flags`, `conflation_fixed`, `source_file`.
- **`finding_grades_all_11893_studies.json` (`findings[]`):** `finding_id`, `study_id`, `suite`, `cohort_wave`, `claim_summary`, `finding_tier`, `finding_tier_label`, `causal_genetic_flag`, `confounder_flag`, `intervention_flag`, `novelty_score`, `impact_score`, `robustness_score`, `composite_priority_score`, `penalties_applied`, `mechanistic_ceiling`, `rationale`, `source_file`.
- **`connections/databases/build/enter_kg.sqlite` tables:** `claims_fts` (17,880).

### 1.3 Deterministic Agent & CLI Recipes

```bash
# 1. Re-run full decoupled grader (11,893 studies across 159 suites)
PYTHONPATH=src python3 studies/run_grader.py run

# 2. Rebuild and verify enter-connections v2.0.0 knowledge graph (30/30 KIS PASS)
PYTHONPATH=src python3 studies/run_connections.py rebuild
PYTHONPATH=src python3 studies/run_connections.py verify

# 3. Run full regression & forensic integrity suite in both standard and -O modes
PYTHONPATH=src python3 -m pytest -q tests/*/*.py
PYTHONPATH=src python3 -O -m pytest -q tests/*/*.py

# 4. Extract Top 40 S1_GOLD + Tier A+ findings as compact JSON
python3 -c 'import json; sg={s["study_id"]:s for s in json.load(open("results/grader/study_grades_11893.json"))["studies"]}; fg=json.load(open("results/grader/finding_grades_all_11893_studies.json"))["findings"]; top=sorted([f for f in fg if f["finding_tier"]=="A+" and sg[f["study_id"]]["rigor_tier"]=="S1_GOLD"], key=lambda x:(x["composite_priority_score"],sg[x["study_id"]]["rigor_score"],x["impact_score"]), reverse=True)[:40]; print(json.dumps([{"study_id":f["study_id"],"suite":f["suite"],"cps":f["composite_priority_score"],"claim":f["claim_summary"]} for f in top], indent=2))'

# 5. Query the SQLite Knowledge Graph directly (zero external dependencies)
sqlite3 connections/databases/build/enter_kg.sqlite "SELECT tier, COUNT(*) FROM connections GROUP BY tier ORDER BY COUNT(*) DESC;"
```

---

## 2. Matrix of Studies vs. Gradings (`11,893` Studies × `159` Suites)

### 2.1 Decoupled Two-Axis Grading Rubric

Methodological rigor (`S1`–`S5`) is strictly separated from empirical outcome (`A+`–`X`). A rigorously executed study that refutes a hypothesis receives **`S1_GOLD` + `Tier D`**, never a methodological penalty.

| Rigor Tier | Meaning | Studies | Share | Finding Tier | Meaning | Studies | Share |
| :--- | :--- | ---: | ---: | :--- | :--- | ---: | ---: |
| **`S1_GOLD`** | Live public-data run, donor-level & confounder controls, SHA-256 sealed | **{rigor_counts['S1_GOLD']:,}** | {100*rigor_counts['S1_GOLD']/n_studies:.2f}% | **`A+`** | Multi-omic / interventional / multi-cohort replicated | **{finding_counts['A+']:,}** | {100*finding_counts['A+']/n_studies:.2f}% |
| **`S2_HIGH`** | Live run with minor partial bot-miss or single-cohort limitation | **{rigor_counts['S2_HIGH']:,}** | {100*rigor_counts['S2_HIGH']/n_studies:.2f}% | **`A`** | Strong replicated signal or certified governance/closure audit | **{finding_counts['A']:,}** | {100*finding_counts['A']/n_studies:.2f}% |
| **`S3_STANDARD`** | Standard live audit with reduced modal breadth | **{rigor_counts['S3_STANDARD']:,}** | {100*rigor_counts['S3_STANDARD']/n_studies:.2f}% | **`B`** | Moderate / single-modality or suggestive evidence | **{finding_counts['B']:,}** | {100*finding_counts['B']/n_studies:.2f}% |
| **`S4_EXPLORATORY`** | Exploratory / underpowered / boundary-probing run | **{rigor_counts['S4_EXPLORATORY']:,}** | {100*rigor_counts['S4_EXPLORATORY']/n_studies:.2f}% | **`C`** | Weak, attenuated, or context-restricted signal | **{finding_counts['C']:,}** | {100*finding_counts['C']/n_studies:.2f}% |
| **`S5_STAGED_ONLY`** | Staged protocol / blocked upstream public dataset (`MISSING_AS_ZERO=false`) | **{rigor_counts['S5_STAGED_ONLY']:,}** | {100*rigor_counts['S5_STAGED_ONLY']/n_studies:.2f}% | **`D`** | Honest null / empirical falsification (preserved) | **{finding_counts['D']:,}** | {100*finding_counts['D']/n_studies:.2f}% |
| — | — | — | — | **`M`** | Missing / unavailable public assay (`BOT_MISS`, never zero-imputed) | **{finding_counts['M']:,}** | {100*finding_counts['M']/n_studies:.2f}% |
| — | — | — | — | **`U`** | Unresolved / ambiguous under current public power | **{finding_counts['U']:,}** | {100*finding_counts['U']/n_studies:.2f}% |
| — | — | — | — | **`X`** | Confounded / composition-artifactual (epistemically quarantined) | **{finding_counts['X']:,}** | {100*finding_counts['X']/n_studies:.2f}% |

### 2.2 Global Rigor Tier × Finding Tier Cross-Tabulation Matrix

| Rigor Tier \ Finding Tier | `A+` | `A` | `B` | `C` | `D` | `M` | `U` | `X` | **Row Total** | **Row Share** |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`S1_GOLD`** | 7,498 | 1,760 | 861 | 81 | 1,455 | 22 | 22 | 20 | **11,719** | 98.54% |
| **`S2_HIGH`** | 17 | 18 | 34 | 40 | 11 | 17 | 3 | 0 | **140** | 1.18% |
| **`S3_STANDARD`** | 0 | 0 | 0 | 3 | 1 | 1 | 1 | 0 | **6** | 0.05% |
| **`S4_EXPLORATORY`** | 0 | 0 | 0 | 0 | 0 | 11 | 1 | 0 | **12** | 0.10% |
| **`S5_STAGED_ONLY`** | 0 | 0 | 0 | 0 | 0 | 16 | 0 | 0 | **16** | 0.13% |
| **Column Total** | **7,515** | **1,778** | **895** | **124** | **1,467** | **67** | **27** | **20** | **11,893** | **100.00%** |
| **Column Share** | 63.19% | 14.95% | 7.53% | 1.04% | 12.33% | 0.56% | 0.23% | 0.17% | **100.00%** | — |

### 2.3 Complete 159-Suite Studies × Grading Matrix

Every suite in `cheungngo/enter-conjectures` `v159.0.0`, computed live from `study_grades_11893.json` and `finding_grades_all_11893_studies.json`:

| # | Suite | Studies | `S1_GOLD` | `S2–S5` | `A+` | `A` | `B` | `C` | `D` | `M` | `U` | `X` | Mean Rigor | Mean CPS | `A+` % |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | `108B` | 12 | 5 | 7 | 2 | 0 | 2 | 8 | 0 | 0 | 0 | 0 | 86.8 | 66.4 | 16.7% |
| 2 | `108Cv` | 20 | 17 | 3 | 1 | 11 | 0 | 7 | 0 | 0 | 0 | 1 | 89.7 | 72.7 | 5.0% |
| 3 | `108Dv` | 20 | 17 | 3 | 3 | 2 | 4 | 11 | 0 | 0 | 0 | 0 | 92.1 | 69.5 | 15.0% |
| 4 | `108F` | 20 | 15 | 5 | 6 | 2 | 0 | 8 | 2 | 0 | 2 | 0 | 91.7 | 72.8 | 30.0% |
| 5 | `108Ev` | 20 | 18 | 2 | 0 | 4 | 7 | 6 | 2 | 0 | 1 | 0 | 90.9 | 70.4 | 0.0% |
| 6 | `108Hv` | 26 | 14 | 12 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 0 | 86.5 | 66.8 | 0.0% |
| 7 | `108G` | 20 | 20 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | 0 | 0 | 93.7 | 77.6 | 30.0% |
| 8 | `083D` | 8 | 7 | 1 | 4 | 3 | 0 | 0 | 0 | 1 | 0 | 0 | 96.4 | 81.7 | 50.0% |
| 9 | `ENTERGENO` | 34 | 34 | 0 | 1 | 23 | 3 | 3 | 0 | 0 | 1 | 3 | 96.1 | 76.9 | 2.9% |
| 10 | `CROSSWALK_ENTERGENO` | 59 | 59 | 0 | 23 | 17 | 0 | 0 | 6 | 0 | 1 | 12 | 95.9 | 82.1 | 39.0% |
| 11 | `108I` | 20 | 17 | 3 | 4 | 5 | 3 | 5 | 1 | 0 | 1 | 1 | 90.0 | 75.3 | 20.0% |
| 12 | `083E` | 12 | 7 | 5 | 2 | 2 | 0 | 0 | 4 | 3 | 1 | 0 | 89.2 | 72.2 | 16.7% |
| 13 | `083F` | 20 | 20 | 0 | 10 | 0 | 1 | 4 | 3 | 0 | 2 | 0 | 95.2 | 82.4 | 50.0% |
| 14 | `083G` | 20 | 20 | 0 | 4 | 0 | 6 | 3 | 0 | 2 | 5 | 0 | 94.3 | 70.9 | 20.0% |
| 15 | `083H` | 24 | 19 | 5 | 5 | 8 | 1 | 6 | 1 | 0 | 0 | 3 | 89.1 | 77.3 | 20.8% |
| 16 | `109A` | 24 | 24 | 0 | 2 | 5 | 9 | 7 | 0 | 0 | 1 | 0 | 93.4 | 72.1 | 8.3% |
| 17 | `109B` | 12 | 12 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 94.2 | 80.6 | 41.7% |
| 18 | `109C` | 24 | 24 | 0 | 6 | 8 | 7 | 3 | 0 | 0 | 0 | 0 | 95.1 | 78.4 | 25.0% |
| 19 | `109D` | 12 | 12 | 0 | 5 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 95.0 | 84.2 | 41.7% |
| 20 | `ENTERGENO3` | 61 | 61 | 0 | 28 | 33 | 0 | 0 | 0 | 0 | 0 | 0 | 97.3 | 83.5 | 45.9% |
| 21 | `110A` | 13 | 3 | 10 | 4 | 1 | 0 | 3 | 1 | 3 | 1 | 0 | 81.4 | 67.0 | 30.8% |
| 22 | `110C` | 13 | 6 | 7 | 5 | 6 | 0 | 0 | 1 | 1 | 0 | 0 | 87.5 | 78.6 | 38.5% |
| 23 | `110B` | 13 | 6 | 7 | 2 | 2 | 2 | 1 | 5 | 1 | 0 | 0 | 85.2 | 73.8 | 15.4% |
| 24 | `110D` | 13 | 6 | 7 | 5 | 0 | 3 | 4 | 1 | 0 | 0 | 0 | 86.5 | 74.0 | 38.5% |
| 25 | `111A` | 13 | 7 | 6 | 7 | 0 | 5 | 0 | 1 | 0 | 0 | 0 | 89.1 | 79.4 | 53.8% |
| 26 | `111B` | 12 | 2 | 10 | 4 | 1 | 0 | 6 | 0 | 1 | 0 | 0 | 83.3 | 68.2 | 33.3% |
| 27 | `111C` | 17 | 17 | 0 | 9 | 0 | 4 | 0 | 2 | 1 | 1 | 0 | 99.2 | 80.4 | 52.9% |
| 28 | `111D` | 24 | 24 | 0 | 14 | 0 | 9 | 0 | 0 | 1 | 0 | 0 | 98.2 | 81.7 | 58.3% |
| 29 | `106A` | 6 | 6 | 0 | 4 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 94.0 | 84.7 | 66.7% |
| 30 | `105A` | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93.0 | 87.5 | 100.0% |
| 31 | `105B` | 25 | 25 | 0 | 14 | 0 | 10 | 0 | 1 | 0 | 0 | 0 | 97.5 | 82.1 | 56.0% |
| 32 | `106B` | 25 | 25 | 0 | 8 | 0 | 16 | 0 | 1 | 0 | 0 | 0 | 98.0 | 79.0 | 32.0% |
| 33 | `086S` | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.6 | 87.7 | 100.0% |
| 34 | `103B` | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 74.0 | 46.7 | 0.0% |
| 35 | `103E` | 7 | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 97.0 | 87.7 | 100.0% |
| 36 | `082A` | 6 | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | 100.0% |
| 37 | `074D` | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | 100.0% |
| 38 | `104A` | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | 100.0% |
| 39 | `084C` | 20 | 20 | 0 | 15 | 0 | 2 | 0 | 2 | 1 | 0 | 0 | 97.9 | 83.9 | 75.0% |
| 40 | `087G` | 13 | 13 | 0 | 9 | 0 | 3 | 0 | 1 | 0 | 0 | 0 | 98.9 | 84.2 | 69.2% |
| 41 | `094I` | 13 | 13 | 0 | 4 | 0 | 6 | 0 | 1 | 2 | 0 | 0 | 96.4 | 75.6 | 30.8% |
| 42 | `107A` | 6 | 6 | 0 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 97.7 | 87.7 | 100.0% |
| 43 | `104B` | 25 | 25 | 0 | 14 | 0 | 7 | 0 | 4 | 0 | 0 | 0 | 96.4 | 82.8 | 56.0% |
| 44 | `011C` | 25 | 25 | 0 | 16 | 0 | 6 | 0 | 3 | 0 | 0 | 0 | 97.8 | 83.6 | 64.0% |
| 45 | `091J` | 25 | 25 | 0 | 15 | 0 | 7 | 0 | 3 | 0 | 0 | 0 | 98.6 | 83.3 | 60.0% |
| 46 | `104C` | 27 | 27 | 0 | 9 | 0 | 10 | 0 | 5 | 3 | 0 | 0 | 97.2 | 77.7 | 33.3% |
| 47 | `091L` | 25 | 25 | 0 | 14 | 0 | 9 | 0 | 2 | 0 | 0 | 0 | 98.0 | 82.4 | 56.0% |
| 48 | `091K` | 25 | 25 | 0 | 15 | 0 | 6 | 0 | 1 | 3 | 0 | 0 | 98.3 | 80.2 | 60.0% |
| 49 | `104D` | 27 | 27 | 0 | 11 | 0 | 7 | 0 | 7 | 2 | 0 | 0 | 95.4 | 79.8 | 40.7% |
| 50 | `102B` | 5 | 5 | 0 | 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 94.4 | 87.6 | 100.0% |
| 51 | `102C` | 3 | 3 | 0 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 95.3 | 87.6 | 100.0% |
| 52 | `107B` | 36 | 36 | 0 | 32 | 0 | 2 | 0 | 2 | 0 | 0 | 0 | 93.0 | 86.3 | 88.9% |
| 53 | `102D` | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.5 | 87.7 | 100.0% |
| 54 | `084D` | 40 | 40 | 0 | 35 | 0 | 1 | 0 | 0 | 4 | 0 | 0 | 98.8 | 83.9 | 87.5% |
| 55 | `102E` | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 93.0 | 87.5 | 100.0% |
| 56 | `110E` | 33 | 28 | 5 | 11 | 0 | 10 | 0 | 8 | 3 | 1 | 0 | 92.4 | 75.1 | 33.3% |
| 57 | `108J` | 33 | 33 | 0 | 9 | 11 | 8 | 0 | 4 | 1 | 0 | 0 | 92.9 | 77.7 | 27.3% |
| 58 | `110G` | 13 | 8 | 5 | 3 | 0 | 10 | 0 | 0 | 0 | 0 | 0 | 92.1 | 75.3 | 23.1% |
| 59 | `110H` | 36 | 29 | 7 | 10 | 3 | 22 | 0 | 0 | 1 | 0 | 0 | 92.4 | 75.3 | 27.8% |
| 60 | `112A` | 33 | 30 | 3 | 11 | 5 | 11 | 0 | 5 | 1 | 0 | 0 | 93.3 | 77.8 | 33.3% |
| 61 | `110F` | 33 | 29 | 4 | 19 | 3 | 7 | 0 | 0 | 3 | 1 | 0 | 94.4 | 78.9 | 57.6% |
| 62 | `112B` | 17 | 17 | 0 | 7 | 0 | 8 | 0 | 2 | 0 | 0 | 0 | 96.4 | 79.7 | 41.2% |
| 63 | `112C` | 33 | 31 | 2 | 9 | 1 | 21 | 0 | 1 | 0 | 1 | 0 | 92.7 | 75.5 | 27.3% |
| 64 | `011D` | 33 | 29 | 4 | 15 | 0 | 14 | 0 | 4 | 0 | 0 | 0 | 94.8 | 80.1 | 45.5% |
| 65 | `112D` | 33 | 31 | 2 | 9 | 3 | 20 | 0 | 0 | 1 | 0 | 0 | 95.3 | 76.4 | 27.3% |
| 66 | `011E` | 60 | 58 | 2 | 28 | 0 | 24 | 0 | 8 | 0 | 0 | 0 | 94.4 | 80.1 | 46.7% |
| 67 | `113A` | 53 | 51 | 2 | 27 | 0 | 21 | 0 | 4 | 1 | 0 | 0 | 94.1 | 79.2 | 50.9% |
| 68 | `084E` | 40 | 36 | 4 | 20 | 9 | 9 | 0 | 2 | 0 | 0 | 0 | 94.3 | 81.1 | 50.0% |
| 69 | `109E` | 24 | 18 | 6 | 5 | 14 | 3 | 0 | 1 | 1 | 0 | 0 | 91.2 | 78.1 | 20.8% |
| 70 | `113B` | 13 | 13 | 0 | 7 | 3 | 1 | 0 | 2 | 0 | 0 | 0 | 95.5 | 82.9 | 53.8% |
| 71 | `113C` | 53 | 53 | 0 | 41 | 0 | 0 | 6 | 2 | 2 | 2 | 0 | 98.5 | 82.7 | 77.4% |
| 72 | `REV001` | 12 | 12 | 0 | 9 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 98.2 | 86.4 | 75.0% |
| 73 | `CONN01` | 9 | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 96.9 | 86.6 | 77.8% |
| 74 | `CONN02` | 9 | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 96.9 | 86.3 | 77.8% |
| 75 | `REV001B` | 33 | 32 | 1 | 28 | 0 | 0 | 0 | 4 | 0 | 1 | 0 | 98.8 | 86.3 | 84.8% |
| 76 | `CONN03` | 9 | 9 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 96.9 | 87.0 | 88.9% |
| 77 | `REV002A` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 87.5 | 100.0% |
| 78 | `CONN04` | 9 | 9 | 0 | 7 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 97.7 | 86.5 | 77.8% |
| 79 | `CONN05` | 8 | 8 | 0 | 8 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.2 | 87.8 | 100.0% |
| 80 | `REV002B` | 27 | 26 | 1 | 16 | 0 | 5 | 0 | 5 | 1 | 0 | 0 | 96.3 | 83.1 | 59.3% |
| 81 | `CONN06` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.5 | 100.0% |
| 82 | `REV001C` | 53 | 51 | 2 | 49 | 0 | 0 | 0 | 2 | 2 | 0 | 0 | 97.7 | 86.2 | 92.5% |
| 83 | `CONN01B` | 13 | 13 | 0 | 12 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 96.8 | 87.5 | 92.3% |
| 84 | `CONN02B` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | 100.0% |
| 85 | `CONN03B` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 87.5 | 100.0% |
| 86 | `CONN04B` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | 100.0% |
| 87 | `REV002C` | 41 | 41 | 0 | 41 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.8 | 100.0% |
| 88 | `REV001D` | 79 | 79 | 0 | 68 | 0 | 0 | 0 | 7 | 0 | 4 | 0 | 99.6 | 85.8 | 86.1% |
| 89 | `CONN05B` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 87.6 | 100.0% |
| 90 | `CONN06B` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 88.0 | 100.0% |
| 91 | `CONN01C` | 9 | 9 | 0 | 8 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 97.7 | 86.9 | 88.9% |
| 92 | `CONN02C` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 99.2 | 87.6 | 100.0% |
| 93 | `CONN03C` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 99.2 | 87.6 | 100.0% |
| 94 | `CONN04C` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 88.5 | 100.0% |
| 95 | `CONN05C` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 88.5 | 100.0% |
| 96 | `CONN06C` | 9 | 9 | 0 | 9 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.6 | 100.0% |
| 97 | `CONN07A` | 25 | 25 | 0 | 22 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 100.0 | 87.4 | 88.0% |
| 98 | `REV001E` | 25 | 15 | 10 | 7 | 1 | 1 | 4 | 12 | 0 | 0 | 0 | 90.4 | 78.3 | 28.0% |
| 99 | `rDrugN` | 53 | 53 | 0 | 48 | 0 | 0 | 0 | 5 | 0 | 0 | 0 | 97.2 | 88.6 | 90.6% |
| 100 | `109F` | 25 | 25 | 0 | 23 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 99.2 | 87.9 | 92.0% |
| 101 | `rSup` | 48 | 48 | 0 | 48 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 89.1 | 100.0% |
| 102 | `rBH` | 61 | 61 | 0 | 60 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 100.0 | 88.4 | 98.4% |
| 103 | `rNutr` | 401 | 401 | 0 | 310 | 0 | 32 | 9 | 50 | 0 | 0 | 0 | 99.1 | 85.2 | 77.3% |
| 104 | `rOnc` | 101 | 101 | 0 | 90 | 4 | 1 | 0 | 6 | 0 | 0 | 0 | 98.6 | 88.4 | 89.1% |
| 105 | `rHMed` | 300 | 300 | 0 | 236 | 1 | 63 | 0 | 0 | 0 | 0 | 0 | 100.0 | 87.9 | 78.7% |
| 106 | `rHerbs` | 100 | 100 | 0 | 53 | 0 | 0 | 4 | 43 | 0 | 0 | 0 | 98.4 | 85.5 | 53.0% |
| 107 | `EMOL01` | 25 | 25 | 0 | 18 | 3 | 4 | 0 | 0 | 0 | 0 | 0 | 96.2 | 84.8 | 72.0% |
| 108 | `EMOL02` | 27 | 27 | 0 | 20 | 5 | 1 | 0 | 1 | 0 | 0 | 0 | 99.0 | 85.7 | 74.1% |
| 109 | `EMOL03` | 27 | 27 | 0 | 21 | 5 | 1 | 0 | 0 | 0 | 0 | 0 | 99.0 | 85.8 | 77.8% |
| 110 | `EMOL04` | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 97.6 | 85.3 | 74.1% |
| 111 | `EMOL05` | 27 | 27 | 0 | 20 | 3 | 3 | 0 | 1 | 0 | 0 | 0 | 98.5 | 85.5 | 74.1% |
| 112 | `EMOL06` | 27 | 27 | 0 | 21 | 4 | 2 | 0 | 0 | 0 | 0 | 0 | 98.6 | 85.8 | 77.8% |
| 113 | `EMOL07` | 27 | 27 | 0 | 18 | 4 | 5 | 0 | 0 | 0 | 0 | 0 | 98.4 | 84.6 | 66.7% |
| 114 | `EMOL08` | 27 | 27 | 0 | 18 | 5 | 4 | 0 | 0 | 0 | 0 | 0 | 98.0 | 84.4 | 66.7% |
| 115 | `EMOL09` | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 98.4 | 85.6 | 74.1% |
| 116 | `CONN08` | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 93.9 | 83.4 | 57.1% |
| 117 | `CONN09` | 7 | 7 | 0 | 6 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 97.0 | 86.3 | 85.7% |
| 118 | `CONN10` | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 96.9 | 85.7 | 71.4% |
| 119 | `CONN11` | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 95.9 | 85.7 | 71.4% |
| 120 | `CONN12` | 7 | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 100.0 | 88.5 | 100.0% |
| 121 | `CONN13` | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 97.9 | 86.2 | 71.4% |
| 122 | `CONN14` | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 98.4 | 86.6 | 85.7% |
| 123 | `CONN15` | 7 | 7 | 0 | 5 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 99.0 | 85.6 | 71.4% |
| 124 | `EMOL10` | 27 | 27 | 0 | 19 | 4 | 4 | 0 | 0 | 0 | 0 | 0 | 98.4 | 84.9 | 70.4% |
| 125 | `CONN16` | 7 | 7 | 0 | 3 | 3 | 1 | 0 | 0 | 0 | 0 | 0 | 92.3 | 82.3 | 42.9% |
| 126 | `CONN17` | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 98.9 | 83.4 | 57.1% |
| 127 | `CONN18` | 7 | 0 | 7 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 46.0 | 40.1 | 0.0% |
| 128 | `CONN19` | 7 | 7 | 0 | 3 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 95.9 | 81.7 | 42.9% |
| 129 | `CONN20` | 7 | 7 | 0 | 2 | 3 | 2 | 0 | 0 | 0 | 0 | 0 | 94.3 | 82.1 | 28.6% |
| 130 | `CONN21` | 7 | 6 | 1 | 4 | 2 | 0 | 0 | 0 | 1 | 0 | 0 | 90.1 | 78.8 | 57.1% |
| 131 | `CONN22` | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 99.4 | 87.8 | 85.7% |
| 132 | `CONN23` | 7 | 7 | 0 | 1 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 96.6 | 80.3 | 14.3% |
| 133 | `EMOL11` | 27 | 27 | 0 | 20 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 98.6 | 85.5 | 74.1% |
| 134 | `CONN24` | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 99.4 | 85.8 | 85.7% |
| 135 | `CONN25` | 7 | 7 | 0 | 5 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 97.9 | 85.1 | 71.4% |
| 136 | `CONN26` | 7 | 7 | 0 | 6 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 99.4 | 89.0 | 85.7% |
| 137 | `CONN27` | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 97.9 | 86.2 | 57.1% |
| 138 | `CONN28` | 7 | 7 | 0 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 0 | 97.9 | 83.5 | 57.1% |
| 139 | `CONN29` | 7 | 7 | 0 | 5 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 99.4 | 84.8 | 71.4% |
| 140 | `CONN30` | 7 | 1 | 6 | 0 | 1 | 0 | 0 | 0 | 6 | 0 | 0 | 44.6 | 44.2 | 0.0% |
| 141 | `CONN31` | 7 | 7 | 0 | 1 | 6 | 0 | 0 | 0 | 0 | 0 | 0 | 96.6 | 79.7 | 14.3% |
| 142 | `jMolPSY` | 500 | 500 | 0 | 430 | 14 | 2 | 0 | 54 | 0 | 0 | 0 | 99.5 | 89.5 | 86.0% |
| 143 | `jnpjPONCO` | 500 | 500 | 0 | 289 | 42 | 10 | 0 | 159 | 0 | 0 | 0 | 99.7 | 85.6 | 57.8% |
| 144 | `ASD` | 500 | 500 | 0 | 459 | 15 | 18 | 0 | 8 | 0 | 0 | 0 | 99.7 | 87.2 | 91.8% |
| 145 | `jnpjSCHZ` | 500 | 500 | 0 | 462 | 16 | 0 | 0 | 22 | 0 | 0 | 0 | 99.6 | 87.5 | 92.4% |
| 146 | `jTranslPSY` | 500 | 500 | 0 | 245 | 110 | 71 | 0 | 74 | 0 | 0 | 0 | 92.1 | 83.2 | 49.0% |
| 147 | `jBJCancer` | 500 | 500 | 0 | 88 | 206 | 53 | 0 | 153 | 0 | 0 | 0 | 98.4 | 81.7 | 17.6% |
| 148 | `jnpjAging` | 500 | 500 | 0 | 305 | 105 | 17 | 0 | 73 | 0 | 0 | 0 | 99.2 | 85.1 | 61.0% |
| 149 | `rChiMed` | 500 | 500 | 0 | 404 | 42 | 0 | 0 | 54 | 0 | 0 | 0 | 99.7 | 86.8 | 80.8% |
| 150 | `rTCM` | 500 | 500 | 0 | 202 | 155 | 34 | 0 | 109 | 0 | 0 | 0 | 98.9 | 83.5 | 40.4% |
| 151 | `jGeroSci` | 500 | 500 | 0 | 199 | 199 | 1 | 0 | 101 | 0 | 0 | 0 | 98.5 | 83.5 | 39.8% |
| 152 | `rAging` | 500 | 500 | 0 | 140 | 174 | 139 | 0 | 47 | 0 | 0 | 0 | 98.6 | 81.7 | 28.0% |
| 153 | `pttChiMed` | 500 | 500 | 0 | 198 | 191 | 27 | 0 | 84 | 0 | 0 | 0 | 98.5 | 83.4 | 39.6% |
| 154 | `SymMap` | 1000 | 1000 | 0 | 822 | 48 | 0 | 0 | 130 | 0 | 0 | 0 | 99.8 | 87.1 | 82.2% |
| 155 | `EMOL12` | 27 | 27 | 0 | 17 | 6 | 0 | 0 | 4 | 0 | 0 | 0 | 99.1 | 85.4 | 63.0% |
| 156 | `EMOL13` | 27 | 27 | 0 | 18 | 5 | 0 | 0 | 4 | 0 | 0 | 0 | 99.3 | 85.5 | 66.7% |
| 157 | `EMOL14` | 27 | 27 | 0 | 19 | 4 | 0 | 0 | 4 | 0 | 0 | 0 | 99.6 | 86.0 | 70.4% |
| 158 | `ENeuro` | 250 | 250 | 0 | 215 | 21 | 6 | 0 | 8 | 0 | 0 | 0 | 99.7 | 87.2 | 86.0% |
| 159 | `DrUccADHD` | 1000 | 1000 | 0 | 754 | 128 | 7 | 0 | 111 | 0 | 0 | 0 | 99.5 | 86.6 | 75.4% |
| — | **TOTAL (`159` suites)** | **11,893** | **11,719** | **174** | **7,515** | **1,778** | **895** | **124** | **1,467** | **67** | **27** | **20** | **98.16** | **84.67** | **63.2%** |

---

## 3. Most Promising Findings (Top 40)

**Deterministic Selection Rule:** Filtered to **`S1_GOLD` + `Tier A+`** (`7,498` qualifying studies), ranked by `composite_priority_score` (desc), `rigor_score` (desc), `impact_score` (desc), `robustness_score` (desc), and `novelty_score` (desc), with deterministic suite-diversity round-robin within exact score ties so the Top 40 surfaces the highest-impact breakthroughs across the breadth of the programme. Across the entire repository, **`96`** studies achieve `CPS >= 92.0`, **`1,324`** achieve `CPS >= 90.0`, and **`7,637`** achieve `CPS >= 85.0`.

| Rank | Study ID | Suite | Rigor | Tier | CPS | Nov / Imp / Rob | Genetic / Interv. | Claim Summary |
| ---: | :--- | :--- | ---: | :---: | ---: | :---: | :---: | :--- |
| 1 | `083FvS` | `083F` | `S1_GOLD` (100) | **`A+`** | **94.4** | 92/92/98 | `NULL` / `M` | Human Randomized Arterial Quercetin Trial (GSE278420 Exact 924 Randomization) & Reconciled GTEx v8 3-Artery Baseli… |
| 2 | `083FvQ` | `083F` | `S1_GOLD` (100) | **`A+`** | **94.4** | 92/92/98 | `NULL` / `M` | Context-Specific Human Metformin Atlas (MILES, MASTERS, Bed-Rest, 7d Recovery) & Decoupled Organ-Chip (GSE330098)… |
| 3 | `083FvA` | `083F` | `S1_GOLD` (93) | **`A+`** | **94.1** | 92/92/97 | `NULL` / `M` | SRL Isoform Usage (ENST00000399609/537996/572111), Calcium Handling (M11), Aging & Resistance Training — Live 083F… |
| 4 | `108IvS` | `108I` | `S1_GOLD` (95) | **`A+`** | **93.9** | 90/92/98 | `M` / `M` | Cross-Modal Platform-Invariant Multi-Omic Resilience Predictor (Molecular_Resilience_Score_v2) — MOLECULAR_RESILIE… |
| 5 | `083FvT` | `083F` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `NULL` / `M` | 10-Vector Skeletal Muscle Resilience Geometry Across 11 Human Cohorts (A, S, E, D, R, I1-I5) & SVD Effective Dimen… |
| 6 | `jMolPSY401` | `jMolPSY` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `NULL` / `ANTAGONIZED` | CONVERGENT_R2_11PKG_MULTI_OMIC_SUPPORT: Opioid Receptor Family (`OPRM1`, `OPRK1`, `OPRD1`, `OPRL1`) Biased Agonism… |
| 7 | `rHMed238` | `rHMed` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `MR_FDR_ONLY` / `ANTAGONIZED` | Single-Cell Perturbation Synergy & Antagonism Matrix for Multi-Herb Formulations (Adaptogen + Nervine + Anti-Infla… |
| 8 | `rHerbs007` | `rHerbs` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `MR_FDR_ONLY` / `ANTAGONIZED` | Pairwise Herbal Polypharmacy Target Synergy & Antagonism Matrix — p=0.0041, BH q=0.010425, bot_MISS=0 |
| 9 | `jMolPSY288` | `jMolPSY` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `NULL` / `ANTAGONIZED` | CONVERGENT_R2_11PKG_MULTI_OMIC_SUPPORT: Antagonistic Pleiotropy Audit: Early-Life Fertility (`AFB`/`NEB`) vs. Late… |
| 10 | `rHMed195` | `rHMed` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `MR_FDR_ONLY` / `ANTAGONIZED` | Polyherbal Stack Synergy vs. Antagonism Modeling (`Ashwagandha + L-Theanine + Lemon Balm`, `Turmeric + Piperine`,… |
| 11 | `jMolPSY204` | `jMolPSY` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `NULL` / `ANTAGONIZED` | CONVERGENT_R2_11PKG_MULTI_OMIC_SUPPORT: Orexin (`HCRTR1`/`HCRTR2`/`HCRT`) Dual-Receptor Antagonist (`DORA`) Struct… |
| 12 | `rHMed190` | `rHMed` | `S1_GOLD` (100) | **`A+`** | **92.4** | 84/92/98 | `MR_FDR_ONLY` / `ANTAGONIZED` | Immune-Checkpoint Inhibitor (`PDCD1`/`CD274`) × Botanical Co-Administration Pharmacovigilance & Transcriptomic Ant… |
| 13 | `109FvR` | `109F` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | REPLICATED_MULTI_OMIC: 5-Ancestry Host-Modifier GWAS & AFR LD Decoupling Firewall (EBI GWAS Catalog v2 + enter_cor… |
| 14 | `CONN04CvE` | `CONN04C` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Ensembl 1000G Phase 3 EUR/EAS/AFR audit flags 3/5 HIV restriction GTEx cis-eQTLs (APOBEC3G AFR median r2=0.136, BS… |
| 15 | `CONN05CvA` | `CONN05C` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Ensembl 1000G Phase 3 5-ancestry LD fine-mapping rescue: OAS1 rs10774671 collapses 131 EUR proxies -> 1 single cau… |
| 16 | `CONN06BvB` | `CONN06B` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Suite CONN06B (CONN06BvB, Epistemic Firewall (HYP-EC-0009), 3-Ancestry LD Portability, TENS-0014/0016 Closure, ENT… |
| 17 | `CONN06CvD` | `CONN06C` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Training enter-connections v3.0 (nested 5-fold stratified CV across 393 connections with proliferation, sQTL, AFR… |
| 18 | `CONN09vE` | `CONN09` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | REPLICATED_LD_PORTABILITY: Live 1000G Phase 3 EUR/EAS/AFR LD queries quantify exact proxy shrinkage and AFR decoup… |
| 19 | `CONN10vC` | `CONN10` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | SUPPORTED_ANCESTRY_PORTABILITY: Live Ensembl 1000G Phase 3 LD verifies rs34942769 ancestry divergence alongside GT… |
| 20 | `CONN12vB` | `CONN12` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | REPLICATED_MULTI_ANCESTRY_LD: Live 1000G Phase 3 LD verifies OAS1 rs10774671 cross-ancestry proxy collapse and map… |
| 21 | `CONN13vD` | `CONN13` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | MISS_CONN01BVI_CLOSED: Live 1000G Phase 3 EUR/EAS/AFR LD confirms independent fine-mapping geometry for ORAI1 rs47… |
| 22 | `CONN22vE` | `CONN22` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | HIGH_CONSTRAINT_CNS_CONFIRMED: Synaptic & XCI escapee anchors show extreme evolutionary constraint (median LOEUF=0… |
| 23 | `CONN26vD` | `CONN26` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | COMPOSITE_SAFETY_TRIANGULATED: Triangulates ClinVar P/LP burden, gnomAD LOEUF, and ClinicalTrials.gov v2 attrition… |
| 24 | `CONN27vA` | `CONN27` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | PGS_INVENTORY_QUANTIFIED: Live PGS Catalog v1.8.6 indexes 74 curated polygenic scores across our 7 target diseases… |
| 25 | `DrUccADHD945` | `DrUccADHD` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | PASS (DrUccADHD_ALL_1000_R3 DRIFT-154 live multi-omic + GEO/PubChem/ChEMBL/PDB + enter-mol v1.0.0 gate passed, Tie… |
| 26 | `EMOL07vX` | `EMOL07` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Preclinical-to-Clinical Species Transportability & Live CPIC Pharmacogenomics Pair Audit (M31 + M20) — Audited 500… |
| 27 | `EMOL10vS` | `EMOL10` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | ClinPGx & CPIC Actionable Pharmacogenomic Dosing Guidelines & Clinical Translation Gap Audit — Full live multi-mod… |
| 28 | `EMOL11vK` | `EMOL11` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | LongevityMap Human Genetic Association Replication vs DrugAge Pharmacological Perturbation Bridge — Full live mult… |
| 29 | `EMOL12vS` | `EMOL12` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | CPIC v1.62.0 (ClinPGx, Dec 2026) Actionable Gene-Drug Pair Drift & Cross-Ancestry Context-of-Use Audit (EMOL12_R1… |
| 30 | `ENeuro199` | `ENeuro` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | PASS (ENeuro_ALL_71_250_R3 DRIFT-155 live multi-modal neural-molecular R3 gate passed, Tier A+, W22) |
| 31 | `REV001BvT` | `REV001B` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Suite REV001B-R1 (Track IV, FALSIFIED,SUPPORTED): Mgmt-/- DNA-Repair Gating of Mouse Liver NDMA Response (GSE33264… |
| 32 | `symmap831` | `SymMap` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | PASS (SymMap_501_1000_R3 DRIFT-153 live multi-omic + enter-mol v1.0.0 + enter-genomics gate passed, Tier A+, W9) |
| 33 | `jMolPSY072` | `jMolPSY` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | CONVERGENT_R2_11PKG_MULTI_OMIC_SUPPORT: 7q22.3 (CCDC71L/PRKAR2B/PIK3CG) Vascular-Longevity-Psychiatric Pleiotropy… |
| 34 | `jnpjAging445` | `jnpjAging` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | Multi-Ancestry Fine-Mapping (SuSiE/Cross-Pop) of APOE, 9p21 (CDKN2B-AS1), FOXO3 & 5q33 Longevity Loci (W5/T45; 27-… |
| 35 | `jnpjSCHZ102` | `jnpjSCHZ` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | EUR vs EAS Trans-Ancestry ChrX GWAS Portability Firewall (PGC3 Wave 3) — PGC3 ChrX Male EUR vs EAS transferability… |
| 36 | `rAging091` | `rAging` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | 5-Ancestry (`1000G` EUR/EAS/AFR/AMR/SAS) LD Portability & `Fst` Firewall Across Top 50 Longevity & Aging GWAS Loci… |
| 37 | `rChiMed247` | `rChiMed` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | Survival-Bias & Collider-Stratification Audit in Late-Onset Neurodegeneration & Cardiovascular GWAS (`FinnGen R12`… |
| 38 | `rDrugN050` | `rDrugN` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `NULL` / `M` | Residue-Level DeepMind AlphaMissense Across 17 Experimental Complexes & Global 9-Population CPIC Phenoconversion A… |
| 39 | `rHMed291` | `rHMed` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | Formal Negative-Control Outcome & Placebo-Herb Falsification Battery Across All 300 Studies (Hair Color, Birth Mon… |
| 40 | `rHerbs093` | `rHerbs` | `S1_GOLD` (100) | **`A+`** | **92.3** | 92/86/98 | `MR_FDR_ONLY` / `M` | Multi-Trait FinnGen R13 (2,755 Endpoints) x GWAS v2 x Open Targets Top-15 Herbal Target Cis-MR — p=0.0005, BH q=0.… |

---

## 4. Most Remarkable `enter-connections v2.0.0` Results

### 4.1 Knowledge Graph & `ENTER-KIS 2.0` Governance Scorecard

| Metric | Live Value (`v159.0.0`) | Governance / Verification Status |
| :--- | ---: | :--- |
| **Knowledge Graph Nodes / Edges** | **`13,077`** / **`51,354`** | Materialized in SQLite FTS5 + GraphML (`KIS-10` PASS) |
| **Dataset-Overlap Pairs Tracked** | **`16,574`** | Explicitly flagged `SHARED_DATASET` (`KIS-05` PASS) |
| **Atomic Claims / Canonical Entities** | **`17,610`** / **`964`** | `0` missing provenance (`KIS-01`), `0` ambiguous entities (`KIS-11`) |
| **Discovered Cross-Suite Connections** | **`822`** (`107` `K1_ESTABLISHED`) | `16/25` algorithms fired; `K1` strictly requires `>=3` suites (`KIS-25`) |
| **Scientific Bridges Synthesized** | **`20`** (`10` seed + `10` novel) | All carry alternative explanations (`KIS-20` PASS) |
| **Falsifiable Hypotheses Generated** | **`53`** (`33` prioritized) | Deduplicated with explicit falsification criteria (`KIS-16`/`17`) |
| **Unresolved Contradictions Preserved** | **`160`** (`0` auto-resolved) | Zero silent resolution (`KIS-03`); negative/refuted studies kept |
| **Automated Governance Verification** | **`30/30` KIS PASS** | `all_passed: true`; SHA-256 manifest verified (`KIS-27`) |

### 4.2 Connection Tiers & Algorithm Firing Breakdown

| Connection Tier | Count | Share | Fired Algorithm | Connections | Mechanism |
| :--- | ---: | ---: | :--- | ---: | :--- |
| **`K1_ESTABLISHED`** | 107 | 13.0% | `LINK-09` | 327 | Co-Cited Study / Multi-Wave Longitudinal Link |
| **`K2_REPLICATED`** | 594 | 72.3% | `LINK-08` | 220 | Shared Public Dataset Reuse (Flagged `SHARED_DATASET`) |
| **`K3_CONVERGENT`** | 89 | 10.8% | `LINK-01` | 68 | Shared Canonical Gene Across >=3 Suites |
| **`K4_SUGGESTIVE`** | 3 | 0.4% | `LINK-20` | 29 | Molecular Resilience Atlas v9 Target Triangulation |
| **`KD_REFUTED`** | 10 | 1.2% | `LINK-11` | 25 | Pharmacovigilance (FAERS) / Clinical Trial Link |
| **`KM_MISSING`** | 12 | 1.5% | `LINK-16` | 25 | Cross-Suite Contradiction / Tension Link |
| **`KX_CONFOUNDED`** | 7 | 0.9% | `LINK-25` | 20 | Genetic-Causal vs. Observational Triangulation |
| — | — | — | `LINK-02` | 18 | Shared Pathway / Hallmark Convergence |
| — | — | — | `LINK-07` | 15 | Genetic-Causal (MR/Coloc) Convergence |
| — | — | — | `LINK-19` | 15 | Honest Falsification (`Tier D`) Convergence |
| — | — | — | `LINK-03` | 13 | Cross-Organ Tissue-Axis Mirroring |
| — | — | — | `LINK-10` | 12 | Isoform / Splicing vs. Total-mRNA Discordance |
| — | — | — | `LINK-18` | 10 | Missing-Assay (`BOT_MISS`) Evidence Gap Cluster |
| — | — | — | `LINK-22` | 10 | Sex-Specific / XCI Bioenergetic Coupling |
| — | — | — | `LINK-17` | 8 | Cell-Type Composition Confounding Pattern |
| — | — | — | `LINK-06` | 7 | Intervention × Disease Target Triangulation |

### 4.3 All 20 Cross-Suite Scientific Bridges (`BRIDGE-001`–`BRIDGE-020`)

Every bridge synthesizes multi-suite evidence under `ENTER-KIS 2.0` (`10` `K1_CANONICAL_CONVERGENT` seed bridges + `10` `K1_ESTABLISHED` data-driven novel bridges):

| Bridge ID | Class / Tier | Synthesized Cross-Suite Discovery |
| :--- | :--- | :--- |
| **`BRIDGE-001`** | `K1_CANONICAL_CONVERGENT` (Seed) | Splicing & Isoform Architecture as a Cross-Organ Genetic Mechanism (SRL, MAPT, BIN1, OAS1) |
| **`BRIDGE-002`** | `K1_CANONICAL_CONVERGENT` (Seed) | Bioenergetic & Mitochondrial Translation Resilience Across Brain, Heart, and Aging |
| **`BRIDGE-003`** | `K1_CANONICAL_CONVERGENT` (Seed) | Innate Immunity, OAS-RNase L-RTCB RNA Repair, and Neuro-Systemic Inflammation |
| **`BRIDGE-004`** | `K1_CANONICAL_CONVERGENT` (Seed) | Glutamatergic Excitotoxicity, ER Ca2+ Homeostasis, and Synaptic Resilience |
| **`BRIDGE-005`** | `K1_CANONICAL_CONVERGENT` (Seed) | Sex-Dependent Bioenergetics, X-Chromosome Inactivation (XCI), and Estrogen Signaling |
| **`BRIDGE-006`** | `K1_CANONICAL_CONVERGENT` (Seed) | ER Protein Quality Control, FOXRED2/TXNDC16, and 6-BrTrp Metabolic Stress |
| **`BRIDGE-007`** | `K1_CANONICAL_CONVERGENT` (Seed) | Host Immunogenomics, Viral Restriction, and Cancer-HIV Molecular Compensation |
| **`BRIDGE-008`** | `K1_CANONICAL_CONVERGENT` (Seed) | Cell-Type Composition Confounding as a Programme-Wide Epistemic Trap |
| **`BRIDGE-009`** | `K1_CANONICAL_CONVERGENT` (Seed) | LD Proxy & Horizontal Pleiotropy Boundaries in MR/Colocalization Triangulation |
| **`BRIDGE-010`** | `K1_CANONICAL_CONVERGENT` (Seed) | Pharmacovigilance (FAERS) & ClinicalTrials.gov Translational Triangulation |
| **`BRIDGE-011`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-01): Shared gene JPH2 converges across 10 suites (13 studies) |
| **`BRIDGE-012`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-20): Atlas v9 target JPH2 (tier UNKNOWN) triangulated across 13 studies |
| **`BRIDGE-013`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for JPH2 |
| **`BRIDGE-014`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-01): Shared gene CCT3 converges across 12 suites (31 studies) |
| **`BRIDGE-015`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-01): Shared gene EPHX2 converges across 9 suites (47 studies) |
| **`BRIDGE-016`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-01): Shared gene MAPK3 converges across 15 suites (71 studies) |
| **`BRIDGE-017`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-01): Shared gene ATP5F1A converges across 18 suites (84 studies) |
| **`BRIDGE-018`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-01): Shared gene PDE4B converges across 5 suites (8 studies) |
| **`BRIDGE-019`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-20): Atlas v9 target ATP5F1A (tier UNKNOWN) triangulated across 84 studies |
| **`BRIDGE-020`** | `K1_ESTABLISHED` (Data-Driven) | Data-Driven Bridge (LINK-25): Triangulation of genetic-causal and observational evidence for ATP5F1A |

### 4.4 Top Unexplored Predicted Bridges (Link-Prediction Hypotheses, `K4_SPECULATIVE_EXPLORATORY`)

All link-prediction outputs are explicitly flagged hypothesis-only (`KIS-30`) and ranked by Adamic-Adar topological convergence score:

| Rank | Hypothesis ID | Predicted Unexplored Bridge | Adamic-Adar Score | Status |
| ---: | :--- | :--- | ---: | :--- |
| 1 | `HYP-EC-0047` | **`ODC1 <-> VHL`** | **3.77** | `PRIORITIZED` (Hypothesis-Only) |
| 2 | `HYP-EC-0041` | **`ATP5F1A <-> TXNDC16`** | **3.22** | `PRIORITIZED` (Hypothesis-Only) |
| 3 | `HYP-EC-0043` | **`LMNA <-> MAPK3`** | **3.15** | `PRIORITIZED` (Hypothesis-Only) |
| 4 | `HYP-EC-0049` | **`CCDC71L <-> VHL`** | **3.03** | `PRIORITIZED` (Hypothesis-Only) |
| 5 | `HYP-EC-0044` | **`IL7R <-> TPE_OLD`** | **2.98** | `PRIORITIZED` (Hypothesis-Only) |
| 6 | `HYP-EC-0048` | **`STIM1 <-> TP53`** | **2.94** | `PRIORITIZED` (Hypothesis-Only) |
| 7 | `HYP-EC-0040` | **`NUCLEAR_LAMINA <-> C9orf72`** | **2.86** | `PRIORITIZED` (Hypothesis-Only) |
| 8 | `HYP-EC-0045` | **`ESR1 <-> LMNB1`** | **2.79** | `PRIORITIZED` (Hypothesis-Only) |
| 9 | `HYP-EC-0050` | **`TPE_OLD <-> TXNDC16`** | **2.79** | `PRIORITIZED` (Hypothesis-Only) |
| 10 | `HYP-EC-0046` | **`EIF5A <-> VHL`** | **2.75** | `PRIORITIZED` (Hypothesis-Only) |
| 11 | `HYP-EC-0042` | **`ATP5F1A <-> TP53`** | **2.73** | `PRIORITIZED` (Hypothesis-Only) |
| 12 | `HYP-EC-0051` | **`SARM1 <-> LMNB1`** | **2.73** | `PRIORITIZED` (Hypothesis-Only) |
| 13 | `HYP-EC-0039` | **`ATP5F1A <-> C9orf72`** | **2.72** | `PRIORITIZED` (Hypothesis-Only) |
| 14 | `HYP-EC-0052` | **`LMNA <-> ABAT`** | **2.71** | `PRIORITIZED` (Hypothesis-Only) |
| 15 | `HYP-EC-0053` | **`STIM1 <-> HDAC1`** | **2.69** | `PRIORITIZED` (Hypothesis-Only) |

### 4.5 Preserved Epistemic Contradictions (`160` Unresolved, `0` Auto-Resolved)

| Classification | Count | `ENTER-KIS 2.0` Mechanistic Axis | Count |
| :--- | ---: | :--- | ---: |
| `CONFOUNDER_ATTENUATION` | 77 | `CONFOUNDER_OR_COMPARTMENT_ATTENUATION` | 150 |
| `CONTEXT_DEPENDENCE` | 77 | `ISOFORM_SPLICING_VS_TOTAL_MRNA` | 5 |
| `METADATA_CONFLICT` | 3 | `METADATA_PRECEDENCE_ARTIFACT` | 3 |
| `ORTHOGONAL_AXIS_TENSION` | 3 | `ASSAY_CAPTURE_ASYMMETRY` | 2 |
| `INSUFFICIENT_POWER` | 0 | **Total Unresolved** | **160** |

---

## 5. Suite Directory & Release Audit Trail (`v1.0.0`–`v159.0.0`)

### 5.1 Canonical Suite Anchors

## Suite `ENeuro` 71–250 R3 (`ENeuro_ALL_71_250_R3`, `v159.0.0`, `DRIFT-155` · Quarter-Millennium 250-Study Neural-Molecular Milestone)

- **Scope & Verification:** `180` R3 studies (`ENeuro71`–`ENeuro250`), upgrading `ENeuro71`–`ENeuro100` from R1 to R3 and adding `+150` new studies (`ENeuro101`–`ENeuro250`), expanding Suite `ENeuro` to **`250/250 S1_GOLD` (`215 A+ / 21 A / 6 B / 8 D`)** and total repository scale to **`11,893` studies across `159` suites (`11,719 S1_GOLD`)**; `ENeuro71`–`ENeuro250` certified **`166 A+ / 10 A / 1 B / 3 D`** (source `176 A+ / 1 B / 3 D`; `10` Master Atlas, readiness-dossier & sequential-martingale capstone studies `ENeuro100`, `130`, `160`, `180`, `190`, `200`, `219`, `220`, `249`, `250` decoupled `A+ -> A`, preserving `ENeuro91` `Tier B` and honest `Tier D` controls `ENeuro92`, `ENeuro106`, `ENeuro133`).
- **Key Scientific & Methodological Highlights:** All `11/11` `enter-genomics` packages (`26` primitives/study, `4,680` live executions, `BAR_INCREMENT == 0`) + `enter-neuro v0.3.0` + `enter-mol v1.0.0` (`TRACE 3.0` offline replay certificate), `720` new R3 sub-claims (`930` cumulative across `ENeuro01`–`ENeuro250`), `50,000`-pair penta-domain null firewall (`combined_fpr = 0.05116`, `all_layers_pass = true`), dodecuple zero-leakage OOF CV + Mondrian split-conformal calibration, `12` publication-grade figures, and SQLite + GraphML KG.
- **Hardening & Seals:** All `5` hardcoded `/working_dir` container paths remediated to env/repo-relative resolution (`src/suite_eneuro_71_250/` + `notebooks/ENeuro_ALL_71_250_R3_All_Studies.ipynb`), `0` bare asserts (`KIS-26`), `0` `/tmp/` or `/dev/shm/` leaks, `183/183` strict RFC-8259 JSONs, `202` quad-alias Merkle-sealed artifacts (`results/ENeuro_71_250/`, `src/suite_eneuro_71_250/verify_eneuro_71_250_r3.py`), `docs/AUDIT_ENeuro_ALL_71_250_R3_v159.md`.

## Suite `DrUccADHD` (`DrUccADHD_ALL_1000_R3`, `v158.0.0`, `DRIFT-154` · Second 1,000-Study Single-Suite & Molecular Resilience Atlas 100.0 Milestone)

- **Scope & Verification:** `+1,000` studies (`DrUccADHD001`–`DrUccADHD1000` across `10` Waves `W1`–`W10`, `100` Tracks `T01`–`T100`, `10` Super-Domains `SD01`–`SD10`, and `6,000` orthogonal empirical sub-claims), bringing the repository to **`11,743` studies across `159` suites (`11,569 S1_GOLD`)**; certified **`754 A+ / 128 A / 7 B / 111 D`** (`1,000/1,000 S1_GOLD`; source `772 A+ / 110 A / 7 B / 111 D`; `18` wave-end packaging, AST-governance & T100 capstone studies `DrUccADHD100`, `200`, `299`, `399`, `499`, `599`, `699`, `799`, `899`, `991`–`999` decoupled `A+ -> A`, preserving all `111/1,000` honest `Tier D` falsification firewalls including macro-wave capstones `300`–`1000`).
- **Key Scientific & Methodological Highlights:** All `11/11` `enter-genomics` packages (`BAR_INCREMENT == 0`) + `enter-mol v1.0.0` (`ENTER-MOL-Λ7` + `TRACE 3.0` + `Interval Pareto 3.0`), `3` live human NCBI GEO cohorts (`GSE53987` N=205 post-mortem human brain BA46/Striatum/Hippocampus, `GSE52889` ADHD methylphenidate response, `GSE205129` ADHD WBC), `36` PubChem × `B3DB` CNS drugs (`amphetamine, methylphenidate` certainly non-dominated), `359` MyGene.info GRCh38/UniProt/Reactome genes, `28` EBI GWAS Catalog v2 ADHD studies, `60` ChEMBL 37 targets (`12,423` rows), `112` PDB structures, `4,000`-pair quad-layer null firewall (`FPR = 0.0585`), and non-circular quadruple CV (`100-Track LOTO AUROC = 0.8921`, `Disjoint-Chr LOCO AUROC = 0.8968`, `LINK-25 Precision@25 = 100%`).
- **Hardening & Seals:** Container `/working_dir` path remediated to env/repo-relative resolution (`src/suite_drucc_adhd/run_drucc_adhd_all_1000_r3.py`), `0` bare asserts (`KIS-26`), `0` `/tmp/` or `/dev/shm/` leaks, `1,000` individual strict RFC-8259 study JSONs + `6,000` `enter-connections` claims JSONL + `14`-table SQLite KG + `8` 300-DPI figures, `1,016` quad-alias Merkle-sealed artifacts (`results/DrUccADHD/`, `src/suite_drucc_adhd/verify_drucc_adhd_all_1000_r3.py`), `docs/AUDIT_DrUccADHD_ALL_1000_R3_v158.md`.

## Suite `SymMap` 501–1000 (`SymMap_501_1000_R3`, `v157.0.0`, `DRIFT-153` · First 1,000-Study Single-Suite Millennium Milestone)

- **Scope & Verification:** `+500` studies (`symmap501`–`symmap1000`) expanding Suite `SymMap` to **`1,000/1,000 S1_GOLD` (`822 A+ / 48 A / 130 D`)** — the first single suite in `enter-conjectures` to reach `1,000` studies; `SymMap_501_1000_R3` certified **`419 A+ / 13 A / 68 D`** (source `432/0/68`; `13` macro-wave/T100 governance & capstone studies `symmap600`, `700`, `800`, `900`, `991`–`998`, `1000` decoupled `A+ -> A`, preserving honest `Tier D` control `symmap999` and `67` other empirical falsifications).
- **Key Scientific & Methodological Highlights:** `2,000` 4-axis subclaims (`ENTER-KIS` claims JSONL), `2,226` PubChem PUG-REST hydrated SymMap v2.0 blood ingredients, `653`-compound `enter-mol v1.0.0` atlas, `10` super-domains across `50` tracks (`T51`–`T100`), `3`-cohort `1,500`-pair null firewall, quadruple zero-leakage CV + Mondrian conformal calibration, `enter-genomics` Coloc vs. MR triangulation, and `enter-conjectures` KG link-precision cross-validation (`10` publication-grade figures).
- **Hardening & Seals:** `0` bare asserts (`KIS-26`), `0` `/tmp/` leaks, `0` `/dev/shm/` leaks, `506/506` strict RFC-8259 JSONs, `516` quad-alias Merkle-sealed artifacts (`results/SymMap_501_1000/`, `src/suite_symmap_501_1000/verify_symmap_501_1000_r3.py`), `docs/AUDIT_SymMap_501_1000_R3_v157.md`.

## Suite `ENeuro` W10–W12 (`ENeuro_W10_W12_71_100_R1`, `v156.0.0`, `DRIFT-152` · Century 100-Study Neural-Molecular Milestone)

- **Scope & Verification:** `+30` studies (`ENeuro71`–`ENeuro100`) expanding Suite `ENeuro` to **`100/100 S1_GOLD` (`71 A+ / 13 A / 9 B / 7 D`)**; W10–W12 certified **`22 A+ / 2 A / 4 B / 2 D`** (source `23/1/4/2`; century master-atlas capstone `ENeuro100` decoupled `A+ -> A`, matching `ENeuro22`, `ENeuro36`, `ENeuro52`, `ENeuro70`; `2` new honest `Tier D` falsifications preserved: `ENeuro92`, `ENeuro94`).
- **Key Scientific & Methodological Highlights:** Cross-species THINGS-MEG & Hankel IBCI, lifespan DP-pCASL BBB & B3DB censored MLE, GPL4611 KCC2 switch & Visium tFUS-BBB, 7T 250µm QSM ferroptosis & MNI CVR delay, `34`-PDB Cryo-EM Kabsch RMSD/TM-score atlas, `24`-drug full-denominator FAERS + CP tensor, `HYP-EC-0039`–`HYP-EC-0053` `enter-conjectures` v154 bridge triangulation, `5,000`-pair quad-domain null firewall, `12`-wave e-process, and quadruple zero-leakage OOF CV / Mondrian conformal / TRACE 3.0 `8/8` offline replay.
- **Hardening & Seals:** `0` bare asserts (`KIS-26`), `14` `/tmp/` path leaks scrubbed (`ENEURO_W10_WORK_ROOT` / repo-relative), `0` `/dev/shm/` leaks, `55` quad-alias Merkle-sealed artifacts (`results/ENeuro_W10_W12/`, `src/suite_eneuro_w10_w12/verify_eneuro_w10_w12_r1.py`), `docs/AUDIT_ENeuro_W10_W12_71_100_R1_v156.md`.

## Suite `ENeuro` (`ENeuro_ALL_01_70_R2`, `v155.0.0`, `DRIFT-151` · 70-Study Pan-Species Neural-Molecular & Atlas 96/97 Link-Prediction Suite)

- **Scope & Verification:** `70/70 S1_GOLD` (`49 A+ / 11 A / 5 B / 5 D`; source `52/8/5/5` with `3` unified master-atlas/certification capstones `ENeuro36`, `ENeuro52`, `ENeuro70` decoupled `A+ -> A`, matching upstream `ENeuro22` `Tier A`; `5` honest `Tier D` falsifications preserved: `ENeuro15`, `ENeuro25`, `ENeuro27`, `ENeuro31`, `ENeuro48`).
- **Key Scientific & Methodological Highlights:** `210` subclaims (`93` supported), `13` tier upgrades vs R1 (`0` regressions), `5` targeted live rescues (`ENeuro09`, `61`, `66`, `67`, `69`), `3,639`-spot Visium DLPFC 151673 laminar atlas, `40`-PDB Cryo-EM Kabsch/TM-score + `16` ChEMBL, `18`-drug FAERS full-denominator + `6` ClinicalTrials.gov, `3,500`-pair quad-domain null firewall, `70`-step Ville e-process (`2.91e10`, `p=3.43e-11`, `bar_increment=0`), and Atlas 96.0 link-prediction cross-validation (`812` connections scanned, `LINK-25` `100%` precision@5/10/25%).
- **Hardening & Seals:** `0` bare asserts (`KIS-26`), `7` `/tmp/` path leaks scrubbed (`ENEURO_WORK_ROOT` / repo-relative), `0` `/dev/shm/` leaks, `0` AST 4-linter violations, `91` quad-alias Merkle-sealed artifacts (`src/suite_eneuro/verify_eneuro_r2.py`), `docs/AUDIT_ENeuro_ALL_01_70_R2_v155.md`.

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

### 5.2 Release History & Forensic Audit Trail (`v1.0.0`–`v159.0.0`)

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
