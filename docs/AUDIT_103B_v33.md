# Forensic Audit & Hardening Report — Suite `103B` (`v5.0.0`, `enter-conjectures v33.0.0`)

**Governance Contract**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=true`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`, `MISSING_AS_ZERO=false`, `BAR_INCREMENT=0`, `DONOR_LEVEL_INFERENCE=true`)
**Grader Release**: `enter-conjectures-grader v2.18.0` (`659` studies across `34` suites, `400` new `v11–v33` studies, `342` sub-study conjectures, `29` Atlas v9.0 targets, `28` drift audits `DRIFT-01`–`DRIFT-28`)

## 1. Suite `103B` Inventory (7 Studies)

| Study ID | Legacy Lineage | Primary Focus | Preflight Status in Repo Archive | Grader `v2.18.0` Grade |
| :--- | :--- | :--- | :--- | :--- |
| `103BvA` | Study 1 v2 → v3 | Dose- & tissue-stratified Montelukast L1000 reversal vs. 4 GEO AD cohorts | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |
| `103BvD` | Study 4 v3 → v4 | 4-cohort GPL570 AD endotyping (`n=111`), bootstrap Jaccard `0.8504`, MixedLM & 6-gene LOCO | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |
| `103BvE` | Study 5 v2 → v3 | OpenFDA FAERS (2004–2026) neuropsychiatric disproportionality & Fluticasone control | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |
| `103BvF` | 103F v3.1 → v3.2 | 451,594-cell Skin Atlas (`E-MTAB-8142`), `resolve_true_patient_donor_col_v32()` FACS fix | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |
| `103BvG` | 103G v3.1 → v3.2 | 5-cohort GPL570 cross-drug rescue engine & Stratum 12-node circuit | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |
| `103BvH` | 103H v4 → v5 | 3-cohort RNA-seq zero-shot external validation (`GSE121212`, `GSE157194`, `GSE193309`) | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |
| `103BvI` | 103I v3 → v4 | Host–*S. aureus* permissiveness, `DEFB1`/`DEFB4A` divergence & 3-cohort PDE4–LEKTI meta | `PREFLIGHT_READY_FOR_COLAB_EXECUTION` | `S5_STAGED_ONLY` / Tier `M` |

## 2. Forensic Fixes (`B103-1`–`B103-6` & `DRIFT-28`)

1. **`B103-1` — Package Hardening (`src/enter_conjectures/suite_103b/`)**: Packaged 10 AST-valid modules (`__init__.py`, `core_103b.py`, `registry_103b.py`, `study_103Bv{A,D,E,F,G,H,I}_upgraded.py`), scrubbed all hardcoded `/content/drive` paths, normalized package-relative imports, enforced strict RFC-8259 `allow_nan=False` across all `json.dump()` calls (fixing 3 missing calls in `study_103BvF_upgraded.py`), verified zero hardcoded OpenFDA API keys, and added the canonical preflight specification wrapper `study_103BvH_upgraded.py` (since the raw v5.0 ZIP omitted `103BvH`'s standalone script).
2. **`B103-2` — Configs, Results & Dual-Schema SHA-256 Manifest**: Installed `configs/103B/103B_suite_registry_v5.json`, `results/103B/103B_MASTER_SUMMARY.json`, `results/103B/103B_BOT_MISS_LEDGER.csv` (10 explicit `bot_MISS[...]` boundaries), and all 7 `results/103B/103Bv*/103Bv*_summary.json`, replacing the legacy list-only manifest with canonical dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files` + `sha256` maps + `entries` array sealing all 9 artifacts).
3. **`B103-3` — Notebook & Unified CLI**: Scrubbed `/content/drive` paths and Cell 21 bare `assert`s from `notebooks/Programme_103B_7Studies.ipynb` (22 cells / 13 AST-valid code cells) and created `studies/103B_run_suite.py` (`verify`, `summary`, `preflight`).
4. **`B103-4` — Dual-Mode Zero-Bare-Assert Test Suite**: Upgraded `tests/test_suite_103b.py` from 3 to 10 repo-relative dual-mode tests (`python3 -m pytest` & `python3 -O -m pytest`), including live on-disk SHA-256 verification and a unit test verifying `resolve_true_patient_donor_col_v32()` excludes FACS `Enrichment` columns.
5. **`B103-5` — Honest `STAGED_COLAB` Grading (`enter-conjectures-grader v2.18.0`, `DRIFT-28`)**: Because all 7 study JSON summaries in the archive record `PREFLIGHT_READY_FOR_COLAB_EXECUTION` with `outputs_present: []` (empirical Colab execution logs are summarized in `docs/Programme_103B_Master_Summary.md`, but raw CSV/TXT output tables were not serialized in the ZIP), `_extract_103b()` grades all 7 studies honestly as `STAGED_COLAB` / `S5_STAGED_ONLY` / Finding Tier `M` with zero grade inflation.
6. **`B103-6` — Documentation & Zero-Broken-Link README**: Added `docs/Programme_103B_Master_Summary.md`, `docs/AUDIT_103B_v33.md`, and updated `README.md` to `v33.0.0`.
