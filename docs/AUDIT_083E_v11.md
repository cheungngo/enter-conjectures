# Programme EC-2026 — Suite `083E` Forensic Audit & Upgrade Report (`v11.0.0`)

## Summary
- **Repository**: `cheungngo/enter-conjectures` **`v11.0.0`** (Molecular Resilience Atlas 11.0 — **271 studies across 12 suites**)
- **Suite Incorporated**: **`083E`** (`083EvA`–`083EvL`, 12 evidence-resolved public-database longevity studies, 4 300-DPI figures, **98** SHA-256 verified files)
- **Prior Studies Preserved Untouched**: 259 (`146` legacy + `34` v8 `-entergeno` + `59` v9 crosswalk `-entergeno` + `20` Suite `108I`)

## Forensic Upgrades Applied (`E1`–`E4`)
| Fix ID | Target | Issue Identified in Raw Archive | v11.0.0 Upgraded Outcome |
| :--- | :--- | :--- | :--- |
| **E1** | 12 scripts, 7 JSONs & Notebook | Hardcoded personal `/content/drive/MyDrive/Dr Uccello/00_Studies` and `/tmp/` paths across 12 scripts, 0 result JSONs, and monolithic 1.1 MB notebook. | Scrubbed all personal/container paths across all 12 packaged scripts and 0 JSONs; built clean, portable, AST-verified `notebooks/Programme_083E_12Studies.ipynb`. |
| **E2** | All 12 `083EvA`–`083EvL` scripts | 54/60 `json.dump`/`dumps` calls lacked `allow_nan=False`. | Injected strict RFC 8259 `_enter_sanitize_json` + `_enter_json_dump(s)(..., allow_nan=False)` across all 12 packaged modules and verified every JSON under `results/083E/`. |
| **E3** | `083EvK` (3 CSVs + calib) & `083EvL` (2 CSVs) | 4 0-byte empty CSVs crashed `pd.read_csv()` (`EmptyDataError`); 2 tables had unannotated all-`NaN` columns. | Replaced the 4 0-byte CSVs with parseable typed `bot_MISS` schema CSVs (`zero_imputed=False`) and annotated the 2 all-`NaN` tables with `bot_MISS_reason` columns. |
| **E4** | Packaging, CLI & Provenance | Non-importable digit-prefixed `scripts_v3/083Ev*.py` filenames; manifest predated `E1`–`E3`. | Packaged as importable `src/enter_conjectures/suite_083e/study_083EvA.py`–`study_083EvL.py`, added `studies/083E_run_suite.py`, recomputed `results/083E/SHA256_MANIFEST_083E.json` (98 files), and added `TestSuite083Ev11`. |
