# Programme EC-2026 Suite `111B` v2.2.0 Forensic Audit & Upgrade Ledger (`v26.1.0`)

**Suite**: `111B` (`v2.0.0` → **`v2.2.0`**, `ENTER-SIS 4.4`, 12 studies: `111BvA`–`111BvL`, 12 claims `SCZ-19`–`SCZ-30`, 12 300-DPI figures, 9 empirical CSV tables, 34 `bot_MISS` witnesses, 39 SHA-256 sealed files)
**Grader Release**: `enter-conjectures-grader v2.11.0` (562 studies, 27 suites, 303 new v11–v26 studies, 198 conjectures, 29 Atlas v9.0 targets, 21 drift audits `DRIFT-01`–`DRIFT-21`)

## Upgrades Applied (`B11-7`–`B11-12` + `DRIFT-21`)

1. **`B11-7` (Package `suite_111b` v2.2.0 & `111BvL` Schema Normalization)**:
   - Upgraded `src/enter_conjectures/suite_111b/` to 4 hardened modules (`__init__.py`, `core_111b.py`, `figures_111b.py`, `studies_111b.py`) with relative package imports, zero hardcoded paths, and strict `allow_nan=False`.
   - Added explicit `"status": "COMPLETED"` to `results/111B/111BvL/111BvL_summary.json` to match `111B_MASTER_SUMMARY.md`.
2. **`B11-8` (Empirical Hydration Results, 12 300-DPI Figures & Dual-Schema SHA-256 Manifest)**:
   - Installed all 6 newly hydrated `COMPLETED_EMPIRICAL` (`E2`) studies (`111BvA`, `111BvE`, `111BvH`, `111BvI`, `111BvJ`, `111BvK`), 4 `E1` metadata/coverage audit studies (`111BvB`, `111BvC`, `111BvD`, `111BvF`), 1 honest `E0` `PREFLIGHT_PENDING_HYDRATION` study (`111BvG`), and `111BvL` (`E2`), plus 12 300-DPI PNG figures, 9 empirical CSVs, and `configs/111B_module_registry_v2.json`.
   - Rebuilt dual-schema `results/111B/SHA256_MANIFEST.json` (`files` list + `sha256` repo-root map) sealing all 39 files.
3. **`B11-9` (Portable AST-Verified Notebook `v2.2.0`)**:
   - Upgraded `notebooks/Programme_111B_12Studies.ipynb` to `v2.2.0` (13 cells), replacing hardcoded Colab Drive mount paths in Cell 1 with `$EC2026_111B_CACHE_DIR` / `$EC2026_111B_RESULTS_DIR` and AST-verifying all code cells.
4. **`B11-10` (Expanded Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Upgraded `tests/test_suite_111b.py` to 8 zero-bare-assert tests covering strict RFC 8259 JSON, governance flags, `canonical_gene` + `wakefield_coloc_abf` + `mr_ivw_egger`, 12 figures + GraphML + 9 `E2` / 3 `E1` claims, 4-module `suite_111b` AST/path check, portable notebook & dual-schema manifest, and CLI runner.
5. **`B11-11` (Integrated `enter-conjectures-grader v2.11.0` + `DRIFT-21`)**:
   - Upgraded `_extract_111b` and `extract_all_conjectures` to grade `111B v2.2.0` dynamically (`E2` empirical studies → `A`/`A+`/`B`, `E1` metadata/coverage audits → `C`, `111BvG` `E0` pending hydration → `M`, `111BvL` → `A`) and added `DRIFT-21` in `atlas_adjudicator.py`.
6. **`B11-12` (Unified CLI & Comprehensive `README.md` `v26.1.0` Synchronization)**:
   - Updated `studies/111B_run_suite.py`, `pyproject.toml`, `src/enter_conjectures/__init__.py`, `integration/enter_ec.lock.json`, and every section of `README.md` with 0 broken links.
