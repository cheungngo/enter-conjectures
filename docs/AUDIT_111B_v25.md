# Programme EC-2026 Suite `111B` Forensic Audit & Upgrade Ledger (`v25.0.0`)

**Suite**: `111B` (`v2.0.0`, `ENTER-SIS 4.4`, 12 studies: `111BvA`–`111BvL`, schizophrenia `SCZ-19`–`SCZ-30` public-data hydration scaffold & preflight adjudication)
**Grader Release**: `enter-conjectures-grader v2.9.0` (545 studies, 26 suites, 286 new v11–v25 studies, 168 conjectures, 29 Atlas v9.0 targets, 19 drift audits)

## Upgrades Applied (`B11-1`–`B11-6` + `DRIFT-19`)

1. **`B11-1` (Package Namespacing & Strict Portability)**:
   - Packaged all 3 Suite `111B` modules (`__init__.py`, `core_111b.py`, `studies_111b.py`) under `src/enter_conjectures/suite_111b/` with zero hardcoded container, `/tmp/`, or Colab Drive paths and strict RFC 8259 `allow_nan=False`.
2. **`B11-2` (Notebook Portability & Dual-Schema SHA-256 Manifest)**:
   - Scrubbed hardcoded `/content/drive` & `MyDrive` paths in `notebooks/Programme_111B_12Studies.ipynb` Cells 0–1 in favor of `$EC2026_111B_CACHE_DIR` & `$EC2026_RESULTS_DIR` and AST-verified all 12 cells.
   - Rebuilt `results/111B/SHA256_MANIFEST.json` with dual-schema `files` (parent-relative list) + `sha256` (repo-root relative map) sealing all 18 result & config files.
3. **`B11-3` (Expanded Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Adapted all 4 original zero-bare-assert tests in `tests/test_suite_111b.py` to `enter_conjectures.suite_111b` & `results/111B/` and added 3 regression tests covering `B11-1` portability, `B11-2` notebook AST & dual-schema manifest, and the unified CLI (`7` Suite `111B` tests total).
4. **`B11-4` (Honest Staged-Only Grading in `enter-conjectures-grader v2.9.0` + `DRIFT-19`)**:
   - Added `_extract_111b` (12 studies: `111BvA`–`111BvL`), faithfully setting `has_live_data=False` and `explicit_missing_modality_only=True` for all 11 `PREFLIGHT_PENDING_HYDRATION` studies (`111BvA`–`111BvK`) so the grader strictly enforces `S5_STAGED_ONLY` / Tier `M` with zero evidence inflation, plus 12 `SCZ-19`–`SCZ-30` conjectures (`111B-H01`–`111B-H12`) and `DRIFT-19` in `atlas_adjudicator.py`.
5. **`B11-5` & `B11-6` (Unified CLI & Comprehensive `README.md` `v25.0.0` Synchronization)**:
   - Added `studies/111B_run_suite.py` (`summary` and `verify` modes) and synchronized every section of `README.md` with 0 broken links.
