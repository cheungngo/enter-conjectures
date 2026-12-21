# Audit & Upgrade Report: Suite `105A` vNext (`v29.0.0`, `enter-conjectures-grader v2.14.0`)

**Suite:** `105A` — Open-Access Trans-Diagnostic Glial Redox–Glutamate Spatial Program (`105AvA v7.0`, `105AvB v5.0`, `105AvC v6.0`, `105AvD v7.0`, `105AvE v7.0`)  
**Governance:** `ENTER-SIS 4.4`, `cheungngo/enter-genomics v0.10.0` (`enter_core v2.1.0`), `PUBLIC_DATA_ONLY = True`, `BAR_INCREMENT = 0`, `zero_imputed_missingness = False`

## Fixes & Upgrades Applied (`Fix A105-1` – `Fix A105-6` & `DRIFT-24`)

1. **`Fix A105-1` (Package & Script Hardening — `src/enter_conjectures/suite_105a/`)**:
   - Packaged all 8 modules (`__init__.py`, `enter_sis44_runtime.py`, `105AvA_v7.py`–`105AvE_v7.py`, `generate_105a_figures.py`).
   - Scrubbed all hardcoded `/tmp/` and `/content/drive/MyDrive` paths in favor of portable env-overridable repo-relative defaults (`STUDY_105A_CACHE_DIR`, `STUDY_105A_OUT_DIR`, `STUDY_105A_FIG_DIR`, `ENTER_CORE_SRC`).
   - Replaced all 5 bare `assert p.exists()` statements across `105AvA_v7.py`–`105AvE_v7.py` with explicit `FileNotFoundError` guards so runtime validation cannot be stripped under `python3 -O`.
   - Enforced strict RFC 8259 `allow_nan=False` on every `json.dump`/`json.dumps` call across `enter_sis44_runtime.py` and all 5 arm scripts.
2. **`Fix A105-2` (Results, 300-DPI Figures & Dual-Schema SHA-256 Manifest)**:
   - Installed all 32 Suite `105A` result CSVs, JSON ledgers, and `ENTER-EXECUTION-WITNESS/1.0` files in `results/105A/` plus 6 300-DPI PNG figures in `results/105A/figures/`.
   - Sealed all **38 files (6 figures)** in dual-schema `results/105A/SHA256_MANIFEST_105A.json`.
3. **`Fix A105-3` (Portable Notebook & Unified CLI)**:
   - Scrubbed all `/content/drive/MyDrive` and `/tmp/` paths, enforced `allow_nan=False`, and eliminated bare `assert`s across all 16 cells of `notebooks/Programme_105A_5Studies.ipynb` (AST-verified).
   - Added `studies/105A_run_suite.py` (`verify`, `summary`, `run --arm ...`).
4. **`Fix A105-4` (Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Upgraded `tests/test_suite_105a.py` to 12 repo-relative, zero-bare-assert tests (7 upgraded original tests + 5 new portability/manifest/CLI/grader regression tests) passing under both `pytest` and `python3 -O -m pytest`.
5. **`Fix A105-5` (`enter-conjectures-grader v2.14.0` & `DRIFT-24`)**:
   - Added `_extract_105a` (5 studies) and `DRIFT-24` to `enter-conjectures-grader v2.14.0`, ran live grading across all **597 studies / 30 suites / 246 conjectures / 29 Atlas v9.0 targets / 24 drift audits**, and updated `pyproject.toml`, `src/enter_conjectures/__init__.py`, and `integration/enter_ec.lock.json` to `v29.0.0`.
6. **`Fix A105-6` (Documentation & README Rewrite)**:
   - Installed `docs/Programme_105A_Master_Summary.md`, `docs/AUDIT_105A_v29.md`, and updated `README.md` across every section with 0 broken relative links.
