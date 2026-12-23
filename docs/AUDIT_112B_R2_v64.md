# Forensic Audit & Upgrade Report — Suite `112B-R2` (`enter-conjectures v64.0.0`, `DRIFT-59`)

- **Suite**: `112B-R2` — Cross-Ancestry Cardio-Renal, Gut–Kidney–Brain, Structural Pharmacology & Toxicological Atlas of Non-Nutritive Sweeteners (`17` live open-access studies `112Bv0` + `112BvA`–`112BvP`, `11,760`-slot `NNSLedger v2.1` [`7` compounds × `60` targets × `28` dimensions], `16` hypotheses `H25`–`H40`, `12` 300-DPI PNG + vector SVG figure pairs, `44` sealed files).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Grader Integration**: `enter-conjectures-grader v2.49.0` (`DRIFT-59`, `1,199` studies across `62` suites).

## Forensic Defects Identified & Resolved (`C112B-1`–`C112B-6`)

| ID | Defect / Finding | Resolution in `v64.0.0` |
|---|---|---|
| `C112B-1` | Flat `src/` imports (`enter_112b_common`), hardcoded container paths in `enter_112b_common.py` & `step7_package_deliverables.py`, and top-level import-time `mkdir` calls | Packaged 8 modules into `src/enter_conjectures/suite_112b/` with package-qualified imports, repo-root / `tempfile.gettempdir()` defaults, and lazy `ensure_dirs()`. |
| `C112B-2` | Hardcoded container paths across all 8 code cells of `Programme_112B_17Studies.ipynb` | Rewrote notebook cells to resolve `EC2026_REPO_ROOT` / `Path.cwd()` and invoke `enter_conjectures.suite_112b` modules & dual-mode `pytest` portably (all cells AST-verified). |
| `C112B-3` | `SHA256_MANIFEST_112B.json` had `files` list without `sha256` dict lookup & `entries`/`n_files` fields | Upgraded to full dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files` + `entries` + `sha256` dict + `n_files=44`, `44/44` verified). |
| `C112B-4` | Three raw control-character LaTeX escape typos (`\binom`, `\times`, `\text`) in `programme_112b_master_summary.md` | Corrected all three LaTeX formulas cleanly in `docs/Programme_112B_Master_Summary.md`. |
| `C112B-5` | No repository-level CLI under `studies/` and no Suite `112B` extractor or drift record in Grader `v2.48.0` | Added `studies/112B_run_suite.py` (`--verify`, `--summary`, `run`), added `_extract_112b` (17 studies) + `112B` in `__suites__` / `NEW_SUITES_V11_TO_V19`, and logged `DRIFT-59` in Grader `v2.49.0`. |
| `C112B-6` | Test path hardcoded in `test_programme_112b_r2.py` | Installed repo-relative `tests/test_suite_112b.py` (7 original dual-mode tests + 2 portability/notebook/manifest/grader tests = `9/9` dual-mode PASS, `665/665` repo-wide). |
