# Forensic Audit & Upgrade Report — Suite `112C-R1` (`enter-conjectures v66.0.0`, `DRIFT-61`)

- **Suite**: `112C-R1` — Next-Generation Non-Nutritive Sweetener Bioinformatics & Genomics Atlas (`33` live open-access studies `112Cv0` + `112CvA`–`112CvAF`, `8` tracks + governance, `47,520`-slot `NNSLedger v3.0` [`11` compounds × `120` anchors × `36` dimensions], `32` preregistered hypotheses `H41`–`H72`, `12` paradoxes `PRX-05`–`PRX-16`, `20` 300-DPI PNG + vector SVG figure pairs, `78` sealed files).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `UNMEASURED_AS_REFUTED=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Grader Integration**: `enter-conjectures-grader v2.51.0` (`DRIFT-61`, `1,232` studies across `63` suites).

## Forensic Defects Identified & Resolved (`C112C-1`–`C112C-5`)

| ID | Defect / Finding | Resolution in `v66.0.0` |
|---|---|---|
| `C112C-1` | Flat `src/` imports (`enter_112c_common`), hardcoded sandbox paths in `enter_112c_common.py` and `step6_package_112c.py`, and top-level import-time `OUTPUT_DIR.mkdir` in `step6_package_112c.py` | Packaged all 7 modules into `src/enter_conjectures/suite_112c/` with package-qualified imports, `EC2026_REPO_ROOT` / `tempfile.gettempdir()` defaults, lazy `ensure_dirs()`, and moved `OUTPUT_DIR.mkdir` inside `main()`. |
| `C112C-2` | Hardcoded sandbox and cache paths in Cell 03 of `Programme_112C_33Studies.ipynb` | Scrubbed Cell 03 to resolve `EC2026_REPO_ROOT` / `Path.cwd()` and `tempfile.gettempdir()` portably; AST-verified all 18 cells with zero bare asserts and zero forbidden paths. |
| `C112C-3` | `SHA256_MANIFEST_112C.json` had list-only `files` without dual-schema `entries` list, `sha256` lookup dict, `n_files`, and `suite` fields | Upgraded to full dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files` + `entries` + `sha256` dict + `n_files=78` + `suite="112C"`, `78/78` verified). |
| `C112C-4` | No repository-level CLI under `studies/` and no Suite `112C` extractor or drift record in Grader `v2.50.0` | Added `studies/112C_run_suite.py` (`--verify`, `--summary`, `run`), added `_extract_112c` (33 studies) + `"112C"` in `__suites__` / `NEW_SUITES_V11_TO_V19`, and logged `DRIFT-61` in Grader `v2.51.0`. |
| `C112C-5` | Standalone test path resolution in `test_programme_112c_r1.py` | Installed repo-relative `tests/test_suite_112c.py` (8 original dual-mode tests + 2 portability/notebook/manifest/grader tests = `10/10` dual-mode PASS). |
