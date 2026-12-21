# Programme EC-2026 Suite `110D` Forensic Audit & Upgrade Ledger (`v23.0.0`)

**Suite**: `110D` (Revision `110D-R2`, `ENTER-SIS 4.4`, 13 studies: `110Dv0` preflight + `110DvA`–`110DvL`, ALS/FTD/MND open-access genomics & 14 Study-`075_MND` claim closures)
**Grader Release**: `enter-conjectures-grader v2.7.0` (520 studies, 24 suites, 261 new v11–v23 studies, 144 conjectures, 29 Atlas v9.0 targets, 17 drift audits)

## Upgrades Applied (`D10-1`–`D10-6` + `DRIFT-17`)

1. **`D10-1` (Portability & Strict RFC 8259 JSON)**:
   - Removed the hardcoded sandbox container fallback path in `src/enter_conjectures/suite_110d/fetch_data.py` (redirected to portable repo-relative `results/110D`).
   - Replaced hardcoded `/tmp/enter-genomics/src` paths in `governance.py` and `stats_engine.py` with `$ENTER_GENOMICS_SRC` / `tempfile.gettempdir()`.
   - Enforced `allow_nan=False` on `json.dumps(out, allow_nan=False)` in `study_110dv_trans.py` and rewrote intra-package imports to `enter_conjectures.suite_110d`.
2. **`D10-2` (Notebook Portability & Dual-Schema SHA-256 Manifest)**:
   - Replaced hardcoded `/tmp/enter-genomics` in `notebooks/Programme_110D_12Studies.ipynb` Cell 2 with portable `$ENTER_GENOMICS_DIR` / `tempfile.gettempdir()` and AST-verified all 14 cells.
   - Rebuilt `results/110D/SHA256_MANIFEST_110D.json` with dual-schema `files` (parent-relative list) + `sha256` (repo-root relative map) sealing all 66 result & config files.
3. **`D10-3` (Expanded Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Adapted all 7 original zero-bare-assert tests in `tests/test_suite_110d.py` to the `enter_conjectures.suite_110d` namespace and added 3 regression tests covering `D10-1` portability/RFC 8259, `D10-2` notebook AST & dual-schema manifest, and the unified CLI (`10` Suite `110D` tests total).
4. **`D10-4` (Native `enter-conjectures-grader v2.7.0` Integration + `DRIFT-17`)**:
   - Added `_extract_110d` (13 studies), 12 Suite `110D` conjectures (`110D-H01`–`110D-H12`), `"110D"` in `schemas.py` & `cli.py`, and `DRIFT-17` in `atlas_adjudicator.py`, then ran `studies/run_grader.py run` live.
5. **`D10-5` (Unified CLI & Lockfile Sync)**:
   - Added `studies/110D_run_suite.py` (`summary` and `verify` modes) and updated `pyproject.toml`, `src/enter_conjectures/__init__.py`, and `integration/enter_ec.lock.json` to `v23.0.0`.
6. **`D10-6` (Comprehensive `README.md` `v23.0.0` Synchronization)**:
   - Updated every section of `README.md` (YAML frontmatter, top Suite `110D` section with 13-study & 14-claim tables, Section 1.2 pytest count `211/211`, Section 2 24-suite registry `520` studies, Section 5.1 Grader `v2.7.0` matrix, Section 6 CLI matrix, and Section 8 provenance ledger) with 0 broken links.
