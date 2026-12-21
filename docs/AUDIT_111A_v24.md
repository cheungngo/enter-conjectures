# Programme EC-2026 Suite `111A` Forensic Audit & Upgrade Ledger (`v24.0.0`)

**Suite**: `111A` (Revision `111A-R2`, `ENTER-SIS 4.4`, 13 studies: `111Av0` preflight + `111AvA`–`111AvL`, schizophrenia sex-dependent bioenergetics, estrogen receptor signaling, XCI, and ER $\text{Ca}^{2+}$ homeostasis; 18 `SCZ-01`–`SCZ-18` claim closures)
**Grader Release**: `enter-conjectures-grader v2.8.0` (533 studies, 25 suites, 274 new v11–v24 studies, 156 conjectures, 29 Atlas v9.0 targets, 18 drift audits)

## Upgrades Applied (`A11-1`–`A11-6` + `DRIFT-18`)

1. **`A11-1` (Portability & Strict RFC 8259 JSON)**:
   - Removed hardcoded sandbox container paths in `src/enter_conjectures/suite_111a/core_111a.py` (`WORK_DIR`, `REPO_ENTER_GENOMICS`) and `fetch_data.py` (`WORK_DIR`), replacing them with `$EC2026_111A_WORK_DIR` / `$ENTER_GENOMICS_SRC` / repo-relative defaults.
   - Enforced `allow_nan=False` on `json.dumps(manifest, indent=2, allow_nan=False)` in `fetch_data.py` and namespaced all 8 modules under `enter_conjectures.suite_111a`.
2. **`A11-2` (Notebook Portability & Dual-Schema SHA-256 Manifest)**:
   - Removed hardcoded `/content/drive` & `MyDrive` paths in `notebooks/Programme_111A_13Studies.ipynb` Cells 0–1 in favor of `$EC2026_111A_CACHE_DIR` & `$EC2026_RESULTS_DIR` and AST-verified all 18 cells.
   - Rebuilt `results/111A/SHA256_MANIFEST_111A.json` with dual-schema `files` (parent-relative list) + `sha256` (repo-root relative map) sealing all 77 result, figure (20 PNGs), and config files.
3. **`A11-3` (Expanded Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Adapted all 6 original zero-bare-assert tests in `tests/test_suite_111a.py` to `results/111A/` and added 3 regression tests for `A11-1` portability/RFC 8259, `A11-2` notebook AST & dual-schema manifest, and the unified CLI (`9` Suite `111A` tests total).
4. **`A11-4` (Native `enter-conjectures-grader v2.8.0` Integration + `DRIFT-18`)**:
   - Added `_extract_111a` (13 studies), 12 Suite `111A` conjectures (`111A-H01`–`111A-H12`), `"111A"` in `schemas.py` & `cli.py`, and `DRIFT-18` in `atlas_adjudicator.py`, then ran `studies/run_grader.py run` live.
5. **`A11-5` (Unified CLI & Lockfile Sync)**:
   - Added `studies/111A_run_suite.py` (`summary` and `verify` modes) and updated `pyproject.toml`, `src/enter_conjectures/__init__.py`, and `integration/enter_ec.lock.json` to `v24.0.0`.
6. **`A11-6` (Comprehensive `README.md` `v24.0.0` Synchronization)**:
   - Updated every section of `README.md` (YAML frontmatter, top Suite `111A` section with 13-study table, Section 1.2 pytest count `220/220`, Section 2 25-suite registry `533` studies, Section 5.1 Grader `v2.8.0` matrix, Section 6 CLI matrix, and Section 8 provenance ledger) with 0 broken links.
