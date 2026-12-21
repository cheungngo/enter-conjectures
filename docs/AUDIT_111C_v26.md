# Programme EC-2026 Suite `111C` Forensic Audit & Upgrade Ledger (`v26.0.0`)

**Suite**: `111C` (Revision `111C-R1`, `ENTER-SIS 4.4`, 17 studies: `111Cv0` + `111CvA`–`111CvP`, 48 frozen modules `M01`–`M48`, 12 integrated axes `MR01`–`MR12`, 30 result-dependent claims `111C-H01`–`111C-H30`, 32 300-DPI figures, all 18 `111C-AUDIT-01`–`111C-AUDIT-18` enforced)
**Grader Release**: `enter-conjectures-grader v2.10.0` (562 studies, 27 suites, 303 new v11–v26 studies, 198 conjectures, 29 Atlas v9.0 targets, 20 drift audits)

## Upgrades Applied (`C11-1`–`C11-6` + `DRIFT-20`)

1. **`C11-1` (Portability & Strict RFC 8259 JSON)**:
   - Removed hardcoded sandbox container paths in `src/enter_conjectures/suite_111c/core_111c.py` and `fetch_data.py` (redirected to `$SUITE_111C_WORK_DIR` / repo-relative `results/111C`).
   - Enforced `allow_nan=False` on all 3 file-writing `json.dumps` calls in `fetch_data.py` and namespaced all 8 modules under `enter_conjectures.suite_111c`.
2. **`C11-2` (Notebook Portability & Dual-Schema SHA-256 Manifest)**:
   - Scrubbed hardcoded `/content/drive`, `MyDrive`, and embedded container workspace paths in `notebooks/Programme_111C_17Studies.ipynb` Cells 0, 1, and 3, and AST-verified all 8 cells.
   - Built dual-schema `results/111C/SHA256_MANIFEST_111C.json` (`files` list + `sha256` repo-root map) sealing all 54 result, Parquet, GraphML, and 32 PNG figure files alongside `SHA256SUMS.txt`.
3. **`C11-3` (Expanded Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Adapted all 6 original zero-bare-assert tests in `tests/test_suite_111c.py` to `enter_conjectures.suite_111c` and added 3 regression tests for `C11-1` portability/RFC 8259, `C11-2` notebook AST & dual-schema manifest, and the unified CLI (`9` Suite `111C` tests total).
4. **`C11-4` (Native `enter-conjectures-grader v2.10.0` Integration + `DRIFT-20`)**:
   - Added `_extract_111c` (17 studies: `111Cv0` + `111CvA`–`111CvP`), all 30 Suite `111C` claims (`111C-H01`–`111C-H30`), `"111C"` in `schemas.py` & `cli.py`, and `DRIFT-20` in `atlas_adjudicator.py`, then ran `studies/run_grader.py run` live.
5. **`C11-5` & `C11-6` (Unified CLI & Comprehensive `README.md` `v26.0.0` Synchronization)**:
   - Added `studies/111C_run_suite.py` (`summary` and `verify` modes) and updated every section of `README.md` with 0 broken links.
