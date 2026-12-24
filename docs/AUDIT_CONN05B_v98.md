# Forensic Audit & Hardening Report — Suite `CONN05B` (`v98.0.0`, `DRIFT-92`)

- **Release:** `v98.0.0` (`Molecular Resilience Atlas 40.0`, `1,893` studies across `89` suites)
- **Grader Version:** `enter-conjectures-grader v2.82.0` (`DRIFT-92` RESOLVED)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`)

## 1. Incoming Pipeline Defects Found & Fixed (`DRIFT-92`)

1. **Hardcoded `/tmp/conn05b_*` paths (13 scrubbed):**
   - `src/enter_conjectures/suite_conn05b/stage1_v0_vA_vB_vC.py` (2), `stage2_vD_vE_vF_vG.py` (2), `stage3_vH_figs_manifest.py` (1), `test_suite_conn05b.py` (1), and `notebooks/Programme_CONN05B_9Studies.ipynb` (7): replaced hardcoded `/tmp/conn05b_*` paths with env-configurable `CONN05B_CACHE_DIR` / `CONN05B_RESULTS_DIR` + `tempfile.gettempdir()` defaults.
2. **Zero bare asserts & strict RFC-8259 JSON verified:**
   - All 5 modules in `src/enter_conjectures/suite_conn05b/` and all 12 cells in `notebooks/Programme_CONN05B_9Studies.ipynb` verified at `0` bare `assert`s and `0` non-RFC8259 constants.
3. **Dual-schema `ENTER-SHA256-MANIFEST/2.0` & `ENTER-KIS 1.1` claims:**
   - Upgraded 8 claims to `results/CONN05B/CONN05B_enter_connections_claims.jsonl` and sealed all 45 files in `results/CONN05B/` under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_CONN05B.json` + `sha256_manifest.json`).

## 2. Verification Summary

- `studies/CONN05B_run_suite.py --verify`: `9` studies + `45` SHA-256 entries VERIFIED (`0` mismatches).
