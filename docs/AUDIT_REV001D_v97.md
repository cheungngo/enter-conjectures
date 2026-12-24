# Forensic Audit & Hardening Report — Suite `REV001D` (`v97.0.0`, `DRIFT-91`)

- **Release:** `v97.0.0` (`Molecular Resilience Atlas 39.0`, `1,884` studies across `88` suites)
- **Grader Version:** `enter-conjectures-grader v2.81.0` (`DRIFT-91` RESOLVED)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 1.0 + EC-2026` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`)

## 1. Incoming Pipeline Defects Found & Fixed (`DRIFT-91`)

1. **Bare `assert` statements (6 fixed across 2 modules):**
   - `src/enter_conjectures/suite_rev001d/rev001d_core.py` (lines 49, 85, 167): replaced bare `assert` invariants on `ANCHORS_72`, `NOC_PUBLIC72`, and `DIMS_64` with explicit `ValueError` checks so runtime validation persists under `python3 -O`.
   - `src/enter_conjectures/suite_rev001d/run_tracks_11_to_12_and_figures.py` (lines 385, 444, 672): replaced bare `assert` invariants on the 40-paradox ledger, 9,216-slot atlas, and 160-hypothesis ledger with explicit `ValueError` checks.
2. **Hardcoded container paths (2 scrubbed):**
   - `src/enter_conjectures/suite_rev001d/build_rev001d_deliverables.py`: replaced hardcoded `/working_dir/c_a60bc8da83f40eeb/...` paths with env-configurable `REV001D_OUT_ROOT` defaulting to `tempfile.gettempdir()`.
3. **Structured per-study JSONs, `ENTER-KIS 1.1` claims, and dual-schema SHA-256 manifest:**
   - Materialized 79 strict RFC-8259 per-study JSON records (`results/REV001D/studies/REV001Dv0_results.json`–`REV001DvBZ_results.json`) directly from live `track01_summary.json`–`track12_summary.json` and `REV001DvBZ_160_hypothesis_ledger.csv`.
   - Upgraded all 343 `atomic_claims.jsonl` records into `ENTER-KIS 1.1` (`results/REV001D/REV001D_enter_connections_claims.jsonl`).
   - Sealed all 152 files in `results/REV001D/` under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_REV001D.json` + `sha256_manifest.json`).

## 2. Verification Summary

- `studies/REV001D_run_suite.py --verify`: `79` studies + `152` SHA-256 entries VERIFIED (`0` mismatches).
- AST audit of `src/enter_conjectures/suite_rev001d/`: `0` bare `assert`s, `0` forbidden container paths.
- `notebooks/Programme_REV001D_79Studies.ipynb`: `6` cells, `0` bare `assert`s, `0` forbidden paths, strict RFC-8259 JSON.
