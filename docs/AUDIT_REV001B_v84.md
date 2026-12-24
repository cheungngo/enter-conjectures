# Forensic Audit & Hardening Report — Suite REV001B (REV001B-R1 v1.0.0, enter-conjectures v84.0.0)

**Suite**: `REV001B` (`REV001B-R1 v1.0.0`, 33 live computational studies: `REV001Bv0` + `REV001BvA`–`REV001BvAF`)  
**Release**: `enter-conjectures v84.0.0` | **Grader**: `enter-conjectures-grader v2.68.0` (`DRIFT-78`) | **Governance**: `ENTER-SIS 4.4` + `ENTER-KIS 1.1`

## Hardening & Debugging Fixes Applied (`R1B-1`–`R1B-6`)

1. **`R1B-1` (Portable Paths & Zero Import-Time `mkdir`)**: Scrubbed all hardcoded `/tmp/`, `/working_dir/`, `/content/`, and `drive/MyDrive` paths from `rev001b_core.py`, `track1_platform_audit.py`–`track5_atlas_grader_figures.py`, and `build_deliverables.py` into env-configurable `EC2026_REV001B_ROOT`, `EC2026_REV001B_DATA_DIR`, and `EC2026_REV001B_PRED_DIR` (`tempfile.gettempdir()` defaults), rewired `step1_parsers` to `enter_conjectures.suite_rev001.step1_parsers`, and wrapped directory creation in lazy `ensure_dirs()`.
2. **`R1B-2` (Zero Bare `assert`s — Dual-Mode `python3 -O` Safe)**: Replaced 3 bare `assert` statements in `track5_atlas_grader_figures.py` with explicit `ValueError` / `RuntimeError` guards so invariant enforcement never disappears under `python3 -O`.
3. **`R1B-3` (Notebook Portability)**: Scrubbed all `/content/`, `/tmp/`, and `drive/MyDrive` literals from `notebooks/Programme_REV001B_NOC_Molecular_Resilience_Atlas.ipynb`.
4. **`R1B-4` (33 Per-Study Strict RFC-8259 JSONs & Dual-Schema Manifest)**: Materialized 33 per-study JSON artifacts (`results/REV001B/studies/REV001Bv0_results.json`–`REV001BvAF_results.json`) with `allow_nan=False` and explicit `bot_MISS` tokens (`GSE118799` NNK `[NOT_PROFILED]`, `RLV Repeat 29d ALT FC [NON_FINITE]`, 36 unprofiled + 63 unmapped atlas slots), sealed alongside all live outputs under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`86` sealed files in `results/REV001B/SHA256_MANIFEST_REV001B.json`).
5. **`R1B-5` (CLI & Dual-Mode Tests)**: Added `studies/REV001B_run_suite.py` (`--verify`, `--summary`) and `tests/test_suite_rev001b.py` (`10` dual-mode zero-bare-assert tests).
6. **`R1B-6` (Grader `v2.68.0` & `enter-connections v1.0.0`)**: Added `_extract_rev001b` (33 studies) in `extractors.py`, logged `DRIFT-78` in `atlas_adjudicator.py`, preserved predecessor `REV001` (`REV001A`, 12 studies) untouched, and executed live grading + `enter-connections v1.0.0`.
