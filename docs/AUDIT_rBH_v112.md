# Forensic Audit & Upgrade Log — Suite rBH (`rBH-ALL-R3`, `v112.0.0`, `DRIFT-106`)

## Scope
Integration and forensic hardening of **Programme EC-2026 Suite `rBH` (`rBH-ALL-R3`, `v3.0.0`, 61 unified studies `rBH000`–`rBH060` across Waves 0–4)** into `enter-conjectures v112.0.0` (`Molecular Resilience Atlas 54.0`, `2,165` studies across `102` suites).

## Forensic Defects Identified & Resolved
1. **Bare `assert` statements (`34` hits in `test_rbh_all_r3_suite.py`)**:
   - Converted all `34` bare `assert` statements to explicit `_check()` / `RuntimeError` guards so every test remains enforced under `python3 -O -m pytest`.
   - Added `pytest.mark.skipif` guard for optional `enter-genomics` imports in standalone repo environments and defaulted the live ClinicalTrials.gov v2 check to offline-safe mode (`RBH_ONLINE_TESTS=1` opt-in).
2. **Hardcoded container & temporary path leaks (`11` hits across `3` files)**:
   - `run_rbh_all_r3_suite.py` (`2` `/working_dir/` + `1` `/tmp/`): replaced with `ENTER_CONJECTURES_ROOT` / `Path(__file__).resolve().parents[2]` and `RBH_R3_CACHE` / `tempfile.gettempdir()`.
   - `test_rbh_all_r3_suite.py` (`1` `/working_dir/`): replaced with `RBH_RESULTS_DIR` defaulting to `<repo_root>/results/rBH`.
   - `rBH000_rBH060_R3_EnterGenomics_Suite.ipynb` (`3` `/working_dir/` + `4` `/tmp/`): scrubbed to environment-variable / relative paths with `0` remaining container or `/tmp/` tokens.
3. **Manifest Schema & Inventory Alignment (`ENTER-SHA256-MANIFEST/2.0`)**:
   - Upgraded legacy `ENTER_SHA256_MANIFEST.json` to tri-schema `ENTER-SHA256-MANIFEST/2.0` (`sha256_by_path`, `sha256`, `checksums`, `hashes`, `files`, `entries`) mirrored across `SHA256_MANIFEST_rBH.json`, `sha256_manifest.json`, and `ENTER_SHA256_MANIFEST.json` sealing all `101` artifacts in `results/rBH/` (`61` study JSONs, `23` CSV tables, `12` 300-DPI PNG figures, unified atlas JSON, SQLite KG, GraphML KG, normalized claims JSONL, and missingness JSONL).
   - Verified `23` CSV tables in `results/rBH/tables/` (summary prose cites `20+`).
4. **Claims JSONL Normalization (`ENTER-KIS 2.0`)**:
   - Normalized all `122` records in `results/rBH/rbh_all_r3_claims.jsonl` with explicit `suite_id="rBH"` and `kis_version="2.0"` while enforcing strict RFC-8259 JSON (`allow_nan=False`, `0` NaN/Infinity tokens).
5. **Grader & Connections Integration**:
   - Added `_extract_rbh()` in `enter-conjectures-grader v2.96.0` (grading all `61` studies `rBH000`–`rBH060` as `S1_GOLD`, `Tier A+`) and logged `DRIFT-106` in `atlas_adjudicator.py`.
   - Rebuilt and verified `enter-connections v2.0.0` (`ENTER-KIS 2.0`) across all `102` suites (`2,165` studies).
