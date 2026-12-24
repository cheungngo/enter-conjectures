# Forensic Audit & Hardening Report — Suite `CONN06B` (`v99.0.0`, `DRIFT-93`)

- **Release:** `v99.0.0` (`Molecular Resilience Atlas 41.0`, `1,902` studies across `90` suites — **107-Study Programme EC-2026 CONN Capstone**)
- **Grader Version:** `enter-conjectures-grader v2.83.0` (`DRIFT-93` RESOLVED)
- **Connections Engine:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS rules PASS)
- **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, RFC-8259 strict JSON)

## 1. Incoming & Upstream Pipeline Defects Found & Fixed (`DRIFT-93`)

1. **Hardcoded container & `/tmp/` paths scrubbed (23 occurrences):**
   - Extracted all 6 code stages from `Programme_CONN06B_9Studies.ipynb` into `src/enter_conjectures/suite_conn06b/` (`stage1_v0_vA_vB_vC.py`, `stage1_upgrade_coloc_ld_gse53987.py`, `stage2_vD_vE_vF_vG.py`, `stage2_upgrade_healing_cv.py`, `stage3_vH_figs_manifest.py`, `test_suite_conn06b.py`) plus `__init__.py`.
   - Replaced all 23 hardcoded container/temporary paths (`/working_dir/c_11c39242c88d74db/...`, `/tmp/conn06b_*`, `/tmp/conn05b_cache/*`, `/tmp/enter-conjectures/*`, `/tmp/enter-genomics/*`) across all 6 modules and `notebooks/Programme_CONN06B_9Studies.ipynb` with env-configurable defaults (`CONN06B_RESULTS_DIR`, `CONN06B_CACHE_DIR`, `CONN05B_CACHE_DIR`, `CONN06B_PRIOR_ARCHIVES_DIR`, `ENTER_CONJECTURES_KNOWLEDGE_DIR`, `ENTER_GENOMICS_ROOT` + `tempfile.gettempdir()`).
2. **Upstream `enter-conjectures-grader` regression (`v92` → `v98`) repaired:**
   - Audited `src/enter_conjectures_grader/extractors.py`, `atlas_adjudicator.py`, `__init__.py`, and `src/enter_conjectures/__init__.py` and discovered they had lagged at `v92.0.0` (`1,737` studies / `83` suites / `DRIFT-86`), omitting extractors and drift records for `CONN02B`, `CONN03B`, `CONN04B`, `REV002C`, `REV001D`, and `CONN05B`.
   - Restored all 6 missing extractors + `DRIFT-87`–`DRIFT-92`, wired `_extract_conn06b` + `DRIFT-93`, and upgraded `enter-conjectures-grader` to `v2.83.0` grading all **1,902 studies across 90 suites**.
3. **Upgraded `enter-connections` to `v2.0.0` (`ENTER-KIS 2.0`) & fixed `KIS-10`:**
   - Implemented `CONN06BvE` deterministic `UNKNOWN`-suite healing (`resolve_suite_id` -> `0` residual silent `UNKNOWN` tags across `410` connections).
   - Implemented `CONN06BvF` (`ENTER-KIS 2.0`) orthogonal epistemic axis classification (`kis20_epistemic_axis` across all `160` contradictions; `0` false `DIRECT_CONTRADICTION` flags; `automatic_resolution = False` preserved per `KIS-03`).
   - Implemented `CONN06BvG` empirically calibrated `enter-connections v2.0` composite scoring (`compute_v2_calibrated_score`, L2-regularized weights lifting 5-fold CV AUROC from `0.478` to `0.633`) while keeping `evidence_score` (`E`) and `priority_score` (`P`) strictly decoupled (`KIS-02` / `KIS-21`).
   - Rebuilt `connections/databases/build/enter_kg.sqlite` (`2,478` nodes, `5,282` edges), resolving the baseline `KIS-10` failure and achieving `30/30` KIS PASS.
4. **Dual-schema `ENTER-SHA256-MANIFEST/2.0` & `ENTER-KIS 2.0` claims:**
   - Upgraded 12 claims to `results/CONN06B/CONN06B_enter_connections_claims.jsonl` and sealed all 42 files in `results/CONN06B/` under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_CONN06B.json` + `sha256_manifest.json`).

## 2. Verification Summary

- `studies/CONN06B_run_suite.py --verify`: `9` studies + `42` SHA-256 entries VERIFIED (`0` mismatches).
- `studies/run_grader.py run`: `1,902` studies (`90` suites), `9/9 S1_GOLD` + `9/9 A+` for `CONN06B` (mean rigor `96.9`, mean priority `88.0`, top study `CONN06BvB` at `92.3`), `93` drift issues logged (`DRIFT-01`–`DRIFT-93`).
- `studies/run_connections.py rebuild` & `verify`: `30/30` KIS rules PASS, `55/55` manifest files verified, `410` connections (`0` silent `UNKNOWN`s), `160` orthogonalized contradictions (`0` false `DIRECT_CONTRADICTION`s).
