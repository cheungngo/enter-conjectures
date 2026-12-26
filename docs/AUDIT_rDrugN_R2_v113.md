# Forensic Audit & Upgrade Log — Suite `rDrugN_R2` (`v113.0.0`, `DRIFT-107`)

## Scope
In-place Wave-2 extension of **Suite `rDrugN`** (`rDrugN_R1` `rDrugN000`–`rDrugN020`, `21` studies -> unified `rDrugN_R1 + rDrugN_R2` `rDrugN000`–`rDrugN028`, `29` studies) in `enter-conjectures v113.0.0` (`Molecular Resilience Atlas 55.0`, `2,173` studies across `102` suites).

## Forensic Defects Identified & Resolved
1. **Stale `.pytest_cache/` directory in incoming archive:**
   - Stripped `4` `.pytest_cache/` files bundled inside `rDrugN_R2_Results/` before repository integration.
2. **Hardcoded container, temp & Colab path leaks in notebook:**
   - Scrubbed all `/working_dir/c_6ac068ac5899e033/...`, `/tmp/enter-conjectures`, `/tmp/rdrugn2_cache`, `/content/drive`, and `/content/work` references in `notebooks/rDrugN021_rDrugN028_EnterGenomics_Suite.ipynb` to portable relative paths (`0` remaining leaks, strict RFC-8259 JSON).
3. **Manifest & Claims Unification (`ENTER-SHA256-MANIFEST/2.0` + `ENTER-KIS 2.0`):**
   - Normalized all `16` Wave-2 claims in `results/rDrugN/rdrugn2_claims.jsonl` with explicit `suite_id="rDrugN"` and `kis_version="2.0"` and merged cleanly into `results/rDrugN/rDrugN_enter_connections_claims.jsonl` (`37` total claims).
   - Sealed all `131` unified R1+R2 artifacts in `results/rDrugN/` (`29` study JSONs, `59` CSV tables, `32` PNG/SVG figures, `2` Master Summaries, `2` GraphML KGs, claims/connections/missingness JSONLs) under tri-schema `ENTER-SHA256-MANIFEST/2.0`.
4. **Standalone Dual-Mode Test Hardening (`tests/rDrugN/test_rdrugn2_suite.py`):**
   - Adapted incoming `test_rdrugn2_suite.py` (`0` bare asserts, `-O`-safe) to resolve `results/rDrugN`, verify all `131` tri-schema manifest entries, and guard optional `enter-genomics` tests with `pytest.mark.skipif`.
5. **Two-Axis Grader Adjudication (`enter-conjectures-grader v2.97.0`, `DRIFT-107`):**
   - Extended `_extract_rdrugn()` across `rDrugN000`–`rDrugN028` (`29/29 S1_GOLD`, `25 A+ / 4 D` with grounded `D` bounded-null grading on `rDrugN022` alongside R1 `rDrugN009`/`rDrugN010`/`rDrugN017` for the `0/100` constitutive cis-eQTL `PP.H4 >= 0.80` + null caffeine MR falsification).
