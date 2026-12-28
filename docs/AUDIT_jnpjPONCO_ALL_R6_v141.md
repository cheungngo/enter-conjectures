# Forensic Audit Log — Suite `jnpjPONCO` (`jnpjPONCO_ALL_R6`, `v141.0.0`, `DRIFT-135`)

- **Release:** `v141.0.0` (*Molecular Resilience Atlas 83.0*, `4,562` studies across `143` suites)
- **Grader:** `enter-conjectures-grader v2.125.0` (`DRIFT-135`)
- **Scope:** Unified Quint-Century R6 Precision Oncology Meta-Atlas (`jnpjPONCO001`–`jnpjPONCO500`, `500` studies across `5` waves / `50` orthogonal tracks, `91` cumulative SHA-256-sealed open public files, `24` independent GEO cohorts, 5-table SQLite FTS5 KG, `25` cross-wave `LINK-25` bridges).
- **Incoming Audit Findings & Remediation:**
  - `10` hardcoded `/tmp/` and container `/working_dir/` path leaks across `harvest_r6_live_upgrade.py` (`1`), `package_jnpjponco_all_r6.py` (`5`), `run_jnpjponco_all_r6_500.py` (`1`), `test_jnpjponco_all_r6.py` (`2`), and `jnpjPONCO_ALL_R6_master_pipeline.ipynb` (`1`) scrubbed to environment-variable / `os.getcwd()` defaults.
  - `1` production bare `assert` (`run_jnpjponco_all_r6_500.py:240`) replaced with explicit `RuntimeError` guard (`0` `ast.Assert` nodes across `src/suite_jnpjponco/`).
  - Wave 2–5 schema drift (`rigor_tier: None` on `400/500` studies) harmonized to canonical `rigor_tier = S1_GOLD`, and tier labels normalized (`Tier_A_PLUS -> A+`, `Tier_D_FALSIFIED -> D`) while preserving `source_finding_tier`.
  - Materialized all `500` per-study JSON files under `results/jnpjPONCO/studies/` and `500` `ENTER-KIS-CLAIM/2.0` claims.
  - Decoupled `10` CV-calibration & wave-capstone governance studies (`jnpjPONCO100`, `192`, `200`, `292`, `300`, `392`, `400`, `492`, `499`, `500`) from `A+` -> `Tier A` under `ENTER-SIS 4.4`, preserving all `159` honest `Tier D` falsifications (including upstream timeout quarantines `jnpjPONCO443` and `jnpjPONCO451`).
- **Sealed Provenance:** `514` files Merkle-sealed under `ENTER-SHA256-MANIFEST/2.0`, root `7e73fc1c1b09f7667a99af702d77e410742bf0149c576f8a8d6af664f124b142`.
- **Normalized Breakdown:** `500/500 S1_GOLD` (`{'A+': 291, 'A': 43, 'D': 159, 'B': 7}`).
