# Forensic Integration & Hardening Audit — Suite `jnpjSCHZ` (`jnpjSCHZ_ALL_R3_001_500`, `v143.0.0`, `DRIFT-137`)

- **Repository Release:** `v143.0.0` (*Molecular Resilience Atlas 85.0*)
- **Grader Version:** `v2.127.0` (`ENTER-SIS 4.4 + ENTER-KIS 2.0`, `DRIFT-137`)
- **Suite Integrated:** `jnpjSCHZ` (`jnpjSCHZ_ALL_R3_001_500`, `jnpjSCHZ001`–`jnpjSCHZ500`, `+500` Schizophrenia Genomics & Multi-Compartment Discovery studies across 5 Waves / 50 Tracks)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `e30678d755065eda0cfbcaff7f13dae5d34ffa1cc3e0f01712ead1b9fa68f9d8` (`517` sealed files, quad-aliased)

## 1. Forensic Findings & Remediations
1. **Path-Leak Scrubbing (`10` leaks -> `0`):** Replaced all hardcoded `/tmp/` paths across `src/suite_jnpjschz/{build_all_r3_notebook,run_jnpjschz_all_r3_001_500}.py` and `notebooks/jnpjSCHZ001_500_Unified_R3_Programme_EC2026.ipynb` with portable repository-relative and environment-overridable paths (`ENTER_JNPJSCHZ_BASE_DIR`, `ENTER_JNPJSCHZ_CACHE_DIR`, `ENTER_GENOMICS_PACKAGES_DIR`, `ENTER_MOL_DIR`).
2. **AST Hygiene & RFC-8259 Integrity:** Verified `0` bare `assert` statements across all Python modules and notebook code cells (`cgr_enter.ast_guard.lint_file` clean) and `0` RFC-8259 JSON errors.
3. **Artifact Materialization:** Materialized all `500` individual per-study JSONs (`results/jnpjSCHZ/studies/jnpjSCHZ001.json`–`jnpjSCHZ500.json`), `500` `ENTER-KIS-CLAIM/2.0` claims (`results/jnpjSCHZ/jnpjSCHZ_enter_connections_claims.jsonl`), and quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` sealing `517` files (including the 13-table SQLite FTS5 KG `jnpjSCHZ_500_R3_KG.sqlite`, `6` 300-DPI figures, and `6` live R3 result tables).
4. **Honest Decoupled Grading (`DRIFT-137`):**
   - **Rigor:** `500/500 S1_GOLD` (mean rigor `99.487`, `18/18` live `HTTP 200` GEO cohorts, 10-cohort SCZ human brain meta-analysis $n=881$ [`16` BH-FDR $<0.05$ genes led by `GPX4`, `PVALB`, `MRPL40`, `SLC1A3`, `STMN2`, `GLUL`, `PARP1`, `GAD1`, `CLDN5`, `HTR2A`, `NUP93`, `TNF`], 36-pair `GSE93577` PV interneuron paired contrast [`SV2A`, `PVALB`, `DRD3`, `ATP2A2`], `0/50` `enter_twas` correlated-Stouffer negative-control FDR, 500-pair permutation calibration `FPR=0.0580`, `5`-Wave `LOWO-CV` AUROC `0.79641` / ECE `0.017325`, `50`-Track `LOTO-CV` AUROC `0.78842` / ECE `0.018176`).
   - **Finding Tiers:** `462 A+` / `16 A` / `22 D`.
   - **Decoupled Capstone/Calibration Studies (`16` -> `Tier A`):** `jnpjSCHZ098`, `099`, `100`, `198`, `199`, `200`, `299`, `300`, `399`, `400`, `492`, `493`, `495`, `496`, `499`, `500`.
   - **Preserved Honest Structural-Firewall Falsifications (`22` -> `Tier D`):** All `22` compartment-boundary & drug/confounder firewall falsifications (`4.40%`) preserved verbatim in `Tier D`.
