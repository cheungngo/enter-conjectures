# Forensic Integration & Quality Audit — Suites `CONN08`–`CONN15` (`v133.0.0`, `DRIFT-127`)

- **Repository Release:** `v132.0.0` (`3,340` studies / `115` suites) → **`v133.0.0`** (`3,396` studies / `123` suites, `Molecular Resilience Atlas 75.0`)
- **Grader Version:** `enter-conjectures-grader v2.117.0` (`DRIFT-127`)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `74` sealed files, Merkle root `6e05e29a31744c1c2d7f9d3e2cccc0c616a41dd30c5389718bfd973209b497c2`
- **Decoupled Grading Outcome:** **`56/56 S1_GOLD`** (`43 A+ / 9 A / 2 B / 2 D`, `16` explicit typed `bot_MISS[...]` tokens preserved)

## 1. Pipeline & Hygiene Upgrades Applied
1. **Path-Leak Scrubbing (`13` leaks removed):** Removed hardcoded `/tmp/` and `/content/` paths from `stage1_fetch_live_data.py` (`1`), `stage1b_patch_and_geo.py` (`1`), `run_conn08_to_conn15.py` (`4`), incoming `tests/test_conn08_15_invariants.py` (`2`), and `notebooks/Programme_CONN08_CONN15_56Studies.ipynb` (`5`).
2. **Dual-Mode `-O` Safety:** Replaced `28` bare `assert` statements in incoming `tests/test_conn08_15_invariants.py` with `-O`-safe `tests/CONN08_CONN15/test_conn08_conn15_suites.py` (`0` bare asserts across production and test files).

## 2. Empirical & Metadata Reconciliations (`DRIFT-127`)
- **Closed Colocalization Simplex Discrepancies:** Permanently closed both `SRC-DISC-COLOC-NDUFS1` (`CONN08vD`) and `SRC-DISC-COLOC-SRL` (`CONN12vA`) via cancellation-free Wakefield ABF (`sum(PP.H0..H4) = 1.000000`).
- **Element-Wise FAERS True-PS Verified:** Confirmed element-wise OpenFDA FAERS True-PS filtering (`QUERCETIN` `1/100` True-PS -> `100.00x` bystander inflation, `COLCHICINE` `3.33x`, `AMIODARONE` `3.23x`, `PEMBROLIZUMAB` `1.00x`).
- **Honest Falsifications & Boundaries Preserved:** Preserved `CONN15vB` (`Tier D`: `GLP1R` Substantia Nigra `TPM=0.0` vs Pancreas `4.6802`), `CONN15vC` (`Tier D`: `GPR139`/`LINC03112` capture asymmetry), `CONN08vB` (`Tier B`), and `CONN09vD` (`Tier B`).
- **Snapshot Baseline Reconciliation (`CONN15vE`):** Reconciled `CONN15vE`'s earlier `enter-connections` snapshot (`520` edges / `2,251` studies) to the live `v133.0.0` repository (`3,396` studies / `123` suites).
