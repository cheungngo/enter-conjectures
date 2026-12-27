# Forensic Audit Report — Suite `EMOL06` (`EMOL06_R1`, `v129.0.0`, `DRIFT-123`)

- **Repository Release:** `v128.0.0` (`3,232` studies / `111` suites) → **`v129.0.0`** (`3,259` studies / `112` suites, `Molecular Resilience Atlas 71.0`)
- **Grader Version:** `enter-conjectures-grader v2.113.0` (`DRIFT-123`)
- **Suite Scope:** `27` live public-data studies (`EMOL06v0`–`EMOL06vZ`, Tracks `0` & `A`–`G`, `SEP-045`–`SEP-051`), expanding cumulative `EMOL` series (`EMOL01`–`EMOL06`) to **`160` studies**.
- **Sealed Artifacts:** `42` files in `results/EMOL06/` under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` (`merkle_root = 0d44307da5d9d39c671cc60e459b49f83f84818d18670326226a0e7b6bb76c26`).

## Forensic Findings & Hardening Actions (`DRIFT-123`)

1. **Path Leak & Bare-Assert Hardening:** Scrubbed `10` container/scratch path leaks across `src/suite_emol06/` (`0` bare asserts, `0` RFC-8259 errors) and replaced the incoming `tests/test_emol06_suite.py` (`52` bare `assert`s + `4` path leaks) with a dual-mode `-O`-safe `tests/EMOL06/test_emol06_suite.py` (`0` bare asserts).
2. **Baseline Version Drift Reconciled (`EMOL06vZ`):** Original bundle targeted stale `v124.0.0 → v125.0.0` (`2,635 → 2,662` studies / `111` suites). Reconciled to live repository baseline **`v128.0.0 → v129.0.0` (`3,232 → 3,259` studies / `111 → 112` suites)**.
3. **Underpowered & Partial-Stream Boundaries Decoupled (`EMOL06vA`, `EMOL06vT` → `S1_GOLD × B`):**
   - `EMOL06vA`: Only `n = 2` bifunctional degrader-sized ligands (`MW >= 650`) vs `976` monovalent warheads (`p = 1.00`) in the ChEMBL query; capped at `Tier B` rather than rubber-stamping `A+`.
   - `EMOL06vT`: `0` live 2024–2026 Europe PMC articles returned alongside `5` metalloenzymes; capped at `Tier B`.
4. **Governance & Literature-Only Audits Separated (`EMOL06v0`, `EMOL06vH`, `EMOL06vY`, `EMOL06vZ` → `S1_GOLD × A`):** Separated preflight, 12-article Europe PMC literature audit (`EMOL06vH`), 160-study zero-leakage audit, and `ENTER-KIS 6.0` calibration audit from the `21` primary cross-modal empirical discoveries (`Tier A+`).

## Final Decoupled Grading (`27/27 S1_GOLD`)

| Rigor Tier | `A+` | `A` | `B` | `C` | `D` | Total |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`S1_GOLD`** | **21** | **4** | **2** | 0 | 0 | **27** |
