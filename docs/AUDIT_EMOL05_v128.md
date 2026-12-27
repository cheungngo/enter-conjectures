# Forensic Audit Report — Suite `EMOL05` (`EMOL05_R1`, `v128.0.0`, `DRIFT-122`)

- **Repository Release:** `v127.0.0` (`3,205` studies / `110` suites) → **`v128.0.0`** (`3,232` studies / `111` suites, `Molecular Resilience Atlas 70.0`)
- **Grader Version:** `enter-conjectures-grader v2.112.0` (`DRIFT-122`)
- **Suite Scope:** `27` live public-data studies (`EMOL05v0`–`EMOL05vZ`, Tracks `0` & `A`–`G`, `SEP-038`–`SEP-044`), expanding cumulative `EMOL` series (`EMOL01`–`EMOL05`) to **`133` studies**.
- **Sealed Artifacts:** `42` files in `results/EMOL05/` under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` (`merkle_root = 87d493b1c380f4943195cf0d334f7577782a51c87b3550da7f84a34df5c9958d`).

## Forensic Findings & Hardening Actions (`DRIFT-122`)

1. **Path Leak Scrubbing (`17` leaks removed):** Scrubbed hardcoded `/tmp/emol05_work/emol05_suite`, `/tmp/pydeps`, `/tmp/ronc_repos/enter-genomics`, and `/working_dir/` references across all `5` pipeline scripts in `src/suite_emol05/` and `notebooks/EMOL05v0_EMOL05vZ_EnterMol_EnterGenomics_Suite.ipynb`. Verified `0` bare `assert` statements and `0` RFC-8259 JSON violations.
2. **Baseline Version Drift Reconciled (`EMOL05vZ`):** Original bundle targeted stale `v123.0.0 → v124.0.0` (`2,608 → 2,635` studies / `109 → 110` suites). Reconciled to live repository baseline **`v127.0.0 → v128.0.0` (`3,205 → 3,232` studies / `110 → 111` suites)** while preserving original fields in `audit_reconciliation`.
3. **Empirical Null Correction (`EMOL05vQ` → `S1_GOLD × D`):** Original summary claimed *"diverges significantly"* despite `median_pchembl_biochemical_B = 6.05`, `median_pchembl_cellular_F = 6.05`, `biochem_to_cell_shift_log = 0.0`, and `mannwhitney_p_biochem_vs_cell = 0.957849`. Grounded as a bounded empirical null (`Tier D`) rather than rubber-stamping `A+`.
4. **Partial-Stream & Boundary Decoupling (`EMOL05vK`, `EMOL05vV`, `EMOL05vW` → `S1_GOLD × B`):**
   - `EMOL05vK`: External WALTZ-DB CSV quarantined as `Lifted.missing` (HTTP 404); LLPS amyloid hotspot density (`1.068`) is lower than non-LLPS DisProt IDRs (`1.379`, `p = 0.0435`).
   - `EMOL05vV`: `75` UniProt natural variants in `CYP2D6`/`CYP2C9`/`CYP2C19` show distributed geometry (`22.40 Å` vs `21.81 Å` background, `p = 0.5241`) rather than active-site enrichment.
   - `EMOL05vW`: Merged case-split DILIrank tier keys (`vMost-DILI-concern = 217`, `vNo-DILI-concern = 414`) and capped at `Tier B` because only `n = 21` binary sentinel drugs had SMILES mapped (`p = 1.0`, Murcko `AUROC = 0.4583`).
5. **Governance Audit Separation (`EMOL05v0`, `EMOL05vY`, `EMOL05vZ` → `S1_GOLD × A`):** Separated preflight, 133-study zero-leakage, and `ENTER-KIS 5.0` release-sealing audits from primary empirical discoveries (`20 A+`).

## Final Decoupled Grading (`27/27 S1_GOLD`)

| Rigor Tier | `A+` | `A` | `B` | `C` | `D` | Total |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`S1_GOLD`** | **20** | **3** | **3** | 0 | **1** | **27** |
