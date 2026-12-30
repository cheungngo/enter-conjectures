# Forensic Integration Audit — Suite `ENeuro` (`ENeuro_ALL_01_70_R2`, `v155.0.0`, `DRIFT-151`)

- **Suite:** `ENeuro` (`ENeuro_ALL_01_70_R2`, `v2.0.0`, `70` studies `ENeuro01`–`ENeuro70`)
- **Repository Release:** `v155.0.0` (*Molecular Resilience Atlas 97.0*, `10,213` studies across `158` suites)
- **Grader Version:** `enter-conjectures-grader v2.139.0` (`DRIFT-151`)
- **Strict RFC-8259 JSON:** `75/75` upstream JSONs parsed with `0` `NaN`/`Infinity` violations.
- **Pipeline Hardening:** Eliminated `7` `/tmp/` hardcoded path leaks (`3` in `data_loader_r2.py`, `2` in `runner_r2.py`, `2` in upstream test harness) via `ENEURO_WORK_ROOT` / `tempfile.gettempdir()` and repo-relative paths; `0` bare `assert` statements (`KIS-26` PASS); `0` `/dev/shm/` leaks; `0` AST 4-linter violations.
- **Decoupled Grading (`ENTER-SIS 4.4`, `DRIFT-151`):**
  - Source R2 tiers: `52 A+ / 8 A / 5 B / 5 D` (`70/70 S1_GOLD`).
  - Decoupled `3` unified master-atlas / certification capstone studies (`ENeuro36`, `ENeuro52`, `ENeuro70`) `A+ -> A` (consistent with `ENeuro22` already graded `A` upstream).
  - Certified live tiers: **`49 A+ / 11 A / 5 B / 5 D`** (`70/70 S1_GOLD`, `0` live rubric diffs).
- **Honest `Tier D` Falsifications Preserved (`5`):** `ENeuro15`, `ENeuro25`, `ENeuro27`, `ENeuro31`, `ENeuro48`.
- **Artifacts Installed:** `70` harmonized per-study JSONs, `70` `ENTER-KIS-CLAIM/2.0` claims, `8` 300-DPI figures, `7` TSV tables, `ENeuro` SQLite + GraphML KG, `4` upstream audit manifests, quad-alias SHA-256 Merkle manifests, hardened `src/suite_eneuro/` + `verify_eneuro_r2.py`, notebook, and summary report.
