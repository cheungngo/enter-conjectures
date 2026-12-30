# Forensic Integration Audit — Suite `ENeuro` W10–W12 (`ENeuro_W10_W12_71_100_R1`, `v156.0.0`, `DRIFT-152`)

- **Suite:** `ENeuro` expansion (`ENeuro71`–`ENeuro100`, `+30` studies -> **`100` cumulative `ENeuro` studies**, Century Milestone)
- **Repository Release:** `v156.0.0` (*Molecular Resilience Atlas 98.0*, `10,243` studies across `158` suites)
- **Grader Version:** `enter-conjectures-grader v2.140.0` (`DRIFT-152`)
- **Strict RFC-8259 JSON:** `35/35` upstream JSONs parsed with `0` `NaN`/`Infinity` violations.
- **Pipeline Hardening:** Eliminated `14` `/tmp/` hardcoded path leaks (`2` in notebook, `6` in `parsers_w10.py`, `2` in `runner_w10_w12.py`, `2` in `studies_71_to_80.py`, `1` in upstream test harness, `1` in `fetch_all_w10_w12_data.py`) via `ENEURO_W10_WORK_ROOT` / `tempfile.gettempdir()` and repo-relative paths; `0` bare `assert` statements (`KIS-26` PASS); `0` `/dev/shm/` leaks.
- **Decoupled Grading (`ENTER-SIS 4.4`, `DRIFT-152`):**
  - Source R1 tiers (`ENeuro71`–`ENeuro100`): `23 A+ / 1 A / 4 B / 2 D` (`30/30 S1_GOLD`).
  - Decoupled `1` century master-atlas capstone (`ENeuro100`) `A+ -> A` (consistent with `ENeuro22`, `ENeuro36`, `ENeuro52`, `ENeuro70`).
  - Certified live tiers (`ENeuro71`–`ENeuro100`): **`22 A+ / 2 A / 4 B / 2 D`** (`30/30 S1_GOLD`, `0` live rubric diffs).
  - Cumulative `ENeuro` (`ENeuro01`–`ENeuro100`): **`100/100 S1_GOLD`**, **`71 A+ / 13 A / 9 B / 7 D`**.
- **Honest `Tier D` Falsifications Preserved (`2` new):** `ENeuro92`, `ENeuro94` (`7` cumulative in `ENeuro`).
- **Artifacts Installed:** `results/ENeuro_W10_W12/` (`30` harmonized study JSONs, `30` `ENTER-KIS-CLAIM/2.0` claims, `10` 300-DPI figures, `8` TSV tables, century SQLite + GraphML KG, `4` audit JSONs, quad-alias Merkle manifests), `src/suite_eneuro_w10_w12/` + `verify_eneuro_w10_w12_r1.py`, notebook, and summary report.
