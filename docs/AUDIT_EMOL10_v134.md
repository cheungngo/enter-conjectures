# Forensic Integration & Decoupled Grading Audit — Suite `EMOL10` (`EMOL10_R1`) -> `v134.0.0` (`DRIFT-128`)

- **Repository Release:** `v134.0.0` (*Molecular Resilience Atlas 76.0*, `3,423` studies / `124` suites)
- **Prior Baseline:** `v133.0.0` (*Molecular Resilience Atlas 75.0*, `3,396` studies / `123` suites)
- **Grader Version:** `enter-conjectures-grader v2.118.0` (`DRIFT-128`)
- **Suite Scope:** `EMOL10` (`EMOL10_R1`, Phase III Post-Capstone Opening Suite, `+27` studies `EMOL10v0`–`EMOL10vZ`, `268` cumulative `EMOL01`–`EMOL10` studies)
- **Sealed Files:** `37` files in `results/EMOL10/`, Merkle root `92dd1b75929b3a41c14c72bd40452af89cbe14a248bd0eb65e9478894dcef1cf` (incoming raw-data Merkle root `31bef8b40bf221d6645602a5fae640036ff85af3eaaa0b583564917c38a57d83`, TRACE 2.0 snapshot `ff35af73b4bed527954e1a340dc2e17c0fac573ba2e38c6045e116e7a6edf0a2`)

## Forensic Findings & Remediation
1. **Hardcoded Sandbox Path Leaks (`15` scrubbed -> `0`):**
   - `src/suite_emol10/download_emol10_data.py`: `6` `/tmp/` paths replaced with repo-relative / env-overridable paths.
   - `src/suite_emol10/run_emol10_suite.py`: `4` `/tmp/` + `1` `/working_dir/` paths replaced with repo-relative / env-overridable paths.
   - `notebooks/EMOL10v0_EMOL10vZ_EnterMol_EnterGenomics_Suite.ipynb`: `3` `/tmp/` paths replaced in cell 1.
   - `tests/EMOL10/test_emol10_suite.py`: `1` `/tmp/` path replaced with repo-relative fixtures and `-O`-safe checks (`0` bare `assert`s).
2. **RFC-8259 JSON & `-O` Safety Audit:** `30/30` incoming JSON files passed strict RFC-8259 parsing (`0` `NaN`/`Infinity` tokens); `0` bare `assert` statements in all Python scripts and notebook cells.
3. **Version Lineage Reconciliation:** Reconciled incoming `EMOL10v0`/`EMOL10vZ` references (`v128.0.0`, `3,232` studies / `111` suites) to the active `v133.0.0 -> v134.0.0` (`3,423` studies / `124` suites) lineage.
4. **Honest Decoupled Grading (`27/27 S1_GOLD`: `19 A+` / `4 A` / `4 B`):**
   - **Tier A+ (`19` studies):** `EMOL10vA`, `vB`, `vE`, `vF`, `vH`, `vI`, `vJ`, `vK`, `vM`, `vN`, `vP`, `vQ`, `vR`, `vS`, `vT`, `vU`, `vV`, `vW`, `vX` — live multi-modal public-data studies passing all physical/statistical/genomic gates.
   - **Tier A (`4` governance/protocol-audit studies):** `EMOL10v0`, `EMOL10vO`, `EMOL10vY`, `EMOL10vZ` — programme reconciliation, ORD schema architecture, SIE 2.1 streaming-vs-exact audit, and TRACE 2.0 closure decoupled from self-graded `A+`.
   - **Tier B (`4` open-obstruction / sparse-overlap studies):** `EMOL10vC` (BioLiP2 HTTP 404), `EMOL10vD` (ATLAS MD HF HTTP 401), `EMOL10vG` (OPIG SAbDab HTML/404), `EMOL10vL` (Tahoe-100M × JUMP-CP `1/199` / `0.50%` exact SMILES overlap).
