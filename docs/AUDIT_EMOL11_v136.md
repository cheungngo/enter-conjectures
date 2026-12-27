# Forensic Integration & Decoupled Grading Audit — Suite `EMOL11` (`EMOL11_R1`) -> `v136.0.0` (`DRIFT-130`)

- **Repository Release:** `v136.0.0` (*Molecular Resilience Atlas 78.0*, `3,506` studies / `133` suites)
- **Prior Baseline:** `v135.0.0` (*Molecular Resilience Atlas 77.0*, `3,479` studies / `132` suites)
- **Grader Version:** `enter-conjectures-grader v2.120.0` (`DRIFT-130`)
- **Suite Scope:** `EMOL11` (`EMOL11_R1`, Phase III Second Suite, `+27` studies `EMOL11v0`–`EMOL11vZ`, `295` cumulative `EMOL01`–`EMOL11` studies)
- **Sealed Files:** `37` files in `results/EMOL11/`, Merkle root `901673bc9b7af7dc334db84afb97bc8ae0f3365fb6d7bfb512b7dfb1917601bd` (incoming raw-data Merkle root `6c1c02f4eaeec96e9ded8820b238e4d4902858dc214bb89b75c955edb03be0fc`, TRACE 2.0 snapshot `7c2e46a680b356c622ec27c4d75afee92ca9941b8ba1f8bf75bb4fc6bf931652`)

## Forensic Findings & Remediation
1. **Path Leaks (`17` scrubbed -> `0`):** Scrubbed `10` `/tmp/` paths in `download_emol11_data.py`, `4` `/tmp/` + `1` `/working_dir/` in `run_emol11_suite.py`, `1` in `test_emol11_suite.py`, and `1` in notebook cell 1 (`0` bare asserts, `30/30` RFC-8259 JSON CLEAN).
2. **Version Lineage Reconciliation:** Reconciled stale `v128.0.0` references to `v135.0.0 -> v136.0.0` (`3,506` studies / `133` suites).
3. **Honest Decoupled Grading (`27/27 S1_GOLD`: `20 A+` / `4 A` / `3 B`):**
   - **Tier A+ (`20`):** `EMOL11vA`, `vC`, `vD`, `vF`, `vH`, `vI`, `vJ`, `vK`, `vL`, `vM`, `vN`, `vO`, `vP`, `vQ`, `vR`, `vS`, `vT`, `vU`, `vV`, `vW`.
   - **Tier A (`4`):** `EMOL11v0`, `EMOL11vX`, `EMOL11vY`, `EMOL11vZ` (programme lock, invariance audit, SIE 2.1 scale audit, TRACE 2.0 closure).
   - **Tier B (`3`):** `EMOL11vB` (MaveDB `PTEN` IncompleteRead), `EMOL11vE` (GtoPdb HTML gateway), `EMOL11vG` (FDA CiPA HTTP 404).
