# Forensic Audit & Hardening Log — Suite `EMOL04` (`v127.0.0`, `DRIFT-121`)

- **Release:** `cheungngo/enter-conjectures v127.0.0` (`Molecular Resilience Atlas 69.0`, `3,205` studies across `110` suites)
- **Grader:** `enter-conjectures-grader v2.111.0` (`DRIFT-121`)
- **Suite Integrated:** **Suite `EMOL04` (`EMOL04_R1`, `v1.0.0`):** `27` studies (`EMOL04v0`–`EMOL04vZ`, Tracks 0 & A–G; `210` sealed open-access files / `113.433 MB`; `12/12` `enter-mol` subsystems, `8/8` adapters, `11/11` `enter-genomics` packages, `SEP-001`–`SEP-010` + `SEP-031`–`SEP-037`; completing `106` cumulative `EMOL` studies across `EMOL01`–`EMOL04`).

## Forensic Findings & Hardening Applied
1. **Path-Leak Scrubbing (`6` Files Hardened):** Scrubbed all `14` hardcoded container/scratch path leaks (`/working_dir/c_*`, `/tmp/emol04_work/emol04_suite`, `/tmp/pydeps`, `/tmp/ronc_repos/enter-genomics`, `ttl=63d/`) across `5` Python scripts in `src/suite_emol04/` and `notebooks/EMOL04v0_EMOL04vZ_EnterMol_EnterGenomics_Suite.ipynb`.
2. **AST & RFC-8259 Verification:** Verified `0` bare `assert` statements across all `src/suite_emol04/` modules and `0` non-RFC-8259 JSON constants (`NaN`/`Infinity`) across all `27` study JSONs, `EMOL04_MASTER_SUMMARY.json`, and `ENTER_KIS_40_EMOL04_KG.json`.
3. **Layout & Claims Normalization:** Normalized `EMOL04v0.json`–`EMOL04vZ.json` into `results/EMOL04/studies/` (matching `EMOL01`–`EMOL03`) and emitted `27` normalized `ENTER-KIS 2.0` claims in `results/EMOL04/EMOL04_enter_connections_claims.jsonl`.
4. **Decoupled Anti-Inflation Calibration (`DRIFT-121`):** Overrode the raw notebook's uniform `27/27 Tier A+` self-label to reflect empirical, partial-stream, and governance stratification:
   - **`27/27 S1_GOLD`**: **`20 A+`** (cross-modal live empirical studies), **`4 A`** (governance/meta-audits `EMOL04v0`, `EMOL04vX`, `EMOL04vY`, `EMOL04vZ`), **`3 B`** (partial-stream / hardware- or rate-limit-bounded studies `EMOL04vP` OpenFF CUDA FEP quarantine, `EMOL04vQ` JUMP image streaming quarantine, `EMOL04vV` PrimeKG Dataverse quarantine with OpenFDA proxy audit).
5. **Cryptographic Sealing:** Sealed all `44` non-manifest artifacts in `results/EMOL04/` under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` (`BAR_INCREMENT = 0`).
