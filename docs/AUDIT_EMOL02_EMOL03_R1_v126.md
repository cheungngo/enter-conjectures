# Forensic Audit & Hardening Log — Suites `EMOL02` & `EMOL03` (`v126.0.0`, `DRIFT-120`)

- **Release:** `cheungngo/enter-conjectures v126.0.0` (`Molecular Resilience Atlas 68.0`, `3,178` studies across `109` suites)
- **Grader:** `enter-conjectures-grader v2.110.0` (`DRIFT-120`)
- **Suites Integrated:**
  - **Suite `EMOL02` (`EMOL02_R1`, `v1.0.0`):** `27` studies (`EMOL02v0`–`EMOL02vZ`, Tracks 0 & A–G; `343` sealed open-access files, `263.462 MB`; `12/12` `enter-mol` subsystems, `8/8` adapters, `11/11` `enter-genomics` packages, `SEP-001`–`SEP-023`, MEC/SIE/CLRE/VIEW-001..008).
  - **Suite `EMOL03` (`EMOL03_R1`, `v1.0.0`):** `27` studies (`EMOL03v0`–`EMOL03vZ`, Tracks 0 & A–G; `183` sealed open-access files, `83.069 MB`; `12/12` `enter-mol` subsystems, `8/8` adapters, `11/11` `enter-genomics` packages, `SEP-001`–`SEP-010` + `SEP-024`–`SEP-030`).

## Forensic Findings & Hardening Applied
1. **Path-Leak Scrubbing (`10` Files Hardened):** Scrubbed all hardcoded `/tmp/emol02_work/...`, `/tmp/emol03_work/...`, and `/tmp/pydeps` scratch paths across `src/suite_emol02/` (`3` modules), `src/suite_emol03/` (`3` modules), `notebooks/EMOL02v0_EMOL02vZ_EnterMol_EnterGenomics_Suite.ipynb`, and `notebooks/EMOL03v0_EMOL03vZ_EnterMol_EnterGenomics_Suite.ipynb`, and replaced them with repo-portable placeholders and dedicated `-O`-safe `tests/EMOL02/` & `tests/EMOL03/` verification suites.
2. **AST & RFC-8259 Verification:** Verified `0` bare `assert` statements across all `src/suite_emol02/` and `src/suite_emol03/` Python modules and `0` non-RFC-8259 JSON constants (`NaN`/`Infinity`) across all `54` study JSONs and master summaries.
3. **Claims Normalization & `EMOL03vZ` Repair:** Repaired the missing `27th` claim (`EMOL03vZ`) in `EMOL03` (`26 -> 27`) and emitted normalized `ENTER-KIS 2.0` claims ledgers (`results/EMOL02/EMOL02_enter_connections_claims.jsonl` and `results/EMOL03/EMOL03_enter_connections_claims.jsonl`, `27` records each).
4. **Decoupled Anti-Inflation Calibration (`DRIFT-120`):** Overrode the raw notebooks' uniform `27/27 Tier A+` self-labels to reflect true empirical & governance stratification:
   - **`EMOL02` (`27/27 S1_GOLD`):** **`20 A+`** (cross-modal empirical discoveries), **`5 A`** (governance/meta-audits `EMOL02v0`, `vW`, `vX`, `vY`, `vZ`), **`1 B`** (`EMOL02vN` `CONTEXT_DEPENDENT` bulk neuronal/myeloid NAD split), **`1 D`** (`EMOL02vP` `FALSIFIED_BOUNDARY` blood-to-brain TPM proxy, $\rho = 0.100, p = 0.87289$).
   - **`EMOL03` (`27/27 S1_GOLD`):** **`21 A+`** (cross-modal empirical discoveries), **`5 A`** (governance/meta-audits `EMOL03v0`, `vW`, `vX`, `vY`, `vZ`), **`1 B`** (`EMOL03vP` `CONTEXT_DEPENDENT` blood-to-cortex vs cortex-to-cerebellum transport boundary).
5. **Cryptographic Sealing:** Sealed all `58` non-manifest artifacts in `results/EMOL02/` and `58` non-manifest artifacts in `results/EMOL03/` under quad-aliased Merkle `ENTER-SHA256-MANIFEST/2.0` (`BAR_INCREMENT = 0`).
