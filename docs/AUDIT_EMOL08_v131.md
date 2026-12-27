# Forensic Integration & Quality Audit — Suite `EMOL08` (`EMOL08_R1`, `v131.0.0`, `DRIFT-125`)

- **Repository Release:** `v130.0.0` (`3,286` studies / `113` suites) → **`v131.0.0`** (`3,313` studies / `114` suites, `Molecular Resilience Atlas 73.0`)
- **Grader Version:** `enter-conjectures-grader v2.115.0` (`DRIFT-125`)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `31` sealed files, Merkle root `5130ccb6f1ba8ede16dda631dcbd8e274543afd7a53d98291fd437ad7b1b2144`
- **Decoupled Grading Outcome:** **`27/27 S1_GOLD`** (`19 A+ / 5 A / 3 B`; incoming self-grade `27/27 A+` reconciled)

## 1. Pipeline & Hygiene Upgrades Applied
1. **Path-Leak Scrubbing (`15` leaks removed):** Removed hardcoded `/tmp/` and `/working_dir/` paths from `fetch_emol08_data.py` (`4`), `run_emol08_suite.py` (`3`), `tests/test_emol08_suite.py` (`1`), and `notebooks/EMOL08v0_EMOL08vZ_EnterMol_EnterGenomics_Suite.ipynb` (`7`), replacing them with portable `EMOL08_WORKDIR` / `ENTER_CONJECTURES_ROOT` paths.
2. **Dual-Mode `-O` Safety & Strict RFC-8259 JSON:** Verified `0` bare `assert` statements across all `src/suite_emol08/*.py` files and `tests/EMOL08/test_emol08_suite.py`, and verified strict RFC-8259 JSON (`allow_nan=False`) across all `27` study JSONs, manifests, and `ENTER-KIS 2.0` claims.

## 2. Empirical & Statistical Forensic Reconciliations (`DRIFT-125`)
- **`EMOL08v0`, `EMOL08vT`, `EMOL08vW`, `EMOL08vY`, `EMOL08vZ` (`Tier A+` → `Tier A`):** Governance, registry, 11-modality contract (`RULE-SEP-099`), 7-counterexample delta-debugging witness (`['GLP1R']`), `EMRL/2.0` anchoring, and `TRACE 2.0` closure certifications grounded at `Tier A`; stale `v128.0.0` baseline reconciled to `v130.0.0 -> v131.0.0` (`3,313` studies / `114` suites).
- **`EMOL08vG` (`Tier A+` → `Tier B`):** Preserved `TRACE 2.0` `open_obstruction` (`LINC03112` `110A-H02` `bot_MISS`, `110A-H03` `U`, `109B-H14` `NOT_MEASURED`; druggability `UNEVALUATED` under `RULE-SEP-094`).
- **`EMOL08vN` (`Tier A+` → `Tier B`):** OpenFDA FAERS polypharmacy `True-PS` query used unnested top-level `AND` (`search={qstr}+AND+patient.drug.drugcharacterization:1`), matching any report where any drug is PS rather than isolating PS status on the target drug pair.
- **`EMOL08vP` (`Tier A+` → `Tier B`):** Preserved `TRACE 2.0` `open_obstruction` (`DOHH`/`EIF5A` lack approved selective human small-molecule modulators; clinical combination window `UNEVALUATED`) alongside unnested OpenFDA FAERS `sirolimus+metformin` query.
