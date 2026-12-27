# Forensic Integration & Quality Audit — Capstone Suite `EMOL09` (`EMOL09_R1`, `v132.0.0`, `DRIFT-126`)

- **Repository Release:** `v131.0.0` (`3,313` studies / `114` suites) → **`v132.0.0`** (`3,340` studies / `115` suites, `Molecular Resilience Atlas 74.0`)
- **Grader Version:** `enter-conjectures-grader v2.116.0` (`DRIFT-126`)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `31` sealed files, Merkle root `5c60ea2d655eb194a426575132ad55141c549a1c792067ab1321a4c35c30ccf6`
- **Decoupled Grading Outcome:** **`27/27 S1_GOLD`** (`20 A+ / 4 A / 3 B`; incoming self-grade `27/27 A+` reconciled)

## 1. Pipeline & Hygiene Upgrades Applied
1. **Path-Leak Scrubbing (`17` leaks removed):** Removed hardcoded `/tmp/` and `/working_dir/` paths from `fetch_emol09_data.py` (`6`), `run_emol09_suite.py` (`3`), `tests/test_emol09_suite.py` (`1`), and `notebooks/EMOL09v0_EMOL09vZ_EnterMol_EnterGenomics_Suite.ipynb` (`7`), replacing them with portable `EMOL09_WORKDIR` / `ENTER_CONJECTURES_ROOT` paths.
2. **Dual-Mode `-O` Safety & Strict RFC-8259 JSON:** Verified `0` bare `assert` statements across all `src/suite_emol09/*.py` files and `tests/EMOL09/test_emol09_suite.py`, and verified strict RFC-8259 JSON (`allow_nan=False`) across all `27` study JSONs, manifests, and `ENTER-KIS 2.0` claims.

## 2. Empirical & Statistical Forensic Reconciliations (`DRIFT-126`)
- **`EMOL09v0`, `EMOL09vT`, `EMOL09vY`, `EMOL09vZ` (`Tier A+` → `Tier A`):** Capstone preflight, RLVR/LLM governance (`24` models / `7` counterexamples), 9-series (`241` cumulative `EMOL` studies) `EMRL/1.0` vs `EMRL/2.0` lineage audit, and `TRACE 2.0` snapshot closure grounded at `Tier A`; stale `v128.0.0` baseline reconciled to `v131.0.0 -> v132.0.0` (`3,340` studies / `115` suites).
- **`EMOL09vA` (`Tier A+` → `Tier B`):** SPICE 2.0.1 (`37.48 GB` HDF5) verified at Zenodo record-metadata level only without local per-conformer quantum evaluation.
- **`EMOL09vK` (`Tier A+` → `Tier B`):** ExpansionRx Caco-2 efflux sub-audit spanned only `n=2` measured compounds (`0/2 > 2`) alongside `n=60` HLM/MLM CLint pairs.
- **`EMOL09vL` (`Tier A+` → `Tier B`):** OpenFDA FAERS query used unnested top-level `AND` (`patient.drug.medicinalproduct:"X" AND patient.drug.drugcharacterization:1`), yielding `0/25` top hepatic terms for `vMost` DILIrank amiodarone.
