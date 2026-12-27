# Forensic Integration & Quality Audit — Suite `EMOL07` (`EMOL07_R1`, `v130.0.0`, `DRIFT-124`)

- **Repository Release:** `v129.0.0` (`3,259` studies / `112` suites) → **`v130.0.0`** (`3,286` studies / `113` suites, `Molecular Resilience Atlas 72.0`)
- **Grader Version:** `enter-conjectures-grader v2.114.0` (`DRIFT-124`)
- **Merkle Seal (`ENTER-SHA256-MANIFEST/2.0`):** `31` sealed files, Merkle root `cdae4bc0ce18003507b2ba7b3b30a3d1ca07ab775b9a85c8020fb89b934ccf4d`
- **Decoupled Grading Outcome:** **`27/27 S1_GOLD`** (`18 A+ / 4 A / 5 B`; incoming self-grade `27/27 A+` reconciled)

## 1. Pipeline & Hygiene Upgrades Applied
1. **Path-Leak Scrubbing (`14` leaks removed):** Removed hardcoded `/tmp/...` paths from `fetch_public_data.py` (`1`), `fetch_supplemental.py` (`1`), `run_emol07_suite.py` (`3`), `tests/test_emol07_suite.py` (`1`), and `notebooks/EMOL07v0_EMOL07vZ_EnterMol_EnterGenomics_Suite.ipynb` (`8`), replacing them with portable `EMOL07_WORKDIR`-backed paths.
2. **Dual-Mode `-O` Safety & Strict RFC-8259 JSON:** Verified `0` bare `assert` statements across all `src/suite_emol07/*.py` files and `tests/EMOL07/test_emol07_suite.py`, and verified strict RFC-8259 JSON (`allow_nan=False`) across all `27` study JSONs, manifests, and `ENTER-KIS 2.0` claims.

## 2. Empirical & Statistical Forensic Reconciliations (`DRIFT-124`)
- **`EMOL07v0` (`Tier A+` → `Tier A`):** Preflight/registry certification grounded at `Tier A`; reconciled prose `80 SEP rules` vs `metrics.separation_rules_enforced = 100` and stale `v128.0.0` (`3,232`) baseline.
- **`EMOL07vC` (`Tier A+` → `Tier B`):** Live GTEx v8 profile spans only `n=3` paired hubs (`GLP1R` SN = `null`/`bot_MISS`); SciPy asymptotic `spearmanr` `p=0.0` for `rho=-1.0` is an `n=3` artifact (exact two-sided permutation `p = 2/3! = 0.3333`).
- **`EMOL07vE` (`Tier A+` → `Tier B`):** Live STRING v12 24-hub / 34-edge subgraph yields disconnected SOCE-to-Lamina/NAD+ proximity (`connected=false`, `closest_distance=null`, `empirical_z_score=null`).
- **`EMOL07vF` & `EMOL07vJ` (`Tier A+` → `Tier A`):** Module contract/firewall verifications (`entermol.network.compose_mechanism_edges` and `SEP-031` CRISPRi non-equivalence) grounded at `Tier A`.
- **`EMOL07vM` (`Tier A+` → `Tier B`):** 4-regime parameterized combination contract audit recorded `0/4` Bliss-vs-HSA sign disagreements (magnitude/CI disagreement only); incoming prose overclaimed sign divergence.
- **`EMOL07vO` (`Tier A+` → `Tier B`):** OpenFDA FAERS query used unnested top-level `AND` (`patient.drug.medicinalproduct:X+AND+patient.drug.drugcharacterization:1`), matching any report containing drug `X` alongside *any other* primary-suspect drug, producing median `1.003x` (max `1.047x`) rather than `BRIDGE-010`'s `10.4x–103.3x` true-PS bystander inflation.
- **`EMOL07vQ` (`Tier A+` → `Tier B`):** Archived `modality_contract_checks` recorded `full_valid=false` and `partial_missing_detected=false` across all `11/11` modalities due to a return-key mismatch in `run_emol07_suite.py`, contradicting the incoming `11/11` verified claim.
- **`EMOL07vZ` (`Tier A+` → `Tier A`):** `enter-mol-trace/1.0` closure (`EMCD closed=True`, `EMRA=29.5125`) grounded at `Tier A` and reconciled from `v128.0.0` (`3,232` studies) to `v130.0.0` (`3,286` studies / `113` suites).
