# Forensic Audit & DRIFT-132 Reconciliation — Suite `jMolPSY` (`v138.0.0`)

- **Repository Release:** `enter-conjectures v138.0.0` (*Molecular Resilience Atlas 80.0*, `3,662` studies across `142` suites)
- **Grader Release:** `enter-conjectures-grader v2.122.0` (`DRIFT-132`)
- **Merkle Manifest:** `ENTER-SHA256-MANIFEST/2.0` (`106` sealed files, root `3fa6a98b5d57f91f951c29fa62d37906f734d803c00add2062e27195e409e779`)

## 1. Hygiene, Path-Hardening & Verification
- Scrubbed **17 hardcoded path leaks** (including raw container `/working_dir/...` paths, `/tmp/`, and `/content/`) across `stage1_fetch_live_public_data.py` (1), `stage2_run_all_100_jmolpsy_studies.py` (4), incoming test script (1, replaced with `-O`-safe `tests/jMolPSY/test_jmolpsy_suite.py`), and `jMolPSY_001_100_Complete_Pipeline.ipynb` (11).
- Stripped `__pycache__` `.pyc`/`.pyo` binaries from the incoming bundle; verified **0 bare `assert`s** and **0 RFC-8259 JSON violations** across all `102` JSON files.
- Normalized 100 study JSONs under `results/jMolPSY/studies/` and generated 100 `ENTER-KIS-CLAIM/2.0` records in `results/jMolPSY/jMolPSY_enter_connections_claims.jsonl`.

## 2. Decoupled Two-Axis Grading (`DRIFT-132`)
Incoming self-grading reported `100/100 S1_GOLD` (`75 A+ / 11 A / 3 B / 11 D`). Under `ENTER-SIS 4.4` (`v2.122.0`):
- **`Tier A+` (`72`):** Live multi-omic, structural, splicing, bioenergetic, synaptic, chrX, spatial, and pharmacovigilance discoveries.
- **`Tier A` (`14`):** `11` originally self-graded `Tier A` studies + `3` calibration/capstone governance studies (`jMolPSY010`, `jMolPSY059`, `jMolPSY100`) decoupled from `A+` to `A`.
- **`Tier B` (`3`):** `jMolPSY002`, `jMolPSY003` (`BOUNDED_NO_BRAIN_SQTL_GTEX`), `jMolPSY024` (`SUGGESTIVE_INDIRECT_BRIDGE`).
- **`Tier D` (`11`):** All `11` empirical falsifications & whole-blood quarantines preserved verbatim (`jMolPSY013`, `015`, `020`, `021`, `023`, `026`, `052`, `053`, `056`, `081`, `085`).
