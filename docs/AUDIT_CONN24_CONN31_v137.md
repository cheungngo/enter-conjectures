# Forensic Audit & DRIFT-131 Reconciliation — Suites CONN24–CONN31 (`v137.0.0`)

- **Repository Release:** `enter-conjectures v137.0.0` (*Molecular Resilience Atlas 79.0*, `3,562` studies across `141` suites)
- **Grader Release:** `enter-conjectures-grader v2.121.0` (`DRIFT-131`)
- **Merkle Manifest:** `ENTER-SHA256-MANIFEST/2.0` (`76` sealed files, root `eb32bf6b41f9204fc31a7369e0ed1c0412ab145e698d7a8323a846f87639b4df`)

## 1. Code, Notebook & Data Hygiene Fixes
- Scrubbed **15 hardcoded path leaks** (`/tmp/` and `/content/`): 8 in `src/suite_conn24_conn31/run_conn24_to_conn31.py`, 1 in `src/suite_conn24_conn31/stage1_fetch_conn24_31.py`, 1 in incoming test script (replaced with `-O`-safe `tests/CONN24_CONN31/test_conn24_conn31_suites.py`), and 5 in `notebooks/Programme_CONN24_CONN31_56Studies.ipynb`.
- Verified **0 bare `assert`** statements across all production scripts and **0 RFC-8259 JSON violations** across all JSON artifacts.
- Normalized 56 per-study JSON files under `results/CONN24_CONN31/studies/` and generated 56 `ENTER-KIS-CLAIM/2.0` claim records in `results/CONN24_CONN31/CONN24_CONN31_enter_connections_claims.jsonl`.
- Reconciled stale `enter-conjectures v130.0.0` references to `v136.0.0 -> v137.0.0` (`3,562` studies / `141` suites).

## 2. Decoupled Two-Axis Grading (`DRIFT-131`)
Incoming self-grading claimed `56/56 S1_GOLD` (`47 A+ / 9 A`). Under `ENTER-SIS 4.4` decoupled grading (`v2.121.0`):

| Certified Tier | Rigor Tier | Count | Studies | Rationale |
| :--- | :--- | ---: | :--- | :--- |
| **A+** | `S1_GOLD` | 31 | `CONN24vA`–`vF`, `CONN25vA`–`vC`/`vE`–`vF`, `CONN26vA`–`vF`, `CONN27vA`/`vC`/`vE`–`vF`, `CONN28vB`–`vE`, `CONN29vB`–`vF`, `CONN31vD` | Live non-degenerate multi-modal empirical verification |
| **A** | `S1_GOLD` | 16 | `CONN25vD`, `CONN27vB`, `CONN28vA`, `CONN24vG`–`CONN30vG`, `CONN31vA`–`vC`, `CONN31vE`–`vG` | Baseline/assay-bounded/series-closure/governance studies |
| **B** | `S1_GOLD` | 3 | `CONN27vD`, `CONN28vF`, `CONN29vA` | Carry-forward `CONN20vE` AFR=0 LD artifact (`CONN27vD`), `0` ChEMBL activity cliffs from `CONN18` (`CONN28vF`), HPA v26.0 `{'Unknown': 76}` schema mismatch (`CONN29vA`) |
| **M** | `S5_STAGED_ONLY` | 6 | `CONN30vA`–`CONN30vF` | Deferred Colab High-RAM streaming contracts (`bot_MISS[COLAB_HIGH_RAM_REQUIRED:...]`, zero executed biological data) |
