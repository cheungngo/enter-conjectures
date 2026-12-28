# Forensic Audit & DRIFT-133 Reconciliation — Suite `jMolPSY` Waves 3–5 (`v139.0.0`)

- **Repository Release:** `enter-conjectures v139.0.0` (*Molecular Resilience Atlas 81.0*, `3,962` studies across `142` suites)
- **Grader Release:** `enter-conjectures-grader v2.123.0` (`DRIFT-133`)
- **Integrated Scope:** `+300` studies (`jMolPSY201`–`jMolPSY500`, Waves 3–5) extending unified `jMolPSY` from `100` to **`400` integrated studies** (Wave 1 `001`–`100` + Waves 3–5 `201`–`500`; Wave 2 `101`–`200` not attached and explicitly tracked as pending — zero fabrication).
- **Merkle Manifest:** `ENTER-SHA256-MANIFEST/2.0` (`425` sealed files, root `2b60053bff74e8313e522f7a2c4f6a477fa6ec6dfa39e06dc5aab24e3fdcedd5`)

## 1. Code, Notebook & Schema Hardening
- Scrubbed **31 hardcoded path leaks** (`/tmp/`, `/content/`, and container `/working_dir/...`) across all 6 Stage 1/2 scripts, 3 incoming test files, and 3 Jupyter notebooks.
- Eliminated **19 bare `assert` statements** (`3` production bare `assert`s in `stage2_3_run_and_package_wave{3,4,5}.py` replaced with explicit `RuntimeError` guards + `16` bare `assert`s in incoming Wave-3 tests replaced by `-O`-safe `tests/jMolPSY/test_jmolpsy_suite.py`).
- Harmonized Wave 4/5 schema drift (`evidence_tier` -> `rigor_tier: "S1_GOLD"`, `genes_audited` -> `genes`, `n_genes_bot_miss` -> `bot_miss_count`) and verified **0 RFC-8259 JSON violations** across all `309` incoming JSON files.

## 2. Decoupled Two-Axis Grading (`DRIFT-133`)
- **Wave 3 (`jMolPSY201`–`300`):** `100/100 S1_GOLD` — **`76 A+ / 11 A / 13 D`** (`jMolPSY299`/`300` decoupled to `Tier A`).
- **Wave 4 (`jMolPSY301`–`400`):** `100/100 S1_GOLD` — **`77 A+ / 14 A / 9 D`** (`jMolPSY399`/`400` decoupled to `Tier A`).
- **Wave 5 (`jMolPSY401`–`500`):** `100/100 S1_GOLD` — **`81 A+ / 10 A / 9 D`** (`jMolPSY499`/`500` decoupled to `Tier A`).
- **Unified `jMolPSY` (`400` integrated studies):** **`400/400 S1_GOLD`** — **`306 A+ / 49 A / 3 B / 42 D`**.
