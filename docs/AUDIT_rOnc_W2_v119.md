# Forensic Integration Audit: Suite `rOnc` Wave-2 (`rOnc_W2_R1`, `v2.0.0`, `v119.0.0`, `DRIFT-113`)

- **Repository Release:** `cheungngo/enter-conjectures v119.0.0` (`Molecular Resilience Atlas 61.0`)
- **Grader Release:** `enter-conjectures-grader v2.103.0` (`DRIFT-113`, `2,526` studies across `106` suites)
- **Knowledge Engine:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS rules PASS)
- **Unified Suite Scope:** `41` live public-data oncology studies (`rOnc000`–`rOnc040`: Wave 1 `rOnc000`–`rOnc020` [21] + Wave 2 `rOnc021`–`rOnc040` [20] across Tracks A–J, `11/11` `enter-genomics` packages, `152` deduplicated public dataset streams).

## 1. Forensic Code, Data & Manifest Checks
1. **Zero Bare `assert` Statements (`-O`-Safe):** AST verification across all `14` modules in `src/ronc_suite/` and all test suites confirmed `0` bare `assert` statements; dual-mode `python3 -m pytest` and `python3 -O -m pytest` pass with `0` failures.
2. **Zero Hardcoded Container/Colab Paths:** Scanned all `src/ronc_suite/*.py`, `notebooks/rOnc021_rOnc040_EnterGenomics_Suite.ipynb`, and `results/rOnc/` JSON/JSONL/CSV artifacts (`0` `/working_dir/`, `/tmp/`, `/content/drive`, or `MyDrive` leaks).
3. **Strict RFC-8259 JSON & Typed `bot_MISS` Preservation:** All `41` study JSONs, `rOnc_W2_Master_Summary.json`, and `ENTER-KIS 2.0` JSONLs parse cleanly with `allow_nan=False` (`0` `NaN`/`Infinity` tokens); typed `bot_MISS` tags on `rOnc025` (`AMPLICONREPOSITORY`) and `rOnc034` (`CGGA`) are preserved with `zero_imputed = False`.
4. **Unified Claims & Quad-Aliased Merkle Seal:** Normalized all `41` unified claims (`rOnc000`–`rOnc040`) with `suite_id="rOnc"`, `source_suite="rOnc"`, and `kis_version="2.0"` into `results/rOnc/rOnc_enter_connections_claims.jsonl`, and sealed all files in `results/rOnc/` under `ENTER-SHA256-MANIFEST/2.0` (`ENTER_SHA256_MANIFEST.json` + `SHA256_MANIFEST_rOnc.json`, preserving `SHA256_MANIFEST_rOnc_R1.json` and `SHA256_MANIFEST_rOnc_W2.json`).

## 2. Decoupled Two-Axis Grading (`DRIFT-113`)
- **Wave 2 (`rOnc021`–`rOnc040`, `20` studies):** `20/20 S1_GOLD` — `18 A+`, `1 A` (`rOnc025` `BUB1B` SAC vulnerability after `MKI67` residualization), `1 D` (`rOnc039` empirical falsification of `6/6` viral pan-cancer claims & `26.1%` unadjusted random-panel false positives).
- **Unified Suite `rOnc` (`rOnc000`–`rOnc040`, `41` studies):** `41/41 S1_GOLD` — **`33 A+`, `4 A`, `1 B`, `3 D`** (zero inflation of falsified/confounded findings).
