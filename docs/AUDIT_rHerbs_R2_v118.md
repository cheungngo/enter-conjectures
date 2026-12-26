# Forensic Audit & Hardening Log: Suite `rHerbs` (`rHerbs_R2`, `v118.0.0`, `DRIFT-112`)

**Date:** 2026-12-27 | **Release:** `enter-conjectures v118.0.0` | **Grader:** `enter-conjectures-grader v2.102.0` | **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0`

## 1. Incoming Bundle Audit & Bugs Fixed

| # | Defect Found in Incoming `rHerbs_R2` Bundle | Root Cause | Hardened Fix in `v118.0.0` |
|---|---|---|---|
| 1 | Leaked container output path in `src/rherbs_r2_package.py:13` plus hardcoded scratch `/tmp/rherbs_work`, `/tmp/enter-genomics`, and Colab `/content/drive` paths across all `5` `src/*.py` modules | Local staging/Colab paths left in packaging and pipeline modules | Scrubbed into portable env-var-driven `src/rherbs_suite/` (`RHERBS_WORK_DIR`, `RHERBS_CACHE_DIR`, `RHERBS_OUT_DIR`, `ENTER_GENOMICS_GLOB`); verified `0` bare `assert`s and `0` forbidden path tokens across all `6` modules |
| 2 | Hardcoded `/tmp/rherbs_work`, `/tmp/enter-genomics`, and unguarded external `cgr_enter`/`enter_fmap` imports in `tests/test_rherbs_r2_suite.py` | Test suite assumed Colab/scratch filesystem layout | Upgraded to repo-portable, offline `-O`-safe `tests/rHerbs/test_rherbs_r2_suite.py` (`12/12` PASS in standard and `-O` modes) |
| 3 | Colab `/content/drive` and scratch `/tmp/` paths in Cells 1–2 of `rHerbs_R2_001_100_Colab.ipynb` | Unscrubbed Colab bootstrap cells | Scrubbed to portable `ENTER_CONJECTURES_ROOT` / `RHERBS_RESULTS_DIR` (`0` forbidden path tokens) |
| 4 | Python builtin interpolation typo (`$p_<built-in function min>$`) in `rherbs_r2_001_100_summary.md` | Unquoted `min` inside f-string | Fixed to `$p_{min}$` in `docs/Suite_rHerbs_R2_Master_Summary.md` |
| 5 | Missing normalized `ENTER-KIS 2.0` claims JSONL & unified tri-schema+Merkle manifest aliases | Bundle shipped `SHA256_MANIFEST_R2.json` without `claims.jsonl` or repo-standard aliases | Generated `results/rHerbs/rHerbs_enter_connections_claims.jsonl` (`100` normalized `ENTER-KIS 2.0` claims) and sealed `111` files under tri-schema+Merkle `ENTER-SHA256-MANIFEST/2.0` |

## 2. Verified Scientific & Decoupled Grading Summary

- **Scope:** `100` live herbal-genomics studies (`rHerbs001`–`rHerbs100`) across `10` tracks (`1`–`10`), `11/11` `enter-genomics` packages, `53/100` BH-FDR significant ($q < 0.05$), `31` explicit `bot_MISS` tokens (`-27.9%` vs R1), `16/22` live OpenFDA FAERS True-PS terms (`Kratom 92%`, `Kava 25%` vs `Turmeric 0%` / `Valerian 50.0x` bystander inflation), `20/20` live GWAS Catalog v2 genes, full-probe `GSE43292` (`33,297` probes, $eta=+0.1376$, $p=10^{-6}$), `GSE67504` (`27,561` probes, `ACAT p=0.0018/0.0035`), `GSE74000` (`54,613` probes, `39` DEGs), and OOF calibration (`5-Wave LOWO-CV Brier=0.04447`, `10-Track LODO-CV Brier=0.04160`, `AUROC=0.9983`).
- **Decoupled Grading (`enter-conjectures-grader v2.102.0`, `DRIFT-112`):** `100/100` **`S1_GOLD`** methodological rigor paired with decoupled finding tiers (`53` BH-FDR significant $q < 0.05$ $	o$ `A+`, `3` nominal $p < 0.05$ / $q \ge 0.05$ $	o$ `C`, `44` bounded nulls $p \ge 0.05$ $	o$ `D`).
