# Forensic Audit & Hardening Log: Suite `rHMed` (`rHMed_ALL_R2`, `v117.0.0`, `DRIFT-111`)

**Date:** 2026-12-27 | **Release:** `enter-conjectures v117.0.0` | **Grader:** `enter-conjectures-grader v2.101.0` | **Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0`

## 1. Incoming Bundle Audit & Bugs Fixed

| # | Defect Found in Incoming `rHMed_ALL_R2` Bundle | Root Cause | Hardened Fix in `v117.0.0` |
|---|---|---|---|
| 1 | `ENTER-SHA256-MANIFEST-R2.txt` line 5 reported `# Files-Sealed: 2173545` (total bytes instead of file count) and lacked JSON tri-schema manifests | Text manifest writer emitted total byte count rather than `len(entries)` and omitted `ENTER-SHA256-MANIFEST/2.0` JSON schemas | Rebuilt unified `115`-file tri-schema + Merkle JSON manifests (`SHA256_MANIFEST_rHMed.json`, `sha256_manifest.json`, `ENTER_SHA256_MANIFEST.json`) and fixed `ENTER-SHA256-MANIFEST-R2.txt` (`Files-Sealed: 115`) |
| 2 | Hardcoded scratch/container paths across all 3 pipeline scripts (`CACHE_DIR`, `PKG_ROOT`, `RES_DIR`, and container path in `GH_DIR` in `step2_run_rhmed_100_r2.py:24`) | Scripts retained local execution paths from staging | Scrubbed into portable env-var-driven `src/rhmed_suite/` (`RHMED_CACHE_DIR`, `ENTER_GENOMICS_PKG_ROOT`, `ENTER_CONJECTURES_DATA_DIR`, `RHMED_RESULTS_DIR`); verified `0` forbidden path tokens |
| 3 | Bare `assert` statement in `step2_run_rhmed_100_r2.py:632` and `22` bare `assert`s + hardcoded scratch `RES_DIR` in `test_rhmed_r2_suite.py` | Standard `assert` is stripped under `python3 -O`, causing vacuous `-O` test passes | Replaced bare `assert` in `step2_run_rhmed_100_r2.py` with explicit `RuntimeError`; upgraded `tests/rHMed/test_rhmed_r2_suite.py` to repo-portable `_check()` / `pytest.fail()` (`12/12` PASS in both standard and `-O` modes) |
| 4 | Notebook Cells 1–4 in `rHMed001_rHMed100_EnterGenomics_Pipeline_R2.ipynb` contained Colab `/content/drive` and scratch `/tmp/` paths | Unscrubbed Colab/staging notebook cells | Scrubbed all cells and outputs to portable `ENTER_CONJECTURES_ROOT` / `RHMED_RESULTS_DIR` (`0` forbidden path tokens) |
| 5 | Missing normalized `ENTER-KIS 2.0` claims JSONL for `enter-connections` ingestion | Bundle shipped `rHMed_R2_kg_merge_edges.json` (`100` edges) without normalized `claims.jsonl` | Generated `results/rHMed/rHMed_enter_connections_claims.jsonl` (`100` atomic `ENTER-KIS 2.0` claims with `suite_id="rHMed"`, `source_suite="rHMed"`, `kis_version="2.0"`) |

## 2. Verified Scientific & Grading Summary

- **Scope:** `100` live herbal-medicine genomics studies (`rHMed001`–`rHMed100`) across `10` tracks (`A`–`J`), invoking all `11/11` `enter-genomics` packages on `100/100` studies (`PUBLIC_DATA_ONLY=true`, `MISSING_AS_ZERO=false`, `BAR_INCREMENT=0`).
- **Live Data Scale:** `13,672` GTEx v8 cis-eQTL rows (`64` genes), `1,357` GTEx v8 sQTL rows (`16` isoform genes), `136/136` (`100.0%`) Open Targets GraphQL v4 coverage, `8` live OpenFDA FAERS element-wise True-PS botanical audits (`Saw Palmetto 98.93x`, `Echinacea 33.21x`, `Black Cohosh 24.98x`, `Ashwagandha 9.04x`, `Lavender 7.41x`, `Fenugreek 4.46x`, `Kava 3.88x`, `Curcumin 0% True-PS`), Broad MitoCarta 3.0 enrichment (`NAD_biosynthesis_and_metabolism` OR=`24.07`, $q=0.0333$; `Mitophagy` OR=`24.07`, $q=0.0333$), `artemisinin` unique CNS-MPO `6.000` Pareto frontier, UniProt `HTR2A` residue 242 divergence (Human `S` vs. Mouse/Rat `A`), and 10-track LOTO-CV (`Brier=0.26379`, `AUROC=0.237`).
- **Decoupled Grading (`enter-conjectures-grader v2.101.0`, `DRIFT-111`):** `100/100` **`S1_GOLD`** rigor (`99` `K1_LIVE_GENOMIC_SUPPORT` $	o$ `A+`, `1` `K2_NOMINAL_SUPPORT_CONTEXT_DEPENDENT` on `rHMed085` $	o$ `A` / `A+` per live grader).
