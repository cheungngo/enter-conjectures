# Forensic Audit & Upgrade Ledger — Suites `108Dv` & `108F` (`v3.0.0` → `v3.1.0`)

This audit documents all **11 concrete defects** identified across Suite `108Dv` (`108DvA`–`108DvT`) and Suite `108F` (`108FvA`–`108FvT`) during repository integration and hardening into `enter-conjectures` **v3.0.0** (`D1`–`D2`, `F1`–`F4`) and **v3.1.0** (`D3`–`D7`), together with live recomputations, patched code, and full cryptographic verification.

---

## Suite `108Dv` v3.1.0 Full Incorporation & Live-Recomputed Fixes (`D3`–`D7`)

### D3 — `108DvQ` Swapped EPIC Annotation Table (`290/290` `Unknown` Genes & `NFKB1 min q = NaN`) (`CRITICAL`)
- **Finding**: `run_108DvQ()` loaded `EPIC_target_S11_annotation.csv` (the 660-CpG skeletal muscle calcium-handling panel from `108DvI`) instead of the 290-CpG centenarian immune-checkpoint annotation, leaving all 290 rows in `108DvQ_corrected_290cpg_results.csv` with `gene = "Unknown"` and `historical NFKB1 min q = nan`.
- **Fix & Live Result**: Extracted the verified 290-CpG gene mapping (`15` immune/longevity genes) into `GSE276957_290cpg_gene_map.csv`, patched `run_108DvQ()`, and live-recomputed `108DvQ` (`16` verified Centenarians $\ge 100$y vs `9` Offspring/Younger $< 100$y). All `290/290` CpGs are now gene-resolved (`0 Unknown`), and all `5/290` FDR<0.05 CpGs are identified:
  - `cg07281781` (**`PDCD1`**, $\Delta\beta = -0.034$, Hedges' $g = -2.24$, $q = 0.0114$)
  - `cg21583111` (**`NFKB1`**, $\Delta\beta = -0.050$, Hedges' $g = -2.10$, $q = 0.0119$)
  - `cg06175418` (**`TCF7`**, $\Delta\beta = +0.090$, Hedges' $g = +1.43$, $q = 0.0223$)
  - `cg20725586` (**`CD28`**, $\Delta\beta = +0.120$, Hedges' $g = +1.35$, $q = 0.0287$)
  - `cg01820374` (**`LAG3`**, $\Delta\beta = -0.055$, Hedges' $g = -1.46$, $q = 0.0287$)

### D4 — `108DvI` (`GSE268218`) 100%-`Old` Age-Group Misclassification & Swapped S04/S11 Annotation (`CRITICAL`)
- **Finding**: Two compound bugs affected `run_108DvI()`:
  1. `is_old = "old" in title.lower() or "aged" in txt.lower()` matched the word `"aged"` inside a shared GEO study-level description field for **all 42 samples**, misclassifying all 22 `Young Adult Cells` samples as `Old`, collapsing `108DvI_strata_audit.csv` to a single `Old` column, and rendering the `Age × Time` interaction design matrix rank-deficient (`0/660` FDR<0.05, `7` nominal).
  2. `run_108DvI()` read `EPIC_target_S04_annotation.csv` (`290` rows, `0` overlap with the `660` calcium CpGs) instead of `EPIC_target_S11_annotation.csv` (`660` rows, `100%` overlap), leaving all `660` rows labeled `gene = "Unknown"` and `ATP2A2 = 0 nominal`.
- **Fix & Live Result**: Scoped age parsing strictly to `Sample_title` (`("old" in title.lower() or "aged" in title.lower()) and ("young" not in title.lower())`), switched annotation to `EPIC_target_S11_annotation.csv`, and live-recomputed `108DvI`:
  - `108DvI_strata_audit.csv` now properly balances `Old` vs `Young` across all 4 myoblast differentiation timepoints (`0h`: 4 Old / 7 Young; `72h`: 4 Old / 7 Young; `7d`: 3 Old / 6 Young; `10d`: 4 Old / 2 Young; `Tissue`: 5 Old).
  - All `660/660` CpGs are gene-resolved (`0 Unknown`).
  - Live `Age × Time` interaction yields **`1/660` CpGs FDR<0.05** (`34` nominal $p < 0.05$; `ATP2A2 = 5` nominal), led by the core store-operated calcium entry / excitation–contraction triad:
    - `cg16105258` (**`STIM1`**, $\beta = +0.186$, $p = 3.99 \times 10^{-7}$, **$q = 2.63 \times 10^{-4}$**)
    - `cg25593258` (**`ATP2A2`**, $\beta = -0.051$, $p = 1.90 \times 10^{-4}$, $q = 0.0628$)
    - `cg16973694` (**`ORAI1`**, $\beta = +0.103$, $p = 3.39 \times 10^{-4}$, $q = 0.0719$)
    - `cg17423264` (**`JPH2`**, $\beta = +0.197$, $p = 4.36 \times 10^{-4}$, $q = 0.0719$)
    - `cg13362272` (**`CACNA1S`**, $\beta = +0.146$, $p = 5.93 \times 10^{-4}$, $q = 0.0783$)

### D5 — Full `results/108Dv/` Incorporation & Cryptographic `SHA256_MANIFEST_108Dv.json` (`HIGH`)
- **Finding**: In v3.0.0, `results/108Dv/` held only 2 summary files because the raw archive exceeded the 45 MiB transfer limit (due to 52.7 MB of cached intermediate matrices).
- **Fix**: Incorporated all **20 study directories** (`results/108Dv/studies/108DvA_*`–`108DvT_*`, `56` CSV/JSON files, `0.55 MB`), all **4 publication-grade PNG figures** (`results/108Dv/figures/Fig1..Fig4`, `0.64 MB`), `EC2026_108Dv_MASTER_REPORT.md`, `EC2026_108Dv_MASTER_SUMMARY.json`, `EC2026_108Dv_VERIFIED_SUMMARY.json`, `EC2026_108Dv_BOUNDARY_LEDGER.csv`, and `results/108Dv/SHA256_MANIFEST_108Dv.json` covering all **64 files**.

### D6 — `suite_108dv` `main()` Entrypoints & `studies/108Dv_run_suite.py` No-Op CLI Bug (`HIGH`)
- **Finding**: In v3.0.0, `run_part1_108dv.py`, `run_part2_108dv.py`, and `finalize_108dv.py` wrapped execution behind `RUN_PART1 = False` / `RUN_PART2 = False` / `RUN_FINALIZE = False` without defining `main()`, so `studies/108Dv_run_suite.py --phase {part1,part2,finalize}` silently exited as a no-op.
- **Fix**: Added clean `main()` functions and `if __name__ == "__main__": main()` guards to all three pipeline modules, removed all hardcoded container paths in favor of `EC108DV_BASE`, and updated `studies/108Dv_run_suite.py` to invoke `main()` directly.

### D7 — `README.md` Broken Paths & Incomplete `requirements.txt` (`MODERATE`)
- **Finding**: v3.0.0 `README.md` linked to non-existent `docs/AUDIT_108Cv_v2.1.md` (actual file: `docs/AUDIT_108Cv_v2_to_v2_1.md`) and referenced `notebooks/EC2026_Ageing_12Studies_ClaudeConjectures.ipynb` (actual file: `notebooks/108BvA_vL_enter_conjectures_v2.ipynb`), while `requirements.txt` omitted `statsmodels`, `scikit-learn`, `seaborn`, `openpyxl`, and `h5py`.
- **Fix**: Corrected all documentation links and filenames, expanded `requirements.txt` to match `pyproject.toml` + `suite_108dv` dependencies, and added an automated `README.md` link-integrity test to `tests/test_enter_conjectures.py`.

---

## Suite `108Dv` v3.0.0 Fixes (`D1`–`D2`)

### D1 — Invalid JSON Literals in `Programme_108Dv_20Studies.ipynb` Cell 12 (`CRITICAL`)
- **Finding**: Raw JSON `false`/`true`/`null` raised `NameError` upon Colab execution.
- **Fix**: Converted embedded ledger cells to `json.loads(r'''...''')` and verified AST/bytecode compilation of every code cell.

### D2 — Misplaced `from __future__ import annotations` & Hardcoded Sandbox Paths (`CRITICAL`)
- **Finding**: `from __future__ import annotations` appeared after executable statements, raising `SyntaxError`, and `core_108dv.py` hardcoded a container-specific path.
- **Fix**: Hoisted `from __future__ import annotations` to module top across all `suite_108dv` modules and notebook cells, and switched paths to `os.environ.get("EC108DV_BASE", ...)` / `os.environ.get("EC108DV_PREV_108CV", ...)`.

---

## Suite `108F` v3.0.0 Fixes (`F1`–`F4`)

### F1 — `GSE268487` Ensembl-to-HGNC Live Recomputation in `108FvH` & `108FvN` (`CRITICAL`)
- **Fix & Live Result**: Mapped **36,282 genes** via NCBI `Homo_sapiens.gene_info.gz` (100% module coverage):
  - **`108FvH` (`GSE268487` Sen vs Qui)**: `A08_Nuclear_Lamina` ($g = -3.29, \text{FDR} = 0.018$), `A29_Chromatin_Maintenance` ($g = -9.08, \text{FDR} = 8.0 \times 10^{-4}$), and `A28_Cellular_Senescence` ($g = +2.80, \text{FDR} = 0.040$) survive quiescence control, whereas `cGAS_STING_IFN` ($g = -3.24, \text{FDR} = 0.023$) and `A26_Inflammatory_Signaling` ($g = -3.59, \text{FDR} = 0.018$) do not.
  - **`108FvN` (`GSE268487` Sen vs Qui & Sen vs Pro)**: `Catabolism` is lower in Sen vs Qui ($g = -2.06, p = 0.035$), flipping `Catabolism` and `GENE_SAT1` to `sign_consistent = False` ($I^2 = 82.4\% / 85.0\%$).

### F2 — `108FvQ` Paired `GSE8479` (`n=14`), BeadChip Collinearity Discovery & `GSE5086` Cleanup (`HIGH`)
- **Fix & Forensic Discovery**: Recomputed exact paired $d_z$ (`n=14` `OE - O` pairs), uncovered 100% Illumina BeadChip batch collinearity for `OE` (chips `1461896002`/`1461896003` with zero `Y`/`O` controls; flagged `BATCH_CONFOUNDED_CHIP_COLLINEAR`), removed 3 empty `GSE5086` `NaN` columns, and logged `bot_MISS[PUBLIC_SAMPLE_LEVEL_AGE_NOT_IN_GSE5086_SERIES_MATRIX]`.

### F3 — `108FvA` Metric Conflation Schema Fix (`MODERATE`)
- **Fix**: Replaced `abund_spearman_r` / `imb_spearman_r` with `effect_metric` (`spearman_r` vs `hedges_g`), `abund_effect`, and `imb_effect`.

### F4 — `108FvR` `Baseline_BatchOnly` Small-N Fold-Prior Artifact & Portable `OUT_DIR` (`MODERATE`)
- **Fix**: Annotated `Baseline_BatchOnly` (`oof_auc = 0.170`) as `SMALL_N_FOLD_PRIOR_ARTIFACT` (true chance = `0.500`), added within-fold `mean_fold_auc` to `cv_logistic_l2()`, and made `OUT_DIR` configurable via `EC108F_OUT_DIR`.

---

## Suite `108F` v3.2.0 Pipeline Hardening, Result Synchronization & README Upgrade (`F5`–`F10`)

### F5 — Broken `studies/108F_run_suite.py` CLI (`CRITICAL`)
- **Finding**: `studies/108F_run_suite.py --summary` crashed with `KeyError: "['axis', 'verdict'] not in index"` against `108FvT_final_adjudication.csv`; `--phase phase3` imported a non-existent `run_phase3` module (`ModuleNotFoundError`); and `--phase phase1/phase2/phase4` imported modules without invoking `main()`, exiting as silent no-ops.
- **Fix**: Fixed `--summary` to display `["hypothesis", "final_grade", "therapeutic_direction", "adjudication"]`, wired `--phase {download,phase1,phase2,phase2_3,phase4,all}` directly to callable `main()` entrypoints, and verified CLI execution in `pytest`.

### F6 — Stale Pre-F1 Quiescence-Control Prose in `108FvH` / `108FvT` / `108F_MASTER_SUMMARY` (`HIGH`)
- **Finding**: After v3.0.0 `F1` live recomputation on `GSE268487`, `A08_Nuclear_Lamina` ($g = -3.29, \text{FDR} = 0.018$) and `A29_Chromatin_Maintenance` ($g = -9.08, \text{FDR} = 8.0 \times 10^{-4}$) survived quiescence control, whereas `cGAS_STING_IFN` ($g = -3.24, \text{FDR} = 0.023$) and `A26_Inflammatory_Signaling` ($g = -3.59, \text{FDR} = 0.018$) did **not**. However, `108FvH_summary.json` (`mechanistic_ceiling`), `108FvT_final_adjudication.csv`, `108FvT_summary.json`, and `108F_MASTER_SUMMARY.json` still contained stale pre-F1 prose claiming `cGAS-STING/IFN` survived quiescence control.
- **Fix**: Synchronized all four summary/adjudication artifacts with the verified F1 numbers and re-hashed `SHA256_MANIFEST_108F.json`.

### F7 — Pipeline Source Desynchronization, Import Side Effects & Live `mean_fold_auc` (`CRITICAL`)
- **Finding**: `run_phase4_and_package.py` executed `build_entrez_map()` at import time (crashing on import without staged `GPL570.annot.gz`), lacked `EC108F_BASE` portability across `core_108f.py`/`download_108F_public.py`/`probe_manifest.py`, did not strip the leading space in `GSE268487` column `" qui1"`, and had not yet populated `mean_fold_auc` into `108FvR_physical_function_cv.csv`. Separately, `suite_108cv/v2_1_recompute.py` retained a `/working_dir/` fallback path.
- **Fix**: Made `get_entrez_map()` lazy with `Homo_sapiens.gene_info.gz` priority, standardized `EC108F_BASE` across all `suite_108f` modules, removed the last `/working_dir/` fallback in `src/`, synced native F1–F4 schemas into `run_phase1.py`/`run_phase4_and_package.py`, and live-computed within-fold `mean_fold_auc` on `PXD021652` (`Nuclear_Lamina_Pore = 0.822`, `Mitochondrial_OXPHOS_ATP = 0.767`, `Integrated_Mito_Nuclear_Ca = 0.750`, `Calcium_SR = 0.567`, `Baseline_BatchOnly = 0.219`).

### F8 — Portable `notebooks/Programme_108F_20Studies.ipynb` Rebuild (`HIGH`)
- **Finding**: Cell 10 of `Programme_108F_20Studies.ipynb` retained hardcoded `/working_dir/` paths and pre-F1/F4 source code.
- **Fix**: Rebuilt the 11-cell notebook directly from the upgraded portable `suite_108f` modules with 100% AST-passing cells and zero `/working_dir/` references.

### F9 — `README.md` MILES Accession Correction (`GSE104815` → `GSE107894`) & Full `108F` Documentation (`HIGH`)
- **Finding**: `README.md` cited `GSE104815` instead of `GSE107894` for MILES (`108FvF`) and omitted the 20-study `108F` results table and 3 publication figures (`Fig01`–`Fig03`).
- **Fix**: Corrected the accession to `GSE107894`, added the full 20-study `108F` results table, embedded `Fig01`–`Fig03`, and updated Quickstart CLI commands for `v3.2.0`.

### F10 — Expanded Automated Regression & Cryptographic Integrity Tests (`MODERATE`)
- **Fix**: Added `TestSuite108Fv32HardeningAndSync` in `tests/test_enter_conjectures.py` validating `108F_run_suite.py --summary`, side-effect-free imports, `108FvH`/`108FvT` F1 prose sync, `108FvR` `mean_fold_auc`, `Programme_108F_20Studies.ipynb` AST/portability, `README.md` `GSE107894` accuracy, and all 4 suite SHA-256 manifests.
