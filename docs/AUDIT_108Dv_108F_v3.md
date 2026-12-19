# Forensic Audit & v3.0.0 Upgrade Ledger — Suites `108Dv` & `108F`

This audit documents all **6 concrete defects** identified across Suite `108Dv` (`108DvA`–`108DvT`) and Suite `108F` (`108FvA`–`108FvT`) during repository integration into `enter-conjectures` **v3.0.0**, together with live recomputations, patched code, and cryptographic verification.

---

## Suite `108Dv` Fixes (`D1`–`D2`)

### D1 — Invalid JSON Literals in `Programme_108Dv_20Studies.ipynb` Cell 12 (`CRITICAL`)
- **Finding**: Cell 12 assigned `VERIFIED_SUMMARY = { ... }` using raw JSON booleans/nulls (`false`, `true`, `null`) rather than Python `False`/`True`/`None`, raising `NameError: name 'false' is not defined` upon Colab execution.
- **Fix**: Converted Cell 12 to `json.loads(r'''...''')`, extracted `results/108Dv/EC2026_108Dv_VERIFIED_SUMMARY.json` (all 20 studies `108DvA`–`108DvT`) and `results/108Dv/EC2026_108Dv_BOUNDARY_LEDGER.csv` (5 `bot_MISS` boundaries), and verified full AST/bytecode compilation of every code cell.

### D2 — Misplaced `from __future__ import annotations` & Hardcoded Sandbox Paths (`CRITICAL`)
- **Finding**: Cells 6 (`run_part1_108dv.py`) and 8 (`run_part2_108dv.py`) placed `from __future__ import annotations` after executable lines (`RUN_PART1 = False`), raising `SyntaxError: from __future__ imports must occur at the beginning of the file`. Additionally, `core_108dv.py` hardcoded a container-specific `/working_dir/...` path for `PREV_108CV`.
- **Fix**: Hoisted `from __future__ import annotations` to module top in both the extracted `src/enter_conjectures/suite_108dv/` modules and `notebooks/Programme_108Dv_20Studies.ipynb`, and replaced the hardcoded path with `os.environ.get("EC108DV_PREV_108CV", ...)`.

### Provenance Note (`EC2026_108Dv_20Studies_Results.zip`)
- The raw `EC2026_108Dv_20Studies_Results.zip` archive exceeded the 45 MiB VM transfer ceiling and could not be unpacked directly inside the build sandbox. All 4 executable Python modules (`core_108dv.py`, `run_part1_108dv.py`, `run_part2_108dv.py`, `finalize_108dv.py`), the complete 20-study `EC2026_108Dv_VERIFIED_SUMMARY.json`, the 5-item `EC2026_108Dv_BOUNDARY_LEDGER.csv`, the syntax-fixed Colab notebook, and the full design specification (`docs/Programme_EC2026_108Dv_Design.md`) are integrated and verified in v3.0.0.

---

## Suite `108F` Fixes (`F1`–`F4`)

### F1 — `GSE268487` Ensembl-to-HGNC Live Recomputation in `108FvH` & `108FvN` (`CRITICAL`)
- **Finding**: `108FvH_GSE109700_lamina_ifn_progression.csv` had 100%-`NaN` `GSE268487_Sen_vs_Qui` columns and `108FvN_polyamine_cross_trigger.csv` had `n_genes = 0` (`NaN`) for all 8 `GSE268487` rows because `GSE268487_counts.txt.gz` uses versioned Ensembl IDs (`ENSG...`, 58,780 of 59,531 rows), which the GPL570 Entrez map missed.
- **Fix & Live Result**: Mapped **36,282 genes** to HGNC symbols via NCBI `Homo_sapiens.gene_info.gz` (`dbXrefs` Ensembl cross-references + Entrez fallback) and live-recomputed both studies (100% module gene coverage):
  - **`108FvH` (`GSE268487` Sen vs Qui)**: `A08_Nuclear_Lamina` ($g = -3.29, 	ext{FDR} = 0.018$), `A29_Chromatin_Maintenance` ($g = -9.08, 	ext{FDR} = 8.0 	imes 10^{-4}$), and `A28_Cellular_Senescence` ($g = +2.80, 	ext{FDR} = 0.040$) genuinely survive quiescence control. **Crucially**, `cGAS_STING_IFN` ($g = -3.24, 	ext{FDR} = 0.023$) and `A26_Inflammatory_Signaling` ($g = -3.59, 	ext{FDR} = 0.018$) are *lower* in replicative senescence than in serum-starved quiescence in `GSE268487`, falsifying the earlier unverified claim that `cGAS-STING/IFN` survived quiescence control in `GSE268487`.
  - **`108FvN` (`GSE268487` Sen vs Qui & Sen vs Pro)**: Across all 6 contexts (`n_contexts = 6`), `Catabolism` is *lower* in Sen vs Qui ($g = -2.06, p = 0.035$) despite rising in Sen vs Pro ($g = +0.52$), flipping `Catabolism` and `GENE_SAT1` from `sign_consistent = True` to `False` ($I^2 = 82.4\% / 85.0\%$) and confirming polyamine catabolism induction is shared with quiescence cell-cycle arrest.

### F2 — `108FvQ` Paired `GSE8479` (`n=14`), BeadChip Collinearity Discovery & `GSE5086` Cleanup (`HIGH`)
- **Finding**: `run_phase4_and_package.py` ran *unpaired* `hedges_g(OE, O)` on `GSE8479` despite exact donor pairing (`Subject code A10` vs `A10EB`, `n=14` pairs), and left 3 100%-`NaN` `GSE5086` columns in `108FvQ_exercise_age_replication.csv`.
- **Fix & Forensic Discovery**:
  1. Live-recomputed exact paired longitudinal $d_z$ (`n=14` `OE - O` pairs) using freshly fetched `GPL2700.annot.gz` (19,090 mapped probes).
  2. **BeadChip Collinearity Discovery**: Cross-tabulating `!Sample_characteristics_ch1` `Chip ID` against `Sample Group` revealed that `Y` (`n=26`) and `O` (`n=25`) share 7 balanced Illumina BeadChips (`1353211008`–`1375488014`), whereas **all 14 `OE` samples sit exclusively on 2 separate chips (`1461896002`, `1461896003`) with zero `Y`/`O` controls**. This 100% batch collinearity explains why 9 of 10 modules show negative `OE - O` shifts even in paired $d_z$ (e.g., `A16_OXPHOS` $d_z = -0.83$, `CCT_TRiC` $d_z = -2.16$), opposite to the unconfounded MASTERS Placebo RCT (`GSE157585` `A16_OXPHOS` $d_z = +0.69$). `GSE8479_ex` is now explicitly flagged `BATCH_CONFOUNDED_CHIP_COLLINEAR`, while chip-balanced `GSE8479_age_g` (`O` vs `Y`) remains valid.
  3. Removed the 3 empty 100%-`NaN` `GSE5086` columns and logged `bot_MISS[PUBLIC_SAMPLE_LEVEL_AGE_NOT_IN_GSE5086_SERIES_MATRIX]` in `108FvQ_summary.json` and `108F_BOT_MISS_LEDGER.json`.

### F3 — `108FvA` Metric Conflation Schema Fix (`MODERATE`)
- **Finding**: `108FvA_mito_complex_proteomics.csv` stored Hedges' *g* values (`1.07`–`1.59`) for `PXD021652_Octogenarian_MAvsNA` under columns named `abund_spearman_r` and `imb_spearman_r`.
- **Fix**: Renamed columns to `abund_effect` / `abund_p` / `imb_effect` / `imb_p` and inserted an explicit `effect_metric` column (`spearman_r` for `PXD011967`, `hedges_g` for `PXD021652`).

### F4 — `108FvR` `Baseline_BatchOnly` Small-N Fold-Prior Artifact & Portable `OUT_DIR` (`MODERATE`)
- **Finding**: `Baseline_BatchOnly` reported `oof_auc = 0.170` on `n=24` (`12 MA, 12 NA`) due to cross-fold intercept anti-correlation when pooling OOF scores across stratified folds on a balanced nuisance covariate (true chance baseline = `0.500`). `run_phase4_and_package.py` also hardcoded a container-specific `OUT_DIR`.
- **Fix**: Annotated `Baseline_BatchOnly` in `108FvR_physical_function_cv.csv` and `108FvR_summary.json`, patched `cv_logistic_l2()` to compute within-fold `mean_fold_auc` alongside pooled `oof_auc`, and made `OUT_DIR` configurable via `EC108F_OUT_DIR`.
