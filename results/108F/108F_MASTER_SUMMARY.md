# Programme EC-2026 — Study Suite 108F Master Report (`108FvA`–`108FvT`)
- **Generated (UTC)**: `2026-12-19T15:56:36.955548+00:00`
- **Governance**: `ENTER-SIS 4.1` | `PUBLIC_DATA_ONLY=True` | `DONOR_IS_BIOLOGICAL_REPLICATE=True` | `MISSING_IS_ZERO=False`
- **Studies Completed**: 20 / 20 (`108FvA`–`108FvT`)

## Final Evidence Adjudication (`108FvT`)
| Hypothesis | Grade | Direction | Adjudication |
|---|---|---|---|
| Nuclear lamina & nuclear pore ageing (A08) | **A+** | `SUPPORTED` | Retain as #1 Priority Axis |
| ATP synthase / OXPHOS abundance & preservation (A16) | **A** | `SUPPORTED` | Retain Abundance Axis; Downgrade Stoichiometric Imbalance Sub-claim |
| Metformin as an exercise mimetic for ageing modules | **D** | `CONFLICTING` | Downgrade / Falsified as Exercise Mimetic |
| CCT/TRiC chaperonin collapse in muscle ageing | **D** | `NOT_APPLICABLE` | Deprioritized (Confirmed Null) |
| SRL / SR calcium-handling axis | **B** | `UNRESOLVED` | Retain as Tier-2 Muscle Axis; Isoform Claim Unresolved |
| Centenarian immune checkpoint calibration (PDCD1/LAG3/NFKB1) | **B** | `UNRESOLVED` | Hold at Grade B Pending Browser-Staged Replication |
| eIF5A–TFEB selective lysosomal translation | **C** | `UNRESOLVED` | Downgrade Selective-Lysosomal Translation Claim to Context-Specific |
| Repetitive-element / LINE-1 derepression & 3D chromatin | **M** | `UNRESOLVED` | Remains Mechanistically Gated (M) |
| NAD+ salvage transcriptional axis | **M** | `UNRESOLVED` | Secondary Adjunct Only (M) |

## Explicit `bot_MISS` Honesty Ledger
- **108FvD**: `bot_MISS[PUBLIC_DOWNLOAD_UNAVAILABLE_E_MTAB_13874_LARGE_H5AD_NOT_STAGED] (GSE143704 22,058-cell donor pseudobulk completed)`
- **108FvH**: `bot_MISS[REPEAT_MAPPING_AMBIGUOUS_RAW_FASTQ_NOT_STAGED] (GSE109700 + GSE268487 host lamina/cGAS-STING/IFN completed)`
- **108FvI**: `bot_MISS[PUBLIC_DOWNLOAD_UNAVAILABLE_HIC_MATRICES_NOT_DIRECTLY_STAGED] (lamina/chromatin deep-senescence enrichment completed)`
- **108FvJ**: `bot_MISS[PUBLIC_DOWNLOAD_UNAVAILABLE_OUKA_HTTP404_RIKEN_TIMEOUT] (GSE65515 CD4 checkpoint panel completed)`
- **108FvK**: `bot_MISS[PUBLIC_DOWNLOAD_UNAVAILABLE_MENDELEY_HTTP403_BOT_GATE] (108CvO 6-CpG discovery panel frozen)`
- **108FvL**: `bot_MISS[INSUFFICIENT_DONOR_LEVEL_COVERAGE_OUKA_RIKEN_UNAVAILABLE] (GSE65515 CD4 ordinary-ageing anchor completed)`
- **108FvO**: `bot_MISS[NO_PUBLIC_GENOTYPE_LINKAGE_AND_SRA_FASTQ_NOT_STAGED_FOR_GSE97084] (GSE164471 ENST isoform R_SRL completed)`
- **108FvR**: `bot_MISS[PUBLIC_PHENOTYPE_LINKAGE_UNAVAILABLE_GSE330697] (PXD021652 donor-grouped 5-fold CV benchmark completed)`

## v3.0.0 Forensic Audit & Live Recomputation Addendum

During integration into `enter-conjectures` v3.0.0, four audit fixes were live-recomputed on cached public data and hashed into `SHA256_MANIFEST_108F.json`:
1. **F1 (`108FvH` & `108FvN` `GSE268487` Ensembl→HGNC)**: Mapped 36,282 genes via NCBI `Homo_sapiens.gene_info.gz`. In `108FvH`, `A08_Nuclear_Lamina` ($g=-3.29, \text{FDR}=0.018$) and `A29_Chromatin_Maintenance` ($g=-9.08, \text{FDR}=8.0\times 10^{-4}$) survive quiescence control, whereas `cGAS_STING_IFN` ($g=-3.24, \text{FDR}=0.023$) does not. In `108FvN` (`n_contexts=6`), `Catabolism` drops in Sen vs Qui ($g=-2.06, p=0.035$), flipping `sign_consistent` from `True` to `False`.
2. **F2 (`108FvQ` `GSE8479` & `GSE5086`)**: Live-recomputed paired `n=14` `GSE8479` longitudinal $d_z$ (`O` vs `OE`), uncovered 100% Illumina BeadChip batch collinearity for `OE` (exclusive chips `1461896002`/`1461896003` vs 7 shared `Y`/`O` chips; flagged `BATCH_CONFOUNDED_CHIP_COLLINEAR`), removed 3 empty `GSE5086` `NaN` columns, and logged `bot_MISS[PUBLIC_SAMPLE_LEVEL_AGE_NOT_IN_GSE5086_SERIES_MATRIX]`.
3. **F3 (`108FvA` Schema)**: Separated `spearman_r` (`PXD011967`) from `hedges_g` (`PXD021652`) via explicit `effect_metric`, `abund_effect`, and `imb_effect` columns.
4. **F4 (`108FvR` Baseline Artifact)**: Annotated `Baseline_BatchOnly` (`oof_auc=0.170`) as a small-$N$ cross-fold intercept anti-correlation artifact (true chance = `0.500`) and upgraded `cv_logistic_l2()` with `mean_fold_auc`.

## v3.2.0 Pipeline Hardening & Result Synchronization (`F5`–`F10`)

- **F5 (`studies/108F_run_suite.py` CLI)**: Fixed `--summary` `KeyError` (`axis`/`verdict` → `hypothesis`/`final_grade`/`therapeutic_direction`/`adjudication`), removed non-existent `run_phase3` import, and wired `--phase {download,phase1,phase2,phase2_3,phase4,all}` to invoke module `main()` entrypoints directly.
- **F6 (F1 Prose Synchronization)**: Synchronized `108FvH_summary.json`, `108FvT_final_adjudication.csv`, `108FvT_summary.json`, and `108F_MASTER_SUMMARY.json` to reflect that `A08_Nuclear_Lamina` ($g=-3.29, \text{FDR}=0.018$) and `A29_Chromatin_Maintenance` ($g=-9.08, \text{FDR}=8.0\times 10^{-4}$) survive quiescence control in `GSE268487`, whereas `cGAS_STING_IFN` ($g=-3.24, \text{FDR}=0.023$) does not.
- **F7 (Source-Code Portability & Live `mean_fold_auc`)**: Eliminated import-time side effects in `run_phase4_and_package.py`, made all `suite_108f` paths configurable via `EC108F_BASE`/`EC108F_OUT_DIR`, synced native F1–F4 logic into `run_phase1.py`/`run_phase4_and_package.py`, and added live-recomputed within-fold `mean_fold_auc` (`Nuclear_Lamina_Pore = 0.822`, `Mitochondrial_OXPHOS_ATP = 0.767`, `Integrated = 0.750`, `Calcium_SR = 0.567`, `Baseline_BatchOnly = 0.219`) to `108FvR_physical_function_cv.csv`.
- **F8 (`Programme_108F_20Studies.ipynb`)**: Rebuilt the notebook from upgraded portable `suite_108f` source files with zero `/working_dir/` hardcoded paths and verified AST compilation on all cells.
