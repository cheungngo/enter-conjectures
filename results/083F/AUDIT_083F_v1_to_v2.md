# Programme 083F v1.0 → v2.0 Comprehensive Upgrade & Empirical Audit

**Suite:** `083F v2.0 — Integrative Genomics of Longevity, Cellular Maintenance and Human Healthspan`  
**Governance:** `ENTER-SIS 4.2` (`PUBLIC_DATA_ONLY=True`, `ALLOW_CONTROLLED_ACCESS=False`, `ALLOW_PUBLISHED_AGGREGATE_GWAS_SUMSTATS=True`, `BAR_INCREMENT=0`, `ALLOW_SYNTHETIC_EMPIRICAL_INPUTS=False`, `ALLOW_MISSING_AS_ZERO=False`, `ALLOW_SILENT_STATISTICAL_FALLBACK=False`)  
**Execution:** All 20 studies (`083FvA`–`083FvT`) executed live with **0 stderr warnings**, **20/20 ledgers PASS (`L1`–`L20`, 0 L20 violations)**, **7 300-DPI figures**, and **13/13 pytest PASS** under both `python3` and `python3 -O`.

## 1. Phase 0 Dataset Identity & Integrity Fixes
- **`083FvD` (`GSE227766`)**: Removed erroneous spermidine label; executed `GSE227766` live as `GSE227766_SENESCENCE_TRANSLATIONAL_DYSREGULATION` (27 IMR90 RNA-seq + Ribo-seq samples; e.g., `ODC1` $\Delta\log_2\text{TE}$ = `+0.477` IR-senescent vs Quiescent, `+0.357` Etoposide-senescent vs Quiescent). Isolated preclinical mouse brain spermidine snRNA-seq (`GSE206202`) cleanly into Track B.
- **`083FvH` (`GSE190756` & `GSE133292` Hi-C)**: Removed misplaced `GSE190756` (reassigned to `083FvN`); executed live `GSE133292` 1 Mb ICE-normalized Hi-C contact remodeling across 3,114 bins: subtelomeric (`1–5 Mb`) median ICE contact score drops `954.2` (Growing) → `792.8` (Replicative Senescence), ratio `0.831` (`MWU p = 4.25e-9`; vs Quiescent `887.6`, `p = 0.0129`) alongside interior compaction loss (`936.2` → `785.0`, ratio `0.838`, `p = 1.37e-83`).
- **`083FvC` (`GSE184269`/`GSE59065`)**: Explicitly separated DNA methylation array modality from RNA-seq transcriptomics.
- **`083FvK` (`GSE167186`)**: Exact sample reconciliation: `76` raw bulk samples = `72` classified (`29` Old Healthy, `24` Sarcopenia, `19` Young Healthy) + `4` `UNCLASSIFIED` excluded; primary Older-Only task `n = 53` (`24` vs `29`).
- **`083FvS` (GTEx Artery Denominator)**: Reconciled exactly to `1,335` (`432` Aorta + `240` Coronary + `663` Tibial) and strictly separated observational GTEx aging reference from randomized human arterial quercetin inference.

## 2. Major Live Empirical Upgrades (`bot_MISS`: 13 → 11)
- **`083FvA` (Live `GSE164471` SRL Transcript Isoforms, `n = 53`)**:
  - `SRL-201` (`ENST00000399609`): mean TPM `9.89`, usage fraction `87.98%`, age-adjusted slope `+0.0002/decade` (`p = 0.960`).
  - `SRL-202` (`ENST00000537996`): mean TPM `0.77`, usage fraction `7.25%`, age-adjusted slope `-0.0015/decade` (`p = 0.745`).
  - `SRL-203` (`ENST00000572111`): mean TPM `0.49`, usage fraction `4.77%`, age-adjusted slope `+0.0013/decade` (`p = 0.519`).
  - No age-dependent `SRL` isoform switching in healthy human skeletal muscle.
- **`083FvB` (`bot_MISS = 0`)**: Added live `GSE226189` GESTALT skin fibroblasts (`n = 82`, age 22–89; `M01_DNA_Repair` M2-adjusted `+0.025/decade`) plus live `GSE227766` 3-contrast decomposition (`M01_DNA_Repair` Senescent vs Quiescent = `-1.075`, `p = 0.0365`, proving repair loss exceeds cell-cycle arrest).
- **`083FvE` (NR/NMN Equivalence Hierarchy & Multi-Margin TOST)**: `M13_OXPHOS_Complexes_I_V` (`diff = -0.0345`, `p_tost(±0.35 SD) = 0.101`, `q_bh_8mod = 0.121`) strictly classified as `INCONCLUSIVE` (equivalent only at `±0.50 SD`, `p = 0.0354`); no module survives 8-module BH-FDR TOST at `±0.35 SD`.
- **`083FvK` (4-Cohort External Validation & 5-Cohort LOCO)**:
  - External transfer across 4 independent cohorts: `GSE111016` (Singapore, `n = 40`), `GSE111006` (Hertfordshire, `n = 40`), `GSE111010` (Jamaica, `n = 39`), and `GSE226151` (Strict Sarcopenia vs Healthy Aged, `n = 40`).
  - **5-cohort LOCO mean AUROC**: `P5_Full_24Modules = 0.621` > `P6_Full+Controls = 0.606` > `P2_NAD_Mito = 0.582` > `P8_Fibre_Immune = 0.540`.
  - Paired bootstrap in Hertfordshire (`GSE111006`): `P2 - P6 = -0.306` (`p = 0.0446`), refuting single-cohort claims of universal `P2` dominance.
- **`083FvN` (PGLS + `log10(BodyMass)` + TimeTree Brownian V)**: Across 8 species (`11,096` liver orthologs), nominal hits drop from `936` (unadjusted Spearman) to `394` (PGLS body-mass adjusted), with `0` surviving BH-FDR `< 0.05`.
- **`083FvS` (`bot_MISS = 0`, Live `GSE278420` Human CABG Artery Quercetin RCT, `n = 12`, 92,244 cells pseudobulked, exact $\binom{12}{6} = 924$ randomization)**:
  - `M19_SenMayo_Core` (prespecified): `-0.255`, exact `p = 0.381` (`q_3mod = 0.571`).
  - `M20_Senescence_Arrest_Indep` (prespecified): `+0.331`, exact `p = 0.0498` (`q_3mod = 0.149`).
  - `M21_Vascular_Wall_Maintenance` (prespecified): `-0.077`, exact `p = 0.799` (`q_3mod = 0.799`).
  - `M17_NRF2_Oxidative_Stress` (exploratory): `+0.462`, exact `p = 0.0390`.
- **`083FvT` (10-Vector Resilience Atlas & SVD)**: Expanded from 5 to 10 separated vectors (`A, S, E, D, R, I1–I5`) across 11 cohorts; SVD effective dimensionality (participation ratio) = `2.997` (core 5 vectors: PC1 `50.3%`, PC2 `21.7%`, PC3 `15.9%`) and `4.174` (full 10 vectors: PC1 `41.6%`, PC2 `17.1%`, PC3 `12.7%`, PC4 `10.5%`).
