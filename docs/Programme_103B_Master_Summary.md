# Programme EC-2026 — Suite `103B` (`v5.0` Upgraded) Master Summary

**Governance:** `ENTER-SIS 4.4` | **Access Policy:** 100% Public-Data-Only (`0` synthetic observations, `MISSING_AS_ZERO = False`)  
**Google Drive Cache:** `/content/drive/MyDrive/EC2026_Cache/103B` | **Drive Export:** `/content/drive/MyDrive/EC2026_Results/Programme_103B_Upgraded_Results_v5.0.zip`

## 1. Suite Overview & v5.0 Upgrades Applied

| Study ID | Legacy Script | Core Focus | Key v5.0 Upgrades & Bug Fixes |
|---|---|---|---|
| `103BvA` | Study 1 v2 → v3 | Dose- & tissue-stratified Montelukast L1000 reversal vs. AD skin & clinical benchmarks (`GSE130588`, `GSE133477`, `GSE121212`, `GSE157194`) | Shared Google Drive cache, strict RFC-8259 JSON summary, headless-safe export |
| `103BvD` | Study 4 v3 → v4 | 4-cohort AD endotyping (`GSE36842`, `GSE107361`, `GSE130588`, `GSE32924`), LT/PDE4 dissection, MixedLM & 6-gene LOCO classifier | Added `MixedLM` REML fallback on singular boundary covariance; shared Drive cache |
| `103BvE` | Study 5 v2 → v3 | FDA FAERS neuropsychiatric disproportionality (`MONTELUKAST` vs. 5 comparators incl. `FLUTICASONE`), full-DB H2/H3 & Boxed Warning split | Removed hardcoded OpenFDA API key (reads `os.environ.get("OPENFDA_API_KEY", "")`); dynamic UTC `DATE_END` |
| `103BvF` | 103F v3.1 → v3.2 | Two-tier standardized GOBP/KEGG 451,594-cell skin atlas (`E-MTAB-8142`), heterodimeric ΔFlux, gated niches & `GSE153760` replication | **Critical Bugfix:** Excluded FACS `Enrichment` column from `resolve_true_patient_donor_col()` (verified by unit test); Drive cache enabled by default |
| `103BvG` | 103G v3.1 → v3.2 | Cross-drug rescue matrix (`Dupilumab`, `Crisaborole`, `Fezakinumab`, `Cyclosporine A`, `GSE182740` Overlap) & Stratum 12-node circuit | Shared Drive cache across all 5 GPL570 cohorts; strict RFC-8259 JSON sealing |
| `103BvH` | 103H v4 → v5 | Standardized GOBP, Reactome & KEGG zero-shot external validation of Stratum 6-gene classifier (`GSE121212`, `GSE157194`, `GSE193309`) | Shared Drive cache & `ENTER-SIS 4.4` registry integration |
| `103BvI` | 103I v3 → v4 | Host-*S. aureus* permissiveness, `DEFB1`/`DEFB4A` divergence, design-matched DiD & 3-cohort PDE4–LEKTI meta-analysis | Shared Drive cache & explicit `bot_MISS` ceiling when optional 16S CSV is absent |

## 2. Empirical Results Verified in Attached Colab Execution Logs

* **`103BvA` (Study 1 v2):** Retrieved 28 union Montelukast L1000 signatures (26 High ≥10 µM, 1 Mid, 0 Low ≤1 µM → Plan 1 CysLT1R proxies `Zafirlukast` 196 sigs, `Pranlukast` 168 sigs, `CYSLTR1_KD` 21 sigs active) and processed 4 GEO AD cohorts (`GSE130588` 21,753 genes; `GSE133477` 14,752 genes; `GSE121212` 31,362 genes; `GSE157194` 33,458 genes) in 549.9 s.
* **`103BvD` (Study 4 v3):** 100% GPL570 module coverage across all 4 cohorts ($n = 111$ deduplicated baseline lesional AD patients, 0 `OTHER` samples). LT-High endotype bootstrap stability Jaccard = **0.8504** (95% CI: 0.6541–1.0000); prevalence = **34.2%** (Chronic-primary) vs. **33.3%** (Acute-primary sensitivity).
* **`103BvE` (Study 5 v2):** Full-database OpenFDA FAERS (2004–2026) confirmed **6/6** positive neuropsychiatric signals for **Montelukast** (`ANY_CORE_PSYCH`: $a = 13,694$, `ROR = 2.868` [2.818–2.919], `IC_025 = 1.397`; `NIGHTMARE`: `ROR = 7.197`; `SUICIDAL IDEATION`: `ROR = 4.014`), persisting pre-March 2020 (6/6) and in AD/Asthma-restricted background (6/6). Pediatric (<18) vs. Adult OR = **3.863** [3.675–4.060]; AD/Eczema vs. Asthma OR = **0.381** [0.332–0.437]; >10 mg vs. 10 mg OR = **0.809** [0.767–0.853] (no dose-escalation elevation).
* **`103BvF` (103F v3.1):** Streamed 451,594 cells × 33,538 genes from `E-MTAB-8142` (`submission_210120.h5ad`, MD5 verified) in 103.8 s and pinned 36/36 standardized GOBP/KEGG terms. *v3.2 fixes the `Enrichment` column misidentification in paired AD_LS/AD_NL Wilcoxon testing.*
* **`103BvG` (103G v3.1):** All 5 GPL570 cohorts passed Phase 1 metadata assertions (`GSE130588` $n=208$, `GSE133477` $n=242$, `GSE99802` $n=302$, `GSE182740` $n=75$, `GSE58558` $n=109$) in 171.96 s.
* **`103BvH` (103H v4):** Loaded all 3 external bulk RNA-seq cohorts (`GSE121212` 147 samples, `GSE157194` 166 samples, `GSE193309` 339 samples) with 0 Unknown samples.
* **`103BvI` (103I v3):** Completed `GSE121212` benchmark (`AD_LS` $n=21$, `PSO_LS` $n=28$), `GSE130588` parallel-arm ANCOVA ($n=51$ deduplicated baseline), and `GSE133477` split-body paired DiD ($n=40$ deduplicated baseline).

## 3. Offline Verification & Google Drive Execution Instructions
* **Offline Verification (`ENTER-SIS 4.4`):** All 3 governance & bugfix tests (`test_01_all_7_studies_strict_json`, `test_02_governance_and_key_safety`, `test_03_103bvf_enrichment_column_excluded`) passed in both standard `python3` and optimized `python3 -O` modes.
* **To Rerun Live in Your Google Drive:** Upload `Programme_103B_Upgraded_v5.0.ipynb` to Google Colab (High-RAM runtime recommended for `103BvF`'s 451k-cell `.h5ad`) and run all cells. All raw datasets cache persistently under `/content/drive/MyDrive/EC2026_Cache/103B`, and the final results ZIP exports automatically to `/content/drive/MyDrive/EC2026_Results/Programme_103B_Upgraded_Results_v5.0.zip`.
