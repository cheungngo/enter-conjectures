# Study 103E vNext Master Summary (`103EvA` v9.0 – `103EvG` v4.0)

**Governance & Runtime Standard:** ENTER-SIS 4.4 | `cheungngo/enter-genomics` v0.10.0 | `BAR_INCREMENT = 0` | `PUBLIC_DATA_ONLY = True` | Typed `bot_MISS != 0.0` | `ENTER-EXECUTION-WITNESS/1.0` | SHA-256 Manifests | Dual-Mode `pytest` **15/15 PASS** (`python3` and `python3 -O`)

---

## 1. Executive Synthesis & Cross-Arm Upgrade Matrix

All seven arms of Study 103E (`103EvA`–`103EvG`) from `103EvA_vG (1).ipynb` have been upgraded to **vNext**, refactored for portable Google Colab + standalone Linux VM execution (zero bare `__file__` dependencies), and re-executed against the verified Google Drive empirical tables (`103_Eczema_Stratum`) combined with **live public API verification** (Ensembl GRCh38 REST, GTEx Portal API v2, MyGene.info v3, EBI GWAS Catalog API v2, and OpenFDA FAERS element-wise `patient.drug[]` auditing).

| Arm | Previous | Upgraded | Key Methodological & Live Empirical Upgrades | Primary Headline Finding (vNext Verified) | Governance Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **103EvA** | v8.0 | **v9.0** | Live Ensembl/GTEx v2 check (19/19 OK); multi-prior coloc sensitivity ($p_{12} \in \{10^{-6}, 10^{-5}, 5\times10^{-5}\}$); LOTO ACAT; `FourGateAudit` | **0/19** robust `H1` at $p_{12}=10^{-6}$ (`FLG` 0.503 -> 0.092, `IL1RL1` 0.484 -> 0.086); **3/19** ACAT $q<0.05$ (`IL1RL1`, `FLG`, `CYSLTR2`) | `BAR_INCREMENT=0`, Witness VALIDATED |
| **103EvB** | v3.0 | **v4.0** | Live Ensembl/MyGene/GTEx v2 forensic check; `audit_molecular_distinguishability`; `ObservationCertificate` | Live MyGene confirms `206792_x_at` -> `['CIST1', 'PDE4C']`; `PDE4B` **385.8x** higher than `PDE4C` in AD LS (21.605 vs 0.056 CPM); condition number **12,049.71** (`is_distinguishable=False`) | `BAR_INCREMENT=0`, Witness VALIDATED |
| **103EvC** | v6.0 | **v7.0** | Live Ensembl GRCh38 `CRLF2` PAR1 resolution; 19-slide Visium DL meta-analysis & immune attenuation; 10,000-draw cis-$\chi^2$ permutation + 5q31/2q12 LOLO | `CRLF2` resolved (`chrY:1,190,490–1,212,723`, typed `CHR_X_NOT_COVERED`); immune residualization attenuates `Mast_5LOX x ILC2` by **108.0%**; `ILC2` cis-$\chi^2$ = **7.034** ($q=0.021$) collapses to **1.450** without 5q31 & 2q12 | `BAR_INCREMENT=0`, Witness VALIDATED |
| **103EvD** | v9.0 | **v10.0** | Live EBI GWAS Catalog API v2 check (3/3 OK); typed `bot_MISS` (`PARTIAL_COVERAGE`); cross-cohort DL meta-analysis; Chr11q13.1 coloc sensitivity | `AMP_BALANCE_Z` ($\beta=-1.568, q=1.03\times10^{-12}$) & `GPCR_CAMP_SWITCH_Z` ($\beta=+2.136, q=9.56\times10^{-10}$) strongly replicate; `CST6` max `PP.H4` = **0.0345** vs `PP.H3` = **0.6432** (distinct from `OVOL1`) | `BAR_INCREMENT=0`, Witness VALIDATED |
| **103EvE** | v4.0 | **v5.0** | Fisher-$z$ DL meta-analysis of raw vs NNLS-adjusted axis correlations; DeLong paired meta-AUC; biopsy-vs-tape-strip polarity audit; 3-trial DiD scorecard | **0/7** bulk axis-pair correlations survive NNLS deconvolution at DL $q<0.05$; **22/56** genes invert polarity between biopsy & tape-strip (median $\rho=0.095$); Crisaborole remodels 13/32 features ($q<0.05$) vs Dupilumab 4/35 | `BAR_INCREMENT=0`, Witness VALIDATED |
| **103EvF** | v3.0 | **v4.0** | Exact CpG-level $\lambda_{\text{GC}}$ inflation audit on `GSE152084` (4,640 CpGs); axis-stratified Scar Retention Index & NB-UVB reversal; CGI-adjusted chromatin audit | PBMC AD EWAS $\lambda_{\text{GC}}$ collapses **21.48 -> 2.06** (**-94.8%** excess inflation; 3,036 -> 66 $q<0.05$ CpGs); NB-UVB reverses 49 vs 138 refractory scars; `RM_E057_H3K4me1` CGI-adj **OR = 2.20** ($p=2.46\times10^{-6}$) | `BAR_INCREMENT=0`, Witness VALIDATED |
| **103EvG** | v3.0 | **v4.0** | **LIVE OpenFDA FAERS element-wise `patient.drug[]` True-PS audit** (8/8 strata OK); **BrainSpan donor-DEFF sensitivity** ($\text{ICC} \in [0, 0.7]$); GTEx Brain 13-region meta-MR | Pediatric Montelukast True-PS purity is **53.0%** (47% array-flattening trap); True-PS neuropsychiatric share is **60.38%** (Ped) vs **6.38%** (Adult, **9.46x**); BrainSpan `GPR17` ($p=9.72\times10^{-11}$) & `OPC` ($p=2.11\times10^{-13}$) survive at `ICC=0.50` | `BAR_INCREMENT=0`, Witness VALIDATED |

---

## 2. Arm-by-Arm Detailed Findings & Methodological Upgrades

### 2.1 Study `103EvA` v9.0 — 19-Target / 7-Track Multitissue cis-MR & Colocalization Prior Sensitivity
- **Live Genomic Anchoring**: All **19/19** Stratum targets passed live Ensembl GRCh38 REST and GTEx Portal API v2 verification (`103EvA_v9_live_ensembl_gtex_verification.csv`).
- **Multi-Prior Colocalization Sensitivity (`p12` Grid)**: Reweighting Giambartolomei/Wallace posteriors across $p_{12} \in \{10^{-6}, 10^{-5}, 5\times10^{-5}\}$ demonstrates that no target meets a strict $p_{12}=10^{-6}$ shared-causal threshold (`PP.H4 >= 0.70`), whereas `FLG` and `IL1RL1` cross 0.80 only under liberal $p_{12}=5\times10^{-5}$:

| Gene | Axis | Primary Tissue | $p_{\text{IVW}}$ | `PP.H3` ($10^{-5}$) | `PP.H4` ($10^{-6}$) | `PP.H4` ($10^{-5}$) | `PP.H4` ($5\times10^{-5}$) | Multitissue ACAT $q$ | Four-Gate Pass |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `FLG` | Barrier_Anchor | GTEx_Skin_NotSunExposed | $1.85\times10^{-14}$ | 0.1049 | 0.0920 | 0.5033 | 0.8351 | $7.05\times10^{-13}$ | 3/4 |
| `IL1RL1` | Alarmin_Axis | GTEx_Whole_Blood | $3.93\times10^{-25}$ | 0.2519 | 0.0857 | 0.4839 | 0.8242 | $3.74\times10^{-23}$ | 3/4 |
| `IL4R` | Type-2_Cytokine | TwinsUK_Skin | $4.62\times10^{-1}$ | 0.1430 | 0.0163 | 0.1421 | 0.4530 | 0.6664 | 3/4 |
| `CYSLTR2` | CysLT_5LOX | TwinsUK_Skin | $9.15\times10^{-4}$ | 0.0457 | 0.0087 | 0.0810 | 0.3058 | **0.0167** | 3/4 |
| `CYSLTR1` | CysLT_5LOX | GTEx_Skin_SunExposed | $5.79\times10^{-3}$ | 0.0324 | 0.0035 | 0.0339 | 0.1492 | 0.0983 | 3/4 |
| `PDE4B` | cAMP_PDE4 | DICE_CD4_Activated | $6.42\times10^{-2}$ | 0.0883 | 0.0023 | 0.0223 | 0.1022 | 0.8910 | 3/4 |

- **IL1RL1 sQTL Isoform Audit**: Confirmed discordant splice-junction risk in Lung (`rs12712135`, $\beta=+0.1362, p=1.21\times10^{-13}$, `PP.H3 = 1.0`, `PP.H4 = 1.92e-16`), confirming distinct-signal LD architecture at 2q12.

### 2.2 Study `103EvB` v4.0 — Tension-1 Forensic Audit (`PDE4C` vs `PDE4B` & `206792_x_at`)
- **Live Probe & Annotation Resolution**: Live MyGene.info v3 confirmed Affymetrix GPL570 probe `206792_x_at` maps simultaneously to **`['CIST1', 'PDE4C']`** (`cross_hybridizing = True`), whereas `PDE4B` probes remain specific. Live Ensembl GRCh38 and GTEx Portal API v2 confirmed canonical `PDE4C` (`ENSG00000105650`) across 51 GTEx isoform rows.
- **Bulk RNA-seq Paralog Dominance (`GSE121212`)**: In AD lesional skin, `PDE4B` median abundance is **21.605 CPM** ($\text{LFC}=+0.751, p=6.55\times10^{-9}$) versus `PDE4C` at **0.056 CPM** ($\text{LFC}=-0.019, p=0.480$) — a **385.8-fold** `PDE4B`/`PDE4C` ratio.
- **Molecular Distinguishability & Observation Certificate**: `enter_genomics.audit_molecular_distinguishability` across the 4-paralog skin expression matrix yielded condition number **12,049.71** (`is_distinguishable = False`, threshold 15.0), and `ObservationCertificate` formally locked `206792_x_at` to `interpretation_limit = CROSS_HYBRIDIZING_PROBE_CIST1_PDE4C`.

### 2.3 Study `103EvC` v7.0 — Single-Cell Persistence, Visium Spatial Attenuation & Germline cis-$\chi^2$
- **Live `CRLF2` PAR1 Resolution**: Replaced v6 `COORD_UNRESOLVED` by resolving `CRLF2` live via Ensembl GRCh38 REST to **`chrY:1,190,490–1,212,723`** (PAR1 pseudoautosomal region) and assigning typed `bot_MISS` (`CHR_X_NOT_COVERED`) for autosome-only AD GWAS.
- **19-Slide Visium (`GSE197023`) Spatial Attenuation**: DerSimonian–Laird meta-analysis of excess Moran's $I$ in AD lesional slides ($k=6$) proves that immune-burden residualization collapses mast/5-LOX spatial colocalization:
  - `Mast_5LOX_Niche x ILC2_Th2_Effector`: raw `+0.0335` -> immune-residualized `-0.0027` (**108.0% attenuation**).
  - `Mast_5LOX_Niche x mregDC_TRM_Persistence`: raw `+0.0438` -> immune-residualized `+0.0011` (**97.5% attenuation**).
  - `ALOX5_Supply x TRM_CYSLTR1_Receiver`: raw `+0.0281` -> immune-residualized `+0.0073` (**73.9% attenuation**).
  - `PDE4_cAMP_Axis x mregDC_TRM_Persistence`: raw `+0.0533` -> immune-residualized `+0.0237` (**55.6% attenuation**, partially retained).
- **10,000-Draw cis-$\chi^2$ Permutation & Dual-Locus LOLO**: Only `ILC2_NonCircular_Axis` is enriched (`mean_chi2 = 7.0336`, `perm10k p = 0.0035, q = 0.0210`). Removing `5q31` (chr5) drops it to `3.9640`, removing `2q12` (chr2) drops it to `5.8463`, and removing both collapses it to **`1.4503`** (5 remaining genes), proving dual-locus germline concentration.

### 2.4 Study `103EvD` v10.0 — Barrier/Antiprotease/AMP/cAMP Meta-Analysis & Chr11q13.1 Colocalization
- **Live EBI GWAS Catalog API v2**: All **3/3** GWAS accessions (`GCST90244787`, `GCST003184`, `GCST90027161`) verified live via `/rest/api/v2/studies/{acc}`. Truncated autosome files from v9 are formally tagged with `AcquisitionFailureCode.PARTIAL_COVERAGE`.
- **Cross-Cohort DerSimonian–Laird Meta-Analysis**:
  - `GPCR_CAMP_SWITCH_Z`: $\beta_{\text{DL}} = +2.1364 \pm 0.3443$ ($p = 5.46\times10^{-10}, q = 9.56\times10^{-10}, I^2 = 39.3\%$).
  - `AMP_BALANCE_Z`: $\beta_{\text{DL}} = -1.5680 \pm 0.2165$ ($p = 4.40\times10^{-13}, q = 1.03\times10^{-12}, I^2 = 0.0\%$).
  - `LEKTI_ONLY_Z` (`GSE121212`): $\beta = -1.2909$ ($p = 2.62\times10^{-18}$); `SPINK5` ($\beta = -0.6974, p = 6.39\times10^{-17}$); `CST6` ($\beta = -0.8712, p = 3.98\times10^{-8}$).
- **Chr11q13.1 (`CST6` vs `OVOL1`/`CFL1`) Prior Sensitivity**: Across GTEx Skin (Sun/NotSun) and TwinsUK Skin, `CST6` never exceeds `PP.H4 = 0.0345` at $p_{12}=10^{-5}$ (`PP.H3 = 0.6432` in Sun-Exposed Skin), while `OVOL1` in TwinsUK Skin yields `PP.H3 = 0.9682` ($p_{\text{MR}} = 9.17\times10^{-18}$), confirming distinct-signal LD architecture rather than shared `CST6` cis-causality.

### 2.5 Study `103EvE` v5.0 — NNLS Deconvolution Meta-Analysis, Tape-Strip Polarity & 3-Trial DiD
- **Complete Collapse of Raw Bulk Axis Coupling Under NNLS Deconvolution**: Across 5–6 cohorts, Fisher-$z$ DerSimonian–Laird meta-analysis proves **0/7** axis pairs survive NNLS cellular-composition adjustment at $q < 0.05$:
  - `LT_5LOX vs TYPE2_TH2`: raw $\rho_{\text{RE}} = +0.625$ ($p = 3.18\times10^{-12}$) -> NNLS-adjusted $\rho_{\text{RE}} = +0.280$ ($p = 0.0134, q = 0.0939$; $\Delta\rho = -0.345$).
  - `GPCR_CAMP_SWITCH vs BARRIER_TERM`: raw $\rho_{\text{RE}} = -0.544$ ($p = 5.39\times10^{-4}$) -> NNLS-adjusted $\rho_{\text{RE}} = -0.037$ ($p = 0.865$; $\Delta\rho = +0.507$).
  - `AMP_BALANCE vs BARRIER_TERM`: raw $\rho_{\text{RE}} = +0.381$ ($p = 1.06\times10^{-6}$) -> NNLS-adjusted $\rho_{\text{RE}} = +0.124$ ($p = 0.189$).
- **Biopsy vs Tape-Strip Polarity Inversion (`GSE193309` vs `GSE199046`, 56 genes)**: Median intra-patient Spearman $\rho = 0.0946$, with **22/56 genes (39.3%)** showing negative (inverted) correlation between dermal biopsy and epidermal tape-strip expression.
- **3-Trial Orthogonal Longitudinal DiD/ANCOVA Scorecard**:
  - `GSE133477` (Crisaborole vs Vehicle D15): **13/32** features significant by DiD ($q<0.05$) and **16/32** by ANCOVA (`TH1_PDE4_OXIDATIVE` top DiD = `-0.621, p = 9.6e-5`).
  - `GSE130588` (Dupilumab vs Placebo W16): **4/35** features significant (`GENE_KRT16` top DiD = `-2.123, p = 8.9e-4`).
  - `GSE157194` (Dupilumab vs Cyclosporine M3): **0/34** features differ at $q<0.05$ (`GENE_CYSLTR2` nominal top DiD = `-0.843, p = 0.0020`).

### 2.6 Study `103EvF` v4.0 — Epigenetic Scar Retention, NB-UVB Reversal & PBMC $\lambda_{\text{GC}}$ Audit
- **PBMC EWAS Genomic Inflation Collapse (`GSE152084`, 4,640 CpGs)**:
  - `AD vs HC`: unadjusted $\lambda_{\text{GC}} = \mathbf{21.4843}$ (3,036 CpGs at $q<0.05$) -> BG-PC deconvolved $\lambda_{\text{GC}} = \mathbf{2.0570}$ (66 CpGs at $q<0.05$) — a **94.84% reduction** in excess genomic inflation, confirming that raw PBMC AD EWAS is heavily driven by leukocyte composition.
  - `Serum IgE`: $\lambda_{\text{GC}}$ drops from `1.4523` (9 $q<0.05$ CpGs) to `1.3525` (**0** $q<0.05$ CpGs).
- **Epidermal Scar Retention (`GSE73894`) & NB-UVB Reversal (`GSE63315`)**:
  - `GSE73894`: **223** lesional DMCs and **12** persistent epigenetic scars in non-lesional skin.
  - `GSE63315`: **49** NB-UVB reversed CpGs vs **138** NB-UVB refractory scars; `EPIDERMAL_HYPER_AMP` shows the highest median NB-UVB reversal fraction (**0.463**, 8 reversed vs 2 refractory), whereas `GPCR_CAMP_LT` is largely refractory (median reversal **0.185**, 3 reversed vs 5 refractory).
- **Keratinocyte Chromatin Enrichment**: `GSE73894_Lesional_DMC` is strongly enriched in Roadmap keratinocyte enhancers **`RM_E057_H3K4me1`** after CGI stratification (**$\text{OR}_{\text{CGI-adj}} = 2.1972, p = 2.46\times10^{-6}$**).

### 2.7 Study `103EvG` v4.0 — Live OpenFDA True-PS Audit & BrainSpan Donor-DEFF Sensitivity
- **LIVE OpenFDA FAERS Element-Wise `patient.drug[]` True-PS Audit (8/8 Strata OK)**:
  Eliminating the Lucene document-level array-flattening trap (`patient.drug.drugcharacterization:1 AND patient.drug.medicinalproduct:...`) reveals massive bystander contamination across every drug — **and proves that the pediatric Montelukast neuropsychiatric signal becomes even sharper when restricted to True Primary Suspect reports**:

| Drug | Age Stratum | Total FAERS Matching | Sampled | Doc-Level PS Trap | Element-Wise True-PS | True-PS Purity (%) | True-PS Neuropsych Share (%) | Non-PS Neuropsych Share (%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **MONTELUKAST** | **Pediatric (0–17y)** | 5,972 | 100 | 100 | **53** | **53.0%** | **60.38%** | **2.13%** |
| **MONTELUKAST** | **Adult (18–64y)** | 31,135 | 100 | 100 | 47 | 47.0% | **6.38%** | 9.43% |
| CETIRIZINE | Pediatric (0–17y) | 5,361 | 100 | 100 | 66 | 66.0% | 9.09% | 8.82% |
| CETIRIZINE | Adult (18–64y) | 36,219 | 100 | 100 | 36 | 36.0% | 11.11% | 4.69% |
| FLUTICASONE | Pediatric (0–17y) | 3,761 | 100 | 100 | 25 | 25.0% | 16.00% | 16.00% |
| FLUTICASONE | Adult (18–64y) | 31,751 | 100 | 100 | 19 | 19.0% | 10.53% | 9.88% |
| DUPILUMAB | Pediatric (0–17y) | 1,000 | 100 | 100 | 100 | 100.0% | 8.00% | N/A |
| DUPILUMAB | Adult (18–64y) | 6,307 | 100 | 100 | 97 | 97.0% | 7.22% | 0.00% |

  - **Key Pharmacovigilance Takeaway**: Among True-PS reports, Pediatric Montelukast shows **60.38%** neuropsychiatric share versus **6.38%** in Adult Montelukast (**9.46x** pediatric enrichment), **2.13%** in Pediatric Non-PS Montelukast (**28.3x** internal PS specificity), and **8.00%–16.00%** across Pediatric active comparators (**3.8x–7.5x** active-comparator enrichment).
- **BrainSpan Donor-Pseudoreplication Design-Effect (`DEFF`) Sensitivity**:
  - Live raw `brainspan_genes_matrix_csv.zip` re-download returned an upstream HTML heavy-load page and was formally logged as typed **`bot_MISS` (`HTML_ERROR_DOCUMENT`)** with explicit fallback witness.
  - Applying an exact cluster-correlation design-effect bound ($\text{DEFF} = 1 + (m-1)\cdot\text{ICC}$, $\text{ICC} \in \{0.0, 0.1, 0.3, 0.5, 0.7\}$) across all 5 anatomical circuits proves that even at harsh intra-donor correlation (`ICC = 0.50`), both **`GPR17`** ($\Delta_{\text{DL}} = +1.3935, p = 9.72\times10^{-11}$) and **`OPC_Myelin_Window`** ($\Delta_{\text{DL}} = +1.2072, p = 2.11\times10^{-13}$) decisively survive donor-level clustering adjustment.
- **GTEx Brain 13-Region cis-eQTL Meta-MR**: Across 45 gene $\times$ psychiatric outcome pairs, `max PP.H4 = 0.1478` across all CNS receptor/BBB targets (`GPR17`, `CYSLTR1`, `CYSLTR2`, `PDE4B`, `PDE4C`, `ABCB1`, `ABCG2`), confirming that pediatric montelukast neuropsychiatric toxicity reflects a **postnatal developmental-window pharmacological exposure** rather than lifelong germline cis-eQTL risk.

---

## 3. Translational Synthesis for Topical Montelukast in Atopic Dermatitis (Stratum)

1. **Why Systemic Oral Montelukast Carries Pediatric CNS Risk (`103EvG` v4.0)**: Pediatric True-PS neuropsychiatric reporting (**60.38%**, **9.46x** above adults) aligns with the postnatal BrainSpan `GPR17` / `OPC_Myelin_Window` surge ($p < 10^{-10}$ even under `ICC = 0.50` donor clustering), reinforcing the strong safety rationale for **topical skin-restricted delivery** to minimize systemic/CNS exposure.
2. **Primary Skin Drug Target Refinements (`103EvA` v9.0, `103EvB` v4.0, `103EvC` v7.0, `103EvD` v10.0)**:
   - `CYSLTR2` is the only CysLT target reaching multitissue ACAT FDR significance ($q = 0.0167$), while germline risk concentrates at `IL1RL1` (2q12) and `FLG` (1q21) rather than `CYSLTR1`/`ALOX5`.
   - `PDE4B` (**385.8x** higher than `PDE4C` in AD lesional skin) is the true cutaneous PDE4 target; historical `PDE4C` microarray signals were `206792_x_at` (`CIST1///PDE4C`) cross-hybridization artifacts.
3. **Biomarker & Trial-Design Guardrails (`103EvE` v5.0, `103EvF` v4.0)**:
   - Bulk skin axis correlations collapse (**0/7** survive NNLS deconvolution at $q<0.05$) and PBMC AD EWAS is 94.8% excess-inflated by leukocyte composition ($\lambda_{\text{GC}}$ `21.48 -> 2.06`); future trials must incorporate cellular deconvolution and recognize that **39.3%** of genes invert polarity between biopsy and tape-strip sampling.

---

## 4. Packaged Archive Contents & Verification Summary

- **Upgraded Scripts (`scripts/`)**: `enter_103e_common.py`, `103EvA_v9.py`, `103EvB_v4.py`, `103EvC_v7.py`, `103EvD_v10.py`, `103EvE_v5.py`, `103EvF_v4.py`, `103EvG_v4.py`, `generate_103E_vNext_figures.py`, `build_103E_vNext_notebook.py`, and unified Colab notebook `103EvA-G_vNext.ipynb` (18 cells).
- **Results (`results/103EvA_v9/` – `results/103EvG_v4/`)**: All upgraded CSV/JSON analytical tables, 7 `ENTER-EXECUTION-WITNESS/1.0` files, and 7 SHA-256 `ENTER-MANIFEST/4.4` files.
- **Publication Figures (`figures/`)**: 7 300-DPI PNG figures (`fig_103EvA_v9_prior_sensitivity_acat.png` through `fig_103EvG_v4_faers_true_ps_brainspan_deff.png`) + `study_103E_vNext_figures_contact_sheet.png`.
- **Verification Suite (`tests/test_103E_vNext.py`)**: **15/15 PASS** under `python3 -m pytest` and **15/15 PASS** under `python3 -O -m pytest`.
