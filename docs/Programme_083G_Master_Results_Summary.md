# Programme 083G (v1.0) — Master Results Summary: Dynamic Molecular Resilience Atlas (`083GvA`–`083GvT`)

## Executive Overview & Governance Audit

Programme 083G (`083GvA`–`083GvT`) is a 20-study public-data longevity and dynamic molecular resilience genomics suite executed under **ENTER-SIS 4.2** governance using `cheungngo/enter-genomics` (`enter_core`, `cgr_enter`, `enter_mr`, `enter_cell`, `enter_spatial`). Across all 20 studies, **8 studies achieved `LIVE_COMPLETED`** and **12 achieved `PARTIAL_LIVE_WITH_BOT_MISS`**, logging **14 explicit `bot_MISS` witnesses** (all with `zero_imputed = False`, zero synthetic empirical inputs, and strict RFC 8259 JSON `allow_nan = False`).

All **24 governance ledgers (`L01`–`L24`) passed (`24/24 PASS`)**, including public-data-only enforcement (`L01`), zero synthetic inputs (`L02`), frozen 24 biological maintenance modules (`M01`–`M24`) plus 8 exploratory modules (`M25`–`M32`, `L05`), leakage-free cross-validation and locked external transfer (`L09`, `L21`), CR2 donor-clustered OLS (`L10`), accession identity verification (`L13`, correcting `GSE190756` to 26-species comparative transcriptomics rather than Hi-C), assay unit verification (`L14`, preventing double library-size scaling on `GSE310344` normalized CPM), exact participant denominator reconciliation (`L15`), exact minimum attainable empirical permutation $p$-value floors (`L19`), cross-tissue donor covariance separation (`L20`), explicit mechanistic interpretation ceilings (`L22`), narrative-numerical consistency (`L23`, carrying forward the corrected `083FvE` `M13_OXPHOS` inconclusive classification), and 10 publication-grade 300-DPI figures (`L11`) hashed under `SHA256_MANIFEST.json` (`L12`).

### Master 20-Study Evidence Matrix

| Study | Status | Outcome Class | `bot_MISS` | Primary Scope & Core Live Finding |
| :--- | :--- | :--- | :---: | :--- |
| **083GvA** | `LIVE_COMPLETED` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | 0 | Repeated disuse memory (`GSE310344` $n=9$ donors $\times$ 4 stages; `GSE224900` bed rest): $D_1$ vs. $D_2$ $\rho=0.846$ ($p=1.91\times 10^{-7}$); $D_1$ vs. bed rest $\rho=0.903$ ($p=1.63\times 10^{-9}$); no global attenuation ($D_2/D_1 = 1.068$). |
| **083GvB** | `PARTIAL_LIVE_WITH_BOT_MISS` | `EXPLORATORY_ONLY` | 1 | `GSE310344` 32-module trajectory taxonomy: 12 Recurrent, 11 Indeterminate, 9 Reversible; `GSE310743` RRBS staged in Colab Stage 2. |
| **083GvC** | `LIVE_COMPLETED` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | 0 | Biological vs. chronological aging (`PROOF GSE174106` $n=72$, age 79–83; `GSE226151` $n=60$; `GSE164471` $n=53$): chronological age vs. PROOF biological aging $\rho=-0.634$ ($p=8.81\times 10^{-4}$); 3 modules FDR $<0.05$ in `GSE226151`. |
| **083GvD** | `LIVE_COMPLETED` | `INCONCLUSIVE` | 0 | 5-cohort cross-population sarcopenia prediction (`P0`–`P10`): `P10_Dynamic_083GvA_Top8` achieves highest 4-cohort external AUROC (`0.684`, Brier `0.234`) and 5-cohort LOCO AUROC (`0.622`). |
| **083GvE** | `LIVE_COMPLETED` | `CONTEXT_DEPENDENT` | 1 | Acute exercise $\times$ fitness (`GSE330697` $n=93$, 47 donors) vs. chronic RT (`GSE157585` $n=24$ paired Placebo): chronic RT strongly shifts `M10_Chaperonin` (`-0.485`, $p=1.0\times 10^{-4}$) and `M11_Calcium` (`-0.277`, $p=2.0\times 10^{-4}$). |
| **083GvF** | `PARTIAL_LIVE_WITH_BOT_MISS` | `UNDERPOWERED` | 1 | `GSE330697` bulk compartment shifts null (`C03`, `M30`, `M27` all $p>0.44$); `GSE214544` (8 libraries = 3 paired donors) has minimum two-sided sign-flip floor $p=0.25$. |
| **083GvG** | `PARTIAL_LIVE_WITH_BOT_MISS` | `UNDERPOWERED` | 1 | Epigenetic training memory power audit: `GSE151407` ($n=25$) floor $p=5.96\times 10^{-8}$, whereas `GSE268211` ($n=5$ paired retraining) has floor $p=0.0625$ (cannot reach $p<0.05$ non-parametrically). |
| **083GvH** | `PARTIAL_LIVE_WITH_BOT_MISS` | `EXPLORATORY_ONLY` | 1 | Prioritized top mRNA disuse targets in `GSE310344` (`M13_OXPHOS` $D_1=-1.024$, `M17_NRF2` $D_1=+0.891$); `GSE86037` miRNA (94.2 MB) staged with cross-cohort compatibility ceiling. |
| **083GvI** | `LIVE_COMPLETED` | `INCONCLUSIVE` | 1 | Live 3-way NMN $\times$ Time $\times$ Insulin clamp interaction (`GSE157988`, $n=92$, 23 donors): all 7 modules null for 3-way interaction ($q_{\text{BH}} \ge 0.896$); `M13_OXPHOS` insulin DiD `-0.740` ($p=0.097$). |
| **083GvJ** | `PARTIAL_LIVE_WITH_BOT_MISS` | `CONTEXT_DEPENDENT` | 1 | GTEx v8 ($n=17,382$) OXPHOS–GSH decomposition: between-tissue $r=0.184$ ($p=0.183$), within-tissue non-brain median $r=0.566$, within-tissue brain median $r=0.893$, donor-level cross-brain $r=0.919$ ($p=2.61\times 10^{-155}$). |
| **083GvK** | `PARTIAL_LIVE_WITH_BOT_MISS` | `CONFOUNDED` | 1 | 13 GTEx Brain regions ($n=2,642$) composition decomposition: adjusting for cell composition halves `M19_SenMayo` (`+0.097` $\to$ `+0.044`) while sharpening `M13_OXPHOS` (`-0.087` $\to$ `-0.111`, $p=4.31\times 10^{-5}$) and `M16_GSH` (`-0.033` $\to$ `-0.071`, $p=9.94\times 10^{-5}$). |
| **083GvL** | `PARTIAL_LIVE_WITH_BOT_MISS` | `bot_MISS` | 1 | `GSE278420` 6v6 exact randomization space audited ($\binom{12}{6}=924$, floor $p=0.00216$); GTEx 3-artery baseline ($n=1,335$) confirms `M19_SenMayo` increases with age in Aorta ($+0.179$, $p=1.01\times 10^{-19}$), Coronary ($+0.171$, $p=2.15\times 10^{-4}$), and Tibial ($+0.124$, $p=6.68\times 10^{-14}$). |
| **083GvM** | `PARTIAL_LIVE_WITH_BOT_MISS` | `bot_MISS` | 1 | Audited eQTL Catalogue Release 8 `QTS000015` (294 GTEx datasets; 12 arterial QTDs); EBI REST v2 `QTD000131` queries returned `HTTP 410`; GWAS sumstats staged in Stage 2. |
| **083GvN** | `PARTIAL_LIVE_WITH_BOT_MISS` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | 1 | Track 2 5-cohort molecular transport completed live (`P10_Dynamic` best mean external AUROC `0.684`; Hertfordshire mean across models `0.708`, Jamaica `0.502`); Track 1 BBJ/GWAS Catalog staged. |
| **083GvO** | `PARTIAL_LIVE_WITH_BOT_MISS` | `NON_IDENTIFIABLE` | 1 | DI–DP aging architecture anchor (`prop_DI = 0.349`, `prop_DP = 0.651`; 13 DP, 9 DI, 2 Shared, 1 Null); flagged Cholesky ordering non-identifiability pending Timmers 2022 GIP GWAS. |
| **083GvP** | `PARTIAL_LIVE_WITH_BOT_MISS` | `CONFOUNDED` | 1 | Preregistered primary `P1` (`M01_DNA_Repair` in `GSE164471` $n=53$): raw $\beta=+0.069$ ($p=0.127$) attenuates to $+0.049$ ($p=0.147$) after `C02` proliferation adjustment. |
| **083GvQ** | `PARTIAL_LIVE_WITH_BOT_MISS` | `EXPLORATORY_ONLY` | 1 | Corrected `GSE190756` identity (26-species comparative transcriptomics, staged); live `GSE227359` 8-mammal body-mass-adjusted liver regression (`11,096` orthologs): 532 positive / 82 negative nominal ($p<0.05$) MLS slopes. |
| **083GvR** | `LIVE_COMPLETED` | `CONTEXT_DEPENDENT` | 0 | 8 strictly unpooled human trial contrasts across 24 frozen modules: largest transcriptional shifts in `I2b_NMN_Insulin` ($L_2=1.887$) and `I2a_NMN_Basal` ($L_2=1.460$); highest concentration in `E_Chronic_RT` (`3.29`) and `I4a_Metformin_x_RT` (`3.06`). |
| **083GvS** | `LIVE_COMPLETED` | `CONTEXT_DEPENDENT` | 0 | Live OpenFDA FAERS primary-suspect & ClinicalTrials.gov v2 audit across 6 geroprotector candidates; Dasatinib (`9,641` FAERS) and Sirolimus (`14,304` FAERS) flagged `REPORTING_SIGNAL_REQUIRES_REVIEW`. |
| **083GvT** | `LIVE_COMPLETED` | `REPLICATED_DIRECTIONAL_ASSOCIATION` | 0 | Unified $24 \times 12$ Dynamic Molecular Resilience Atlas: SVD PC1 explains `45.8%` of variance (top 5 PCs `87.9%`), Shannon effective rank = `5.585`; 24/24 ledgers PASS; 10 300-DPI figures. |

---

## Axis 1 & 2: Dynamic Muscle Disuse Memory, Biological Aging & Exercise Epigenomics (`083GvA`–`083GvH`)

### 1. Repeated Disuse Molecular Memory (`083GvA` & `083GvB`)
- **High Reproducibility Across Disuse Bouts and Independent Bed Rest**: In `GSE310344` ($n=9$ donors $\times$ 4 longitudinal stages: Baseline `B`, First Atrophy `A1`, Recovery `R`, Second Atrophy `A2`; normalized CPM), the 24-module transcriptional perturbation of the first disuse bout ($D_1 = A_1 - B$) strongly predicts both the second disuse bout ($D_2 = A_2 - R$; Spearman $\rho = 0.846$, $p = 1.91 \times 10^{-7}$) and an independent older-adult 5-day bed-rest cohort (`GSE224900`; Spearman $\rho = 0.903$, $p = 1.63 \times 10^{-9}$).
- **No Global Protective Attenuation**: Mean absolute perturbation across the 24 frozen modules was `0.372 SD` in $D_1$ and `0.397 SD` in $D_2$ (attenuation ratio $D_2/D_1 = 1.068$), showing that repeated immobilization re-engages the disuse transcriptome at full amplitude rather than globally blunting it.
- **Top Disuse-Responsive Modules (`GSE310344`, $n=9$ pairs, exact sign-flip floor $p = 0.00391$)**:

| Module | Frozen 24 | $D_1$ Mean ($A_1 - B$) | $D_1$ $p_{\text{sf}}$ | $R$ Mean ($R - B$) | $D_2$ Mean ($A_2 - R$) | $D_2$ $p_{\text{sf}}$ | Memory ($D_2 - D_1$) | Memory $p_{\text{sf}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M13_OXPHOS_Complexes_I_V` | Yes | `-1.024` | `0.0039` | `+0.276` | `-1.036` | `0.0039` | `-0.012` | `0.965` |
| `M17_NRF2_Oxidative_Stress` | Yes | `+0.891` | `0.0234` | `+0.205` | `+0.533` | `0.0195` | `-0.358` | `0.0625` |
| `M29_RNA_Processing_Splicing` | No | `+0.829` | `0.0078` | `+0.376` | `+0.569` | `0.1016` | `-0.260` | `0.352` |
| `M09_Mitophagy_Autophagy` | Yes | `+0.755` | `0.0156` | `+0.086` | `+0.621` | `0.0078` | `-0.134` | `0.492` |
| `M03_Chromosome_Structure` | Yes | `+0.748` | `0.0078` | `+0.368` | `+0.389` | `0.2188` | `-0.359` | `0.141` |
| `M02_Replication_Fidelity` | Yes | `+0.721` | `0.0078` | `+0.031` | `+0.793` | `0.0117` | `+0.072` | `0.730` |
| `M14_Mito_Ribosomal_Translation` | Yes | `-0.694` | `0.0156` | `-0.123` | `-0.356` | `0.0820` | `+0.337` | `0.0625` |
| `M26_Muscle_Denervation_Reinnervation` | No | `+0.460` | `0.0547` | `+0.248` | `+0.621` | `0.1055` | `+0.161` | `0.613` |

- **Trajectory Taxonomy (`083GvB`)**: Across all 32 modules (`M01`–`M32`), 12 classified as **Recurrent**, 11 as **Indeterminate**, and 9 as **Reversible**. Because paired RRBS methylation (`GSE310743`) is staged in Colab Stage 2 (`bot_MISS`), transcriptional persistence/attenuation alone is capped at an exploratory ceiling and cannot establish causal DNAm epigenetic memory.

### 2. Biological Aging Independent of Chronological Age (`083GvC`)
- **Divergence Between Chronological and Biological Muscle Aging**: Comparing the age-clamped **PROOF** cohort (`GSE174106`, $n=72$, age 79–83: 22 sarcopenic, 20 gain, 20 stable high, 9 stable low, 1 lyposynthesis sarcopenic) and ordinal sarcopenia progression (`GSE226151`, $n=60$: 20 healthy aged, 20 pre-sarcopenia, 20 sarcopenia) against chronological muscle aging (`GSE164471`, $n=53$) reveals a striking negative correlation between chronological aging and PROOF biological muscle-mass preservation ($\rho = -0.634$, $p = 8.81 \times 10^{-4}$).
- Chronological aging vs. `GSE226151` ordinal sarcopenia trends positive ($\rho = +0.376$, $p = 0.0705$; 3 modules FDR $<0.05$ in `GSE226151`, 0 in PROOF), while PROOF muscle preservation and `GSE226151` sarcopenia severity are inversely correlated ($\rho = -0.428$, $p = 0.0370$).

### 3. Five-Cohort Cross-Population Sarcopenia Prediction & Locked External Transport (`083GvD` & `083GvN`)
- **Reconciled Discovery & Locked External Cohorts**: Discovery was restricted strictly to older adults in `GSE167186` ($n=53$ older-only out of 76 bulk libraries), with scalers and models fit inside CV folds and evaluated zero-leakage on 4 independent external cohorts: `GSE111006` (Hertfordshire, $n=40$), `GSE111010` (Jamaica, $n=39$), `GSE111016` (Singapore, $n=40$), and `GSE226151` (Sarcopenia vs. Healthy Aged, $n=40$).
- **Dynamic Disuse Features Outperform Static Modules Externally**: The 8-feature dynamic signature derived from `083GvA` (`P10_Dynamic_083GvA_Top8`) achieved the highest mean 4-cohort external AUROC (`0.684`, Brier `0.234`) and highest 5-cohort LOCO AUROC (`0.622`), outperforming full 24-module static models (`P5` external `0.613`, LOCO `0.621`) and fibre/immune composition baselines (`P8` external `0.529`, LOCO `0.466`). Cross-population heterogeneity remains pronounced: mean AUROC across all 10 models was `0.708` in Hertfordshire (`GSE111006`) vs. `0.502` in Jamaica (`GSE111010`).

| Model | Features | Disc. `GSE167186` OOF | Ext. Hertfordshire (`GSE111006`) | Ext. Jamaica (`GSE111010`) | Ext. Singapore (`GSE111016`) | Ext. `GSE226151` | Mean 4-Cohort Ext. AUROC | Mean 4-Cohort Brier | 5-Cohort LOCO AUROC |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`P10_Dynamic_083GvA_Top8`** | **8** | `0.576` | **`0.806`** | `0.552` | `0.703` | `0.675` | **`0.684`** | **`0.234`** | **`0.622`** |
| `P1_Nuclear` | 4 | `0.523` | `0.750` | `0.519` | `0.628` | `0.608` | `0.626` | `0.241` | `0.613` |
| `P6_Full_24PlusControls` | 28 | `0.724` | `0.639` | `0.441` | `0.670` | `0.720` | `0.617` | `0.278` | `0.609` |
| `P5_Full_24Modules` | 24 | `0.744` | `0.667` | `0.422` | `0.658` | `0.708` | `0.613` | `0.272` | `0.621` |
| `P2_NAD_Mito` | 8 | `0.542` | `0.458` | `0.489` | `0.725` | `0.748` | `0.605` | `0.232` | `0.582` |
| `P9_Comp_Filtered_Atlas` | 21 | **`0.792`** | `0.597` | `0.407` | `0.663` | `0.748` | `0.604` | `0.274` | `0.611` |
| `P4_Redox_Sen_Immune` | 5 | `0.562` | `0.826` | **`0.674`** | `0.485` | `0.415` | `0.600` | `0.257` | `0.601` |
| `P0_Controls` | 8 | `0.728` | `0.750` | `0.511` | `0.570` | `0.513` | `0.586` | `0.265` | `0.613` |
| `P3_Proteostasis_Ca` | 3 | `0.649` | `0.840` | `0.522` | `0.383` | `0.428` | `0.543` | `0.271` | `0.520` |
| `P8_Fibre_Immune_Comp` | 4 | `0.658` | `0.743` | `0.481` | `0.458` | `0.435` | `0.529` | `0.276` | `0.466` |

### 4. Exercise Aging, Cellular Origins, Epigenetic Training Memory & miRNA Targets (`083GvE`–`083GvH`)
- **Acute vs. Chronic Exercise (`083GvE`)**: In `GSE330697` ($n=93$ samples, 47 donors), acute exercise shifts `M08_MitoRNA` (`+0.213`, $p=0.161$), `M10_Chaperonin` (`+0.184`, $p=0.317$), and `M11_Calcium` (`+0.210`, $p=0.175$) modestly upward, whereas 14-week chronic resistance training in `GSE157585` (MASTERS Placebo, $n=24$ paired donors) produces robust downregulation of `M10_Chaperonin_Proteostasis` (`-0.485`, $p_{\text{sf}} = 1.0 \times 10^{-4}$) and `M11_Calcium_Handling` (`-0.277`, $p_{\text{sf}} = 2.0 \times 10^{-4}$).
- **Power Floors & Mechanistic Ceilings (`083GvF`–`083GvH`)**:
  - `083GvF`: Bulk compartment deconvolution in `GSE330697` shows no significant acute shift in immune (`C03`, $p=0.851$), endothelial (`M30`, $p=0.449$), or ECM/fibrosis (`M27`, $p=0.747$) markers. The staged single-cell archive `GSE214544` (404.1 MB) contains 8 libraries from only **3 paired donors** (exact sign-flip floor $p = 0.25$), precluding population-level inference.
  - `083GvG`: Exact permutation resolution audit shows `GSE151407` (HIIT DNAm, $n=25$) reaches a floor of $p = 5.96 \times 10^{-8}$, whereas `GSE268211` (retraining DNAm, $n=5$ paired donors) has a two-sided exact sign-flip floor of $p = 0.0625$ and is strictly exploratory.
  - `083GvH`: Prioritized `M13_OXPHOS` and `M17_NRF2` as top disuse mRNA targets for staged `GSE86037` miRNA (94.2 MB), noting that disjoint cohorts permit regulatory compatibility only, not individual-level mediation.

---

## Axis 3 & 4: Metabolic State Interaction, Multi-Tissue Bioenergetics, Brain Composition & Genetics (`083GvI`–`083GvO`)

### 5. NAD+ Precursor Response & Insulin-Clamp 3-Way Interaction (`083GvI`)
- **No Significant 3-Way Treatment $\times$ Time $\times$ Insulin Interaction**: In `GSE157988` ($n=92$ biopsies from 23 postmenopausal women: 11 NMN vs. 12 Placebo, pre/post $\times$ basal/insulin clamp), **zero of 7 prespecified modules** showed a significant 3-way interaction (all $p \ge 0.203$, all $q_{\text{BH}} \ge 0.896$).
- **Consistency with `083FvE`**: Carries forward the mandatory `083FvE` correction (`M05_NAD_Biosynthesis` met nominal TOST equivalence $p=0.0305$ in `GSE133261`, whereas `M13_OXPHOS` did not, $p=0.1013$, and remains `INCONCLUSIVE`). Under insulin stimulation in `GSE157988`, `M13_OXPHOS` (`-0.740`, $p=0.097$) and `M08_MitoRNA` (`-0.733`, $p=0.058$) trended negative rather than upregulated.

| Module | Basal DiD | Basal $p$ | Insulin DiD | Insulin $p$ | 3-Way Interaction | Interaction SE | Interaction $p$ | Interaction $q_{\text{BH}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `M05_NAD_Biosynthesis` | `-0.304` | `0.150` | `-0.237` | `0.264` | `+0.067` | `0.224` | `0.768` | `0.896` |
| `M13_OXPHOS_Complexes_I_V` | `-0.539` | `0.178` | `-0.740` | `0.097` | `-0.201` | `0.571` | `0.730` | `0.896` |
| `M06_NAD_Consumption` | `-0.146` | `0.562` | `-0.013` | `0.968` | `+0.133` | `0.336` | `0.697` | `0.896` |
| `M08_MitoRNA_Maintenance` | `-0.414` | `0.166` | `-0.733` | `0.058` | `-0.318` | `0.345` | `0.367` | `0.896` |
| `M09_Mitophagy_Autophagy` | `-0.239` | `0.299` | `-0.122` | `0.672` | `+0.117` | `0.222` | `0.605` | `0.896` |
| `M18_Sirtuins` | `-0.335` | `0.201` | `+0.086` | `0.789` | `+0.421` | `0.320` | `0.203` | `0.896` |
| `M25_Insulin_Response` | `-0.130` | `0.465` | `-0.122` | `0.388` | `+0.008` | `0.155` | `0.960` | `0.960` |

### 6. Mitochondrial-Redox Coupling & Cerebral Composition Decomposition (`083GvJ` & `083GvK`)
- **Non-Interchangeable Estimands in OXPHOS–GSH Coupling (`083GvJ`, GTEx v8 $n=17,382$)**: Using strictly disjoint gene sets (`M13_OXPHOS`: 8 genes; `M16_GSH`: 7 genes), between-tissue correlation across 54 tissues is weak and non-significant ($r = 0.184$, $p = 0.183$), whereas RIN/ischemia-adjusted **within-tissue** coupling is moderate in non-brain tissues (median $r = 0.566$ across 49 tissues with $n \ge 50$) and exceptionally strong in brain (13-region median $r = 0.893$; donor-level cross-brain $r = 0.919$, $n = 382$ donors, $p = 2.61 \times 10^{-155}$).
- **Cell Composition Confounds Bulk Cerebral Aging (`083GvK`, 13 GTEx Brain Regions, $n=2,642$)**: Random-effects pooling across 13 brain regions shows that adjusting for cellular composition shifts substantially attenuates apparent senescence (`M19_SenMayo`) while unmasking stronger intrinsic bioenergetic and redox decline:

| Cerebral Module (13 GTEx Brain Regions) | Raw Pooled $\beta$ (SE) | Raw $p$ | Raw $I^2$ | Comp-Adjusted $\beta$ (SE) | Comp-Adjusted $p$ | Comp-Adjusted $I^2$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `M22_Synaptic_Interneuron` | `-0.0719 (0.0190)` | `0.00256` | `72.0%` | `-0.0706 (0.0136)` | `2.30e-04` | `52.3%` |
| `M13_OXPHOS_Complexes_I_V` | `-0.0874 (0.0236)` | `0.00304` | `60.7%` | `-0.1107 (0.0177)` | `4.31e-05` | `52.0%` |
| `M16_Glutathione_Redox` | `-0.0334 (0.0180)` | `0.08875` | `48.3%` | `-0.0714 (0.0125)` | `9.94e-05` | `43.5%` |
| `M19_SenMayo_Core` | `+0.0970 (0.0135)` | `1.07e-05` | `18.9%` | `+0.0435 (0.0111)` | `0.00198` | `25.3%` |

### 7. Vascular Aging, 7q22.3 Genetics & Disease-Independent Aging (`083GvL`, `083GvM`, `083GvO`)
- **`083GvL` (Vascular Senescence & Quercetin Audit)**: Confirmed exact $\binom{12}{6} = 924$ randomization space (floor $p = 0.00216$) for `GSE278420` (145.5 MB 10x `.h5` staged in Stage 2). Live GTEx 3-artery baseline ($n=1,335$) confirms strong age-associated `M19_SenMayo_Core` elevation in Aorta ($n=432$, $\beta=+0.179$, $p=1.01\times 10^{-19}$), Coronary ($n=240$, $\beta=+0.171$, $p=2.15\times 10^{-4}$), and Tibial ($n=663$, $\beta=+0.124$, $p=6.68\times 10^{-14}$), while `M21_Vascular_Wall_Maintenance` remains flat.
- **`083GvM` (7q22.3 eQTL Audit)**: Verified 294 GTEx datasets (12 arterial QTDs including `QTD000131` Aorta `ge`, $n=472$) in eQTL Catalogue Release 8 `QTS000015`, starting from the corrected `enter-conjectures` v10.0.0 baseline (3 linkage-bystander traps). Live EBI REST v2 `QTD000131` queries for `CCDC71L` and `PRKAR2B` returned `HTTP 410` (deprecated endpoint); Timmers/Zenin GWAS sumstats are staged in Stage 2.
- **`083GvO` (DI–DP Architecture)**: Anchored at `prop_DI = 0.349` / `prop_DP = 0.651` (13 DP, 9 DI, 2 Shared, 1 Null), formally designated `NON_IDENTIFIABLE` because Cholesky residuals depend on trait ordering and measurement error pending ordering-invariant factor sensitivity on Timmers 2022 GIP GWAS.

---

## Axis 5 & 6: Cellular Maintenance, Evolution, Intervention Specificity, Pharmacovigilance & 12-Vector Atlas (`083GvP`–`083GvT`)

### 8. Cellular Maintenance (`083GvP`) & Evolutionary Conservation (`083GvQ`)
- **`083GvP`**: Preregistered primary `P1` (`M01_DNA_Repair` in `GSE164471` $n=53$) showed a non-significant raw age slope ($\beta=+0.069$, $p=0.127$) that attenuated after `C02` proliferation adjustment ($\beta=+0.049$, $p=0.147$); `M08_MitoRNA` remained flat both raw ($\beta=+0.009$, $p=0.829$) and OXPHOS-adjusted ($\beta=+0.028$, $p=0.442$).
- **`083GvQ`**: Corrected the `083F` v1.0 mislabeling of `GSE190756` (confirming it is a 26-species comparative mammalian transcriptomics archive, 76.6 MB, staged in Stage 2). Live body-mass-adjusted MLS regression on `GSE227359` (8 mammals, `11,096` liver orthologs) identified 532 positive and 82 negative nominal ($p<0.05$) MLS-associated orthologs (median mass-adjusted $\beta_{\text{MLS}} = +1.797$).

### 9. Human Intervention Specificity Atlas (`083GvR`) & Live Pharmacovigilance (`083GvS`)
- **`083GvR` (8 Strictly Unpooled Human Trial Contrasts across 24 Frozen Modules)**:

| Intervention Contrast | $L_2$ Magnitude | Mean $|\Delta|$ | Specificity Concentration | Top Shifted Module ($\Delta$ SD) |
| :--- | :---: | :---: | :---: | :--- |
| `I2b_NMN_Insulin` (`GSE157988`) | **`1.887`** | `0.293` | `2.97` | `M10_Chaperonin_Proteostasis` (`-0.870`) |
| `I2a_NMN_Basal` (`GSE157988`) | `1.460` | `0.263` | `2.05` | `M13_OXPHOS_Complexes_I_V` (`-0.539`) |
| `I4b_Metformin_x_BedRest` (`GSE224900`) | `1.218` | `0.205` | `2.54` | `M07_Polyamine_Hypusination` (`-0.522`) |
| `E_Chronic_RT` (`GSE157585`) | `0.973` | `0.148` | **`3.29`** | `M10_Chaperonin_Proteostasis` (`-0.485`) |
| `I4a_Metformin_x_RT` (`GSE157585`) | `0.890` | `0.153` | `3.06` | `M10_Chaperonin_Proteostasis` (`+0.468`) |
| `I3_Metformin_Mono` (`GSE107894`) | `0.803` | `0.132` | `2.54` | `M24_Muscle_Regen_NMJ` (`-0.336`) |
| `X_Acute_Exercise` (`GSE330697`) | `0.708` | `0.121` | `2.36` | `M15_Mito_Dynamics_Biogenesis` (`+0.287`) |
| `I1_NR_Basal` (`GSE133261`) | `0.643` | `0.106` | `2.74` | `M22_Synaptic_Interneuron` (`-0.289`) |

- **`083GvS` (Live OpenFDA FAERS Primary-Suspect & ClinicalTrials.gov v2)**: Spontaneous FAERS counts reflect reporting volume and indication bias (e.g., oncology for Dasatinib, transplant for Sirolimus, T2D for Metformin) and cannot estimate clinical incidence.

| Candidate Intervention | FAERS Primary-Suspect Reports | ClinicalTrials.gov v2 Aging Trials | Evidence Grade |
| :--- | :---: | :---: | :--- |
| **Metformin** | `437,453` | `3,589` | `HUMAN_BIOMARKER_ONLY` |
| **Nicotinamide Riboside** | `42` | `52,593` | `HUMAN_TRANSCRIPTOMIC_ONLY` |
| **NMN** | `4` | `51` | `HUMAN_BIOMARKER_ONLY` |
| **Quercetin** | `1,549` | `9,961` | `HUMAN_TRANSCRIPTOMIC_ONLY` |
| **Dasatinib** | `9,641` | `16` | `REPORTING_SIGNAL_REQUIRES_REVIEW` |
| **Sirolimus (Rapamycin)** | `14,304` | `2,650` | `REPORTING_SIGNAL_REQUIRES_REVIEW` |

### 10. Unified $24 \times 12$ Dynamic Molecular Resilience Atlas (`083GvT`)
- **Effective Dimensionality**: Singular Value Decomposition of the $24 \times 12$ standardized resilience matrix (`A_ChronAge`, `B_BioAge_PROOF`, `S_Sarc_Ord`, `E_ChronicRT`, `X_AcuteEx`, `D1_Disuse1`, `D2_Disuse2`, `R_Recovery`, `I1_NR`, `I2_NMN_Ins`, `I3_Met_Mono`, `I4_Met_RT`) yields a **Shannon effective rank of `5.585`**, with top-5 singular values explaining `45.8%`, `16.0%`, `12.4%`, `9.1%`, and `4.6%` of total variance (`87.9%` cumulative).
- **Key Cross-Vector Geometry**:
  - `A_ChronAge` aligns with acute disuse (`D1` $\rho=+0.472$, `D2` $\rho=+0.433$) and opposes both `B_BioAge_PROOF` ($\rho=-0.634$) and `X_AcuteEx` ($\rho=-0.673$).
  - `S_Sarc_Ord` aligns strongly with repeated disuse (`D1` $\rho=+0.540$, `D2` $\rho=+0.630$) and `I4_Met_RT` ($\rho=+0.540$), while opposing `B_BioAge_PROOF` ($\rho=-0.428$) and `E_ChronicRT` ($\rho=-0.337$).
  - `B_BioAge_PROOF` aligns with `X_AcuteEx` ($\rho=+0.513$) and opposes `D2_Disuse2` ($\rho=-0.574$) and `I4_Met_RT` ($\rho=-0.736$).

---

## Stage 2 Backlog: Explicit `bot_MISS` Witnesses (14 Total, Zero Imputed)

| Study | Witness Code | Staged Resource / Reason |
| :--- | :--- | :--- |
| `083GvB` | `GSE310743_RRBS_METHYLATION` | Human repeated-disuse RRBS methylation directory staged for Colab Pro Stage 2. |
| `083GvE` | `GSE97084_MULTI_MODE_RT_HIIT` | Multi-mode RT/HIIT counts staged for Stage 2 (`GSE330697` & `GSE157585` executed live). |
| `083GvF` | `GSE214544_SCRNA_404MB` | 404.1 MB 10x single-cell exercise archive (3 paired donors; floor $p=0.25$). |
| `083GvG` | `GSE151407_GSE268211_METHYLATION` | Full EPIC methylation arrays staged for Stage 2. |
| `083GvH` | `GSE86037_MIRNA_94MB` | 94.2 MB human bed-rest miRNA archive staged for Stage 2. |
| `083GvI` | `GSE179848_METABOLIC_REF` | 58 MB cellular lifespan reference staged for Stage 2 (`GSE157988` live). |
| `083GvJ` | `GSE179848_SEAHORSE_PXD011967` | Cellular Seahorse flux & muscle proteomics staged (`GTEx` $n=17,382$ live). |
| `083GvK` | `GSE243292_SEAAD_H5AD` | 281–951 MB H5AD cortical snRNA-seq staged (`GTEx` 13-region brain live). |
| `083GvL` | `GSE278420_10X_H5_145MB` | 145.5 MB 10x arterial quercetin archive staged (`GTEx` 3-artery baseline live). |
| `083GvM` | `TIMMERS_ZENIN_7Q22_GWAS` | Timmers 2019 (461 MB) & Zenin (236.7 MB) GWAS sumstats staged (`QTS000015` live). |
| `083GvN` | `BBJ_GWAS_CATALOG_TRACK1` | BioBank Japan & GWAS Catalog Track 1 sumstats staged (Track 2 5-cohort live). |
| `083GvO` | `TIMMERS_2022_GIP_GWAS` | Timmers 2022 GIP & mvAge full GWAS sumstats staged for ordering-invariant factor check. |
| `083GvP` | `GSE113957_GSE226189_GSE179848_FIBROBLASTS` | Large fibroblast cohorts staged (`GSE164471`/`GSE268487`/`GSE133292` live). |
| `083GvQ` | `GSE190756_26SPECIES_PGLS` | 76.6 MB 26-species transcriptomics + TimeTree PGLS staged (`GSE227359` live). |

---

## Packaged Deliverables Verified in `Programme_083G_Results_v1.0.zip`

- **20 Study JSONs**: `results/083G/083GvA_*.json` through `083GvT_*.json` (all strict RFC 8259 JSON).
- **10 Summary & Audit CSV Tables**: `083G_20study_evidence_matrix.csv`, `083G_24ledger_audit.csv`, and 8 study-specific quantitative tables.
- **10 300-DPI Figures**: `fig01_083GvA` through `fig10_083GvT`.
- **Reproducibility Stack**: `SHA256_MANIFEST.json`, `083G_run_suite.py`, `suite_083g/` modules, `tests/test_suite_083g.py`, and `083GvA_vT_Dynamic_Resilience_Atlas.ipynb`.
