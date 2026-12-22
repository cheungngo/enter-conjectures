# Study 102C vNext — Master Technical & Empirical Summary (`ENTER-SIS 4.4`)

**Suite**: Study 102C vNext (`102CvD v5.0`, `102CvE v7.0`, `102CvG v6.0`)  
**Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `SILENT_IMPUTATION=False`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`, strict RFC 8259 JSON `allow_nan=False`)  
**Verification**: 6/6 dual-mode `pytest` PASS (`pytest -q` and `python3 -O -m pytest -q`), SHA-256 manifest verified, 3 publication-grade 300-DPI PNG figures, unified AST-verified Colab notebook (`102C_vNext_All_Scripts.ipynb`).

---

## Executive Synthesis

Study 102C vNext upgrades and re-executes all three translational arms of the **Insight-Circuit, Antipsychotic Dysphoria Rescue, and First-Episode Psychosis (FEP) Blood Methylation** suite on **100% live public datasets** (`GSE53987`, `GSE80655`, Ma'ayan Lab LINCS L1000 Consensus & Instance Signatures + GEO 2014 Drug Perturbations, `GSE152026` EU-GEI EPIC, and `GSE152027` IoPPN 450K):

| Arm | Upgrade | Live Public Cohorts / Libraries | Headline Empirical Finding | Governance / Robustness Gate |
| :--- | :--- | :--- | :--- | :--- |
| **`102CvD`** | `v4 → v5.0` | `GSE53987` ($n=205$, 3 brain regions) + `GSE80655` ($n=281$, 3 brain regions RNA-seq) | Strong cortical cross-cohort replication across 26 locked gene sets (`PFC_BA46` vs `DLPFC`: **$r = 0.7272$, $p = 2.57 \times 10^{-5}$, 84.6% sign concordance**); nominal upregulation of Fatty Acid Degradation / PPAR signaling and downregulation of Mitochondrial Fission & Astrocyte Glutamate Cycle (`STR`/`nAcc`) | 0/26 survive BH-FDR $< 0.05$ after CAMERA inter-gene VIF (up to 45.3); split-control check shows >59% of SCZ–BP sharing is shared-control variance ($r = 0.5219 \to 0.2131$); `STAGE2_CELLXGENE_CENSUS_2025_11_08` gated as `bot_MISS` |
| **`102CvE`** | `v6 → v7.0` | LINCS L1000 Consensus + Instance Up/Down + GEO 2014 + 40 PPD-anchored pathways + 500-compound competitive null | No class-wide monolith ($p = 0.841$); compound-specific polarity separates risk-aligned profiles (`escitalopram` $+0.355$, `pioglitazone` $+0.353$, `clozapine` $+0.331$) from reversal profiles (`trifluoperazine` $-0.349$, `dextrorphan` $-0.264$, `lithium` $-0.235$, `piracetam` $-0.171$ with highest CGR 7-module activation $+1.056$) | Triple-stack `DXO + Piracetam` reverses antipsychotic centroid PPD cosine ($+0.032 \to -0.321$, $\Delta = -0.353$, $p = 0.020$, no hard cancellation); `Piracetam + Lithium` achieves $\Delta = -0.269$ ($p = 0.070$) |
| **`102CvG`** | `v5 → v6.0` | `GSE152026` EU-GEI EPIC ($n=934$) + `GSE152027` IoPPN 450K ($n=800$; 10,564 shared live CpGs) | Deep Smoking + 6-Lineage Leukocyte adjustment collapses background genomic inflation ($\lambda_{GC}$: **$1.92 \to 1.11$** in EU-GEI; **$2.63 \to 1.05$** in IoPPN), revealing **17 Meta-FDR $< 0.05$ CpGs (13 non-MHC)** and **9 spatial DMRs (6 non-MHC)** at `PRKAG3`, `GLUL`, `SDHAF1`, `PRKCB`, `CHKB-CPT1B`, `BHMT2`, `CACNA1C`, `ULK1`, `GABBR1`, and `SLC44A4` | Focal DMR biology rather than diffuse CGR module enrichment ($q_{\text{BH}} \ge 0.629$); strong FEP→Chronic SCZ stability ($r = 0.8034$, $p = 1.68 \times 10^{-62}$, 87.8% sign concordance); cross-cohort FEP AUC increment over covariates is modest ($\Delta\text{AUC} = +0.010$ to $+0.022$, 95% CI crosses 0) |

---

## 1. Arm `102CvD v5.0` — Insight-Circuit Postmortem Brain & Multi-Cohort Replication

### 1.1 Datasets & Design
- **Discovery Cohort (`GSE53987`, Affymetrix HG-U133 Plus 2.0)**: $n = 205$ samples (`PFC_BA46` $n=68$, `HIP` $n=68$, `STR` $n=69$; `CTRL` 55, `BP` 52, `MDD` 50, `SCZ` 48), 21,753 unique HGNC genes collapsed by max-variance probe.
- **Replication Cohort (`GSE80655`, RNA-seq `log2(CPM+1)`)**: $n = 281$ samples (`AnCg` $n=96$, `DLPFC` $n=94$, `nAcc` $n=91$; `SCZ` 71, `BP` 71, `CTRL` 70, `MDD` 69), 20,026 expressed HGNC genes mapped via live `Gandal2018_TableS1.csv` and `PsychENCODE_DER13_DEX_Genes.csv`.
- **Statistical Architecture**: 3-Tier OLS (`Tier1_Base`, `Tier2_Cov` adjusting Age/Sex/PMI/pH/RIN, `Tier3_CellDeconv` adding 4-lineage Neuron/Astrocyte/Oligodendrocyte/Microglia deconvolution scores) paired with Wu & Smyth **CAMERA-VIF** competitive gene-set testing across **26 locked gene sets** (8 custom CGR/097DvC sets + 12 KEGG + 6 GOBP), 300× donor-label permutations, 100× disjoint split-control checks, and Leave-One-Out / Leave-Three-Out (LOO-1 / LOO-3) hub audits.

### 1.2 Top SCZ Tier-2 CAMERA-VIF & Donor-Permutation Results
| Cohort | Region | Gene Set | $n_{\text{genes}}$ | CAMERA $t$ | VIF | $p_{\text{CAMERA}}$ | $q_{\text{BH}}$ | Donor-Perm $p$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `GSE53987` | `PFC_BA46` | `V2_KEGG_Fatty_acid_degradation` | 42 | **+2.942** | 3.90 | 6.77e-03 | 0.176 | **0.0033** |
| `GSE53987` | `STR` | `V2_GOBP_Response_to_copper_ion` | 19 | **+2.650** | 4.12 | 1.31e-02 | 0.313 | — |
| `GSE53987` | `PFC_BA46` | `V2_KEGG_PPAR_signaling` | 72 | **+2.607** | 3.52 | 1.49e-02 | 0.194 | **0.0100** |
| `GSE53987` | `STR` | `V2_GOBP_Mitochondrial_fission` | 12 | **-2.385** | 1.63 | 2.41e-02 | 0.313 | — |
| `GSE53987` | `STR` | `CGR_Astro_Glutamate_Cycle` | 14 | **-1.954** | 1.47 | 6.08e-02 | 0.421 | **0.0498** |
| `GSE53987` | `HIP` | `V2_KEGG_Proteasome` | 42 | **-1.939** | 19.27 | 6.39e-02 | 0.421 | **0.0399** |
| `GSE80655` | `nAcc` | `V2_GOBP_Mitochondrial_fission` | 11 | **-2.131** | 3.00 | 3.98e-02 | 0.375 | — |
| `GSE80655` | `nAcc` | `CGR_Astro_Glutamate_Cycle` | 14 | **-2.088** | 3.78 | 4.37e-02 | 0.375 | — |
| `GSE80655` | `AnCg` | `STD_GOBP_Chemical_synaptic_trans` | 257 | **-1.959** | 45.27 | 5.71e-02 | 0.611 | — |

### 1.3 Cross-Cohort Replication, Split-Control Audit & LOO Hub Sensitivity
- **Cross-Cohort Replication (26 locked sets, SCZ Tier-2 CAMERA $t$)**:
  - `GSE53987 PFC_BA46` vs `GSE80655 DLPFC`: **Pearson $r = 0.7272$ ($p = 2.57 \times 10^{-5}$)**, Spearman $\rho = 0.5111$ ($p = 0.0076$), **84.6% sign concordance**.
  - `GSE53987 PFC_BA46` vs `GSE80655 AnCg`: **Pearson $r = 0.5260$ ($p = 0.0058$)**, **73.1% sign concordance**.
  - `GSE53987 STR` vs `GSE80655 nAcc`: **Pearson $r = 0.3981$ ($p = 0.0440$)**, **73.1% sign concordance**.
- **Split-Control Validation (`PFC_BA46` SCZ vs BP)**: Shared-control correlation $r = 0.5219$ attenuates to disjoint split-control mean **$r = 0.2131$** (95% CI $[-0.0452, +0.4250]$, 100 splits), demonstrating that over half of apparent cross-disorder transcriptomic correlation in shared-control designs is mathematical artifact.
- **LOO-3 Hub Audit (`GSE53987 PFC_BA46` SCZ)**:
  - `V2_KEGG_Proteasome` (full mean $t = -0.8907$, top driver `PSMA7` $t = -2.9463$, LOO-3 mean $t = -0.7476$ — **sign preserved**).
  - `V2_KEGG_Oxidative_phosphorylation` (full $-0.7054$, top driver `UQCRC1` $-3.0146$, LOO-3 $-0.6960$ — **sign preserved**).
  - `CGR_102AvI_VATPass_mTORC1` (full $-0.1966$, top driver `ATP6V0D1` $-2.1898$, LOO-3 $-0.1112$ — **sign preserved**).
  - `CGR_Astro_Glutamate_Cycle` (full $-0.1856$, top driver `GOT2` $-3.4287$, LOO-1 $+0.0639$, LOO-3 $+0.0660$ — **sign flips**, revealing single-gene leverage in PFC, whereas striatal downregulation replicates in `GSE80655 nAcc`).
- **Stage 2 Single-Cell Gate**: `bot_MISS[STAGE2_CELLXGENE_CENSUS_2025_11_08]` (`value: null`) — multi-GB TileDB-SOMA Census is not hydrated in the VM sandbox; an executable Colab hydration hook is embedded in `102C_vNext_All_Scripts.ipynb`.

---

## 2. Arm `102CvE v7.0` — Antipsychotic-Induced Dysphoria vs. Adjunctive & CGR Rescue in LINCS L1000

### 2.1 Coverage, QC Gating & Competitive Null Calibration
- **Matched Compounds**: **41/45** panel compounds matched in live `LINCS_L1000_Chem_Pert_Consensus_Sigs.gmt` (4 absent: `chlorpromazine`, `dextromethorphan`, `nac`, `pirinixic_acid`); **17/41** pass strict `TIER1_PASS` instance QC ($\ge 3$ LINCS instances in `Chem_Pert_up/down` and $\ge 200$ total consensus DEGs).
- **PPD Pathway Axis**: **40 Jaccard-deduplicated ($\le 0.25$)** pathways anchored to `097DvC` Risk24 vs Resilience18 across KEGG 2021, GOBP 2023, and Reactome 2022.
- **Competitive Null**: 500 random QC-passing LINCS compounds yielded PPD cosine mean $-0.0054$ (SD $0.1748$).
- **Class Contrast**: Antipsychotics ($n=13$, mean $+0.0161$) vs Adjuncts ($n=10$, mean $+0.0301$) vs CGR/Glutamatergic ($n=9$, mean $-0.0060$) show no blanket class separation (Mann-Whitney $p = 0.841$), confirming **compound-level specificity**.

### 2.2 Extreme Compound Profiles & CGR 7-Module Net Activation
| Compound | Class | QC Tier | PPD Cosine [95% Boot CI] | $p_{\text{perm}}$ | Null Pct | CGR 7-Mod Net $\log_2\text{OR}$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **`trifluoperazine`** | `FGA_Phenothiazine` | `TIER1_PASS` | **-0.3493** [-0.568, -0.089] | 0.0280 | 2.8% | -0.161 |
| **`bezafibrate`** | `Probe_PPARa` | `TIER2_LOW_QC` | **-0.2725** [-0.546, +0.066] | 0.0920 | 5.8% | **+0.627** |
| **`dextrorphan`** | `CGR_DXO_Metabolite` | `TIER2_LOW_QC` | **-0.2640** [-0.500, -0.013] | 0.0900 | 6.6% | -1.162 |
| **`lithium`** | `Adjunct_MoodStab` | `TIER2_LOW_QC` | **-0.2348** [-0.515, +0.047] | 0.1554 | 9.8% | +0.213 |
| **`piracetam`** | `CGR_Piracetam` | `TIER2_LOW_QC` | **-0.1711** [-0.485, +0.118] | 0.2769 | 17.4% | **+1.056** |
| **`clozapine`** | `SGA_Clozapine` | `TIER1_PASS` | **+0.3306** [-0.000, +0.570] | 0.0320 | 97.2% | **+0.677** |
| **`pioglitazone`** | `Probe_PPARg` | `TIER1_PASS` | **+0.3533** [+0.092, +0.559] | 0.0200 | 98.0% | -0.475 |
| **`escitalopram`** | `Adjunct_SSRI` | `TIER1_PASS` | **+0.3550** [+0.142, +0.547] | 0.0285 | 98.0% | -0.332 |

### 2.3 Triple-Stack Rescue Simulations (Antipsychotic Centroid Baseline = `+0.032`)
| Triple-Stack Template | Stack PPD Cosine | $\Delta$ PPD Cosine | $p_{\text{rescue}}$ vs Null | Pair Internal Cosine | Hard-Cancel ($\le -0.25$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`DXO + Piracetam (Paradox Check)`** | **-0.321** | **-0.353** | **0.0200** | -0.235 | `False` |
| **`CGR_Piracetam + Lithium`** | **-0.237** | **-0.269** | 0.0699 | **+0.178** | `False` |
| `MoodStab_Combo (Li + LTG)` | -0.181 | -0.213 | 0.1319 | -0.036 | `False` |
| `DXO + Quinidine` | -0.167 | -0.200 | 0.1519 | -0.080 | `False` |
| `CGR_Piracetam + Riluzole` | -0.129 | -0.161 | 0.2058 | **+0.186** | `False` |
| `CGR_Piracetam + PPARa (Fenofibrate)` | -0.119 | -0.151 | 0.2268 | -0.152 | `False` |
| `CGR_Piracetam + Forskolin` | -0.118 | -0.151 | 0.2448 | -0.155 | `False` |
| `Ketamine + Forskolin (Paradox Check)` | +0.056 | +0.024 | 0.6204 | -0.045 | `False` |
| `CGR_Forskolin + SSRI` | +0.061 | +0.029 | 0.5984 | -0.140 | `False` |

---

## 3. Arm `102CvG v6.0` — Strict FEP Multi-Cohort Blood Methylation Meta-Analysis & Confounder Audit

### 3.1 Live Two-Cohort Architecture & Confounder Control ($\lambda_{GC}$)
- **Cohorts**:
  - `GSE152026` (EU-GEI EPIC, `GPL21145`): **$n = 934$** (413 FEP, 521 CTRL); 10,580 live target + smoking + 6-lineage leukocyte + autosomal background CpGs extracted via streaming.
  - `GSE152027` (IoPPN 450K, `GPL13534`): **$n = 800$** (307 strict FEP, 203 CTRL, 290 chronic SCZ held out for progression check); 11,316 live CpGs extracted.
  - **Shared Meta-Analysis Universe**: **10,564 shared live CpGs**.
- **Smoking Confounder Audit**: Massive FEP smoking excess in both cohorts (`GSE152026` smoking score $\Delta = +0.3727$, $t = 7.09$, $p = 2.96 \times 10^{-12}$; `AHRR cg05575921` $\Delta = -0.0678$, $p = 1.67 \times 10^{-17}$; `GSE152027` smoking score $\Delta = +0.4592$, $t = 6.64$, $p = 8.25 \times 10^{-11}$; `AHRR` $\Delta = -0.0614$, $p = 2.32 \times 10^{-11}$).
- **Genomic Inflation Collapse ($\lambda_{GC}$ on 5,200+ autosomal background CpGs)**:
  - `GSE152026`: Unadjusted `M0` **$\lambda_{GC} = 1.9199$** $\to$ Deep-adjusted `M2` (`Age + Sex + Smoking + 6-Lineage Leukocytes`) **$\lambda_{GC} = 1.1149$**.
  - `GSE152027`: Unadjusted `M0` **$\lambda_{GC} = 2.6302$** $\to$ Deep-adjusted `M2` **$\lambda_{GC} = 1.0488$**.
  - Fixed-Effect Meta `M2`: **$\lambda_{GC} = 1.2719$**.

### 3.2 Top Meta-Analysis CpGs & Spatial DMRs (17 FDR $< 0.05$, 13 Non-MHC; 9 DMRs, 6 Non-MHC)
| Lead CpG | Locus (GRCh37) | Gene | Ext-MHC | $\beta_{\text{FE}}$ | $Z_{\text{FE}}$ | $p_{\text{FE}}$ | $q_{\text{BH}}$ | $I^2$ (%) | Same Sign |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `cg01357713` | `chr2:219696528` | **`PRKAG3`** | No | +0.01211 | +5.41 | 6.44e-08 | **6.80e-04** | 54.7% | Yes |
| `cg08093277` | `chr6:29595299` | **`GABBR1`** | Yes | +0.00974 | +4.96 | 7.06e-07 | **3.73e-03** | 30.6% | Yes |
| `cg02829279` | `chr16:25043992` | *(intergenic)* | No | -0.00818 | -4.85 | 1.23e-06 | **4.34e-03** | 0.0% | Yes |
| `cg04017672` | `chr1:182359056` | **`GLUL`** | No | -0.00505 | -4.55 | 5.30e-06 | **1.40e-02** | 10.7% | Yes |
| `cg26643967` | `chr19:36485282` | **`SDHAF1`** | No | +0.01803 | +4.46 | 8.30e-06 | **1.40e-02** | 0.0% | Yes |
| `cg04029168` | `chr16:23963538` | **`PRKCB`** | No | -0.00496 | -4.45 | 8.42e-06 | **1.40e-02** | 0.0% | Yes |
| `cg19389372` | `chr19:36485356` | **`SDHAF1`** | No | +0.01927 | +4.43 | 9.30e-06 | **1.40e-02** | 0.0% | Yes |
| `cg05575921` | `chr5:373378` | `AHRR` *(residual smk)* | No | -0.01221 | -4.38 | 1.19e-05 | **1.58e-02** | 29.0% | Yes |
| `cg25815024` | `chr2:219696567` | **`PRKAG3`** | No | +0.01380 | +4.31 | 1.64e-05 | **1.78e-02** | 0.0% | Yes |
| `cg08260245` | `chr22:51016501` | **`CHKB-CPT1B`** | No | +0.01671 | +4.30 | 1.68e-05 | **1.78e-02** | 0.0% | Yes |

- **Non-MHC Spatial DMRs (6 total)**: `SDHAF1` (5 CpGs, $p_{\min} = 8.30 \times 10^{-6}$), `CHKB / CHKB-CPT1B` (12 CpGs, $p_{\min} = 1.68 \times 10^{-5}$), `BHMT2` (6 CpGs, $p_{\min} = 1.30 \times 10^{-4}$), `CACNA1C` (3 CpGs, $p_{\min} = 3.20 \times 10^{-4}$), `ULK1` (3 CpGs, $p_{\min} = 2.51 \times 10^{-3}$), plus 1 additional non-MHC cluster; **MHC DMRs (3 total)**: `GABBR1` (5 CpGs), `SLC44A4` (8 CpGs), `SYNGAP1` (3 CpGs).
- **CGR 9-Module Global Enrichment**: None of the 9 full modules reach permutation FDR $< 0.05$ ($q_{\text{BH}} = 0.629$–$0.711$; highest mean $|Z|$ in `CGR_M6_Astro_Redox` $= 0.992$, $p = 0.271$), establishing that peripheral FEP blood methylation localizes to **focal bioenergetic/glutamatergic DMRs** rather than broad module-wide shifts.
- **FEP $\to$ Chronic SCZ Progression (`GSE152027`, 290 chronic SCZ vs 203 CTRL)**: Across 271 FEP $p < 0.01$ CpGs, Pearson **$r = 0.8034$ ($p = 1.68 \times 10^{-62}$)** with **87.8% sign concordance**.
- **Strict Cross-Cohort FEP Classifier**:
  - Train `GSE152026` ($n=934$) $\to$ Test `GSE152027` ($n=509$): Base Covariates AUC **0.6521** $\to$ + Non-MHC Panel **0.6653** $\to$ + Full Panel **0.6742** ($\Delta\text{AUC} = +0.0222$, 95% CI $[-0.0119, +0.0546]$).
  - Train `GSE152027` ($n=509$) $\to$ Test `GSE152026` ($n=934$): Base Covariates AUC **0.6494** $\to$ + Non-MHC Panel **0.6498** $\to$ + Full Panel **0.6598** ($\Delta\text{AUC} = +0.0104$, 95% CI $[-0.0142, +0.0356]$).

---

## 4. Deliverables & Reproducibility Manifest

All scripts, tests, JSON/CSV results, 300-DPI figures, and the unified AST-verified Colab notebook are packaged in `Study_102C_vNext_Scripts_and_Results.zip`:
- `notebooks/102C_vNext_All_Scripts.ipynb`: Single self-contained Colab notebook containing all upgraded Study 102C scripts (`governance`, `102CvD v5.0`, `102CvE v7.0`, `102CvG v6.0`, `figures`, `runner`, `dual-mode pytest`, and Stage-2 CELLxGENE Census Colab hook).
- `results/102C_vNext_master.json`, `results/102CvD_v5_summary.json`, `results/102CvE_v7_summary.json`, `results/102CvG_v6_summary.json`, `results/SHA256_MANIFEST.json`, and 8 CSV result tables.
- `results/figures/fig1_102CvD_insight_circuit_replication.png`, `fig2_102CvE_lincs_dysphoria_rescue.png`, `fig3_102CvG_fep_methylation_confounder_audit.png` (all 300 DPI).
