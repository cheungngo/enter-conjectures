# Programme 094I — Master Empirical Summary & Governance Report
**PTSD Molecular Resilience, Epigenomics & Neuropsychiatric Systems Atlas (`094Iv0` + `094IvA`–`094IvL`)**

- **Programme Version:** `2.0.0` (13 Studies; Live Stage-1 Execution + Stage-2 Colab Pro Heavy-Archive Gate)
- **Governance Specification:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `ANONYMOUS_DOWNLOAD_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `PRIVATE_INPUTS=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`)
- **Verification Status:** `9/9` unit & integration tests **PASS** identically under standard (`python3 -m pytest`) and optimized (`python3 -O -m pytest`) Python execution; strict RFC 8259 JSON (`allow_nan=False`), `094I_DEPENDENCY_GRAPH.graphml`, `094I_EXECUTION_WITNESS.json`, 6 publication-grade 300-DPI figures (`fig01`–`fig06`), and `SHA256_MANIFEST_094I.json` (22 hashed output artifacts) verified.
- **Google Drive Integration:** Unified Colab notebook (`Programme_094I_13Studies.ipynb`) and `resolve_094i_paths()` mount `/content/drive` and persist caches/outputs under `/content/drive/MyDrive/Dr Uccello/00_Studies/094_PTSD_epi/094I_Atlas`.

---

## 1. Executive Scorecard (13 Studies — Two-Axis ENTER-SIS 4.4 Grading)

Under ENTER-SIS 4.4, **Execution Rigor** (`S1_GOLD` through `S6_BLOCKED`) is strictly decoupled from **Empirical Evidence Strength** (`A`, `B`, `C`, `D`, `N`, `X`, `M`), preventing honest nulls or deferred multi-GB Stage-2 archives from being misreported as pipeline failures or inflated into false discoveries.

| Study ID | Domain & Primary Objective | Execution Grade | Evidence Grade | Key Live Empirical Outcome |
| :--- | :--- | :---: | :---: | :--- |
| **094Iv0** | Public Cohort Audit, Overlap Matrix & Donor Registry | `S1_GOLD` | `A` | 10 GEO cohorts (`n=2,244` samples) + 3 reference registries SHA-256 verified; 3 parent-cohort overlap rules enforced; 4 forensic metadata catches logged |
| **094IvA** | Blood DNAm EWAS Harmonization & Stage-2 Gate | `S5_STAGED_ONLY` | `M` | Live `GSE287261` metadata audit (`n=77`, 23 donors, 4 mixed cell fractions) & 8-locus EWAS registry; multi-GB blood EPIC beta matrices gated (`ENABLE_STAGE2_HEAVY_ARCHIVES=False`) |
| **094IvB** | Postmortem Brain Regional EPIC DNAm (`GSE349373`) | `S5_STAGED_ONLY` | `M` | Live forensic audit (`n=904` samples, **304 unique `Br####` donors**, 296 with all 3 regions AMG/HPC/PFC; 102 Ctrl / 101 MDD / 101 PTSD); caught GEO `Plasma cfDNA` mislabeling; 3.4 GB beta matrix gated for Stage-2 |
| **094IvC** | Glucocorticoid Response & 094I-24 Multi-Cohort Meta | `S1_GOLD` | `B` | `GSE217320` PBMC DEX 50 vs 0 nM: `FKBP5` $\Delta\log_2\text{CPM}=+2.63$ ($t=37.44, p=1.58\times10^{-18}$), **20/24 modules FDR<0.05**, 5 nominal PTSD$\times$DEX interactions; 3-cohort independent Paule–Mandel meta: 2 nominal (`P09`, `P10`, $p<0.05$), 0 FDR<0.05 |
| **094IvD** | Multi-Tissue Brain/Blood cis-eQTL ACAT & Open Targets | `S1_GOLD` | `B` | Live GTEx v8 Brain (AMG/HPC/BA9/NAc) + Whole Blood cis-eQTL ACAT: **13/14 loci BH-FDR<0.05** (`CD40` active in all 5 tissues, $q=1.80\times10^{-16}$); eQTL Catalogue R8 audited (`1,210` datasets) |
| **094IvE** | Neurocardiac PTSD–AF Axis (Brain–Heart Co-Expression) | `S1_GOLD` | `B` | **6/11** neurocardiac loci dual-expressed ($\ge1$ TPM) in GTEx v8 Brain & Heart (`ATP2A2`, `RYR2`, `CACNA1C`, `ERBB2`, `IL6R`, `ZFHX3`); `CACNA1C` shows zero shared significant Brain-BA9/Heart-AA cis-eQTLs |
| **094IvF** | Neurodegeneration & Synaptic Axis (APOE-Free Audit) | `S1_GOLD` | `B` | **3/8** non-APOE synaptic/immune loci carry Open Targets AD genetic evidence (`FCER1G=0.578`, `GRIA1=0.483`, `NTRK2=0.109`) vs `APOE=0.881` benchmark; high Hippocampus/Amygdala expression (`DLG4=115.4`, `NTRK2=40.3` TPM) |
| **094IvG** | Trans-Ancestry 1000G Phase 3 Divergence Audit | `S1_GOLD` | `A` | **7/7** PTSD sentinel SNPs resolved live on GRCh38 across AFR/AMR/EAS/EUR/SAS; **3/7** exceed $F_{ST}\ge0.10$ (`CRHR1 rs110402` $F_{ST}=0.187$, `BDNF rs6265` $F_{ST}=0.145$, `CACNA1C rs1006737` $F_{ST}=0.120$) |
| **094IvH** | MitoCarta 3.0, GenAge & Ledoit–Wolf Coordination | `S1_GOLD` | `B` | Live MitoCarta 3.0 (`119` pathways) + GenAge (`307` genes) + M01–M12 scored across `GSE97356` & `GSE64813`; `0` FDR<0.05 mean shifts, **10/15** directionally concordant; uniform **negative** Ledoit–Wolf $\Delta C_m$ across top modules (network decoherence in PTSD) |
| **094IvI** | Longitudinal Trauma Trajectory & Signed Reversal | `S1_GOLD` | `B` | `GSE64813` (`n=94` paired Pre$\rightarrow$Post donors): 0 FDR<0.05 diff-in-diff; `GSE81761` (500 top-variance probes): **stronger molecular normalization in PTSD Improved ($R_m=+0.829$)** vs PTSD Not Improved ($R_m=+0.693$) |
| **094IvJ** | Cell-Composition Attenuation ($M_0\rightarrow M_4$) & snRNA | `S1_GOLD` | `B` | Adjusting `GSE97356` for 5 leukocyte marker proxies attenuates PTSD module effects by **median 23.2%** (up to 84.1% for `P20_Mitochondrial_RNA_Transport`), while preserving sign in **20/23** modules; `GSE313257` capped at $n=6$ exploratory ceiling |
| **094IvK** | ChEMBL, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS | `S1_GOLD` | `A` | **7/7** PTSD trial counts live (`KETAMINE=47`, `SERTRALINE=37`, `PRAZOSIN=31`, `PROPRANOLOL=31`, `PAROXETINE=28`); **5/5** ChEMBL human protein targets verified; **6/6** OpenFDA FAERS True-PS signals live (`PAROXETINE` Suicidal Ideation ROR=8.71, `PROPRANOLOL` Bradycardia ROR=8.22, `SERTRALINE` AF ROR=1.28) |
| **094IvL** | Leakage-Free CV, External Transport & Synthesis | `S1_GOLD` | `A` | WTC 5-fold internal CV AUROC=`0.661` collapses to **0.507** on external MRS (`cal_slope=-0.014`); MRS$\rightarrow$WTC AUROC=`0.430`; complete-case effective rank $r_{\text{eff}}=1.54$ (WTC) vs $6.90$ (MRS) |

---

## 2. Phase 1 — Foundation, Forensic Audits & Multi-Cohort Transcriptomics (`094Iv0`–`094IvC`)

### 2.1 `094Iv0` — Public Cohort Registry, Overlap Governance & Forensic Catches
All 10 GEO series matrices (`n=2,244` total samples) and 3 public reference registries (`Human.MitoPathways3.0.gmx`, GenAge `human_genes.zip`, eQTL Catalogue R8 `dataset_metadata_r8.tsv`) were verified live with SHA-256 checksums. Four critical forensic metadata catches were identified before modeling:

1. **`GSE349373` (HIGH severity):** GEO `source_name_ch1` erroneously labels all 904 postmortem brain samples (`Br####_AMG`, `Br####_HPC`, `Br####_PFC`; BioProject `PRJNA1538106`) as `Plasma cfDNA`. Our parser extracts verified brain-bank donor IDs and anatomical region labels directly from sample titles.
2. **`GSE287261` (HIGH severity):** The 77 longitudinal oral-ketamine PTSD DNAm samples (23 unique donors) mix four distinct tissue/cell fractions (`PBMC`: 59, `Whole Blood`: 15, `Pellet`: 2, `Peripheral Blood Mononuclear Cells`: 1), mandating leukocyte deconvolution covariates in Stage-2 DNAm regressions.
3. **`GSE313257` (HIGH severity):** Contains only $n=6$ independent postmortem hippocampal donors (3 PTSD, 3 Control). Under donor-level inference, pseudobulk testing is strictly capped at exploratory power regardless of nucleus count.
4. **`GSE81761` (MODERATE severity):** Timepoint strings split between `'Follow-Up'` ($n=26$) and `'Follow Up'` ($n=17$). Harmonizing this formatting quirk is essential to recover the full longitudinal follow-up arm ($n=43$).

**Cohort Overlap Governance:** To prevent parent-cohort double-counting, `GSE164877` (WTC continuous PCL) is never pooled with `GSE97356` (WTC Current vs Never) in primary meta-analysis; `GSE63878` (MRS Affymetrix) is never pooled with `GSE64813` (MRS RNA-seq); and `GSE217320` PBMC and NGN2 arms are modeled separately.

### 2.2 `094IvA` & `094IvB` — Epigenomic Staging & Postmortem Brain Architecture
- **`094IvA`:** Audited 8 prioritized blood DNAm candidate loci (`FKBP5`, `CRHR1`, `NR3C1`, `BDNF`, `CD40`, `SLC25A12`, `MAD1L1`, `PTPRT`) and staged `GSE287261` metadata (`n=77`, 23 unique donors). Multi-GB raw EPIC beta matrices (`GSE287261_MethylationProfiles.csv.gz` ~800 MB, `GSE132203` ~1.2 GB, `GSE198904` ~950 MB) are cleanly gated via `bot_MISS[STAGE2_HEAVY_ARCHIVE_DEFERRED]` under `ENABLE_STAGE2_HEAVY_ARCHIVES=False`.
- **`094IvB` (`GSE349373`):** Live donor-level decomposition confirmed **304 unique postmortem donors** (`Control`: 102, `MDD`: 101, `PTSD`: 101) across 904 EPIC samples (`HPC`: 303, `AMG`: 302, `PFC`: 299), with **296 donors (97.4%)** possessing complete tri-region paired methylation profiles (`AMG + HPC + PFC`) and 8 donors having 2 regions. The 3.4 GB `GSE349373_beta_funnorm.tsv.gz` matrix is gated for Stage-2 Colab Pro execution.

### 2.3 `094IvC` — Donor-Blocked Glucocorticoid Response & 3-Cohort Paule–Mandel Meta-Analysis
- **Live Positive Control (`GSE217320` PBMC, $n=19$ matched 0 vs 50 nM paired donors; 10 PTSD, 9 Control):** Dexamethasone (50 nM vs 0 nM) robustly induced `FKBP5` ($\Delta\log_2\text{CPM} = +2.629$, paired $t=37.44$, $p=1.58\times10^{-18}$), validating assay fidelity.
- **094I-24 DEX Main Effects:** **20 of 24 modules** survived BH-FDR $< 0.05$ for DEX 50 vs 0 nM perturbation. Strongest suppression occurred in `P14_CD40_Antigen_Presentation` ($\Delta=-1.438, q=3.23\times10^{-9}$), `P22_Proteostasis_Autophagy` ($\Delta=-0.895, q=1.35\times10^{-8}$), `P17_Oligodendrocyte_Myelin` ($\Delta=-0.812, q=1.35\times10^{-8}$), and `P13_Innate_Immunity` ($\Delta=-0.984, q=1.23\times10^{-7}$), while `P05_AMPA_Receptor_Signaling` was induced ($\Delta=+0.807, q=1.55\times10^{-8}$).
- **PTSD $\times$ DEX Donor-Level Interaction:** Five modules reached nominal $p<0.05$ (none FDR $< 0.05$ at $n=19$ donors): `P10_Glutamate_Glutamine_Metabolism` ($\Delta\text{diff}=-0.234, p=0.026$), `P24_Circadian_Sleep_Regulation` ($+0.511, p=0.030$), `P02_HPA_Axis_Regulation` ($+0.438, p=0.038$), `P03_cAMP_CREB_Signaling` ($+0.363, p=0.042$), and `P06_LTP_Synaptic_Plasticity` ($+0.301, p=0.047$).
- **3-Cohort Independent Paule–Mandel Meta-Analysis (`GSE97356` WTC + `GSE64813` MRS Post + `GSE217320` 0 nM):** Two modules achieved nominal cross-cohort significance with `LOCO=True` sign consistency, though none survived BH-FDR $< 0.05$:
  - `P09_Glutamate_Clearance`: $\hat{\beta}_{\text{PM}}=+0.173$, $p=0.018$, $q=0.383$, $I^2=0.0\%$, LOCO sign-consistent.
  - `P10_Glutamate_Glutamine_Metabolism`: $\hat{\beta}_{\text{PM}}=+0.139$, $p=0.032$, $q=0.383$, $I^2=21.9\%$, LOCO sign-consistent.
  - `P01_Glucocorticoid_Signaling`: $\hat{\beta}_{\text{PM}}=+0.114$, $p=0.088$, $I^2=0.0\%$, LOCO sign-consistent.
- **Continuous PCL Sensitivity (`GSE164877`, $n=226$):** Zero modules survived BH-FDR $< 0.05$ for Spearman correlation with continuous PCL scores, reinforcing that cross-sectional peripheral transcriptomic effect sizes in PTSD are modest.

---

## 3. Phase 2 — Causal Genetics, Neurocardiac, Neurodegeneration & Ancestry (`094IvD`–`094IvG`)

### 3.1 `094IvD` — Multi-Tissue GTEx v8 cis-eQTL ACAT & eQTL Catalogue R8
Audited all **1,210** eQTL Catalogue R8 datasets (highlighting brain, cortex, hippocampus, amygdala, monocyte, microglia, and T-cell studies) and executed live GTEx Portal API v2 cis-eQTL queries across 5 tissues (`Brain_Amygdala`, `Brain_Hippocampus`, `Brain_Frontal_Cortex_BA9`, `Brain_Nucleus_accumbens_basal_ganglia`, `Whole_Blood`):
- **13 of 14 prioritized PTSD loci** achieved multi-tissue ACAT BH-FDR $< 0.05$ (only `NTRK2` had no significant GTEx v8 cis-eQTL in the 5 queried tissues).
- **`CD40` (`rs745307`)** showed significant cis-eQTL activity across **all 5/5 tissues** (ACAT $p=5.55\times10^{-17}$, $q=1.80\times10^{-16}$).
- Other top multi-tissue cis-eQTL anchors: `FCER1G` (`rs2070901`, 2 tissues, $q<10^{-16}$), `MAD1L1` (`rs4262234`, Open Targets MDD genetic score `0.335`), `MAPK3` (`rs12919683`), `IL6R` (`rs4553185`, 2 tissues, $q=7.22\times10^{-16}$), `SLC25A12` (`rs4668412`, 2 tissues, $q=9.36\times10^{-8}$), `GRIN2A` ($q=5.89\times10^{-7}$), `CRHR1` ($q=4.99\times10^{-6}$), `NR3C1` ($q=1.08\times10^{-5}$), `BDNF` ($q=1.08\times10^{-5}$), `FKBP5` ($q=2.26\times10^{-5}$), and `NAMPT` ($q=2.77\times10^{-5}$).
- FinnGen R12 `F5_PTSD` (`~815 MB`) archive URL verified live (`HTTP 200`); full genome-wide summary-stat colocalization is gated for Stage-2.

### 3.2 `094IvE` — Neurocardiac PTSD–Atrial Fibrillation (AF) Axis
Live GTEx v8 median expression profiling across Brain (4 regions) and Heart (`Atrial_Appendage`, `Left_Ventricle`) identified **6 of 11** neurocardiac candidate loci as dual-expressed ($\ge 1.0$ TPM in both organs):
- **`ATP2A2`** (Brain `75.1` TPM, Heart `515.9` TPM)
- **`RYR2`** (Brain `5.8` TPM, Heart `79.0` TPM)
- **`ERBB2`** (Brain `6.3` TPM, Heart `29.8` TPM)
- **`CACNA1C`** (Brain `3.3` TPM, Heart `10.8` TPM)
- **`IL6R`** (Brain `2.7` TPM, Heart `4.7` TPM)
- **`ZFHX3`** (Brain `1.4` TPM, Heart `2.4` TPM)
- By contrast, `CRHR1` (`5.8` Brain vs `0.0` Heart) is brain-restricted and `SCN5A` (`0.3` Brain vs `35.6` Heart) / `KCNJ5` (`0.4` Brain vs `4.0` Heart) are heart-enriched.
- **Brain–Heart `CACNA1C` eQTL Overlap Check:** Zero shared significant cis-eQTL variants overlapped between `Brain_Frontal_Cortex_BA9` and `Heart_Atrial_Appendage`, indicating tissue-specific regulatory architecture rather than a single shared cis-eQTL mechanism.

### 3.3 `094IvF` — Neurodegeneration & Synaptic Plasticity Axis (APOE-Free Sensitivity)
Querying Open Targets v4 Alzheimer's Disease (`MONDO_0004975`) genetic evidence alongside GTEx v8 Hippocampus/Amygdala/BA9 expression demonstrated substantial **non-APOE** genetic and synaptic convergence:
- Benchmark `APOE`: AD genetic score `0.881`, Hippocampus `611.9` TPM, Amygdala `1154.3` TPM.
- **3 of 8 non-APOE loci** carried direct Open Targets AD genetic scores: **`FCER1G`** (`0.578`; HPC `12.0`, AMG `12.9` TPM), **`GRIA1`** (`0.483`; HPC `35.8`, AMG `27.6` TPM), and **`NTRK2`** (`0.109`; HPC `40.3`, AMG `73.0` TPM). Additional synaptic targets showed strong overall AD evidence via drug/literature/pathway channels (`GRIN2B` overall `0.628`, `GRIN2A` overall `0.617`, `DLG4` HPC `115.4` / BA9 `203.4` TPM).

### 3.4 `094IvG` — Trans-Ancestry 1000G Phase 3 Sentinel Allele Frequency Divergence
All **7/7** PTSD sentinel SNPs resolved live on GRCh38 via Ensembl REST across all 5 1000 Genomes Phase 3 superpopulations (`AFR`, `AMR`, `EAS`, `EUR`, `SAS`):

| Gene | rsID | GRCh38 Coord | AFR | AMR | EAS | EUR | SAS | AF Range | $F_{ST}$ Proxy | Divergence Flag |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CRHR1** | `rs110402` | `chr17:45802681` | 0.289 | 0.524 | 0.902 | 0.448 | 0.720 | **0.613** | **0.187** | **HIGH ($\ge0.10$)** |
| **BDNF** | `rs6265` | `chr11:27658369` | 0.011 | 0.153 | 0.488 | 0.197 | 0.202 | **0.478** | **0.145** | **HIGH ($\ge0.10$)** |
| **CACNA1C** | `rs1006737` | `chr12:2236129` | 0.539 | 0.282 | 0.051 | 0.316 | 0.238 | **0.488** | **0.120** | **HIGH ($\ge0.10$)** |
| **IL6R** | `rs2228145` | `chr1:154454494` | 0.087 | 0.536 | 0.323 | 0.360 | 0.300 | 0.449 | 0.094 | Moderate |
| **CD40** | `rs1883832` | `chr20:46118343` | 0.026 | 0.212 | 0.433 | 0.259 | 0.274 | 0.407 | 0.093 | Moderate |
| **MAD1L1** | `rs12672003` | `chr7:24607603` | 0.026 | 0.122 | 0.059 | 0.108 | 0.045 | 0.097 | 0.021 | Low |
| **FKBP5** | `rs1360780` | `chr6:35639794` | 0.421 | 0.288 | 0.246 | 0.306 | 0.333 | 0.175 | 0.016 | Low |

**Methodological Implication:** Because 3 of 7 core PTSD loci (`CRHR1`, `BDNF`, `CACNA1C`) exhibit extreme population differentiation ($F_{ST} \in [0.120, 0.187]$; e.g., `BDNF` Val66Met is `1.1%` in AFR vs `48.8%` in EAS), EUR-derived polygenic scores and single-ancestry LD fine-mapping cannot be transferred uncalibrated to AFR or EAS trauma cohorts.

---

## 4. Phase 3 — Bioenergetics, Longitudinal Reversal, Cell Attenuation, Safety & Synthesis (`094IvH`–`094IvL`)

### 4.1 `094IvH` — Mitochondrial Bioenergetics, GenAge & Ledoit–Wolf Coordination
- Loaded MitoCarta 3.0 (`119` pathways, `1,136` unique genes) and GenAge (`307` human longevity genes) alongside `M01`–`M12` maintenance modules across `GSE97356` and `GSE64813`.
- **Mean-Level Shifts:** Zero maintenance/mitochondrial modules survived BH-FDR $< 0.05$ in `GSE97356` (top nominal trend: `M03_Chromatin_Maintenance` $\Delta=+0.190, p=0.067$), though **10 of 15** modules were directionally concordant in `GSE64813`. (`MT-*` mtDNA-encoded transcripts were absent from the `GSE97356` filtered count matrix, logged transparently without imputation.)
- **Ledoit–Wolf Shrinkage Coordination ($\Delta C_m$):** Every top maintenance module showed **negative** $\Delta C_m$ (reduced within-module gene–gene co-expression coherence in Current PTSD vs Never PTSD), strongest in `M12_Cellular_Stress_Response` ($\Delta C_m = -0.126$), `M03_Chromatin_Maintenance` ($\Delta C_m = -0.098$), `M06_NAD_Metabolism` ($\Delta C_m = -0.082$), `M10_Autophagy` ($\Delta C_m = -0.075$), and `GENAGE_HUMAN_LONGEVITY` ($\Delta C_m = -0.073$). This points to **network decoherence** rather than large mean expression shifts in chronic PTSD blood.

### 4.2 `094IvI` — Longitudinal Deployment Trajectories (`GSE64813`) & Signed Reversal (`GSE81761`)
- **`GSE64813` ($n=94$ paired Pre$\rightarrow$Post deployment donors):** No 094I-24 module reached BH-FDR $< 0.05$ for Case vs Control difference-in-differences (top nominal trends: `P11_Chloride_Inhibitory_Balance` DiD=$+0.148, p=0.084$; `P23_DNA_Repair_Chromatin_Ageing` DiD=$+0.078, p=0.109$; `P19_Mitochondrial_OXPHOS` DiD=$-0.171, p=0.118$).
- **`GSE81761` Longitudinal Symptom-Recovery Signed Reversal ($R_m$, top 500 most variable probes):** Anchoring the baseline disease vector $d$ (`PTSD` $n=39$ vs `No PTSD` $n=27$), **PTSD Improved** patients ($n=12$ Baseline, $n=12$ Follow-Up) achieved a substantially stronger positive signed reversal score (**$R_m = +0.829$**) than **PTSD Not Improved** patients ($n=11$ Baseline, $n=11$ Follow-Up; **$R_m = +0.693$**), consistent with partial molecular normalization tracking clinical recovery.

### 4.3 `094IvJ` — Cell-Type Composition Attenuation ($M_0 \rightarrow M_4$) & snRNA-seq Power Ceiling
- Adjusting `GSE97356` PTSD module effects for 5 canonical leukocyte composition proxies (`NEUTROPHIL`, `MONOCYTE`, `T_CELL`, `B_CELL`, `NK_CELL`) produced a **median effect-size attenuation of 23.2%**, while **preserving effect direction in 20 of 23 scored modules**.
- Most cell-composition-sensitive modules: `P20_Mitochondrial_RNA_Transport` (`84.1%` attenuated: $\beta_{M_0}=0.091 \rightarrow \beta_{M_4}=0.015$), `P04_NMDA_Receptor_Signaling` (`54.4%`), `P22_Proteostasis_Autophagy` (`50.6%`), `P17_Oligodendrocyte_Myelin` (`42.0%`), and `P07_Postsynaptic_Scaffolding` (`40.5%`).
- `GSE313257` hippocampal snRNA-seq (`n=6` donors, 2.3 GB RDS) is audited and gated for Stage-2 with an explicit exploratory power ceiling.

### 4.4 `094IvK` — Therapeutic Translation, ChEMBL, ClinicalTrials.gov v2 & OpenFDA FAERS True-PS
- **ClinicalTrials.gov v2 Live PTSD Trial Counts:** `KETAMINE` (**47** trials), `SERTRALINE` (**37**), `PRAZOSIN` (**31**), `PROPRANOLOL` (**31**), `PAROXETINE` (**28**), `D-CYCLOSERINE` (**15**), `MIFEPRISTONE` (**7**).
- **ChEMBL Human Single-Protein Targets Verified (5/5):** `FKBP5` (`CHEMBL2052031`), `CRHR1` (`CHEMBL1800`), `NR3C1` (`CHEMBL2034`), `GRIN2A` (`CHEMBL1972`), `IL6R` (`CHEMBL2364155`).
- **OpenFDA FAERS Live Primary-Suspect (`drugcharacterization=1`) Disproportionality Audit (6/6 pairs):**

| Drug | MedDRA Reaction (Exact) | Cases ($a$) | ROR | 95% CI Lower | PRR | Signal Flag |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **PAROXETINE** | `SUICIDAL IDEATION` | 3,251 | **8.71** | 8.40 | 8.43 | `True` |
| **PROPRANOLOL** | `BRADYCARDIA` | 1,447 | **8.22** | 7.80 | 8.08 | `True` |
| **SERTRALINE** | `SUICIDAL IDEATION` | 5,171 | **5.75** | 5.59 | 5.64 | `True` |
| **KETAMINE** | `DISSOCIATION` | 10 | **5.38** | 2.89 | 5.37 | `True` |
| **PRAZOSIN** | `ORTHOSTATIC HYPOTENSION` | 26 | **4.17** | 2.84 | 4.16 | `True` |
| **SERTRALINE** | `ATRIAL FIBRILLATION` | 1,307 | **1.28** | 1.21 | 1.28 | `True` |

*Mechanistic Ceiling:* FAERS disproportionality (ROR/PRR) reflects spontaneous reporting and indication confounding (e.g., SSRI suicidal ideation) and is strictly hypothesis-generating for pharmacovigilance monitoring—never causal incidence or efficacy proof.

### 4.5 `094IvL` — Leakage-Free Cross-Cohort Transport, Effective Rank & Governance Synthesis
- **Bidirectional Leakage-Free External Transport (21 shared 094I-24 modules, train-only `StandardScaler`, L2 Logistic Regression):**
  - **WTC (`GSE97356`, $n=282$) $\rightarrow$ MRS (`GSE64813`, $n=94$):** 5-fold donor-grouped internal CV AUROC = **`0.6613`** (Brier `0.1913`), dropping to external transport AUROC = **`0.5070`** (Brier `0.3194`, calibration slope `-0.0139`).
  - **MRS (`GSE64813`, $n=94$) $\rightarrow$ WTC (`GSE97356`, $n=282$):** 5-fold internal CV AUROC = **`0.4024`**, external transport AUROC = **`0.4298`** (Brier `0.3510`, calibration slope `-0.1768`).
- **Complete-Case Effective Rank ($r_{\text{eff}}$ out of 21 modules):** `GSE97356` WTC = **`1.54`** vs `GSE64813` MRS = **`6.90`**. The stark dimensionality gap (WTC blood variance is dominated by a ~1.5-dimensional leukocyte/inflammatory axis, whereas MRS spans ~6.9 independent axes) explains directly why uncalibrated blood transcriptomic classifiers fail to generalize across trauma cohorts.

---

## 5. Stage-2 Heavy-Archive Roadmap (Colab Pro) & Reproducibility Manifest

To execute the multi-GB Stage-2 epigenomic, snRNA-seq, and genome-wide GWAS summary-stat modules (`094IvA` raw EPIC betas, `094IvB` `GSE349373_beta_funnorm.tsv.gz` 3.4 GB, `094IvD/E/F` FinnGen R12 `~815 MB` archives, `094IvJ` `GSE313257` 2.3 GB Seurat RDS):
1. Open `Programme_094I_13Studies.ipynb` in Google Colab Pro (High-RAM runtime).
2. Mount Google Drive (`/content/drive/MyDrive/Dr Uccello/00_Studies/094_PTSD_epi/094I_Atlas`).
3. Toggle `ENABLE_STAGE2_HEAVY_ARCHIVES = True` and run all cells.

All 22 generated Stage-1 output files (`studies/094Iv0_results.json` through `studies/094IvL_results.json`, `094I_ALL_STUDIES_COMBINED.json`, `094I_EXECUTION_WITNESS.json`, `094I_DEPENDENCY_GRAPH.graphml`, `figures/fig01`–`fig06`) are cryptographically sealed in `results/SHA256_MANIFEST_094I.json` inside `Programme_094I_Results_v1.0.zip`.
