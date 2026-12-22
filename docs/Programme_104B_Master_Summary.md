# Programme EC-2026 — Suite `104B` v2.0 Master Summary
## 25-Study Public-Data Bioinformatics, Statistical Genomics & Translational Neuroscience Audit (`104Bv0` + `104BvA`–`104BvX`)

**Date:** December 21, 2026  
**Governance:** `ENTER-SIS 4.4` (`cheungngo/enter-genomics` v0.10.0)  
**Epistemic Locks:** `PUBLIC_DATA_ONLY = True` | `CONTROLLED_ACCESS_DATA = False` | `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0` | `DONOR_LEVEL_INFERENCE = True` | `COMPARTMENT_QUARANTINE = True` | `STRICT_RFC8259_JSON = True`  
**Verification:** 9/9 dual-mode `pytest` PASS (`python3 -m pytest` and `python3 -O -m pytest`, zero bare `assert`s) | 94/94 SHA-256 checksums verified (`SHA256_MANIFEST_104B.json`, 0 mismatches) | 25/25 `ENTER-EXECUTION-WITNESS/1.0` files emitted.

---

## 1. Executive Synthesis & Central Scientific Verdicts

Suite `104B` v2.0 executes all **25 studies** (`104Bv0` + `104BvA`–`104BvX`) on **100% live open-access public datasets and APIs** (NCBI GEO, Broad MitoCarta 3.0, GTEx v10/API v2, Human Protein Atlas, eQTL Catalogue R8, Ensembl REST, GWAS Catalog REST, Reactome GMT, AnAge Build 15, PubChem PUG REST, ChEMBL REST, RCSB PDB `4EY7`, AlphaFold DB, OpenFDA FAERS, ClinicalTrials.gov v2, and Europe PMC REST). Every unretrieved bulk archive, unmeasured clinical covariate, or absent human intervention dataset is recorded as a typed `bot_MISS[...]` sentinel in `104B_BOT_MISS_LEDGER.csv` (20 entries) rather than imputed as zero.

Five headline conclusions emerge from the live empirical rerun:

1. **Broad Mitochondrial Translation Replicates in Whole Blood, Not the Isolated 4-Gene Core (`104BvD`, `104BvP`, `104BvW`):** Under strict compartment quarantine across three independent whole-blood MDD cohorts (`GSE19738`, `GSE98793`, `GSE76826`), the frozen 4-gene core (`MRPL34`, `MRPS27`, `MRPL15`, `LARS2`) is near-null in random-effects meta-analysis (`g = -0.054`, `95% CI [-0.298, +0.189]`, `p = 0.663`, `I² = 0%`) and does not beat 1,000 expression-matched random 4-gene nulls (`p_emp = 0.48–0.94`). By contrast, the full 155-gene **MitoCarta 3.0 Mitochondrial Translation** pathway shows consistent whole-blood suppression (`g = -0.248`, `95% CI [-0.492, -0.004]`, `p = 0.047`, `I² = 0%`). PBMC cohorts (`GSE38206`, `GSE39653`) display extreme heterogeneity (`I² = 86.6%`), confirming that unstratified peripheral blood pooling is invalid.
2. **Acute Immune & Glucocorticoid Stress Drives Broad Ribosomal/OXPHOS Suppression (`104BvE`, `104BvK`):** Paired human ex vivo LPS (`GSE19738`, `n = 65` pairs) and in vivo oral dexamethasone (`GSE46743`, `n = 160` male pairs) both strongly suppress `Core4_MitoTransl` (`dz = -0.65` and `-1.23`), **but** suppress the negative-control `CytosolicRibosome` module (`dz = -0.76` and `-1.39`) and `OXPHOS` (`dz = -0.60` and `-1.28`) equally or more strongly. Skeletal muscle NMN (`GSE157988`, `n = 11` basal NMN vs `n = 12` placebo pairs, tissue-quarantined) shows no blood-comparable rescue (`dz = -0.22` vs `+0.22`).
3. **Zero-Refit `FRS 1.0` Generalizes to Whole-Blood MDD Primarily via Inflammatory/Stress Components (`104BvF`, `104BvU`):** The frozen score (`FRS 1.0 = M_MitoTransl - M_Inflammatory - M_GlucocorticoidStress`) achieves mean AUROC **0.664** in whole blood (`GSE98793` `0.619`, `p_emp = 0.010`; `GSE76826` `0.858`, `p_emp = 0.040`; `GSE19738` `0.514`) and **0.616** in PBMC (`GSE38206` `0.691`; `GSE39653` `0.540`). In remission (`104BvU`), peripheral inflammatory elevation (`GSE76826` `g = +1.72 -> +0.06`) and PBMC Core4 elevation (`GSE38206` `g = +1.03 -> +0.17`, paired `dz = -0.53`) behave as **state-associated** markers.
4. **Human Cortical Lifespan & Synaptic–Bioenergetic Coupling Are Robust, Not Sex-Driven (`104BvB`, `104BvH`, `104BvI`, `104BvM`, `104BvO`):** Across 269 human PFC donors (`GSE30272`, fetal to 78.2 yr), 8/8 mitochondrial–synaptic contrasts are FDR-coupled and 6/8 undergo significant developmental-to-adult shifts (`q_fisher < 0.05`). Among 8 ChrX neuroenergetic targets, 0/8 show FDR sex differences whereas 5/8 show FDR adult ageing trajectories. Cortical BA9 RNA-seq (`GSE68719`) correlates strongly with HPA Cerebral Cortex (`n = 16,693`, `rho = 0.858`).
5. **Strict Maca-Specific Epistemic Boundary (`104BvJ`, `104BvQ`, `104BvR`, `104BvV`):** Live ClinicalTrials.gov v2 identifies **11** *Lepidium meyenii* trials (including `NCT06243341`) and Europe PMC returns **344** fatigue/mood literature records, but **0** public human Maca transcriptomic datasets exist in NCBI GEO (`bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]`), and **0** direct Maca compounds are profiled in LINCS L1000 (`104BvQ`). Removing indirect pharmacological proxies (`104BvR`) leaves **2/9 (22.2%)** mechanistic links intact (human disease signatures and component-level macamide identity).

---

## 2. Track 0 — Governance & Public Dataset Audit (`104Bv0`)

- **Resources Verified:** 23/23 public resources returned **HTTP 200** (19 downloaded & SHA-256 verified, 1 metadata-only series matrix `GSE68719` supplemented with `GSE68719_mlpd_PCG_DESeq2_norm_counts.txt.gz`, 3 multi-GB directories audited at metadata/API level under disk cap: `GSE144136`, `GSE144239`, `GSE92742`/`GSE70138`).
- **Gene Coverage Matrix (12 Mapped Expression Cohorts):**

| Accession | Compartment | Platform / Format | Samples | Mapped Genes | Core4 Found | Key Genes (of 105) |
|---|---|---|---:|---:|---:|---:|
| `GSE19738` | `WHOLE_BLOOD` | `GPL6848` | 132 | 19,595 | 4/4 | 103 |
| `GSE46743` | `WHOLE_BLOOD` | `GPL6947` | 320 | 9,550 | 4/4 | 65 |
| `GSE157988` | `SKELETAL_MUSCLE` | RNA-seq XLSX (`log2(CPM+1)`) | 92 | 34,138 | 4/4 | 105 |
| `GSE275334` | `PBMC` | Targeted Immune Panel XLSX | 47 | 635 | **0/4** | 25 |
| `GSE38206` | `PBMC` | `GPL13607` | 36 | 34,949 | 4/4 | 101 |
| `GSE39653` | `PBMC` | `GPL10558` | 53 | 19,464 | 4/4 | 102 |
| `GSE98793` | `WHOLE_BLOOD` | `GPL570` | 192 | 21,753 | 4/4 | 104 |
| `GSE76826` | `WHOLE_BLOOD` | `GPL17077` | 32 | 32,080 | 4/4 | 102 |
| `GSE30272` | `CNS_BULK` | `GPL4611` | 269 | 17,140 | 4/4 | 99 |
| `GSE53987` | `CNS_BULK` | `GPL570` | 205 | 21,753 | 4/4 | 104 |
| `GSE54568` | `CNS_BULK` | `GPL570` | 30 | 21,753 | 4/4 | 104 |
| `GSE46480` | `PBMC` | `GPL570` | 196 | 21,753 | 4/4 | 104 |

- **Critical Preflight Catch:** `GSE275334` (14 ME/CFS, 15 Long COVID, 18 Controls) is a 635-gene targeted immune panel containing **0/4** core mitochondrial translation genes (`bot_MISS[INSUFFICIENT_GENE_COVERAGE]`), preventing invalid zero-imputation while preserving its inflammatory-panel signal.

---

## 3. Track-by-Track Empirical Findings (`104BvA`–`104BvX`)

### Track 1 — Genetics, ChrX/Sex Expression & Endocannabinoid Metabolomics
- **`104BvA` (Multi-Prior Colocalization & Bystander Audit):** Verified **1,210** eQTL Catalogue R8 datasets (119 brain, 318 blood). Across 9 primary targets (`SYN2`, `BCHE`, `ACHE`, `RELA`, `FAAH`, `BDNF`, `NTRK2`, `SIRT1`, `SIRT3`), live GTEx v8 + Ensembl 250 kb bystander density + GWAS Catalog REST classified 6/9 as `EQTL_ONLY_NO_GWAS_OVERLAP` and 3/9 as `INSUFFICIENT_VARIANT_COVERAGE`, with multi-signal SuSiE LD explicitly flagged (`bot_MISS[LD_REFERENCE_UNAVAILABLE]`).
- **`104BvB` (ChrX, Sex & Neuroenergetic Expression):** Across 269 human PFC donors (`GSE30272`: 177M, 91F; 161 adults) and 8 ChrX targets (`SYN1`, `MAOA`, `MAOB`, `HTR2C`, `NDUFA1`, `NDUFB11`, `TIMM8A`, `SLC25A5`), **0/8** show FDR-significant sex differences, whereas **5/8** show FDR-significant adult ageing trajectories (`q < 0.05`). GTEx v10 was restricted strictly to tissue-median reference expression.
- **`104BvC` (Endocannabinoid Genetics & CLSA Metabolomics):** Audited 7 endocannabinoid targets (`FAAH`, `MGLL`, `DAGLA`, `NAPEPLD`, `CNR1`, `CNR2`, `PPARA`) via GTEx v8 BA9 vs Liver eQTLs and GWAS Catalog; verified CLSA metabolomics FTP (`GCST90199621`, HTTP 200) while recording the 1,400-file bulk download cap as `bot_MISS[BULK_ARCHIVE_DEFERRED_DISK_CAP]`.

### Track 2 — Cross-Syndrome Fatigue, Paired Perturbations & Frozen `FRS 1.0`
- **`104BvD` (Cross-Syndrome Mitochondrial Translation Replication):**
  - Whole Blood Core4 meta-analysis (`k = 3`: `GSE19738`, `GSE98793`, `GSE76826`): `g = -0.054` (`95% CI [-0.298, +0.189]`, `p = 0.663`, `I² = 0%`).
  - Whole Blood MitoCarta 3.0 Translation (`155 genes`, `k = 3`): **`g = -0.248` (`95% CI [-0.492, -0.004]`, `p = 0.047`, `I² = 0%`)**.
  - PBMC Core4 meta-analysis (`k = 2`: `GSE38206` `g = +1.523`, `GSE39653` `g = -0.155`): `g = +0.625` (`p = 0.455`, `I² = 86.6%`).
- **`104BvE` (Paired Human Perturbations — Tissue-Quarantined):**

| Module | `GSE19738` Ex Vivo LPS Blood (`n = 65` pairs) | `GSE46743` Oral Dex Blood (`n = 160` pairs) | `GSE157988` NMN Muscle (`n = 11` pairs) | `GSE157988` Placebo Muscle (`n = 12` pairs) |
|---|---:|---:|---:|---:|
| `Core4_MitoTransl` | `-0.65` | `-1.23` | `-0.22` | `+0.22` |
| `OXPHOS` | `-0.60` | `-1.28` | `-0.54` | `+0.07` |
| `CytosolicRibosome_NegCtrl` | `-0.76` | `-1.39` | `-0.65` | `-0.25` |
| `Inflammatory` | `+3.03` | `+0.80` | `-0.09` | `+0.31` |
| `GlucocorticoidStress` | `-0.87` | `+3.20` | `-0.34` | `-0.26` |
| `NAD_Biosynthesis` | `-0.83` | `+0.58` | `-0.14` | `+0.57` |

- **`104BvF` (Frozen `FRS 1.0` Zero-Refit External Validation):** Whole blood mean AUROC **0.664** (`GSE76826` `0.858`, `p_emp = 0.040`; `GSE98793` `0.619`, `p_emp = 0.010`; `GSE19738` `0.514`, `p_emp = 0.327`); PBMC mean AUROC **0.616** (`GSE38206` `0.691`; `GSE39653` `0.540`). All 5 cohorts evaluate secondary MDD diagnosis classification (`bot_MISS[FATIGUE_PHENOTYPE_UNAVAILABLE]`).

### Track 3 — Human Brain Architecture, RNA–Protein & Lifespan Coupling
- **`104BvG` (Corticolimbic MDD Decomposition):** Across 32 donor-level tests in `GSE53987` (PFC BA46, Hippocampus, Associative Striatum) and `GSE54568` (dlPFC BA9), 2 reached nominal `p < 0.05` and **1 reached BH-FDR `q < 0.05`**. `GSE144136` (17 male MDD suicide vs 17 male controls; 78,886 nuclei) was verified HTTP 200 with male-suicide confounding explicitly flagged.
- **`104BvH` (Cortical RNA–Protein & Complex I–V Stoichiometry):** `GSE68719` BA9 control RNA-seq correlates with HPA Cerebral Cortex across **16,693 genes** (`rho = 0.858`, `95% CI [0.854, 0.862]`; 1,089 MitoCarta genes `rho = 0.764` vs 15,604 non-mito `rho = 0.864`). Complex I–V subunit transcriptional coherence was quantified separately in controls and PD; binary `.RData` MS proteomics was recorded as `bot_MISS[NO_MATCHED_PROTEOMICS]`.
- **`104BvI` (Lifespan Cortical Coupling in `GSE30272`):** Across 269 donors (108 developmental `<18 yr` vs 161 adult `>=18 yr`), **8/8** mitochondrial–synaptic contrasts are FDR-coupled (`q < 0.05`) and **6/8** show FDR-significant developmental-to-adult Fisher-z shifts (`q_fisher < 0.05`). BrainSpan archive `267666525` was verified as returning an HTML/error document (`bot_MISS[HTML_ERROR_DOCUMENT]`).

### Track 4 — Pharmacology, High-Altitude Conservation & Clinical/FAERS Audit
- **`104BvJ` (Maca Compound Identity & Pharmacology):** 11/11 compounds resolved in PubChem, 10/11 in ChEMBL, with RCSB PDB `4EY7` (2.35 Å human AChE) and AlphaFold `Q92777` verified HTTP 200. Human single-protein ChEMBL bioactivity counts confirmed extensive target coverage (`ACHE` 8,259; `NR3C1` 6,155; `BCHE` 4,618; `PPARA` 4,257; `FAAH` 2,881; `SIRT1` 928), while direct macamide/macaene human bioactivity remains sparse and strictly separated from pharmacological proxies.
- **`104BvK` (High-Altitude PBMC & Evolutionary Conservation):** In `GSE46480` (`n = 98` paired donors, Base camp vs Altitude, retaining metadata labels without unverified altitude claims), acute altitude elevates hypoxia (`Hypoxia_Response`) and mitochondrial proteostasis in PBMC—diverging sharply from `GSE19738` LPS blood suppression. AnAge Build 15 (`4,645` species; `1,029` mammals, median max longevity `17.0 yr`, human `122.5 yr`) and Ensembl orthology confirmed deep vertebrate conservation across Core4 and `SIRT1/3`/`ACHE`/`FAAH`.
- **`104BvL` (ClinicalTrials.gov v2 & Live OpenFDA FAERS True-PS):**
  - **ClinicalTrials.gov v2:** **3,681** fatigue trials (7.0% sample with posted results) and **3,902** MDD trials (13.0% sample with posted results).
  - **OpenFDA FAERS True-PS (`N = 21,053,772` background reports, `drugcharacterization:1`):** 7/18 drug–AE pairs showed `IC025 > 0` (`BUPROPION`: Fatigue `ROR = 1.76`, `IC025 = +0.70`, Suicidal Ideation `ROR = 5.43`, `IC025 = +2.22`; `FLUOXETINE`: Fatigue `ROR = 1.42`, Suicidal Ideation `ROR = 6.69`; `SERTRALINE`: Fatigue `ROR = 1.50`, Suicidal Ideation `ROR = 5.58`, Hepatotoxicity `ROR = 1.91`, `IC025 = +0.64`), while `RILUZOLE`, `MIFEPRISTONE`, and `GALANTAMINE` had `IC025 < 0` across all 3 terms. Disproportionality signals are reporting ratios, not clinical incidence or comparative safety.

### Track 5 — CGR-Inspired Mechanistic Studies (`104BvM`–`104BvS`)
- **`104BvM` (Cholinergic–Glutamatergic–Mitochondrial Convergence):** 15/30 cross-cohort cortical tests (`GSE30272`, `GSE53987`, `GSE54568`) reached BH-FDR `q < 0.05`, with `VesicleOrg` (`SYN1`/`SYN2`/`SYP`) showing the strongest reproducible positive coupling to `Core4_MitoTransl` (`rho = +0.64` in `GSE30272`, `+0.70` in `GSE53987`, `+0.26` in `GSE54568`).
- **`104BvN` (Spatial Corticolimbic Architecture):** SpatialLIBD and `GSE144239` verified HTTP 200; raw Visium spot matrices deferred under disk cap (`bot_MISS[BULK_ARCHIVE_DEFERRED_DISK_CAP]`), complemented by bulk cortical laminar-marker coupling across `GSE30272` and `GSE53987`.
- **`104BvO` (OPC, Myelin & Redox Resilience):** 12/18 donor-level tests reached BH-FDR `q < 0.05`; `Antioxidant_Redox` (`SOD2`/`GPX4`/`NQO1`/`GCLC`) correlated positively with bioenergetics across all three brain cohorts (`rho = +0.56` in `GSE30272`, `+0.93` in `GSE53987`, `+0.49` in `GSE54568`).
- **`104BvP` (NAD, OXPHOS & Mitochondrial Maintenance Specificity):** Zero gene overlap verified across all **9 modules** (`overlap = 0`). Across 4 blood cohorts (`GSE98793`, `GSE19738`, `GSE39653`, `GSE76826`), 31/36 module–cohort tests were `NO_DETECTABLE_ASSOCIATION`, 3 were `OXPHOS_INDEPENDENT_ASSOCIATION`, and 2 were `UNADJUSTED_ONLY`, demonstrating that baseline blood MDD signals are modest after OXPHOS adjustment.
- **`104BvQ` & `104BvR` (LINCS L1000 & Pharmacological Proxy Robustness):** LINCS Phase I/II (`GSE92742`/`GSE70138`) and SigCom LINCS verified HTTP 200 with **0** direct Maca compounds profiled (`bot_MISS[DIRECT_COMPOUND_NOT_PROFILED]`). Removing indirect proxies in `104BvR` retains only **2/9 (22.2%)** links.
- **`104BvS` (Cross-Disorder Psychiatric Specificity):** Across 30 tests in `GSE53987` PFC (MDD, BD, SCZ) and `GSE39653` PBMC (MDD, BD), 5 reached nominal `p < 0.05` and **0 reached BH-FDR `q < 0.05`**, arguing against narrow single-disorder specificity.

### Track 6 — Confounding, Remission, Direct Maca Evidence, Falsification & Atlas (`104BvT`–`104BvX`)
- **`104BvT` (Metabolic Confounding):** Adjusted `GSE46743` baseline whole blood (`n = 160` males) using **measured donor BMI + age**, and `GSE98793` (`n = 192`) using a transcriptional metabolic-adiposity proxy (recording absent clinical BMI/lipids as `bot_MISS`).
- **`104BvU` (Acute Depression vs Remission):** `GSE38206` paired PBMC (`n = 9` MDE, `n = 9` controls) classified `Core4_MitoTransl` and `OXPHOS` as `State_associated` (attenuating at 8 weeks); `GSE76826` blood classified `Inflammatory` as `State_associated` (`g = +1.72 -> +0.06`).
- **`104BvV` (Direct Human Maca Intervention Evidence):** Live ClinicalTrials.gov v2 returned **11** *Lepidium meyenii* trials (including `NCT06243341`), Europe PMC returned **344** fatigue/mood literature records, and NCBI GEO returned **0** human Maca transcriptomic datasets (`bot_MISS[DIRECT_HUMAN_MACA_TRANSCRIPTOMICS_NOT_IDENTIFIED]`).
- **`104BvW` (Falsification & Negative Controls):** Across `GSE98793`, `GSE39653`, and `GSE19738`, 0/3 cohorts survived 1,000 expression-matched random 4-gene nulls for the isolated 4-gene core (`p_emp = 0.941`, `0.638`, `0.483`), reinforcing that broader MitoCarta translation and inflammatory/stress axes carry the reproducible signal.
- **`104BvX` (Integrated 26-Target Evidence Atlas):** All 26 targets graded separately on methodological rigor (`M1_Rigorous_Public_Audit`) and biological evidence strength: **Grade A (2):** `TNF`, `TLR2`; **Grade B (8):** `MRPS27`, `MRPL15`, `SIRT1`, `PPARGC1A`, `BDNF`, `GLUL`, `NR3C1`, `RELA`; **Grade C (12):** `MRPL34`, `LARS2`, `SIRT3`, `NAMPT`, `NTRK2`, `SYN1`, `SYN2`, `SLC1A2`, `SLC17A7`, `NOS1AP`, `CREB1`, `DLG4`; **Grade D (4):** `ACHE`, `BCHE`, `FAAH`, `MGLL`.

---

## 4. Packaged Deliverables & Verification Summary

- **Archive:** `Study_104B_v2_Upgraded_Scripts_and_Results.zip` containing all 25 study modules (`scripts/suite_104b/` + `scripts/104B_run_suite.py`), unified Colab notebook (`Programme_104B_25Studies.ipynb`), all 94 SHA-256-verified result files (`results/`), `104B_BOT_MISS_LEDGER.csv`, `104B_EVIDENCE_ATLAS.csv`, `SHA256_MANIFEST_104B.json`, 6 300-DPI publication figures (`figures/`), dual-mode `pytest` suite (`tests/test_suite_104b.py`), and this master summary.
- **Dual-Mode Test Suite:** `python3 -m pytest` (9/9 PASS) and `python3 -O -m pytest` (9/9 PASS); `104B_run_suite.py --mode verify` (94/94 SHA-256 OK, 0 mismatches).
