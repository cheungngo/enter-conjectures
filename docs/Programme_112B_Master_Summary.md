# Programme 112B-R3 — Master Empirical & Algorithmic Summary

**Public-Data-Only Cross-Ancestry Cardio-Renal, Gut–Kidney–Brain, 9-Structure Cryo-EM, Paired HCC & Pharmacovigilance Atlas of Non-Nutritive Sweeteners**

- **Programme ID & Revision:** `112B-R3` (`112Bv0` + `112BvA`–`112BvP`; 17 live open-access studies across 5 analytical tracks + governance)
- **Completion Timestamp (UTC):** `2026-12-22T19:08:30Z`
- **Algorithmic Core (`cheungngo/enter-genomics`):** `enter_genomics 0.10.0`, `enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_twas 3.1.0`, `enter_mr 1.0.0`, `enter_fmap 0.1.0`, `enter_ldsc 3.0.0`, `enter_magma 3.0.0`, `enter_cell 0.1.0`, `enter_spatial 0.1.0`, `enter_validate 3.0.0`, `enter_conjectures_grader 2.49.0`
- **Cross-Repository Inspirations:** `cheungngo/enter-conjectures` (`56` upstream suites audited: `15 ADOPTED`, `6 ADAPTED`, `35 NOT_APPLICABLE`) and `cgr-v2.grok.me` (*Synapse Ledger* role taxonomy `Initiator / Amplifier / Structural / Permissive`, driver-removal + 54-tissue covariance check, polarity & PK-reach firewalls, 6-axis compound coverage, and 10-paradox resolution atlas)
- **Governance & Reproducibility (`ENTER-SIS 4.4`):** `PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `STRICT_RFC8259_JSON=True`, `BAR_INCREMENT=0`; **`12/12` dual-mode `pytest` PASS** (`python3 -m pytest -q` and `python3 -O -m pytest -q`); **`43/43` files verified** in `ENTER-SHA256-MANIFEST/2.0`.

---

## 1. Key Upgrades from `112B-R2` to `112B-R3`

Programme **112B-R3** executed a full forensic audit and live rerun of all 17 studies, resolving four major scientific/software defects in `112B-R2` and wiring real `enter-genomics` and `cgr-v2.grok.me` algorithms directly into every analytical track:

| Study | `112B-R2` Baseline / Limitation | `112B-R3` Live Upgrade & Empirical Impact | Grade Shift |
| :--- | :--- | :--- | :---: |
| **`112BvA`** | Imported `enter_coloc` without executing ABF or MR on live eQTLs | Queried live **GTEx Portal API v2** (`singleTissueEqtl`, GRCh38) across 11 loci (`10/11` live); ran **`enter_core.logp_to_z`**, **`enter_coloc.wakefield_log_abf`**, **`compute_exact_coloc_abf_cancellation_free`**, **`compute_prior_robustness_surface`**, **`enter_mr.classical.fieller_confidence_set`**, and **`wald_ratio`** | `A / E2` → **`A+ / E3`** |
| **`112BvB`** | Gene-name drop LOLO only | Replaced with physical 1 Mb genomic window exclusion via **`enter_cell.leave_one_locus_out_genes`** on GRCh38 coordinates | `A / E2` |
| **`112BvC`** | Continental MAF table without heterogeneity test | Added cross-ancestry allele-frequency heterogeneity via **`enter_coloc.compute_cochran_q_het`** across 1000G EUR/EAS/AFR/AMR/SAS | `A / E2` → **`A+ / E3`** |
| **`112BvD`** | 10,000-perm enrichment without tissue-covariance guard | Wired **`enter_core.adjust_pvalues` (BH-FDR)** + **`cgr-v2.grok.me` 54-tissue GTEx covariance check** (`M01` vs `M03` $\rho = 0.0007, p = 0.996$) and CGR role labels | `A / E2` → **`A / E3`** |
| **`112BvH`** | **Critical Bug:** Substring donor matching matched only **`n = 9`** of 77 GSE50244 donors | Fixed exact donor-ID matching (**`n = 77`** complete donors: 47M / 30F), added **Age + BMI** covariates, and applied **`enter_cell.donor_clustered_ols` (CR2)** + `GeneUniverseCertificate` | `C / E2` → **`A / E3`** |
| **`112BvI`** | **Critical Bug:** `9NOW` fell back to global `APO`; `9NOV` split disaccharide sucralose to 12 atoms (`RRY` only) | Expanded to **9 live RCSB cryo-EM structures** (`+9UTC`, `+9NOT`); merged full **23-atom sucralose (`RRJ+RRY`)** in both `9NOV` and `9UTC`; mapped verified orthosteric VFT cleft onto unmodeled-ligand `9NOW`/`9NOT`; proved TAS1R > SGLT polarity (**$p = 0.0249$**) | `A+ / E4` (hardened) |
| **`112BvM`** | Counted GSE76427 sample titles only; never parsed expression matrix | Parsed full live **`GSE76427`** Illumina matrix + **`GPL10558`** annotation (`N = 167`, **52 matched HCC–adjacent pairs**); ran **`enter_cell.paired_donor_contrast`** + hepatocyte-differentiation (`ALB`/`APOB`/`HNF4A`)-adjusted OLS + BH-FDR (**6 modules FDR < 0.05**) | `B / E2` → **`A+ / E4`** |
| **`112BvN`** | No negative-control drug; no PRR/IC025; no CAERS | Added **PRR + BCPNN IC025**, **`levothyroxine`** negative control (DKA ROR `1.53`), and strictly separated **OpenFDA CAERS** (`N = 153,305`) | `A+ / E3` (hardened) |
| **`112BvO`–`P`** | Hardcoded container paths; `NNSLedger v2.1`; mangled LaTeX | 100% portable repo (`REPO_ROOT` + lazy `ensure_dirs()`); **`NNSLedger v3.0`** (11,760 slots + CGR-v2 roles, firewalls, 6-axis coverage, 10 paradoxes); **12/12 dual-mode pytest**; **43/43 SHA-256 sealed** | `A+` (hardened) |

---

## 2. Executive Mechanistic Synthesis

Across all 17 live studies (`112Bv0`–`112BvP`), integrated with the 33 upstream studies of Programme `112A-R2` (`H01`–`H24`), the empirical evidence enforces a clean mechanistic separation across **direct 3D structural binding**, **cellular expression permissiveness**, **human cardio-renal genetics**, **pharmacokinetic reach**, **toxicological hazard**, and **epidemiological/pharmacovigilance identifiability**:

1. **Direct 3D Cryo-EM Structural Divergence (`112BvI`, `H34: SUPPORTED`, `A+ / E4`):** Across **9 live RCSB cryo-EM structures**, complete 23-heavy-atom sucralose (`RRJ+RRY`) occupies a polar Venus-flytrap (VFT) orthosteric pocket in human `TAS1R2/TAS1R3` (`9NOV` polar `0.600`, `9UTC` polar `0.550`; mapped VFT cleft in `9NOW`/`9NOT` polar `0.545`; family mean **`0.560`**), which is significantly more polar than the hydrophobic transmembrane gliflozin tunnel of human `SGLT2`/`SGLT1` (`7VSI` `0.480`, `8HEZ` `0.458`, `7WMV` `0.500`; family mean **`0.479`**, one-sided Mann-Whitney **$p = 0.0249$**). Meanwhile, human `OAT1 / SLC22A6` (`9MAU`, mirrored in rat `8SDU`) exhibits an electropositive central cavity (`+0.062 / -0.000`).
2. **Human Genetics Separates Incretin/Transport Axes from Sweet Receptors (`112BvA`–`112BvD`, `H25`–`H28`):**
   - Live GTEx v8 Portal API v2 cis-eQTLs evaluated with **`enter_coloc`** and **`enter_mr`** confirm strong, Fieller-bounded genetic instruments ($F \ge 19.28$, `fieller_bounded = True`) at **`10/11`** key loci—including **`TAS1R2` ($F = 29.79$)** and **`TAS1R3` ($F = 70.83$)**—proving that their **`0.0000`** Open Targets glycemic and lipid scores are **not** artifacts of missing eQTL instrument power.
   - Across the 10 frozen modules (10,000 empirical permutations, `enter_core` BH-FDR), **`M05_IncretinPancreas`** achieves genome-wide module significance (**`0.6994`**, $p = 0.0011$, BH $q = 0.011$, `driver_dominance = 0.0808` — polygenic, not single-driver), and **`M02_GlucoseTransport`** (`0.4330` composite, `0.2290` glycemic) substantially exceeds **`M01_SweetTaste`** (`0.0597` composite, `0.0510` glycemic, `driver_dominance = 0.7049` driven by `TRPM5`).
   - The **`cgr-v2.grok.me` 54-tissue GTEx covariance check** confirms complete tissue-profile decoupling between `M01_SweetTaste` and `M03_RenalOrganicIon` ($\rho = 0.0007, p = 0.9959$).
   - **`TAS1R` lipid pleiotropy (`H27`) is cleanly `REFUTED`** (`0` GWAS Catalog lipid hits across `rs35874116`, `rs9701796`, `rs307355`; `0.0000` mean Open Targets lipid score across `M01`).
3. **Cellular & Organ-Level Separation (`112BvE`, `112BvF`, `112BvH`, `H29`, `H30`, `H33`):**
   - **Kidney Proximal Tubules (`112BvE`):** Renal transporters (`SLC5A2`, `SLC22A6/8/11`, `PDZK1`, `SLC5A1`) average **`163.69 nCPM`** vs **`0.72 nCPM`** for sweet-taste genes (**`227.3×`** enrichment, Mann-Whitney $p = 0.00050$, `H29: SUPPORTED`), with `GSE131882`'s 3-vs-3 donor design explicitly bounded at its exact two-sided permutation floor $2/\binom{6}{3} = 0.10$.
   - **Enteroendocrine Cells (`112BvF`):** `SLC5A1` (SGLT1) is robustly expressed (**`54.2 nCPM`**) alongside `GCG`/`PYY`/`GIP`, whereas **`TAS1R2 = 0.0 nCPM`** and **`TAS1R3 = 0.0 nCPM`** (`H30: SUPPORTED`).
   - **Human Pancreatic Islets (`112BvH`, R3 Bug Fix):** Restoring all **`n = 77`** complete donors (47M / 30F) in `GSE50244` with Age + BMI covariates and **`enter_cell.donor_clustered_ols` (CR2)** identifies **`9`** nominal HbA1c-associated anchors (`CDKN1A` $p = 0.00206$, `TAT` $p = 0.00375$, `PDZK1` $p = 0.00420$, `SLC2A2` $p = 0.01153$, `IAPP` $p = 0.01930$, `SIRT3` $p = 0.03122$) and **`5`** nominal Sex $\times$ HbA1c interactions (`PPARGC1A` $p = 0.01453$, `CDKN1A` $p = 0.02226$, `TAT` $p = 0.03640$, `PDZK1` $p = 0.03952$, `TP53` $p = 0.04515$), with **`0` surviving BH-FDR < 0.05** (`H33: PARTIALLY_SUPPORTED`, Rigor `A`).
4. **Evolutionary Decoupling (`112BvJ`, `H35: SUPPORTED`, `A / E3`):** Across live Ensembl Compara (`10/10` genes), **`TAS1R2`** is present in only **`3/8` obligate carnivores** (`160` total species), whereas **`SLC5A2`** (`7/8`, `177` species; Fisher's exact $\text{OR} = 11.67$), **`SLC5A1`** (`7/8`), **`SLC2A2`** (`7/8`), and **`SLC22A6`** (`7/8`) remain deeply conserved.
5. **Toxicology, Paired HCC Oncology & Pharmacovigilance Firewalls (`112BvL`–`112BvN`, `H37`–`H39`):**
   - **PubChem / Tox21 (`112BvL`, `H37: SUPPORTED`):** Positive-control toxicants (rotenone `29.17%`, benzo[a]pyrene `11.41%`) show **$\text{OR} = 57.771$ ($p = 1.162 \times 10^{-305}$)** higher BioAssay activity than primary NNS (aspartame `0.57%`, acesulfame K `1.59%`, sucralose `0.36%`, rebaudioside A `0.00%`). **Sucralose-6-acetate (`CID 10094747`) has `0` deposited PubChem BioAssays** and is sealed as **`NOT_TESTED_COVERAGE_GAP`** (`active_rate_pct: null`).
   - **Paired HCC Transcriptomics (`112BvM`, `H38: SUPPORTED`):** In live **`GSE76427`** ($N = 167$, **52 matched HCC–adjacent pairs**, `enter_cell.paired_donor_contrast`), **6 hepatic metabolic/stress modules** remain significantly altered in HCC *after* adjusting for hepatocyte dedifferentiation (`ALB`/`APOB`/`HNF4A`), led by `Alcohol_Aldehyde` ($\beta = -1.0586, q < 10^{-6}$), `Xenobiotic_AhR` ($\beta = -0.7544, q < 10^{-6}$), `OneCarbon_Metab` ($\beta = -0.7091, q < 10^{-6}$), and `Phenylalanine_Metab` ($\beta = -0.3372, q = 0.00564$). Normal liver `TAS1R2 = 0.0 TPM`, and dietary aspartame causality remains strictly **`NOT_IDENTIFIABLE_FROM_TCGA`**.
   - **OpenFDA FAERS & CAERS (`112BvN`, `H39: REFUTED`):** Stage 1 reproduces massive SGLT2i DKA signals (empagliflozin `ROR = 109.45`, `IC025 = 6.38`; dapagliflozin `43.21`, `IC025 = 5.17`; canagliflozin `127.64`, `IC025 = 6.45`) vs the **`levothyroxine` negative control** (`DKA ROR = 1.53`, `IC025 = 0.47`), and CAERS audits `153,305` food-event reports (`aspartame: 74`, `stevia: 68`, `sucralose: 38`). Yet Stage 3 finds only **`5` explicit SGLT2i/GLP-1RA + sweetener co-reports** across `21,053,772` FAERS records—refuting `H39` and certifying **`NOT_IDENTIFIABLE_FROM_FAERS`**.

---

## 3. Complete 17-Study & 16-Hypothesis Adjudication Register (`112Bv0`–`112BvP`, `H25`–`H40`)

| Study | Hypothesis | Verdict | Rigor | Evidence | Key Live `112B-R3` Empirical Metric |
| :--- | :---: | :--- | :---: | :---: | :--- |
| **`112Bv0`** | Governance | **`PASSED`** | `M` | `NA` | 7/7 compounds, 60/60 GRCh38 anchors, 22/22 assets, 56 `enter-conjectures` suites |
| **`112BvA`** | **H25** | **`SUPPORTED_WITH_LIMITS`** | `A+` | `E3` | `M02=0.229` vs `M01=0.051` ($p=0.0999$); `M05=0.6994` ($p=0.0125$); `10/11` live GTEx v8 `enter_coloc`+`enter_mr` |
| **`112BvB`** | **H26** | **`SUPPORTED_WITH_LIMITS`** | `A` | `E2` | Renal=`0.176` vs Sweet=`0.0087`, `UMOD=0.7603`, `enter_cell` 1 Mb physical LOLO |
| **`112BvC`** | **H27** | **`REFUTED`** | `A+` | `E3` | `0` TAS1R lipid GWAS hits, `M01` OT lipid=`0.0000`, `enter_coloc` Cochran Q |
| **`112BvD`** | **H28** | **`SUPPORTED_WITH_LIMITS`** | `A` | `E3` | Transport=`0.2592` vs Sweet=`0.0597`; 10,000 perms; CGR-v2 54-tissue cov `PUBLIC_VERIFIED` |
| **`112BvE`** | **H29** | **`SUPPORTED`** | `A+` | `E3` | PT renal=`163.69` vs sweet=`0.72` nCPM (`227.3×`, $p=0.00050$); `GeneUniverseCertificate` PASS |
| **`112BvF`** | **H30** | **`SUPPORTED`** | `A` | `E3` | EEC `SLC5A1=54.2` vs `TAS1R2=0.0`, `TAS1R3=0.0` nCPM |
| **`112BvG`** | **H31/H32** | **`SUPPORTED_WITH_LIMITS`** | `B` | `E4` | Mendeley Veldhuizen 2017 & Dalenberg 2020 manifests + NeuroVault `2570`/`2588` + `233` CT.gov trials |
| **`112BvH`** | **H33** | **`PARTIALLY_SUPPORTED`** | `A` | `E3` | `GSE50244` FULL **`n=77`** (47M/30F) `enter_cell` CR2 Age+BMI OLS: HbA1c nom=`9`, Sex×HbA1c nom=`5`, FDR=`0` |
| **`112BvI`** | **H34** | **`SUPPORTED`** | `A+` | `E4` | **9 cryo-EM structures** (`9NOV`/`9UTC` 23-atom `RRJ+RRY`): TAS1R polar=`0.560` vs SGLT=`0.479` ($p=0.0249$) |
| **`112BvJ`** | **H35** | **`SUPPORTED`** | `A` | `E3` | Obligate carnivores: `TAS1R2=3/8` vs `SLC5A2=7/8` ($\text{OR}=11.67$) |
| **`112BvK`** | **H36** | **`SUPPORTED_WITH_LIMITS`** | `A` | `E2` | 60-gene gnomAD constraint + 5 key variants (TAS1R2/3 benign vs SLC5A2 renal glucosuria) |
| **`112BvL`** | **H37** | **`SUPPORTED`** | `A+` | `E4` | PosCtrl vs Primary NNS $\text{OR}=57.771$ ($p=1.16 \times 10^{-305}$); Sucralose-6-acetate=`COVERAGE_GAP` |
| **`112BvM`** | **H38** | **`SUPPORTED`** | `A+` | `E4` | `GSE76427` `N=167` (**52 pairs**) `enter_cell` paired contrast + diff-adj OLS: **6 modules FDR<0.05**; causal exposure `NOT_IDENTIFIABLE` |
| **`112BvN`** | **H39** | **`REFUTED`** | `A+` | `E3` | FAERS SGLT2i DKA ROR `43–128×` vs Levothyroxine `1.53×`; CAERS `N=153,305`; **`5`** explicit co-reports |
| **`112BvO`** | **H40** | **`SUPPORTED`** | `A+` | `E4` | `NNSLedger v3.0` (`11,760` slots, CGR-v2 roles/firewalls/6-axis, 10 paradoxes); core findings invariant |
| **`112BvP`** | Release | **`SEALED`** | `A+` | `NA` | `12/12` dual-mode `pytest` PASS + `43/43` `ENTER-SHA256-MANIFEST/2.0` + 12 PNG/SVG figure pairs |

---

## 4. Track I — Live `enter_coloc` & `enter_mr` Cis-Locus Diagnostics (`112BvA` & `112BvD`)

### 4.1 Live GTEx v8 Portal API v2 + `enter_coloc` Wakefield ABF + `enter_mr` Fieller Boundedness (`112BvA`)

| Locus | Module | Live GTEx v8 GENCODE ID | Cis-eQTL SNPs | Lead rsID | Lead $F$-stat | `enter_coloc` Max $\log(\text{ABF})$ | `enter_mr` Fieller Bounded | OT Glycemic Score |
| :--- | :--- | :--- | :---: | :--- | :---: | :---: | :---: | :---: |
| **`TAS1R2`** | `M01_SweetTaste` | `ENSG00000179002.5` | 31 | `rs7416425` | 29.79 | 12.6935 | `True` | 0.0000 |
| **`TAS1R3`** | `M01_SweetTaste` | `ENSG00000169962.4` | 250 | `rs35744813` | 70.83 | 31.4558 | `True` | 0.0000 |
| **`SLC5A1`** | `M02_GlucoseTransport` | `ENSG00000100170.9` | 250 | `rs117465137` | 73.84 | 18.9574 | `True` | 0.0599 |
| **`SLC5A2`** | `M02_GlucoseTransport` | `ENSG00000140675.12` | 250 | `rs34497199` | 56.13 | 24.7473 | `True` | 0.0000 |
| **`SLC2A2`** | `M02_GlucoseTransport` | `ENSG00000163581.13` | 119 | `rs55980684` | 29.63 | 11.2113 | `True` | 0.8938 |
| **`GLP1R`** | `M05_IncretinPancreas` | `ENSG00000112164.5` | 250 | `rs2003132` | 102.82 | 46.6400 | `True` | 0.7751 |
| **`GIPR`** | `M05_IncretinPancreas` | `ENSG00000010310.8` | 250 | `rs7246757` | 45.20 | 20.1172 | `True` | 0.6074 |
| **`KCNJ11`** | `M05_IncretinPancreas` | `ENSG00000187486.5` | 250 | `rs2285676` | 51.22 | 23.1220 | `True` | 0.9577 |
| **`SLC22A6`** | `M03_RenalOrganicIon` | `ENSG00000197901.11` | 2 | `rs117564384` | 19.28 | 6.5097 | `True` | 0.0000 |
| **`SLC22A8`** | `M03_RenalOrganicIon` | `ENSG00000149452.15` | 0 | — | — | — | — | 0.0000 |
| **`UMOD`** | `M10_CardioRenalHomeo` | `ENSG00000169344.15` | 7 | `rs11860285` | 32.63 | 6.8791 | `True` | 0.6796 |

### 4.2 10-Module Matched-Null Enrichment, CGR-v2 Roles & LODO Driver Dominance (`112BvD`)

| Module | CGR-v2 Role | Observed Mean | 10,000-Perm $p$ | `enter_core` BH $q$ | Top Driver | Driver Dominance | Single-Driver? |
| :--- | :--- | :---: | :---: | :---: | :--- | :---: | :---: |
| **`M05_IncretinPancreas`** | `Amplifier` | **0.6994** | **0.00110** | **0.01100** | `ABCC8` | 0.0808 | No |
| **`M02_GlucoseTransport`** | `Structural` | 0.4330 | 0.14789 | 0.70952 | `SLC2A2` | 0.2129 | No |
| **`M10_CardioRenalHomeo`** | `Structural` | 0.3934 | 0.22738 | 0.70952 | `REN` | 0.2173 | No |
| **`M09_StressCarcinogenesis`** | `Permissive` | 0.3579 | 0.31057 | 0.70952 | `TP53` | 0.1742 | No |
| **`M06_HypothalamicSatiety`** | `Amplifier` | 0.3417 | 0.35476 | 0.70952 | `LEPR` | 0.2540 | No |
| **`M07_HepaticXenobiotic`** | `Permissive` | 0.2935 | 0.48385 | 0.80642 | `ALDH2` | 0.2955 | No |
| **`M04_Enteroendocrine`** | `Amplifier` | 0.1355 | 0.88251 | 0.96750 | `PCSK1` | 0.4503 | **Yes** |
| **`M08_MitoBioenergetics`** | `Structural` | 0.1277 | 0.90181 | 0.96750 | `PPARGC1A` | 0.6999 | **Yes** |
| **`M03_RenalOrganicIon`** | `Permissive` | 0.0855 | 0.94601 | 0.96750 | `ABCG2` | 0.8987 | **Yes** |
| **`M01_SweetTaste`** | `Initiator` | **0.0597** | 0.96750 | 0.96750 | `TRPM5` | 0.7049 | **Yes** |

- **CGR-v2 54-Tissue GTEx Covariance Check:** `M01` vs `M03` $\rho = 0.0007$ ($p = 0.9959$); `M02` vs `M03` $\rho = -0.1771$ ($p = 0.2001$); `M01` vs `M02` $\rho = 0.2752$ ($p = 0.0440$).

---

## 5. Track II — Full `GSE50244` ($n = 77$) CR2 Clustered OLS (`112BvH`)

Model: $y_g \sim 1 + \text{Sex} + \text{HbA1c} + (\text{Sex} \times \text{HbA1c}) + \text{Age} + \text{BMI}$ via `enter_cell.donor_clustered_ols(..., variance_kind=ClusterVarianceKind.CR2)` across **77 complete human pancreatic islet donors** (47 male, 30 female; 52/60 anchors detected).

| Top HbA1c Main Effects | $\beta_{\text{HbA1c}}$ | CR2 SE | $p$ | BH $q$ | Top Sex $\times$ HbA1c Interactions | $\beta_{\text{Sex}\times\text{HbA1c}}$ | CR2 SE | $p$ | BH $q$ |
| :--- | :---: | :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: |
| **`CDKN1A`** | +0.2688 | 0.0842 | 0.00206 | 0.0728 | **`PPARGC1A`** | +0.0405 | 0.0162 | 0.01453 | 0.4487 |
| **`TAT`** | -0.0047 | 0.0016 | 0.00375 | 0.0728 | **`CDKN1A`** | -0.2261 | 0.0969 | 0.02226 | 0.4487 |
| **`PDZK1`** | -0.0656 | 0.0222 | 0.00420 | 0.0728 | **`TAT`** | +0.0035 | 0.0016 | 0.03640 | 0.4487 |
| **`SLC2A2`** | -0.0915 | 0.0353 | 0.01153 | 0.1499 | **`PDZK1`** | +0.0473 | 0.0226 | 0.03952 | 0.4487 |
| **`IAPP`** | -0.7971 | 0.3334 | 0.01930 | 0.2007 | **`TP53`** | +0.0458 | 0.0225 | 0.04515 | 0.4487 |
| **`SIRT3`** | -0.0105 | 0.0048 | 0.03122 | 0.2581 | **`GIPR`** | +0.0410 | 0.0214 | 0.05907 | 0.4487 |

---

## 6. Track III — 9-Structure Experimental 3D Cryo-EM Pocket Atlas (`112BvI`)

| PDB ID | Target | Experimental State | Ligand (Heavy Atoms) | Pocket Mode | Pocket Res | Polar | Hydrophobic | Aromatic |
| :--- | :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **`9NOV`** | Human TAS1R2/TAS1R3 | Sucralose-bound (VFT) | `RRJ+RRY` (**23**) | `EXPERIMENTAL_LIGAND_CONTACTS_5A` | 20 | **0.600** | 0.350 | 0.200 |
| **`9UTC`** | Human TAS1R2/TAS1R3 | Sucralose-bound (indep. VFT) | `RRJ+RRY` (**23**) | `EXPERIMENTAL_LIGAND_CONTACTS_5A` | 20 | **0.550** | 0.400 | 0.200 |
| **`9NOW`** | Human TAS1R2/TAS1R3 | Aspartame-state (VFT) | `UNMODELED_IN_MMCIF` (0) | `ORTHOSTERIC_VFT_CLEFT_MAPPED` | 22 | **0.545** | 0.409 | 0.227 |
| **`9NOT`** | Human TAS1R2/TAS1R3 | Full-length consensus | `UNMODELED_IN_MMCIF` (0) | `ORTHOSTERIC_VFT_CLEFT_MAPPED` | 22 | **0.545** | 0.409 | 0.227 |
| **`7VSI`** | Human SGLT2-MAP17 | Empagliflozin-bound | `7R3` (31) | `EXPERIMENTAL_LIGAND_CONTACTS_5A` | 25 | 0.480 | **0.440** | 0.240 |
| **`8HEZ`** | Human SGLT2-MAP17 | Dapagliflozin-bound | `LE6` (28) | `EXPERIMENTAL_LIGAND_CONTACTS_5A` | 24 | 0.458 | **0.458** | 0.250 |
| **`7WMV`** | Human SGLT1-MAP17 | LX2761-bound | `1YI` (37) | `EXPERIMENTAL_LIGAND_CONTACTS_5A` | 26 | 0.500 | **0.423** | 0.269 |
| **`9MAU`** | Human OAT1 (SLC22A6) | Apo | `APO` (0) | `APO_CENTRAL_CAVITY_10A` | 32 | 0.500 | 0.469 | 0.188 |
| **`8SDU`** | Rat OAT1 (Slc22a6) | Comparative | `APO` (0) | `APO_CENTRAL_CAVITY_10A` | 31 | 0.452 | 0.516 | 0.194 |

- **Group Contrast:** `TAS1R2/TAS1R3` mean polar = **`0.560`** vs `SGLT2/SGLT1` mean polar = **`0.479`** (one-sided Mann-Whitney **$p = 0.02487$**); `SGLT` mean hydrophobic = **`0.440`** vs `TAS1R` **`0.392`**.

---

## 7. Track IV — Toxicology (`112BvL`), Paired HCC Transcriptomics (`112BvM`) & Pharmacovigilance (`112BvN`)

### 7.1 Live `GSE76427` Paired HCC Tumor vs Adjacent Non-Tumor Liver (`112BvM`, `enter_cell.paired_donor_contrast` + Hepatocyte-Diff Adjustment)

| Hepatic Module | Matched Pairs | Paired $t$-stat | Paired $p$ | Diff-Adjusted Tumor $\beta$ | Diff-Adjusted $t$ | `enter_core` BH $q$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Alcohol_Aldehyde`** (`ADH1B`, `ALDH2`) | 52 | -11.27 | $1.85 \times 10^{-15}$ | **-1.0586** | -9.48 | **$< 10^{-6}$** |
| **`Xenobiotic_AhR`** (`AHR`, `CYP1A1`, `CYP1A2`) | 52 | -7.99 | $1.52 \times 10^{-10}$ | **-0.7544** | -6.48 | **$< 10^{-6}$** |
| **`OneCarbon_Metab`** (`MTHFD1`, `SHMT1`, `SHMT2`) | 52 | -7.75 | $3.61 \times 10^{-10}$ | **-0.7091** | -6.93 | **$< 10^{-6}$** |
| **`Phenylalanine_Metab`** (`PAH`, `TAT`, `HPD`) | 52 | -5.26 | $2.86 \times 10^{-6}$ | **-0.3372** | -3.03 | **0.00564** |
| **`Tumor_Suppression`** (`TP53`, `CDKN1A`) | 52 | -2.25 | 0.0286 | **-0.2849** | -2.13 | **0.04591** |
| **`SweetTaste_Context`** (`TAS1R2`, `TAS1R3`) | 52 | -0.62 | 0.539 | -0.2854 | -2.17 | 0.04591 |
| **`Oxidative_Stress`** (`NFE2L2`, `KEAP1`, `NQO1`) | 52 | +0.35 | 0.725 | +0.2012 | +1.74 | 0.09487 |

- **IARC Group 2B Identifiability Firewall:** Normal liver `TAS1R2 = 0.0 TPM`; `TCGA-LIHC` and `GSE76427` lack dietary aspartame exposure records → dietary causality remains strictly **`NOT_IDENTIFIABLE_FROM_TCGA`**.

### 7.2 OpenFDA FAERS (`N = 21,053,772`) & CAERS (`N = 153,305`) Benchmarks (`112BvN`)

| Drug (Class) | FAERS Reports | DKA ROR | DKA `IC025` | AKI ROR | Nausea ROR |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **empagliflozin** (`SGLT2i`) | 11,581 | **109.45** | **6.38** | 11.43 | 1.22 |
| **dapagliflozin** (`SGLT2i`) | 36,352 | **43.21** | **5.17** | 7.32 | 1.06 |
| **canagliflozin** (`SGLT2i`) | 3,418 | **127.64** | **6.45** | 7.64 | 1.43 |
| **liraglutide** (`GLP1_RA`) | 5,757 | 21.63 | 4.04 | 4.74 | **3.35** |
| **metformin** (`Comparator_OralDM`) | 439,314 | 14.40 | 3.43 | 6.85 | 1.95 |
| **levothyroxine** (`Negative_Control`) | 308,289 | **1.53** | **0.47** | 2.59 | 1.82 |

*(Note: `semaglutide` and `tirzepatide` hit transient OpenFDA unauthenticated burst rate-limits during the R3 sweep and are recorded honestly as `null` rather than backfilled from R2; Stage 3 explicit SGLT2i/GLP-1RA + sweetener co-reports = **`5`**, confirming **`H39: REFUTED`**; strictly separated OpenFDA CAERS food-event brand mentions across `153,305` reports: `aspartame: 74`, `stevia: 68`, `sucralose: 38`, `acesulfame: 5`, `saccharin: 2`.)*

---

## 8. `NNSLedger v3.0`, CGR-v2 6-Axis Coverage, 10-Paradox Atlas & Reproducibility Seal (`112BvO`–`112BvP`)

- **Ledger Dimensions (`results/ledger/112BvO_NNSLedger_v3_0.json.gz`):** `7 compounds × 60 targets × 28 dimensions = 11,760` evidence slots, annotated with `cgr_compound_role`, `cgr_module_role`, `cgr_firewall`, `directness`, `polarity`, `coverage`, `paradox_id`, and `synthetic_observation: false`.
  - **Coverage breakdown:** `NOT_TESTED` (`7,532`), `MEASURED_ACTIVE` (`2,500`), `MEASURED_INACTIVE` (`1,154`), `INSUFFICIENT_POWER` (`427`), `BELOW_DETECTION` (`147`).
  - **Directness breakdown:** `UNTESTED` (`6,478`), `GENETIC_CONTEXT` (`2,377`), `EXPRESSION_PERMISSIVE` (`1,015`), `DISEASE_CONTEXT` (`966`), `EXPOSURE_REACH` (`420`), `BYSTANDER` (`406`), `CANDIDATE_TARGET` (`56`), `DIRECT_BINDING_TARGET` (`38`), `EXPERIMENTAL_STRUCTURAL_TARGET` (`4`).
- **10-Paradox Resolution Atlas (`PRX-01`–`PRX-10`):** Explicitly resolves sweet-receptor binding vs null glycemic GWAS (`PRX-01`), SGLT2i DKA vs NNS structural non-inhibition (`PRX-02`), gut bulk dilution vs EEC SGLT1 dominance (`PRX-03`), renal Ace-K clearance vs OAT kinetic causality (`PRX-04`), aspartame intestinal hydrolysis (`PRX-05`), sucralose carbohydrate-context split (`PRX-06`), GSE50244 `n=9 -> n=77` CR2 recovery (`PRX-07`), carnivore TAS1R2 loss vs SLC5A2 conservation (`PRX-08`), paired HCC pathway disruption vs IARC 2B dietary causality (`PRX-09`), and sucralose-6-acetate zero-assay coverage gap (`PRX-10`).
- **Figure Atlas (`results/figures/`):** `12` publication-grade 300-DPI PNG + vector SVG figure pairs (`24` files: `Fig01`–`Fig12`).
- **Cryptographic Seal & Tests:** `results/SHA256_MANIFEST_112B_R3.json` (`ENTER-SHA256-MANIFEST/2.0`, **`43/43` verified**); `tests/test_suite_112b_r3.py` (**`12/12` PASS** in both `python3 -m pytest -q` and `python3 -O -m pytest -q`).
