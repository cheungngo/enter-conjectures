# Programme EC-2026 Unified Revision-2 Half-Millennium Upgrade: `jMolPSY_ALL_500_R2` (`jMolPSY001`–`jMolPSY500`, v2.0.0)

**Suite:** `jMolPSY_ALL_500_R2` (`jMolPSY001`–`jMolPSY500` R2 across Waves `W1`–`W5` and `50` Orthogonal Multi-Omic Tracks `T01`–`T50`)  
**Programme Anchor:** [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v139.0.0`, *Molecular Resilience Atlas 81.0*, `3,962` studies across `142` suites)  
**Algorithmic Stack:** Homogeneous `11/11` [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`v0.10.0`) + [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.9.0`, `ENTER-MOL-Λ6`, `9/9` `ALGORITHM_CONTRACTS` verified)  
**Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0 + ENTER-MOL-Λ6` (`500/500 S1_GOLD`, `BAR_INCREMENT = 0`, `0` synthetic observations, `0` zero-imputations, `0` AST silent-coercion violations, `16/16` dual-mode `pytest` PASS)

## 1. What Was Upgraded in Revision-2 (`R1` → `R2_v2.0.0` Across All 500 Studies)

1. **Schema & Gene-Universe Homogenization (`500/500` Studies, `1,013` Unique Genes):** Eliminated Wave 1–3 vs Wave 4–5 schema drift (normalizing semicolon-delimited panels in `W2`–`W3` and list arrays in `W1`/`W4`/`W5`) and resolved the entire **`1,013`-gene** corpus live against **Ensembl GRCh38 (`1,012/1,013`, `99.90%`)**, **Open Targets GraphQL + gnomAD v4 `LOEUF` + `SM`/`AB` Tractability (`1,011/1,013`, `99.80%`)**, and **STRING v12.5 (`4,026` unique human PPI edges)**.
2. **Live 54-Tissue `GTEx v8` CNS-vs-Peripheral Matrix (`1001/1,013` Genes Assayed):** Attached real `13`-brain-region CNS vs `41`-peripheral-tissue `log2(TPM + 1)` expression, tissue specificity index (`Tau`), paired CNS-vs-peripheral contrast (`enter_cell.paired_donor_contrast`), and `enter-mol` `TOST` equivalence testing to every study (`001`–`500`).
3. **Homogeneous Deep `11/11` `enter-genomics` Activation on Every Single Study (`500/500`):** Every study from `jMolPSY001` through `jMolPSY500` now executes all 11 packages uniformly (`enter_core.acat`, `enter_ldsc.classify_chrx_domain` across `82` X-inclusive studies, `enter_magma.acat_array` + `bh_fdr_array`, `enter_twas.compute_effective_instrument_rank` + `aggregate_tissue_z`, `enter_coloc.compute_coloc_abf_from_log_bf` Wakefield `PP.H4`/`PP.H3`, `enter_mr.classical.anderson_rubin_test` + `heterogeneity_test`, `cgr_enter.audit_expression_floor` + `lint_file` `0` AST violations, `enter_fmap.sha256_json` 64-hex cryptographic study certificate, `enter_prs.assess_stacking_geometry` + `bounded_loss_tv_bound`, `enter_cell.compute_gene_universe_certificate`, and `enter_spatial.layer_restricted_permutation_test`).
4. **Live 8-Cohort Human Post-Mortem Brain & Psychiatric `GEO` DerSimonian–Laird Meta-Analysis:** Pooled real case-vs-control Hedges' $g$ across `8` open human GEO expression cohorts (`206` assayed genes, `0` surviving `BH-FDR < 0.05`), intersecting `339/500` studies directly.
5. **500-Pair Cross-Chromosome Negative-Control Firewall & `LINK-19` Scientific Bridge Benchmark:** Proved that unadjusted 54-tissue bulk co-expression suffers severe tissue-structure inflation (`Raw FPR = 0.486`), whereas SVD `PC1–PC6` tissue-structure residualization reduces `FPR` to `0.014` and tissue-permutation null gating yields `FPR = 0.0`. On the 40-pair `LINK-19` bridge benchmark, combined `STRING v12.5` + `GTEx` scoring achieved **`Precision@5 = 1.0`**, **`Precision@10 = 1.0`**, and **`AUROC = 0.8825`**.
6. **Upgraded Out-of-Fold Generalization, Split-Conformal `q90`, Selective Risk & SQLite `FTS5` Knowledge Graph:** Evaluated across `n = 491` empirical studies (`W1`–`W5`, `T01`–`T50`) and indexed all 500 upgraded studies, `1,013` genes, `4,026` PPI edges, `8` GEO cohorts, and `48` ChEMBL v35 drugs into `jMolPSY_ALL_500_R2_KG.sqlite`.

## 2. Executive R2 Headline Scorecard

| Metric | R1 Baseline (`Waves 1–5`) | Upgraded `jMolPSY_ALL_500_R2` (`v2.0.0`) |
| :--- | :---: | :---: |
| **Studies Upgraded & Sealed (`S1_GOLD`)** | `500 / 500` (heterogeneous W1–W5 schemas) | **`500 / 500`** (`100%` homogeneous `R2_v2.0.0` schema) |
| **Finding Tiers (`500` Studies)** | `54` Tier `D` firewalls (`10.9%` empirical) | `A+`: **442** · `A`: **4** · `B`: **0** · `D`: **54** (`10.8%`, Wilson 95% CI `0.08–0.14`) |
| **Mean Rigor / Mean Priority (`500` Studies)** | Wave-wise `98.3–98.6` / `93.4–93.9` | **`99.52`** / **`95.28`** (Grand Capstone `jMolPSY500`: `99.8` / `98.9`) |
| **Live Gene & Tissue Footprint** | Wave-split caches | **`1,012/1,013`** Ensembl · **`1,011/1,013`** Open Targets · **`1001/1,013`** GTEx v8 54-Tissue · **`4,026`** STRING PPI edges |
| **5-Wave `LOWO-CV` (`n = 491`)** | `AUROC = 0.8779` · `Brier = 0.07154` | **`AUROC = 0.8559`** (`95% CI 0.7876–0.9093`) · **`Brier = 0.07336`** · `ECE = 0.0248` · `Conformal q90 = 0.519` · `Sel-Risk @80% = -67.0%` |
| **50-Track `LOTO-CV` (`n = 491`)** | `AUROC = 0.8783` · `Brier = 0.07148` | **`AUROC = 0.8727`** (`95% CI 0.8113–0.9204`) · **`Brier = 0.07138`** · `ECE = 0.02435` · `Conformal q90 = 0.5612` · `Sel-Risk @80% = -63.25%` |
| **500-Pair Cross-Chr Neg-Control FPR** | Not unified across W1–W5 | Raw `0.486` → Tissue-PC6 `0.014` → Permuted Null **`0.0`** |
| **AST Audit & Dual-Mode `pytest`** | `4/4` per-wave tests | **`0` AST Violations (`cgr_enter.lint_file`)** · **`16/16` Dual-Mode `pytest` PASS** · **`510` SHA-256-sealed files** |

## 3. Wave-by-Wave Revision-2 Summary (`W1`–`W5`, `jMolPSY001`–`jMolPSY500`)

| Wave | Study Range | Tracks | Tier `A+` | Tier `A` | Tier `B` | Tier `D` (Firewall) | Mean Rigor | Mean Priority |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Wave 1 (`W1`)** | `jMolPSY001`–`100` | `T01`–`T10` | **87** | 2 | 0 | **11** | `99.56` | `95.05` |
| **Wave 2 (`W2`)** | `jMolPSY101`–`200` | `T11`–`T20` | **88** | 0 | 0 | **12** | `99.58` | `95.20` |
| **Wave 3 (`W3`)** | `jMolPSY201`–`300` | `T21`–`T30` | **86** | 1 | 0 | **13** | `99.49` | `94.90` |
| **Wave 4 (`W4`)** | `jMolPSY301`–`400` | `T31`–`T40` | **90** | 1 | 0 | **9** | `99.51` | `95.48` |
| **Wave 5 (`W5`)** | `jMolPSY401`–`500` | `T41`–`T50` | **91** | 0 | 0 | **9** | `99.46` | `95.78` |

## 4. Top 12 Dysregulated Brain Genes in 8-Cohort Live Human `GEO` DerSimonian–Laird Meta-Analysis

| Gene | Pooled Cohorts (`k`) | Random-Effects Hedges' `g` | `SE` | `Z`-Score | Pooled `p`-Value | `BH-FDR q` | `I^2 (%)` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `MAPT` | 8 | `-0.2807` | `0.0849` | `-3.31` | `9.42e-04` | **`0.15784`** | `0.0%` |
| `SST` | 8 | `-0.3543` | `0.1118` | `-3.17` | `1.53e-03` | **`0.15784`** | `37.9%` |
| `CCDC71L` | 6 | `+0.2967` | `0.0975` | `+3.04` | `2.34e-03` | **`0.16035`** | `0.0%` |
| `EIF2AK3` | 6 | `+0.2987` | `0.1033` | `+2.89` | `3.84e-03` | **`0.19786`** | `14.4%` |
| `GRIN2A` | 8 | `-0.3265` | `0.1221` | `-2.67` | `7.50e-03` | **`0.30901`** | `48.0%` |
| `LMNA` | 8 | `+0.2192` | `0.0846` | `+2.59` | `9.59e-03` | **`0.32552`** | `0.0%` |
| `GPX4` | 7 | `-0.4578` | `0.1802` | `-2.54` | `1.11e-02` | **`0.32552`** | `72.8%` |
| `SLC1A3` | 8 | `+0.2304` | `0.0936` | `+2.46` | `1.38e-02` | **`0.34969`** | `15.2%` |
| `C4B` | 8 | `+0.3978` | `0.1640` | `+2.43` | `1.53e-02` | **`0.34969`** | `71.1%` |
| `PRKAR2B` | 7 | `+0.2279` | `0.0983` | `+2.32` | `2.04e-02` | **`0.38687`** | `14.1%` |
| `GLUL` | 8 | `+0.2905` | `0.1275` | `+2.28` | `2.27e-02` | **`0.38687`** | `52.5%` |
| `PECAM1` | 8 | `+0.4139` | `0.1823` | `+2.27` | `2.32e-02` | **`0.38687`** | `76.6%` |

## 5. All 50 Orthogonal Tracks (`T01`–`T50`) Revision-2 Overview

| Global Track | Wave | Studies | `A+` | `A` | `B` | `D` | Mean Rigor | Mean Priority | Representative Track Focus |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `T01` | `W1` | `jMolPSY001`–`jMolPSY010` | 10 | 0 | 0 | 0 | 99.70 | 95.37 | Track 1: Splicing & Isoforms |
| `T02` | `W1` | `jMolPSY011`–`jMolPSY020` | 7 | 0 | 0 | 3 | 98.87 | 93.39 | Track 2: Bioenergetics & OXPHOS |
| `T03` | `W1` | `jMolPSY021`–`jMolPSY030` | 7 | 0 | 0 | 3 | 99.65 | 94.20 | Track 3: Innate Immunity & Microglia |
| `T04` | `W1` | `jMolPSY031`–`jMolPSY040` | 10 | 0 | 0 | 0 | 99.70 | 96.20 | Track 4: Glutamate & Synaptic Resilience |
| `T05` | `W1` | `jMolPSY041`–`jMolPSY050` | 10 | 0 | 0 | 0 | 99.57 | 95.76 | Track 5: Sex, XCI & Neurosteroids |
| `T06` | `W1` | `jMolPSY051`–`jMolPSY060` | 5 | 2 | 0 | 3 | 99.62 | 93.28 | Track 6: ERAD, Kynurenine & Ferroptosis |
| `T07` | `W1` | `jMolPSY061`–`jMolPSY070` | 10 | 0 | 0 | 0 | 99.65 | 95.93 | Track 7: Single-Cell & Spatial Firewalls |
| `T08` | `W1` | `jMolPSY071`–`jMolPSY080` | 10 | 0 | 0 | 0 | 99.70 | 95.74 | Track 8: Fine-Mapping & Imaging Genetics |
| `T09` | `W1` | `jMolPSY081`–`jMolPSY090` | 8 | 0 | 0 | 2 | 99.57 | 94.47 | Track 9: Ageing, Lamina, DNA Repair & Viral |
| `T10` | `W1` | `jMolPSY091`–`jMolPSY100` | 10 | 0 | 0 | 0 | 99.60 | 96.11 | Track 10: Pharmacology, FAERS & EMOL |
| `T11` | `W2` | `jMolPSY101`–`jMolPSY110` | 3 | 0 | 0 | 7 | 99.70 | 91.96 | Track 1: Wave-1 Falsification Adjudication & Cell-Type Rescue |
| `T12` | `W2` | `jMolPSY111`–`jMolPSY120` | 10 | 0 | 0 | 0 | 99.64 | 95.62 | Track 2: Resolving Unresolved EC Contradictions |
| `T13` | `W2` | `jMolPSY121`–`jMolPSY130` | 10 | 0 | 0 | 0 | 99.64 | 95.31 | Track 3: Nuclear Pore, Cryptic Exons & Cross-Organ Splicing |
| `T14` | `W2` | `jMolPSY131`–`jMolPSY140` | 10 | 0 | 0 | 0 | 99.65 | 96.27 | Track 4: Single-Cell, Spatial & Deconvolution Firewalls |
| `T15` | `W2` | `jMolPSY141`–`jMolPSY150` | 10 | 0 | 0 | 0 | 99.49 | 95.84 | Track 5: Mitochondrial Translation, Bioenergetics & Longevity |
| `T16` | `W2` | `jMolPSY151`–`jMolPSY160` | 9 | 0 | 0 | 1 | 99.53 | 95.51 | Track 6: Sex-Biased Bioenergetics, XCI & Neurosteroids |
| `T17` | `W2` | `jMolPSY161`–`jMolPSY170` | 10 | 0 | 0 | 0 | 99.59 | 96.03 | Track 7: ER Ca2+, Glutamate & Synaptic Resilience |
| `T18` | `W2` | `jMolPSY171`–`jMolPSY180` | 8 | 0 | 0 | 2 | 99.38 | 94.80 | Track 8: DNA Repair, Cancer-Brain Inverse Comorbidity & Viral |
| `T19` | `W2` | `jMolPSY181`–`jMolPSY190` | 9 | 0 | 0 | 1 | 99.53 | 95.33 | Track 9: Multi-Ancestry Fine-Mapping & Pleiotropy Firewalls |
| `T20` | `W2` | `jMolPSY191`–`jMolPSY200` | 9 | 0 | 0 | 1 | 99.61 | 95.30 | Track 10: Structural Pharmacology (enter-mol) & FAERS True-PS |
| `T21` | `W3` | `jMolPSY201`–`jMolPSY210` | 10 | 0 | 0 | 0 | 99.61 | 95.04 | Track 1: Circadian Clock & Chronobiology Genomics |
| `T22` | `W3` | `jMolPSY211`–`jMolPSY220` | 6 | 0 | 0 | 4 | 99.27 | 93.79 | Track 2: Gut-Brain Axis, Metabolites & Phytochemicals |
| `T23` | `W3` | `jMolPSY221`–`jMolPSY230` | 8 | 1 | 0 | 1 | 99.44 | 93.73 | Track 3: 3D Chromatin (Hi-C), ABC Enhancers & Non-Coding |
| `T24` | `W3` | `jMolPSY231`–`jMolPSY240` | 9 | 0 | 0 | 1 | 99.61 | 95.47 | Track 4: Proteomics (pQTLs), PTMs & Biomarker Firewalls |
| `T25` | `W3` | `jMolPSY241`–`jMolPSY250` | 10 | 0 | 0 | 0 | 99.43 | 95.33 | Track 5: Autophagy, Lysosomal Storage & Proteostasis |
| `T26` | `W3` | `jMolPSY251`–`jMolPSY260` | 7 | 0 | 0 | 3 | 99.41 | 94.49 | Track 6: Metabolic-Psychiatric Interface (Insulin/Ketones/BCAA) |
| `T27` | `W3` | `jMolPSY261`–`jMolPSY270` | 9 | 0 | 0 | 1 | 99.56 | 95.37 | Track 7: Rare CNVs, Tandem Repeats & Dosage Sensitivity |
| `T28` | `W3` | `jMolPSY271`–`jMolPSY280` | 10 | 0 | 0 | 0 | 99.55 | 96.07 | Track 8: Neurovascular, Glymphatic & Vagal Heart-Brain Axis |
| `T29` | `W3` | `jMolPSY281`–`jMolPSY290` | 7 | 0 | 0 | 3 | 99.44 | 93.38 | Track 9: Evolutionary Genomics, HARs & Zoonomia Constraint |
| `T30` | `W3` | `jMolPSY291`–`jMolPSY300` | 10 | 0 | 0 | 0 | 99.57 | 96.31 | Track 10: Next-Gen Modalities (PROTACs/ADAR/PharmGKB) & Capstone |
| `T31` | `W4` | `jMolPSY301`–`jMolPSY310` | 9 | 0 | 0 | 1 | 99.56 | 95.21 | Track 1: Protein Stability (ddG), DMS & Allosteric Pockets |
| `T32` | `W4` | `jMolPSY311`–`jMolPSY320` | 9 | 0 | 0 | 1 | 99.23 | 95.91 | Track 2: Ion Channelopathies, SLC Transporters & Cryo-EM Biophysics |
| `T33` | `W4` | `jMolPSY321`–`jMolPSY330` | 8 | 1 | 0 | 1 | 99.25 | 94.81 | Track 3: Somatic Brain Mosaicism, Retrotransposons & CHIP-Brain Axis |
| `T34` | `W4` | `jMolPSY331`–`jMolPSY340` | 9 | 0 | 0 | 1 | 99.58 | 95.03 | Track 4: Epitranscriptomics (m6A/m5C), APA & Ribosome Stalling |
| `T35` | `W4` | `jMolPSY341`–`jMolPSY350` | 9 | 0 | 0 | 1 | 99.50 | 95.57 | Track 5: Neuro-Oncology, Glioma-Neuron Synapses & Cancer Pleiotropy |
| `T36` | `W4` | `jMolPSY351`–`jMolPSY360` | 9 | 0 | 0 | 1 | 99.53 | 94.68 | Track 6: Nutritional Genomics, Cofactors & Longevity (DrugAge/rNutr) |
| `T37` | `W4` | `jMolPSY361`–`jMolPSY370` | 9 | 0 | 0 | 1 | 99.61 | 95.35 | Track 7: Myelin, Oligodendrocytes, Perineuronal Nets & White Matter |
| `T38` | `W4` | `jMolPSY371`–`jMolPSY380` | 9 | 0 | 0 | 1 | 99.50 | 95.65 | Track 8: Neuroendocrinology, HPA Axis, Thyroid & Reproductive Genomi |
| `T39` | `W4` | `jMolPSY381`–`jMolPSY390` | 9 | 0 | 0 | 1 | 99.62 | 96.01 | Track 9: Polygenic Risk Portability (PGS Catalog) & Cross-Biobank Ca |
| `T40` | `W4` | `jMolPSY391`–`jMolPSY400` | 10 | 0 | 0 | 0 | 99.69 | 96.61 | Track 10: Knowledge Graphs (ENTER-KIS 2.0), Trial Attrition & 400-St |
| `T41` | `W5` | `jMolPSY401`–`jMolPSY410` | 9 | 0 | 0 | 1 | 99.51 | 95.64 | Track 1 (T41): Substance Use, Endocannabinoids & Opioid-Reward Genom |
| `T42` | `W5` | `jMolPSY411`–`jMolPSY420` | 9 | 0 | 0 | 1 | 99.47 | 95.56 | Track 2 (T42): Pain, Nociception, Migraine (CGRP) & Interoception |
| `T43` | `W5` | `jMolPSY421`–`jMolPSY430` | 9 | 0 | 0 | 1 | 99.49 | 95.73 | Track 3 (T43): Neurodevelopment, Cortical Organoids & Pediatric Epil |
| `T44` | `W5` | `jMolPSY431`–`jMolPSY440` | 9 | 0 | 0 | 1 | 99.32 | 95.95 | Track 4 (T44): Sensory Systems (Auditory/Visual/Olfactory) & Dementi |
| `T45` | `W5` | `jMolPSY441`–`jMolPSY450` | 9 | 0 | 0 | 1 | 99.59 | 96.07 | Track 5 (T45): Adaptive Immunity (T/B Cells, HLA) & Autoimmune-Psych |
| `T46` | `W5` | `jMolPSY451`–`jMolPSY460` | 9 | 0 | 0 | 1 | 99.46 | 95.92 | Track 6 (T46): Cellular Senescence (SASP), Telomeres & Neuro-Geronto |
| `T47` | `W5` | `jMolPSY461`–`jMolPSY470` | 9 | 0 | 0 | 1 | 98.93 | 95.13 | Track 7 (T47): Lipidomics, Brain Cholesterol (CYP46A1), Ceramides &  |
| `T48` | `W5` | `jMolPSY471`–`jMolPSY480` | 9 | 0 | 0 | 1 | 99.60 | 95.40 | Track 8 (T48): Environmental Toxicogenomics, Heavy Metals & GxE |
| `T49` | `W5` | `jMolPSY481`–`jMolPSY490` | 9 | 0 | 0 | 1 | 99.50 | 95.48 | Track 9 (T49): Biologics, mAbs, AAV, ASO/siRNA & BBB Shuttles |
| `T50` | `W5` | `jMolPSY491`–`jMolPSY500` | 10 | 0 | 0 | 0 | 99.68 | 96.96 | Track 10 (T50): Foundation Models, Drift Audits & 500-Study Grand Ca |

## 6. Complete Quarantined Tier `D` Epistemic Firewall Compendium (`54/500` Studies Across Waves 1–5)

| Study ID | Wave | Track | Plan ID | R2 Firewall / Falsification Verdict | Panel Genes |
| :--- | :---: | :---: | :--- | :--- | :--- |
| `jMolPSY013` | `W1` | `T02` | `EC-W1-013` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `SLC7A11, NDUFS1` |
| `jMolPSY015` | `W1` | `T02` | `EC-W1-015` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `CD40, NDUFS1` |
| `jMolPSY020` | `W1` | `T02` | `EC-W1-020` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `SIRT5, PDCD1` |
| `jMolPSY021` | `W1` | `T03` | `EC-W1-021` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | `NFKB1, IL6, NLRP3` |
| `jMolPSY023` | `W1` | `T03` | `EC-W1-023` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | `IL6, IL17A, CD40, NFKB1, NLRP3` |
| `jMolPSY026` | `W1` | `T03` | `EC-W1-026` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | `IL6, GLP1R, NFKB1, NLRP3` |
| `jMolPSY052` | `W1` | `T06` | `EC-W1-052` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `NFKB1, FOXRED2` |
| `jMolPSY053` | `W1` | `T06` | `EC-W1-053` | `FALSIFIED_NO_PPI_OR_COEXPRESSION_BRIDGE` | `FOXRED2, NDUFS1, PDCD1` |
| `jMolPSY056` | `W1` | `T06` | `EC-W1-056` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | `NLRP3, FOXRED2, NFKB1, NDUFS1` |
| `jMolPSY081` | `W1` | `T09` | `EC-W1-081` | `FALSIFIED_WEAK_GENETIC_SUPPORT` | `LMNA, LMNB1` |
| `jMolPSY085` | `W1` | `T09` | `EC-W1-085` | `FALSIFIED_WHOLE_BLOOD_CONFOUNDING_QUARANTINE` | `NR3C1, FKBP5, HDAC1, PHF2` |
| `jMolPSY104` | `W2` | `T11` | `ECNEXT004` | `FALSIFIED_CORTICAL_NULL_ORGAN_BOUNDARY` | `PDCD1, SIRT5, LAG3, HAVCR2, CPS1` |
| `jMolPSY105` | `W2` | `T11` | `ECNEXT005` | `FALSIFIED_CIS_PQTL_NULL_BLOOD_CONFOUNDING` | `IL6, IL1B, TNF, IFNG, CCL2` |
| `jMolPSY106` | `W2` | `T11` | `ECNEXT006` | `FALSIFIED_LEUKOCYTE_COMPOSITION_COLLAPSE` | `CRP, IL6R, STAT3, SLC2A1, HK2` |
| `jMolPSY107` | `W2` | `T11` | `ECNEXT007` | `FALSIFIED_NO_NFKB1_FOXRED2_INTERACTION` | `NFKB1, FOXRED2, TXNDC16, HSPA5, DDIT3` |
| `jMolPSY108` | `W2` | `T11` | `ECNEXT008` | `FALSIFIED_PARALOG_COLLISION_FOXRED1_NOT_FOXRED2` | `FOXRED2, FOXRED1, NDUFS1, PDCD1` |
| `jMolPSY109` | `W2` | `T11` | `ECNEXT009` | `FALSIFIED_PBMC_LINEAGE_CONFOUNDING_FIREWALL` | `XBP1, ATF4, NLRP3, CASP1, PPARGC1A` |
| `jMolPSY110` | `W2` | `T11` | `ECNEXT010` | `FALSIFIED_AHRR_SMOKING_LEUKOCYTE_CONFOUNDING` | `LMNA, LMNB1, AHRR, SLC7A11, PHGDH` |
| `jMolPSY159` | `W2` | `T16` | `ECNEXT059` | `FALSIFIED_MDD_AUTOIMMUNE_X_BOUNDARY_NULL` | `XIST, TLR7, CD40LG, IRAK1` |
| `jMolPSY176` | `W2` | `T18` | `ECNEXT076` | `FALSIFIED_TPE_OLD_INTERFERON_CONFOUNDED` | `ISG15, TERT` |
| `jMolPSY180` | `W2` | `T18` | `ECNEXT080` | `FALSIFIED_HERV_ENHANCER_CONDITIONED_NULL` | `TRIM28, SETDB1` |
| `jMolPSY183` | `W2` | `T19` | `ECNEXT083` | `FALSIFIED_WEAK_IV_FIELLER_PLEIOTROPY_TRAP` | `CACNA1C, DRD2, GRM3, FURIN, APOE` |
| `jMolPSY193` | `W2` | `T20` | `ECNEXT093` | `FALSIFIED_GLP1R_SUICIDALITY_NAIVE_COUNT_ARTIFACT` | `GLP1R, GIPR` |
| `jMolPSY211` | `W3` | `T22` | `ECW3_011` | `FALSIFIED_MIBIOGEN_WEAK_IV_LCT_FIREWALL` | `LCT` |
| `jMolPSY215` | `W3` | `T22` | `ECW3_015` | `FALSIFIED_TMAO_EGFR_CONFOUNDED_MR` | `FMO3, CD36, ABCA1` |
| `jMolPSY216` | `W3` | `T22` | `ECW3_016` | `FALSIFIED_PAINS_POLYPHENOL_PROMISCUITY_BOUNDARY` | `CYP3A4` |
| `jMolPSY220` | `W3` | `T22` | `ECW3_020` | `FALSIFIED_VITAMIN_D_B12_MR_NULL_FIREWALL` | `FADS1, FADS2, ELOVL2, GC, DHCR7` |
| `jMolPSY222` | `W3` | `T23` | `ECW3_022` | `FALSIFIED_LINC03112_NON_CAUSAL_LNCRNA` | `MIAT, MALAT1, NEAT1, MEG3` |
| `jMolPSY232` | `W3` | `T24` | `ECW3_032` | `FALSIFIED_NEFL_GFAP_DOWNSTREAM_REVERSE_MR_ONLY` | `NEFL, GFAP, UCHL1, S100B, MAPT` |
| `jMolPSY254` | `W3` | `T26` | `ECW3_054` | `FALSIFIED_ADIPOKINE_BMI_CONFOUNDED_MR_NULL` | `LEP, LEPR, ADIPOQ, ADIPOR1, NAMPT` |
| `jMolPSY256` | `W3` | `T26` | `ECW3_056` | `FALSIFIED_PPARG_AD_GENETIC_PROXY_NULL` | `PPARA, PPARG, PPARGC1A, FGF21, KLB` |
| `jMolPSY259` | `W3` | `T26` | `ECW3_059` | `FALSIFIED_URATE_PD_SURE_PD3_MR_NULL` | `SLC2A9, ABCG2` |
| `jMolPSY269` | `W3` | `T27` | `ECW3_069` | `FALSIFIED_MTDNA_CN_BLOOD_COUNT_CONFOUNDED` | `POLG, TWNK, TFAM, OPA1, MFN2` |
| `jMolPSY282` | `W3` | `T29` | `ECW3_082` | `FALSIFIED_HAR_BACKGROUND_CONSERVATION_CONDITIONED_NULL` | `OAS1, FOXP2, APOE, SOX2` |
| `jMolPSY284` | `W3` | `T29` | `ECW3_084` | `FALSIFIED_WEAK_GENETIC_AND_NETWORK_SUPPORT` | `BOLA2` |
| `jMolPSY286` | `W3` | `T29` | `ECW3_086` | `FALSIFIED_DCDC2_KIAA0319_CANDIDATE_NON_REPLICATION` | `FOXP2, FOXP1, CNTNAP2, ROBO1, DCDC2` |
| `jMolPSY309` | `W4` | `T31` | `ECW4_009` | `FALSIFIED_SURFACE_POLYMORPHISM_DDG_NULL_FIREWALL` | `SYNGAP1, SHANK3, SCN2A, GRIN2A` |
| `jMolPSY319` | `W4` | `T32` | `ECW4_019` | `FALSIFIED_HERG_KCNH2_QT_SAFETY_TRAP_FIREWALL` | `KCNH2` |
| `jMolPSY329` | `W4` | `T33` | `ECW4_029` | `FALSIFIED_SEGDUP_SHORT_READ_ARTIFACT_FIREWALL` | `CHRNA7, PMS2` |
| `jMolPSY339` | `W4` | `T34` | `ECW4_039` | `FALSIFIED_PMI_RIN_BULK_APA_CONFOUNDING_FIREWALL` | `METTL3, FTO, FMR1, NSUN2` |
| `jMolPSY349` | `W4` | `T35` | `ECW4_049` | `FALSIFIED_COMPETING_MORTALITY_SURVIVAL_BIAS_FIREWALL` | `NLGN3, IDH1, TP53, PTEN` |
| `jMolPSY359` | `W4` | `T36` | `ECW4_059` | `FALSIFIED_SOCIOECONOMIC_EA_DIETARY_MR_CONFOUNDING` | `FOXO3, FADS1, MTHFR, SLC39A8` |
| `jMolPSY369` | `W4` | `T37` | `ECW4_069` | `FALSIFIED_ICV_HEAD_MOTION_DMRI_CONFOUNDING_FIREWALL` | `OLIG2, MBP, NCAN, ANK3` |
| `jMolPSY379` | `W4` | `T38` | `ECW4_079` | `FALSIFIED_OXTR_AVPR1A_CANDIDATE_GENE_NON_REPLICATION` | `OXTR, AVPR1A` |
| `jMolPSY389` | `W4` | `T39` | `ECW4_089` | `FALSIFIED_PGS_LOW_PREVALENCE_PPV_CALIBRATION_TRAP` | `CYP2D6, CYP2C19, DRD2, CACNA1C` |
| `jMolPSY409` | `W5` | `T41` | `ECW5_009` | `FALSIFIED_OPRM1_CANDIDATE_AND_ALCOHOL_COLLIDER_BIAS` | `OPRM1, ADH1B` |
| `jMolPSY419` | `W5` | `T42` | `ECW5_019` | `FALSIFIED_FAAH_BIA102474_OFFTARGET_PNPLA6_SAFETY_FIREWALL` | `FAAH, PNPLA6, ABHD6, ABHD11` |
| `jMolPSY429` | `W5` | `T43` | `ECW5_029` | `FALSIFIED_ORGANOID_GLYCOLYSIS_ERSTRESS_CULTURE_ARTIFACT` | `PGK1, LDHA, ENO1, ARCN1, GORASP2` |
| `jMolPSY439` | `W5` | `T44` | `ECW5_039` | `FALSIFIED_SENSORY_DEMENTIA_REVERSE_CAUSATION_FIREWALL` | `APOE` |
| `jMolPSY449` | `W5` | `T45` | `ECW5_049` | `FALSIFIED_MHC_LONG_RANGE_LD_CONFOUNDED_MR_FIREWALL` | `HLA-DRB1, IL2RA, BTK, OAS1` |
| `jMolPSY459` | `W5` | `T46` | `ECW5_059` | `FALSIFIED_LTL_TISSUE_MISMATCH_AND_BLOOD_CONFOUNDING` | `CDKN2A, TERT, GDF15, MTOR` |
| `jMolPSY469` | `W5` | `T47` | `ECW5_069` | `FALSIFIED_STATIN_COGNITIVE_OBSERVATIONAL_CONFOUNDING` | `HMGCR` |
| `jMolPSY479` | `W5` | `T48` | `ECW5_079` | `FALSIFIED_CTD_LITERATURE_CURATION_ASCERTAINMENT_BIAS` | `TP53, TNF, IL6, VEGFA` |
| `jMolPSY489` | `W5` | `T49` | `ECW5_089` | `FALSIFIED_AAV_DRG_HEPATOTOXICITY_AND_ARIA_EXCLUSION_GATE` | `C3, C5, APOE` |
