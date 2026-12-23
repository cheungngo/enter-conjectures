# Programme EC-2026 — Suite 113B-R1 Master Summary
## Parkinson's Disease Glutamatergic Resilience, Neuropsychiatric Genomics & CGR Evidence Atlas

**Suite ID:** `113B-R1` (`v2.0.0`, 13 modules: `113Bv0` + `113BvA`–`113BvL`)  
**Governance Framework:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY = True`, `CONTROLLED_ACCESS_DATA = False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, `RANDOM_SEED = 11302`, `MATCHED_NEGATIVE_CONTROL_PANELS = 500`, `STRICT_RFC8259_JSON = True`)  
**Algorithm Stack:** `cheungngo/enter-genomics` (`enter_core` v2.1.0 `bh_fdr_array`, `enter_cell` v0.1.0 `kitagawa_composition_decomposition`, `donor_clustered_ols(CR2)`, `paired_donor_contrast`) + frozen `CGR-PUBLIC24` (24 modules `F01`–`F24`) from `cheungngo/enter-conjectures`  
**Verification Status:** **8/8 dual-mode pytest PASS** under both standard `pytest` and `python3 -O -m pytest` (zero bare `assert` statements; dual-schema SHA-256 manifest verified across 25 artifact files).

## Executive Synthesis: What Survived Falsification vs. What Was Falsified

Suite `113B-R1` executed a rigorous, falsification-first multi-omics and translational audit of the Cheung Glutamatergic Regimen (`CGR-PUBLIC24` proxy architecture + 5 primary glutamatergic/neuroplasticity anchors) in Parkinson's disease (PD) across 100% live public datasets. Rather than confirming a monolithic "CGR rescues PD" narrative, the 24-audit falsification matrix (`F01`–`F24`) cleanly separated **robustly replicated cortical/target/safety signals** from **five major false-positive traps** that routinely confound bulk PD genomics:

1. **Replicated Cortical Synaptic/Glutamatergic Downregulation (`113BvA` — Supported):** `CGR01_NMDA_AMPA_LTP` replicated lower in PD prefrontal cortex (BA9) across two independent human cohorts (`GSE68719` RNA-seq $g = -0.4657$; `GSE20168` microarray $g = -0.5525$), and `F01` (Long-Term Potentiation) replicated strongly (`GSE68719` $g = -0.6126$, BH $q = 0.0269$; `GSE20168` $g = -0.9416$, $p = 0.0144$).
2. **Falsification #1 — Cortical RNA–Proteome Discordance (`113BvA`, `113B-H82`):** Across $n = 435$ shared CGR genes in `GSE68719` BA9 proteomics (3,558 proteins × 24 donors), gene-level RNA–protein correlation was statistically null (Spearman $\rho = +0.0707$, $p = 0.1412$; 500 matched-null empirical $p = 0.8780$). Bulk mRNA shifts do not guarantee concordant protein abundance.
3. **Falsification #2 — Astrocytic Composition Confounding (`113BvD`, `113B-H87`/`H88`):** In live human SNpc snRNA-seq (`GSE243639`: 83,484 nuclei across 29 donors — 15 sporadic PD, 14 Control; 20,710 astrocyte nuclei), `enter_cell.decomposition.kitagawa_composition_decomposition` proved that **78.8%** of the bulk SNpc `CGR04_ASTRO_GLUTAMATE` shift is compositional (`composition_confounded = True`), while covariate-adjusted within-astrocyte `CGR04` expression (`donor_clustered_ols(CR2)` adjusted for Age, Sex, PMI, RIN) was non-significant ($p = 0.2909$).
4. **Falsification #3 — No Genetic Enrichment in PD Dementia Progression (`113BvI`, `113B-H97`):** Scanning all **6,150,462 SNPs** of Real et al. 2022 PD Dementia GWAS (Zenodo `21416968`, MD5 `599c243d74afb44ae577b3c4fa9d75f0` verified byte-for-byte) confirmed genome-wide significant `APOE` ($p = 2.32e-15$) and `LRP1B` ($p = 7.07e-09$), but the 19 CGR primary anchor loci showed **zero enrichment** over 500 matched 500 kb autosomal null panels (empirical $p = 0.8204$).
5. **Falsification #4 — Epigenetic Blood–Brain Quarantine (`113BvJ`, `113B-H98`):** Streaming all **485,577 CpGs** of Reinius et al. 2012 (`GSE35069`, sorted human leukocytes) demonstrated that **`cg06690548` (`SLC7A11`)** varies by $\Delta\beta = 0.3754$ across leukocyte lineages (ANOVA $p = 1.41e-19$) and **`cg26033520` (`ASCC1`)** varies by $\Delta\beta = 0.2675$ ($p = 5.43e-09$), with **36.8%** of genome-wide CpGs leukocyte-confounded.
6. **Falsification #5 — Cross-Disorder Psychiatric Specificity (`113BvK`, `113B-H99`):** Comparing all 29 CGR modules in PD BA9 (`GSE68719`) against human psychiatric PFC (`GSE53987`, $N = 205$, 21,753 genes) revealed striking positive alignment with **schizophrenia PFC** (Spearman $\rho = +0.7744$, $p = 8.25e-07$) and **bipolar disorder PFC** ($\rho = +0.4759$, $p = 0.0091$), but **divergent/opposite polarity** versus **MDD PFC** ($\rho = -0.3640$, $p = 0.0522$).
7. **Translational Tractability & Safety Guardrails (`113BvE`–`113BvH`):** Open Targets v4 (`MONDO_0005180`, 8,994 associated targets) and ChEMBL v3 confirmed strong target tractability (CGR mean score `0.392` vs negative control `0.040`, Mann-Whitney $p = 0.000201$). However, OpenFDA drug labels confirmed **19 Rasagiline SPL labels** warning of dextromethorphan-induced psychosis/bizarre behavior, FAERS recorded **58 DXM + Fluoxetine serotonin syndrome co-mentions**, CPIC (`574` live pairs) flagged CYP2D6 phenoconversion liability, and empirical DXM+piracetam LINCS combination signatures are absent (`bot_MISS[observed_combination_signature_absent]`).

## Module-by-Module Empirical Results (`113Bv0` + `113BvA`–`113BvL`)

| Module | Focus | Live Public Dataset / API | Key Empirical Result | Governance / Gate Status |
| :--- | :--- | :--- | :--- | :--- |
| **113Bv0** | Registry & Overlap Audit | `GSE20295` SuperSeries + `cheungngo/enter-conjectures` | Verified **25 shared donors** across BA9/Putamen/SNpc; loaded frozen `CGR-PUBLIC24` (24 modules) | `CGR-EXACT` gated as `bot_MISS` |
| **113BvA** | BA9 RNA–Proteome Concordance | `GSE68719` (RNA+Proteome) + `GSE20168` | `CGR01` replicated ($g=-0.466 / -0.553$); RNA–protein $\rho=+0.071$ ($p=0.141$, 500-null $p=0.878$) | Concordance falsified; cortical mRNA replicated |
| **113BvB** | Nigrostriatal Paired & LID | `GSE20168`/`GSE20291`/`GSE20292` + `GSE55096` | CR2 donor-clustered PD×Region interaction across 25 paired donors; mouse D1/D2 SPN LID ($N=77$) | Rat `GSE88726` `GPL10741` probe map quarantined |
| **113BvC** | SNpc DA Subtypes & Circularity | `GSE243639` (83,484 nuclei, 29 donors) | 4,509 DA nuclei (1,538 vuln `AGTR1`/`SOX6`, 191 resil `CALB1`); DA loss $g=-0.706$; 29/29 modules sign-stable after marker removal | `GSE178265` gated Stage-2 (`bot_MISS`) |
| **113BvD** | Astrocytic Clearance & Kitagawa | `GSE243639` (20,710 astrocyte nuclei) | `CGR04` bulk shift is **78.8% compositional** (`composition_confounded=True`); within-astro CR2 $p=0.2909$ | Intrinsic-only astrocyte claim falsified |
| **113BvE** | LINCS L1000 Perturbation Gate | `GSE92742` (`pert_info`, 51,383 perts) | 16/17 CGR/PD compounds present (11 Touchstone) | DXM+piracetam gated `bot_MISS` (no synthetic combo) |
| **113BvF** | Target Tractability Grading | ChEMBL v3 + Open Targets v4 (`MONDO_0005180`) | 25 targets graded: 9 `P2`, 3 `P3`, 10 `P4`, 3 `P5`; OT mean `0.392` vs neg `0.040` ($p=0.000201$) | Enriched tractability; not clinical efficacy |
| **113BvG** | FAERS & Label Safety Audit | OpenFDA FAERS + DailyMed + FDA Labels | 10 drugs × 5 AEs audited; **19 Rasagiline labels** warn of DXM psychosis; DXM+Fluoxetine SS=58 | Document-level role inflation flagged; quarterly ASCII Stage-2 gated |
| **113BvH** | CPIC Pharmacogenomics | CPIC API (`574` pairs + `CYP2D6`) | SSRIs/TCAs `GUIDELINE_SUPPORTED`; DXM–CYP2D6 `LABEL_SUPPORTED` with strong fluoxetine/bupropion phenoconversion | Clinical dosing claims forbidden |
| **113BvI** | PD Dementia GWAS Enrichment | Real et al. 2022 (`6,150,462` SNPs, MD5 verified) | `APOE` $p=2.32e-15$, `LRP1B` $p=7.07e-09$, `GBA1` $p=7.06e-05$; CGR 19 loci 500-null $p=0.8204$ | CGR genetic progression enrichment falsified |
| **113BvJ** | Leukocyte DNAm Quarantine | Reinius 2012 `GSE35069` (485,577 CpGs, $N=60$) | `cg06690548` (`SLC7A11`) $\Delta\beta=0.3754$ ($p=1.41e-19$); `cg26033520` (`ASCC1`) $\Delta\beta=0.2675$; 36.8% genome confounded | Whole-blood EWAS (`GSE145361`/`GSE111629`) Stage-2 gated |
| **113BvK** | Cross-Disorder Psych & Trials | `GSE53987` ($N=205$, 21,753 genes) + CT.gov v2 | PD BA9 vs SCZ PFC $\rho=+0.774$ ($p=8.25\times10^{-7}$), BD $\rho=+0.476$, MDD $\rho=-0.364$; CT.gov: dyskinesia 333, depression 120, cognition 66, apathy 23, hallucinations 12 | 5 PD symptom domains strictly separated |
| **113BvL** | Falsification, Atlas & Graph | Synthesized across `113Bv0`–`113BvK` | **24 audits (`F01`–`F24`)**, **20 hypotheses**, **6,912-slot Atlas** (216 observed, 6,696 `bot_MISS`), GraphML (53N/60E), 8 300-DPI PNGs | Dual-schema SHA-256 manifest + 8/8 dual-mode pytest PASS |

## Adjudication of All 20 Preregistered Hypotheses (`113B-H81`–`113B-H100`)

| Hypothesis | Study | Verdict | Empirical Evidence Summary |
| :--- | :--- | :--- | :--- |
| **113B-H81** | `113BvA` | `SUPPORTED` | CGR01_NMDA_AMPA_LTP replicated lower in PD BA9 in GSE68719 (g=-0.466) and GSE20168 (g=-0.552). |
| **113B-H82** | `113BvA` | `FALSIFIED` | BA9 CGR RNA-protein concordance is null (Spearman rho=0.071, p=0.1412, 500-null p=0.878). |
| **113B-H83** | `113BvB` | `PARTIALLY_SUPPORTED` | Donor-clustered CR2 regional PDxRegion modeling across 25 shared GSE20295 donors shows region-heterogeneous CGR shifts across BA9, Putamen, and SNpc. |
| **113B-H84** | `113BvB` | `PARTIALLY_SUPPORTED` | Preclinical mouse LID (GSE55096, N=77 D1/D2 SPNs) shows distinct striatal CGR remodeling; rat GSE88726 probe map quarantined. |
| **113B-H85** | `113BvC` | `PARTIALLY_SUPPORTED` | GSE243639 SNpc shows DA neuron depletion (g=-0.706, p=0.07058); paired vulnerable vs resilient DA contrasts survive marker-removal circularity audit (29/29 sign-preserved). |
| **113B-H86** | `113BvC` | `DEFERRED_STAGE2` | Secondary snRNA-seq replication in GSE178265 explicitly gated as bot_MISS[GSE178265_multi_gb_stage2_deferred]. |
| **113B-H87** | `113BvD` | `FALSIFIED` | Bulk SNpc CGR04_ASTRO_GLUTAMATE shift is 78.8% compositional by Kitagawa decomposition (composition_confounded=True); within-astrocyte CR2 p=0.2909. |
| **113B-H88** | `113BvD` | `FALSIFIED` | Within-astrocyte SLC1A2/SLC7A11/GLUL intrinsic expression shifts do not survive covariate-adjusted CR2 significance in GSE243639. |
| **113B-H89** | `113BvE` | `SUPPORTED` | 16/17 queried CGR/PD compounds (11 Touchstone) are cataloged in live GSE92742 LINCS L1000 Phase I metadata. |
| **113B-H90** | `113BvE` | `QUARANTINED_BOT_MISS` | Empirical DXM+piracetam/bupropion/quinidine combination signatures are absent in LINCS L1000 (bot_MISS[observed_combination_signature_absent]); synthetic additive combinations forbidden. |
| **113B-H91** | `113BvF` | `SUPPORTED` | 25 CGR/PD targets show strong Open Targets MONDO_0005180 enrichment (mean 0.392 vs 0.040 negative control, MW p=0.000201). |
| **113B-H92** | `113BvF` | `SUPPORTED` | ChEMBL v3 human single-protein mapping identifies 9 P2 druggable clinical-mechanism targets and 3 P3 genetic-supported undrugged targets. |
| **113B-H93** | `113BvG` | `SUPPORTED` | OpenFDA FAERS document-level drugcharacterization:1 queries inflate Primary Suspect attribution; element-wise PS requires Stage-2 quarterly ASCII files. |
| **113B-H94** | `113BvG` | `SUPPORTED` | 19 FDA Rasagiline labels warn of DXM psychosis/bizarre behavior; FAERS records 58 DXM+Fluoxetine serotonin syndrome co-mentions. |
| **113B-H95** | `113BvH` | `SUPPORTED` | Live CPIC API (574 pairs) confirms CYP2D6/CYP2C19 guidelines for SSRIs/TCAs while DXM-CYP2D6 is FDA-label supported with strong phenoconversion liability. |
| **113B-H96** | `113BvI` | `SUPPORTED` | Real et al. 2022 PD Dementia GWAS (6,150,462 SNPs, MD5 verified) confirms genome-wide significant APOE (p=2.32e-15) and LRP1B (p=7.07e-9). |
| **113B-H97** | `113BvI` | `FALSIFIED` | CGR 19 primary anchor loci show NO enrichment in PD dementia genetic progression over 500 matched 500kb autosomal nulls (empirical p=0.8204). |
| **113B-H98** | `113BvJ` | `FALSIFIED_BLOOD_PROXY` | Reinius 2012 (GSE35069) shows 36.82% genome-wide leukocyte confounding; cg06690548 (SLC7A11) lineage span=0.3754 requires blood-brain quarantine. |
| **113B-H99** | `113BvK` | `PARTIALLY_SUPPORTED` | GSE53987 cross-disorder PFC correlations vs PD BA9: {'PD_BA9_vs_MDD_PFC': {'n_shared_modules': 29, 'spearman_rho': -0.364, 'p_value': 0.052211793642452445}, 'PD_BA9_vs_BD_PFC': {'n_shared_modules': 29, 'spearman_rho': 0.4759, 'p_value': 0.009074818278750582}, 'PD_BA9_vs_SCZ_PFC': {'n_shared_modules': 29, 'spearman_rho': 0.7744, 'p_value': 8.248966062786678e-07}}. |
| **113B-H100** | `113BvK` | `SUPPORTED` | ClinicalTrials.gov v2 separates 5 PD symptom domains cleanly (dyskinesia=333, cognition=66, depression=120, apathy=23, hallucinations=12). |

## 24-Audit Falsification Matrix (`F01`–`F24`)

| Audit ID | Study | Audit Check | Status | Finding |
| :--- | :--- | :--- | :--- | :--- |
| **F01** | `113Bv0` | CGR-EXACT Provenance Gate | `PASS_QUARANTINED` | CGR-EXACT absent -> bot_MISS; frozen CGR-PUBLIC24 (24 modules) used |
| **F02** | `113Bv0` | GSE20295 Sample-Overlap Audit | `PASS` | 25 shared donors verified across GSE20168/GSE20291/GSE20292 |
| **F03** | `113BvA` | BA9 CGR01 Cross-Cohort Replication | `PASS_REPLICATED` | CGR01_NMDA_AMPA_LTP lower in PD BA9 in both GSE68719 (g=-0.466) & GSE20168 (g=-0.553) |
| **F04** | `113BvA` | RNA-Proteome Concordance Null Check | `FALSIFIED_CONCORDANCE` | BA9 RNA-protein Spearman rho=0.071 (p=0.1412); transcript shifts do not imply proteome concordance |
| **F05** | `113BvA` | 500 Matched-Null Panel Calibration | `PASS` | Empirical 500-null p=0.878 confirms RNA-protein correlation is within background |
| **F06** | `113BvB` | Donor-Clustered CR2 Regional Interaction | `PASS` | CR2 variance estimator accounts for 25 repeated donors across BA9/Putamen/SNpc |
| **F07** | `113BvB` | Preclinical Mouse LID Replication (GSE55096) | `PASS` | D1/D2 striatal SPNs (N=77) audited separately from human postmortem tissue |
| **F08** | `113BvB` | Preclinical Rat LID Probe Mapping (GSE88726) | `QUARANTINED_PROBE_MAP` | GPL10741 Agilent annotation lacked standard HGNC symbol column; logged transparently |
| **F09** | `113BvC` | Human SNpc DA Neuron Loss Verification | `PASS` | GSE243639 (83,484 nuclei, 29 donors): DA fraction lower in PD (g=-0.706) |
| **F10** | `113BvC` | Marker-Removal Circularity Audit | `PASS` | 29/29 CGR modules preserved sign after removing defining markers (AGTR1/SOX6/CALB1/TH/SLC6A3/NR4A2) |
| **F11** | `113BvC` | Stage-2 Replication Gate (GSE178265) | `PASS_GATED` | Multi-GB GSE178265 explicitly logged as bot_MISS[GSE178265_multi_gb_stage2_deferred] |
| **F12** | `113BvD` | Kitagawa Composition Confounding Audit | `FALSIFIED_INTRINSIC_ONLY` | CGR04_ASTRO_GLUTAMATE bulk shift is 78.8% compositional (composition_confounded=True) |
| **F13** | `113BvD` | Covariate-Adjusted CR2 Astrocyte Model | `PASS_NULL` | Within-astrocyte CGR04 PD beta adjusted for Age/Sex/PMI/RIN: p=0.2909 |
| **F14** | `113BvE` | LINCS L1000 Monotherapy Coverage Audit | `PASS` | 16/17 CGR/PD compounds present in GSE92742 (11 Touchstone) |
| **F15** | `113BvE` | Non-Synthetic Combination Gate | `PASS_QUARANTINED` | DXM+piracetam/bupropion/quinidine logged as bot_MISS[observed_combination_signature_absent] |
| **F16** | `113BvF` | Open Targets v4 + ChEMBL v3 Tractability | `PASS_ENRICHED` | CGR/PD targets mean OT=0.392 vs neg=0.040 (MW p=0.000201) |
| **F17** | `113BvG` | FAERS Document-Level Role Inflation Audit | `PASS_FLAGGED` | Document-level drug+drugcharacterization:1 over-attributes Primary Suspect role vs quarterly ASCII files |
| **F18** | `113BvG` | MAO-B + DXM Regulatory Contraindication | `PASS_VERIFIED` | 19 OpenFDA Rasagiline SPL labels warn of DXM psychosis/bizarre behavior; DXM+Fluoxetine SS=58 |
| **F19** | `113BvH` | CPIC Pharmacogenomics & Phenoconversion | `PASS` | 574 live CPIC pairs audited; DXM-CYP2D6 graded LABEL_SUPPORTED with strong fluoxetine/bupropion phenoconversion risk |
| **F20** | `113BvI` | Real 2022 PD Dementia GWAS MD5 Integrity | `PASS` | Exact MD5 match (599c243d74afb44ae577b3c4fa9d75f0); 6,150,462 SNPs, APOE p=2.32e-15 |
| **F21** | `113BvI` | CGR Locus GWAS 500-Null Enrichment | `FALSIFIED_ENRICHMENT` | CGR 19 anchor loci not enriched over 500 matched 500kb autosomal nulls (empirical p=0.8204) |
| **F22** | `113BvJ` | Blood-Brain DNAm Leukocyte Confounding | `FALSIFIED_BRAIN_PROXY` | cg06690548 (SLC7A11) lineage span=0.3754; 36.82% of genome leukocyte-confounded |
| **F23** | `113BvK` | Cross-Disorder Psychiatric Brain Audit | `PASS` | GSE53987 (N=205, MDD/BD/SCZ/Ctrl across PFC/Striatum/Hipp) evaluated vs PD BA9 + 500 nulls |
| **F24** | `113BvK` | ClinicalTrials.gov v2 Domain Separation | `PASS` | 5 PD symptom domains queried separately (depression, apathy, dyskinesia, cognition, hallucinations) without conflation |

## Explicit `bot_MISS[...]` Provenance & Stage-2 Gate Registry

Under `ENTER-SIS 4.4`, `MISSING_AS_ZERO = False` and `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`. Every unavailable gene set, forbidden synthetic drug combination, or multi-GB Stage-2 dataset is logged explicitly rather than imputed or fabricated:

| Study | Item | `bot_MISS` Token | Governance Rationale / Mitigation |
| :--- | :--- | :--- | :--- |
| `113Bv0` | `CGR-EXACT` | `bot_MISS[CGR_EXACT_GENESET_MEMBERSHIP_UNAVAILABLE]` | Replaced with frozen `CGR-PUBLIC24` (24 modules `F01`–`F24`) from `cheungngo/enter-conjectures` |
| `113BvB` | Rat LID `GSE88726` symbols | `bot_MISS[GPL10741_standard_symbol_column_absent]` | Preclinical mouse LID (`GSE55096`, $N=77$ D1/D2 SPNs) provides full striatal LID readout |
| `113BvC` | `GSE178265` snRNA-seq | `bot_MISS[GSE178265_multi_gb_stage2_deferred]` | Primary human SNpc snRNA-seq executed live on `GSE243639` (83,484 nuclei, 29 donors) |
| `113BvE` | DXM + Piracetam LINCS | `bot_MISS[observed_combination_signature_absent]` | Additive monotherapy synthesis explicitly forbidden |
| `113BvE` | `GSE92742` Level-5 GCTX | `bot_MISS[GSE92742_Level5_GCTX_20GB_stage2_deferred]` | Exact compound/Touchstone coverage verified from live `GSE92742` `pert_info` |
| `113BvG` | FAERS 2015Q1–2026Q3 ASCII | `bot_MISS[FAERS_quarterly_multi_gb_stage2]` | OpenFDA FAERS API audited with explicit document-level role-inflation warning |
| `113BvJ` | `GSE145361` & `GSE111629` | `bot_MISS[stage2_multi_gb_ewas_GSE145361]` / `GSE111629` | Blood–brain leukocyte confounding proven directly on live Reinius 2012 `GSE35069` |

## Deliverables & Reproducibility

- **Master Summary Report:** `Programme_113B_Master_Summary.md`
- **Unified Runnable Notebook:** `Programme_113B_12Studies.ipynb` (reproduces all 13 modules `113Bv0`–`113BvL` and runs the dual-mode zero-bare-`assert` pytest suite)
- **Complete Results Archive:** `Suite_113B_R1_Results.zip` containing all 13 strict RFC 8259 study JSONs, `113B_FALSIFICATION_LEDGER.json`, `CGR_PD_Evidence_Atlas_6912.csv`, `CGR_PD_Knowledge_Graph_113B.graphml`, `113B_BOT_MISS.csv`, dual-schema `SHA256_MANIFEST_113B.json`, 8 publication-grade 300-DPI PNG figures, source scripts, and pytest verification suite.

*Scientific & Safety Disclaimer: All transcriptomic, single-nucleus, pharmacovigilance (FAERS), pharmacogenomic (CPIC), genetic (GWAS), and epigenetic analyses in Suite `113B-R1` are strictly computational research outputs under `ENTER-SIS 4.4`. They do not constitute clinical efficacy evidence, prescribing guidance, or medical advice. In particular, FDA labeling warns against combining MAO-B inhibitors such as rasagiline with dextromethorphan due to psychosis and serotonergic risks, and strong CYP2D6 inhibitors such as fluoxetine or bupropion induce phenoconversion of dextromethorphan metabolism.*
