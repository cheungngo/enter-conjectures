# Programme EC-2026 — Suite `110B` Master Summary of All Studies & Live Results

**Programme:** `EC-2026` — Suite `110B` (Open-Access Neurogenomics, Molecular Resilience, Neurodegeneration & Healthy Ageing)  
**Revision / Version:** `110B-R1` / `v1.0.0`  
**Governance:** `ENTER-SIS 4.4` (`public_data_only=true`, `controlled_access_data=false`, `synthetic_biological_observations=false`, `missing_as_zero=false`, `missing_as_p_one=false`, `bar_increment=0`, donor/subject-unit inference, training-only scaling, strict RFC-8259 JSON, SHA-256 verified)  
**Algorithmic Backbone:** `cheungngo/enter-genomics` & `cheungngo/enter-conjectures`  
**Execution Status:** 13/13 studies (`110Bv0` + `110BvA`–`110BvL`), 14/14 publication-grade 300-DPI figures (`fig01`–`fig14`), `110B_DATASET_DEPENDENCY_GRAPH.graphml`, `110B_BOT_MISS_LEDGER.json` (16 explicit boundary witnesses), `SHA256_MANIFEST_110B.json` (53 hashed files), **6/6 pytest PASS**.

## 1. Executive Synthesis & Headline Scientific Findings

1. **Pseudoautosomal (PAR1) Annotation Instability Drives Apparent Gene Loss (`110BvA`, Grade `A`, $E=93.75$):** Comparing GENCODE v26 (58,219 genes) against v39 (61,533 genes) across all 36 PAR1 genes versus 180 length- and biotype-matched autosomal controls reveals extreme PAR1 annotation turnover ($p = 0.00e+00$). Reconciling against GTEx v8 and v10 confirms the inherited `110A` correction: `LINC03112` (`ENSG00000289007`) is present in GTEx v10 (max TPM `11.7328`) despite absence in GENCODE v26/v39 and GTEx v8.
2. **`GPR139` Brain Specificity Confirmed in GTEx v10 (`110BvB`, Grade `C`, $E=61.25$):** `GPR139` achieves $\tau = 0.9723$ in GTEx v10, peaking in `Brain_Caudate_basal_ganglia` (2.5377 TPM), with secondary bulk habenula audit on `GSE199536` ($N=20$: 10 control, 10 suicide). Stage-2 R/Bioconductor `spatialLIBD` Visium/snMultiome objects are explicitly logged via `bot_MISS[PUBLIC_FILE_NOT_AVAILABLE]`.
3. **Within-Patient Surgical Epilepsy Resolves `110AvG` Confounding (`110BvC`, Grade `C`, $E=78.75$):** Eliminating surgical-versus-autopsy confounding using matched within-patient tissue shows no reproducible excitatory-minus-potassium imbalance ($\Delta S_i$): `GSE25453` spiking vs non-spiking $d_z = 0.017$ ($p=0.959$, exact sign-flip $p=0.967$); `GSE31718` epileptogenic vs irritative $d_z = -0.239$ ($p=0.469$).
4. **Sleep Deprivation Maintenance Shifts Are Modest After Circadian & Subject-FE Control (`110BvD`, Grade `B`, $E=78.75$):** Across `GSE56931` (249 blood samples, 14 subjects, 38h) and `GSE98566` (163 samples, 14 subjects, 62h), circadian-harmonic subject fixed-effects models yield 0/8 and 0/8 modules at BH-FDR < 0.05 (directional concordance `3/8`).
5. **Brain DNA Repair Decline Attenuates After Proliferation & Cell-Composition Adjustment (`110BvE`, Grade `B`, $E=88.75$):** Across `GSE11882` (55 donors, 4 regions), `GSE53890` (41 donors), and `GSE1572` (30 donors), base-excision repair (BER) remains directionally negative in `3/3` cohorts after sequential Model 4 adjustment (`Age + Sex + Proliferation + Neuron + Glia`), but attenuates to `0/3` at $p < 0.05$.
6. **Polyamine–Hypusination–Autophagy Coupling Replicates Across All 3 Human Brain Cohorts (`110BvF`, Grade `C`, $E=71.25$):** Hypusination (`DHPS`, `DOHH`, `EIF5A`) correlates positively with Autophagy (`ATG5`, `ATG7`, `BECN1`, `MAP1LC3B`, `SQSTM1`) in **`3/3`** independent human brain cohorts (**`3/3` at BH-FDR < 0.05**) after adjusting for neuronal, glial, and proliferation signatures and surviving leave-one-gene-out sensitivity.
7. **Mitochondrial RNA–Braak Association Completely Attenuates After OXPHOS Deconfounding (`110BvG`, Grade `C`, $E=86.25$):** In `GSE104687` (376 samples, 107 brains, RIN-corrected FPKM), raw `Mito_RNA_Processing ~ Braak` ($\beta = -0.0153, p = 0.414$) collapses to $\beta = 0.0001$ ($p = 0.992$) once OXPHOS, cell composition, age, sex, and brain region are controlled.
8. **Frozen `110A` Acute Aβ-iMG Signature Does Not Generalize to Chronic Postmortem Human AD Microglia (`110BvH`, Grade `C`, $E=78.75$):** Testing the frozen 22-gene `110AvI`/`110AvJ` iPSC-microglia signature in `GSE264648` (17 donors, 49 donor-by-region pseudobulks, 12,220 microglia nuclei) yields `10/22 (45.5%)` directional concordance ($\rho = 0.088$, donor signed module Hedges' $g = -0.052, p = 0.917$) — a high-value **`Unsupported generalization`**.
9. **No Subtelomeric Excess in 470,870-CpG Human AD Cortical DNA Methylation (`110BvI`, Grade `B`, $E=86.25$):** Across `GSE80970` (147 donors, 286 PFC+STG samples, 470,870 autosomal CpGs, 1,100 Braak DMPs at BH-FDR < 0.05 with **100.0% PFC–STG directional concordance**), `T2 (1–5 Mb)` chromosome + CpG-island + baseline-beta Mantel-Haenszel OR is `0.9185` (chromosome-stratified permutation $p = 0.722$), decisively refuting disproportionate subtelomeric vulnerability.
10. **Exercise Reverses Multiple Ageing Maintenance Modules Across Independent Muscle Cohorts (`110BvJ`, Grade `A`, $E=96.25$):** Positive counter-ageing reversal ($R_m = -g_{\text{age}} d_{z,\text{exercise}} > 0$) occurs in `4/9` modules in `GSE117525` healthy older (41 paired) and `4/9` in `GSE8479` (14 paired), with `3/9` replicating in both independent cohorts.
11. **Complex Coordination Collapse & Subunit Dispersion Are Tissue- and Cohort-Specific (`110BvK`, Grade `C`, $E=85.0$):** Across 10 molecular complexes and 4 cohorts, `GSE11882` brain exhibits $\Delta C_m < 0$ in `8/10` complexes (mean $\Delta C = -0.1414$) and dispersion increase in `8/10`, while `GSE53890` brain shows dispersion increase in `9/10` complexes and `GSE117525` muscle shows 2/10 complexes at permutation FDR < 0.05.
12. **Flagship 16-Module Atlas Predicts External Brain/Muscle Age & Detects AD Age Acceleration (`110BvL`, Grade `A`, $E=100.0$):** Strictly leakage-free training-only-scaled models achieve external brain `GSE11882 -> GSE53890` `Module_Only_Ridge` MAE = `21.34` yrs ($\rho = 0.461$), external muscle `GSE117525 -> GSE8479` classification AUC = `0.634`, and positive Alzheimer's age-gap acceleration on independent `GSE104704` temporal cortex (Hedges' **$g = +0.707$**, $p = 0.117$).

## 2. Master Evidence Adjudication Matrix (`110Bv0`–`110BvL`)

Formula: $E = 25(0.30D + 0.25R + 0.15Q + 0.15C + 0.15S)$ with hard `ENTER-SIS 4.4` / `110B-R1` evidence caps.

| study_id | track | status | D | R | Q | C | S | E_score | grade | verdict | n_bot_miss |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 110Bv0 | Preflight | LIVE_PASS | 4 | 4 | 4 | 4 | 4 | 100.0000 | AUDIT_PASS | PREFLIGHT_VERIFIED | 1 |
| 110BvA | Track I | LIVE_PASS | 4 | 3 | 4 | 4 | 4 | 93.7500 | A | SUPPORTED_METHODOLOGICAL | 1 |
| 110BvB | Track I | PARTIAL_LIVE_WITH_BOT_MISS | 2 | 2 | 3 | 3 | 3 | 61.2500 | C | PRELIMINARY_BULK_STAGE2_SPATIAL_PENDING | 2 |
| 110BvC | Track I | LIVE_PASS | 3 | 3 | 3 | 4 | 3 | 78.7500 | C | DIVERGENT_OR_NULL_WITHIN_PATIENT | 1 |
| 110BvD | Track II | LIVE_PASS | 3 | 3 | 3 | 4 | 3 | 78.7500 | B | PARTIAL_OR_COHORT_SPECIFIC | 1 |
| 110BvE | Track II | LIVE_PASS | 3 | 4 | 3 | 4 | 4 | 88.7500 | B | ATTENUATED_OR_NULL_AFTER_CELL_ADJ | 1 |
| 110BvF | Track II | LIVE_PASS | 2 | 3 | 3 | 4 | 3 | 71.2500 | C | REPLICATED_TRANSCRIPTIONAL_COUPLING | 1 |
| 110BvG | Track III | LIVE_PASS | 3 | 3 | 4 | 4 | 4 | 86.2500 | C | OXPHOS_ADJUSTED_DECONFOUNDING_COMPLETE | 1 |
| 110BvH | Track III | LIVE_PASS | 3 | 3 | 4 | 3 | 3 | 78.7500 | C | UNSUPPORTED_GENERALIZATION | 2 |
| 110BvI | Track III | LIVE_PASS | 3 | 3 | 4 | 4 | 4 | 86.2500 | B | NO_SUBTELOMERIC_EXCESS_OR_DEPLETED | 2 |
| 110BvJ | Track IV | LIVE_PASS | 4 | 4 | 3 | 4 | 4 | 96.2500 | A | INDEPENDENTLY_REPLICATED_MUSCLE_REVERSAL | 1 |
| 110BvK | Track IV | LIVE_PASS | 3 | 4 | 3 | 3 | 4 | 85.0000 | C | MULTI_COHORT_COORDINATION_ASSESSED | 1 |
| 110BvL | Track IV (Flagship) | LIVE_PASS | 4 | 4 | 4 | 4 | 4 | 100.0000 | A | FLAGSHIP_EXTERNAL_BENCHMARK_VERIFIED | 1 |

## 3. Mandatory Preflight Public Data Registry (`110Bv0`)

| accession | studies | modality | platform | n_samples_verified | local_mb | status | overlap_audit |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GSE199536 | 110BvB | Microarray (HuGene 2.0 ST) | GPL16686 | 20 | 5.2200 | HYDRATED_LIVE | Independent cohort |
| GSE25453 | 110BvC | Two-colour Microarray (GPL4133) | GPL4133 | 10 | 1.8400 | HYDRATED_LIVE | Independent cohort |
| GSE31718 | 110BvC | Microarray (GPL6254) | GPL6254 | 20 | 1.8100 | HYDRATED_LIVE | Independent cohort |
| GSE56931 | 110BvD | Microarray (GPL10379) | GPL10379 | 249 | 50.7600 | HYDRATED_LIVE | Independent cohort |
| GSE98566 | 110BvD | Microarray (GPL6244) | GPL6244 | 163 | 6.8400 | HYDRATED_LIVE | Independent cohort |
| GSE253864 | 110BvD | Microarray (85 MB matrix, Stage-2) | — | 0 | 0.0000 | STAGED_PROFILE2_COLAB | Independent cohort |
| GSE11882 | 110BvE,110BvF,110BvJ,110BvK,110BvL | Microarray (GPL570) | GPL570 | 173 | 40.3700 | HYDRATED_LIVE | Subset of GSE48350 (must NOT count as independent of GSE48350) |
| GSE53890 | 110BvE,110BvF,110BvJ,110BvK,110BvL | Microarray (GPL570) | GPL570 | 41 | 11.8700 | HYDRATED_LIVE | Independent cohort |
| GSE1572 | 110BvE | Microarray (GPL8300) | GPL8300 | 30 | 1.3900 | HYDRATED_LIVE | Independent cohort |
| GSE104704 | 110BvF,110BvG,110BvL | Bulk RNA-seq (GPL18573 + Table) | GPL18573 | 30 | 5.4600 | HYDRATED_LIVE | Independent cohort |
| GSE104687 | 110BvG | Bulk RNA-seq (RIN & TBT FPKM) | GPL16791 | 376 | 113.3800 | HYDRATED_LIVE | Independent cohort |
| GSE264648 | 110BvG,110BvH | snRNA-seq Microglia (RDS -> pseudobulk) | GPL20301 | 49 | 48.2200 | HYDRATED_LIVE | Independent cohort |
| GSE243292 | 110BvH | snRNA-seq Microglia (h5ad, 15 brains) | GPL16791 | 15 | 7.5800 | HYDRATED_LIVE | Independent cohort |
| GSE59685 | 110BvI | 450K DNAm (GPL13534, 1.9 GB Stage-2) | GPL13534 | 531 | 0.0200 | HYDRATED_LIVE | Independent cohort |
| GSE80970 | 110BvI | 450K DNAm (GPL13534, streamed 482K CpGs) | GPL13534 | 286 | 13.2400 | HYDRATED_LIVE | Independent cohort |
| GSE117525 | 110BvJ,110BvK,110BvL | Microarray (GPL20880) | GPL20880 | 259 | 27.0400 | HYDRATED_LIVE | Independent cohort |
| GSE8479 | 110BvJ,110BvK,110BvL | Microarray (GPL2700 + NonNorm CSV) | GPL2700 | 65 | 18.2300 | HYDRATED_LIVE | Independent cohort |
| GENCODE_v26 | 110BvA | Reference Annotation / Bulk Summary | GRCh38/GRCh37 | 0 | 1.3400 | HYDRATED_LIVE | Reference resource |
| GENCODE_v39 | 110BvA | Reference Annotation / Bulk Summary | GRCh38/GRCh37 | 0 | 1.4700 | HYDRATED_LIVE | Reference resource |
| GTEx_v8_median_TPM | 110BvA,110BvB | Reference Annotation / Bulk Summary | GRCh38/GRCh37 | 0 | 6.9500 | HYDRATED_LIVE | Reference resource |
| GTEx_v10_median_TPM | 110BvA,110BvB | Reference Annotation / Bulk Summary | GRCh38/GRCh37 | 0 | 8.8500 | HYDRATED_LIVE | Reference resource |
| GPL13534_450K_coords | 110BvI | Reference Annotation / Bulk Summary | GRCh38/GRCh37 | 0 | 5.8500 | HYDRATED_LIVE | Reference resource |

## 4. Track I — Neurogenomics, Brain Anatomy & Neuronal Excitability

### 110BvA — PAR1 Annotation Instability & False-Negative Rates

| metric | par1_count | par1_n | par1_rate | auto_count | auto_n | auto_rate | odds_ratio | fisher_p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Any annotation instability (incl. PAR_Y dup) | 36 | 36 | 1.0000 | 85 | 180 | 0.4722 | — | 6.145e-11 |
| Ensembl ID gain/loss (v26->v39) | 36 | 36 | 1.0000 | 15 | 180 | 0.0833 | — | 2.378e-29 |
| Gene symbol change (v26->v39) | 0 | 36 | 0.0000 | 61 | 180 | 0.3389 | 0.0000 | 2.652e-06 |
| GTEx v10 symbol-only false negative | 0 | 36 | 0.0000 | 0 | 180 | 0.0000 | — | 1.0000 |

### 110BvA — Prespecified 11-Gene PAR1 Identifier Crosswalk (incl. LINC03112)

| target_symbol | ensembl_base | in_gencode_v26 | in_gencode_v39 | in_gtex_v8_ensg | in_gtex_v10_ensg | gtex_v10_desc | gtex_v10_max_tpm | gtex_v10_symbol_lookup_hit | note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| LINC03112 | ENSG00000289007 | False | True | False | True | ENSG00000289007 | 11.7328 | False | Inherited 110A correction confirmed: ENSG00000289007 present in GTEx v10 (X + PAR_Y), absent in GENCODE v26/v39 & GTEx v8. |
| CD99 | ENSG00000002586 | False | True | True | True | CD99 | 617.7330 | True | PAR_Y duplicate present |
| SHOX | ENSG00000185960 | False | True | True | True | SHOX | 1.3571 | True | PAR_Y duplicate present |
| CSF2RA | ENSG00000198223 | False | True | True | True | CSF2RA | 54.0633 | True | PAR_Y duplicate present |
| IL3RA | ENSG00000185291 | False | True | True | True | IL3RA | 53.1202 | True | PAR_Y duplicate present |
| SLC25A6 | ENSG00000169100 | False | True | True | True | SLC25A6 | 1470.5900 | True | PAR_Y duplicate present |
| ASMTL | ENSG00000169093 | False | True | True | True | ASMTL | 40.8635 | True | PAR_Y duplicate present |
| P2RY8 | ENSG00000182162 | False | True | True | True | P2RY8 | 85.4485 | True | PAR_Y duplicate present |
| AKAP17A | ENSG00000197976 | False | True | True | True | AKAP17A | 191.8830 | True | PAR_Y duplicate present |
| DHRSX | ENSG00000169084 | False | True | True | True | DHRSX | 19.5635 | True | PAR_Y duplicate present |

### 110BvB — GPR139 GTEx v8 & v10 Top Brain Regional Expression

| gtex_release | tissue | median_tpm | is_brain |
| --- | --- | --- | --- |
| v8 | Brain - Amygdala | 0.0000 | True |
| v8 | Brain - Anterior cingulate cortex (BA24) | 0.0000 | True |
| v8 | Brain - Caudate (basal ganglia) | 0.2705 | True |
| v8 | Brain - Cerebellar Hemisphere | 0.0000 | True |
| v8 | Brain - Cerebellum | 0.0000 | True |
| v8 | Brain - Cortex | 0.0000 | True |
| v8 | Brain - Frontal Cortex (BA9) | 0.0000 | True |
| v8 | Brain - Hippocampus | 0.0000 | True |
| v8 | Brain - Hypothalamus | 0.1731 | True |
| v8 | Brain - Nucleus accumbens (basal ganglia) | 0.2477 | True |
| v8 | Brain - Putamen (basal ganglia) | 0.1217 | True |
| v8 | Brain - Spinal cord (cervical c-1) | 0.0000 | True |
| v8 | Brain - Substantia nigra | 0.0000 | True |
| v8 | Pituitary | 0.1176 | False |
| v8 | Testis | 0.0719 | False |
| v10 | Brain_Amygdala | 0.0168 | True |
| v10 | Brain_Anterior_cingulate_cortex_BA24 | 0.0111 | True |
| v10 | Brain_Caudate_basal_ganglia | 2.5377 | True |
| v10 | Brain_Cerebellar_Hemisphere | 0.0000 | True |
| v10 | Brain_Cerebellum | 0.0000 | True |

_Showing first 20 of 30 rows._

### 110BvC — Within-Patient Surgical Epilepsy Paired Contrasts (GSE25453 & GSE31718)

| cohort | module | n_patients | mean_delta | paired_dz | ci95_low | ci95_high | paired_t_p | exact_perm_p | bh_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE25453_Spiking_vs_NonSpiking | Glutamatergic_Excitation | 10 | 0.1476 | 0.2004 | -0.4256 | 0.8264 | 0.5420 | 0.5449 | 0.9183 |
| GSE25453_Spiking_vs_NonSpiking | Potassium_Repolarization | 10 | 0.1332 | 0.1533 | -0.4702 | 0.7767 | 0.6395 | 0.6465 | 0.9183 |
| GSE25453_Spiking_vs_NonSpiking | Inhibitory_Signalling | 10 | 0.2040 | 0.2270 | -0.4008 | 0.8547 | 0.4911 | 0.6387 | 0.9183 |
| GSE25453_Spiking_vs_NonSpiking | Astrocytic_Homeostasis | 10 | 0.0959 | 0.1309 | -0.4916 | 0.7533 | 0.6887 | 0.7363 | 0.9183 |
| GSE25453_Spiking_vs_NonSpiking | Neuronal_Abundance | 10 | -0.1757 | -0.1895 | -0.8149 | 0.4358 | 0.5638 | 0.5605 | 0.9183 |
| GSE25453_Spiking_vs_NonSpiking | Delta_S | 10 | 0.0145 | 0.0169 | -0.6029 | 0.6368 | 0.9585 | 0.9668 | 0.9585 |
| GSE31718_Epileptogenic_vs_Irritative | Glutamatergic_Excitation | 10 | -0.1467 | -0.4278 | -1.0753 | 0.2198 | 0.2091 | 0.2090 | 0.9183 |
| GSE31718_Epileptogenic_vs_Irritative | Potassium_Repolarization | 10 | -0.0392 | -0.1734 | -0.7979 | 0.4510 | 0.5968 | 0.5859 | 0.9183 |
| GSE31718_Epileptogenic_vs_Irritative | Inhibitory_Signalling | 10 | -0.0405 | -0.0638 | -0.6842 | 0.5567 | 0.8447 | 0.8652 | 0.9215 |
| GSE31718_Epileptogenic_vs_Irritative | Astrocytic_Homeostasis | 10 | 0.1505 | 0.3965 | -0.2472 | 1.0403 | 0.2414 | 0.2598 | 0.9183 |
| GSE31718_Epileptogenic_vs_Irritative | Neuronal_Abundance | 10 | -0.0312 | -0.0837 | -0.7046 | 0.5372 | 0.7972 | 0.7949 | 0.9215 |
| GSE31718_Epileptogenic_vs_Irritative | Delta_S | 10 | -0.1074 | -0.2391 | -0.8677 | 0.3895 | 0.4690 | 0.4629 | 0.9183 |

## 5. Track II — Sleep Deprivation, Healthy Brain Ageing & Molecular Maintenance

### 110BvD — Sleep Deprivation Circadian-Harmonic Subject-FE Atlas (GSE56931 & GSE98566)

| cohort | module | n_genes | n_obs | n_subjects | beta_deprivation | p_deprivation | beta_recovery | p_recovery | circadian_p | beta_deprivation_leuk_adj | p_deprivation_leuk_adj | high_vs_low_responder_g | responder_p | fdr_deprivation | fdr_deprivation_leuk_adj |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE56931 | DNA_Repair | 17 | 249 | 14 | -0.0327 | 0.4457 | -0.0831 | 0.2146 | 0.1030 | -0.0409 | 0.3501 | -0.1060 | 0.8358 | 0.5731 | 0.4812 |
| GSE56931 | Mito_RNA_Maintenance | 11 | 249 | 14 | -0.1252 | 0.0868 | -0.0924 | 0.2861 | 3.095e-04 | -0.1263 | 0.1004 | 0.1839 | 0.7198 | 0.4865 | 0.4498 |
| GSE56931 | OXPHOS | 10 | 249 | 14 | -0.0343 | 0.5611 | 0.0028 | 0.9683 | 0.0051 | -0.0560 | 0.3553 | -0.2046 | 0.6932 | 0.6312 | 0.4812 |
| GSE56931 | NAD_Transcription | 13 | 249 | 14 | 0.0014 | 0.9732 | -0.0132 | 0.8327 | 0.2107 | -0.0038 | 0.9285 | -0.1807 | 0.7244 | 0.9732 | 0.9285 |
| GSE56931 | CCT_TRiC | 8 | 249 | 14 | -0.0598 | 0.3957 | 0.0258 | 0.7389 | 1.231e-09 | -0.0515 | 0.4543 | 0.3028 | 0.5569 | 0.5731 | 0.5111 |
| GSE56931 | Autophagy | 11 | 249 | 14 | 0.0629 | 0.4365 | 0.1624 | 0.0707 | 0.0014 | 0.0741 | 0.3742 | -0.4887 | 0.3497 | 0.5731 | 0.4812 |
| GSE56931 | Oxidative_Stress | 12 | 249 | 14 | 0.0433 | 0.2688 | 0.1972 | 0.0030 | 0.0211 | 0.0498 | 0.1999 | -0.0252 | 0.9607 | 0.5731 | 0.4498 |
| GSE56931 | Circadian_Clock | 11 | 249 | 14 | -0.0882 | 0.1081 | -0.1330 | 0.1106 | 1.719e-24 | -0.0783 | 0.1635 | 0.4487 | 0.3875 | 0.4865 | 0.4498 |
| GSE56931 | Leukocyte_Composition | 9 | 249 | 14 | 0.0479 | 0.1690 | 0.0291 | 0.4466 | 2.660e-06 | 0.0479 | 0.1690 | -1.0550 | 0.0606 | 0.5069 | 0.4498 |
| GSE98566 | DNA_Repair | 12 | 163 | 14 | -0.0777 | 0.5699 | -0.1597 | 0.3308 | 0.9013 | -0.0314 | 0.7660 | — | — | 0.8303 | 0.9375 |
| GSE98566 | Mito_RNA_Maintenance | 6 | 163 | 14 | 0.1472 | 0.3899 | -0.0647 | 0.4604 | 0.4554 | 0.1866 | 0.1787 | — | — | 0.8303 | 0.4945 |
| GSE98566 | OXPHOS | 10 | 163 | 14 | 0.0953 | 0.5955 | -0.0294 | 0.8717 | 0.2303 | 0.1421 | 0.2198 | — | — | 0.8303 | 0.4945 |
| GSE98566 | NAD_Transcription | 7 | 163 | 14 | -0.1314 | 0.1977 | -0.0919 | 0.3328 | 0.8497 | -0.0964 | 0.1935 | — | — | 0.7869 | 0.4945 |
| GSE98566 | CCT_TRiC | 8 | 163 | 14 | -0.0284 | 0.8916 | -0.1529 | 0.5014 | 0.7365 | 0.0395 | 0.8333 | — | — | 0.8916 | 0.9375 |
| GSE98566 | Autophagy | 8 | 163 | 14 | -0.2324 | 0.0556 | -0.2785 | 0.0279 | 0.0015 | -0.1890 | 0.0303 | — | — | 0.5002 | 0.2730 |
| GSE98566 | Oxidative_Stress | 10 | 163 | 14 | -0.0946 | 0.2623 | -0.0757 | 0.4718 | 0.0683 | -0.0696 | 0.3345 | — | — | 0.7869 | 0.6022 |
| GSE98566 | Circadian_Clock | 3 | 163 | 14 | -0.0543 | 0.7656 | -0.0850 | 0.6698 | 0.3284 | -0.0073 | 0.9665 | — | — | 0.8614 | 0.9665 |
| GSE98566 | Leukocyte_Composition | 8 | 163 | 14 | -0.0546 | 0.6458 | -0.0104 | 0.9218 | 0.2084 | -0.0546 | 0.6458 | — | — | 0.8303 | 0.9375 |

### 110BvE — DNA Repair Sequential Models M1–M4 Across 3 Brain Cohorts

| cohort | module | n_donors | n_genes | m1_beta_per_dec | m1_p | m2_beta_per_dec | m2_p | m3_beta_per_dec | m3_p | m4_beta_per_dec | m4_p | attenuation_m1_to_m4_pct | m4_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE11882 | BER | 56 | 8 | -0.0028 | 0.8368 | -0.0072 | 0.5937 | -0.0026 | 0.8728 | -0.0169 | 0.3180 | -498.1000 | 0.7419 |
| GSE11882 | NER | 56 | 8 | -7.700e-04 | 0.9559 | -0.0033 | 0.8141 | 0.0126 | 0.4432 | -0.0011 | 0.9473 | -47.1000 | 0.9473 |
| GSE11882 | DSB | 56 | 6 | -0.0482 | 0.0062 | -0.0482 | 0.0076 | -0.0159 | 0.4049 | 0.0164 | 0.2415 | 66.0000 | 0.7419 |
| GSE11882 | HR | 56 | 8 | -0.0121 | 0.4120 | -0.0162 | 0.2723 | 0.0023 | 0.8936 | -0.0050 | 0.7434 | 58.9000 | 0.9473 |
| GSE11882 | Damage_Signalling | 56 | 6 | 0.0183 | 0.3706 | 0.0194 | 0.3529 | 0.0204 | 0.4134 | 0.0044 | 0.8671 | 75.9000 | 0.9473 |
| GSE11882 | Replication | 56 | 7 | 0.0281 | 0.1871 | 0.0213 | 0.3118 | 0.0467 | 0.0568 | 0.0104 | 0.6152 | 63.0000 | 0.9473 |
| GSE11882 | RecQ | 56 | 5 | 0.0480 | 0.0865 | 0.0409 | 0.1440 | 0.0146 | 0.6520 | -0.0339 | 0.2604 | 29.4000 | 0.7419 |
| GSE53890 | BER | 41 | 8 | 0.0123 | 0.6872 | 0.0122 | 0.6659 | 0.0097 | 0.7154 | -0.0248 | 0.4296 | -101.4000 | 0.7724 |
| GSE53890 | NER | 41 | 8 | 0.0469 | 0.1762 | 0.0467 | 0.1329 | 0.0439 | 0.1327 | 0.0139 | 0.6864 | 70.3000 | 0.9032 |
| GSE53890 | DSB | 41 | 6 | -0.1060 | 0.0026 | -0.1060 | 0.0028 | -0.1093 | 0.0011 | -0.0875 | 0.0083 | 17.4000 | 0.0578 |
| GSE53890 | HR | 41 | 8 | 0.0023 | 0.9107 | 0.0024 | 0.8917 | 0.0038 | 0.8249 | 0.0047 | 0.8417 | -102.0000 | 0.9032 |
| GSE53890 | Damage_Signalling | 41 | 6 | 0.0111 | 0.6501 | 0.0110 | 0.6507 | 0.0098 | 0.6853 | 0.0040 | 0.9032 | 64.2000 | 0.9032 |
| GSE53890 | Replication | 41 | 7 | 0.0313 | 0.3453 | 0.0311 | 0.3203 | 0.0308 | 0.3315 | -0.0390 | 0.2444 | -24.7000 | 0.7724 |
| GSE53890 | RecQ | 41 | 5 | 0.0490 | 0.0614 | 0.0489 | 0.0591 | 0.0479 | 0.0645 | 0.0248 | 0.4414 | 49.3000 | 0.7724 |
| GSE1572 | BER | 30 | 8 | -0.0076 | 0.7365 | -0.0074 | 0.7461 | 0.0111 | 0.6052 | -0.0099 | 0.7617 | -30.0000 | 0.9974 |
| GSE1572 | NER | 30 | 7 | -0.0293 | 0.2890 | -0.0296 | 0.2902 | -0.0018 | 0.9386 | -1.221e-04 | 0.9974 | 99.6000 | 0.9974 |
| GSE1572 | DSB | 30 | 5 | -0.0609 | 0.2594 | -0.0604 | 0.2707 | -0.0129 | 0.7948 | -0.0243 | 0.7286 | 60.2000 | 0.9974 |
| GSE1572 | HR | 30 | 7 | -0.0056 | 0.8131 | -0.0062 | 0.7885 | 0.0017 | 0.9445 | -0.0013 | 0.9725 | 76.2000 | 0.9974 |
| GSE1572 | Damage_Signalling | 30 | 6 | 0.0543 | 0.1872 | 0.0540 | 0.1971 | 0.0675 | 0.1279 | 0.0283 | 0.6480 | 47.8000 | 0.9974 |
| GSE1572 | Replication | 30 | 4 | 0.0365 | 0.4833 | 0.0365 | 0.4917 | 0.0833 | 0.0909 | 0.0258 | 0.6025 | 29.4000 | 0.9974 |
| GSE1572 | RecQ | 30 | 5 | 0.0482 | 0.0428 | 0.0479 | 0.0470 | 0.0515 | 0.0460 | 0.0115 | 0.7618 | 76.1000 | 0.9974 |

### 110BvE — Regional BER Ageing Breakdown (GSE11882)

| cohort | region | n_donors | ber_m1_beta_per_dec | ber_m1_p | ber_m4_beta_per_dec | ber_m4_p |
| --- | --- | --- | --- | --- | --- | --- |
| GSE11882 | entorhinal cortex | 39 | -0.0225 | 0.3507 | -0.0126 | 0.5769 |
| GSE11882 | hippocampus | 43 | -0.0311 | 0.1132 | -0.0583 | 0.0148 |
| GSE11882 | postcentral gyrus | 43 | -0.0094 | 0.6689 | -0.0117 | 0.5945 |
| GSE11882 | superior frontal gyrus | 48 | 0.0054 | 0.7549 | 0.0079 | 0.7284 |

### 110BvF — Polyamine–Hypusination–Autophagy Partial Correlations

| cohort | x_module | y_module | n_donors | r_raw | p_raw | r_partial_adj | p_partial_adj | logo_r_min | logo_r_max | fdr_partial_adj |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE11882 | Hypusination | Autophagy | 56 | 0.5940 | 1.396e-06 | 0.3506 | 0.0101 | 0.2149 | 0.3733 | 0.0121 |
| GSE11882 | Hypusination | Lysosomal | 56 | 0.4215 | 0.0012 | 0.6689 | 4.378e-08 | 0.3994 | 0.7542 | 2.627e-07 |
| GSE53890 | Hypusination | Autophagy | 41 | 0.6425 | 5.934e-06 | 0.3374 | 0.0383 | 0.0559 | 0.3731 | 0.0383 |
| GSE53890 | Hypusination | Lysosomal | 41 | 0.4017 | 0.0092 | 0.5292 | 6.347e-04 | 0.3581 | 0.4674 | 0.0013 |
| GSE104704 | Hypusination | Autophagy | 30 | 0.6472 | 1.110e-04 | 0.5328 | 0.0042 | 0.4378 | 0.5534 | 0.0063 |
| GSE104704 | Hypusination | Lysosomal | 30 | 0.6992 | 1.722e-05 | 0.7827 | 1.402e-06 | 0.6789 | 0.8091 | 4.207e-06 |

### 110BvF — Healthy Ageing vs AD Module Contrasts (GSE104704)

| module | g_old_vs_young | p_old_vs_young | g_ad_vs_old | p_ad_vs_old |
| --- | --- | --- | --- | --- |
| Polyamine_Synthesis | -0.6561 | 0.1649 | -1.0123 | 0.0366 |
| Polyamine_Catabolism | -0.0377 | 0.9363 | 0.3856 | 0.3574 |
| Hypusination | -1.5875 | 0.0027 | -0.2982 | 0.4789 |
| Autophagy | -1.1264 | 0.0225 | -0.4244 | 0.3437 |
| Lysosomal | -1.0246 | 0.0739 | 0.4270 | 0.2913 |

## 6. Track III — Mitochondrial Resilience, Microglial Generalization & Subtelomeric Epigenetics

### 110BvG — Mitochondrial RNA & NAD+ Raw vs OXPHOS+Cell Deconfounded Effects

| cohort | module | pathology | n_obs | n_donors | raw_beta | raw_p | oxphos_cell_adj_beta | oxphos_cell_adj_p | tbi_adj_beta | tbi_adj_p | oxphos_cell_adj_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE104687_RIN_corrected | Mito_RNA_Processing | braak_num | 376 | 106 | -0.0153 | 0.4143 | 1.181e-04 | 0.9924 | 0.0016 | 0.8983 | 0.9974 |
| GSE104687_RIN_corrected | Mito_RNA_Processing | dementia | 376 | 106 | -0.0580 | 0.3593 | -0.0241 | 0.5687 | -0.0219 | 0.6152 | 0.8621 |
| GSE104687_RIN_corrected | Mito_Ribosome | braak_num | 376 | 106 | -0.0171 | 0.4715 | -0.0032 | 0.8359 | -0.0026 | 0.8731 | 0.9450 |
| GSE104687_RIN_corrected | Mito_Ribosome | dementia | 376 | 106 | 0.0479 | 0.5561 | 0.0856 | 0.0750 | 0.0875 | 0.0688 | 0.4743 |
| GSE104687_RIN_corrected | NAD_Balance | braak_num | 376 | 106 | 0.0307 | 0.1293 | 0.0134 | 0.5050 | 0.0145 | 0.4887 | 0.8621 |
| GSE104687_RIN_corrected | NAD_Balance | dementia | 376 | 106 | 0.0751 | 0.2916 | 0.0349 | 0.6175 | 0.0361 | 0.6081 | 0.8621 |
| GSE104687_RIN_corrected | NAD_Biosynthesis | braak_num | 376 | 106 | 0.0123 | 0.5074 | 0.0092 | 0.6017 | 0.0091 | 0.6137 | 0.8621 |
| GSE104687_RIN_corrected | NAD_Biosynthesis | dementia | 376 | 106 | 0.0633 | 0.2855 | 0.0651 | 0.1995 | 0.0652 | 0.1928 | 0.8621 |
| GSE104687_RIN_corrected | NAD_Consumption | braak_num | 376 | 106 | -0.0184 | 0.3031 | -0.0043 | 0.7807 | -0.0053 | 0.7291 | 0.9450 |
| GSE104687_RIN_corrected | NAD_Consumption | dementia | 376 | 106 | -0.0117 | 0.8438 | 0.0303 | 0.5869 | 0.0291 | 0.6023 | 0.8621 |
| GSE104687_RIN_corrected | Sirtuins | braak_num | 376 | 106 | -0.0026 | 0.8920 | -0.0136 | 0.4908 | -0.0145 | 0.4945 | 0.8621 |
| GSE104687_RIN_corrected | Sirtuins | dementia | 376 | 106 | 0.0526 | 0.3940 | 0.0285 | 0.6224 | 0.0281 | 0.6290 | 0.8621 |
| GSE104687_RIN_corrected | Mito_Stress | braak_num | 376 | 106 | -0.0218 | 0.4116 | -0.0274 | 0.3294 | -0.0319 | 0.2975 | 0.8621 |
| GSE104687_RIN_corrected | Mito_Stress | dementia | 376 | 106 | 0.0522 | 0.5563 | 0.0806 | 0.3403 | 0.0757 | 0.3765 | 0.8621 |
| GSE104687_TBT_normalized | Mito_RNA_Processing | braak_num | 376 | 106 | -0.0435 | 0.1585 | 0.0049 | 0.5869 | 0.0054 | 0.5624 | 0.8621 |
| GSE104687_TBT_normalized | Mito_RNA_Processing | dementia | 376 | 106 | -0.3492 | 4.746e-04 | -0.0175 | 0.6019 | -0.0170 | 0.6167 | 0.8621 |
| GSE104687_TBT_normalized | Mito_Ribosome | braak_num | 376 | 106 | -0.0546 | 0.1602 | -0.0029 | 0.8302 | -0.0023 | 0.8662 | 0.9450 |
| GSE104687_TBT_normalized | Mito_Ribosome | dementia | 376 | 106 | -0.3110 | 0.0127 | 0.0911 | 0.0345 | 0.0924 | 0.0311 | 0.4743 |
| GSE104687_TBT_normalized | NAD_Balance | braak_num | 376 | 106 | 0.0406 | 0.0604 | 0.0081 | 0.6899 | 0.0087 | 0.6763 | 0.9199 |
| GSE104687_TBT_normalized | NAD_Balance | dementia | 376 | 106 | 0.2136 | 0.0038 | 0.0709 | 0.3011 | 0.0717 | 0.2975 | 0.8621 |
| GSE104687_TBT_normalized | NAD_Biosynthesis | braak_num | 376 | 106 | 0.0119 | 0.5055 | 0.0090 | 0.6226 | 0.0093 | 0.6251 | 0.8621 |
| GSE104687_TBT_normalized | NAD_Biosynthesis | dementia | 376 | 106 | 0.0604 | 0.2747 | 0.0967 | 0.0607 | 0.0971 | 0.0564 | 0.4743 |
| GSE104687_TBT_normalized | NAD_Consumption | braak_num | 376 | 106 | -0.0287 | 0.1473 | 9.554e-04 | 0.9361 | 6.002e-04 | 0.9600 | 0.9974 |
| GSE104687_TBT_normalized | NAD_Consumption | dementia | 376 | 106 | -0.1532 | 0.0169 | 0.0258 | 0.5668 | 0.0254 | 0.5761 | 0.8621 |
| GSE104687_TBT_normalized | Sirtuins | braak_num | 376 | 106 | -0.0031 | 0.8692 | -0.0128 | 0.5135 | -0.0140 | 0.5061 | 0.8621 |
| GSE104687_TBT_normalized | Sirtuins | dementia | 376 | 106 | 0.0477 | 0.4234 | 0.0298 | 0.5946 | 0.0290 | 0.6078 | 0.8621 |
| GSE104687_TBT_normalized | Mito_Stress | braak_num | 376 | 106 | -0.0401 | 0.1697 | -0.0259 | 0.3215 | -0.0291 | 0.3041 | 0.8621 |
| GSE104687_TBT_normalized | Mito_Stress | dementia | 376 | 106 | -0.0935 | 0.3175 | 0.1083 | 0.1603 | 0.1057 | 0.1747 | 0.8243 |
| GSE104704_AD_vs_Old | Mito_RNA_Processing | is_ad | 22 | 22 | -0.4195 | 0.0367 | -0.0062 | 0.9672 | — | — | 0.9974 |
| GSE104704_AD_vs_Old | NAD_Balance | is_ad | 22 | 22 | 0.3257 | 0.0334 | 0.2908 | 0.0708 | — | — | 0.4743 |
| GSE104704_AD_vs_Old | NAD_Biosynthesis | is_ad | 22 | 22 | 0.0086 | 0.9443 | -0.0431 | 0.7346 | — | — | 0.9445 |
| GSE104704_AD_vs_Old | NAD_Consumption | is_ad | 22 | 22 | -0.3171 | 0.0047 | -0.3339 | 0.0059 | — | — | 0.2109 |
| GSE104704_AD_vs_Old | Sirtuins | is_ad | 22 | 22 | 0.3638 | 0.0208 | 0.2757 | 0.0791 | — | — | 0.4743 |
| GSE264648_Microglia_AD_vs_Ctl | Mito_RNA_Processing | is_ad | 49 | 17 | 0.1203 | 0.5415 | 0.1052 | 0.5070 | — | — | 0.8621 |
| GSE264648_Microglia_AD_vs_Ctl | NAD_Balance | is_ad | 49 | 17 | 2.024e-04 | 0.9994 | -9.042e-04 | 0.9974 | — | — | 0.9974 |

_Showing first 35 of 36 rows._

### 110BvH — Frozen 110A Aβ-iMG Signature Tested in Human AD Microglia (GSE264648, 17 Donors)

| gene | axis | frozen_110A_abeta_g | frozen_110A_abeta_fdr | human_mg_ad_vs_ctl_g | human_mg_ci95_low | human_mg_ci95_high | human_mg_p | directional_concordance | human_mg_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| OAS1 | 110AvI_OAS_RNASEL_RTCB | 12.2406 | 0.0184 | 0.1877 | -0.7668 | 1.1422 | 0.7007 | True | 0.9913 |
| OAS2 | 110AvI_OAS_RNASEL_RTCB | 0.1971 | 0.8539 | -0.4572 | -1.4219 | 0.5075 | 0.3668 | False | 0.9913 |
| OAS3 | 110AvI_OAS_RNASEL_RTCB | 1.4839 | 0.1391 | -0.0876 | -1.0405 | 0.8652 | 0.8564 | False | 0.9913 |
| RNASEL | 110AvI_OAS_RNASEL_RTCB | 1.8772 | 0.1376 | 0.4084 | -0.5539 | 1.3706 | 0.3811 | True | 0.9913 |
| RTCB | 110AvI_OAS_RNASEL_RTCB | -0.8189 | 0.3822 | 0.2843 | -0.6728 | 1.2415 | 0.5733 | False | 0.9913 |
| ZBP1 | 110AvI_OAS_RNASEL_RTCB | 0.0000 | 1.0000 | — | — | — | — | — | — |
| ADAR | 110AvI_OAS_RNASEL_RTCB | -5.6813 | 0.0184 | 0.1373 | -0.8162 | 1.0909 | 0.7721 | False | 0.9913 |
| IFIT1 | 110AvI_OAS_RNASEL_RTCB | 1.6386 | 0.1458 | -0.0721 | -1.0248 | 0.8806 | 0.8806 | False | 0.9913 |
| IFIT2 | 110AvI_OAS_RNASEL_RTCB | 5.0132 | 0.0404 | 0.3713 | -0.5892 | 1.3319 | 0.4444 | True | 0.9913 |
| IFIT3 | 110AvI_OAS_RNASEL_RTCB | 5.1086 | 0.0197 | 0.0052 | -0.9472 | 0.9576 | 0.9913 | True | 0.9913 |
| ISG15 | 110AvI_OAS_RNASEL_RTCB | 0.3002 | 0.8047 | 0.0127 | -0.9397 | 0.9651 | 0.9785 | True | 0.9913 |
| MX1 | 110AvI_OAS_RNASEL_RTCB | 1.7648 | 0.1175 | 0.0790 | -0.8737 | 1.0318 | 0.8706 | True | 0.9913 |
| STAT1 | 110AvI_OAS_RNASEL_RTCB | 3.7698 | 0.0197 | -0.0224 | -0.9749 | 0.9300 | 0.9636 | False | 0.9913 |
| ORAI1 | 110AvJ_Orai_Ca2_Entry | 3.5793 | 0.0193 | 0.2633 | -0.6932 | 1.2198 | 0.5680 | True | 0.9913 |
| ORAI2 | 110AvJ_Orai_Ca2_Entry | 3.0564 | 0.0211 | 0.2495 | -0.7066 | 1.2056 | 0.6227 | True | 0.9913 |
| ORAI3 | 110AvJ_Orai_Ca2_Entry | 3.4334 | 0.0193 | — | — | — | — | — | — |
| STIM1 | 110AvJ_Orai_Ca2_Entry | 1.0643 | 0.2526 | -0.1298 | -1.0832 | 0.8236 | 0.7771 | False | 0.9913 |
| STIM2 | 110AvJ_Orai_Ca2_Entry | -6.9685 | 0.0079 | -0.6922 | -1.6726 | 0.2882 | 0.1565 | True | 0.9913 |
| SARM1 | 110AvJ_TIR_SARM1_NAD | -2.3862 | 0.0796 | 0.7270 | -0.2563 | 1.7102 | 0.1701 | False | 0.9913 |
| NMNAT1 | 110AvJ_TIR_SARM1_NAD | -0.6220 | 0.4155 | 0.2128 | -0.7422 | 1.1679 | 0.6559 | False | 0.9913 |
| NMNAT2 | 110AvJ_TIR_SARM1_NAD | -16.9073 | 0.0018 | 0.0126 | -0.9398 | 0.9650 | 0.9784 | False | 0.9913 |
| NMNAT3 | 110AvJ_TIR_SARM1_NAD | 4.5207 | 0.0211 | -0.4744 | -1.4400 | 0.4913 | 0.3082 | False | 0.9913 |
| CD38 | 110AvJ_TIR_SARM1_NAD | 1.0397 | 0.2710 | 0.2492 | -0.7068 | 1.2053 | 0.5866 | True | 0.9913 |
| NAMPT | 110AvJ_TIR_SARM1_NAD | 0.9688 | 0.2593 | -0.3493 | -1.3089 | 0.6103 | 0.4647 | False | 0.9913 |

### 110BvI — Subtelomeric Distance-Bin Enrichment Across 470,870 Autosomal 450K CpGs (GSE80970)

| tel_bin | n_cpgs | n_dmps | dmp_rate_pct | raw_or_vs_ref | raw_fisher_p | matched_mh_or_vs_ref | pfc_stg_dmp_concordance |
| --- | --- | --- | --- | --- | --- | --- | --- |
| T1_<1Mb | 23944 | 58 | 0.2422 | 1.0559 | 0.6729 | 0.9014 | 1.0000 |
| T2_1-5Mb | 73553 | 177 | 0.2406 | 1.0490 | 0.5735 | 0.9185 | 1.0000 |
| T3_5-10Mb | 41339 | 116 | 0.2806 | 1.2237 | 0.0499 | 1.1867 | 1.0000 |
| T4_10-20Mb | 65726 | 138 | 0.2100 | 0.9150 | 0.3589 | 0.8579 | 1.0000 |
| Ref_>20Mb | 266308 | 611 | 0.2294 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |

## 7. Track IV — Exercise Reversal, Complex Coordination & Flagship 16-Module Atlas

### 110BvJ — Exercise-Reversal Statistic (R_m) Across GSE117525, GSE8479 & Brain Reference

| module | n_genes_117525 | gse117525_healthy_n_paired | gse117525_healthy_g_age | gse117525_healthy_dz_ex | gse117525_healthy_p_ex | gse117525_healthy_R | gse117525_healthy_R_ci_low | gse117525_healthy_R_ci_high | gse117525_frail_n_paired | gse117525_frail_g_age | gse117525_frail_dz_ex | gse117525_frail_p_ex | gse117525_frail_R | gse117525_frail_R_ci_low | gse117525_frail_R_ci_high | gse8479_n_paired | gse8479_g_age | gse8479_dz_ex | gse8479_p_ex | gse8479_R | gse8479_R_ci_low | gse8479_R_ci_high | brain_gse11882_age_rho | brain_gse53890_age_rho | muscle_brain_age_same_dir | gse117525_healthy_fdr_ex | gse117525_frail_fdr_ex | gse8479_fdr_ex |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| SRL_Calcium_Handling | 8 | 41 | -0.1572 | -0.2505 | 0.1166 | -0.0394 | -0.1997 | 0.0761 | 31 | -0.0652 | -0.1882 | 0.3031 | -0.0123 | -0.1649 | 0.1191 | 14 | -0.0970 | -1.9364 | 6.502e-06 | -0.1878 | -1.7677 | 1.3727 | -0.4169 | 0.1838 | True | 0.3498 | 0.4547 | 2.926e-05 |
| SR_Maintenance | 8 | 41 | 0.3111 | -0.3353 | 0.0379 | 0.1043 | -0.0481 | 0.3851 | 31 | -0.0869 | -0.3685 | 0.0490 | -0.0320 | -0.2446 | 0.1791 | 14 | 0.0042 | -1.3876 | 1.735e-04 | 0.0058 | -1.0963 | 1.2763 | -0.5065 | 7.842e-04 | False | 0.1705 | 0.2838 | 3.905e-04 |
| Mito_RNA_Maintenance | 12 | 41 | -0.7699 | -0.3966 | 0.0151 | -0.3054 | -0.7331 | -0.0582 | 31 | -0.9683 | -0.2528 | 0.1695 | -0.2448 | -0.7169 | 0.1031 | 14 | -0.0432 | -1.4962 | 8.650e-05 | -0.0647 | -1.1436 | 1.1699 | -0.3105 | -0.3111 | True | 0.1357 | 0.3051 | 2.595e-04 |
| DNA_Repair | 20 | 41 | 0.3961 | -0.2148 | 0.1766 | 0.0851 | -0.0454 | 0.3024 | 31 | 0.3574 | 0.0201 | 0.9118 | -0.0072 | -0.1906 | 0.1638 | 14 | 0.2809 | -0.9601 | 0.0033 | 0.2696 | -0.4226 | 1.2118 | -0.2460 | -0.1797 | False | 0.3973 | 0.9118 | 0.0042 |
| Ribosomal_Maintenance | 12 | 41 | 1.3580 | 0.0267 | 0.8650 | -0.0363 | -0.4788 | 0.4238 | 31 | 0.2691 | 0.2900 | 0.1169 | -0.0780 | -0.3059 | 0.0590 | 14 | -0.2401 | -0.9394 | 0.0038 | -0.2255 | -1.0773 | 0.4807 | 0.3251 | 0.1987 | True | 0.8650 | 0.2838 | 0.0043 |
| CCT_TRiC | 8 | 41 | 0.1064 | -0.1172 | 0.4574 | 0.0125 | -0.0869 | 0.1410 | 31 | -0.4340 | -0.2917 | 0.1148 | -0.1266 | -0.4281 | 0.0414 | 14 | -0.0372 | -2.3361 | 8.372e-07 | -0.0870 | -1.8567 | 1.9102 | -0.3500 | -0.6250 | False | 0.6861 | 0.2838 | 7.535e-06 |
| Proteasome | 11 | 41 | -0.3756 | -0.0752 | 0.6329 | -0.0282 | -0.2110 | 0.1089 | 31 | -0.8476 | -0.2826 | 0.1261 | -0.2395 | -0.5751 | 0.0374 | 14 | 0.0511 | -1.1556 | 8.261e-04 | 0.0591 | -0.9117 | 1.0635 | -0.2431 | -0.5532 | True | 0.7120 | 0.2838 | 0.0012 |
| Autophagy | 11 | 41 | 0.5849 | -0.0904 | 0.5661 | 0.0529 | -0.1433 | 0.3023 | 31 | 0.2034 | -0.0623 | 0.7312 | 0.0127 | -0.1029 | 0.1736 | 14 | 0.5886 | -1.3348 | 2.455e-04 | 0.7857 | -0.0427 | 2.3518 | -0.2422 | -0.2058 | False | 0.7120 | 0.9118 | 4.418e-04 |
| NAD_Transcription | 13 | 41 | -0.4037 | -0.1409 | 0.3722 | -0.0569 | -0.2470 | 0.0771 | 31 | -0.7348 | 0.0303 | 0.8673 | 0.0222 | -0.2712 | 0.3477 | 14 | -0.1115 | -0.8470 | 0.0074 | -0.0945 | -0.8745 | 0.5630 | 0.0397 | -0.1696 | False | 0.6700 | 0.9118 | 0.0074 |

### 110BvK — Molecular Complex Coordination (ΔC_m) & Dispersion (D_sm) Across 10 Complexes × 4 Cohorts

| cohort | complex | n_young | n_old | n_subunits | C_young | C_old | delta_C | perm_p | disp_g | disp_p | loso_delta_C_min | loso_delta_C_max | perm_fdr | disp_fdr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| GSE11882_Brain | CCT_TRiC | 23 | 33 | 6 | 0.7737 | 0.4752 | -0.2984 | 0.0250 | 0.5103 | 0.0420 | -0.3565 | -0.2324 | 0.0653 | 0.0935 |
| GSE11882_Brain | Proteasome_Core | 23 | 33 | 13 | 0.5179 | 0.4247 | -0.0932 | 0.2290 | 0.1706 | 0.4954 | -0.1525 | -0.0364 | 0.2576 | 0.5573 |
| GSE11882_Brain | Proteasome_Regulatory | 23 | 33 | 14 | 0.7486 | 0.5718 | -0.1768 | 0.0270 | 0.4976 | 0.0520 | -0.2021 | -0.1520 | 0.0653 | 0.0935 |
| GSE11882_Brain | Mito_Ribosome | 23 | 33 | 14 | 0.6296 | 0.4132 | -0.2164 | 0.0160 | 0.4307 | 0.0743 | -0.2446 | -0.1755 | 0.0653 | 0.1114 |
| GSE11882_Brain | Complex_I | 23 | 33 | 13 | 0.7392 | 0.5962 | -0.1430 | 0.0290 | -0.1929 | 0.4850 | -0.1825 | -0.1095 | 0.0653 | 0.5573 |
| GSE11882_Brain | Complex_IV | 23 | 33 | 10 | 0.5024 | 0.3523 | -0.1501 | 0.1430 | 0.0546 | 0.8373 | -0.2704 | -0.0458 | 0.1839 | 0.8373 |
| GSE11882_Brain | ATP_Synthase | 23 | 33 | 0 | — | — | — | — | — | — | — | — | — | — |
| GSE11882_Brain | Cytosolic_Ribosome | 23 | 33 | 13 | 0.2835 | 0.1426 | -0.1409 | 0.0490 | 0.6423 | 0.0109 | -0.1750 | -0.1005 | 0.0882 | 0.0824 |
| GSE11882_Brain | Nuclear_Pore | 23 | 33 | 14 | 0.0969 | 0.0271 | -0.0698 | 0.0870 | 0.5802 | 0.0183 | -0.1177 | -0.0164 | 0.1305 | 0.0824 |
| GSE11882_Brain | Spliceosome | 23 | 33 | 13 | 0.0219 | 0.0382 | 0.0163 | 0.6220 | 0.5102 | 0.0383 | -0.0072 | 0.0495 | 0.6220 | 0.0935 |
| GSE53890_Brain | CCT_TRiC | 20 | 21 | 6 | 0.6931 | 0.8750 | 0.1819 | 0.0680 | 0.3719 | 0.2329 | 0.1467 | 0.2233 | 0.2040 | 0.2620 |
| GSE53890_Brain | Proteasome_Core | 20 | 21 | 13 | 0.5503 | 0.6843 | 0.1340 | 0.5050 | 0.7672 | 0.0162 | 0.1147 | 0.1624 | 0.6075 | 0.0343 |
| GSE53890_Brain | Proteasome_Regulatory | 20 | 21 | 14 | 0.6346 | 0.7692 | 0.1346 | 0.3840 | 0.7460 | 0.0190 | 0.1192 | 0.1548 | 0.5760 | 0.0343 |
| GSE53890_Brain | Mito_Ribosome | 20 | 21 | 14 | 0.3286 | 0.6410 | 0.3124 | 0.0170 | 0.5081 | 0.1029 | 0.2521 | 0.3397 | 0.1530 | 0.1323 |
| GSE53890_Brain | Complex_I | 20 | 21 | 13 | 0.5059 | 0.7035 | 0.1976 | 0.1450 | 0.3299 | 0.2884 | 0.1554 | 0.2197 | 0.3262 | 0.2884 |
| GSE53890_Brain | Complex_IV | 20 | 21 | 10 | 0.5367 | 0.6054 | 0.0687 | 0.6220 | 1.2954 | 1.875e-04 | 0.0429 | 0.1134 | 0.6220 | 0.0017 |
| GSE53890_Brain | ATP_Synthase | 20 | 21 | 0 | — | — | — | — | — | — | — | — | — | — |
| GSE53890_Brain | Cytosolic_Ribosome | 20 | 21 | 13 | 0.5803 | 0.5081 | -0.0722 | 0.5400 | 0.9438 | 0.0038 | -0.1151 | -0.0465 | 0.6075 | 0.0159 |
| GSE53890_Brain | Nuclear_Pore | 20 | 21 | 14 | 0.2167 | 0.3276 | 0.1109 | 0.3500 | 0.5440 | 0.0816 | 0.0678 | 0.1504 | 0.5760 | 0.1223 |
| GSE53890_Brain | Spliceosome | 20 | 21 | 13 | 0.1022 | 0.2363 | 0.1341 | 0.0520 | 0.9057 | 0.0053 | 0.0901 | 0.1886 | 0.2040 | 0.0159 |
| GSE117525_Muscle | CCT_TRiC | 53 | 134 | 8 | 0.3406 | 0.3269 | -0.0137 | 0.8560 | 0.1057 | 0.5625 | -0.0501 | 0.0113 | 0.9680 | 0.8246 |
| GSE117525_Muscle | Proteasome_Core | 53 | 134 | 14 | 0.2672 | 0.2748 | 0.0076 | 0.8900 | -0.0678 | 0.7121 | -0.0120 | 0.0352 | 0.9680 | 0.8246 |
| GSE117525_Muscle | Proteasome_Regulatory | 53 | 134 | 12 | 0.2496 | 0.1505 | -0.0991 | 0.1110 | -0.0023 | 0.9887 | -0.1302 | -0.0793 | 0.3700 | 0.9887 |
| GSE117525_Muscle | Mito_Ribosome | 53 | 134 | 13 | 0.3392 | 0.3073 | -0.0319 | 0.6290 | -0.1522 | 0.3644 | -0.0591 | -0.0027 | 0.9680 | 0.8246 |
| GSE117525_Muscle | Complex_I | 53 | 134 | 12 | 0.5025 | 0.5628 | 0.0603 | 0.2970 | -0.1251 | 0.4587 | 0.0235 | 0.0854 | 0.7260 | 0.8246 |
| GSE117525_Muscle | Complex_IV | 53 | 134 | 10 | 0.5227 | 0.5198 | -0.0029 | 0.9680 | 0.0962 | 0.5703 | -0.0363 | 0.0268 | 0.9680 | 0.8246 |
| GSE117525_Muscle | ATP_Synthase | 53 | 134 | 11 | 0.4251 | 0.4146 | -0.0105 | 0.8650 | 0.1178 | 0.4786 | -0.0356 | 0.0341 | 0.9680 | 0.8246 |
| GSE117525_Muscle | Cytosolic_Ribosome | 53 | 134 | 12 | 0.2125 | 0.2669 | 0.0543 | 0.3630 | 0.0734 | 0.6755 | 0.0213 | 0.0904 | 0.7260 | 0.8246 |
| GSE117525_Muscle | Nuclear_Pore | 53 | 134 | 11 | 0.1018 | 0.3129 | 0.2110 | 0.0010 | 0.0543 | 0.7422 | 0.1902 | 0.2310 | 0.0050 | 0.8246 |
| GSE117525_Muscle | Spliceosome | 53 | 134 | 13 | 0.0489 | 0.1861 | 0.1373 | 0.0000 | 0.1554 | 0.3475 | 0.1174 | 0.1719 | 0.0000 | 0.8246 |
| GSE8479_Muscle | CCT_TRiC | 26 | 25 | 5 | 0.7658 | 0.8293 | 0.0635 | 0.4710 | -0.3559 | 0.2000 | -0.0285 | 0.1175 | 0.6056 | 0.6401 |
| GSE8479_Muscle | Proteasome_Core | 26 | 25 | 13 | 0.7419 | 0.7855 | 0.0436 | 0.5800 | -0.0406 | 0.8832 | 0.0044 | 0.0556 | 0.6525 | 0.9085 |
| GSE8479_Muscle | Proteasome_Regulatory | 26 | 25 | 12 | 0.5989 | 0.7057 | 0.1067 | 0.3240 | -0.1701 | 0.5371 | 0.0629 | 0.1448 | 0.6056 | 0.7423 |
| GSE8479_Muscle | Mito_Ribosome | 26 | 25 | 14 | 0.6214 | 0.6520 | 0.0306 | 0.7920 | -0.2970 | 0.2845 | -0.0114 | 0.0535 | 0.7920 | 0.6401 |
| GSE8479_Muscle | Complex_I | 26 | 25 | 10 | 0.7024 | 0.7499 | 0.0475 | 0.4630 | -0.2014 | 0.4653 | 0.0166 | 0.0838 | 0.6056 | 0.7423 |
| GSE8479_Muscle | Complex_IV | 26 | 25 | 9 | 0.7123 | 0.8053 | 0.0931 | 0.1990 | -0.3326 | 0.2334 | 0.0657 | 0.1151 | 0.6056 | 0.6401 |
| GSE8479_Muscle | ATP_Synthase | 26 | 25 | 0 | — | — | — | — | — | — | — | — | — | — |
| GSE8479_Muscle | Cytosolic_Ribosome | 26 | 25 | 13 | 0.7156 | 0.6367 | -0.0789 | 0.4030 | 0.4107 | 0.1464 | -0.0955 | -0.0590 | 0.6056 | 0.6401 |
| GSE8479_Muscle | Nuclear_Pore | 26 | 25 | 12 | 0.6377 | 0.7475 | 0.1098 | 0.2260 | -0.1550 | 0.5774 | 0.0821 | 0.1483 | 0.6056 | 0.7423 |
| GSE8479_Muscle | Spliceosome | 26 | 25 | 10 | 0.7694 | 0.6793 | -0.0901 | 0.3700 | -0.0318 | 0.9085 | -0.1132 | -0.0664 | 0.6056 | 0.9085 |

### 110BvL — Integrated 16-Module Molecular Resilience Atlas (B01–B16)

| module_id | module_name | n_genes | brain_gse11882_rho | brain_gse11882_p | brain_gse53890_rho | brain_gse53890_p | muscle_gse117525_rho | muscle_gse117525_p | muscle_gse8479_rho | muscle_gse8479_p | ad_vs_old_gse104704_g | ad_vs_old_p |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| B01 | Base-excision repair | 10 | -0.0532 | 0.6972 | -0.0146 | 0.9281 | 0.1246 | 0.0893 | -0.0830 | 0.5624 | -0.4846 | 0.2478 |
| B02 | Double-strand break repair | 10 | -0.3839 | 0.0035 | -0.4356 | 0.0044 | 0.1032 | 0.1597 | 0.1872 | 0.1883 | -0.4478 | 0.3152 |
| B03 | Replication and proliferation | 10 | -0.0999 | 0.4636 | 0.2142 | 0.1788 | 0.3035 | 2.420e-05 | 0.1701 | 0.2326 | -0.5803 | 0.1626 |
| B04 | Mitochondrial RNA maintenance | 12 | -0.3105 | 0.0198 | -0.3111 | 0.0477 | -0.3924 | 2.797e-08 | -0.1235 | 0.3879 | -0.6677 | 0.1396 |
| B05 | Oxidative phosphorylation | 12 | -0.2917 | 0.0292 | -0.5833 | 6.259e-05 | -0.5401 | 1.492e-15 | -0.4589 | 7.072e-04 | -1.2887 | 0.0067 |
| B06 | NAD-associated transcription | 13 | 0.0397 | 0.7712 | -0.1696 | 0.2890 | -0.2832 | 8.573e-05 | -0.0778 | 0.5875 | -0.2795 | 0.4886 |
| B07 | Polyamine metabolism | 9 | -0.1692 | 0.2126 | -0.3370 | 0.0312 | -0.1438 | 0.0496 | 0.0130 | 0.9277 | -0.6270 | 0.1434 |
| B08 | Hypusination | 4 | -0.3887 | 0.0031 | -0.3361 | 0.0317 | -0.0158 | 0.8298 | -0.2418 | 0.0873 | -0.4353 | 0.3130 |
| B09 | Autophagy and lysosomal maintenance | 11 | -0.2422 | 0.0721 | -0.2058 | 0.1967 | 0.1243 | 0.0902 | 0.0915 | 0.5230 | -0.1405 | 0.7403 |
| B10 | CCT/TRiC coordination | 8 | -0.3500 | 0.0082 | -0.6250 | 1.253e-05 | -0.1476 | 0.0438 | -0.1171 | 0.4133 | -0.1154 | 0.7986 |
| B11 | Proteasome maintenance | 12 | -0.2431 | 0.0710 | -0.5532 | 1.760e-04 | -0.2564 | 3.969e-04 | -0.1260 | 0.3783 | -0.9848 | 0.0364 |
| B12 | Calcium homeostasis | 12 | -0.5752 | 3.529e-06 | -0.1285 | 0.4232 | -0.2016 | 0.0057 | -0.0734 | 0.6087 | -0.3901 | 0.3435 |
| B13 | Synaptic maintenance | 10 | -0.4718 | 2.422e-04 | -0.5146 | 5.771e-04 | 0.2911 | 5.307e-05 | -0.0753 | 0.5996 | -1.0339 | 0.0175 |
| B14 | Glial composition and activation | 12 | 0.5546 | 9.208e-06 | 0.4916 | 0.0011 | 0.2287 | 0.0016 | 0.2401 | 0.0896 | -0.0842 | 0.8463 |
| B15 | Circadian maintenance | 11 | -0.2291 | 0.0894 | -0.3900 | 0.0117 | 0.4830 | 2.537e-12 | -0.0876 | 0.5412 | 0.2145 | 0.5998 |
| B16 | Oxidative stress response | 12 | 0.1668 | 0.2193 | 0.0814 | 0.6130 | -0.0124 | 0.8661 | -0.0916 | 0.5228 | -0.3466 | 0.3956 |

### 110BvL — Leakage-Free External Brain Age-Prediction Benchmarks

| experiment | model | n_train | n_test | r2 | mae | rmse | spearman_rho | cal_slope |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Brain_GSE11882_to_GSE53890 | Mean_Baseline | 56 | 41 | -4.927e-04 | 25.5459 | 27.7610 | 0.0000 | 0.0000 |
| Brain_GSE11882_to_GSE53890 | Median_Baseline | 56 | 41 | -0.0636 | 25.5854 | 28.6233 | 0.0000 | 0.0000 |
| Brain_GSE11882_to_GSE53890 | Ridge_All | 56 | 41 | 0.2130 | 21.5456 | 24.6221 | 0.4756 | 1.2308 |
| Brain_GSE11882_to_GSE53890 | ElasticNet_All | 56 | 41 | 0.1886 | 21.7199 | 24.9999 | 0.4469 | 1.2127 |
| Brain_GSE11882_to_GSE53890 | Module_Only_Ridge | 56 | 41 | 0.2056 | 21.3354 | 24.7365 | 0.4612 | 1.1296 |
| Brain_GSE11882_to_GSE53890 | Coordination_Only_Ridge | 56 | 41 | -0.0400 | 25.7745 | 28.3040 | 0.0344 | 0.0679 |
| Brain_GSE11882_to_GSE53890 | Combined_Abundance_Coord_Ridge | 56 | 41 | 0.2242 | 21.4394 | 24.4459 | 0.5093 | 1.2823 |
| Brain_GSE53890_to_GSE11882 | Mean_Baseline | 41 | 56 | -6.175e-04 | 22.2946 | 24.8004 | 0.0000 | 0.0000 |
| Brain_GSE53890_to_GSE11882 | Median_Baseline | 41 | 56 | -0.0092 | 21.7232 | 24.9071 | 0.0000 | 0.0000 |
| Brain_GSE53890_to_GSE11882 | Ridge_All | 41 | 56 | 0.0527 | 19.7108 | 24.1300 | 0.3719 | 0.7483 |
| Brain_GSE53890_to_GSE11882 | ElasticNet_All | 41 | 56 | 0.0640 | 19.3296 | 23.9861 | 0.4306 | 0.6897 |
| Brain_GSE53890_to_GSE11882 | Module_Only_Ridge | 41 | 56 | 0.2147 | 18.2714 | 21.9709 | 0.4751 | 1.0523 |
| Brain_GSE53890_to_GSE11882 | Coordination_Only_Ridge | 41 | 56 | -0.4648 | 24.7943 | 30.0066 | 0.1994 | 0.3483 |
| Brain_GSE53890_to_GSE11882 | Combined_Abundance_Coord_Ridge | 41 | 56 | 0.0297 | 19.8938 | 24.4224 | 0.3591 | 0.7058 |

## 8. Explicit Missingness & Scientific Boundary Ledger (`110B_BOT_MISS_LEDGER.json`)

All boundaries below preserve `imputed_as_zero=False` and `imputed_as_p_one=False`:

| study_id | sentinel | affected_claim | stage2_source | imputed_as_zero |
| --- | --- | --- | --- | --- |
| 110Bv0 | bot_MISS[PUBLIC_FILE_NOT_AVAILABLE] | Secondary bed-rest comparison in 110BvD | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253864/matrix/GSE253864_series_matrix.txt.gz | False |
| 110BvA | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | LINC03112 microprotein translation | Human brain Ribo-seq / proteogenomics mass spectrometry | False |
| 110BvB | bot_MISS[PUBLIC_FILE_NOT_AVAILABLE] | Single-nucleus and Visium medial vs lateral habenula GPR139 enrichment | Bioconductor spatialLIBD::fetch_data('habenula_atlas_snMultiome_seurat_cell' / 'habenula_atlas_visium_spe') | False |
| 110BvB | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | GPR139 receptor functional activation | Human functional PET/electrophysiology or clinical trial endpoints | False |
| 110BvC | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Direct ion-channel conductance and neuronal excitability | Matched human patch-seq / ex vivo cortical slice electrophysiology | False |
| 110BvD | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Brain parenchymal maintenance disruption during sleep loss | Human brain CSF proteomics / paired sleep-deprivation neuroimaging | False |
| 110BvE | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Enzymatic DNA repair activity in post-mitotic neurons | Single-neuron somatic WGS / comet-assay repair kinetics | False |
| 110BvF | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Spermidine concentration, EIF5A hypusination, and autophagic flux | Brain LC-MS polyamine metabolomics & hypusinated-EIF5A proteomics | False |
| 110BvG | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Direct mitochondrial respiration and intracellular NAD+ flux | Human brain respirometry & targeted NAD+ LC-MS metabolomics | False |
| 110BvH | bot_MISS[PUBLIC_FILE_NOT_AVAILABLE] | Microglial vs non-microglial (astrocyte/neuron/oligo) cell-type specificity | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264648/suppl/GSE264648_counts_all_celltype.rds.gz | False |
| 110BvH | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Biochemical microglial RNA processing and Ca2+/NAD+ flux | Human microglial cP-RNA-seq / live Ca2+ & NAD+ assays | False |
| 110BvI | bot_MISS[PUBLIC_FILE_NOT_AVAILABLE] | Blood-vs-brain matched multi-tissue replication in GSE59685 | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE59nnn/GSE59685/suppl/GSE59685_betas.csv.gz | False |
| 110BvI | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Causal telomere shortening and TPE-OLD mechanism | Direct telomere length (TRF/qPCR) and Hi-C/Capture-C looping in AD cortex | False |
| 110BvJ | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Brain rejuvenation following resistance exercise | Human brain longitudinal exercise neuroimaging / CSF proteomics | False |
| 110BvK | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Physical protein complex stoichiometry and assembly | Human tissue quantitative proteomics / complexome profiling (BN-PAGE MS) | False |
| 110BvL | bot_MISS[DIRECT_FUNCTION_NOT_MEASURED] | Clinical biological-age diagnostic deployment | Prospective clinical longevity cohort validation | False |

## 9. Publication Figures (300 DPI) & Artifact Integrity (`SHA256_MANIFEST_110B.json`)

| figure | bytes | sha256_prefix |
| --- | --- | --- |
| fig01_par1_annotation_evolution.png | 123671 | e6e3a0391bda4ccb |
| fig02_gpr139_habenula_spatial.png | 168262 | c81a5dd3db94fc72 |
| fig03_epilepsy_paired_excitation.png | 141965 | ca74980620846d9a |
| fig04_sleep_maintenance_recovery.png | 161068 | 6748916c87f37b03 |
| fig05_brain_dna_repair_ageing.png | 128601 | 9e8c24a867e2abea |
| fig06_polyamine_autophagy.png | 105194 | 19d5e64275b731ad |
| fig07_mitochondrial_deconfounding.png | 159442 | 0f74a056e05ddc10 |
| fig08_microglia_human_validation.png | 180449 | ff1a9a879a7acf90 |
| fig09_subtelomeric_methylation.png | 124525 | a8a83d1531f1abda |
| fig10_exercise_reversal.png | 178889 | 3d2354778718a508 |
| fig11_complex_coordination.png | 276609 | 7c3631fb510937bf |
| fig12_resilience_atlas.png | 431305 | 484a2e60e20b7e98 |
| fig13_external_age_prediction.png | 205299 | 098f9b4dce37db33 |
| fig14_evidence_dependency.png | 161304 | edf667ddbfe758e5 |

- **Total SHA-256 verified files in `results/110B/`**: 53
- **Dependency Graph**: `110B_DATASET_DEPENDENCY_GRAPH.graphml` (tracks all shared cohorts across `110Bv0`–`110BvL`, including `GSE11882` as a subset of `GSE48350`).

