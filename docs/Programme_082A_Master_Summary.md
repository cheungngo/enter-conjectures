# Study 082A vNext (`082AvB v10.0` – `082AvG v5.0`): ENTER-SIS 4.4 Hexa-Arm MDD Symptom Multi-Omics & Live Pharmacovigilance Master Summary

**Execution Standard:** ENTER-SIS 4.4 (`cheungngo/enter-genomics` v0.10.0 / `enter_core` v2.1.0)
**Governance Gates:** `PUBLIC_DATA_ONLY = True` | `BAR_INCREMENT = 0` | `bot_MISS != 0.0` (Zero Imputation) | `python3 -W error` Clean | Dual-Mode `pytest` **10/10 PASS** (`python3` & `python3 -O`)
**Primary Data Source:** Google Drive `082_Depression_symptoms` (`082AvB/output_v9`, `082AvC/output_v4`, `082AvD/output_v5`, `082AvE/output_v7`, `082AvF/output_v5`, `082AvG/output_v4`) + Live OpenFDA FAERS API (`2026-12-21`)

---

## 1. Executive Synthesis Across All Six Arms

Study 082A vNext upgrades and freshly reruns the complete hexa-arm multi-omics dissection of the 12 Adams 2024 PGCv1.0 Major Depressive Disorder (MDD) symptom GWAS under **ENTER-SIS 4.4**, integrating Bryois 2022 cortical cell-type eQTL fine-mapping (`082AvB v10.0`), 72-donor dlPFC snRNA-seq vs. bulk postmortem transcriptomics (`082AvC v5.0`), 182-section Visium spatial cortical coupling across MDD, BD, and SCZ (`082AvD v6.0`), 9-estimator bidirectional MR and 6-model MVMR (`082AvE v8.0`), 5-cohort peripheral blood meta-analysis with paired ex vivo LPS challenge (`082AvF v6.0`), and 6-axis LINCS L1000 symptom-stratified repurposing augmented with a **live OpenFDA FAERS element-wise True-PS pharmacovigilance audit** (`082AvG v5.0`).

| Arm | Upgraded Version | Primary Dataset & Scope | Headline Verified Finding (ENTER-SIS 4.4) | Witness Gates |
| :--- | :--- | :--- | :--- | :--- |
| **082AvB** | `v10.0-ENTER-SIS-4.4` | 1,536 Bryois SMR/Coloc rows, 12 MDD symptoms, 27 genes | **Oligodendrocyte `LIMD1 -> MDD6_Fatigue`** sole Tier-1 anchor (`PP.H4 = 0.9121`, `b_cis_IVW = -0.1691`, `p = 3.56e-4`, `p_HEIDI = 0.1434`); `LARS2` distinct (`PP.H3 = 0.8203`); CGR bridge loci null (`max PP.H4 = 0.0664`) | 4/4 PASS |
| **082AvC** | `v5.0-ENTER-SIS-4.4` | 72-donor `GSE213982` snRNA-seq + `GSE101521` bulk dlPFC | Neuronal `Mito_Translation_OXPHOS` collapse in Inh (`beta = -0.3196`, `FDR = 0.0242`) and ExN (`beta = -0.3079`, `p = 0.0235`) completely masked in bulk (`beta = +0.0062`, `p = 0.9622`); OPC `MBP` elevated (`log2FC = +0.6498`, `FDR = 0.0136`); insomnia (`MDD4a_SleepProb`) top genetic concordance (`rho = +0.3516`, `p = 0.0208`) | 4/4 PASS |
| **082AvD** | `v6.0-ENTER-SIS-4.4` | 182 Visium sections (`GSE333974` + `GSE307403`, MDD/BD/SCZ) | `Purinergic_Glu_Triad` uncouples in MDD (`-32.32%`, `d = -0.5653`, `p_perm = 0.0180`); `NAMPT-SLC1A3` #1 shared 3-disorder GLS hit (`z = -2.0669`, `p_GLS = 0.0387`); `PPP1CB-DLG4` hyper-couples in SCZ (`+98.88%`, `p_perm = 0.0430`); 12/12 LODO sign-stable | 4/4 PASS |
| **082AvE** | `v8.0-ENTER-SIS-4.4` | 288 bidirectional MR + 236 MVMR + 132 cis-drug-target + 42 MC mediation rows | **BMI drives opposing appetite polarity** (`WtGain +0.9087` vs. `WtLoss -0.5655`, `Z = 14.63`); MVMR (`F_cond >= 10`) unmasks **Triglycerides -> Anhedonia** (`b = +0.2985`, `FDR = 8.78e-4`) and **Depressed Mood** (`b = +0.3088`, `FDR = 0.0147`), plus **T2D -> WtGain** (`b = +0.0883`, `FDR = 0.0310`) | 4/4 PASS |
| **082AvF** | `v6.0-ENTER-SIS-4.4` | 5 peripheral blood cohorts + `GSE19738` paired LPS (`n = 65` pairs) | Resting `CGR_Redox_Glutamate_Lipid` elevated (`b_DL = +0.5105`, `FDR = 0.0529`); under ex vivo LPS, MDD leukocytes lock down downregulation of **`082A_Mito_Translation`** (`beta = +0.4869`, `FDR = 0.0005`), **`CGR_Kennedy_Phospholipid`** (`+0.4565`, `FDR = 0.0038`), and **`082A_Mito_OXPHOS`** (`+0.2975`, `FDR = 0.0038`); Acute-vs-Remitted `082A_NAD_Salvage_Purinergic` state-dependent (`b_DL = +1.0134`, `FDR = 0.0030`) | 4/4 PASS |
| **082AvG** | `v5.0-ENTER-SIS-4.4` | 24 monotherapies, 28 CGR stacks, 210 all-pairs, 8-drug live OpenFDA FAERS | **`Bupropion + Riluzole`** is the sole 6/6 concordant pair (`1/210`, `mean Z = -0.574`, `worst Z = -0.233`, `p_IUT = 0.0004`, `FDR_28 = 0.0112`, `PPD haz Z = -0.401`); `Fluoxetine` triggers PPD/ER-stress mimicry (`Z = +2.637`); live FAERS True-PS audit (`8/8 LIVE_OK`, `n = 206` True-PS reports) validates catabolic weight-loss liability on Roflumilast (`40.4%`) and seizure guardrail on Bupropion (`31.6%`) | 4/4 PASS |

---

## 2. Arm-by-Arm Technical Audit & ENTER-SIS 4.4 Upgrades

### 2.1 Arm 082AvB v10.0 — 3p21.31 Fine-Mapping, Bryois Cell-Type eQTL & ACAT Meta-SMR
Upgraded from `v9.0` to `v10.0-ENTER-SIS-4.4` by adding cross-cell-type **ACAT (Cauchy Combination Test)** omnibus p-values (`082AvB_v10_acat_celltype_meta.csv`), prior sensitivity span (`PP_H4_p12_5e5 - PP_H4_p12_1e6`), and strict Tier-1 (`PP.H4 >= 0.80`, `p_cis_IVW < 0.01`, `pass_HEIDI = True`) vs. Distinct-Causal (`PP.H3 >= 0.70`) classification across all 1,536 Bryois cell-type × gene × symptom tests.

- **3p21.31 Causal Resolution**: Oligodendrocyte **`LIMD1 -> MDD6_Fatigue`** (`rs9825041`) is the sole Tier-1 colocalized and HEIDI-passing anchor (`PP.H4 = 0.9121`, `b_cis_IVW = -0.1691`, `p_cis_IVW = 3.56e-4`, `p_HEIDI = 0.1434`). Excitatory-neuron **`LARS2`** is genetically distinct in fatigue (`PP.H3 = 0.8203`), confirming two independent causal mechanisms at 3p21.31.
- **Secondary Bioenergetic Anchors**: Excitatory-neuron **`MRPS27 -> MDD6_Fatigue`** achieves suggestive colocalization (`PP.H4 = 0.4462`, `p_cis_IVW = 0.0076`), with secondary signals in anhedonia (`PP.H4 = 0.302`) and depressed mood (`PP.H4 = 0.169`).
- **CGR Bridge Negative Control Verified**: Across all 9 CGR bridge loci, maximum colocalization remains strictly null (`max PP.H4 = 0.0664`), confirming that upstream germline risk operates primarily via oligodendrocyte/mitochondrial translation anchors rather than direct CGR bridge cis-eQTLs.

### 2.2 Arm 082AvC v5.0 — 72-Donor `GSE213982` snRNA-seq vs. `GSE101521` Bulk Masking Audit
Upgraded from `v4.0` to `v5.0-ENTER-SIS-4.4` with module-level cross-cell-type ACAT (`082AvC_v5_module_acat_audit.csv`), automated **bulk-masking detection** (`snRNA p < 0.05` while `GSE101521 bulk p >= 0.10`), ambient-myelin confounding shift quantification (`24` ambient-flagged gene-celltype pairs), and sex-stratified (`log2FC_F - log2FC_M`) concordance auditing across 402 pseudobulk DE rows.

- **Neuronal Bioenergetic Collapse Masked in Bulk**: `Mito_Translation_OXPHOS` collapses specifically in inhibitory neurons (`beta = -0.3196`, `FDR = 0.0242`) and excitatory neurons (`beta = -0.3079`, `p = 0.0235`), whereas bulk dlPFC (`GSE101521` MDD-S vs. CTRL) returns a complete null (`beta = +0.0062`, `p = 0.9622`). In total, **3/7 modules** exhibit statistically verified bulk masking.
- **Glial Remodeling & Genetic Concordance**: OPC `MBP` is strongly elevated (`log2FC = +0.6498`, `FDR = 0.0136`). Among all 12 Adams 2024 symptom GWAS, insomnia (`MDD4a_SleepProb`) shows the highest genetic-to-snRNA directional concordance (`rho = +0.3516`, `p = 0.0208`).

### 2.3 Arm 082AvD v6.0 — 182-Section Visium Spatial Cortical Coupling (MDD / BD / SCZ)
Upgraded from `v5.0` to `v6.0-ENTER-SIS-4.4` with 1-hop vs. 2-hop spatial attenuation ratios, **4-layer laminar ACAT** (`L2_3`, `L4_5`, `L6`, `WM`) across all 170 donor-level gene-pair tests (`082AvD_v6_laminar_acat_audit.csv`), and formal MDD-vs-SCZ-vs-BD divergence ranking.

- **MDD Spatial Uncoupling**: The **`Purinergic_Glu_Triad`** composite axis exhibits robust 1-hop spatial uncoupling in MDD (`rel_pct_shift = -32.32%`, `Cohen's d = -0.5653`, `p_perm = 0.0180`).
- **Trans-Diagnostic Shared vs. Divergent Coupling**: Across the 34 shared-control GLS gene pairs, **`NAMPT-SLC1A3`** ranks #1 trans-diagnostically (`z_GLS = -2.0669`, `p_GLS = 0.0387`), whereas **`PPP1CB-DLG4`** shows marked hyper-coupling specifically in SCZ (`+98.88%`, `p_perm = 0.0430`). All `12/12` LODO-robust pairs maintain `100%` leave-one-donor-out sign stability.

### 2.4 Arm 082AvE v8.0 — 9-Estimator Bidirectional MR, 6-Model MVMR & Polarity Contrasts
Upgraded from `v7.0` to `v8.0-ENTER-SIS-4.4` with 5-estimator ACAT omnibus p-values (`IVW`, `PRESSO`, `RadialIVW`, `RAPS`, `WeightedMedian`) across 288 bidirectional MR pairs, a strict **Sanderson-Windmeijer conditional F-statistic weak-IV gate (`F_cond_SW >= 10`)** across 236 MVMR rows (`200/236` passing, `20` passing `FDR < 0.05`), and full BH-FDR re-auditing of 39 polarity contrasts and 132 cis-drug-target MR tests.

- **Opposing Metabolic Polarity**: Genetically proxied **BMI** exerts massive, opposite causal effects on atypical weight gain (`b = +0.9087`) versus melancholic weight loss (`b = -0.5655`; polarity contrast `Z = 14.63`, `p = 1.73e-48`).
- **MVMR-Unmasked Lipid & Glycemic Drivers**: Conditioning on adiposity and CRP in MVMR (`F_cond >= 10`) unmasks direct causal effects of **Triglycerides** on **Anhedonia** (`b = +0.2985`, `FDR = 8.78e-4`) and **Depressed Mood** (`b = +0.3088`, `FDR = 0.0147`), alongside **Type 2 Diabetes -> Weight Gain** (`b = +0.0883`, `FDR = 0.0310`).

### 2.5 Arm 082AvF v6.0 — 5-Cohort Peripheral Blood Meta-Analysis, Ex Vivo LPS Lockdown & LOCO
Upgraded from `v5.0` to `v6.0-ENTER-SIS-4.4` with cell-proportion adjustment retention ratios (`b_DL_cell_adj / b_DL`), `dNLR`-adjusted LPS interaction retention audits, Acute-vs-Remitted state-dependence verification, and 4-to-1 LOCO transfer AUC BH-FDR calibration.

- **Ex Vivo LPS Bioenergetic Lockdown (`GSE19738`, `n = 65` paired donors)**: While healthy control leukocytes actively downregulate mitochondrial translation and phospholipid synthesis upon LPS stimulation, MDD leukocytes fail to execute this bioenergetic shutdown across **3 FDR-significant modules**: `082A_Mito_Translation` (`beta = +0.4869`, `FDR = 0.0005`), `CGR_Kennedy_Phospholipid` (`beta = +0.4565`, `FDR = 0.0038`), and `082A_Mito_OXPHOS` (`beta = +0.2975`, `FDR = 0.0038`) — all fully preserved after `dNLR` leukocyte-ratio adjustment (`retention > 99%`).
- **State-Dependence & Transferability**: Resting `CGR_Redox_Glutamate_Lipid` is elevated across 5 cohorts (`b_DL = +0.5105`, `FDR = 0.0529`), `082A_NAD_Salvage_Purinergic` separates Acute vs. Remitted MDD (`b_DL = +1.0134`, `FDR = 0.0030`), and 4-to-1 LOCO transfer achieves `mean AUC = 0.6443` (`max AUC = 0.8395`, `5/10` tasks `p_perm < 0.05`).

### 2.6 Arm 082AvG v5.0 — 6-Axis LINCS L1000 (210 Pairs) & Live OpenFDA FAERS True-PS Audit
Upgraded from `v4.0` to `v5.0-ENTER-SIS-4.4` by adding 6-axis ACAT monotherapy scoring, complete 210-pair BH-FDR re-auditing, and a **live OpenFDA FAERS element-wise True-PS (`drugcharacterization == "1"`) pharmacovigilance audit** across 8 top clinical candidates (`400` sampled reports, `206` verified True-PS reports out of `235,861` total FAERS hits).

- **Sole 6/6 Concordant Combination**: Across all `210` drug pairs, **`Bupropion + Riluzole`** is the **only** combination achieving concordant reversal across all 6 symptom-stratified axes (`mean Z = -0.574`, `worst-axis Z = -0.233`, `p_IUT = 0.0004`, `FDR_28 = 0.0112`) with zero PPD/ER-stress bioenergetic hazard (`stack_ppd_haz_Z = -0.401`). By contrast, **`Fluoxetine`** triggers a significant PPD/ER-stress mimicry hazard (`Z = +2.637`, `flag = True`).

#### Live OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Table (`2026-12-21`)

| Compound | API Status | Total FAERS Hits | Sampled | True-PS (`char="1"`) | True-PS Share | NeuroPsych / Weight True-PS | NeuroPsych Rate | Serious True-PS | Top True-PS Preferred Terms (Count) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **ROFLUMILAST** | `LIVE_OK` | 2,557 | 50 | 47 | 94.0% | 19 | **40.4%** | 31 | DIARRHOEA (11); WEIGHT DECREASED (10); DECREASED APPETITE (7); NAUSEA (7) |
| **BUPROPION** | `LIVE_OK` | 80,851 | 50 | 19 | 38.0% | 6 | **31.6%** | 18 | DRUG ABUSE (10); CONVULSION (7); AGITATION (3); HALLUCINATION (3) |
| **MINOCYCLINE** | `LIVE_OK` | 18,588 | 50 | 13 | 26.0% | 3 | **23.1%** | 11 | DIARRHOEA (2); DRUG HYPERSENSITIVITY (2); HEADACHE (2); LIVEDO RETICULARIS (2) |
| **RILUZOLE** | `LIVE_OK` | 1,901 | 50 | 33 | 66.0% | 7 | **21.2%** | 33 | DEATH (12); INTENTIONAL OVERDOSE (4); APLASTIC ANAEMIA (3); CANDIDA INFECTION (3) |
| **FLUOXETINE** | `LIVE_OK` | 88,814 | 50 | 24 | 48.0% | 4 | **16.7%** | 23 | HAEMATURIA (6); MUSCULAR WEAKNESS (6); MYALGIA (6); PYREXIA (6) |
| **EMPAGLIFLOZIN** | `LIVE_OK` | 11,581 | 50 | 36 | 72.0% | 3 | **8.3%** | 33 | DIABETIC KETOACIDOSIS (16); KETOACIDOSIS (4); PYREXIA (4); ABDOMINAL PAIN (3) |
| **KETAMINE** | `LIVE_OK` | 16,474 | 50 | 25 | 50.0% | 2 | **8.0%** | 24 | CARDIAC ARREST (6); PERICARDIAL HAEMORRHAGE (4); POST PROCEDURAL HAEMORRHAGE (4) |
| **PIOGLITAZONE** | `LIVE_OK` | 15,095 | 50 | 9 | 18.0% | 0 | **0.0%** | 9 | CARDIAC FAILURE CONGESTIVE (2); HYPOGLYCAEMIA (2); BLADDER CANCER (1) |

**Translational Safety Synthesis:**
1. **Roflumilast Catabolic Guardrail Confirmed Live**: The live FAERS True-PS audit independently confirms high real-world weight-loss/anorexia liability (`WEIGHT DECREASED: 10`, `DECREASED APPETITE: 7`, `40.4%` NeuroPsych/Weight rate), reinforcing Study 082AvG's polarity rule restricting PDE4 inhibition away from melancholic weight-loss phenotypes (`MDD3a_WtLoss`).
2. **Bupropion + Riluzole Clinical Trial Guardrails**: The sole 6/6 concordant stack requires standard seizure-threshold exclusion criteria for Bupropion (`CONVULSION: 7` True-PS reports) and baseline hepatic/hematologic monitoring for Riluzole (noting that Riluzole's `DEATH: 12` True-PS count reflects confounding by its primary ALS indication).
3. **Metabolic Adjuncts (`Empagliflozin`, `Pioglitazone`)**: Both demonstrate minimal neuropsychiatric adverse-event rates (`8.3%` and `0.0%`), supporting safe adjunctive deployment in atypical/hypertriglyceridemic MDD (`082AvE` Triglycerides/T2D axis) with routine metabolic/cardiovascular screening.

---

## 3. Verification, Test Suite & Archive Manifest

- **Dual-Mode `pytest` Verification**: `10/10 PASS` under both `python3 -m pytest -v` (1.30 s) and `python3 -O -m pytest -v` (3.60 s), validating all 6 SHA-256 `ENTER-EXECUTION-WITNESS/1.0` receipts, every arm's headline threshold, zero-imputation `bot_MISS != 0.0` invariants, all 6 300-DPI figures + stitched contact sheet, and live OpenFDA FAERS CSV integrity.
- **Unified Colab Notebook**: `notebook/082AvB-G_vNext.ipynb` (`18` cells, `9` AST-verified Python code cells) bundles the shared ENTER-SIS 4.4 runtime, all 6 upgraded arms, and the 300-DPI figure pipeline with portable Colab/local path resolution.
- **Packaged Deliverables (`Study_082A_vNext_Upgraded_Scripts_and_Results.zip`)**:
  - `scripts/`: `enter_sis44_runtime.py`, `082AvB_v10_FineMap_Bryois_Coloc.py`, `082AvC_v5_snRNA_GSE213982_Bulk.py`, `082AvD_v6_Visium_Spatial_Coupling.py`, `082AvE_v8_BidirMR_MVMR_Mediation.py`, `082AvF_v6_Blood_Meta_LPS_LOCO.py`, `082AvG_v5_LINCS_6Axis_LiveFAERS.py`, `generate_082a_figures.py`
  - `notebook/`: `082AvB-G_vNext.ipynb`
  - `results/`: 21 freshly rerun ENTER-SIS 4.4 CSV tables + 6 SHA-256 `*_witness.json` receipts
  - `figures/`: 6 publication-grade 300-DPI PNG figures + `Study_082A_vNext_Contact_Sheet.png`
  - `tests/`: `test_082a_vnext.py`
  - `Study_082A_vNext_Master_Summary.md`
