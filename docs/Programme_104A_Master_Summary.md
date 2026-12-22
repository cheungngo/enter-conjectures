# Study 104A vNext — Master Summary: Maca (*Lepidium meyenii*) Fatigue & Avolition Multi-Arm Human Genetic, Network, Brain, Peripheral Blood & LINCS L1000 Validation

**Programme:** Study 104A (`104AvA` v9.0 – `104AvE` v6.0)  
**Governance & Engine:** ENTER-SIS 4.4 | `cheungngo/enter-genomics` v0.10.0 | `BAR_INCREMENT = 0` | `PUBLIC_DATA_ONLY = True`  
**Verification Status:** 5/5 Arms Graded `S1/A+` | 11/11 Dual-Mode `pytest` PASS (`python3` and `python3 -O`) | Live Ensembl GRCh38 (35/35) & Live OpenFDA FAERS Element-Wise True-PS (6/6) Verified  

---

## 1. Executive Synthesis & Cross-Arm Epistemic Verdict

Study 104A evaluates whether the multi-target pharmacology of *Lepidium meyenii* (Maca)—spanning endocannabinoid/PPAR-$\alpha$ macamides (`Tier1_eCB_PPAR`), HPA-axis/glucocorticoid/synaptic rescue (`Tier2_HPA_Synaptic`), mitochondrial biogenesis and translation (`Tier3_Mito_Biogenesis`, `Tier3_Mito_Transl`), and cholinergic/gut-5-HT axes (`Tier4_Cholinergic_Gut5HT`)—aligns with human genetic, protein-network, postmortem brain, peripheral blood/PBMC, and transcriptomic perturbation evidence for post-OCD/anxiety avolition and atypical fatigue.

Upgrading all five arms (`104AvA` v9.0, `104AvB` v6.0, `104AvC` v6.0, `104AvD` v6.0, `104AvE` v6.0) under **ENTER-SIS 4.4** with strict compartment quarantine (M3), multi-prior colocalization sensitivity, cell-type/NLR confounding adjustment, and live public API audits yields five decisive conclusions:

1. **Zero H2 Causal Promotion in Human Genetics (`104AvA` v9.0):** Across 1,020 Bryois 2022 single-cell brain SMR/HEIDI/coloc pairs, **0/1,020** pass the strict Four-Gate causal audit (`H2_CAUSAL = 0`, `BAR_INCREMENT = 0`). Two loci (`SYN2` Astrocytes $\to$ `SCZ_PGC3`; `BCHE` Oligodendrocytes $\to$ `Anxiety_Strom2026`) are explicitly **prior-sensitive** across $p_{12} \in \{10^{-6}, 10^{-5}, 5\times10^{-5}\}$. Only **1/299** Adams 2024 multi-brain TWAS pairs survives FDR < 0.05 (**`ACHE` $\to$ `twas_MDD4a_sleepProb`**, $Z = +3.879, \text{FDR} = 0.0313$). **FAAH C385A (`rs324420`)** is null for atypical fatigue ($Z = +0.321, p = 0.748$) and melancholic depression ($Z = +0.808, p = 0.419$), refuting a naive single-enzyme FAAH-inhibition mechanism for Maca fatigue rescue.
2. **Dense CNS Network Proximity Is Hub-Dominated & Cutoff-Sensitive (`104AvB` v6.0):** In zero-overlap STRING v12 (cutoff 700), `Maca_Composite_All32` ($Z = -4.854$) and `Combo_Riluzole_Maca` ($Z = -4.425$) achieve strong CNS5 proximity, and **50/50** pillar pairs satisfy CAT(0) non-positive curvature (`15/50` strict refinement). However, **91/95 (95.8%)** CNS proximity signals are `SINGLE_HUB_DOMINATED` (anchored by `SIRT1`, `CREB1`, `DLG4`, `AKT1`), and **12/12** M7 RVW certificates are `CUTOFF_SENSITIVE` across STRING 400/700/900 (max $\text{RVW} = 0.5088$). Degree-matched empirical bridge hubs (`NOS1AP`, `IAH1`, `SLC17A7`, `SLC6A4`, `DAGLA`; 20/20 FDR = 0.0133) localize the Maca–disease interface to glutamatergic/serotonergic synaptic transmission.
3. **Postmortem Cortical Dysregulation Centers on `BDNF` & Mitochondrial Survival Ratios (`104AvC` v6.0):** Across `GSE53987` (PFC_BA46, Hippocampus, Striatum), **4/165** regional module contrasts survive FDR < 0.05—led by `PFC_BA46` `MDD_vs_SCZ` `Ratio_Mito_Survival_BCL2_vs_BAX` ($t = -4.166, \text{FDR} = 0.0107$)—and **8/31** nominal contrasts survive cell-type composition adjustment. In the M3-quarantined two-cohort dlPFC MDD meta-analysis (`GSE53987` + `GSE101521`), **6/7** genes pool concordantly, **`BDNF`** survives FDR < 0.05 ($Z = -2.958, \text{FDR} = 0.0186$), **`NTRK2`** is nominal ($Z = -2.378, \text{FDR} = 0.0522$), and **`TFAM`** is quarantined (`CONE_DISCORDANT`).
4. **Peripheral Blood Baseline Signals Attenuate Under NLR Adjustment, While Ex Vivo LPS Mitochondrial Translation Lockdown Is a True Polygenic Pass (`104AvD` v6.0):** In the 5-cohort peripheral blood/PBMC meta-analysis, NLR cell-composition adjustment attenuates **`MMP9` by 58.0%** ($Z = +3.737 \to +1.569, p = 0.117$) and **`SIRT3` by 53.9%** ($Z = -3.024 \to -1.394, p = 0.163$), whereas **`TNF` strengthens** ($Z = +2.751 \to +2.922, p = 0.00348$) and **`TLR2`** survives ($Z = +2.351, p = 0.0187$). Crucially, under `GSE19738` paired ex vivo LPS challenge ($n = 65$ pairs), **`Maca_Tier3_Mito_Transl`** achieves the strongest polygenic signal in the entire study ($t = +4.722, p = 1.45\times10^{-5}, \text{FDR} = 1.01\times10^{-4}, t_{\Delta\text{NLR-adj}} = +4.718$, `POLYGENIC_PASS` $\eta_1 = 0.1976$, LOO Stouffer $Z = +6.723$). Tissue-matched LOCO AUC confirms **PBMC = 0.841** (`0.718–0.963`) vs **Whole Blood = 0.453** (`0.417–0.492`), validating M3 compartment quarantine.
5. **Simplex-Minimax 6-Axis Repurposing Stacks + Live OpenFDA FAERS Pharmacovigilance (`104AvE` v6.0):** **11/16** LINCS L1000 stacks achieve 6-of-6 concordant axis reversal at IUT FDR < 0.05, led by **`Combo_Riluzole_Maca_GR`** (mean $Z = -0.732$, simplex-optimal worst axis $Z = -0.336$, $\text{FDR} = 0.0052$, `BALANCED_STACK`) and **`Combo_Bup_Ril_OEA_GR`** (worst axis $Z = -0.279$, simplex worst $Z = -0.350$, $\text{FDR} = 0.0016$, `BALANCED_STACK`). Live OpenFDA FAERS element-wise `patient.drug[]` True-PS auditing (6/6 clinical/proxy drugs verified) shows **Riluzole** carries a substantially lower neuropsychiatric AE share (**6.79%**, 47% True-PS) than **Bupropion** (**18.94%**, 59% True-PS) or SSRIs (**Fluoxetine 16.72%**, **Sertraline 17.25%**), while **Mifepristone** has low overall neuropsychiatric share (**2.99%**) but high primary-suspect attribution (**88% True-PS**) when neuropsychiatric AEs occur.

---

## 2. Suite Architecture & Upgrade Matrix (`104AvA` – `104AvE`)

| Arm | Prior Version | Upgraded Version | Key vNext Scientific & ENTER-SIS 4.4 Upgrades | Primary Output Verification | Grade |
| :--- | :---: | :---: | :--- | :--- | :---: |
| **`104AvA`** | v8.0-Enter | **v9.0** | Live Ensembl GRCh38 verification (35/35 loci + `SYN1` chrX `CHR_X_NOT_COVERED`), Bryois multi-prior coloc sensitivity ($p_{12} \in \{10^{-6}, 10^{-5}, 5\times10^{-5}\}$), Four-Gate audit, Adams TWAS BH-FDR reverification, M3 polarity-flip quantification | Ensembl 35/35 OK; 0/1,020 4-gate H2; 2 prior-sensitive; 1 TWAS FDR<0.05 (`ACHE`); 1,094/1,639 M3 flips | **S1/A+** |
| **`104AvB`** | v5.0-Enter | **v6.0** | Strict zero-overlap CNS5 vs blood-quarantined STRING v12 audit, W+/- single-hub dominance breakdown, CAT(0) curvature contraction summary, M7 RVW cutoff certificates (400/700/900), empirical bridge hubs | 95 CNS700 pairs (91 hub-dominated); 50/50 CAT(0) (15 strict); 12/12 M7 cutoff-sensitive; 20/20 bridge hubs FDR=0.0133 | **S1/A+** |
| **`104AvC`** | v5.0-Enter | **v6.0** | `GSE53987` 3-region module cell-type attenuation audit, M3-quarantined 2-cohort dlPFC MDD meta (`BDNF`/`NTRK2`/`TFAM`), transdiagnostic GLS & M2 Stouffer, circuit coherence & M7 covariate RVW | 31/165 mod $p<0.05$ (4 FDR<0.05, 8 survive cell-adj); 6/7 dlPFC concordant (`BDNF` FDR=0.0186); 10/15 M7 cov-sensitive | **S1/A+** |
| **`104AvD`** | v5.0-Enter | **v6.0** | 5-cohort HKSJ/DL NLR cell-adjustment attenuation (`MMP9`, `SIRT3`, `TNF`, `TLR2`), `GSE19738` paired ex vivo LPS lockdown polygenic audit, tissue-matched LOCO AUC (PBMC vs WholeBlood) | 3/23 genes FDR<0.05 (2 NLR-surviving); 3/7 LPS modules FDR<0.05 (`Maca_Tier3_Mito_Transl` $\eta_1=0.1976$); PBMC AUC 0.841 vs WB 0.453 | **S1/A+** |
| **`104AvE`** | v5.0-Enter | **v6.0** | 6-axis LINCS L1000 simplex-minimax stack & IUT audit, M3 lineage/kinetic cone quarantine, M7 RVW stability, **LIVE OpenFDA FAERS element-wise `patient.drug[]` True-PS safety audit (6/6 drugs)** | 11/16 stacks 6/6 concordant & IUT FDR<0.05; 6/6 live FAERS API OK with element-level True-PS verification | **S1/A+** |

---

## 3. Arm-by-Arm Quantitative Findings

### 3.1 `104AvA` v9.0 — Human Genetics, Multi-Prior Colocalization & Live Ensembl GRCh38 Audit

- **Live Ensembl GRCh38 Verification:** All **35/35** Maca/benchmark genes resolved cleanly (`ensembl_api_status = OK`). **`SYN1`** was explicitly typed as **`CHR_X_NOT_COVERED`** (`chrX`, 0/17 autosomal GWAS traits) rather than coerced to `0.0`, preserving typed `bot_MISS` integrity under ENTER-SIS M6.
- **35-Gene $\times$ 17-Trait Simes/$M_{\text{eff}}$/ACAT:** Across 578 autosomal gene-trait pairs, **24/578** pass `FDR_meff < 0.05`, led by **`RELA` $\to$ `SCZ_PGC3`** (`rs11227250`, lead $p = 2.635\times10^{-8}$, $M_{\text{eff}}$ $p = 1.06\times10^{-6}$, $\text{FDR} = 3.60\times10^{-5}$).
- **Bryois 2022 Cell-Type SMR & Multi-Prior Colocalization Sensitivity ($N = 1,020$ pairs):**

| Trait | Gene | Cell Type | $b_{\text{SMR}}$ | $p_{\text{SMR}}$ | $p_{\text{HEIDI}}$ | $\text{PP.H4}$ ($10^{-6}$) | $\text{PP.H4}$ ($10^{-5}$) | $\text{PP.H4}$ ($5\times10^{-5}$) | Prior-Sensitive (0.80) | Four-Gate H2 |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `SCZ_PGC3` | **`SYN2`** | Astrocytes | +0.0964 | 0.00151 | 0.187 | 0.1377 | 0.6149 | **0.8887** | **Yes** | Fail (H1) |
| `Anxiety_Strom2026` | **`BCHE`** | Oligodendrocytes | +0.0245 | 0.00302 | 0.620 | 0.1052 | 0.5405 | **0.8547** | **Yes** | Fail (H1) |
| `SCZ_PGC3` | **`CREB1`** | Oligodendrocytes | +0.1329 | 0.00962 | 0.790 | 0.0430 | 0.3101 | 0.6921 | No | Fail (H1) |
| `SCZ_PGC3` | **`BCHE`** | Oligodendrocytes | +0.0265 | 0.01311 | 0.829 | 0.0121 | 0.1090 | 0.3795 | No | Fail (H1) |
| `eoMDD_Nordic2025` | **`SOD2`** | Excitatory | +0.3543 | 0.01315 | 0.395 | 0.0036 | 0.0346 | 0.1520 | No | Fail (H1) |

- **Adams 2024 Multi-Brain TWAS ($N = 299$ pairs):** Only **`ACHE` $\to$ `twas_MDD4a_sleepProb`** passes Benjamini-Hochberg FDR < 0.05 ($Z = +3.879, p = 1.05\times10^{-4}, \text{FDR} = 0.0313$, top tissue `Brain_Amygdala_spredixcan`). Nominal runners-up include **`AKT1` $\to$ `twas_MDD3a_weightLoss`** ($Z = +3.222, \text{FDR} = 0.190$), **`MGLL` $\to$ `twas_MDD6_fatigue`** ($Z = -2.932, \text{FDR} = 0.336$), and **`DLG4` $\to$ `twas_MDD5b_psychomotorSlow`** ($Z = -2.718, \text{FDR} = 0.415$).
- **M3 Symptom Polarity Discordance:** **1,094 / 1,639 (66.7%)** cross-symptom gene pairs exhibit `POLARITY_FLIP` across sleep/catabolic vs mood/fatigue cones, led by `ACHE` (`MDD4a_sleepProb` $+3.879$ vs `MDD1_depressed` $-1.737$, Cochran $Q = 15.77, p = 7.2\times10^{-5}$) and `NFE2L2` (`MDD7_worthless` $-2.497$ vs `MDD4b_sleepMore` $+2.015$, $Q = 10.18, p = 0.00142$).
- **FAAH C385A (`rs324420`) 17-Trait Audit:** Found in **17/17** traits (`min p = 0.0702`). Cognitive-Affective domain Stouffer $Z = -1.743$ ($p = 0.0814, I^2 = 0.0\%$, 4/4 protective negative), whereas Atypical Fatigue ($Z = +0.321, p = 0.748$) and Melancholic ($Z = +0.808, p = 0.419$) are null.

---

### 3.2 `104AvB` v6.0 — Strict Zero-Overlap STRING v12 Network Pharmacology & CAT(0) Curvature

- **Zero-Overlap CNS5 Proximity (STRING 700, 95 pairs; 19 blood mechanisms M3-quarantined):**

| Mechanism | Mean Strict CNS5 Guney $Z$ | Mean Strict wRWR $Z$ | Mean $W^{\pm}$ $\eta_1$ | Dominant Driver Hub | Hub-Dominance Status |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **`Maca_Composite_All32`** | **-4.854** | +0.289 | 0.471 | `SIRT1` | Single-Hub Dominated |
| **`Combo_Riluzole_Maca`** | **-4.425** | +0.417 | 0.509 | `SIRT1` | Single-Hub Dominated |
| **`Combo_Bup_Ril_Maca`** | **-4.098** | +0.367 | 0.508 | `SIRT1` | Single-Hub Dominated |
| **`Maca_Genetically_Anchored`** | **-3.907** | +0.719 | 0.608 | `SIRT1` | Single-Hub Dominated |
| **`Maca_Black_MacamideRich`** | **-3.719** | +0.261 | 0.403 | `CREB1` | Single-Hub Dominated |
| **`Combo_Bupropion_Maca`** | **-3.555** | +0.368 | 0.606 | `SIRT1` | Single-Hub Dominated |

- **Geometry & Sensitivity Audits:** **50/50** pillar pairs satisfy CAT(0) non-positive curvature (`15/50` strict refinement, max $\kappa_{\text{anc}} = 0.1288$; `35/50` flat shared orthant). However, **12/12** M7 RVW certificates across STRING 400/700/900 are **`CUTOFF_SENSITIVE`** (max $\text{RVW} = 0.5088$), and **91/95 (95.8%)** CNS700 mechanism-module pairs are `SINGLE_HUB_DOMINATED`.
- **Empirical Degree-Matched Bridge Hubs (20/20 FDR = 0.0133):** Top bridges between Maca targets and CNS5 disease modules are **`NOS1AP`** ($Z = 13.63$, deg = 12), **`IAH1`** ($Z = 13.55$, deg = 13), **`SLC17A7`** ($Z = 11.33$, deg = 38), **`SLC6A4`** ($Z = 8.00$, deg = 31), and **`DAGLA`** ($Z = 7.95$, deg = 10). Strict Cheng complementary-exposure synergy holds in **242/315 (76.8%)** CNS pairs.

---

### 3.3 `104AvC` v6.0 — Postmortem Brain (`GSE53987` 3-Region & `GSE101521` dlPFC) Validation

- **Regional Module Contrasts & Cell-Type Attenuation (`GSE53987`, 165 tests):** **31/165** reach $p < 0.05$, **4/165** survive FDR < 0.05, and **8/31** survive cell-type composition adjustment ($p_{\text{cell-adj}} < 0.05$):
  - `PFC_BA46` | `MDD_vs_SCZ` | **`Ratio_Mito_Survival_BCL2_vs_BAX`**: $t = -4.166, p = 3.23\times10^{-4}, \text{FDR} = 0.0107 \to t_{\text{cell-adj}} = -2.432, p = 0.0240$ (survives).
  - `PFC_BA46` | `BD_vs_CTRL` | **`Ecotype_Red_GABA_Polysacc`**: $t = +3.496, p = 0.00154, \text{FDR} = 0.0325 \to t_{\text{cell-adj}} = +2.582, p = 0.0161$ (survives).
  - `PFC_BA46` | `BD_vs_CTRL` | **`Tier3_Mito_Biogenesis`**: $t = +3.291, p = 0.00263, \text{FDR} = 0.0325 \to t_{\text{cell-adj}} = +2.512, p = 0.0188$ (survives).
  - `Hippocampus` | `SCZ_vs_CTRL` | **`Tier3_Mito_Biogenesis`**: $t = +3.338, p = 0.00256, \text{FDR} = 0.0788 \to t_{\text{cell-adj}} = +1.617, p = 0.120$ (attenuates).
- **M3-Quarantined Two-Cohort dlPFC MDD Meta-Analysis (`GSE53987` + `GSE101521`):**

| Gene | Tier | `GSE53987` PFC $t$ | `GSE101521` dlPFC FC | M3 Cone Status | Pooled Stouffer $Z$ | $p_{\text{meta}}$ | $\text{FDR}_{\text{dlPFC}}$ |
| :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: |
| **`BDNF`** | `Tier2_Synaptic_Rescue` | -2.510 | -0.496 | `CONCORDANT_POOLED` | **-2.958** | **0.00309** | **0.0186** |
| **`NTRK2`** | `Tier2_Synaptic_Rescue` | -1.248 | -0.247 | `CONCORDANT_POOLED` | **-2.378** | **0.01738** | 0.0522 |
| `DLG4` | `Tier2_Synaptic_Rescue` | +0.675 | +0.144 | `CONCORDANT_POOLED` | +1.667 | 0.09554 | 0.1911 |
| `SIRT1` | `Tier3_Mito_Biogenesis` | +1.530 | +0.012 | `CONCORDANT_POOLED` | +1.184 | 0.23647 | 0.3547 |
| `SIRT3` | `Tier3_Mito_Biogenesis` | +0.976 | +0.016 | `CONCORDANT_POOLED` | +0.896 | 0.37040 | 0.3835 |
| `GPX1` | `Tier3_Mito_Biogenesis` | -0.673 | -0.053 | `CONCORDANT_POOLED` | -0.872 | 0.38345 | 0.3835 |
| **`TFAM`** | `Tier3_Mito_Biogenesis` | -0.196 | +0.031 | **`CONE_DISCORDANT`** | `bot_MISS` | `bot_MISS` | `bot_MISS` |

- **Circuit Coherence & Covariate Sensitivity:** Within-donor `PFC_BA46_to_Striatum` coherence of `Ratio_Mito_Survival_BCL2_vs_BAX` shifts sharply in SCZ ($\rho_{\text{case}} = -0.411$ vs $\rho_{\text{ctrl}} = +0.548, Z = -2.651, p = 0.00803$). Across all 15 region $\times$ contrast panels, **10/15** are `COVARIATE_SENSITIVE` under M7 RVW (max $\text{RVW} = 0.3818$).

---

### 3.4 `104AvD` v6.0 — 5-Cohort Blood/PBMC NLR Attenuation & `GSE19738` Ex Vivo LPS Lockdown

- **5-Cohort HKSJ/DL Per-Gene NLR Cell-Adjustment Attenuation ($N = 23$ genes):**

| Gene | Base DL $Z$ | Base $p_{\text{DL}}$ | Base $\text{FDR}_{\text{DL}}$ | NLR-Adjusted DL $Z$ | NLR-Adjusted $p$ | NLR Attenuation (%) | Survives NLR ($p < 0.05$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`MMP9`** | +3.737 | 0.000186 | **0.0043** | +1.569 | 0.1166 | **58.0%** | No (Neutrophil-confounded) |
| **`SIRT3`** | -3.024 | 0.002491 | **0.0286** | -1.394 | 0.1633 | **53.9%** | No (NLR-confounded) |
| **`TNF`** | +2.751 | 0.005949 | **0.0456** | **+2.922** | **0.0035** | **-6.2% (Strengthens)** | **Yes** |
| **`TLR2`** | +2.418 | 0.015625 | 0.0807 | **+2.351** | **0.0187** | **2.8%** | **Yes** |
| `NFE2L2` | +2.375 | 0.017552 | 0.0807 | +1.045 | 0.2962 | 56.0% | No |
| `IL1B` | +2.208 | 0.027212 | 0.1043 | +0.440 | 0.6601 | 80.1% | No |

- **Module-Level NLR Attenuation:** `Ecotype_Red_GABA_Polysacc` passes unadjusted DL FDR (`Z = +2.815, FDR = 0.0293`) but attenuates 51.7% after NLR adjustment (`Z = +1.359, p = 0.174`). Zero baseline peripheral blood modules survive NLR adjustment at $p < 0.05$.
- **`GSE19738` Paired Ex Vivo LPS Challenge ($n = 65$ pairs) — Standout Polygenic Survivor:**
  - **`Maca_Tier3_Mito_Transl`**: $t_{\text{Dx}\times\text{LPS}} = +4.722, p = 1.45\times10^{-5}, \text{FDR} = 1.01\times10^{-4}$, completely invariant to $\Delta\text{NLR}$ adjustment ($t_{\Delta\text{NLR-adj}} = +4.718$), **`POLYGENIC_PASS`** ($\eta_1 = 0.1976$, LOO Stouffer $Z = +6.723$). Nine individual genes pass FDR < 0.05, led by `MRPL34` ($t = +3.345, \text{FDR} = 0.0298$), `MRPS27` ($t = +3.111, \text{FDR} = 0.0300$), `MRPL15` ($t = +2.811, \text{FDR} = 0.0361$), `LARS2` ($t = +2.785$), and `AGPAT3` ($t = +2.704$).
  - `Ecotype_Raw_LowMacamide` ($t = +3.114, \text{FDR} = 0.0099$) and `Maca_Tier3_Mito_Biogenesis` ($t = +2.585, \text{FDR} = 0.0284$) also pass FDR < 0.05 but are single-hub dominated (`COX5A`).
- **Tissue-Matched LOCO Transfer AUC:** After NLR residualization, **PBMC achieves mean AUC = 0.841** (`0.718–0.963`, $n = 2$ cohorts), whereas **Whole Blood collapses to 0.453** (`0.417–0.492`, $n = 3$ cohorts)—demonstrating that cross-compartment pooling between PBMC and Whole Blood is invalid.

---

### 3.5 `104AvE` v6.0 — 6-Axis LINCS L1000 Simplex-Minimax Capstone & Live OpenFDA FAERS True-PS Audit

- **Background Axis Orthogonality:** Max off-diagonal $|r| = 0.380$ across the 6 symptom/bioenergetic axes, confirming non-redundant target geometry.
- **Top Optimized Repurposing Stacks (11/16 achieve 6/6 concordant reversal & IUT FDR < 0.05):**

| Stack | $k$ | Mean 6-Axis $Z$ | Equal Worst-Axis $Z$ | Simplex-Opt Worst-Axis $Z$ | $\text{FDR}_{\text{IUT}}$ | Member Balance | Simplex Weights ($w^*$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **`Combo_Riluzole_Maca_GR`** | 2 | **-0.732** | -0.082 | **-0.336** | **0.0052** | `BALANCED_STACK` | `Riluzole:0.68, T2_Mifepristone_GR:0.32` |
| **`Combo_Riluzole_Maca_GR_SIRT1`** | 3 | **-0.633** | -0.148 | **-0.365** | **0.0052** | `BALANCED_STACK` | `Riluzole:0.59, T2_Mifepristone_GR:0.33, T3_Resveratrol:0.08` |
| `Benchmark_Bupropion_Riluzole` | 2 | -0.580 | -0.233 | -0.277 | **0.0048** | `SINGLE_DRUG_CARRIED` | `Bupropion:0.56, Riluzole:0.44` |
| `Maca_Core_GR_SIRT1` | 2 | -0.550 | -0.054 | -0.182 | **0.0053** | `SINGLE_DRUG_CARRIED` | `T2_Mifepristone_GR:0.61, T3_Resveratrol:0.39` |
| `Combo_Riluzole_Galantamine` | 2 | -0.524 | -0.088 | -0.111 | **0.0052** | `SINGLE_DRUG_CARRIED` | `Riluzole:0.45, T4_Galantamine:0.55` |
| **`Combo_Bup_Ril_OEA_GR`** | 4 | -0.519 | **-0.279** | **-0.350** | **0.0016** | `BALANCED_STACK` | `Bupropion:0.01, Riluzole:0.30, T1_OEA_PPARa:0.32, T2_Mifepristone_GR:0.37` |

- **M3 Lineage/Kinetic Cone Quarantine & M7 Stability:** Across 44 drug $\times$ stratum contrasts (Neural vs Metabolic; Acute 6h vs Sustained 24h), **15/44** exhibit sign flips and **9/44** are typed `BOT_MISS_SPARSE_STRATUM`. Monotherapy ranking is stable ($\text{RVW} = 0.1286$), while stack weighting is `CUTOFF_SENSITIVE` ($\text{RVW} = 0.1667$).
- **LIVE OpenFDA FAERS Element-Wise `patient.drug[]` True-PS Safety Audit (6/6 API OK):**  
  Querying neuropsychiatric AE terms (`SUICIDAL IDEATION`, `DEPRESSION`, `ANXIETY`, `INSOMNIA`, `FATIGUE`, `AGITATION`, `CONFUSIONAL STATE`) with element-level `drugcharacterization == "1"` verification (`n = 100` sampled per drug):

| Drug | Study 104A Role | Total FAERS Reports | Broad Neuropsych AE Reports | Neuropsych AE Share (%) | Element-Verified True-PS Rate (%) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`Mifepristone`** | `Maca_T2_GR_Antag_Proxy` | 4,676 | 140 | **2.99%** | **88.0%** (88/100) |
| **`Riluzole`** | `082A_GluClear_Backbone` | 1,901 | 129 | **6.79%** | **47.0%** (47/100) |
| **`Galantamine`** | `Maca_T4_Cholinergic_Proxy` | 3,643 | 405 | **11.12%** | **44.0%** (44/100) |
| **`Fluoxetine`** | `SSRI_Cotherapy_Comparator` | 88,814 | 14,852 | **16.72%** | **42.0%** (42/100) |
| **`Sertraline`** | `SSRI_Cotherapy_Comparator` | 148,573 | 25,621 | **17.25%** | **44.0%** (44/100) |
| **`Bupropion`** | `NDRI_Benchmark_Backbone` | 80,851 | 15,315 | **18.94%** | **59.0%** (59/100) |

---

## 4. Verification, Provenance & Archive Inventory

- **Dual-Mode Test Suite (`tests/test_104a_vnext.py`):** **11/11 PASS** under both `python3 -m pytest` (0.25 s) and `python3 -O -m pytest` (0.94 s), verifying `BAR_INCREMENT == 0`, `PUBLIC_DATA_ONLY == True`, `ENTER-EXECUTION-WITNESS/1.0`, SHA-256 `ENTER-MANIFEST/4.4` digests, strict JSON (`allow_nan=False`), Ensembl 35/35 + `SYN1` chrX typing, multi-prior coloc sensitivity, CAT(0) invariants, dlPFC M3 quarantine, NLR attenuation, LPS polygenic pass, and live OpenFDA FAERS True-PS bounds.
- **Publication Figures (300 DPI, Visually Inspected):**
  - `Fig1_104AvA_v9_Genetics_MultiPrior_TWAS.png`
  - `Fig2_104AvB_v6_STRING_Network_BridgeHubs.png`
  - `Fig3_104AvC_v6_Postmortem_Brain_dlPFC.png`
  - `Fig4_104AvD_v6_Blood_NLR_LPS_Lockdown.png`
  - `Fig5_104AvE_v6_LINCS_Stacks_LiveFAERS.png`
  - `Study_104A_vNext_contact_sheet.png`
- **Unified Colab Notebook:** `104AvA-E_vNext.ipynb` (portable across Google Colab with Drive mount and standalone Linux VM).
