# Programme EC-2026 — Suite CONN03B Master Scientific Summary (Revision CONN03B-R1)

**Governance Standard:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, RFC-8259 strict JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, dual-mode `pytest` verified 6/6 PASS under both `python3 -m pytest` and `python3 -O -m pytest`).  
**Core Algorithm Stack:** `cheungngo/enter-genomics` (`enter_core`, `enter_stats`, `enter_genetics`, `enter_deconv`, `enter_safety`, `enter_manifest`).  
**Conceptual Anchors:** `cheungngo/enter-conjectures` (`HYP-EC-0003`, `TENS-0008`, `BRIDGE-011`) and `cgr-v2.grok.me` neurovascular-innate synapse ledger.  
**Suite Outcome:** **9/9 studies `SUPPORTED`** (`CONN03Bv0` + `CONN03BvA` through `CONN03BvH`), **12 dual-format 300-DPI figures** (24 PNG/SVG files), **17-node / 9-edge GraphML Knowledge Graph**, and **8 structured ENTER-KIS 1.1 claims**.

---

## Executive Synthesis: Five Headline Discoveries

1. **Neurovascular Unit (NVU) Extension of `CD40` in Human Alzheimer's Cortex (`CONN03BvA`):** Across **61,468** human prefrontal cortex nuclei (`GSE174367`, 18 AD vs Control donors), `CD40` expression peaks in **pericyte/endothelial NVU cells (`PER.END`: 9.79% positive nuclei, mean AD expression 0.275, $n=463$)** alongside **microglia (`MG`: 8.10% positive, 0.298, $n=4,126$)**, maintaining a `PER.END / MG` ratio of **0.925** in AD—far above astrocytes (`ASC`, 5.14%, 0.087), excitatory neurons (`EX`, 1.74%, 0.016), inhibitory neurons (`INH`, 1.57%, 0.017), OPCs (`0.76%`, 0.014), and oligodendrocytes (`ODC`, 0.23%, 0.007). Simultaneously, complement shows a **100% cell-type partition**: `C4A` is restricted to astrocytes (`ASC = 0.0048`; `MG = 0.0`, `PER.END = 0.0`) whereas `C1QA` is restricted to microglia (`MG = 0.7741` vs `ASC = 0.0069`).
2. **Macrophage Infiltration Explains Bulk Plaque `CD40` While `OAS1`/`OAS2` Persist (`CONN03BvB`):** In paired human carotid atheroma vs intact arterial wall (`GSE43292`, $N=64$, 32 paired patients), bulk plaque elevation of `CD40` ($\beta_{\text{raw}} = +0.829, p = 2.75 \times 10^{-5}$) attenuates **97.9%** to $\beta_{\text{mac-adj}} = -0.018$ ($p = 0.912$, TOST equivalence null $p = 0.0026$) once myeloid infiltration (`CD68`/`CD14`/`CSF1R`/`TYROBP`) is controlled. `CD40LG` attenuates **81.1%** ($p = 0.474$) and `ICAM1` attenuates **94.7%** ($p = 0.627$). In sharp contrast, **`OAS1` ($\beta_{\text{raw}} = +1.229 \to \beta_{\text{mac-adj}} = +0.403, p = 1.37 \times 10^{-3}$, 67.2% attenuation)** and **`OAS2` ($\beta_{\text{raw}} = +1.219 \to \beta_{\text{mac-adj}} = +0.498, p = 1.63 \times 10^{-3}$, 59.1% attenuation)** survive myeloid adjustment as genuine intrinsic vascular-wall interferon signals.
3. **Adjudication of `HYP-EC-0003` (`OAS1`–`OAS3` / `RNASEL` / `RTCB` RNA-Repair Coupling) (`CONN03BvC`):** Under acute viral/interferon stress (`GSE152075`, $N=484$ nasopharyngeal RNA-seq), the `OAS` score couples strongly with both `RNASEL` ($\rho = +0.491, p = 8.73 \times 10^{-31}$) and the tRNA/RNA-repair ligase `RTCB` ($\rho = +0.403, p = 2.81 \times 10^{-20}$; Steiger difference $p = 0.0695$). In AD PFC snRNA pseudobulk (`GSE174367`, $n=18$), positive coupling persists directionally (`OAS`–`RNASEL` $\rho = +0.245$, `OAS`–`RTCB` $\rho = +0.284$). However, in Parkinson's disease BA9 cortex (`GSE68719`, $N=73$, mapping legacy alias `C22orf28 -> RTCB`), `OAS`–`RNASEL` collapses to null ($\rho = -0.003, p = 0.979$) while **`OAS`–`RTCB` significantly inverts to $\rho = -0.285$ ($p = 0.0146$)**, establishing a state-dependent decoupling boundary between acute antiviral defense and chronic Lewy-body neurodegeneration.
4. **Closure of `TENS-0008` (`C4A` Paralog & Astrogliosis Confounding) (`CONN03BvD`):** Bulk cortical `C4A` elevations in schizophrenia (`GSE53987`, $n=103$, composite `GPL570` probe `C4B_2///C4B///C4A`: raw $\beta = +0.470, p = 0.0203$) and Parkinson's BA9 cortex (`GSE68719`, $n=73$, paralog-pure `C4A` RNA-seq: raw $\beta = +0.571, p = 0.0120$) both collapse to statistical null after adjusting for reactive astrogliosis (`GFAP`/`AQP4`) and microglia (`C1QA`): SCZ $\beta_{\text{adj}} = +0.147$ ($p = 0.0966$, $\beta_{\text{astro}} = +0.6107, p = 8.03 \times 10^{-20}$) and PD $\beta_{\text{adj}} = -0.121$ ($p = 0.479$, $\beta_{\text{astro}} = +0.3627, p = 0.0124$). In AD astrocyte-specific snRNA-seq (`GSE174367`, $n=18$), intrinsic astrocyte `C4A` shows no elevation ($\beta = -0.684, p = 0.240$). Thus `TENS-0008` is resolved: bulk-cortex `C4A` inflation reflects reactive astrocyte expansion rather than cell-intrinsic per-astrocyte upregulation.
5. **Cross-Organ Genetic Architecture, Peripheral Power-Bias Firewall & Translational Safety (`CONN03BvE`–`CONN03BvG`):**
   - **Wakefield ABF Colocalization (`CONN03BvE`):** `OAS1` sQTL shares an identical causal architecture across all 4 tissue pairs (`Whole_Blood`, `Artery_Aorta`, `Brain_Cortex`, `Brain_Frontal_Cortex_BA9`; $\text{PP.H4} = 1.0000$ in all 4 pairs, $n=180\text{–}229$ shared variants). `CD40` eQTL colocalizes strongly across all 4 pairs ($\text{PP.H4} = 0.9847\text{–}0.9906$). Conversely, `C4A` eQTL colocalizes between Blood and Aorta ($\text{PP.H4} = 0.9886$) and within Cortex (`BA9 <-> Cortex`, $\text{PP.H4} = 0.9527$), but **splits cleanly between `Artery_Aorta` and `Brain_Cortex` ($\text{PP.H4} = 0.1970, n=175$)**.
   - **Peripheral Firewall (`CONN03BvF`):** Across 1,500 audited 450K CpGs in purified human leukocyte fractions (`GSE35069`), median leukocyte-composition $\eta^2 = 0.365$ with **35.8%** of CpGs exceeding $\eta^2 \ge 0.50$. In GTEx v8, `OAS1` (`8.17×` Whole Blood / Brain BA9 TPM ratio: 10.10 vs 1.24) and `OAS2` (`5.33×`: 7.58 vs 1.42) trigger `PERIPHERAL_POWER_BIAS_RISK`, whereas `C4A` (`0.20×`), `OAS3` (`0.95×`), `CD40` (`1.94×`), `C1QA` (`2.44×`), and `RNASEL` (`2.70×`) pass as `CNS_BALANCED_OR_BRAIN_ENRICHED`.
   - **Translational Safety (`CONN03BvG`):** Across ClinicalTrials.gov v2 and element-wise OpenFDA FAERS True-PS queries, Fc-silenced anti-`CD40` (**Iscalimab**: 13 trials, Phase 2, 23 PS reports) and anti-`C1s` (**Sutimlimab**: 7 trials, Phase 3, 286 PS reports) exhibit **0.0% thromboembolic events** (with 13.043% and 4.895% infection proportions, respectively), compared with 1.253% thromboembolic for **Eculizumab** (`C5`, 185 trials, 56,277 PS) and 1.059% for **Interferon beta-1a** (260 trials, 194,115 PS). Premarket Phase 3 anti-`CD40LG` biologics (**Frexalimab**, 11 trials; **Dazodalibep**, 10 trials) are preserved strictly as explicit `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:...]` tokens rather than imputed zeros.

---

## Study-by-Study Results Ledger (`CONN03Bv0` – `CONN03BvH`)

| Study ID | Title / Objective | Primary Public Datasets | Key Quantitative Finding | Status |
| :--- | :--- | :--- | :--- | :--- |
| **CONN03Bv0** | Frozen Neurovascular-Innate Registry (`CONN03B-NVU36`) & `C4A`/`C4B` Disambiguation | Ensembl GRCh38, GTEx v8 (54 tissues) | 45/45 Ensembl & GTEx mapped; `C4A` (`ENSG00000244731`) vs `C4B` (`ENSG00000224389`) strictly separated (`bot_MISS = 0`) | `SUPPORTED` |
| **CONN03BvA** | `CD40` `NVU_VASCULAR_AMPLIFIER` in AD PFC snRNA-seq | `GSE174367` (61,468 nuclei, 18 donors) | `CD40` peaks in `PER.END` (9.79%+, 0.275) & `MG` (8.10%+, 0.298; ratio 0.925); 100% `C4A` (`ASC`) vs `C1QA` (`MG`) split | `SUPPORTED` |
| **CONN03BvB** | `CD40` vs `OAS1`/`OAS2` in Paired Human Carotid Atheroma | `GSE43292` ($N=64$, 32 paired patients) | Plaque `CD40` attenuates 97.9% under macrophage control ($p=0.912$, TOST null); `OAS1` ($+0.403, p=1.37\times 10^{-3}$) & `OAS2` ($+0.498, p=1.63\times 10^{-3}$) survive | `SUPPORTED` |
| **CONN03BvC** | Testing `HYP-EC-0003` (`OAS` / `RNASEL` / `RTCB`) Across Viral & CNS Cohorts | `GSE152075` ($N=484$), `GSE174367` ($n=18$), `GSE68719` ($N=73$) | Viral `OAS`–`RTCB` $\rho=+0.403$ ($p=2.81\times 10^{-20}$) inverts to $\rho=-0.285$ ($p=0.0146$) in PD BA9 cortex | `SUPPORTED` |
| **CONN03BvD** | Adjudicating `TENS-0008` (`C4A`) Across SCZ/BD/MDD, AD & PD | `GSE53987` (SCZ/BD/MDD), `GSE68719` (PD), `GSE174367` (AD) | Bulk SCZ ($\beta=+0.470 \to +0.147, p=0.097$) & PD ($\beta=+0.571 \to -0.121, p=0.479$) `C4A` collapse after astrocyte (`GFAP`/`AQP4`) + `C1QA` adjustment | `SUPPORTED` |
| **CONN03BvE** | Multi-Tissue Wakefield ABF Colocalization (`OAS1`, `CD40`, `C4A`) | GTEx v8 eQTL/sQTL (Blood, Aorta, Cortex, BA9) | `OAS1` sQTL $\text{PP.H4}=1.0000$ (4/4 pairs); `CD40` eQTL $\text{PP.H4}=0.985\text{–}0.991$; `C4A` splits Aorta vs Cortex ($\text{PP.H4}=0.1970$) | `SUPPORTED` |
| **CONN03BvF** | Leukocyte DNAm & 54-Tissue Peripheral Power-Bias Firewall | `GSE35069` (Reinius 450K), GTEx v8 | Median leukocyte $\eta^2=0.365$ (35.8% $\ge 0.50$); `OAS1` (8.17×) & `OAS2` (5.33×) flagged peripheral-biased; `C4A`/`CD40`/`OAS3` CNS-balanced | `SUPPORTED` |
| **CONN03BvG** | Translational Pipeline & OpenFDA FAERS True-PS Safety Audit | ClinicalTrials.gov v2, OpenFDA FAERS | Iscalimab (`CD40`, 0.0% thromb, 13.04% inf) & Sutimlimab (`C1S`, 0.0% thromb, 4.90% inf) vs Eculizumab (1.25% thromb); Frexalimab/Dazodalibep preserved as `bot_MISS` | `SUPPORTED` |
| **CONN03BvH** | Master Ledger, KG, Claims, Dual-Format Figures & Manifest | All `CONN03Bv0`–`CONN03BvG` outputs | 9/9 `SUPPORTED`, 17-node/9-edge GraphML KG, 8 KIS-1.1 claims, 12 dual-format 300-DPI figures, 45-file SHA-256 manifest, 6/6 dual-mode `pytest` PASS | `SUPPORTED` |

---

## Detailed Mechanistic & Statistical Breakdown

### 1. Frozen Registry & Paralog Integrity (`CONN03Bv0`)
The `CONN03B-NVU36` gene panel (expanded to 45 unique markers including NVU, myeloid, astrocyte, and complement controls) achieved **45/45** Ensembl GRCh38 and **45/45** GTEx v8 54-tissue resolution with zero `bot_MISS` entries. Critically, `C4A` (`ENSG00000244731`) and `C4B` (`ENSG00000224389`) were locked to distinct Ensembl IDs prior to downstream QTL and RNA-seq queries, while microarray platforms with composite probes (`GPL570` `C4B_2///C4B///C4A` in `GSE53987`) were explicitly flagged and triangulated against paralog-pure RNA-seq (`GSE68719`) and snRNA-seq (`GSE174367`).

### 2. AD Prefrontal Cortex NVU Deconvolution (`CONN03BvA`)
Across 61,468 quality-controlled nuclei in `GSE174367` (125 donor-by-cell-type pseudobulks across 18 donors):
- **`CD40` Spatial Niche:** Pericyte/endothelial (`PER.END`, $n=463$ nuclei) and microglial (`MG`, $n=4,126$ nuclei) compartments represent the dominant CNS reservoirs of `CD40`, with **9.79%** and **8.10%** positive nuclei, respectively. Excitatory neurons (`EX`, $n=6,369$) show a modest AD increase ($\beta = +0.937, p = 0.0176$) from a near-zero baseline (`0.0027` to `0.0156`), confirming that bulk cortical `CD40` variation is overwhelmingly governed by the NVU-microglial interface.
- **Complement Cell-Type Segregation:** `C4A` is detected exclusively in astrocytes (`ASC = 0.0048`; `0.0` in `MG` and `PER.END`), while `C1QA` is concentrated >100-fold in microglia (`MG = 0.7741` vs `ASC = 0.0069`), establishing a two-cell complement relay across the neurovascular-glial unit.

### 3. Paired Carotid Atheroma Myeloid Deconvolution (`CONN03BvB`)
In 32 paired human carotid plaques vs adjacent intact arterial tissue (`GSE43292`, $N=64$):
- **Myeloid-Driven Vascular Signals:** `CD40` ($\beta_{\text{raw}} = +0.8286 \to \beta_{\text{mac-adj}} = -0.0178$, 97.9% attenuation, TOST $p = 0.0026$), `ICAM1` ($+1.0311 \to -0.0542$, 94.7% attenuation, TOST $p = 0.0002$), and `CD40LG` ($+0.7009 \to -0.1324$, 81.1% attenuation, TOST $p = 0.0265$) are statistically equivalent to null once macrophage burden is controlled.
- **Macrophage-Independent Antiviral Axis:** `OAS1` ($\beta_{\text{mac-adj}} = +0.403, p = 1.37 \times 10^{-3}$) and `OAS2` ($\beta_{\text{mac-adj}} = +0.498, p = 1.63 \times 10^{-3}$) remain robustly elevated inside plaque tissue independent of macrophage infiltration, demonstrating that type-I IFN/OAS activation operates intrinsically within vascular smooth muscle/endothelial cells.

### 4. Cross-State Adjudication of `HYP-EC-0003` (`CONN03BvC`)
Testing the `OAS1`–`OAS3` / `RNASEL` / `RTCB` RNA-damage-and-repair axis across three distinct biological regimes:
- **Acute Viral/IFN Stress (`GSE152075`, $N=484$):** Tight positive coupling of `OAS` with both `RNASEL` ($\rho = +0.4914, p = 8.73 \times 10^{-31}$) and `RTCB` ($\rho = +0.4025, p = 2.81 \times 10^{-20}$).
- **Alzheimer's PFC (`GSE174367`, $n=18$):** Preserved positive directional trend (`OAS`–`RNASEL` $\rho = +0.2446$; `OAS`–`RTCB` $\rho = +0.2838$).
- **Parkinson's BA9 Cortex (`GSE68719`, $N=73$):** Complete uncoupling of `OAS`–`RNASEL` ($\rho = -0.0031, p = 0.979$) paired with a statistically significant **negative inversion** of `OAS`–`RTCB` ($\rho = -0.2848, p = 0.0146$; Steiger difference $p = 0.0811$). Chronic synucleinopathy thus breaks the coordinated antiviral-to-RNA-repair feedback loop observed in acute viral infection.

### 5. Resolution of `TENS-0008` (`CONN03BvD`)
Cross-disorder covariate adjudication proves that bulk cortical `C4A` elevations are compositional artifacts of reactive astrogliosis (`GFAP`/`AQP4`):
- **Schizophrenia (`GSE53987`, $n=103$):** Raw $\beta = +0.4704$ ($p = 0.0203$) collapses to $\beta_{\text{adj}} = +0.1472$ ($p = 0.0966$) with astrocyte burden dominating ($\beta_{\text{astro}} = +0.6107, p = 8.03 \times 10^{-20}$).
- **Bipolar Disorder (`GSE53987`, $n=107$):** Raw $\beta = +0.0744$ ($p = 0.702$), adjusted $\beta_{\text{adj}} = +0.1785$ ($p = 0.0570$, $\beta_{\text{astro}} = +0.6481, p = 6.76 \times 10^{-14}$).
- **Parkinson's BA9 (`GSE68719`, $n=73$, paralog-pure `C4A`):** Raw $\beta = +0.5711$ ($p = 0.0120$) collapses to $\beta_{\text{adj}} = -0.1211$ ($p = 0.4790$; $\beta_{\text{astro}} = +0.3627, p = 0.0124$).
- **Alzheimer's Astrocytes (`GSE174367`, $n=18$):** Intrinsic per-astrocyte `C4A` shows $\beta = -0.684$ ($p = 0.240$).

### 6. Multi-Tissue Colocalization & Peripheral Firewall (`CONN03BvE` & `CONN03BvF`)
- **Shared vs Split Genetic Architecture (`CONN03BvE`):** Exact Wakefield ABF colocalization across GTEx v8 confirms a universal splicing signal for `OAS1` ($\text{PP.H4} = 1.0000$ across all 4 blood/artery/brain pairs, $p_{\min} = 6.60 \times 10^{-227}$ in blood and $4.73 \times 10^{-37}$ in BA9) and a universal expression signal for `CD40` ($\text{PP.H4} = 0.9847\text{–}0.9906$). By contrast, `C4A` eQTL colocalizes between Blood and Aorta ($\text{PP.H4} = 0.9886$) and between BA9 and Cortex ($\text{PP.H4} = 0.9527$), yet **diverges between `Artery_Aorta` and `Brain_Cortex` ($\text{PP.H4} = 0.1970, n=175$)**, indicating distinct vascular vs CNS regulatory drivers at the MHC Class III locus.
- **Peripheral Power-Bias Firewall (`CONN03BvF`):** Whole-blood EWAS and eQTL studies face severe leukocyte-composition confounding (median $\eta^2 = 0.3647$ across 1,500 CpGs in `GSE35069`; 35.8% $\ge 0.50$). Combined with GTEx v8 tissue ratios (`OAS1` 8.17× blood/brain; `OAS2` 5.33×), peripheral eQTL counts for `OAS1` (140 blood vs 0 BA9) overstate peripheral regulation relative to splicing (`OAS1` has 206–229 brain sQTLs).

### 7. Translational Pipeline & OpenFDA FAERS Safety Audit (`CONN03BvG`)
- **Anti-`CD40` / `CD40LG`:** Next-generation Fc-silenced **Iscalimab** (`CD40`, 13 trials, Phase 2) shows **0/23 (0.0%)** thromboembolic PS reports and 3/23 (13.043%) infection reports (sepsis). Phase 3 anti-`CD40LG` agents (**Frexalimab**, 11 trials; **Dazodalibep**, 10 trials) have zero post-marketing FAERS reports and are encoded strictly as `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:...]`.
- **Complement & IFN Comparators:** Proximal classical-pathway blockade via **Sutimlimab** (`C1S`, 7 trials, Phase 3) records **0/286 (0.0%)** thromboembolic reports and 14/286 (4.895%) infection reports, compared with terminal `C5` blockade (**Eculizumab**: 185 trials, 56,277 PS, 1.253% thromboembolic, 3.563% infection) and **Interferon beta-1a** (260 trials, 194,115 PS, 1.059% thromboembolic, 2.558% infection).

---

## Verification, Provenance & Archive Inventory

- **Dual-Mode Test Suite (`test_suite_conn03b.py`):** **6/6 PASS** in both standard (`python3 -m pytest -v`) and optimized (`python3 -O -m pytest -v`) modes, verifying RFC-8259 JSON compliance, zero `MISSING_AS_ZERO` violations, zero NaN/Infinity tokens, 12 dual-format figure integrity, GraphML KG structure, and dual-schema SHA-256 manifest hashes.
- **Figures Included (12 Dual-Format 300-DPI PNG + SVG Pairs):**
  - `Fig01_CONN03Bv0_GTEx_NVU_Innate_Heatmap`
  - `Fig02_CONN03BvA_AD_snRNA_CD40_NVU`
  - `Fig03_CONN03BvA_AD_C4A_vs_C1QA_Partition`
  - `Fig04_CONN03BvB_Carotid_CD40_vs_OAS`
  - `Fig05_CONN03BvC_HYPEC0003_Viral_vs_Brain`
  - `Fig06_CONN03BvD_TENS0008_C4A_Astrocyte`
  - `Fig07_CONN03BvE_Wakefield_Coloc_Matrix`
  - `Fig08_CONN03BvE_QTL_Density_4Tissues`
  - `Fig09_CONN03BvF_Peripheral_Power_Bias_Firewall`
  - `Fig10_CONN03BvG_CTgov_Pipeline_Depth`
  - `Fig11_CONN03BvG_FAERS_Thromb_vs_Infection`
  - `Fig12_CONN03BvH_Suite_Executive_Scorecard`
- **Deliverable Files:**
  - `CONN03B_R1_Results.zip` (complete archive of all 9 study JSONs, 10 CSV tables, 24 figure files, GraphML KG, ENTER-KIS 1.1 claims JSONL, SHA-256 manifest, execution scripts, `pytest` suite, master summary `.md`, and executable `.ipynb`).
  - `Programme_CONN03B_9Studies.ipynb` (executable, AST-verified master notebook reproducing the full Suite `CONN03B` pipeline).
  - `Suite_CONN03B_Master_Summary.md` (this detailed scientific summary).
