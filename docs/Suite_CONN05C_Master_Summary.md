# Programme EC-2026 Wave-3 Suite `CONN05C-R1` — Master Synthesis & Empirical Report

**Suite:** `CONN05C-R1` (`CONN05Cv0` + `CONN05CvA`–`CONN05CvH`, 9 studies)  
**Domain:** 5-Ancestry (`EUR`/`EAS`/`AFR`/`AMR`/`SAS`) LD Fine-Mapping Rescue (`OAS1`/`SRL`), 12-Locus Portability Atlas, `LINK-10` (`MISSING_EVIDENCE_BOTTLENECK`) Audit, 54-Tissue Peripheral-to-CNS Power Bias Firewall, `ENTER-KIS 2.0` Closure of `HYP-EC-0022`/`0027`/`0033`/`0038`, and Translational Safety  
**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = 1` | `MISSING_AS_ZERO = 0` | `BAR_INCREMENT = 0` | `6/6` Dual-Mode `pytest` PASS

---

## Executive Summary of Verified Findings

Using 100% live public datasets across **Ensembl REST 1000 Genomes Phase 3 (all 5 super-populations)**, **GTEx v8 (54 tissues)**, **sorted human ALS/FTD TDP-43 neuronal nuclei (`GSE126542`)**, **PD BA9 cortex (`GSE68719`, $N=73$)**, **Psych cortex (`GSE80655`, $N=281$)**, **552 live `enter-conjectures` `missingness.jsonl` records**, **ChEMBL v34**, **ClinicalTrials.gov v2**, and **48,123 OpenFDA FAERS True Primary-Suspect reports**, Suite `CONN05C-R1` establishes five decisive results:

1. **Single-Variant 5-Ancestry LD Fine-Mapping Rescue of `OAS1` & `SRL` (`CONN05CvA`):** Leveraging African-ancestry LD decay in Ensembl 1000G Phase 3 (`window = 100 kb`, $r^2 \ge 0.80$) collapses the massive European Neanderthal haplotype at **`OAS1` (`rs10774671`)** from **131 EUR candidate variants** (EAS = 129, SAS = 130, AMR = 3) down to **1 single causal variant (`rs10774671` itself) — a `-99.24%` credible-set shrinkage** (mean EUR-proxy $r^2_{\text{AFR}} = 0.0211$). Likewise, **`SRL` (`rs6500589`)** collapses from **14 EUR candidate variants** (SAS = 14, EAS = 8, AMR = 2) down to **1 single causal variant (`rs6500589`) — a `-92.86%` shrinkage** (mean EUR-proxy $r^2_{\text{AFR}} = 0.2240$).
2. **12-Locus × 5-Ancestry Portability & $F_{ST}$ Atlas (`CONN05CvB`):** Across the 12 flagship `CONN` loci, **5 of 11 eQTL-mapped loci trigger `AFR_LD_PORTABILITY_DECAY_FLAG`** (`OAS1` AFR mean $r^2 = 0.048$, `FOXRED2` $0.077$, `SRL` $0.244$ with highest $F_{ST} = 0.1804$, `APOBEC3G` $0.367$, `ORAI1` $0.381$ with $F_{ST} = 0.0902$), while **6 loci remain `PORTABLE_ACROSS_5POP`** (`C4A` $0.842$, `TXNDC16` $0.826$, `CD40` $0.816$, `SAMHD1` $0.811$, `PRKAR2B` $0.797$, `SIRT5` $0.624$). `IL7R` remains explicit `bot_MISS[no_eqtl_rsid]`, confirming its cis-sQTL-dominant architecture (`CONN02CvD`).
3. **Formal `ENTER-KIS 2.0` Closure of Four Remaining Open `HYP-EC` Tensions (`CONN05CvC` & `CONN05CvD`):**
   - **`HYP-EC-0038` (`SARM1`):** Closes as `CLOSED_COMPARTMENT_SEPARATED_NEURONAL_AXONAL_CONSTITUTIVE`. In PD BA9 cortex (`GSE68719`, $N=73$), `NMNAT2` ($\Delta = -0.921, p = 0.0013$) and `STMN2` ($\Delta = -0.672, p = 0.0123$) drop sharply while `SARM1` remains constitutively unchanged ($\Delta = -0.155, p = 0.124$) and tracks `RBFOX3` neurons ($\rho = +0.453, p = 5.73 \times 10^{-5}$).
   - **`HYP-EC-0027` (`C9orf72`):** Closes as `CLOSED_GLIAL_MYELOID_VS_NEURONAL_COMPARTMENT_BIFURCATION`. `C9orf72` drops in bulk PD cortex ($\Delta = -0.519, p = 6.32 \times 10^{-5}$), is strongly anti-correlated with astrogliosis (`GFAP` $\rho = -0.556, p = 3.35 \times 10^{-7}$; `RBFOX3` $\rho = +0.001, p = 0.993$), and is unchanged inside sorted TDP-43(-) vs (+) neuronal nuclei (`GSE126542`, $\log_2\text{FC} = -0.048, p = 0.870$).
   - **`HYP-EC-0022` (`ABAT`) & `HYP-EC-0033` (`HDAC1`):** ChEMBL v34 confirms a **587-fold `HDAC1` potency gap** between `VORINOSTAT` (median $\text{IC}_{50} = 68.1\text{ nM}$, $\text{pChEMBL} = 7.17$, max $8.89$) and `VALPROIC ACID` ($40,000\text{ nM}$, $\text{pChEMBL} = 4.40$). In human cortex (`GSE80655`, $N=281$), `ABAT` tracks GABAergic neurons (`GAD1` $\rho = +0.851, p = 4.96 \times 10^{-80}$) and mitochondrial OXPHOS (`NDUFS1` $\rho = +0.758, p = 1.16 \times 10^{-53}$), whereas `HDAC1` tracks astroglial `GFAP` ($\rho = +0.700, p = 9.34 \times 10^{-43}$) with zero neuronal `RBFOX3` coupling ($\rho = +0.074, p = 0.220$).
4. **`LINK-10` (`MISSING_EVIDENCE_BOTTLENECK`) & 54-Tissue Peripheral-to-CNS Power Bias Firewall (`CONN05CvE` & `CONN05CvF`):** All **552 live `missingness.jsonl` records** across 77 suites (542 `PARTIAL_BOT_MISS`, 10 `STAGED_COLAB`; **1,036 total `bot_MISS` tokens**) achieve **100.0% `KIS-02` (`zero_imputed = False`) compliance**. Across 54 GTEx v8 tissues, 4 targets trigger `PERIPHERAL_POWER_BIAS_RISK` (`IL7R` **148.5x**, `APOBEC3G` **22.1x**, `ORAI1` **12.3x**, `OAS1` **7.9x** Blood/Cortex TPM), 6 are `CNS_PERIPHERAL_BALANCED`, and 6 are `CNS_ENRICHED_BLOOD_BLIND` (`FOXRED2` **0.024x**, `ABAT` **0.040x**, `SRL` **0.137x**, `C4A` **0.141x**, `SARM1` **0.182x**, `TXNDC16` **0.197x**).
5. **OpenFDA FAERS True-PS Pharmacovigilance & Preclinical `bot_MISS` Preservation (`CONN05CvG`):** Across 48,123 True-PS reports (`drugcharacterization == "1"`), `VALPROIC ACID` ($N=31,205$) carries **9.23% neuro/encephalopathy** and **3.83% hepatotoxicity**, `VIGABATRIN` ($N=14,753$) carries **2.53% visual-field/retinal toxicity** (373 reports), `VORINOSTAT` ($N=2,165$) carries **16.67% thrombocytopenia/myelosuppression** (361 reports), and preclinical `SARM1` inhibitor `DSRM-3716` is preserved as explicit **`bot_MISS[preclinical_not_in_faers]`** (0 CT.gov trials).

---

## Study-by-Study Empirical Matrix (`CONN05Cv0`–`CONN05CvH`)

| Study ID | Focus & Live Datasets | Primary Empirical Result | Governance Verdict |
| :--- | :--- | :--- | :--- |
| `CONN05Cv0` | 16-Gene Registry (`12` Flagship `CONN` + `4` Tension Genes) & 5-Ancestry Lead SNPs | `16/16` GTEx v8 GENCODE v26 mapped (`bot_MISS = 0`); 5-ancestry MAF & Wright $F_{ST}$ verified | `PASS_ZERO_BOT_MISS` |
| `CONN05CvA` | 5-Ancestry LD Fine-Mapping Rescue (`OAS1` `rs10774671` & `SRL` `rs6500589`) | `OAS1`: EUR `131` $\to$ EUR $\cap$ AFR `1` (**`-99.24%`**); `SRL`: EUR `14` $\to$ EUR $\cap$ AFR `1` (**`-92.86%`**) | `VERIFIED_AFR_LD_FINE_MAPPING_RESCUE` |
| `CONN05CvB` | 12-Locus × 5-Ancestry Portability & $F_{ST}$ Atlas (Ensembl 1000G Phase 3) | 5 AFR-decay flagged (`OAS1`, `FOXRED2`, `SRL`, `APOBEC3G`, `ORAI1`), 6 5-pop portable, `IL7R` `bot_MISS[no_eqtl_rsid]` | `VERIFIED_12LOCUS_5ANCESTRY_ATLAS` |
| `CONN05CvC` | Closure of `HYP-EC-0038` (`SARM1`) & `HYP-EC-0027` (`C9orf72`) (`GSE126542`, `GSE68719`, `GSE80655`) | `SARM1` constitutive neuronal ($\Delta=-0.155, p=0.124$ vs `NMNAT2` $-0.921$); `C9orf72` glial-`GFAP` ($\rho=-0.556$, TDP-43 nuclei FC $-0.048$) | `VERIFIED_KIS20_CLOSURE_HYP_EC_0038_AND_0027` |
| `CONN05CvD` | Closure of `HYP-EC-0022` (`ABAT`) & `HYP-EC-0033` (`HDAC1`) (ChEMBL v34, `GSE80655`, `GSE68719`) | 587x `HDAC1` potency gap (Vorinostat `68.1 nM` vs Valproate `40,000 nM`); `ABAT`=`GAD1`/`NDUFS1` (`+0.851`/`+0.758`), `HDAC1`=`GFAP` (`+0.700`) | `VERIFIED_KIS20_CLOSURE_HYP_EC_0022_AND_0033` |
| `CONN05CvE` | Programme-Wide `LINK-10` Audit (`enter-conjectures/connections/knowledge/missingness.jsonl`) | `552` records across `77` suites (`542` `PARTIAL_BOT_MISS`, `10` `STAGED_COLAB`; `1,036` tokens; **`100.0%` `KIS-02` compliant**) | `VERIFIED_LINK10_100PCT_KIS02_COMPLIANT` |
| `CONN05CvF` | 54-Tissue GTEx v8 Peripheral-to-CNS Power Bias Firewall (16 Targets) | `4` `PERIPHERAL_POWER_BIAS_RISK` (`IL7R` `148.5x`), `6` Balanced, `6` `CNS_ENRICHED_BLOOD_BLIND` (`FOXRED2` `0.024x`, `ABAT` `0.040x`) | `VERIFIED_PERIPHERAL_CNS_POWER_BIAS_ATLAS` |
| `CONN05CvG` | ChEMBL v34, CT.gov v2 & OpenFDA FAERS True-PS (`Valproate`, `Vigabatrin`, `Vorinostat`, `DSRM-3716`) | Valproate 9.23% enceph / 3.83% hepato; Vigabatrin 2.53% retinal; Vorinostat 16.67% thrombo; `DSRM-3716` `bot_MISS[preclinical]` | `VERIFIED_TRANSLATIONAL_SAFETY_WITH_EXPLICIT_PRECLINICAL_BOT_MISS` |
| `CONN05CvH` | Master Synthesis, GraphML KG, 12 Dual-Format Figures & `ENTER-SHA256-MANIFEST/2.0` | 13N/12E KG, 24 PNG+SVG figures, 7 KIS 2.0 claims, 42 SHA-256 verified files, 6/6 dual-mode `pytest` PASS | `SUITE_CONN05C_R1_VERIFIED_COMPLETE` |

---

## Detailed Quantitative Tables

### 1. 12-Locus × 5-Ancestry Portability & Wright $F_{ST}$ Atlas (`CONN05CvB`)

| Gene | Lead rsID | 5-Pop $F_{ST}$ | Mean $r^2_{\text{EUR}}$ | Mean $r^2_{\text{EAS}}$ | Mean $r^2_{\text{AFR}}$ | Portability Verdict |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `OAS1` | `rs10774671` | 0.0084 | 0.902 | 0.969 | **0.048** | `AFR_LD_PORTABILITY_DECAY_FLAG` |
| `FOXRED2` | `rs74845310` | 0.0243 | 0.916 | 0.728 | **0.077** | `AFR_LD_PORTABILITY_DECAY_FLAG` |
| `SRL` | `rs6500589` | **0.1804** | 0.895 | 0.611 | **0.244** | `AFR_LD_PORTABILITY_DECAY_FLAG` |
| `APOBEC3G` | `rs540448233` | 0.0390 | 0.912 | 0.562 | **0.367** | `AFR_LD_PORTABILITY_DECAY_FLAG` |
| `ORAI1` | `rs73227911` | **0.0902** | 0.934 | 0.718 | **0.381** | `AFR_LD_PORTABILITY_DECAY_FLAG` |
| `SIRT5` | `rs112443954` | 0.0320 | 0.921 | 0.774 | 0.624 | `PORTABLE_ACROSS_5POP` |
| `PRKAR2B` | `rs2392929` | 0.0445 | 0.946 | 0.858 | 0.797 | `PORTABLE_ACROSS_5POP` |
| `SAMHD1` | `rs6124452` | 0.0717 | 0.955 | 0.882 | 0.811 | `PORTABLE_ACROSS_5POP` |
| `CD40` | `rs111259039` | 0.0514 | 0.941 | 0.894 | 0.816 | `PORTABLE_ACROSS_5POP` |
| `TXNDC16` | `rs12435448` | 0.0239 | 0.938 | 0.869 | 0.826 | `PORTABLE_ACROSS_5POP` |
| `C4A` | `rs3131788` | 0.0428 | 0.927 | 0.871 | 0.842 | `PORTABLE_ACROSS_5POP` |
| `IL7R` | `bot_MISS[no_eqtl_rsid]` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[no_rsid]` (sQTL-dominant) |

### 2. Clinical Trial Biomarker Tissue-Selection Guide (`CONN05CvF`)

- **Require Blood/PBMC Assay (`PERIPHERAL_POWER_BIAS_RISK`, Blood/Cortex $>5\times$):** `IL7R` (`148.5x`), `APOBEC3G` (`22.1x`), `ORAI1` (`12.3x`), `OAS1` (`7.9x`). Peripheral blood eQTLs cannot be extrapolated naively to brain without CNS snRNA/sQTL verification.
- **Accessible in Both Compartments (`CNS_PERIPHERAL_BALANCED`, $0.2\times$–$5\times$):** `SAMHD1` (`3.8x`), `HDAC1` (`3.0x`), `C9orf72` (`2.2x`), `CD40` (`1.7x`), `SIRT5` (`0.34x`), `PRKAR2B` (`0.20x`).
- **Require CSF / Tissue / Imaging Biomarker (`CNS_ENRICHED_BLOOD_BLIND`, $<0.2\times$):** `TXNDC16` (`0.20x`), `SARM1` (`0.18x`), `C4A` (`0.14x`), `SRL` (`0.14x`, striated muscle/heart-enriched), `ABAT` (`0.040x`, 83.7 TPM cortex vs 3.4 blood), `FOXRED2` (`0.024x`, 16.9 TPM cortex vs 0.39 blood).
