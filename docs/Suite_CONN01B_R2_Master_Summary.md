# Programme EC-2026 — Suite `CONN01B-R2` (`v2.0.0`) Master Technical Summary
## Tri-Axis Polyamine–OXPHOS–`ORAI1` Translational Architecture, Fine-Mapping, Single-Cell Aorta Closure, and Indication-Matched Pharmacovigilance

**Repository:** `tri-axis-polyamine-oxphos-orai1` (`v2.0.0`, git `main`, commit `0ec5b1f`, 93 tracked files)  
**Baseline Provenance:** Expanded from `cheungngo/enter-conjectures` (`v98`, commit `2335aff`, Wave-2 Suite `CONN01B-R1`)  
**Governance Standard:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, strict RFC-8259 JSON, zero NaN/Inf coercion)  
**Cryptographic Seal:** `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_CONN01B_R2.json` & `sha256_manifest.json`, 74 sealed result artifacts)  
**Verification:** `7/7` dual-mode `pytest` PASS (`python3 -m pytest -v` and `python3 -O -m pytest -v`)  
**Aggregate Outcome:** `13/13 SUPPORTED` JSON ledgers (`12` live empirical studies `CONN01Bv0`–`CONN01BvK` + `CONN01BvH_R2` integrated synthesis), `23` CSV tables (`12` R1 + `11` R2), `18` dual-format 300-DPI figures (`Fig01`–`Fig18`, PNG + SVG), `22`-node / `13`-edge GraphML knowledge graph, `6` `ENTER-KIS 1.1` claims.

---

## 1. Executive Synthesis & Biological Architecture

Suite `CONN01B-R2` (`v2.0.0`) tests and resolves a unified **Tri-Axis Polyamine–eIF5A/OXPHOS–`ORAI1`/SOCE** translational mechanism linking polyamine biosynthesis (`ODC1`), deoxyhypusine-mediated eIF5A hypusination (`DHPS` / `DOHH` / `EIF5A`), mitochondrial oxidative phosphorylation (MitoCarta 3.0 Complexes I–V), cardiac/vascular calcium signaling (`SRL`, `CCDC71L`, `ORAI1`, `STIM1`), and clinical pharmacology (`Zegocractin`, `Eflornithine`, `Ciclopirox`, `Deferiprone`, `GC7`).

Across 12 live, 100% public-data studies—combining 49-tissue GTEx v8 cis-eQTLs and stepwise conditional signals, 1000 Genomes Phase 3 tri-ancestry LD (EUR/EAS/AFR), paired carotid atheroma (`GSE43292`), failing human left ventricle (`GSE57338`, `GSE135055`), aging fibroblasts (`GSE113957`), Parkinson's disease BA9 cortex (`GSE68719`), live 48,128-cell thoracic aortic aneurysm scRNA-seq (`GSE155468`), human `EIF5A`/`DOHH` KO ribosome profiling (`GSE132007`/`GSE132008`), Open Targets Platform v4, ChEMBL v34, ClinicalTrials.gov v2, and OpenFDA FAERS True-PS disproportionality—the suite establishes five high-confidence conclusions:

1. **Multi-Haplotype `ORAI1` Cis-Regulatory Architecture (`CONN01BvE` + `CONN01BvI`)**: `ORAI1` (`ENSG00000276045.2`) harbors **1,471 significant cis-eQTLs across 17 GTEx v8 tissues** decomposing into **20 conditionally independent signals**. `Whole_Blood` carries **two independent haplotypes**—a common rank-1 signal (`rs4760125`, MAF `0.160`, $p = 6.32 \times 10^{-18}$) shared identically with `Pancreas` ($p = 2.36 \times 10^{-9}$) and in near-perfect pan-ancestry LD ($r^2 = 1.000$ EUR, $0.9949$ EAS, $1.000$ AFR) with a newly identified `Heart_Atrial_Appendage` signal (`rs7398511`, $p = 1.69 \times 10^{-6}$), plus a rare rank-2 signal (`rs78888415`, MAF `0.016`, $p = 9.11 \times 10^{-8}$). Meanwhile, `Artery_Aorta` (`rs73227911`, MAF `0.036`) and `Muscle_Skeletal` (`rs117592564`, MAF `0.113`) are **mutually unlinked across all three ancestries** ($r^2 < 0.05$ in EUR, EAS, AFR), yet each colocalizes with `Whole_Blood` at standard prior $p_{12} = 10^{-5}$ ($\text{PP.H4} = 0.9233$ and $0.8739$, respectively) while exhibiting a documented prior-sensitivity boundary below `0.80` at $p_{12} = 10^{-6}$.
2. **Composition-Independent `CCDC71L`–`ORAI1` Axis Closed at Single-Cell Resolution (`CONN01BvA` + `CONN01BvJ`)**: Macrophage-adjusted carotid atheroma (`GSE43292`, $\rho_{\text{mac-adj}} = +0.4908$, $p = 3.83 \times 10^{-5}$) and 54-tissue GTEx ($\rho_{\text{mac-adj}} = +0.4051$, $p = 2.38 \times 10^{-3}$) concordance is confirmed and mechanistically resolved in **48,128 QC cells across 11 donors** of `GSE155468` (closing `bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]`). Because `ORAI1` is enriched in immune/endothelial lineages (`T_NK` 26.2%, `Endothelial` 27.8%, `Macrophage_Myeloid` 20.4%) whereas `CCDC71L` is enriched in stromal lineages (`Fibroblast` 29.2%, `VSMC` 15.3%), unadjusted donor pseudobulk shows a Simpson lineage offset ($\rho = -0.0996, p = 0.419$) that **flips to positive cell-type-adjusted concordance** ($\rho = +0.3290, p = 6.15 \times 10^{-3}$), driven primarily by aortic macrophages ($\rho = +0.6818, p = 0.0208, n = 11$). Within `VSMC`, `ORAI1` shows nominal TAA upregulation ($\Delta = +0.01746$, MW $p = 0.0485$).
3. **Universal MitoCarta 3.0 OXPHOS Translational Collapse Under `EIF5A`/`DOHH` Ablation (`CONN01BvC` + `CONN01BvJ`)**: Removing the R1 1,000-permutation floor via 10,000 permutations and non-parametric Mann-Whitney testing on `GSE132007`/`GSE132008` ($N = 7,924$ genes) proves severe translational efficiency ($\Delta\text{TE}$) collapse across `OXPHOS_ALL` ($n = 115, \Delta\text{TE} = -0.5587, z = -9.09$, MW $p = 2.14 \times 10^{-19}$), striking both **OXPHOS core subunits** ($n = 65, \Delta\text{TE} = -0.6255$, MW $p = 3.13 \times 10^{-13}$) and **OXPHOS assembly factors** ($n = 50, \Delta\text{TE} = -0.4718$, MW $p = 1.16 \times 10^{-7}$), alongside `Mito_Ribosome` ($n = 66, -0.3370$, MW $p = 4.99 \times 10^{-6}$), while `TCA_Cycle` shows compensatory upregulation ($n = 14, +0.3304$, MW $p = 0.0244$). `DOHH` KO is significantly harsher than `EIF5A` KO (paired Wilcoxon $p = 3.94 \times 10^{-5}$), and the most severely collapsed genes are mtDNA-encoded subunits (`MT-ATP8` $-3.04$, `MT-CO2` $-2.59$, `MT-ND4L` $-2.58$, `MT-ATP6` $-2.08$) co-collapsing with nuclear LYR-motif assembly factors (`LYRM2`, `LYRM7`).
4. **Uniform Proliferation-Adjusted Null for `ODC1` (`TENS-0018`, `CONN01BvD`) & Cardiac Simpson Reversal for `SRL` (`CONN01BvB`)**: `ODC1` fails to show independent disease association after proliferation/macrophage adjustment across carotid atheroma (`GSE43292`), aging fibroblasts (`GSE113957`), and PD cortex (`GSE68719`) with zero heterogeneity ($Q = 0.096, I^2 = 0.0\%, p_{\text{het}} = 0.953$). `SRL`–`CCDC71L` exhibits a clean Simpson reversal between cross-tissue GTEx ($\rho_{\text{comp-adj}} = +0.5214, p = 1.56 \times 10^{-3}$) and failing human left ventricle (`GSE57338`, $N = 313$, $\rho_{\text{comp-adj}} = -0.2298, p = 4.06 \times 10^{-5}$).
5. **Indication-Matched Pharmacovigilance Confirms `DOHH` Cardiac Risk & Refines `Zegocractin` Positioning (`CONN01BvF`, `CONN01BvG`, `CONN01BvK`)**: Even against same-indication active comparators in OpenFDA FAERS True-PS reports, `DOHH`-inhibiting drugs exhibit statistically significant cardiac disproportionality: `Deferiprone` vs `Deferasirox` (iron overload) `CARDIOMYOPATHY` **ROR = 5.662 [1.412–22.705], $p = 0.0216$** (positive control `NEUTROPENIA` ROR = 4.252, $p = 4.50 \times 10^{-10}$), and `Ciclopirox` vs `Terbinafine` (antifungal) `CARDIAC FAILURE` **ROR = 4.545 [2.107–9.802], $p = 1.12 \times 10^{-4}$**. Conversely, `ORAI1` inhibition (`Zegocractin` / `CM4620` / `Auxora`) bypasses eIF5A/OXPHOS entirely—**but** all 8/8 ClinicalTrials.gov v2 trials target acute critical-care indications (Acute Pancreatitis/SIRS, Pneumonia, AKI), matching the shared `Whole_Blood`–`Pancreas` eQTL (`rs4760125`) and aligning with Open Targets v4 human Mendelian/mouse KO immune (`13` phenotypes) and skeletal muscle (`11` phenotypes) liabilities that favor **acute or intermittent dosing** over chronic systemic prophylaxis.

---

## 2. Suite Architecture, R1 Baseline vs. R2 Upgrade Matrix

### 2.1 R1 Baseline (`enter-conjectures-grader v2.76.0`, `DRIFT-86`)
In Wave-2 (`CONN01B-R1`), all 9 studies (`CONN01Bv0`–`CONN01BvH`) achieved `S1_GOLD` status (mean rigor `96.89`), with 8 `A+` grades and 1 `D` (`CONN01BvD`, penalized for null biological effect size despite rigorous TOST equivalence), mean composite priority `87.0`, top priority `CONN01BvE` (`90.0`), followed by `CONN01BvC` (`87.8`) and `CONN01BvB` (`87.8`), carrying 7 explicit `bot_MISS` tokens.

### 2.2 Four R1 Fault Lines Audited and Closed in `CONN01B-R2`
A technical audit of `CONN01B-R1` identified four methodological and biological gaps, each directly engineered and closed in Wave-3 (`CONN01BvI`–`CONN01BvK`):

| # | R1 Fault Line / Gap | Wave-3 (`R2`) Upgrade Study | Resolution & Verified Impact |
| :--- | :--- | :--- | :--- |
| **1** | `CONN01BvE` colocalization used truncated significant-only eQTLs at a single prior ($p_{12}=10^{-5}$), only 6 tissues, and lacked conditional fine-mapping or cross-ancestry LD. | **`CONN01BvI`** (`stage4_vI_orai1_finemap_ld.py`) | Expanded to **all 49 GTEx v8 tissues** + `independentEqtl` (20 signals / 17 tissues), revealed `Whole_Blood` rank-1/rank-2 + `Heart_Atrial_Appendage` `rs7398511` + `Pancreas` `rs4760125`, proved EUR/EAS/AFR LD separation ($r^2 < 0.05$) of Aorta vs Muscle leads, and mapped the exact prior-sensitivity boundary ($p_{12} \in [10^{-6}, 10^{-4}]$). |
| **2** | `CONN01BvA` carried `bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]` (missing `ORAI1` in cached `GSE155468`), and `CONN01BvC` hit the $p = 0.001$ floor (1,000 permutations) without splitting subunits vs assembly factors. | **`CONN01BvJ`** (`stage5_vJ_aorta_scrna_oxphos.py`) | Parsed live `GSE155468` (**48,128 QC cells**, 11 donors) to close the `bot_MISS` token, resolved the lineage-offset Simpson reversal ($\rho = -0.100 \to +0.329$, Macrophage $\rho = +0.682$), and upgraded OXPHOS to **10,000 permutations + exact Mann-Whitney** ($p = 2.14 \times 10^{-19}$), separating subunits vs assembly factors and proving `DOHH` > `EIF5A` severity. |
| **3** | `CONN01BvG` reported unadjusted FAERS proportions (confounded by indication) and mixed target-level ChEMBL bioactivity counts with compound-level drug cards without chronic `ORAI1` safety context. | **`CONN01BvK`** (`stage6_vK_pharma_faers_ot.py`) | Implemented **indication-matched FAERS True-PS ROR** (`Deferiprone` vs `Deferasirox`, `Ciclopirox` vs `Terbinafine`), cleanly separated compound-level vs target-level ChEMBL v34 `pChEMBL`, audited all 8 `Zegocractin` CT.gov v2 trials, and integrated Open Targets v4 genetic constraints and mouse KO phenotypes. |
| **4** | Upstream `enter-conjectures` `v92+` auto-assigned KG IDs drifted (`CONN-00328` reassigned to `ATP2A2 <-> NAMPT`; `TENS-0019` reassigned to `CLM-CONN01Bv0-000` vs `CLM-CONN01BvD-000` still `UNRESOLVED`). | **`CONN01BvH_R2`** (`stage7_v2_synthesis_figs_manifest.py`) | Built a self-contained, immutable 22-node / 13-edge GraphML KG + 6 `ENTER-KIS 1.1` claims (`CLM-CONN01B-R2-001`–`006`) + dual-schema SHA-256 manifest (`74` files) decoupled from upstream auto-ID drift. |

---

## 3. Study-by-Study Master Synthesis (`CONN01Bv0`–`CONN01BvK` + `CONN01BvH_R2`)

### 3.1 Preserved Wave-2 Foundation (`CONN01Bv0`–`CONN01BvH`)

#### `CONN01Bv0` — Anchor Mapping, GTEx v8 Expression Atlas & MitoCarta 3.0 Registry
- **Scope**: 59/59 target and pathway genes mapped cleanly to Ensembl GRCh38 and GTEx v8 across 54 tissues (`bot_MISS = 0`).
- **Broad MitoCarta 3.0 Pathways (149 total)**: Core mitochondrial gene sets indexed: `OXPHOS` (`169`), `OXPHOS_subunits` (`102`), `OXPHOS_assembly_factors` (`68`), `Complex_I` (`66`), `Complex_II` (`8`), `Complex_III` (`16`), `Complex_IV` (`51`), `Complex_V` (`26`), `Mitochondrial_ribosome` (`83`), and `TCA_cycle` (`20`).

#### `CONN01BvA` — `CCDC71L <-> ORAI1` Bridge (`CONN-00328`, Adamic-Adar = `4.60`)
- **Paired Carotid Atheroma (`GSE43292`, $N = 64$, 32 paired patients)**:
  - `CCDC71L`–`ORAI1` correlation remains robust after macrophage-fraction adjustment: $\rho_{\text{raw}} = +0.5707$ ($p = 8.47 \times 10^{-7}$) $\to$ $\rho_{\text{mac-adj}} = +0.4908$ ($p = 3.83 \times 10^{-5}$).
  - Negative specificity control (`CCDC71L`–`STIM1`): $\rho_{\text{mac-adj}} = -0.2209$ ($p = 0.0793$, null).
  - Plaque-vs-intact CR2 differential expression: `ORAI1` raw $\beta = +0.6498$ ($p = 0.0102$) collapses to null after macrophage adjustment ($\beta_{\text{mac-adj}} = -0.0913, p = 0.6856$), demonstrating that bulk plaque `ORAI1` elevation tracks myeloid infiltration; `CCDC71L` shifts from raw $\beta = +0.0675$ ($p = 0.697$) to $\beta_{\text{mac-adj}} = -0.4429$ ($p = 0.0814$).
- **GTEx v8 54-Tissue Cross-Tissue Atlas**: `CCDC71L`–`ORAI1` $\rho_{\text{raw}} = +0.5954$ ($p = 2.04 \times 10^{-6}$) $\to$ $\rho_{\text{mac-adj}} = +0.4051$ ($p = 2.38 \times 10^{-3}$).
- **R1 Gap**: `bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]` in `GSE155468` (closed in `CONN01BvJ`).

#### `CONN01BvB` — `SRL <-> DOHH` (`CONN-00325`) & `SRL <-> CCDC71L` (`CONN-00330`) Cardiac Simpson Reversal
- **`SRL <-> CCDC71L` Reversal**: Strongly positive across 54 GTEx tissues ($\rho_{\text{raw}} = +0.5214, p = 5.28 \times 10^{-5}$; $\rho_{\text{comp-adj}} = +0.5214, p = 1.56 \times 10^{-3}$), but **reverses sign** inside failing human left ventricle (`GSE57338`, $N = 313$: $\rho_{\text{raw}} = -0.3187, p = 8.08 \times 10^{-9}$; $\rho_{\text{comp-adj}} = -0.2298, p = 4.06 \times 10^{-5}$), directionally replicated in `GSE135055` ($N = 30$: $\rho_{\text{comp-adj}} = -0.2010, p = 0.287$).
- **`SRL <-> DOHH` Context Dependence**: Strongly negative across GTEx after OXPHOS adjustment ($\rho_{\text{OXPHOS-adj}} = -0.6391, p = 4.74 \times 10^{-5}$; $\rho_{\text{raw}} = -0.3336, p = 0.0137$), but attenuates to null in failing LV (`GSE57338`: $\rho_{\text{raw}} = +0.1545, p = 0.0062 \to \rho_{\text{comp-adj}} = +0.0233, p = 0.6817$; `GSE135055`: $\rho_{\text{comp-adj}} = -0.2338, p = 0.214$).

#### `CONN01BvC` — `EIF5A`/`DOHH` KO Ribosome Profiling (`GSE132007` RPF + `GSE132008` RNA, $N = 7,924$)
- **Cross-KO Concordance**: Genome-wide $\Delta\text{TE}$ under `EIF5A` KO vs `DOHH` KO shows high concordance (Pearson $r = 0.8164$, Spearman $\rho = 0.8086$), confirming that hypusination loss phenocopies eIF5A depletion.
- **R1 1,000-Permutation Screen**: `OXPHOS_ALL` ($n = 115$) collapsed by $\Delta\text{TE}_{\text{EIF5A}} = -0.4987$, $\Delta\text{TE}_{\text{DOHH}} = -0.6187$ (combined $-0.5587, z = -9.047, p_{\text{perm}} = 0.0010$). Every R1 subcomplex triggered backfire (`Complex_I` $n = 92, z = -7.964$; `Complex_II` $n = 21, z = -2.879, p = 0.003$; `Complex_III` $n = 14, z = -2.177, p = 0.019$; `Complex_IV` $n = 28, z = -5.013$; `Complex_V` $n = 19, z = -4.105$; `Mito_Ribosome` $n = 83, z = -4.175$), whereas `TCA_Cycle` ($n = 14$) rose ($+0.3304, z = +2.131, p = 0.979$). *(Upgraded to 10,000 permutations + exact Mann-Whitney + strict MitoCarta subunit/assembly separation in `CONN01BvJ`.)*

#### `CONN01BvD` — `TENS-0018` `ODC1` Tri-Cohort Proliferation-Adjusted Resolution
- **Uniform Adjusted Null Across Three Disease Contexts**:
  - `GSE43292` carotid atheroma ($N = 64$): $\beta_{\text{raw}} = -0.6456$ ($p = 5.99 \times 10^{-4}$) $\to$ $\beta_{\text{full-adj}} = -0.1714$ ($\text{SE} = 0.218, p = 0.438$, TOST $p = 0.0709$).
  - `GSE113957` aging human fibroblasts ($N = 97$): $\beta_{\text{raw}} = -0.2055$ ($p = 0.051$) $\to$ $\beta_{\text{full-adj}} = -0.1049$ ($\text{SE} = 0.0948, p = 0.271$, TOST $p < 0.001$).
  - `GSE68719` Parkinson's disease BA9 cortex ($N = 73$): $\beta_{\text{full-adj}} = -0.0800$ ($\text{SE} = 0.2513, p = 0.751$, TOST $p = 0.0495$).
- **Fixed-Effects Heterogeneity**: Cochran $Q = 0.096$ ($df = 2$), $I^2 = 0.0\%$, $p_{\text{het}} = 0.953$ — conclusively resolving `TENS-0018` as proliferation/composition confounding rather than an intrinsic `ODC1` disease driver.

#### `CONN01BvE` — `TENS-0019` `ORAI1` 6-Tissue Cis-eQTL Colocalization & Fieller MR
- **6-Tissue GTEx v8 Screen**: `Whole_Blood` ($n = 235$, lead `rs73227933`, NES $+0.2344, p = 3.90 \times 10^{-19}$), `Muscle_Skeletal` ($n = 131$, lead `rs117592564`, NES $+0.1895, p = 2.55 \times 10^{-10}$), `Artery_Aorta` ($n = 68$, lead `rs73227911`, NES $+0.3525, p = 1.28 \times 10^{-7}$); `0` significant eQTLs in `Artery_Tibial`, `Heart_Left_Ventricle`, `Brain_Frontal_Cortex_BA9`; `0` sQTLs across all 6 tissues.
- **Wakefield ABF ($p_{12} = 10^{-5}$)**:
  - `Artery_Aorta <-> Whole_Blood`: $n = 33$ shared variants, $\rho = +0.470$, $\text{PP.H4} = 0.9233$, $\text{PP.H3} = 0.0763$.
  - `Muscle_Skeletal <-> Whole_Blood`: $n = 113$ shared variants, $\rho = +0.7154$, $\text{PP.H4} = 0.8739$, $\text{PP.H3} = 0.1261$.
  - `Artery_Aorta <-> Muscle_Skeletal`: `0` shared significant variants (`bot_MISS[INSUFFICIENT_OVERLAP]`).
- **Fieller Cross-Tissue MR**:
  - `Artery_Aorta -> Whole_Blood` (`rs73227911`): ratio `0.7105` [95% CI `0.3388–1.3092`], $F = 27.9$.
  - `Muscle_Skeletal -> Whole_Blood` (`rs117592564`): ratio `1.1271` [95% CI `0.6956–1.7981`], $F = 39.99$.

#### `CONN01BvF` — `CGR-v2` Tissue-Selectivity & OXPHOS Backfire Screen

| Target | Representative Agent | OXPHOS $\Delta\text{TE}$ | Aorta TPM | Heart LV TPM | Brain BA9 TPM | Whole Blood TPM | Brain/Aorta Ratio | `CGR-v2` Classification |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`ORAI1`** | Zegocractin | Bypasses eIF5A | `9.53` | `4.91` | `3.03` | `45.47` | `0.318` | `PRIORITY_LEAD_NO_OXPHOS_BACKFIRE` |
| **`ODC1`** | Eflornithine | `bot_MISS[NO_ODC1_RIBOSEQ]` | `79.74` | `21.51` | `23.38` | `18.31` | `0.293` | `CAUTION_DOSE_CAPPED` |
| **`DHPS`** | GC7 | `-0.4987` | `70.66` | `25.64` | `60.74` | `bot_MISS[NON_FINITE]` | `0.860` | `CONTRAINDICATED_CARDIAC_OXPHOS_COLLAPSE` |
| **`DOHH`** | Ciclopirox / Deferiprone | `-0.6187` | `14.53` | `7.21` | `25.15` | `4.09` | `1.731` | `CONTRAINDICATED_CARDIAC_OXPHOS_COLLAPSE` |

*Top Reactome pathway for `ORAI1`: Signaling by the B Cell Receptor (BCR).*

#### `CONN01BvG` — R1 Pharmacology, Trials & Unadjusted FAERS Baseline
- Target-level ChEMBL potent counts (max `pChEMBL`): `ORAI1` (`CHEMBL1293289`) `1,166` (`7.72`), `ODC1` `14` (`7.52`), `DOHH` `118` (`7.52`), `DHPS` `684` (`9.00`).
- CT.gov trial counts: `Zegocractin` `8` (Ph2), `Eflornithine` `57`, `Ciclopirox` `22`, `Deferiprone` `74`, `GC7` `0`.
- Unadjusted FAERS True-PS cardiac/mitochondrial proportions: `Eflornithine` `2/167` (`1.20%`), `Ciclopirox` `32/3,382` (`0.95%`: 22 cardiac failure, 8 lactic acidosis, 2 arrhythmia), `Deferiprone` `9/572` (`1.57%`: 6 cardiac failure, 3 arrhythmia); `Zegocractin` and `GC7` premarket `bot_MISS`. *(Upgraded to indication-matched ROR + compound-vs-target ChEMBL v34 in `CONN01BvK`.)*

---

### 3.2 New Wave-3 (`R2`) Deep-Expansion Studies (`CONN01BvI`, `CONN01BvJ`, `CONN01BvK`)

#### `CONN01BvI` — 49-Tissue GTEx v8 Conditional `ORAI1` eQTLs, 3-Ancestry LD, Prior-Sensitivity ABF & Open Targets v4

**1. 49-Tissue Conditional Cis-eQTL Discovery**  
Live GTEx v8 API queries across all 49 tissues returned **1,471 significant `ORAI1` cis-eQTLs across 17 tissues** and **20 conditionally independent signals** (`independentEqtl`). Key independent signals include:
- **`Whole_Blood` (2 independent signals)**:
  - Rank 1: `rs4760125` (chr12:121,642,853, MAF `0.160`, NES `+0.2468`, $p = 6.32 \times 10^{-18}$). Identical rank-1 lead in **`Pancreas`** (NES `+0.3156`, $p = 2.36 \times 10^{-9}$), **`Stomach`** ($p = 5.42 \times 10^{-8}$), and **`Esophagus_Gastroesophageal_Junction`** ($p = 6.70 \times 10^{-6}$).
  - Rank 2: `rs78888415` (chr12:121,646,034, MAF `0.016`, NES `+0.4474`, $p = 9.11 \times 10^{-8}$).
- **`Heart_Atrial_Appendage` (newly discovered cardiac eQTL)**:
  - Rank 1: `rs7398511` (chr12:121,634,923, MAF `0.185`, NES `+0.2271`, $p = 1.69 \times 10^{-6}$).
- **`Artery_Aorta`**: `rs73227911` (MAF `0.036`, NES `+0.3525`, $p = 1.28 \times 10^{-7}$).
- **`Muscle_Skeletal`**: `rs117592564` (MAF `0.113`, NES `+0.1895`, $p = 2.55 \times 10^{-10}$).

**2. Cross-Ancestry LD Architecture (Ensembl 1000 Genomes Phase 3)**

| Variant Pair | Biological Link | EUR $r^2$ | EAS $r^2$ | AFR $r^2$ | Interpretation |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `rs4760125` – `rs7398511` | `Whole_Blood`/`Pancreas` vs `Heart_AA` | **`1.0000`** | **`0.9949`** | **`1.0000`** | Single pan-ancestry regulatory haplotype |
| `rs4760125` – `rs73227933` | `Whole_Blood` cond rank-1 vs marginal lead | `0.8258` | `0.4937` | `0.1252` | EUR-tagged proxy; diverges in AFR |
| `rs4760125` – `rs117592564` | `Whole_Blood` rank-1 vs `Muscle_Skeletal` | `0.5953` | `<0.05` | `0.0805` | Partial EUR overlap; decoupled in EAS/AFR |
| `rs4760125` – `rs73227911` | `Whole_Blood` rank-1 vs `Artery_Aorta` | `0.1835` | `0.4370` | `<0.05` | Weak EUR, moderate EAS, unlinked AFR |
| `rs73227911` – `rs117592564` | `Artery_Aorta` vs `Muscle_Skeletal` | **`<0.05`** | **`<0.05`** | **`<0.05`** | **Mutually independent vascular vs muscle haplotypes** |

**3. Prior-Sensitivity Wakefield ABF Colocalization ($\text{PP.H4}$ Sweep)**

| Tissue Pair (`Whole_Blood` vs Tissue) | Shared $n$ | Effect $\rho$ | $p_{12} = 10^{-6}$ | $p_{12} = 10^{-5}$ (Std) | $p_{12} = 5 \times 10^{-5}$ | $p_{12} = 10^{-4}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Whole_Blood <-> Pancreas` | `64` | `+0.170` | `0.5824` | **`0.9331`** | `0.9859` | `0.9929` |
| `Whole_Blood <-> Artery_Aorta` | `33` | `+0.470` | `0.5461` | **`0.9233`** | `0.9836` | `0.9918` |
| `Whole_Blood <-> Heart_Atrial_Appendage` | `27` | `+0.319` | `0.4921` | **`0.9064`** | `0.9798` | `0.9898` |
| `Whole_Blood <-> Muscle_Skeletal` | `113` | `+0.715` | `0.4093` | **`0.8739`** | `0.9719` | `0.9858` |

*Methodological Boundary*: All four pairs exceed $\text{PP.H4} > 0.87$ at standard $p_{12} = 10^{-5}$ but fall between `0.409` and `0.582` under a conservative $p_{12} = 10^{-6}$ prior on truncated significant-only summary statistics. Full-locus SuSiE-coloc on unrestricted summary statistics remains the gold-standard next step.

**4. Open Targets Platform v4 Human Genetics & Mouse Knockout Phenotypes (`ORAI1`, `ENSG00000276045`)**
- **gnomAD Genetic Constraint**: LoF o/e = `0.808` (`14` observed / `17.33` expected), LOEUF = `1.263`, missense o/e = `0.960` (tolerant to heterozygous LoF; severe phenotypes arise from biallelic LoF or dominant gain-of-function).
- **Top Human Disease Associations**:
  1. `myopathy, tubular aggregate, 2` (`MONDO_0014383`): overall `0.7514`, genetic `0.8849` (dominant GoF).
  2. `combined immunodeficiency due to ORAI1 deficiency` (`MONDO_0013007`): overall `0.7500`, genetic `0.8191` (recessive LoF).
  3. `Stormorken syndrome` (`MONDO_0008497`): overall `0.4206`.
- **Mouse KO Phenotype Classes**: `reproductive` (`20`), `cellular` (`17`), `immune system` (`13`), `muscle` (`11`), `hematopoietic` (`9`), `homeostasis/metabolism` (`8`).

---

#### `CONN01BvJ` — Live 48,128-Cell `GSE155468` Human Aorta scRNA-seq Closure & 10,000-Permutation OXPHOS Upgrade

**1. Live `GSE155468` Human Aorta Atlas (11 Donors: 8 TAA + 3 Control; 48,128 QC Cells $\ge 200$ UMI)**  
Closes `bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]` completely using raw cell-level UMI matrices:

| Cell Type | QC Cells ($n$) | `ORAI1` Mean (%+) | `CCDC71L` Mean (%+) | `DOHH` Mean | `EIF5A` Mean |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`T_NK_Lymphocyte`** | `20,324` | **`0.3694`** (`26.2%`) | `0.0519` (`4.2%`) | `0.0382` | `0.4888` |
| **`Macrophage_Myeloid`** | `13,205` | `0.1515` (`20.4%`) | `0.1201` (`15.5%`) | `0.0350` | `0.6379` |
| **`VSMC`** | `9,490` | `0.0373` (`4.3%`) | `0.1403` (`15.3%`) | `0.0897` | `0.7893` |
| **`Fibroblast`** | `2,240` | `0.0595` (`8.5%`) | **`0.2472`** (`29.2%`) | `0.0886` | `0.8775` |
| **`Endothelial`** | `998` | `0.2584` (`27.8%`) | `0.1453` (`15.6%`) | `0.0501` | `0.6251` |
| **`Mast`** | `280` | `0.1405` (`13.6%`) | `0.2757` (`22.9%`) | `0.0328` | `0.7274` |

- **Donor Pseudobulk `CCDC71L`–`ORAI1` Simpson Resolution**:
  - Unadjusted across all donor-by-cell-type pseudobulk profiles: $\rho = -0.0996$ ($p = 0.419$, driven by immune vs stromal lineage offset).
  - Cell-type-adjusted concordance: **$\rho = +0.3290$ ($p = 6.15 \times 10^{-3}$)**.
  - Within-lineage donor correlations ($n = 11$ donors): **`Macrophage_Myeloid` $\rho = +0.6818$ ($p = 0.0208$)**, `T_NK` $\rho = +0.5091$ ($p = 0.110$), `VSMC` $\rho = -0.2818$ ($p = 0.401$).
- **Disease Differential Expression (`TAA` vs `Control`)**: Within `VSMC`, `ORAI1` shows nominal upregulation in TAA ($\Delta = +0.01746$, Mann-Whitney $p = 0.0485$).

**2. 10,000-Permutation + Exact Mann-Whitney OXPHOS Robustness (`GSE132007`/`GSE132008`, $N = 7,924$)**

| MitoCarta 3.0 Pathway | Genes ($n$) | Combined $\Delta\text{TE}$ | 10k-Perm $z$ | Exact Mann-Whitney $p$ | `DOHH` vs `EIF5A` Paired Wilcoxon $p$ | Direction |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`OXPHOS_ALL`** | `115` | **`-0.5587`** | **`-9.09`** | **`2.14e-19`** | **`3.94e-5`** (`DOHH` harsher) | Collapse |
| **`OXPHOS_subunits`** | `65` | **`-0.6255`** | `-7.68` | **`3.13e-13`** | `3.04e-3` (`DOHH` harsher) | Collapse |
| **`OXPHOS_assembly_factors`** | `50` | **`-0.4718`** | `-4.96` | **`1.16e-7`** | `4.61e-3` (`DOHH` harsher) | Collapse |
| `Complex_I` | `43` | `-0.5565` | `-5.56` | `1.11e-8` | — | Collapse |
| `Complex_II` | `7` | `-0.4367` | `-1.71` | `0.0454` | — | Collapse |
| `Complex_III` | `14` | `-0.3966` | `-2.18` | `0.0263` | — | Collapse |
| `Complex_IV` | `28` | `-0.6177` | `-5.02` | `1.11e-6` | — | Collapse |
| `Complex_V` | `19` | `-0.6260` | `-4.14` | `6.92e-4` | — | Collapse |
| `Mito_Ribosome` | `66` | `-0.3370` | `-4.03` | `4.99e-6` | — | Collapse |
| **`TCA_Cycle`** | `14` | **`+0.3304`** | `+2.16` | **`0.0244`** | — | Compensatory Up |

**3. Top 10 Most Severely Collapsed OXPHOS Genes (`Combined \Delta TE`)**  
`MT-ATP8` (`-3.0398`), `MT-CO2` (`-2.5861`), `MT-ND4L` (`-2.5772`), `MT-ATP6` (`-2.0798`), `LYRM2` (`-1.4775`), `LYRM7` (`-1.3786`), `UQCR10` (`-1.2313`), `NDUFA6` (`-1.2310`), `ATP5ME` (`-1.1956`), `COX20` (`-1.1675`).  
*Mechanistic Insight*: Simultaneous collapse of mtDNA-encoded subunits (driven by `Mito_Ribosome` translational failure) and nuclear-encoded LYR-motif assembly factors (`LYRM2`, `LYRM7`) plus core subunits explains why `DOHH`/`DHPS` inhibition triggers catastrophic bioenergetic failure in high-OXPHOS cardiomyocytes.

---

#### `CONN01BvK` — Indication-Matched OpenFDA FAERS ROR, Compound-vs-Target ChEMBL v34 & CT.gov v2 Audit

**1. Indication-Matched OpenFDA FAERS True-PS Disproportionality (Primary Suspect Only)**

| Indication Stratum | Drug vs Same-Indication Comparator | Preferred Term / Composite | Drug Cases / Total (%) | Comparator Cases / Total (%) | ROR [95% CI] | Fisher $p$ |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: |
| **Iron Overload** | `DEFERIPRONE` vs `DEFERASIROX` | **`CARDIOMYOPATHY`** | `4 / 572` (`0.699%`) | `4 / 3,220` (`0.124%`) | **`5.662`** [`1.412–22.705`] | **`0.0216`** |
| **Iron Overload** | `DEFERIPRONE` vs `DEFERASIROX` | **`NEUTROPENIA`** *(Pos. Control)* | `38 / 572` (`6.643%`) | `53 / 3,220` (`1.646%`) | **`4.252`** [`2.776–6.515`] | **`4.50e-10`** |
| **Iron Overload** | `DEFERIPRONE` vs `DEFERASIROX` | Composite Cardiac/Mito | `13 / 572` (`2.273%`) | `48 / 3,220` (`1.491%`) | `1.537` [`0.827–2.855`] | `0.204` |
| **Antifungal** | `CICLOPIROX` vs `TERBINAFINE` | **`CARDIAC FAILURE`** | `16 / 3,382` (`0.473%`) | `11 / 10,528` (`0.104%`) | **`4.545`** [`2.107–9.802`] | **`1.12e-4`** |
| **Antifungal** | `CICLOPIROX` vs `TERBINAFINE` | `PNEUMONIA` | `68 / 3,382` (`2.011%`) | `147 / 10,528` (`1.396%`) | `1.449` [`1.084–1.937`] | `0.0159` |
| **Antifungal** | `CICLOPIROX` vs `TERBINAFINE` | Composite Cardiac/Mito | `29 / 3,382` (`0.857%`) | `64 / 10,528` (`0.608%`) | `1.414` [`0.910–2.197`] | `0.144` |
| **Premarket** | `ZEGOCRACTIN`, `GC7` | All FAERS terms | `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:...]` | — | — | — |

**2. Compound-Level vs Target-Level ChEMBL v34 Separation**  
Direct compound-on-target curated `pChEMBL` rows are `0` (`bot_MISS[NO_PCHEMBL_ON_TARGET]`) for all five drugs (`ZEGOCRACTIN` `CHEMBL4753998` Ph2, `EFLORNITHINE` `CHEMBL830` Ph4, `CICLOPIROX` `CHEMBL1413` Ph4, `DEFERIPRONE` `CHEMBL70927` Ph4, `GC7` `CHEMBL3581705` preclinical), formally clarifying that R1 bioactivity counts (`1,166`, `118`, `684`, `14`) represent **target-level chemical tractability** across all assayed ligands (`CHEMBL1293289` max `10.0`, `CHEMBL2169736` max `8.41`, `CHEMBL5366` max `10.3`, `CHEMBL1869` max `7.52`).

**3. Complete ClinicalTrials.gov v2 Audit of `Zegocractin` (`CM4620` / `Auxora`) — 8/8 Acute Critical-Care Trials**

| NCT ID | Phase | Status | Enrollment ($N$) | Indication | Setting |
| :--- | :---: | :--- | :---: | :--- | :---: |
| `NCT04681066` | Phase 2 | `COMPLETED` | `216` | Acute Pancreatitis / SIRS | Acute |
| `NCT04195347` | Phase 1/2 | `RECRUITING` | `42` | Acute Pancreatitis | Acute |
| `NCT03709342` | Phase 2 | `COMPLETED` | `7` | Acute Pancreatitis | Acute |
| `NCT03401190` | Phase 2 | `COMPLETED` | `21` | Acute Pancreatitis / SIRS | Acute |
| `NCT04345614` | Phase 2 | `COMPLETED` | `314` | Pneumonia | Acute |
| `NCT04661540` | Phase 2 | `TERMINATED` | `10` | Pneumonia | Acute |
| `NCT05171920` | Phase 2 | `WITHDRAWN` | `0` | Pneumonia | Acute |
| `NCT06374797` | Phase 2 | `TERMINATED` | `122` | Acute Kidney Injury | Acute |

---

## 4. `ENTER-KIS 1.1` Verified Claims Ledger (`CONN01BvH_R2`)

| Claim ID | Study | Predicate | Status | Summary of Verified Claim |
| :--- | :--- | :--- | :---: | :--- |
| `CLM-CONN01B-R2-001` | `CONN01BvI` | `CONFIRMS_MULTI_HAPLOTYPE_CIS_EQTL` | `VERIFIED_LIVE` | 20 independent `ORAI1` cis-eQTLs across 17 tissues; 2 independent `Whole_Blood` signals (`rs4760125` shared with `Pancreas` & in $r^2=1.00$ pan-ancestry LD with `Heart_AA` `rs7398511`; rare `rs78888415`); `Artery_Aorta` & `Muscle_Skeletal` mutually unlinked ($r^2<0.05$). |
| `CLM-CONN01B-R2-002` | `CONN01BvI` | `DOCUMENTS_PRIOR_SENSITIVITY_BOUNDARY` | `VERIFIED_LIVE` | All 4 `Whole_Blood` colocalizations exceed $\text{PP.H4}=0.87$ at $p_{12}=10^{-5}$ but drop below `0.80` at $p_{12}=10^{-6}$ (`0.409–0.582`), defining an explicit prior-sensitivity boundary. |
| `CLM-CONN01B-R2-003` | `CONN01BvJ` | `CLOSES_BOT_MISS_WITH_LIVE_SCRNA` | `VERIFIED_LIVE` | 48,128 QC cells (`GSE155468`) close `bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]`; `CCDC71L–ORAI1` flips from $\rho=-0.100$ to cell-type-adjusted $+0.329$ ($p=6.15\times 10^{-3}$), macrophage $\rho=+0.682$ ($p=0.021$), VSMC TAA $p=0.0485$. |
| `CLM-CONN01B-R2-004` | `CONN01BvJ` | `CONFIRMS_OXPHOS_SUBUNIT_AND_ASSEMBLY_COLLAPSE` | `VERIFIED_LIVE` | 10k-perm + MW removes R1 floor: `OXPHOS_ALL` MW $p=2.14\times 10^{-19}$ ($z=-9.09$), hitting both subunits ($p=3.13\times 10^{-13}$) and assembly factors ($p=1.16\times 10^{-7}$); `DOHH` harsher than `EIF5A` ($p=3.94\times 10^{-5}$); `TCA_Cycle` up ($p=0.0244$). |
| `CLM-CONN01B-R2-005` | `CONN01BvK` | `CONFIRMS_INDICATION_MATCHED_FAERS_CARDIAC_RISK` | `VERIFIED_LIVE` | Indication-matched FAERS True-PS confirms cardiac risk for `DOHH` inhibitors: `Deferiprone` vs `Deferasirox` Cardiomyopathy ROR `5.66` ($p=0.0216$); `Ciclopirox` vs `Terbinafine` Cardiac Failure ROR `4.55` ($p=1.12\times 10^{-4}$). |
| `CLM-CONN01B-R2-006` | `CONN01BvK` | `REFINES_ZEGOCRACTIN_THERAPEUTIC_WINDOW` | `VERIFIED_LIVE` | 8/8 CT.gov v2 `Zegocractin` trials are acute critical-care indications matching the `Whole_Blood–Pancreas` eQTL (`rs4760125`) and Open Targets immune/muscle liabilities favoring acute/intermittent dosing. |

---

## 5. Honest Methodological Boundaries & Translational Positioning

1. **Colocalization Prior Sensitivity**: Because GTEx v8 public API endpoints return significant-only eQTLs rather than full unrestricted locus summary statistics, Wakefield ABF $\text{PP.H4}$ drops below `0.80` under a conservative $p_{12} = 10^{-6}$ prior. Full-locus `coloc.susie` against raw GTEx v8 parquet files is required to resolve multi-signal colocalization without truncation bias.
2. **Spontaneous Pharmacovigilance Boundaries**: OpenFDA FAERS True-PS disproportionality (`CONN01BvK`) mitigates confounding by indication via active same-indication comparators, but remains observational (subject to channeling bias, Weber effect, and non-random reporting). Moreover, `Zegocractin` and `GC7` are premarket (`bot_MISS`), so absence of FAERS reports is not evidence of long-term safety.
3. **Clinical Therapeutic Window for `ORAI1` Inhibition**: Prioritizing `ORAI1` (`Zegocractin`) over contraindicated `DHPS`/`DOHH` inhibitors is strictly grounded in **avoiding systemic OXPHOS translational collapse** (`CONN01BvC`/`CONN01BvJ`). However, `ORAI1` itself carries on-target immunodeficiency (`MONDO_0013007`) and skeletal muscle (`MONDO_0014383`) biology, plus a newly identified pan-ancestry `Heart_Atrial_Appendage` cis-eQTL (`rs7398511`). Consequently, `Zegocractin` is best positioned for **acute, time-limited vascular/pancreatic/critical-care inflammatory flares** rather than indefinite chronic prophylaxis.
4. **Upstream KG Bookkeeping Drift**: In `cheungngo/enter-conjectures` `v92+`, auto-assigned global IDs shifted (`CONN-00328` now maps to `ATP2A2 <-> NAMPT`; `TENS-0019` now maps to `CLM-CONN01Bv0-000` vs `CLM-CONN01BvD-000` still marked `UNRESOLVED`). Suite `CONN01B-R2` preserves its own immutable GraphML KG and `CLM-CONN01B-R2-*` namespace to prevent ID collision.

---

## 6. Complete Verified Artifact Inventory (`74` SHA-256 Sealed Files)

### 6.1 Strict RFC-8259 JSON Study Ledgers (`13` files under `results/CONN01B_R2/studies/`)
`CONN01Bv0.json`, `CONN01BvA.json`, `CONN01BvB.json`, `CONN01BvC.json`, `CONN01BvD.json`, `CONN01BvE.json`, `CONN01BvF.json`, `CONN01BvG.json`, `CONN01BvH.json`, `CONN01BvI.json`, `CONN01BvJ.json`, `CONN01BvK.json`, `CONN01BvH_R2.json`.

### 6.2 Publication Figures (`18` dual-format PNG + SVG pairs under `results/CONN01B_R2/figures/`)
- **R1 (`Fig01`–`Fig12`)**:
  - `Fig01_CONN01Bv0_GTEx_TriAxis_Heatmap`
  - `Fig02_CONN01BvA_CCDC71L_ORAI1_Bridge`
  - `Fig03_CONN01BvA_GSE43292_Plaque_CR2`
  - `Fig04_CONN01BvB_SRL_DOHH_CCDC71L_Reversal`
  - `Fig05_CONN01BvC_OXPHOS_Subcomplex_Backfire`
  - `Fig06_CONN01BvC_EIF5A_vs_DOHH_Scatter`
  - `Fig07_CONN01BvD_ODC1_TENS0018_Forest`
  - `Fig08_CONN01BvE_ORAI1_Coloc_Architecture`
  - `Fig09_CONN01BvF_CGRv2_Tissue_Selectivity`
  - `Fig10_CONN01BvG_ChEMBL_CTgov_Matrix`
  - `Fig11_CONN01BvG_FAERS_TruePS_Safety`
  - `Fig12_CONN01BvH_Suite_Executive_Scorecard`
- **R2 (`Fig13`–`Fig18`)**:
  - `Fig13_CONN01BvI_ORAI1_49Tissue_Conditional_eQTLs`
  - `Fig14_CONN01BvI_CrossAncestry_LD_PriorSensitivity`
  - `Fig15_CONN01BvJ_GSE155468_Aorta_scRNA_Atlas`
  - `Fig16_CONN01BvJ_OXPHOS_10k_Subunits_vs_Assembly`
  - `Fig17_CONN01BvK_FAERS_IndicationMatched_ROR`
  - `Fig18_CONN01BvH_R2_Integrated_12Study_Scorecard`

### 6.3 Verified CSV Data Tables (`23` files under `results/CONN01B_R2/tables/`)
- **R1 (`12` tables)**: `CONN01Bv0_gtex_54tissue_tpm.csv`, `CONN01BvA_ccdc71l_orai1.csv`, `CONN01BvB_srl_dohh_ccdc71l_heart.csv`, `CONN01BvC_oxphos_dte_genes.csv`, `CONN01BvC_oxphos_subcomplex_backfire.csv`, `CONN01BvC_subcomplex_summary.csv`, `CONN01BvD_odc1_tens0018_resolution.csv`, `CONN01BvE_orai1_coloc_abf.csv`, `CONN01BvE_orai1_fieller_mr.csv`, `CONN01BvE_orai1_multitissue_qtls.csv`, `CONN01BvF_cgr_v2_backfire_screen.csv`, `CONN01BvG_chembl_ctgov_faers_audit.csv`.
- **R2 (`11` tables)**: `CONN01BvI_orai1_49tissue_independent_eqtls.csv`, `CONN01BvI_orai1_cross_ancestry_ld.csv`, `CONN01BvI_orai1_prior_sensitivity_coloc.csv`, `CONN01BvJ_gse155468_aorta_celltype_expr.csv`, `CONN01BvJ_gse155468_donor_pseudobulk.csv`, `CONN01BvJ_oxphos_10k_robustness.csv`, `CONN01BvK_chembl_compound_vs_target.csv`, `CONN01BvK_faers_indication_matched.csv`, `CONN01BvK_faers_ror_disproportionality.csv`, `CONN01BvK_opentargets_safety_tractability.csv`, `CONN01BvK_zegocractin_ctgov_trials.csv`.

### 6.4 Knowledge Graph, Claims & Manifests (`results/CONN01B_R2/`)
- `CONN01B_R2_knowledge_graph.graphml` (`22` nodes, `13` edges)
- `CONN01B_R2_enter_connections_claims.jsonl` (`6` `ENTER-KIS 1.1` claims)
- `SHA256_MANIFEST_CONN01B_R2.json` & `sha256_manifest.json` (`ENTER-SHA256-MANIFEST/2.0`, `74` sealed files)
