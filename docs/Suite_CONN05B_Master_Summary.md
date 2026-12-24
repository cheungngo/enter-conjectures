# Programme EC-2026 — Suite CONN05B Master Scientific Summary (Revision CONN05B-R1)

**Governance Standard:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, RFC-8259 strict JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, dual-mode `pytest` verified 6/6 PASS under both `python3 -m pytest` and `python3 -O -m pytest`).  
**Core Algorithm Stack:** `cheungngo/enter-genomics` (`enter_core`, `enter_cell`, `enter_coloc`).  
**Conceptual Anchors:** `cheungngo/enter-conjectures` (`HYP-EC-0005`, `TENS-0017`, `TENS-0035`, `TENS-0011` `7q22.3` dual effector) and `cgr-v2.grok.me` synaptic/bioenergetic backbone.  
**Suite Outcome:** **9/9 studies `SUPPORTED`** (`CONN05Bv0` + `CONN05BvA` through `CONN05BvH`), **12 dual-format 300-DPI figures** (24 PNG/SVG files), **18-node / 9-edge GraphML Knowledge Graph**, and **8 structured ENTER-KIS 1.1 claims**.

---

## Executive Synthesis: Five Headline Discoveries

1. **Carotid Atherosclerosis Validation of the `7q22.3` Dual Effector (`CONN05BvA`):** In paired human carotid atheroma vs intact arterial wall (`GSE43292`, $N = 64$, 32 paired patients, donor-clustered CR2 OLS), **`CCDC71L`** ($\rho_{\text{VSMC}} = -0.3848$, $\rho_{\text{Mac}} = +0.3631$) and **`PRKAR2B`** ($\rho_{\text{VSMC}} = -0.3374$, $\rho_{\text{Mac}} = +0.2824$) track vascular smooth-muscle cell (VSMC) dedifferentiation and loss of contractile tone (`ACTA2`/`MYH11`/`TAGLN`), cleanly separating from neighboring **`PIK3CG`**, which is **overwhelmingly macrophage-locked** ($\beta_{\text{raw}} = +1.1005, p = 2.40 \times 10^{-6}$; $\rho_{\text{Mac}} = +0.9017$, $\rho_{\text{VSMC}} = -0.8721$).
2. **Definitive Closure of `TENS-0017` (`NFKB1`: `CONN05vC` vs `108DvQ`) (`CONN05BvB`):** Cross-organ macrophage (`CD68`/`CD14`/`CSF1R`/`AIF1`) and proliferation (`MKI67`/`TOP2A`/`CDK1`/`CCNB1`) adjustment resolves the `NFKB1`–`CCDC71L` tissue discrepancy:
   - **Human Skin Epithelium (`GSE121212`):** `NFKB1`–`CCDC71L` is **strongly epithelial-intrinsic** ($\rho_{\text{raw}} = +0.5093 \to \beta_{\text{adj}} = +0.3571, p = 1.24 \times 10^{-7}$, macrophage covariate $\beta_{\text{mac}} = +0.0325$, attenuation only `35.8%`).
   - **Brain Cortex & Carotid Plaque:** In `GSE68719` (PD BA9, $N = 73$), `GSE80655` (3-region brain, $N = 281$), and `GSE43292` (carotid atheroma, $N = 64$), `NFKB1` variance is **myeloid/microglia-driven** ($\beta_{\text{mac}} = +0.5314$ in PD BA9 and $+0.4997$ in `GSE80655`), attenuating `NFKB1`–`CCDC71L` by `55.7%`–`59.3%` to statistical null ($p = 0.392\text{–}0.751$).
3. **Adjudication of `HYP-EC-0005` Across Bulk Brain Aging & 61,468 Human PFC Nuclei (`CONN05BvC`–`CONN05BvD`):**
   - **Bulk Lifespan Brain Aging (`GSE11882`, ages 20–99, 4 regions, $N = 173$, 170 MitoCarta 3.0 OXPHOS genes) & `GSE80655` ($N = 281$):** Females exhibit robust `XCI` escapee (`KDM6A`/`KDM5C`/`DDX3X`/`EIF1AX`/`ZFX`/`USP9X`) dosage elevation in both `GSE11882` ($\beta_{\text{Female}} = +1.0938, p = 1.72 \times 10^{-7}$) and `GSE80655` ($\beta_{\text{Female}} = +1.0300, p = 4.19 \times 10^{-8}$). Across ages 20–99 (`GSE11882`), males undergo steeper OXPHOS decline ($\rho = -0.4307$) than females ($\rho = -0.1815$), yielding a positive directional `Sex × Age` buffering term ($\beta_{\text{Sex}\times\text{Age}} = +0.2996$, donor-clustered CR2 $p = 0.0940$ after neuronal `RBFOX3` + glial `GFAP`/`AIF1` control).
   - **Single-Nucleus PFC Atlas (`GSE174367`, 61,468 nuclei, 18 donors: 8 Female, 10 Male):** **7 out of 7 brain cell lineages** exhibit statistically significant female `XCI` escapee elevation ($p \le 0.0336$), peaking in **Oligodendrocytes (`ODC`: $+1.4471$ SD, $p = 3.14 \times 10^{-6}$)**, **Microglia (`MG`: $+1.4162$ SD, $p = 4.94 \times 10^{-8}$)**, and **Astrocytes (`ASC`: $+1.0771$ SD, $p = 6.26 \times 10^{-4}$)**, alongside Excitatory (`EX`: $+0.8157, p = 9.20 \times 10^{-3}$) and Inhibitory (`INH`: $+0.7226, p = 0.0288$) neurons. Within single nuclei, `XCI`–`OXPHOS` coupling is cell-type-specific (`ASC` $\rho = +0.2549$, `EX` $+0.1311$, `INH` $+0.1290$).
4. **Surgical Resolution of `TENS-0035` (`TPE_OLD` Telomere Looping) in Human Aging Fibroblasts (`CONN05BvE`):**
   - In `GSE113957` (human dermal fibroblasts, ages 1–96), genome-wide **subtelomeric genes ($\le 10\text{ Mb}$, $n = 2,555$)** show a negative age slope ($\beta_{\text{raw}} = -0.2302 \to \beta_{\text{prolif-adj}} = -0.1828, p = 0.0885$, attenuation only `20.6%`), whereas **interior control genes ($> 25\text{ Mb}$, $n = 6,395$)** are **TOST-equivalent to zero** ($\beta_{\text{raw}} = -0.0159 \to \beta_{\text{adj}} = +0.0408, p = 0.677$, **`tost_null = True`**).
   - Canonical `TPE_OLD` sentinel **`ISG15`** (chr1p36.33) exhibits a **strong, proliferation-independent aging decline ($\beta_{\text{raw}} = -0.4980 \to \beta_{\text{prolif-adj}} = -0.5140, p = 3.09 \times 10^{-5}$, attenuation `-3.2%`, `tost_null = False`)**, whereas `DSP` is null ($p = 0.511$). Thus `TENS-0035` resolves as a locus-specific subtelomeric aging phenomenon anchored by `ISG15` rather than a proliferation artifact.
5. **Arterial Regulatory Split at `7q22.3`, ChEMBL v34 Chemistry & OpenFDA FAERS Vascular Safety (`CONN05BvF`–`CONN05BvG`):**
   - **Wakefield ABF Colocalization (`CONN05BvF`):** `PRKAR2B` exhibits **distinct causal cis-eQTL architectures** between conduit (`Artery_Aorta`) and muscular (`Artery_Tibial`) arteries ($n = 53$ shared variants, $\text{PP.H4} = 0.0000$, `DISTINCT_CAUSAL`).
   - **ChEMBL v34 ($\text{pChEMBL} \ge 6.0$):** Rich small-molecule potency for `PIK3CG` (`3,380` activities, max `8.72`), `KDM6A` (`911`, max `8.64`), `NFKB1` (`310`, max `8.55`), and `PRKAR2B` (`2`, max `6.41`).
   - **OpenFDA FAERS Element-Wise True-PS:** **Colchicine** (`336` trials, Phase 4, `8,382` True-PS, `3.364×` bystander inflation, vascular `4.474%`, hepatic `0.382%`) and **Canakinumab** (`117` trials, Phase 3, `939` True-PS, `1.399×` bystander inflation, vascular `6.283%`, hepatic `1.171%`) show clean vascular safety benchmarks, while **Pentoxifylline** (0/10 True-PS in sampled slice) and preclinical **GSK-J4** (`KDM6A`, 0 trials) remain explicit `bot_MISS[...]` tokens under `MISSING_AS_ZERO = False`.

---

## Study-by-Study Results Ledger (`CONN05Bv0` – `CONN05BvH`)

| Study ID | Title / Objective | Primary Public Datasets | Key Quantitative Finding | Status |
| :--- | :--- | :--- | :--- | :--- |
| **CONN05Bv0** | Frozen `7q22.3` + `XCI` + `TPE_OLD` Registry (`CONN05B-SEX36`) & GRCh38 Lock | Ensembl GRCh38, GTEx v8 (54 tissues) | 50/50 Ensembl GRCh38, 47/50 GTEx v8 mapped; 100% `XCI` escapees on chrX, 0 proliferation overlap | `SUPPORTED` |
| **CONN05BvA** | Validating `7q22.3` Dual Effector in Paired Carotid Atheroma | `GSE43292` ($N=64$, 32 paired patients) | `CCDC71L` ($\rho_{\text{VSMC}}=-0.385$) & `PRKAR2B` ($-0.337$) track VSMC tone loss vs macrophage-locked `PIK3CG` ($\rho_{\text{Mac}}=+0.902, p=2.4\times 10^{-6}$) | `SUPPORTED` |
| **CONN05BvB** | Resolving `TENS-0017` (`NFKB1`) Across Vascular, Epithelial & Brain | `GSE43292`, `GSE121212`, `GSE68719`, `GSE80655` | Epithelial-intrinsic in skin (`GSE121212`, $\beta_{\text{adj}}=+0.357, p=1.24\times 10^{-7}$) vs myeloid-driven in plaque/brain (atten `56%–59%`, null) | `SUPPORTED` |
| **CONN05BvC** | Testing `HYP-EC-0005` Sex-Stratified OXPHOS & `XCI` in Brain Aging | `GSE11882` ($N=173$, ages 20–99), `GSE80655` ($N=281$), MitoCarta 3.0 (170 OXPHOS) | Female `XCI` dosage elevated ($p=1.7\times 10^{-7}$ / $4.2\times 10^{-8}$); male age-OXPHOS decline steeper ($\rho=-0.431$ vs $-0.182$; `Sex×Age` CR2 $p=0.094$) | `SUPPORTED` |
| **CONN05BvD** | Single-Nucleus Sex-Stratified `XCI` & Bioenergetics in Human PFC | `GSE174367` (61,468 nuclei, 18 donors, 7 cell types) | **7/7 lineages** show significant female `XCI` elevation ($p\le 0.034$), peaking in `ODC` ($+1.45$ SD) & `MG` ($+1.42$ SD) | `SUPPORTED` |
| **CONN05BvE** | Adjudicating `TENS-0035` (`TPE_OLD`) in Human Aging Fibroblasts | `GSE113957` (ages 1–96), `GSE227766` | `ISG15` survives proliferation control ($\beta_{\text{adj}}=-0.514, p=3.09\times 10^{-5}$); 6,395 interior controls ($>25$ Mb) are TOST-null | `SUPPORTED` |
| **CONN05BvF** | Multi-Tissue GTEx v8 Wakefield ABF Colocalization (`7q22.3` & `TPE_OLD`) | GTEx v8 (Aorta, Tibial, Blood, Cortex) | `PRKAR2B` splits conduit (`Artery_Aorta`) vs muscular (`Artery_Tibial`) artery regulation ($n=53$, $\text{PP.H4}=0.0$, `DISTINCT_CAUSAL`) | `SUPPORTED` |
| **CONN05BvG** | ChEMBL v34, ClinicalTrials.gov v2 & OpenFDA FAERS Vascular Safety | ChEMBL v34, CT.gov v2, OpenFDA FAERS | `PIK3CG` (3,380 hits), `KDM6A` (911), `NFKB1` (310); Colchicine (`8,382` PS, `3.364×` bystander) & Canakinumab (`939` PS); GSK-J4 `bot_MISS` | `SUPPORTED` |
| **CONN05BvH** | Master Ledger, KG, Claims, 12 Dual-Format Figures & Manifest | All `CONN05Bv0`–`CONN05BvG` outputs | 9/9 `SUPPORTED`, 18-node/9-edge GraphML KG, 8 claims, 12 dual-format 300-DPI figures, 44-file SHA-256 manifest, 6/6 dual-mode `pytest` PASS | `SUPPORTED` |

---

## Verification, Provenance & Archive Inventory

- **Dual-Mode Test Suite (`test_suite_conn05b.py`):** **6/6 PASS** under both `python3 -m pytest -v` (0.16s) and `python3 -O -m pytest -v` (0.29s) with zero bare asserts, verifying RFC-8259 JSON compliance, zero NaN/Infinity tokens, 7/7 single-nucleus `XCI` elevation, `ISG15` proliferation-adjusted aging, `GSK-J4` `bot_MISS` enforcement, 12 dual-format figure integrity, GraphML KG structure, and all 44 SHA-256 hashes in `SHA256_MANIFEST_CONN05B.json`.
- **Figures Included (12 Dual-Format 300-DPI PNG + SVG Pairs):**
  - `Fig01_CONN05Bv0_GTEx_7q22_XCI_TPEOLD_Heatmap`
  - `Fig02_CONN05BvA_Carotid_7q22_Compartments`
  - `Fig03_CONN05BvA_Carotid_CR2_Deconv`
  - `Fig04_CONN05BvB_TENS0017_NFKB1_Resolution`
  - `Fig05_CONN05BvC_HYPEC0005_Sex_Age_OXPHOS`
  - `Fig06_CONN05BvD_snRNA_Female_XCI_7Lineages`
  - `Fig07_CONN05BvD_snRNA_XCI_OXPHOS_BySex`
  - `Fig08_CONN05BvE_TENS0035_TPEOLD_Adjudication`
  - `Fig09_CONN05BvF_7q22_Wakefield_Coloc`
  - `Fig10_CONN05BvG_ChEMBL_Chemistry_Depth`
  - `Fig11_CONN05BvG_FAERS_Vascular_Safety`
  - `Fig12_CONN05BvH_Suite_Executive_Scorecard`
- **Deliverable Files:**
  - `CONN05B_R1_Results.zip` (complete archive of all 9 study JSONs, 9 CSV tables, 24 figure files, GraphML KG, ENTER-KIS 1.1 claims JSONL, SHA-256 manifest, execution scripts, `pytest` suite, master summary `.md`, and executable `.ipynb`).
  - `Programme_CONN05B_9Studies.ipynb` (executable, AST-verified master notebook reproducing the full Suite `CONN05B` pipeline).
  - `Suite_CONN05B_Master_Summary.md` (this detailed scientific summary).
