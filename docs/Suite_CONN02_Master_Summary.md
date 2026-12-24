# Programme EC-2026 Suite CONN02 (Revision CONN02-R1): Master Empirical Summary

**Target Axis (`enter-connections` LINK-19 & Tensions):** Cardiac–Neuro–Metabolic $\text{Ca}^{2+}$ Dyad (`SRL`–`JPH2`–`ATP2A2`–`LMNA`) & Incretin (`GLP1R`–`ORAI1`) Isoform Architecture; Adjudication of **`TENS-0017` (`SRL`)** and **`TENS-0006` (`ATP2A2`)**  
**Governance Specification:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-mode `pytest` `-O` safety, dual-schema `ENTER-SHA256-MANIFEST/2.0`)  
**Algorithmic Engine:** `cheungngo/enter-genomics` (`enter_core==2.1.0`, `enter_coloc==3.1.0`, `enter_mr==1.0.0`, `enter_cell==0.1.0`)  
**CGR-v2 Integration:** Cross-checked against `cgr-v2.grok.me` (`MITOCARTA_OXPHOS` and `M9_CGR01_SYNAPSE_CTRL` backfire/resilience screens)

---

## 1. Executive Synthesis & Suite Scorecard

Across **9 live public-data studies (`CONN02v0` + `CONN02vA`–`CONN02vH`)**, Suite `CONN02` systematically tested the highest-degree hub in `enter-connections` (`SRL`), resolved both `TENS-0017` (`SRL`) and `TENS-0006` (`ATP2A2`) across 430 human left-ventricle samples (`GSE116250` + `GSE141910`), audited `SRL` splicing dominance and cross-tissue colocalization across 5 GTEx v2 tissues, tested semaglutide incretin remodeling in the MOTIVE-6 six-organ MPS (`GSE330098`), uncovered a Simpson's-paradox sign-flip in `SRL↔IL7R` immune-stromal confounding, and ran element-wise True-PS OpenFDA FAERS pharmacovigilance across semaglutide, tirzepatide, and liraglutide.

- **Overall Verdict Distribution:** **7 `SUPPORTED`** (`CONN02v0`, `CONN02vA`, `CONN02vB`, `CONN02vC`, `CONN02vE`, `CONN02vG`, `CONN02vH`) and **2 `REFUTED`** (`CONN02vD`, `CONN02vF`) — **6 `SUPPORTED` / 2 `REFUTED`** across empirical studies `v0`–`vG`, plus `vH` synthesis seal.
- **Typed Missingness Discipline (`MISSING_AS_ZERO=False`):** **43 typed `bot_MISS[...]` tokens** preserved verbatim across low-overlap GTEx cross-tissue QTL pairs (`34`), unassayed `GSE330098` gene (`1`), and non-muscle Ribo-seq unexpressed cardiac transcripts (`8`). Zero silent zero-imputations.
- **Verification & Packaging:** **6/6 `pytest` checks PASSED** in both standard (`python3 -m pytest -q`) and optimized (`python3 -O -m pytest -q`) modes; **12 dual-format 300-DPI figures** (6 PNG + 6 SVG); **73-node / 85-edge GraphML knowledge graph**; **27 files sealed** in `SHA256_MANIFEST_CONN02.json`.

### Master Study Matrix

| Study | Scope & Live Public Datasets | `enter-genomics` Algorithm | Primary Quantitative Finding | `bot_MISS` | Verdict |
| :--- | :--- | :--- | :--- | :---: | :---: |
| **CONN02v0** | Frozen 63-gene / 9-module panel (`CONN02-DYAD24`), Ensembl GRCh38, MitoCarta 3.0 | Registry lock + GRCh38 isoform map | 63/63 GRCh38 mapped; `SRL` has **21 transcripts (17 protein-coding)**, `ATP2A2` has 17; 169 MitoCarta 3.0 OXPHOS genes locked | 0 | **SUPPORTED** |
| **CONN02vA** | GTEx Portal API v2 (54-tissue median TPM + 5-tissue `singleTissueEqtl`/`Sqtl`) | `enter_core.gavish_donoho_effective_rank` + OXPHOS partial-$\rho$ firewall | Effective rank $= 8$; **`SRL` sQTL dominates eQTL in all 3 striated muscle tissues** (LV 72 vs 27, $p_{\min}=4.52\times 10^{-34}$; SkM 105 vs 1, $p_{\min}=9.26\times 10^{-186}$); **5/8 `LINK-19` pairs survive firewall** | 0 | **SUPPORTED** |
| **CONN02vB** | `GSE116250` (LV: 14 NF, 37 DCM, 13 ICM) + `GSE141910` (MAGNet LV: 166 NF, 166 DCM, 28 HCM; total $N=430$) | `enter_cell.donor_clustered_ols` (CR2) + DerSimonian–Laird RE meta-analysis | **`TENS-0017` (`SRL`) RESOLVED:** comp-adj RE $\beta = -0.7866$ ($p = 9.16\times 10^{-6}$). **`TENS-0006` (`ATP2A2`) RESOLVED:** $I^2 = 0.0\%$, comp-adj RE $\beta = -1.0239$ ($p = 8.32\times 10^{-36}$) | 0 | **SUPPORTED** |
| **CONN02vC** | GTEx v2 5-tissue cis-eQTL/sQTL + EBI GWAS Catalog v2 | `enter_coloc` exact cancellation-free ABF + `enter_mr.classical.fieller_confidence_set` | **12/12 tested cardiac-peripheral pairs reach `PP.H4 >= 0.97` & `BOUNDED` Fieller CI**, including `SRL` sQTL LV↔AA (`PP.H4 = 0.9983`) and LV↔SkM (`PP.H4 = 0.9989`), `GLP1R` eQTL LV↔AA (`PP.H4 = 1.0000`) | 34 | **SUPPORTED** |
| **CONN02vD** | `GSE330098` (MOTIVE-6 Six-Organ MPS, $N=108$: 12 paired Semaglutide 130 ng/mL vs 12 Western Diet controls across 6 organs) | `enter_cell.paired_donor_contrast` + TOST ($\pm 0.5$ SD) + top-1 driver removal | **Null remodeling:** `M1_SR_DYAD` $d_z = -0.0438$ ($p = 0.882$), `M3_INCRETIN_SOCE` $d_z = +0.010$ ($p = 0.973$), `MITOCARTA_OXPHOS` $d_z = +0.2893$ ($p = 0.338$, no backfire) | 1 | **REFUTED** |
| **CONN02vE** | `GSE116250` ($N=64$) & `GSE141910` ($N=366$) human LV | `enter_cell.donor_clustered_ols` (CR2) controlling for T-cell (`CD3D`/`CD3E`/`PTPRC`) + fibroblast (`COL1A1`/`POSTN`/`DCN`) | **Simpson's-paradox sign-flip:** negative raw `SRL↔IL7R` attenuates 65.2% in `GSE116250` ($p = 0.623$), but flips to **strongly positive intrinsic partial $\beta = +0.2996$ ($p = 3.33\times 10^{-7}$)** in `GSE141910` | 0 | **SUPPORTED** |
| **CONN02vF** | `GSE132007`/`GSE132008` (`EIF5A`/`DOHH` KO $\Delta\text{TE}$) $\times$ `GSE116250` HF DEGs (`5,072` shared genes) | Permutation null (1,000 draws) + Spearman concordance | Genome-wide $\Delta\text{TE}$ vs HF LFC $\rho = -0.0051$ ($p = 0.715$); `M1_SR_DYAD` ($n=2$: `ATP2A2`, `ASPH`) $p_{\text{perm}} = 0.514$; `SRL`/`JPH2`/`RYR2` unexpressed in non-muscle Ribo-seq (`bot_MISS`) | 8 | **REFUTED** |
| **CONN02vG** | Open Targets Platform v4 + ClinicalTrials.gov v2 + OpenFDA FAERS (element-wise True-PS) | Target tractability + CT.gov v2 + element-wise `patient.drug[]` True-PS | **4/10 clinically tractable targets** (`ATP2A2`, `RYR2`, `GLP1R`, `ORAI1`); 864 semaglutide, 357 tirzepatide, 556 liraglutide, 9 istaroxime trials; **FAERS True-PS exposes 24–40% bystander inflation** (semaglutide cardiac events drop 83.3% from 6 to 1) | 0 | **SUPPORTED** |
| **CONN02vH** | Resolution Ledger (`TENS-0006`, `TENS-0017`, Atlas v9 `SRL` tier patch), GraphML KG & Manifest | GraphML + JSONL + `ENTER-SHA256-MANIFEST/2.0` | 73 nodes, 85 edges, 12 dual-format figures, 43 typed `bot_MISS` tokens, 27 SHA-256 sealed files | 0 | **SUPPORTED** |

---

## 2. Formal Adjudication of Open `enter-connections` Tensions & Atlas Patch

### 2.1 `TENS-0017` (`SRL`: `083FvA` vs. `104DvU`) — **RESOLVED (`CONSISTENT_DOWNREGULATION`)**
Across 4 independent left-ventricle heart failure contrasts ($N = 430$: `GSE116250` DCM/ICM and `GSE141910` DCM/HCM) using `enter_cell.donor_clustered_ols` (CR2) adjusted for cardiomyocyte (`M7_CARDIOMYOCYTE_CORE`) and fibroblast (`M6_FIBROSIS_STROMA`) composition:
- `GSE116250` DCM vs NF: $\beta_{\text{adj}} = -1.2798$ ($p = 2.93\times 10^{-3}$)
- `GSE116250` ICM vs NF: $\beta_{\text{adj}} = -0.8941$ ($p = 6.56\times 10^{-2}$)
- `GSE141910` DCM vs NF: $\beta_{\text{adj}} = -0.5176$ ($p = 9.10\times 10^{-9}$)
- `GSE141910` HCM vs NF: $\beta_{\text{adj}} = -0.9291$ ($p = 1.85\times 10^{-5}$)
- **DerSimonian–Laird RE Meta-Analysis:** Unadjusted $\beta_{\text{RE}} = -0.8944$ ($p = 7.17\times 10^{-10}$, $I^2 = 42.66\%$); **Composition-Adjusted $\beta_{\text{RE}} = -0.7866$ ($p = 9.16\times 10^{-6}$, $I^2 = 53.39\%$)**.

### 2.2 `TENS-0006` (`ATP2A2` `FAILED_REPLICATION`: `084DvT` vs. `108DvI`) — **RESOLVED (`ROBUST_INTRINSIC_REPLICATION`)**
`ATP2A2` (SERCA2a) replicates across all 4 contrasts with **zero between-contrast heterogeneity ($I^2 = 0.0\%$)**:
- `GSE116250` DCM vs NF: $\beta_{\text{adj}} = -0.9524$ ($p = 1.58\times 10^{-3}$)
- `GSE116250` ICM vs NF: $\beta_{\text{adj}} = -0.9165$ ($p = 9.08\times 10^{-3}$)
- `GSE141910` DCM vs NF: $\beta_{\text{adj}} = -0.9971$ ($p = 1.41\times 10^{-21}$)
- `GSE141910` HCM vs NF: $\beta_{\text{adj}} = -1.2449$ ($p = 3.26\times 10^{-8}$)
- **DerSimonian–Laird RE Meta-Analysis:** Unadjusted $\beta_{\text{RE}} = -1.1459$ ($p = 6.91\times 10^{-50}$, $I^2 = 0.0\%$); **Composition-Adjusted $\beta_{\text{RE}} = -1.0239$ ($p = 8.32\times 10^{-36}$, $I^2 = 0.0\%$)**. By contrast, `RYR2` ($\beta_{\text{unadj}} = -0.3018 \to \beta_{\text{adj}} = -0.0195, p = 0.830$) and `PLN` ($\beta_{\text{unadj}} = -0.3357 \to \beta_{\text{adj}} = -0.1656, p = 0.083$) attenuate into non-significance after cardiomyocyte/fibroblast composition control, isolating `SRL` and `ATP2A2` as the true cell-intrinsic SR-dyad depletion markers.

### 2.3 Atlas v9 `SRL` Tier Patch (`tier UNKNOWN` $\to$ `TIER_1_SPLICING_DOMINANT_STRIATED_HUB`)
- **Isoform architecture (`CONN02v0`):** 21 GRCh38 transcripts (17 protein-coding).
- **Tissue specificity (`CONN02vA`):** $\tau = 0.9663$, Heart median `156.44` TPM, Skeletal Muscle `235.51` TPM, non-striated median `0.94` TPM (**165.5×** heart-to-non-striated enrichment, `STRIATED_MUSCLE_ENRICHED`).
- **Splicing dominance (`CONN02vA`):** Heart LV `72` sQTLs ($p_{\min} = 4.52\times 10^{-34}$) vs `27` eQTLs ($p_{\min} = 1.01\times 10^{-10}$); Heart AA `60` sQTLs ($p_{\min} = 9.72\times 10^{-59}$) vs `75` eQTLs ($p_{\min} = 2.90\times 10^{-7}$); Skeletal Muscle `105` sQTLs ($p_{\min} = 9.26\times 10^{-186}$) vs `1` eQTL ($p_{\min} = 4.62\times 10^{-8}$).

---

## 3. Cross-Tissue Firewall, Exact Colocalization & Simpson's Reversal

### 3.1 54-Tissue GTEx v2 OXPHOS Covariance Firewall (`CONN02vA`, `gavish_donoho_effective_rank = 8`)
- **Surviving `LINK-19` pairs (5/8):** `SRL↔JPH2` ($\rho_{\text{raw}} = 0.7841 \to \rho_{\text{partial}} = 0.7625, p = 2.10\times 10^{-11}$), `SRL↔LMNA` ($\rho_{\text{partial}} = 0.4556, p = 5.36\times 10^{-4}$), `JPH2↔ATP2A2` ($\rho_{\text{partial}} = 0.4156, p = 1.77\times 10^{-3}$), `SRL↔IL7R` ($\rho_{\text{partial}} = 0.3458, p = 0.0104$), and `SRL↔ATP2A2` ($\rho_{\text{partial}} = 0.2981, p = 0.0286$).
- **Failing `LINK-19` pairs (3/8):** `SRL↔EIF5A` ($\rho_{\text{partial}} = 0.2483, p = 0.070$), `SRL↔GLP1R` ($\rho_{\text{partial}} = 0.1716, p = 0.215$), and `GLP1R↔ORAI1` ($\rho_{\text{partial}} = -0.0201, p = 0.885$).

### 3.2 Exact Cross-Tissue ABF Colocalization & Bounded Fieller MR (`CONN02vC` — 12/12 `PP.H4 >= 0.97`)

| Gene | QTL | Tissue Pair | Shared | `PP.H3` | `PP.H4` | Lead Variant (GRCh38) | $\beta_{\text{Wald}}$ | Fieller 95% CI (`BOUNDED`) |
| :--- | :---: | :--- | :---: | :---: | :---: | :--- | :---: | :--- |
| `GLP1R` | eQTL | Heart LV ↔ Heart AA | 95 | 0.0000 | **1.0000** | `chr6_39064213_C_A_b38` | 0.7090 | `[0.507, 0.965]` |
| `LMNA` | sQTL | Heart LV ↔ Heart AA | 19 | 0.0000 | **1.0000** | `chr1_156137743_C_T_b38` | 0.9298 | `[0.752, 1.148]` |
| `SRL` | sQTL | Heart LV ↔ Skeletal Muscle | 72 | 0.0011 | **0.9989** | `chr16_4207285_T_C_b38` | 1.9837 | `[1.681, 2.392]` |
| `SRL` | sQTL | Heart LV ↔ Heart AA | 57 | 0.0017 | **0.9983** | `chr16_4207285_T_C_b38` | 1.5501 | `[1.271, 1.911]` |
| `EIF5A` | eQTL | Heart LV ↔ Heart AA | 59 | 0.0058 | **0.9942** | `chr17_7300302_G_A_b38` | 1.0239 | `[0.751, 1.368]` |
| `EIF5A` | eQTL | Heart LV ↔ Skeletal Muscle | 63 | 0.0058 | **0.9942** | `chr17_7300302_G_A_b38` | 0.7964 | `[0.611, 1.037]` |
| `SRL` | eQTL | Heart LV ↔ Heart AA | 14 | 0.0046 | **0.9940** | `chr16_4211063_A_G_b38` | 0.7554 | `[0.418, 1.246]` |
| `EIF5A` | eQTL | Heart LV ↔ Brain BA9 | 49 | 0.0077 | **0.9923** | `chr17_7300302_G_A_b38` | 1.3963 | `[0.914, 1.976]` |
| `EIF5A` | eQTL | Heart LV ↔ Whole Blood | 57 | 0.0104 | **0.9896** | `chr17_7300302_G_A_b38` | 0.4493 | `[0.290, 0.640]` |
| `LMNA` | sQTL | Heart LV ↔ Brain BA9 | 6 | 0.0133 | **0.9867** | `chr1_156137743_C_T_b38` | 0.7875 | `[0.530, 1.079]` |
| `JPH2` | eQTL | Heart LV ↔ Heart AA | 67 | 0.0241 | **0.9758** | `chr20_44112059_C_T_b38` | 0.7071 | `[0.433, 1.075]` |
| `JPH2` | eQTL | Heart LV ↔ Skeletal Muscle | 84 | 0.0242 | **0.9758** | `chr20_44112059_C_T_b38` | 0.5489 | `[0.364, 0.807]` |

*(Live EBI GWAS Catalog v2 mapped-gene association counts: `IL7R` = 265, `JPH2` = 95, `GLP1R` = 83, `LMNA` = 64, `ATP2A2` = 61, `SRL` = 41, `ORAI1` = 12.)*

### 3.3 `SRL↔IL7R` Simpson's-Paradox Sign-Flip (`CONN02vE`)
- In `GSE116250` ($N = 64$), the negative unadjusted association ($\beta_{\text{unadj}} = -0.240, p = 0.031$) attenuates by **65.21%** upon controlling for T-cell (`CD3D`/`CD3E`/`PTPRC`) and fibroblast (`COL1A1`/`COL1A2`/`COL3A1`/`POSTN`/`DCN`) infiltration ($\beta_{\text{adj}} = -0.0835, p = 0.623$).
- In the larger MAGNet cohort (`GSE141910`, $N = 366$), unadjusted `SRL↔IL7R` is negative ($\beta_{\text{unadj}} = -0.1678, p = 0.0304$), but **reverses sign to a highly significant positive intrinsic partial association ($\beta_{\text{adj}} = +0.2996, p = 3.33\times 10^{-7}$)** after T-cell and fibrosis adjustment — consistent with the positive GTEx 54-tissue partial correlation ($\rho_{\text{partial}} = +0.3458, p = 0.0104$).

---

## 4. Explicit Falsifications (Negative Results Preserved)

1. **`CONN02vD` (`REFUTED`): Semaglutide (`130 ng/mL`) in MOTIVE-6 Six-Organ MPS (`GSE330098`) Does Not Remodel `M1_SR_DYAD` or `M3_INCRETIN_SOCE`.**
   Across 12 paired organ-batch contrasts (Adipocyte, Gut Epithelium, Hepatocyte, Pancreatic Islet, Skeletal Myoblast, Neuron; Semaglutide vs Western Diet vehicle), `M1_SR_DYAD` ($d_z = -0.0438, p = 0.882$) and `M3_INCRETIN_SOCE` ($d_z = +0.010, p = 0.973$) are completely flat, with zero `MITOCARTA_OXPHOS` backfire ($d_z = +0.2893, p = 0.338$).
2. **`CONN02vF` (`REFUTED`): Non-Muscle `EIF5A`/`DOHH` KO Ribo-seq (`GSE132007`/`GSE132008`) Does Not Couple to HF DEGs or SR-Dyad Stalling.**
   Across `5,072` shared expressed genes with `GSE116250`, genome-wide $\Delta\text{TE}$ vs HF $\log_2\text{FC}$ is null ($\rho = -0.0051, p = 0.715$). `M1_SR_DYAD` ($n = 2$ expressed: `ATP2A2`, `ASPH`) shows $p_{\text{perm}} = 0.514$, while cardiac-enriched `SRL`, `JPH2`, `RYR2`, and `PLN` are unexpressed in non-muscle Ribo-seq (`8` typed `bot_MISS` tokens). Notably, `M2_NUCLEAR_LAMINA` (`LMNA`, `NUP93`, `NUP153`) replicates strong $\Delta\text{TE}$ elevation ($+1.0221, z = 2.634, p_{\text{perm}} = 0.00999$), echoing `CONN01vA`.

---

## 5. Translational Tractability & OpenFDA FAERS True-PS Audit (`CONN02vG`)

- **Open Targets Platform v4 (4/10 clinically tractable):** `ATP2A2` (Advanced Clinical, `1,366` diseases), `GLP1R` (Advanced Clinical, `1,157` diseases), `RYR2` (High-Quality Ligand, `1,050` diseases), `ORAI1` (High-Quality Ligand, `1,224` diseases). `SRL` (`193` diseases), `JPH2` (`134`), `LMNA` (`5,423`), `PLN` (`308`), `IL7R` (`852`), and `EIF5A` (`224`) currently lack clinical small-molecule tractability flags.
- **ClinicalTrials.gov v2:** `semaglutide` (`864` trials), `liraglutide` (`556`), `tirzepatide` (`357`), `istaroxime` (`ATP2A2`/SERCA2a activator, `9` trials), `zegocractin`/`CM4620` (`ORAI1`, `8` trials), `IL7R` antagonists (`lusvertikimab`/`OSE-127`/`GSK2618960`, `5` trials).
- **OpenFDA FAERS Element-Wise True-PS Guardrail:**

| Drug | Total FAERS Reports | Sample $n$ | True-PS Fraction | Bystander Fraction | Cardiac Events (Doc-Level $\to$ True-PS) | GI/Pancreatic (True-PS) | Neuropsych (True-PS) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Semaglutide** | 8,260 | 100 | 0.60 | **40.0%** | `6` $\to$ `1` (**-83.3%**) | 21 | 6 |
| **Tirzepatide** | 3,776 | 100 | 0.68 | **32.0%** | `13` $\to$ `7` (**-46.2%**) | 11 | 3 |
| **Liraglutide** | 5,757 | 100 | 0.76 | **24.0%** | `4` $\to$ `2` (**-50.0%**) | 8 | 1 |

---

## 6. Public Dataset Provenance & Packaged Outputs

- **GEO Cohorts:** [GSE116250](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116250), [GSE141910](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141910), [GSE330098](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330098), [GSE132007](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132007), [GSE132008](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132008).
- **APIs & Registries:** [GTEx Portal API v2](https://gtexportal.org/api/v2/), [Ensembl REST GRCh38](https://rest.ensembl.org/), [EBI GWAS Catalog v2](https://www.ebi.ac.uk/gwas/rest/api/v2/), [Open Targets v4 GraphQL](https://api.platform.opentargets.org/api/v4/graphql), [ClinicalTrials.gov v2](https://clinicaltrials.gov/api/v2/studies), [OpenFDA FAERS](https://api.fda.gov/drug/event.json), [MitoCarta 3.0](https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways), [cheungngo/enter-genomics](https://github.com/cheungngo/enter-genomics), [cheungngo/enter-conjectures](https://github.com/cheungngo/enter-conjectures).
- **Packaged in `CONN02_R1_Results.zip` (also uploaded to Google Drive `EC2026_Results`):** 9 strict RFC-8259 JSONs (`studies/CONN02v0.json`–`vH.json`), 4 CSV tables, 12 dual-format 300-DPI figures (6 PNG + 6 SVG), `CONN02_knowledge_graph.graphml` (73 nodes / 85 edges), `CONN02_enter_connections_claims.jsonl`, `SHA256_MANIFEST_CONN02.json` (27 sealed files), `test_suite_conn02.py`, `pytest_normal.log` & `pytest_opt.log` (6/6 PASS), `Programme_CONN02_9Studies.ipynb`, and `Suite_CONN02_Master_Summary.md`.
