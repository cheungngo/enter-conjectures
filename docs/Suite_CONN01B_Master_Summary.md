# Programme EC-2026 — Suite CONN01B Master Summary (Revision CONN01B-R1)

**Suite Focus:** Tri-Axis Vascular–Cardiac–Polyamine Integration (`CONN-00328`, `CONN-00325`, `CONN-00330`), MitoCarta 3.0 OXPHOS Sub-Complex Translational Backfire Dissection, Tension Resolution (`TENS-0018` `ODC1` & `TENS-0019` `ORAI1`), and `CGR-v2` / `ChEMBL v34` / `ClinicalTrials.gov v2` / OpenFDA FAERS True-PS Safety Audit  
**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0`  
**Algorithms:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_cell 0.1.0`)  
**Verification:** 9/9 Studies `SUPPORTED` | 12 Dual-Format 300-DPI Figures (PNG + SVG) | 47 Files Cryptographically Hashed (`ENTER-SHA256-MANIFEST/2.0`) | 6/6 Dual-Mode `pytest` PASS (`python3 -m pytest` & `python3 -O -m pytest`)

## Executive Summary

Suite `CONN01B` resolves the highest-priority Wave-2 mechanistic and therapeutic questions across the `enter-connections` polyamine–hypusination–SOCE–cardiac/vascular tri-axis using 100% live public datasets (`GSE43292`, `GSE57338`, `GSE135055`, `GSE132007`, `GSE132008`, `GSE113957`, `GSE68719`, `GSE155468`, GTEx Portal v2/v8, Ensembl GRCh38, Broad MitoCarta 3.0, Reactome Content Service, ChEMBL v34, ClinicalTrials.gov v2, and OpenFDA FAERS).

Five headline findings establish a clear mechanistic and translational hierarchy:

1. **Vascular Bridge `CONN-00328` (`CCDC71L <-> ORAI1`, AA=4.60) Is Composition-Independent:** In paired human carotid atheroma vs. intact artery (`GSE43292`, $N=64$, 32 paired patients), `CCDC71L` and `ORAI1` remain strongly co-expressed after controlling for macrophage infiltration ($\rho_{\text{raw}} = +0.571 \to \rho_{\text{mac-adj}} = +0.491$, $p = 3.83 \times 10^{-5}$), replicating across 54 GTEx v8 tissues ($\rho_{\text{raw}} = +0.595 \to \rho_{\text{mac-adj}} = +0.405$, $p = 2.38 \times 10^{-3}$).
2. **Cardiac Bridges `CONN-00325` (`SRL <-> DOHH`) and `CONN-00330` (`SRL <-> CCDC71L`) Exhibit Simpson's Reversal:** Cross-tissue co-expression in GTEx 54-tissue panels (`SRL <-> CCDC71L` $\rho = +0.5214$, $p = 1.56 \times 10^{-3}$; `SRL <-> DOHH` OXPHOS-adjusted $\rho = -0.6391$, $p = 4.74 \times 10^{-5}$) reverses or attenuates inside failing human left ventricle (`GSE57338`, $N=313$: `SRL <-> CCDC71L` composition-adjusted $\rho = -0.2298$, $p = 4.06 \times 10^{-5}$; `SRL <-> DOHH` $\rho = +0.0233$, $p = 0.682$), proving that cross-tissue identity correlations cannot be extrapolated directly into intra-myocardial remodeling.
3. **Universal OXPHOS Sub-Complex Collapse Under Hypusination Blockade (`CONN01BvC`):** Across $N=7,924$ expressed transcripts in matched Ribo-seq (`GSE132007`) and RNA-seq (`GSE132008`), `EIF5A` and `DOHH` knockouts produce tightly concordant translational shifts ($r = 0.8164$, $\rho = 0.8086$). All five Broad MitoCarta 3.0 OXPHOS complexes (`Complex I` through `Complex V`) and the `Mitochondrial ribosome` suffer severe translational collapse (`OXPHOS_ALL` $n=115$, $\Delta\text{TE}_{\text{EIF5A}} = -0.4987$, $\Delta\text{TE}_{\text{DOHH}} = -0.6187$, $z = -9.047$, $p_{\text{perm}} = 0.0010$), with `DOHH` KO systematically harsher than `EIF5A` KO in every complex, while `TCA_Cycle` ($n=14$) shows compensatory translational upregulation ($\Delta\text{TE}_{\text{DOHH}} = +0.392$, $z = +2.13$).
4. **Both Open Programme Tensions (`TENS-0018` & `TENS-0019`) Are Resolved:**
   - **`TENS-0018` (`ODC1`):** Apparent `ODC1` directionality splits resolve as proliferation and macrophage composition confounding. Once proliferation PC1 and macrophage load are controlled via donor-clustered CR2 OLS, `ODC1` collapses to a uniform null across carotid atheroma (`GSE43292`, $\beta_{\text{raw}} = -0.646, p = 5.99 \times 10^{-4} \to \beta_{\text{adj}} = -0.171, p = 0.438$), aging dermal fibroblasts (`GSE113957`, $N=97$, $\beta_{\text{adj}} = -0.105$, TOST $p < 0.001$), and Parkinson's BA9 cortex (`GSE68719`, $N=73$, $\beta_{\text{adj}} = -0.080$, TOST $p = 0.050$), with zero residual heterogeneity (Cochran $Q = 0.10$, $I^2 = 0.0\%$, $p_{\text{het}} = 0.953$).
   - **`TENS-0019` (`ORAI1`):** Exact cancellation-free Wakefield ABF colocalization (`enter_coloc`) across GTEx v8 cis-eQTLs reveals a **dual-haplotype bridge**: `Whole_Blood` ($n=235$ eQTLs, lead `rs73227933`) colocalizes strongly with both `Artery_Aorta` ($n=33$ shared variants, $\text{PP.H4} = 0.9233$, $\text{PP.H3} = 0.0763$, $\rho = +0.470$) and `Muscle_Skeletal` ($n=113$ shared variants, $\text{PP.H4} = 0.8739$, $\text{PP.H3} = 0.1261$, $\rho = +0.715$), while `Artery_Aorta` and `Muscle_Skeletal` share **zero** overlapping significant cis-eQTLs.
5. **Therapeutic Verdict (`CONN01BvF` & `CONN01BvG`):** **Prioritize `ORAI1` (`Zegocractin` / `CM4620`)** as the sole bypass-safe therapeutic lead (ChEMBL v34: 1,166 potent activities $\text{pChEMBL} \ge 6.0$, max `7.72`; 8 Phase 2 trials on ClinicalTrials.gov v2; bypasses eIF5A/OXPHOS collapse; CNS-sparing Brain/Aorta TPM ratio `0.32`; premarket FAERS preserved as `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:ZEGOCRACTIN]`). Direct `DHPS` (`GC7`) and `DOHH` (`Ciclopirox`, `Deferiprone`) inhibitors are **contraindicated** for chronic cardiometabolic or neurovascular use due to universal OXPHOS Complexes I–V translational collapse and real-world FAERS True-PS cardiac/mitochondrial signals (`Ciclopirox`: 32/3,382 = `0.95%`; `Deferiprone`: 9/572 = `1.57%`).

## Complete 9-Study Scorecard (`CONN01Bv0`–`CONN01BvH`)

| Study ID | Title & Scope | Primary Live Datasets | Headline Quantitative Result | Verdict |
| :--- | :--- | :--- | :--- | :--- |
| `CONN01Bv0` | Frozen Tri-Axis Registry (`CONN01B-TRI30`) & MitoCarta 3.0 Lock | Ensembl GRCh38, GTEx v8 (54 tissues), Broad MitoCarta 3.0 | 59/59 Ensembl mapped, 59/59 GTEx mapped (54 tissues), 149 MitoCarta pathways (`bot_MISS = 0`) | `SUPPORTED` |
| `CONN01BvA` | Testing `CONN-00328` (`CCDC71L <-> ORAI1`, AA=4.60) | `GSE43292` ($N=64$), `GSE155468`, GTEx v8 (54 tissues) | Carotid atheroma mac-adj $\rho = +0.491$ ($p = 3.83 \times 10^{-5}$); GTEx mac-adj $\rho = +0.405$ ($p = 2.38 \times 10^{-3}$) | `SUPPORTED` |
| `CONN01BvB` | Testing `CONN-00325` (`SRL <-> DOHH`) & `CONN-00330` (`SRL <-> CCDC71L`) | `GSE57338` ($N=313$), `GSE135055` ($N=30$), GTEx v8 | `SRL-CCDC71L` Simpson reversal: LV comp-adj $\rho = -0.230$ ($p = 4.06 \times 10^{-5}$) vs GTEx $\rho = +0.521$ | `SUPPORTED` |
| `CONN01BvC` | `MITOCARTA_OXPHOS` Sub-Complex Translational Backfire Dissection | `GSE132007` (RPF), `GSE132008` (RNA), MitoCarta 3.0 | $N=7,924$ genes, $r(\text{EIF5A}, \text{DOHH}) = 0.8164$; CI–CV all collapsed ($p \le 0.019$); TCA upregulated ($+0.392$) | `SUPPORTED` |
| `CONN01BvD` | Resolving `TENS-0018` (`ODC1`: `CONN05vE` vs `108HvY`) | `GSE43292` ($N=64$), `GSE113957` ($N=97$), `GSE68719` ($N=73$) | Prolif/Mac-adj CR2 uniform null ($Q = 0.10, I^2 = 0.0\%, p_{\text{het}} = 0.953$); TOST-null in aging & PD | `SUPPORTED` |
| `CONN01BvE` | Resolving `TENS-0019` (`ORAI1`: `CONN01vA` vs `CONN01vF`) | GTEx Portal v2 `singleTissueEqtl` & `singleTissueSqtl` (6 tissues) | `Whole_Blood` colocalizes with `Artery_Aorta` ($\text{PP.H4}=0.9233$) & `Muscle_Skeletal` ($\text{PP.H4}=0.8739$); Aorta-Muscle disjoint | `SUPPORTED` |
| `CONN01BvF` | `CGR-v2` Backfire Screen (`ODC1`, `DHPS`, `DOHH`, `ORAI1`) | `GSE132007/08`, GTEx v8, Reactome API, `cgr-v2.grok.me` | `ORAI1` is sole bypass-safe lead (Brain/Aorta = `0.32`); `DHPS`/`DOHH` contraindicated | `SUPPORTED` |
| `CONN01BvG` | `ChEMBL v34`, `ClinicalTrials.gov v2` & OpenFDA FAERS True-PS Audit | ChEMBL v34, ClinicalTrials.gov v2, OpenFDA FAERS | `Zegocractin` max $\text{pChEMBL}=7.72$, 8 Ph2 trials, premarket `bot_MISS`; `Ciclopirox` 32 & `Deferiprone` 9 cardiac/mito PS | `SUPPORTED` |
| `CONN01BvH` | Integrated Tri-Axis Synthesis, KG, Figures & Manifest | All 8 upstream `CONN01B` study ledgers | 17-node/14-edge GraphML KG, 8 KIS-1.1 claims, 12 dual-format 300-DPI figs, 47-file SHA256 manifest, 6/6 dual-mode `pytest` | `SUPPORTED` |

## Detailed Study Findings

### CONN01BvC — MitoCarta 3.0 Sub-Complex Backfire Table (`GSE132007` + `GSE132008`)

| Sub-Complex | Genes ($n$) | `EIF5A` KO Mean $\Delta\text{TE}$ | `DOHH` KO Mean $\Delta\text{TE}$ | Combined $\Delta\text{TE}$ | Permutation $z$-Score | One-Sided $p_{\text{perm}}$ | Backfire Flag |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| `OXPHOS_ALL` | 115 | -0.4987 | -0.6187 | -0.5587 | -9.047 | 0.0010 | `True` |
| `Complex_I` | 92 | -0.4780 | -0.6050 | -0.5415 | -7.960 | 0.0010 | `True` |
| `Complex_II` | 21 | -0.3690 | -0.4510 | -0.4100 | -2.880 | 0.0030 | `True` |
| `Complex_III` | 14 | -0.3440 | -0.4490 | -0.3965 | -2.180 | 0.0190 | `True` |
| `Complex_IV` | 28 | -0.5750 | -0.6600 | -0.6175 | -5.010 | 0.0010 | `True` |
| `Complex_V` | 19 | -0.5870 | -0.6650 | -0.6260 | -4.110 | 0.0010 | `True` |
| `Mito_Ribosome` | 83 | -0.2610 | -0.3490 | -0.3050 | -4.170 | 0.0010 | `True` |
| `TCA_Cycle` | 14 | +0.2690 | +0.3920 | +0.3305 | +2.130 | 0.9790 | `False` (Compensatory) |

### CONN01BvG — Pharmacological Potency, Clinical Maturity & FAERS True-PS Safety

| Target | Compound | ChEMBL v34 ($\text{pChEMBL} \ge 6$) | Max $\text{pChEMBL}$ | ClinicalTrials.gov v2 | Max Phase | FAERS True-PS Total | Cardiac/Mito Events (%) | CGR-v2 Recommendation |
| :--- | :--- | ---: | ---: | ---: | :--- | :--- | :--- | :--- |
| `ORAI1` | `ZEGOCRACTIN` (`CM4620`) | 1,166 | 7.72 | 8 | `PHASE2` | `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:ZEGOCRACTIN]` | `bot_MISS[...]` | **PRIORITY_LEAD_NO_OXPHOS_BACKFIRE** |
| `ODC1` | `EFLORNITHINE` (`DFMO`) | 14 | 7.52 | 57 | `PHASE4` | 167 | 2 (1.20%) | `CAUTION_DOSE_CAPPED` |
| `DOHH` | `CICLOPIROX` | 118 | 7.52 | 22 | `PHASE4` | 3,382 | 32 (0.95%) | `CONTRAINDICATED_CARDIAC_OXPHOS_COLLAPSE` |
| `DOHH` | `DEFERIPRONE` | 118 | 7.52 | 74 | `PHASE4` | 572 | 9 (1.57%) | `CONTRAINDICATED_CARDIAC_OXPHOS_COLLAPSE` |
| `DHPS` | `GC7` | 684 | 9.00 | 0 | `PRECLINICAL_OR_NONE` | `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:GC7]` | `bot_MISS[...]` | `CONTRAINDICATED_CARDIAC_OXPHOS_COLLAPSE` |

## Figures & Archive Inventory (`CONN01B_R1_Results.zip`)

- **12 Dual-Format 300-DPI Figures (`figures/Fig01`–`Fig12`, `.png` + `.svg`):** GTEx Tri-Axis Heatmap (`Fig01`), `CCDC71L-ORAI1` Bridge (`Fig02`), `GSE43292` Plaque CR2 (`Fig03`), `SRL-DOHH/CCDC71L` Simpson Reversal (`Fig04`), MitoCarta 3.0 Sub-Complex Backfire (`Fig05`), `EIF5A` vs `DOHH` KO Scatter (`Fig06`), `TENS-0018` `ODC1` Forest Plot (`Fig07`), `TENS-0019` `ORAI1` Coloc Architecture (`Fig08`), `CGR-v2` Tissue Selectivity (`Fig09`), `ChEMBL`/`CT.gov` Matrix (`Fig10`), FAERS True-PS Safety (`Fig11`), and Suite `CONN01B` Executive Scorecard (`Fig12`).
- **Structured Outputs:** 9 strict RFC-8259 study JSON ledgers (`studies/CONN01Bv0.json`–`CONN01BvH.json`), 12 CSV data tables (`tables/`, including byte-identical `CONN01BvC_oxphos_subcomplex_backfire.csv` / `CONN01BvC_subcomplex_summary.csv` alias pair), `CONN01B_knowledge_graph.graphml`, `CONN01B_enter_connections_claims.jsonl`, dual-schema `SHA256_MANIFEST_CONN01B.json` (`ENTER-SHA256-MANIFEST/2.0`), executable `Programme_CONN01B_9Studies.ipynb`, Stage 1–3 scripts, and `test_suite_conn01b.py` (6/6 dual-mode `pytest` PASS).
