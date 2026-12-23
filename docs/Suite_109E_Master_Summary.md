# Programme 109E — Allergo-Oncology, Epithelial Resilience, Neuroimmune Signalling & Carcinogenesis Atlas: Master Summary (v1.0.0)

**Governance Specification:** ENTER-SIS 4.4 + ENTER-KIS 1.0  
**Algorithmic Stack:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_cell 0.1.0`, `cgr_enter 8.1.0`, `enter_spatial`, `enter_coloc 3.1.0`)  
**Structural & Audit Inspiration:** `cheungngo/enter-conjectures` (24-conjecture register, 20-ledger audit, typed `bot_MISS[...]` witnesses, strict RFC 8259 JSON, dual-mode `pytest`)  
**Locked Gene Panel:** `ENTER-EPIRES-24 v1.0` (24 modules `E01`–`E24`, 287 unique HGNC genes, `SHA-256 = 362120a0398a40b52e2de9d0ed0ad0d2195a85d2b406dcdf633a5dedd92158e9`)  
**Execution Date (UTC):** 2026-12-23  
**Integrity Guarantees:** `PUBLIC_DATA_ONLY = True`, `CONTROLLED_ACCESS_DATA = False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, `STRICT_RFC8259_JSON = True`, `ALLOW_NAN = False`

---

## Executive Overview

Programme 109E executes all **24 studies (`109EvA`–`109EvX`)** across six sections—bulk transcriptomic continuum and specificity (`109EvA`–`109EvD`), epigenomic methylation and chromatin architecture (`109EvE`–`109EvH`), spatial and compartment-resolved biology (`109EvI`–`109EvL`), neuroimmune/metabolic CGR and mitochondrial bioenergetics (`109EvM`–`109EvP`), germline genetics, GTEx v8 cis-QTLs, mammalian orthology, and protein evidence (`109EvQ`–`109EvT`), and clinical reversibility, checkpoint toxicity, falsification, and atlas integration (`109EvU`–`109EvX`)—using **100% live open-access public datasets**.

Across **17 live bulk and spatial GEO expression matrices**, **7 live epigenomic cohorts** (streamed 5,000-CpG live beta slices and metadata), and **5 live public REST APIs** (MyGene.info, GTEx Portal API v2, EBI GWAS Catalog API v2, Ensembl Compara REST, and Human Protein Atlas), the suite yields:

- **24 / 24 studies executed** (**17 `LIVE_COMPLETED`**, **7 `PARTIAL_LIVE_WITH_BOT_MISS`** with explicit typed `bot_MISS[...]` witnesses and zero missing-as-zero imputation).
- **24 / 24 conjectures audited (`109E-H01`–`109E-H24`)** across 20/20 passing ENTER-SIS 4.4 governance ledgers (`L01`–`L20`).
- **6 / 6 dual-mode `pytest` checks PASS** in both standard (`python3 -m pytest`) and optimized (`python3 -O -m pytest`) modes.
- **58 result artifacts** cryptographically hashed in `SHA256_MANIFEST_109E.json`, accompanied by **6 publication-grade figures** (`Fig1`–`Fig6`), an interactive HTML dashboard (`109E_Interactive_Dashboard.html`), and a portable Google Colab + Drive notebook (`Programme_109E_24Studies.ipynb`).

### Headline Scientific Findings

1. **Generic Inflammatory Remodeling Dominates Allergy–Cancer Transcriptomic Overlap (`109EvA`, `109EvB`):** Across the locked 24-module panel, atopic dermatitis (AD, `GSE121212`) correlates strongly with cutaneous squamous cell carcinoma (cSCC, `GSE32628`, $\rho = 0.597, p = 0.00205$) and actinic keratosis (`GSE98774`, $\rho = 0.677, p = 0.000284$), yet psoriasis (`GSE121212`) shows a parallel positive correlation with cSCC ($\rho = 0.370, p = 0.0748$) and high correlation with AD ($\rho = 0.694$). Applying `enter_core.steiger_dependent_r_test` confirms that AD does not statistically exceed psoriasis in cSCC alignment ($z = 1.36, p = 0.174$), refuting an allergy-exclusive bulk axis (`109E-H02: REFUTED_GENERIC_INFLAMMATION_DOMINANT`).
2. **DNA-Repair Upregulation Is Heavily Proliferation-Confounded (`109EvD`):** Adjusting `E12` (DNA Repair & Genome Maintenance) for `E11` (Cell Cycle / Proliferation) and tissue composition using donor-clustered CR2 regression (`enter_cell.donor_clustered_ols`) attenuates the apparent DNA-repair signal by a **median of 62.6%** across six AD/psoriasis/AK/cSCC cohorts, with **6/6 cohorts passing TOST equivalence** (`cgr_enter.tost_equivalence_test`, $\pm 0.5$ SD margin).
3. **cSCC and Human Ageing Exhibit Massive Epigenetic Variance Expansion (`109EvF`, `109EvG`):** On live 850K methylation data (`GSE277273`, $n = 20$: 10 matched normal controls, 5 AK, 5 cSCC), **86.0% of audited CpGs show expanded standard deviation in cSCC vs. normal skin** (median SD ratio = **2.07**), paralleling longitudinal blood ageing (`GSE73115`, 2007 vs. 1997, **69.9%** SD-expanded). In psoriatic epidermis undergoing narrowband UVB (`GSE63315`), **1,593 pre-UV FDR < 0.05 CpGs** partition into **309 phototherapy-reversible** and **877 persistent** loci post-UV.
4. **Tissue Composition Explains 42.7% of Bulk Variance and Epidermis vs. Dermis Invert Sign (`109EvJ`, `109EvK`, `109EvL`):** Across 5 cohorts, three compartment surrogates (`E01`, `E08`, `E09`) explain a mean **$R^2 = 42.7\%$** of module variance (highest for `E10` ECM = `67.1%` and `E03` = `65.5%`). Yet spatial associations survive layer-restricted permutation (`enter_spatial.layer_restricted_permutation_test` on live `GSE221000` GeoMx PanCK+/PanCK- ROIs, $n = 136$: `E06 × E11` $r = 0.385, p = 0.002$; `E19 × E17` $r = 0.520, p = 0.002$; replicated across 8,885 `GSE144239` cSCC Visium spots, $p < 10^{-30}$). Crucially, LCM AD epidermis vs. dermis (`GSE120721`) exhibits **7 sign-inverted modules** (`E01`, `E02`, `E03`, `E04`, `E14`, `E16`, `E17`), proving bulk skin averages cancel compartment-specific pathology.
5. **Non-Neuronal Metabolic CGR Dominates Skin Over Canonical Neuronal Receptors (`109EvM`–`109EvP`):** Human skin expresses metabolic glutamate/glutamine CGR genes (`SLC1A1`, `GLUL`, `GLS`, `GAD1`) at **median $\log_2(\text{CPM}+1) = 5.81$** versus **0.60** for canonical neuronal ionotropic/metabotropic receptors (`GRIA1`, `GRIN1`, `GRM5`). `E22` (Glutamate/Glutamine Metabolism) is elevated in both AD ($g = 0.56$) and cSCC ($g = 1.50$) and passes leave-one-gene-out stability (`enter_core.leave_one_gene_out_jackknife`, top driver `SLC1A5`, sign preserved = `True`). Proliferation-adjusted `E19` (Ca2+/Neuroimmune) × `E17` (OXPHOS) coupling flips polarity across states ($\rho = -0.65$ to $+0.14$).
6. **Live Human Genetics, GTEx v8 QTLs, Orthology & Clinical Translation (`109EvQ`–`109EvW`):** Live EBI GWAS Catalog v2 queries across 8 traits show shared mapped genes in **8/15 allergy × cancer pairs**. Live GTEx v8 across 60 gene–tissue pairs identifies **23 expression-only**, **9 dual eQTL+sQTL**, **4 splicing-only**, and **24 no-cis-QTL** pairs. Live Ensembl Compara confirms **91.1% mean mammalian orthology** across 16 barrier/maintenance genes × 7 mammals. In randomized AD trials (`109EvU`), Dupilumab (`GSE130588`, $n = 208$) significantly reverses `E05` (Type-2/Alarmin) at Week 16 (FDR < 0.05), while Crisaborole (`GSE133477`, $n = 242$) reverses `E05` and `E06` at Day 15. Reconstructed melanoma PBMC irAE bulk cohorts (`GSE186143`, $n = 53$: 17 severe vs. 36 mild) show nominal baseline immune-state separation (min $p = 0.0061$). Cross-platform falsification (`109EvW`) confirms strong RNA-seq vs. Affymetrix AD replication ($\rho = 0.529, p = 0.00791$) and Illumina vs. Affymetrix cSCC replication ($\rho = 0.427, p = 0.0375$), with **11/22 studies achieving `EXTERNALLY_REPLICATED`** status.

---

## Section 2 Live Dataset Corrections Verified on GEO

Before executing statistical inference, every GEO series matrix and supplementary file was verified live against its primary metadata, enforcing four critical Section 2 governance corrections (`L07`–`L10`):

| Ledger | GEO Accession | Plan/Prior Assumption | Live Verified Reality on GEO | Action Taken |
| :--- | :--- | :--- | :--- | :--- |
| `L07` | `GSE73894` | AD skin methylation | **Psoriasis skin 450K methylation** (155 psoriasis vs. 64 normal; $n = 219$) | Strictly classified as Psoriasis skin methylation; AD skin methylation logged as `bot_MISS[NO_AD_EPIDERMAL_METHYLATION]`. |
| `L08` | `GSE63315` | AD phototherapy methylation | **Psoriatic epidermis NB-UVB 450K** (12 PRE-UV, 12 MID-UV, 11 POST-UV, 12 CTRL; $n = 47$) | Strictly analyzed as single-arm Psoriasis NB-UVB paired with `GSE53431` ($n = 47$); missing untreated arm logged as `bot_MISS[NO_LONGITUDINAL_CONTROL]`. |
| `L09` | `GSE60709` | Skin DNA methylation | **GPL6947 epidermal expression microarray** (19 AD, 14 Control; $n = 33$, 284/287 panel genes mapped via `GPL6947.annot.gz`) | Strictly analyzed as AD epidermal transcriptomics in `109EvC` and `109EvL`. |
| `L10` | `GSE186143` | 66 undifferentiated samples | **66 total samples** (61 Melanoma + 5 Healthy); `char_7` cleanly isolates **Bulk cohort 1 (26) + Bulk cohort 2 (27) = 53 clinical patients** (17 severe vs. 36 mild irAE), excluding 7 single-cell discovery + 6 NA | Reconstructed exact $n = 53$ clinical bulk cohort in `109EvV`. |

---

## Live Cohort Inventory & `enter_cell` Gene Universe Certificates

All 17 live bulk and spatial expression cohorts achieved **91.6%–99.7% module coverage** across the locked 287-gene `ENTER-EPIRES-24 v1.0` panel and passed `enter_cell.compute_gene_universe_certificate` (`coverage_adequate = True`):

| Cohort | Modality / Platform | Matched Panel Genes | Samples / ROIs / Spots | Primary Role in Programme 109E |
| :--- | :--- | :---: | :---: | :--- |
| `GSE121212` | Skin RNA-seq (AD/PSO/HC) | 279 / 287 | 147 | Core cross-disease continuum, Steiger specificity, CGR, LOGO |
| `GSE32924` | AD Skin Affymetrix GPL570 | 284 / 287 | 33 | External AD cross-platform replication (`109EvA`, `109EvW`) |
| `GSE36842` | Acute vs. Chronic AD GPL570 | 284 / 287 | 39 | Acute vs. chronic AD continuum (`109EvA`) |
| `GSE13355` | Psoriasis Skin GPL570 | 284 / 287 | 180 | Psoriasis specificity control (`109EvB`) |
| `GSE60709` | AD Epidermis Illumina GPL6947 | 284 / 287 | 33 | Epidermal barrier atlas (`109EvC`, `109EvL`) |
| `GSE120721` | AD LCM Epidermis & Dermis GPL570 | 284 / 287 | 52 | Compartment polarity & sign inversion (`109EvC`, `109EvI`, `109EvL`) |
| `GSE32628` | Normal/AK/cSCC Illumina GPL6102 | 280 / 287 | 42 | Core AK/cSCC carcinogenesis continuum (`109EvA`–`109EvD`, `109EvO`) |
| `GSE2503` | Normal/AK/cSCC Affymetrix GPL96 | 266 / 287 | 15 | External cross-platform cSCC replication (`109EvA`, `109EvD`, `109EvW`) |
| `GSE98774` | Sun-exposed/AK/NS GPL570 | 284 / 287 | 54 | AK validation & barrier continuity (`109EvA`, `109EvC`, `109EvI`) |
| `GSE45216` | AK vs. cSCC GPL570 | 284 / 287 | 40 | Premalignant-to-invasive transition (`109EvA`) |
| `GSE53431` | Psoriasis NB-UVB Illumina GPL10558 | 284 / 287 | 47 | Phototherapy transcriptomic reversibility (`109EvG`) |
| `GSE130588` | Dupilumab vs. Placebo AD Trial GPL570 | 284 / 287 | 208 | Week-16 baseline-adjusted DiD reversibility (`109EvU`) |
| `GSE133477` | Crisaborole vs. Vehicle AD Trial GPL570 | 268 / 287 | 242 | Day-15 split-body DiD reversibility (`109EvU`) |
| `GSE221000` | AK GeoMx Spatial (PanCK+/PanCK-) | 263 / 287 | 136 ROIs | Layer-restricted permutation & epidermal/dermal AK polarity (`109EvI`, `109EvK`, `109EvL`) |
| `GSE144239` | cSCC Visium Spatial Transcriptomics | 275 / 287 | 8,885 spots | Spatial co-localization replication (`109EvJ`, `109EvK`) |
| `GSE186143` | Melanoma PBMC irAE Bulk TPM | 286 / 287 | 66 (53 clinical) | Pretreatment PBMC severe vs. mild irAE (`109EvV`) |
| `GSE78220` | Melanoma Anti-PD-1 Tumor FPKM | 283 / 287 | 28 | Anti-PD-1 responder vs. non-responder contrast (`109EvV`) |

---

## Study-by-Study Synthesis Across All 24 Studies (`109EvA`–`109EvX`)

### Section I — Transcriptomic Continuum, Specificity, Barrier & Proliferation Control (`109EvA`–`109EvD`)

- **`109EvA` (AD–AK–cSCC Molecular Continuum, `LIVE_COMPLETED`):** Across 7 cohorts (`GSE121212`, `GSE32924`, `GSE36842`, `GSE32628`, `GSE2503`, `GSE98774`, `GSE45216`), AD lesional skin (`GSE121212`) shows a strong 24-module rank correlation with cSCC (`GSE32628`, $\rho = 0.597, p = 0.00205$) and with `GSE98774` AK ($\rho = 0.677, p = 0.000284$), while correlation with `GSE32628` AK is modest ($\rho = 0.293, p = 0.165$; chronic AD `GSE36842` vs. AK $\rho = 0.111, p = 0.605$). Eleven modules are jointly upregulated in AD and cSCC (`E02`, `E03`, `E05`, `E06`, `E07`, `E08`, `E10`, `E11`, `E13`, `E16`, `E17`), whereas `E09`, `E19`, and `E21` distinguish cSCC.
- **`109EvB` (Allergy-Specific vs. Generic Inflammatory Carcinogenesis, `LIVE_COMPLETED`):** Using `enter_core.steiger_dependent_r_test`, the difference between $\rho(\text{AD}, \text{cSCC}) = 0.597$ and $\rho(\text{PSO}, \text{cSCC}) = 0.370$ (given $\rho(\text{AD}, \text{PSO}) = 0.694$, $n = 24$ modules) is non-significant ($\Delta\rho = +0.227$, Steiger $z = 1.36, p = 0.174$). Only 2 modules classify as `ALLERGY_ASSOCIATED`, compared with 6 `EPITHELIAL_REMODELING`, 4 `GENERIC_INFLAMMATION`, and 12 `UNRESOLVED`.
- **`109EvC` (Epidermal Barrier & Antiprotease Resilience Atlas, `LIVE_COMPLETED`):** In LCM AD epidermis (`GSE120721`), barrier/antiprotease remodeling is strongly activated (`E01` $g = 0.89$, `E02` $g = 3.25$, `E03` $g = 4.69$). In cSCC (`GSE32628`), `E02` ($g = 1.62, \text{FDR} = 4.97 \times 10^{-4}$) and `E03` ($g = 1.99, \text{FDR} = 5.70 \times 10^{-5}$) remain sharply elevated while terminal differentiation `E01` ($g = 0.20$) and `E04` ($g = -0.05$) diverge.
- **`109EvD` (Proliferation-Independent DNA Repair & Maintenance, `LIVE_COMPLETED`):** Applying `enter_cell.donor_clustered_ols` (CR2 variance) + `cgr_enter.tost_equivalence_test` ($\pm 0.5$ SD margin) across 6 cohorts demonstrates that adjusting `E12` (DNA Repair) for `E11` (Proliferation) and composition attenuates the unadjusted `E12` effect by a **median of 62.6%**, with **6/6 cohorts achieving TOST equivalence** within $\pm 0.5$ SD.

### Section II — Epigenomic Methylation, Variance Expansion & Phototherapy (`109EvE`–`109EvH`)

- **`109EvE` (Inflammatory Skin–Premalignancy DNA Methylation Atlas, `PARTIAL_LIVE_WITH_BOT_MISS`):** Live 5,000-CpG slices across `GSE277273` (850K Normal/AK/cSCC, 123 FDR < 0.05 CpGs in cSCC), `GSE73894` (Psoriasis 450K, 1,647 FDR < 0.05 CpGs), and `GSE152084` (AD blood 450K, 3,346 FDR < 0.05 CpGs) show weak positive concordance between psoriasis skin and cSCC across 21 shared probes ($\rho = 0.243, p = 0.289$; psoriasis vs. AK $\rho = 0.318, p = 0.160$) and zero concordance for AD blood vs. cSCC ($\rho = -0.074, p = 0.750$). Absence of public AD epidermal methylation is logged as `bot_MISS[NO_AD_EPIDERMAL_METHYLATION]`.
- **`109EvF` (Epigenetic Dispersion & Cellular Resilience Loss, `LIVE_COMPLETED`):** Live dispersion auditing confirms widespread stochastic variance expansion in cSCC (`GSE277273`: **86.0%** of CpGs have $\text{SD}_{\text{cSCC}} > \text{SD}_{\text{Normal}}$, median SD ratio = **2.07**) and longitudinal human ageing (`GSE73115` 2007 vs. 1997: **69.9%** SD-expanded).
- **`109EvG` (Phototherapy-Reversible vs. Persistent Signatures, `PARTIAL_LIVE_WITH_BOT_MISS`):** In `GSE63315` (psoriatic epidermis NB-UVB, 5,000-CpG slice), of **1,593 pre-UV FDR < 0.05 CpGs**, **309 reverse** post-UV while **877 persist**, paired with `GSE53431` transcriptomics ($n = 12$ pre-UV, $11$ post-UV, $12$ controls). Absence of an untreated longitudinal psoriasis control arm is logged as `bot_MISS[NO_LONGITUDINAL_CONTROL]`.
- **`109EvH` (Chromatin Accessibility & Methylation Concordance, `PARTIAL_LIVE_WITH_BOT_MISS`):** Live provenance and donor matching between `GSE277274` (ATAC-seq, 13 primary samples) and `GSE277273` (850K methylation, 123 cSCC FDR < 0.05 CpGs in slice) are verified; raw 2.7 GB ATAC-seq peak tarballs exceed Profile-1 VM disk budget and are logged as `bot_MISS[NO_DONOR_LEVEL_ATAC]` with Stage-2 Colab loaders provided in `Programme_109E_24Studies.ipynb`.

### Section III — Spatial Compartmentalization & Sign Inversion (`109EvI`–`109EvL`)

- **`109EvI` (Keratinocyte Cell-State Convergence, `PARTIAL_LIVE_WITH_BOT_MISS`):** Comparing keratinocyte-enriched AD LCM epidermis (`GSE120721`) against AK PanCK+ GeoMx epithelium (`GSE221000`) yields $\rho = 0.046$ ($p = 0.831$), highlighting stage-specific divergence between inflammatory eczema and UV-damaged premalignant keratinocytes. Multi-hundred-MB raw scRNA-seq tarballs (`GSE147424` 305 MB, `GSE200334` 561 MB) are logged as `bot_MISS[PUBLIC_FILE_UNAVAILABLE]` for Colab Stage 2.
- **`109EvJ` (Fibroblast–Immune Composition Attribution Atlas, `LIVE_COMPLETED`):** Across 5 cohorts (`GSE120721`, `GSE121212`, `GSE144239`, `GSE221000`, `GSE32628`), three compartment modules (`E01` keratinocyte, `E08` immune, `E09` fibroblast/vascular) explain a **mean $R^2 = 42.7\%$** of module variance (`GSE144239`: 47.2%, `GSE121212`: 46.2%, `GSE120721`: 45.0%, `GSE32628`: 38.4%, `GSE221000`: 37.0%), led by `E10` ECM ($R^2 = 67.1\%$) and `E03` ($65.5\%$).
- **`109EvK` (Spatial Comparison of Inflammatory & Neoplastic Skin, `PARTIAL_LIVE_WITH_BOT_MISS`):** `enter_spatial.layer_restricted_permutation_test` (499 permutations restricted within PanCK+ vs. PanCK- AOI layers on live `GSE221000`, $n = 136$ ROIs) confirms significant spatial coupling independent of tissue layer: `E05 × E24` ($r = 0.467, p = 0.002$), `E06 × E11` ($r = 0.385, p = 0.002$), `E19 × E17` ($r = 0.520, p = 0.002$), and `E08 × E10` ($r = 0.535, p = 0.002$). All four pairs replicate across **8,885 live `GSE144239` cSCC Visium spots** (`E05 × E24` $\rho = 0.394$, `E06 × E11` $\rho = 0.285$, `E19 × E17` $\rho = 0.513$, `E08 × E10` $\rho = 0.413$; all $p < 10^{-30}$). AD Visium (`GSE197023`, 240 MB) is logged as `bot_MISS[PUBLIC_FILE_UNAVAILABLE]`.
- **`109EvL` (Epidermal vs. Dermal Compartment Polarity, `LIVE_COMPLETED`):** In `GSE120721` LCM AD skin, epidermis and dermis correlate moderately ($\rho = 0.436, p = 0.0333$), classifying 10 modules as `DEPTH_ROBUST`, 3 `EPIDERMAL_DOMINANT`, 3 `DERMAL_DOMINANT`, 1 `INCONCLUSIVE`, and **7 `POLARITY_INVERSION`** (`E01`, `E02`, `E03`, `E04`, `E14`, `E16`, `E17`).

### Section IV — Neuroimmune Signalling, Metabolic CGR & Bioenergetics (`109EvM`–`109EvP`)

- **`109EvM` (Glutamatergic & Glutamine-Metabolism Signatures, `LIVE_COMPLETED`):** Human skin expresses metabolic CGR machinery (`SLC1A1`, `GLUL`, `GLS`, `GAD1`) at **median $\log_2(\text{CPM}+1) = 5.81$** versus **0.60** for neuronal receptors (`GRIA1`, `GRIN1`, `GRM5`). `E22` increases in AD ($g = 0.56$) and cSCC ($g = 1.50$), with `enter_core.leave_one_gene_out_jackknife` confirming sign stability (`SLC1A5` top driver, `logo_sign_stable = True`).
- **`109EvN` (Ca2+ Handling–OXPHOS Coordination, `LIVE_COMPLETED`):** Proliferation-adjusted partial correlation between `E19` and `E17` spans **$-0.65$ to $+0.14$** across healthy, AD, psoriasis, AK, and cSCC states; `enter_core.gavish_donoho_effective_rank` yields an effective rank of **7** across the 24-module `GSE121212` matrix.
- **`109EvO` (NAD, Redox & Mitochondrial Maintenance Atlas, `LIVE_COMPLETED`):** `E17` (OXPHOS) in cSCC passes leave-one-gene-out stability (`logo_sign_preserved = True`), while `E20` (NAD+/Redox) rises in both AD ($g = 0.29$) and cSCC ($g = 0.41$).
- **`109EvP` (Neuroimmune, Pruritus & Sensory-Signalling Specificity, `LIVE_COMPLETED`):** Live GTEx v8 confirms cutaneous expression of `TRPV1` (9.22 TPM) and `GPR17` (3.73 TPM vs. Brain 13.15 TPM); in `GSE121212` skin, `OSMR` (5.85), `TRPV1` (1.96), `SEMA3A` (1.86), `BDNF` (1.86), and `IL31RA` (1.61) lead `E23` ($\text{AD } g = 0.52$, $\text{cSCC } g = 0.60$).

### Section V — Human Genetics, GTEx v8 QTLs, Orthology & Proteomics (`109EvQ`–`109EvT`)

- **`109EvQ` (Shared Germline Architecture of Atopy & Skin Cancer, `PARTIAL_LIVE_WITH_BOT_MISS`):** Live EBI GWAS Catalog API v2 queries across 8 traits (`Atopic_Dermatitis`, `Asthma`, `Psoriasis`, `cSCC`, `BCC`, `Melanoma`, `Colorectal_Cancer`, `Lung_Cancer`) identify shared mapped genes in **8 / 15 allergy × cancer pairs**. Genome-wide LDSC summary statistics are staged for Colab Stage 2 (`bot_MISS[GWAS_PARTIAL_COVERAGE]`).
- **`109EvR` (Tissue-Specific Expression & Splicing QTL Atlas, `LIVE_COMPLETED`):** Live GTEx Portal API v2 across **60 gene–tissue pairs** resolves **24 `NO_CIS_QTL`**, **23 `EXPRESSION_ONLY`**, **9 `BOTH_EQTL_AND_SQTL`**, and **4 `SPLICING_ONLY`** regulatory architectures.
- **`109EvS` (Evolutionary Conservation of Epithelial Resilience, `LIVE_COMPLETED`):** Live Ensembl Compara queries across 16 barrier/repair/resilience genes × 7 mammals confirm **91.1% mean orthology coverage** across mammalian lineages.
- **`109EvT` (Transcript–Protein Concordance, `PARTIAL_LIVE_WITH_BOT_MISS`):** Live Human Protein Atlas JSON verification confirms **24 / 24** epithelial/maintenance genes have direct protein-level evidence (`Evidence at protein level`); absent donor-matched AD/cSCC MS proteomics is logged as `bot_MISS[NO_MATCHED_PROTEOMICS]`.

### Section VI — Clinical Reversibility, Checkpoint Toxicity, Falsification & Integration (`109EvU`–`109EvX`)

- **`109EvU` (Reversibility in Randomized AD Trials, `LIVE_COMPLETED`):** Baseline-adjusted paired Difference-in-Differences on live `GSE130588` (Dupilumab vs. Placebo, Week 16, $n = 208$) significantly reverses **`E05`** (FDR < 0.05); split-body DiD on `GSE133477` (Crisaborole vs. Vehicle, Day 15, $n = 242$) significantly reverses **`E05`** and **`E06`** (FDR < 0.05).
- **`109EvV` (Pretreatment Immune State & Checkpoint Toxicity, `LIVE_COMPLETED`):** On reconstructed `GSE186143` clinical bulk cohorts 1+2 ($n = 53$: 17 severe vs. 36 mild irAE), pretreatment PBMC modules reach nominal significance (min $p = 0.0061$), benchmarked against `GSE78220` melanoma anti-PD-1 tumors ($n = 28$: 15 responders vs. 13 non-responders).
- **`109EvW` (Cross-Platform Generalization & Falsification Benchmark, `LIVE_COMPLETED`):** Cross-platform 24-module correlations replicate strongly across both AD (RNA-seq `GSE121212` vs. Affymetrix `GSE32924`: $\rho = 0.529, p = 0.00791$) and cSCC (Illumina `GSE32628` vs. Affymetrix `GSE2503`: $\rho = 0.427, p = 0.0375$). `enter_core.relative_sign_cancellation_audit` reveals **0.00 sign cancellation for `E06`** (uniform inflammatory activation) vs. **0.907 sign cancellation for `E01`** (severe context/stage reversal). Final falsification classification across the 22 empirical studies (`109EvA`–`109EvV`): **11 `EXTERNALLY_REPLICATED`**, **6 `INTERNAL_SUPPORT_ONLY`**, **2 `COMPOSITION_SENSITIVE`**, **1 `PROLIFERATION_SENSITIVE`**, **1 `UNDERPOWERED`**, and **1 `NOT_ASSAYED`**.
- **`109EvX` (Integrated Atlas & Governance Seal, `LIVE_COMPLETED`):** Seals all 24 studies, 24 conjectures, 20 passing ledgers, 7 typed `bot_MISS` witnesses, 6 publication figures, interactive HTML dashboard, dual-mode `pytest` pass, and 58-file SHA-256 manifest.

---

## Complete 24-Conjecture Audit Register (`109E-H01`–`109E-H24`)

| ID | Study | Conjecture Summary | Verdict | Primary Live Statistic |
| :--- | :--- | :--- | :--- | :--- |
| `109E-H01` | `109EvA` | AD and AK/cSCC share directional epithelial module shifts | `CONTEXT_DEPENDENT` | $\rho(\text{AD}_{121212},\text{AK}_{32628})=0.293$ ($p=0.165$); $\rho(\text{AD},\text{cSCC})=0.597$ ($p=0.00205$) |
| `109E-H02` | `109EvB` | AD aligns more closely with cSCC than psoriasis | `REFUTED_GENERIC_INFLAMMATION_DOMINANT` | $\rho(\text{AD},\text{cSCC})=0.597$ vs. $\rho(\text{PSO},\text{cSCC})=0.370$; Steiger $z=1.36, p=0.174$ |
| `109E-H03` | `109EvC` | Barrier/antiprotease modules activate strongly in AD epidermis | `SUPPORTED` | LCM Epidermis `E01` $g=0.89$, `E02` $g=3.25$, `E03` $g=4.69$ |
| `109E-H04` | `109EvD` | Bulk DNA-repair shifts attenuate after proliferation adjustment | `SUPPORTED` | Median `E12` attenuation = `62.6%` (`6/6` TOST-equivalent within $\pm 0.5$ SD) |
| `109E-H05` | `109EvE` | Inflammatory skin and cSCC share CpG methylation shifts | `INCONCLUSIVE` | 21 shared CpGs; PSO vs. cSCC $\rho=0.243$ ($p=0.289$); AD skin `bot_MISS` |
| `109E-H06` | `109EvF` | Carcinogenesis and ageing expand methylation variance (SD) | `SUPPORTED` | cSCC SD-expanded = `86.0%` (median ratio `2.07`); Ageing 2007/1997 = `69.9%` |
| `109E-H07` | `109EvG` | NB-UVB partitions inflammatory CpGs into reversible vs. persistent | `SUPPORTED_PSORIASIS_SINGLE_ARM` | `GSE63315`: 1,593 pre-UV FDR<0.05 CpGs → `309` reversed, `877` persistent |
| `109E-H08` | `109EvH` | Matched AK/cSCC ATAC-seq and 850K methylation align | `STAGED_FOR_COLAB_STAGE2` | `GSE277274` ($n=13$) × `GSE277273` provenance verified; 2.7 GB ATAC `bot_MISS` |
| `109E-H09` | `109EvI` | Keratinocyte-enriched AD and AK states converge | `CONTEXT_DEPENDENT` | AD LCM (`GSE120721`) vs. AK PanCK+ (`GSE221000`): $\rho=0.046$ ($p=0.831$) |
| `109E-H10` | `109EvJ` | Three tissue compartments explain substantial bulk variance | `SUPPORTED` | Mean 3-compartment $R^2 = 42.7\%$ across 5 cohorts (`E10` ECM = `67.1%`) |
| `109E-H11` | `109EvK` | Spatial module coupling persists after layer restriction | `SUPPORTED` | `GSE221000` layer perm `E06×E11` $r=0.385$ ($p=0.002$); `GSE144239` 8,885 spots |
| `109E-H12` | `109EvL` | Epidermis and dermis exhibit compartment sign inversion | `SUPPORTED` | `GSE120721` $\rho=0.436$; 7 inverted (`E01`, `E02`, `E03`, `E04`, `E14`, `E16`, `E17`) |
| `109E-H13` | `109EvM` | Skin expresses metabolic CGR far above neuronal receptors | `SUPPORTED` | Median $\log_2(\text{CPM}+1)$: Metabolic CGR = `5.81` vs. Neuronal = `0.60` |
| `109E-H14` | `109EvN` | Adjusted `E19`–`E17` coupling varies across disease states | `SUPPORTED` | Adjusted partial $\rho$ spans `-0.65` to `+0.14`; Gavish–Donoho rank = `7` |
| `109E-H15` | `109EvO` | Mitochondrial/NAD shifts are polygenic and sign-stable | `SUPPORTED` | `E17` cSCC LOGO sign preserved = `True`; `E20` NAD AD $g=0.29$, cSCC $g=0.41$ |
| `109E-H16` | `109EvP` | Pruritus/sensory receptors show tissue-specific skin expression | `SUPPORTED` | GTEx Skin TPM: `TRPV1 = 9.22`, `GPR17 = 3.73` (vs. Brain `13.15`) |
| `109E-H17` | `109EvQ` | Allergy and cancer share germline GWAS-mapped genes | `SUPPORTED` | `8 / 15` allergy × cancer pairs share live GWAS Catalog v2 mapped genes |
| `109E-H18` | `109EvR` | Cis-sQTLs contribute distinct regulation beyond cis-eQTLs | `SUPPORTED` | GTEx v8 (60 pairs): `24 NO_CIS_QTL`, `23 EXPR_ONLY`, `9 BOTH`, `4 SPLICING_ONLY` |
| `109E-H19` | `109EvS` | Epithelial barrier/maintenance genes are conserved in mammals | `SUPPORTED` | Live Ensembl Compara mean coverage = `91.1%` (16 genes × 7 mammals) |
| `109E-H20` | `109EvT` | Epithelial maintenance transcripts have protein-level validation | `PARTIAL_HPA_VERIFIED_MATCHED_MS_BOT_MISS` | HPA protein-level confirmed `24 / 24`; matched MS proteomics `bot_MISS` |
| `109E-H21` | `109EvU` | Targeted AD therapy reverses shared inflammatory modules | `SUPPORTED` | Dupilumab W16 FDR<0.05: `E05`; Crisaborole D15 FDR<0.05: `E05`, `E06` |
| `109E-H22` | `109EvV` | Pretreatment PBMC immune state associates with severe irAE | `SUPPORTED` | `GSE186143` Bulk1+2 ($n=53$: 17 severe vs. 36 mild): min $p = 0.0061$ |
| `109E-H23` | `109EvW` | Core transcriptomic signatures replicate cross-platform | `SUPPORTED` | AD $\rho=0.529$ ($p=0.00791$); cSCC $\rho=0.427$ ($p=0.0375$); `11 EXTERNALLY_REPLICATED` |
| `109E-H24` | `109EvX` | Full 24-study suite satisfies ENTER-SIS 4.4 audit governance | `SUPPORTED` | `24/24` studies, `20/20` ledgers PASS, `7` `bot_MISS`, `0` synthetic observations |

---

## Typed `bot_MISS` Witness Registry (Zero Missing-as-Zero Imputation)

| Study | Typed Witness Code | Reason | Stage-2 Colab Expansion Target | Imputed as Zero |
| :--- | :--- | :--- | :--- | :---: |
| `109EvE` | `bot_MISS[NO_AD_EPIDERMAL_METHYLATION]` | `GSE73894`/`GSE63315` are psoriasis skin; `GSE152084` is AD blood; no public AD epidermal 450K/850K matrix deposited | Future public AD epidermal 850K/EPIC cohort | `False` |
| `109EvG` | `bot_MISS[NO_LONGITUDINAL_CONTROL]` | `GSE63315`/`GSE53431` are single-arm NB-UVB cohorts without untreated longitudinal psoriasis controls | Randomized longitudinal phototherapy cohort with untreated control arm | `False` |
| `109EvH` | `bot_MISS[NO_DONOR_LEVEL_ATAC]` | `GSE277274_RAW.tar` (2.7 GB) exceeds Profile-1 VM disk budget; donor matching verified | `GSE277274_RAW.tar` (2.7 GB) in Google Colab High-RAM | `False` |
| `109EvI` | `bot_MISS[PUBLIC_FILE_UNAVAILABLE]` | Raw scRNA-seq tarballs (`GSE200334` 561 MB, `GSE147424` 305 MB) staged for Colab Stage 2; live LCM/GeoMx executed | `GSE200334_RAW.tar` & `GSE147424_RAW.tar` pseudobulk in Colab | `False` |
| `109EvK` | `bot_MISS[PUBLIC_FILE_UNAVAILABLE]` | `GSE197023_RAW.tar` (240 MB) AD Visium staged for Colab Stage 2; live `GSE221000` & `GSE144239` executed | `GSE197023_RAW.tar` (240 MB) AD Visium in Colab | `False` |
| `109EvQ` | `bot_MISS[GWAS_PARTIAL_COVERAGE]` | Live EBI GWAS Catalog v2 top-150 association overlap executed; genome-wide LDSC requires multi-GB sumstats | Full GWAS Catalog FTP summary statistics + `enter_ldsc` in Colab | `False` |
| `109EvT` | `bot_MISS[NO_MATCHED_PROTEOMICS]` | HPA protein-level evidence verified for 24/24 genes; donor-matched AD/cSCC MS proteomics absent from GEO | Matched primary AD/AK/cSCC mass-spectrometry proteomics (PRIDE) | `False` |

---

## Verification, Reproducibility & Artifact Inventory

- **Dual-Mode `pytest` Verification:** `6/6 PASSED` under `python3 -m pytest -v` (0.34 s) and `6/6 PASSED` under `python3 -O -m pytest -v` (1.19 s), verifying strict RFC 8259 JSON (`allow_nan=False`), all 24 study JSONs, 24 conjectures, 20 passing ledgers, 7 typed `bot_MISS` witnesses, 6 publication figures, interactive HTML dashboard, and live `enter-genomics` outputs.
- **Included Deliverables:**
  1. `Programme_109E_Results_v1.0.zip` — Complete zipped results archive containing all 24 study JSONs (`study_results/109EvA.json`–`109EvX.json`), 18 CSV data tables (`tables/`), 6 publication figures (`figures/Fig1`–`Fig6`), interactive HTML dashboard (`109E_Interactive_Dashboard.html`), 24-conjecture & 20-ledger audit CSVs (`ledgers/`), `bot_MISS` registry (`bot_miss/`), dual-mode `pytest` suite and logs (`tests/`, `provenance/`), locked `ENTER-EPIRES-24 v1.0` JSON (`panel/`), pipeline script (`scripts/`), `SHA256_MANIFEST_109E.json`, `Programme_109E_24Studies.ipynb`, and `Programme_109E_Master_Summary.md`.
  2. `Programme_109E_24Studies.ipynb` — Portable Google Colab + Google Drive notebook with `/content/drive/MyDrive/EC2026_Cache/109E` caching, `cheungngo/enter-genomics` installation, full 24-study execution, Stage-2 multi-GB Colab hooks, dual-mode `pytest`, and export to `/content/drive/MyDrive/EC2026_Results/109E`.
  3. `Programme_109E_Master_Summary.md` — This comprehensive master synthesis report.
