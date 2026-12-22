# Programme 084C (`084CvA`–`084CvT`) — Master Empirical Summary

**Programme:** 084C (Breast Cancer, Ageing, Cellular Maintenance & Neuropsychiatric Genomics)  
**Version:** `2.0.0` | **Governance:** `ENTER-SIS-4.4` | **Core Stack:** `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_twas 3.1.0`, `enter_ldsc 3.0.0`, `enter_magma 3.0.0`, `enter_cell 0.1.0`, `enter_spatial 0.1.0`, `enter_mr 1.0.0`, `cgr_enter 8.1.0`)  
**Epistemic Contract:** `PUBLIC_DATA_ONLY = True`, `BAR_INCREMENT = 0`, `RANDOM_SEED = 8403`, `BH_FDR_ALPHA = 0.05`, `N_PERMUTATIONS = 10,000`, `CV_OUTER_FOLDS = 5`, typed `bot_MISS[...]` witnesses (`!= 0.0`, `!= None`), zero synthetic biological data  
**Verification:** `10/10 PASS` in both `python3 -m pytest` and `python3 -O -m pytest`; 38 artifacts cryptographically verified in `SHA256_MANIFEST.json`

---

## Executive Synthesis: Germline Inflation Refuted, Somatic Maintenance Architecture Validated

Programme 084C upgrades legacy Study 084 (`084A` breast cancer subtype TWAS and `084B` MDD–breast cancer overlap) into a 20-study (`084CvA`–`084CvT`), 100% open-access multi-omic genomics suite anchored on a fixed 24-module biological backbone (`M01`–`M24`). Live execution across S-PrediXcan TWAS summaries, EBI GWAS Catalog v2, GTEx v8 Portal API, TCGA-BRCA ($n=1,082$ RNA-seq; $n=1,065$ DNA methylation), METABRIC ($n=1,980$), CPTAC-BRCA ($n=122$ matched mRNA, proteome, phosphoproteome, and acetylome), DepMap 24Q4 ($n=50$ paired breast CRISPR/expression lines), Wu et al. 2021 Visium spatial transcriptomics ($n=6$ primary tumors, 15,611 spots), GEO `GSE25066` ($n=488$ neoadjuvant pCR-labeled tumors), OpenFDA FAERS (11 drugs element-wise True-PS), and ClinicalTrials.gov v2 (270 trials) establishes four core conclusions:

1. **Legacy 084A NAD+ Pathway Enrichment Was a Tissue-Covariance & Single-Gene (`SIRT5`) Artifact (`084CvA`):** Accounting for cross-tissue correlation (mean $r = 0.613$ in Overall BC; $r = 0.540$ in TNBC) shrinks `SIRT5` from naive Stouffer $Z = +11.096$ to covariance-adjusted $Z_c = +5.973$ (TNBC $Z_c = +1.237$). Under leave-one-gene-out (`LOO-SIRT5`) ablation, combined NAD+ (`M01`–`M03`) collapses from $Z_c = +1.550$ ($P_{\text{perm}} = 0.2748$) to $Z_c = +0.252$ ($P_{\text{perm}} = 0.8557$), with 0/24 modules surviving global BH-FDR $< 0.05$ in germline TWAS.
2. **MDD and Breast Cancer Transcriptomic Geometries Are Formally Equivalent to Null (`084CvC`):** Replacing legacy 084B's invalid `Paired_Wilcoxon_p > 0.05` rule with Spearman/Pearson geometry, sign-concordance permutations, and formal TOST equivalence confirms negligible global overlap across all 6 trait pairs (`MDD_All_Brain3` vs `BC_Overall_5Tis`: $\rho = +0.0364$, $P = 3.20 \times 10^{-5}$; vs `BC_TNBC_5Tis`: $\rho = -0.0159$, $P = 0.0616$; `MDD_EO_BA9` & `MDD_LO_BA9`: all $|\rho| \le 0.0116$, all $P > 0.26$), with 6/6 pairs formally equivalent within $\Delta = \pm 0.25$ Z-units ($P_{\text{TOST}} < 10^{-32}$).
3. **Somatic Cellular-Maintenance Architecture Replicates with 100% Subtype Concordance (`084CvF`, `084CvG`, `084CvH`, `084CvO`, `084CvQ`):** Across $N = 3,062$ primary tumors (TCGA-BRCA + METABRIC), **24/24 modules (100%)** replicate directionally for Basal vs LumA contrast and **19/24** replicate directionally for 5-year OS. In CPTAC-BRCA, `SIRT5` mRNA–protein coupling is modest ($\rho = +0.399$) and 149/240 mitochondrial lysine-acetylation sites correlate inversely with `SIRT5` protein, whereas CCT/TRiC chaperonin (`M20`) subunits show tight protein co-expression (mean $\rho = +0.876$) and **100% CRISPR essentiality** (`Chronos < -0.5` in 50/50 DepMap 24Q4 breast lines for `CCT3`, `CCT4`, `TCP1`, `CCT8`, `CCT6A`, `CCT2`, `CCT7`).
4. **Cellular-Maintenance Modules Drive External Subtype & Clinical Generalization (`084CvI`, `084CvT`):** In zero-leakage external validation (trained on TCGA-BRCA, evaluated on METABRIC), adding Maintenance modules (`M10`–`M24`) lifts Basal vs Luminal external AUROC from `0.695` (Age) and `0.807` (Metabolic `M01`–`M09`) to **`0.982`** (`0.983` for Full 24-Module + Age, Brier `0.0254`), and improves 5-year OS external AUROC from `0.539` (Age) to **`0.608`** (Maintenance `M10`–`M24`, Brier `0.175`). In `GSE25066` ($n=488$), nested 5-fold CV predicts neoadjuvant pCR with OOF AUROC = **`0.741`** overall (`0.687` ER+, `0.698` ER−).

---

## Programme-Wide 20-Study Evidence Ledger (`084CvA`–`084CvT`)

| Study | Title | Status | Grade | Primary Live Empirical Finding |
| :--- | :--- | :--- | :---: | :--- |
| **084CvA** | Covariance-Corrected Subtype TWAS, LOO-SIRT5 & Ancestry Audit | `COMPLETED` | B+ | `SIRT5` shrinks $Z = +11.096 \to Z_c = +5.973$; LOO-SIRT5 collapses NAD+ $Z_c: +1.550 \to +0.252$; `GCST90018579` = pure BBJ EAS, `GCST90018799` = multi-ancestry meta |
| **084CvB** | Fine-Mapping, Cis-eQTL Cross-Tissue Audit & `QTS000015` Pinning | `COMPLETED_WITH_TYPED_MISSINGNESS` | B | Pinned to `gtex_v8` (GENCODE v26, GRCh38/hg38); 359 sig eQTLs audited across 5 tissues; 3 loci show cross-tissue sign flips; `bot_MISS[NO_SPLICE_JUNCTION_DATA]` |
| **084CvC** | MDD × Breast Cancer Geometry, EO/LO & Formal TOST Equivalence | `COMPLETED` | A- | `MDD_All` vs `BC_Overall` $\rho = +0.0364$ ($P=3.20\times10^{-5}$); vs `TNBC` $\rho = -0.0159$; 6/6 pairs formally equivalent within $\pm 0.25$ Z ($P_{\text{TOST}} < 10^{-32}$) |
| **084CvD** | Normal → BRCA1 → Tumor Single-Cell Atlas Audit | `COMPLETED_WITH_TYPED_MISSINGNESS` | B- | Live GEO metadata verified for `GSE235326` (167), `GSE161529` (69), `GSE176078` (26); cross-sectional ceiling; `bot_MISS[PUBLIC_DOWNLOAD_NOT_AVAILABLE]` |
| **084CvE** | Wu 2021 Visium Spatial Niche Decoupling (6 Primary Tumors) | `COMPLETED` | B+ | 6/6 tumors (15,611 spots) show positive NAD+/Senescence vs BCL-2/OXPHOS/Hypoxia coupling (mean $\rho = +0.184$, donor $P = 0.0017$, all $P_{\text{toroid}} = 0.005$) |
| **084CvF** | Multi-Cohort PAM50 & 5-Yr OS PM-HKSJ Meta-Analysis | `COMPLETED` | A | TCGA ($n=1,082$) + METABRIC ($n=1,980$, $N=3,062$): **24/24** subtype-concordant modules; **19/24** OS-concordant modules |
| **084CvG** | CPTAC-BRCA Proteogenomic, Phospho & Mito Acetylome Audit | `COMPLETED_WITH_MECHANISTIC_CEILING` | A- | $n=122$ tumors: `SIRT5` mRNA–protein $\rho = +0.399$, Basal vs LumA $d = -0.108$; 149/240 mito acetyl sites inverse; `bot_MISS[NO_DIRECT_METABOLITE_MEASUREMENT]` |
| **084CvH** | DepMap 24Q4 Breast Cancer CRISPR Functional Dependency | `COMPLETED` | A | $n=50$ paired lines: 15 essential genes (`Chronos < -0.5`); CCT/TRiC 7 subunits 100% essential; `ATP2A2` ($-1.50$) preferentially essential in `ESR1`-low TNBC ($P=0.0139$) |
| **084CvI** | Neoadjuvant pCR Nested 5-Fold CV (`GSE25066`) & CDK4/6i Audit | `COMPLETED` | A- | `GSE25066` ($n=488$, 99 pCR): OOF AUROC = `0.741` all (`0.687` ER+, `0.698` ER−); `GSE296805` reassigned to `084CvP` via `bot_MISS[NONIDENTIFIABLE_CONFOUNDED_DESIGN]` |
| **084CvJ** | Frozen OpenFDA FAERS True-PS & ClinicalTrials.gov v2 Audit | `COMPLETED` | A | 11 drugs audited element-wise: `TALAZOPARIB` cytopenia $\text{ROR}=5.99$ ($q=3.35\times10^{-12}$); `BUPROPION` neuropsych $\text{ROR}=3.35$ ($q=0.042$); 270 active/completed trials |
| **084CvK** | BRCA1–BARD1 Coordination, DNA Repair & Replication (`M15`–`M18`) | `COMPLETED` | A | CPTAC BRCA1–BARD1 protein $\rho = +0.177$ ($P = 0.0914$); `M17` Replication Fidelity strongest positive Basal driver ($d = +2.559$, 5-yr OS OR $= 1.830$) |
| **084CvL** | NAD+ Balance, OXPHOS-Adjusted Maintenance & `GSE113957` | `COMPLETED` | A | OXPHOS adjustment collapses TCGA NAD+ Basal vs LumA $d: +0.266 \to +0.052$; `GSE113957` ($n=143$, 97 age-parsed donors) audited |
| **084CvM** | Calcium Handling & ER Homeostasis (`M21`) | `COMPLETED` | A- | Pooled `M21` Basal vs LumA $d = +0.447$ ($I^2 = 0\%$); CPTAC `ATP2A2` mRNA–protein $\rho = +0.276$ |
| **084CvN** | Polyamine/Hypusination (`M13`), Autophagy (`M14`) & Senescence | `COMPLETED` | A | `M13` Basal vs LumA $d = +1.662$ (TCGA) / $+2.197$ (METABRIC); Senescence–Quiescence contrast near zero ($d = -0.037 / -0.039$) |
| **084CvO** | Chaperonin CCT/TRiC Coordination & Proteostasis (`M20`) | `COMPLETED` | A | 8 CCT/TRiC subunits show CPTAC protein co-expression mean $\rho = +0.876$; pooled `M20` Basal vs LumA $d = +1.439$ |
| **084CvP** | Immune Ageing, Checkpoints (`M22`), SASP (`M11`) & `GSE296805` | `COMPLETED` | A- | Strong `M22`–`M11` coupling ($\rho = +0.653$ TCGA, $+0.513$ METABRIC); age-related immune decline (TCGA $P=0.0126$, METABRIC $P=7.65\times10^{-11}$); 50 `GSE296805` samples audited |
| **084CvQ** | TCGA-BRCA DNA Methylation & PAM50 Confounding Audit | `COMPLETED` | A | Live TCGA-BRCA methylation ($n=1,065$ tumors, 221 anchor genes): 80 Basal-DM genes (FDR $< 0.05$) & 20 PAM50-adjusted age-DM genes (FDR $< 0.05$) |
| **084CvR** | Subtelomeric Dysregulation, TPE-OLD & Telomeres (`M19`) | `COMPLETED` | A- | Pooled `M19` Basal vs LumA $d = +0.645$ ($I^2 = 0\%$); `M19`–`M17` replication coupling $\rho = +0.395$; `hg38.chrom.sizes` 23 chromosomes audited |
| **084CvS** | CGR-Inspired Cross-Disorder Metabolic & Neuroendocrine (`M24`) | `COMPLETED` | A | `M24` shows 19/23 concordant module couplings across TCGA & METABRIC (strongest negative `M20`, strongest positive `M12`) |
| **084CvT** | Integrated 24-Module Atlas & Zero-Leakage External Benchmark | `COMPLETED` | A | TCGA → METABRIC external AUROC: Basal vs Luminal = **`0.983`** (Brier `0.0254`); 5-yr OS = **`0.608`** (Maintenance `M10`–`M24`, Brier `0.175`) |

---

## Audit of Section 2 Methodological Corrections Enforced

Every methodological guard mandated in the Programme 084C specification was implemented programmatically and verified by automated tests:

1. **FinnGen R12 Access Gating (`084CvA`):** Excluded from mandatory open-access runtime inputs and recorded as `bot_MISS[PUBLIC_DOWNLOAD_NOT_AVAILABLE]`.
2. **GWAS Catalog v2 Ancestry Separation (`084CvA`):** Verified via EBI GWAS Catalog REST v2 that `GCST90018579` is pure Biobank Japan EAS (6,325 cases / 73,225 controls, Overall BC only), whereas `GCST90018799` is a cross-population meta-analysis (`BBJ + UKB + FinnGen`, 79,550 EAS + 257,730 EUR) and must never be treated as pure EAS replication. EAS TNBC-matched replication is recorded as `bot_MISS[SUBTYPE_NOT_AVAILABLE]`.
3. **Single-Cell Accession Correction (`084CvD`):** Corrected Kumar 2023 Human Breast Cell Atlas accession from `GSE195665` to `GSE235326` (167 live samples verified via NCBI GEO) alongside `GSE161529` (69) and `GSE176078` (26), with cross-sectional cellular-state inference ceiling.
4. **CDK4/6i vs Immune Reassignment (`084CvI` → `084CvP`):** Reassigned `GSE296805` (50 samples; PD-1 + radiation immune remodeling) from `084CvI` to `084CvP` with `bot_MISS[NONIDENTIFIABLE_CONFOUNDED_DESIGN]`, while verifying `GSE150997` (33 samples) metadata for palbociclib resistance and executing leakage-free pCR validation on `GSE25066` ($n=488$).
5. **GTEx v8 Release Pinning (`084CvB`):** Pinned `QTS000015` eQTL auditing strictly to `gtex_v8` (GENCODE v26, GRCh38/hg38), preventing v8/v10 coordinate mixing.
6. **Tissue-Covariance & LOO-SIRT5 Ablation (`084CvA`):** Replaced unweighted Stouffer Z with empirical inter-tissue covariance-adjusted $Z_c$ and 10,000-draw competitive permutations, demonstrating single-gene `SIRT5` collapse under ablation.
7. **Formal TOST Equivalence (`084CvC`):** Replaced legacy `Paired_Wilcoxon_p > 0.05` null-acceptance with formal `tost_equivalence_test` ($\Delta = \pm 0.25$ Z-units) plus rank-correlation and sign-concordance permutations.
8. **Spatial Donor-Level Ceiling (`084CvE`):** Enforced 2D toroidal-shift null ($P_{\text{toroid}} = 0.005$) and Huber IRLS on all 6 Wu 2021 Visium tumors, while tagging population-level subtype inference with `bot_MISS[INSUFFICIENT_INDEPENDENT_DONORS]`.
9. **Acetylation vs Desuccinylation Ceiling (`084CvG`):** Explicitly capped CPTAC-BRCA lysine-acetylation correlations as an indirect molecular proxy via `bot_MISS[NO_DIRECT_METABOLITE_MEASUREMENT]`.
10. **Conditional Dependency Ceiling (`084CvH`):** Framed DepMap 24Q4 CRISPR `ESR1`-low vs `ESR1`-high differences (e.g., `ATP2A2` $P=0.0139$) strictly as hypothesis-generating conditional dependencies rather than proof of synthetic lethality.
11. **Zero-Leakage External Validation (`084CvI`, `084CvT`):** Enforced strict nested 5-fold CV within `GSE25066` and TCGA-BRCA, with locked scalers and models evaluated out-of-cohort on METABRIC.
12. **Element-Wise True-PS OpenFDA FAERS Audit (`084CvJ`):** Verified Primary Suspect (`drugcharacterization == "1"`) element-wise per drug entry across 11 oncology and neuropsychiatric agents with BH-FDR control and frozen UTC timestamp (`2026-12-21T14:40:21Z`).

---

## Detailed Quantitative Results by Programme Part

### Part I — Germline Genetics, Cis-eQTL Pinning & Cross-Trait Geometry (`084CvA`–`084CvC`)

#### `084CvA` Anchor Gene Shrinkage & LOO-SIRT5 Ablation
Across 5 GTEx v8 tissues (`Breast_Mammary_Tissue`, `Spleen`, `Adipose_Visceral_Omentum`, `Uterus`, `Whole_Blood`), empirical cross-tissue TWAS Z-score correlation averaged $r = 0.613$ in Overall BC ($n=16,729$ genes) and $r = 0.540$ in TNBC ($n=17,954$ genes).

| Anchor Gene | Overall BC $Z_{\text{naive}}$ | Overall BC $Z_c$ | Breast Tissue $Z$ | TNBC $Z_{\text{naive}}$ | TNBC $Z_c$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `SIRT5` | $+11.096$ | $+5.973$ | $+6.032$ | $+2.199$ | $+1.237$ |
| `GLS` | $+5.800$ | $+3.462$ | $+3.040$ | $-2.757$ | $-1.709$ |
| `SIRT6` | $+4.583$ | $+2.467$ | $+2.026$ | $-1.554$ | $-0.874$ |
| `TP53` | $-2.204$ | $-1.186$ | $-2.060$ | $-5.362$ | $-3.016$ |
| `MAP1A` | $-6.224$ | $-3.350$ | $-3.117$ | $+8.205$ | $+4.616$ |
| `AMT` | $-4.240$ | $-2.282$ | $-1.895$ | $+7.105$ | $+3.997$ |

Combined NAD+ (`M01`–`M03`, 21 genes) yielded $Z_c = +1.550$ ($P_{\text{perm}} = 0.2748$) with `SIRT5` included and collapsed to $Z_c = +0.252$ ($P_{\text{perm}} = 0.8557$) upon removing `SIRT5` (20 genes).

#### `084CvC` MDD × Breast Cancer Cross-Trait Geometry & TOST Equivalence

| Trait Pair | Common Genes | Spearman $\rho$ | Spearman $P$ | Sign Concordance | TOST $P$ ($\Delta = \pm 0.25$) | Equivalent? |
| :--- | ---: | ---: | ---: | ---: | ---: | :---: |
| `MDD_All_Brain3` vs `BC_Overall_5Tis` | 13,071 | $+0.0364$ | $3.20 \times 10^{-5}$ | $50.46\%$ | $8.12 \times 10^{-40}$ | Yes |
| `MDD_All_Brain3` vs `BC_TNBC_5Tis` | 13,760 | $-0.0159$ | $0.0616$ | $48.58\%$ | $2.44 \times 10^{-43}$ | Yes |
| `MDD_EO_BA9` vs `BC_Overall_5Tis` | 9,095 | $-0.0044$ | $0.6774$ | $49.60\%$ | $3.53 \times 10^{-37}$ | Yes |
| `MDD_EO_BA9` vs `BC_TNBC_5Tis` | 9,567 | $-0.0062$ | $0.5464$ | $49.92\%$ | $2.40 \times 10^{-37}$ | Yes |
| `MDD_LO_BA9` vs `BC_Overall_5Tis` | 9,082 | $-0.0116$ | $0.2683$ | $49.57\%$ | $8.59 \times 10^{-33}$ | Yes |
| `MDD_LO_BA9` vs `BC_TNBC_5Tis` | 9,554 | $-0.0031$ | $0.7597$ | $50.02\%$ | $3.12 \times 10^{-33}$ | Yes |

---

### Part II — Spatial, Multi-Cohort Bulk, Proteogenomic, CRISPR, Clinical & FAERS Audits (`084CvD`–`084CvJ`)

#### `084CvE` Wu 2021 Visium Spatial Niche Coupling (Zenodo `4739739`, 15,611 Spots)

| Tumor ID | Subtype | Spots | Spearman $\rho$ (NAD+/Sen vs BCL-2/OXPHOS/Hyp) | Huber IRLS Slope | 2D Toroidal $P$ |
| :--- | :--- | ---: | ---: | ---: | ---: |
| `1142243F` | TNBC | 4,784 | $+0.130$ | $+0.149$ | $0.0050$ |
| `1160920F` | TNBC | 4,895 | $+0.099$ | $+0.116$ | $0.0050$ |
| `CID4290` | ER+ | 2,432 | $+0.216$ | $+0.240$ | $0.0050$ |
| `CID4465` | TNBC | 1,211 | $+0.210$ | $+0.270$ | $0.0050$ |
| `CID44971` | TNBC | 1,162 | $+0.302$ | $+0.401$ | $0.0050$ |
| `CID4535` | ER+ | 1,127 | $+0.146$ | $+0.179$ | $0.0050$ |

Donor-level one-sample $t$-test across all 6 independent primary tumors: mean $\rho = +0.184$, $P = 0.0017$ (exploratory donor ceiling $n=6$).

#### `084CvF` Top Pooled Basal vs LumA & 5-Year OS Modules (TCGA $n=1,082$ + METABRIC $n=1,980$, $N=3,062$)

| Module | Name | TCGA $d$ | METABRIC $d$ | Pooled PM-HKSJ $d$ | Pooled 5-Yr OS OR | Subtype Concordant | OS Concordant |
| :--- | :--- | ---: | ---: | ---: | ---: | :---: | :---: |
| `M24` | Neuroendocrine & CGR-linked signalling | $-4.218$ | $-3.316$ | $-3.762$ | $0.362$ | Yes | Yes |
| `M17` | Replication fidelity & helicases | $+2.282$ | $+2.834$ | $+2.559$ | $1.830$ | Yes | Yes |
| `M23` | Hypoxia & metabolic adaptation | $+1.924$ | $+1.945$ | $+1.936$ | $2.150$ | Yes | Yes |
| `M13` | Polyamine & hypusination | $+1.662$ | $+2.197$ | $+1.930$ | $1.811$ | Yes | Yes |
| `M05` | Mitochondrial RNA maintenance | $+1.708$ | $+1.672$ | $+1.688$ | $1.858$ | Yes | Yes |
| `M20` | CCT/TRiC proteostasis | $+1.921$ | $+0.961$ | $+1.439$ | $1.760$ | Yes | Yes |
| `M22` | Immune checkpoints | $+0.897$ | $+1.282$ | $+1.091$ | $0.993$ | Yes | No |
| `M18` | DNA damage response | $+0.935$ | $+1.221$ | $+1.081$ | $1.435$ | Yes | Yes |
| `M04` | Mitochondrial OXPHOS | $+1.039$ | $+1.066$ | $+1.054$ | $1.807$ | Yes | Yes |
| `M11` | SASP & inflammatory signalling | $+1.115$ | $+0.970$ | $+1.035$ | $1.123$ | Yes | No |

All 24/24 modules showed directional Basal vs LumA concordance across TCGA-BRCA and METABRIC, and 19/24 showed directional 5-year OS concordance.

#### `084CvI` Neoadjuvant pCR Nested 5-Fold CV (`GSE25066`)

| Stratum | Tumors ($n$) | pCR Events | pCR Rate | Nested 5-Fold OOF AUROC | Brier Score |
| :--- | ---: | ---: | ---: | ---: | ---: |
| `GSE25066_All` | 488 | 99 | $20.3\%$ | `0.741` | `0.145` |
| `GSE25066_ER_Positive` | 285 | 30 | $10.5\%$ | `0.687` | `0.100` |
| `GSE25066_ER_Negative` | 199 | 68 | $34.2\%$ | `0.698` | `0.205` |

#### `084CvJ` Frozen OpenFDA FAERS True-PS Audit & ClinicalTrials.gov v2 Landscape (`2026-12-21T14:40:21Z`)

| Drug | Total FAERS Reports | True-PS / 100 | Cytopenia ROR ($q_{\text{FDR}}$) | Neuropsych ROR ($q_{\text{FDR}}$) |
| :--- | ---: | ---: | ---: | ---: |
| `TALAZOPARIB` | 1,853 | 99 | `5.99` ($3.35 \times 10^{-12}$) | `0.50` ($0.224$) |
| `VENETOCLAX` | 62,878 | 97 | `1.62` ($0.100$) | `0.13` ($0.0026$) |
| `PALBOCICLIB` | 95,562 | 95 | `1.33` ($0.358$) | `2.12` ($0.0421$) |
| `RIBOCICLIB` | 32,716 | 97 | `1.19` ($0.548$) | `1.11` ($0.888$) |
| `OLAPARIB` | 21,443 | 100 | `0.72` ($0.412$) | `1.55` ($0.240$) |
| `ABEMACICLIB` | 21,145 | 95 | `0.47` ($0.076$) | `0.72` ($0.564$) |
| `BUPROPION` | 154,670 | 26 | `0.10` ($0.043$) | `3.35` ($0.0421$) |
| `FLUOXETINE` | 133,621 | 40 | `0.06` ($0.0038$) | `2.17` ($0.215$) |
| `PAROXETINE` | 91,954 | 40 | `0.06` ($0.0038$) | `0.78` ($0.888$) |
| `TAMOXIFEN` | 5,784 | 52 | `0.21` ($0.034$) | `0.92` ($1.000$) |
| `DEXTROMETHORPHAN` | 59,011 | 44 | `0.06` ($0.0038$) | `0.32` ($0.240$) |

ClinicalTrials.gov v2 breast cancer landscape totals **270** trials across 5 mechanistic classes: `PARPi` (212), `BCL2/venetoclax` (47), `Senolytics` (4), `NAMPT/NAD/SIRT5` (4), and `GLS/telaglenastat` (3).

---

### Part III & Part IV — Cellular Maintenance, Epigenetics & Zero-Leakage External Validation (`084CvK`–`084CvT`)

- **DNA Repair & Proteostasis (`084CvK`, `084CvO`):** CPTAC BRCA1–BARD1 protein co-expression is modest ($\rho = +0.177$, $P = 0.0914$), whereas the 8-subunit CCT/TRiC chaperonin complex (`M20`) exhibits extreme proteomic coordination (mean $\rho = +0.876$) paired with 100% DepMap 24Q4 CRISPR essentiality (`CCT3` $-2.23$, `CCT4` $-2.12$, `TCP1` $-1.89$, `CCT8` $-1.65$, `CCT6A` $-1.64$, `CCT2` $-1.44$, `CCT7` $-1.31$).
- **OXPHOS Adjustment & Polyamine vs Senescence (`084CvL`, `084CvN`):** Adjusting NAD+ balance for OXPHOS (`M04`) collapses the TCGA Basal vs LumA contrast from $d = +0.266$ to $d = +0.052$. Meanwhile, polyamine/hypusination (`M13`) is strongly elevated in Basal-like tumors ($d = +1.662$ TCGA; $+2.197$ METABRIC), while the Senescence–Quiescence contrast (`M10 - M12`) is near zero ($d = -0.037 / -0.039$).
- **Epigenetic & Immune Ageing Audits (`084CvP`, `084CvQ`, `084CvR`):** `M22` immune checkpoints strongly co-vary with `M11` SASP ($\rho = +0.653$ TCGA, $+0.513$ METABRIC) and decline significantly with patient age (TCGA $\rho = -0.076, P = 0.0126$; METABRIC $\rho = -0.146, P = 7.65 \times 10^{-11}$). Live TCGA-BRCA DNA methylation ($n=1,065$ tumors, 221 anchor genes) identifies 80 Basal differentially methylated genes and 20 PAM50-adjusted age-DM genes at BH-FDR $< 0.05$.

#### `084CvT` Zero-Leakage TCGA-BRCA → METABRIC External Validation Benchmark

| Prediction Task | Feature Set | Features | TCGA OOF AUROC | TCGA Brier | METABRIC Ext AUROC | METABRIC Brier |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **Basal vs Luminal** | `M1_Age_Only` | 1 | `0.577` | `0.157` | `0.695` | `0.123` |
| **Basal vs Luminal** | `M2_Metabolic_M01_M09` | 9 | `0.877` | `0.100` | `0.807` | `0.105` |
| **Basal vs Luminal** | `M3_Maintenance_M10_M24` | 15 | `0.998` | `0.016` | `0.982` | `0.027` |
| **Basal vs Luminal** | `M4_Full_24Mod_Plus_Age` | 25 | `0.998` | `0.014` | **`0.983`** | **`0.025`** |
| **5-Year OS Mortality** | `M1_Age_Only` | 1 | `0.652` | `0.190` | `0.539` | `0.187` |
| **5-Year OS Mortality** | `M2_Metabolic_M01_M09` | 9 | `0.584` | `0.202` | `0.544` | `0.179` |
| **5-Year OS Mortality** | `M3_Maintenance_M10_M24` | 15 | `0.598` | `0.204` | **`0.608`** | **`0.175`** |
| **5-Year OS Mortality** | `M4_Full_24Mod_Plus_Age` | 25 | `0.670` | `0.192` | `0.601` | `0.190` |

---

## Typed `bot_MISS` Epistemic Witness Ledger (7 Witnesses)

| Study | Token | Context | Reason / Epistemic Ceiling |
| :--- | :--- | :--- | :--- |
| `084CvA` | `bot_MISS[PUBLIC_DOWNLOAD_NOT_AVAILABLE]` | `FinnGen_R12_C3_BREAST_EXALLC` | Excluded from mandatory inputs per Section 2 correction #1 (registration/access gating). |
| `084CvA` | `bot_MISS[SUBTYPE_NOT_AVAILABLE]` | `EAS_TNBC_Matched_Replication` | `GCST90018579` (BBJ EAS) is overall BC only; `GCST90018799` is multi-ancestry (`BBJ+UKB+FinnGen`). |
| `084CvB` | `bot_MISS[NO_SPLICE_JUNCTION_DATA]` | `Full_Window_sQTL_SuSiE_Coloc` | Pinned to GTEx v8 eQTLs (359 sig associations); full cis-window sQTL/1000G LD matrices not locally staged. |
| `084CvD` | `bot_MISS[PUBLIC_DOWNLOAD_NOT_AVAILABLE]` | `Raw_scRNA_H5AD_Matrices` | Live GEO metadata verified (`GSE235326`, `GSE161529`, `GSE176078`, 262 samples); multi-GB H5AD matrices not synthesized. |
| `084CvE` | `bot_MISS[INSUFFICIENT_INDEPENDENT_DONORS]` | `Population_Subtype_Spatial_Inference` | Wu 2021 Visium has $n=6$ independent tumors (2 ER+, 4 TNBC); restricted to exploratory donor-level evidence. |
| `084CvG` | `bot_MISS[NO_DIRECT_METABOLITE_MEASUREMENT]` | `Direct_SIRT5_Desuccinylase_Activity` | CPTAC-BRCA measures lysine acetylation (indirect proxy), not direct succinylation/malonylation or NAD+/NADH flux. |
| `084CvI` | `bot_MISS[NONIDENTIFIABLE_CONFOUNDED_DESIGN]` | `GSE296805_Reassignment_to_084CvP` | `GSE296805` (50 samples) reflects PD-1 + radiation immune remodeling and was reassigned to `084CvP`. |

---

## Packaged Deliverables, Figures & Reproducibility Manifest

All upgraded scripts, unit tests, Colab notebook, empirical CSV/JSON tables, and 300-DPI figures are packaged inside `Programme_084C_Scripts_and_Results_v2.0.zip`:

- **Modular Python Suite (`scripts/`):** `enter_084c_common.py`, `fetch_public_wave2.py`, `run_084c_part1_genetics.py`, `run_084c_part2_cellular_clinical.py`, `run_084c_part3_maintenance.py`, `run_084c_part4_integration.py`, `run_all_084c.py`.
- **Portable Colab Notebook:** `Programme_084C_20Studies_v2.ipynb`.
- **Dual-Mode Verification (`tests/` & `results/`):** `tests/test_084c_suite.py` and `results/pytest_dual_mode_report.txt` (`10/10 PASS` in both `python3 -m pytest` and `python3 -O -m pytest`).
- **6 Publication-Grade 300-DPI Figures (`figures/`):**
  1. `Fig1_084CvA_TWAS_Covariance_LOO_SIRT5.png` — Inter-tissue covariance shrinkage & LOO-SIRT5 ablation.
  2. `Fig2_084CvC_MDD_BC_Geometry_TOST.png` — MDD × Breast Cancer cross-trait geometry & TOST equivalence bounds.
  3. `Fig3_084CvE_Wu_Visium_Spatial_Niche.png` — Wu 2021 Visium 6-tumor spatial niche coupling & 2D toroidal-shift validation.
  4. `Fig4_084CvF_TCGA_METABRIC_24Modules_Meta.png` — 24-module TCGA-BRCA vs METABRIC Basal/LumA & 5-yr OS meta-analysis.
  5. `Fig5_084CvG_H_O_CPTAC_DepMap_CCT.png` — CPTAC-BRCA proteogenomics, mitochondrial acetylome & DepMap 24Q4 CRISPR/CCT-TRiC essentiality.
  6. `Fig6_084CvJ_T_FAERS_and_External_Benchmark.png` — OpenFDA FAERS True-PS disproportionality & zero-leakage TCGA → METABRIC external AUROC benchmark.
- **Cryptographic Provenance:** `results/SHA256_MANIFEST.json` (38 verified SHA-256 file digests) and `results/084C_DATASET_MANIFEST.json`.
