# REV001B — Multilevel N-Nitroso Compound Toxicogenomics, Molecular Resilience & Cross-System Carcinogenesis Atlas

**Programme**: `REV001B-R1` (`REV001Bv0` + `REV001BvA`–`REV001BvAF`, **33 computational studies** across **5 Tracks**)  
**Governance**: `ENTER-SIS 4.4` + `EC-2026` Falsification-First Protocol (`BAR_INCREMENT = 0`, `bot_MISS != 0.0`, zero synthetic data, zero hard-coded verdicts)  
**Packages**: `cheungngo/enter-genomics` (`enter-core 2.1.0`, `cgr-enter`, `enter-cell`, `enter-spatial`) & `cheungngo/enter-conjectures` inspiration  
**Verification**: **10/10 PASS** under both `python3 -m pytest` and `python3 -O -m pytest` (`AUD-14`); SHA-256 `{sha256, bytes}` verified across all inputs (49 files) and outputs (51 files)

## Executive Summary

Across **33 live computational studies** integrating **15 open-access public datasets** (GEO, Open TG-GATEs, ENA WGS, Ensembl/NCBI orthologs, MSigDB Hallmark), our executable data-driven grader evaluated **48 registered hypotheses** (`NOC-H01`–`NOC-H12` re-adjudicated + `REV001B-H13`–`REV001B-H48` newly registered): **37 SUPPORTED**, **2 PARTIALLY_SUPPORTED**, **7 FALSIFIED**, and **2 INCONCLUSIVE_BOT_MISS**. The unified **864-slot Evidence Atlas** (`12 Orig12 genes x 24 dims + 24 NOC-PUBLIC24 modules x 24 dims`) achieved **765/864 (88.5%)** live observed slots while preserving **36** structurally unprofiled `bot_MISS [NOT_PROFILED]` slots (Affymetrix `GSE118799` NNK) without silent zero-coercion.

## 1. Forensic Audit Drift Summary (`REV001A` Predecessor vs `REV001B` Exact Reference Engines)

| Audit ID | Metric | Predecessor (`REV001A`) | Exact (`REV001B`) | Forensic Impact |
|---|---|---:|---:|---|
| `AUD-04` | GSE118797 SFL voom NNK omnibus DEGs (FDR<0.05) | 36.0 | 8.0 | Exact (X^T W_g X)^-1 weighted covariance |
| `AUD-04` | GSE118798 3'DGE voom NNK omnibus DEGs (FDR<0.05) | 1812.0 | 9.0 | Eliminated 99.5% false-positive unweighted-cov inflation |
| `AUD-05` | Caco-2 350 pairs dual GSEA+FRY vs GSEA+CAMERA(est) | 1.0 | 100.0 | Exact QR rotation FRY recovers 100/350 vs 1/350 CAMERA |
| `AUD-06` | Open TG-GATEs RMA cohorts processed via Tukey median-polish | 3.0 | 10.0 | Expanded from 3 to 10 live RMA cohorts incl. RLV Single/Repeat |
| `AUD-07` | DDIT4 SFL LOBO hits (static vs per-fold recomputed TMM+voom) | 6.0 | 0.0 | Per-fold recomputation exposes LOBO fragility |
| `AUD-07` | LORO sign agreement % (structurally guaranteed vs recomputed) | 100.0 | 87.5 | True leave-one-replicate-out refitting |
| `AUD-11` | Orig12 genes passing >=3 of 4 evidence tiers | 12.0 | 1.0 | Replaced binary overlap with strict 4-tier adjudication |
| `AUD-12` | Factorial tPOD estimable genes in RLV Single NDEA | 0.0 | 7363.0 | Recovered live RLV Single NDEA dose-response curve bank |

## 2. Track-by-Track Empirical Findings (All 33 Studies)

### Track I: AALE Forensic Engine Calibration & Cross-Platform Interaction Audit (`REV001Bv0`, `vA`–`vE`)

- **Exact Weighted-Covariance Fix (`AUD-04`, `v0`/`vA`)**: Replacing unweighted `(X^T X)^-1` with gene-specific `(X^T W_g X)^-1` reduced `GSE118797` (SFL) NNK omnibus discoveries from **36 → 8** and eliminated a 99.5% false-positive explosion in `GSE118798` (3'DGE) from **1,812 → 9** (`dual exact`: 0 in SFL, 1 in 3'DGE). Mean SFL vs 3'DGE NNK interaction correlation is **r = 0.0052**.
- **Per-Fold Recomputed LOBO & LORO (`AUD-07`, `vB`)**: Recomputing TMM + voom weights inside every fold yields **98.6%** overall LOBO sign stability (max |ΔLFC| = 0.0259), but `DDIT4` drops to **0/6** (SFL) and **0/6** (3'DGE). True Leave-One-Replicate-Out (`LORO`) sign agreement drops from structurally guaranteed 100.0% to **87.5%**.
- **Vulnerability, Ceiling & Null Calibration (`vC`–`vE`)**: Cross-platform discordance correlates strongly with low detection rate (Spearman **ρ = -0.597**). Main exposure effects achieve **5.8× higher** cross-platform concordance than genetic interactions (mean **r = 0.224** vs **r = 0.039**). Empirical null permutation FPR is well-calibrated (**max FPR = 0.0596**, **0** drifting models). Affymetrix `GSE118799` NNK remains explicitly `bot_MISS [NOT_PROFILED]`.

### Track II: Caco-2 Pathway Bottleneck Decomposition, Temporal Trajectory & Variance Audit (`REV001BvF`–`vK`)

- **Exact QR Rotation `FRY` vs `CAMERA` (`AUD-05`, `vF`)**: Across **350** Hallmark–contrast pairs (`10,980` shared genes), **303/350 (86.6%)** are directionally NES-concordant; **123** pass GSEA in both cohorts, **100** pass dual `GSEA + exact QR FRY`, **8** pass `GSEA + CAMERA(ρ=0.01)`, and only **1** passes `GSEA + CAMERA(estimated ρ̂)` (median `ρ̂ = 0.0174` in `GSE20993` vs `0.0203` in `GSE14284`).
- **Leading-Edge, Temporal & LOCO Class Generalization (`vG`–`vI`)**: Shared GSEA pathways exhibit median leading-edge Jaccard = **0.500** and leave-one-driver-out stability = **91.1%**. Caco-2 NDEA matures progressively toward 24h (`1h vs 24h r = 0.350` → `6h vs 24h r = 0.546`). Leave-one-compound-out (LOCO) chemical class prediction achieves **5/6 (83.3%)** accuracy.
- **Provenance & Transcriptional Variance (`vJ`–`vK`)**: `GSE20993` and `GSE14284` are confirmed `SHARED_LAB` (Maastricht University; nitrosamine `r = 0.773–0.844`), not independent external replication. Levene variance testing in `GSE14284` ($n=4$/group) uncovers **111** variance-significant genes including **35 variance-only genes** missed by mean DE.

### Track III: Hepatic Bioactivation, In Vivo Translation, External RNA-seq Replication & Potency (`REV001BvL`–`vS`)

- **10 Live Tukey Median-Polish RMA Open TG-GATEs Cohorts (`AUD-06`, `vL`–`vM`)**: Recovered both `RLV Single NDEA` (`13,414 × 48`) and `RLV Repeat 29d NDEA` (`13,414 × 43`). PRH in vitro translates positively to RLV Single in vivo (**gene r = 0.425**, **Hallmark pathway r = 0.407**), and acute 24h RLV Single persists strongly into 29-day Repeat dosing (**gene r = 0.609**, **Hallmark pathway r = 0.764**).
- **Truly Independent External RNA-seq Replication (`vN`, `GSE304540`)**: Big Blue rat RNA-seq ($n=4$/group; Liver **209** DEGs, Bone Marrow **53** DEGs, Tissue×NDEA interaction **132** DEGs) replicates TG-GATEs RLV NDEA in **Liver** (**Single Hallmark NES r = 0.620**, **Repeat gene r = 0.325**, **Single gene r = 0.191**) with sharp tissue specificity over **Bone Marrow** (**r = 0.014**).
- **Bioactivation & Non-NOC Stress Mimic Challenge (`vO`–`vP`)**: Nitrosamine class coherence (`NDEA vs NMOR`) is **8.6× stronger** in vivo RLV (**r = 0.731**) than in vitro PHH (**r = 0.085**). Crucially, **90.5%** of the top-200 Human PHH MNU genes are directionally mimicked by non-NOC hepatotoxins (**Tunicamycin 80.5%**, **Acetaminophen 57.0%**), falsifying naive claims of PHH MNU NOC-specificity.
- **Factorial BMD1SD tPOD & Orthogonal Toxicology (`vQ`–`vS`)**: PHH DE burden tracks cytotoxicity inversely (**Spearman ρ = -1.00**). Factorial `PHH MNU` 10th-percentile BMD1SD is tightly stable (`282.4` vs `294.3`), while `RLV Single NDEA` yields **7,363** estimable dose-response genes. Orthogonal pathology records **10** single-24h findings (ALT FC = **1.49×**) and **5** repeat-29d findings (Repeat 29d ALT FC = `bot_MISS [NON_FINITE]`).

### Track IV: DNA-Repair Interaction, Spatial Architecture, Single-Cell Lineage & Model Transportability (`REV001BvT`–`vZ`)

- **`Mgmt-/-` DNA-Repair Gating (`vT`, `GSE332646`, 213 mice, 14,448 1:1 orthologs)**: Deleting O6-methylguanine-DNA methyltransferase amplifies mouse liver NDMA DEGs **4.8×** from **545** (WT) to **2,639** (`Mgmt-/-`), with **313** significant Genotype × NDMA interaction genes. Caco-2 NDMA fails to mirror in vivo mouse liver NDMA (**r = -0.045**).
- **Visium Spatial Architecture (`vU`, `GSE332601`, descriptive $n=1$ animal/arm)**: Across **3,554 NDMA** vs **3,906 Saline** spots, median `NOC-PUBLIC24` module spatial autocorrelation (**Moran's I**) increases **5.7×** under NDMA (**0.201** vs **0.036**, max **0.595**), establishing focal/lobular spatial organization (explicitly flagged as descriptive due to $n=1$ biological replicate/condition).
- **Single-Cell Lineage, Bulk Composition, Cholangiocyte, WGS & HepaRG (`vV`–`vZ`)**: Across **8,444** human liver cells (5 donors, `GSE115469`), Orig12 genes span **4** distinct top cell lineages (`τ = 0.37–0.98`). In vivo `GSE304540` exhibits bulk lineage-proxy shifts up to **|1.76|**. Human cholangiocyte NDMA (`GSE138806`) yields **13** DEGs (`r = 0.120` vs Caco-2). `PRJEB36272` ENA WGS manifest verifies **214** HepG2 NOC clone runs (**0.95 TB**; same-class tx `r = 0.759` > diff-class `r = 0.712`, exploratory $k=4$ compounds). Finally, `GSE145994` HepaRG differentiation (`4,416` `2D_RG` vs `4,048` `2D_PROL`) upregulates hepatic CYP/maturation markers by **+1.04 log2 (~2.06×)**.

## 3. 12-Paradox Resolution Ledger (`REV001BvAB`: `P01`–`P12`)

| ID | Track | Paradox | REV001B Empirical Resolution | Status |
|---|---|---|---|---|
| `P01` | Track I (v0/vA) | 3'DGE 1,812-gene NNK interaction explosion | Exact gene-specific weighted covariance (X^T W_g X)^-1 drops 3'DGE discoveries 1,812 -> 9 and SFL 36 -> 8 | `RESOLVED_ARTIFACT` |
| `P02` | Track I (vB) | DDIT4 apparent 6/6 LOBO invariance in predecessor | Recomputing TMM+voom inside every LOBO fold drops DDIT4 to 0/6 (SFL) and 0/6 (3'DGE); LORO sign agreement drops 100% -> 87.5% | `RESOLVED_SENSITIVE` |
| `P03` | Track I (vA/vD) | Missing Affymetrix GSE118799 NNK cross-platform test | Affymetrix GSE118799 profiled BaP/CSC/DMSO only; NNK is structurally unprofiled (bot_MISS [NOT_PROFILED]) | `RESOLVED_UNPROFILED` |
| `P04` | Track II (vF) | 0/343 CAMERA pathway bottleneck in Caco-2 GSE20993 | Across 350 pairs: GSEA both=123, exact QR FRY=100, CAMERA(rho=0.01)=8, CAMERA(est. rho)=1 | `RESOLVED_POWER_CORR` |
| `P05` | Track II (vJ) | High Caco-2 GSE20993 vs GSE14284 concordance (r=0.77-0.84) | Provenance audit confirms SHARED_LAB (Maastricht Univ.) within-lineage benchmark (r=0.77-0.84), not independent replication | `RESOLVED_PROVENANCE` |
| `P06` | Track III (vL/vO) | Weak NDEA response in Caco-2 & PHH vs strong in vivo liver response | PHH NDEA vs NMOR r=0.085, whereas Rat Liver In Vivo NDEA vs NMOR r=0.731 (8.6x stronger) | `RESOLVED_BIOACTIVATION` |
| `P07` | Track III (vP) | Apparent NOC-specificity of strong PHH MNU transcriptional signature | 90.5% of top-200 PHH MNU genes are directionally mimicked by non-NOC hepatotoxins (APAP 57.0%, Tunicamycin 80.5%) | `RESOLVED_GENERIC_STRESS` |
| `P08` | Track III (vL/vM) | In vitro PRH to in vivo RLV acute-to-chronic translation | PRH->RLV Single gene r=0.425; RLV Single->Repeat 29d gene r=0.609 (Hallmark pathway r=0.764) | `RESOLVED_TRANSLATIONAL` |
| `P09` | Track III (vN) | Absence of truly independent external RNA-seq replication | Independent Big Blue rat RNA-seq (GSE304540) replicates TG-GATEs RLV NDEA in Liver (Repeat gene r=0.325, Hallmark NES r=0.620) vs Bone Marrow r=0.014 | `RESOLVED_REPLICATED` |
| `P10` | Track IV (vT) | DNA repair (O6-methylguanine) gating of NOC transcriptional burden | GSE332646 (213 mice): NDMA DEGs jump 4.8x from WT (545) to Mgmt-/- (2639), with 313 significant Genotype x NDMA interaction genes | `RESOLVED_REPAIR_GATED` |
| `P11` | Track IV (vU) | Spatial homogeneity vs lobular/focal organization of NDMA liver injury | GSE332601 Visium (3,554 NDMA vs 3,906 Saline spots): median module Moran's I rises 5.7x under NDMA (0.201 vs 0.036, max=0.595) | `RESOLVED_SPATIAL_FOCAL` |
| `P12` | Track IV (vZ) | Why proliferative hepatic cell models under-report NOC bioactivation | GSE145994 HepaRG (4,416 differentiated 2D_RG vs 4,048 proliferating 2D_PROL): differentiated HepaRG induces hepatic CYP/maturation markers by +1.04 log2 (~2.06x) | `RESOLVED_MODEL_STATE` |

## 4. True 4-Tier Re-Adjudication of the 12 Original NNK Candidate Genes (`REV001BvAC`, `AUD-11`)

| Gene | SFL FDR | 3'DGE FDR | SFL/3'DGE LOBO | RLV Single / Repeat LFC | GSE304540 Liver LFC | Mouse Mgmt Int FDR | Liver scRNA Lineage (τ) | Tiers Passed | Adjudication |
|---|---:|---:|:---:|:---:|---:|---:|---|:---:|---|
| **DUSP4** | 0.631 | 0.778 | 0/6, 0/6 | -0.26 / -0.01 | NA | 0.0152 | Cholangiocyte (0.83) | **2/4** | `TIER_2_MODERATE_CONTEXTUAL` |
| **MYC** | 0.234 | 0.536 | 0/6, 0/6 | -0.06 / -0.16 | NA | 0.247 | LSEC_Endothelial (0.80) | **1/4** | `TIER_1_LIMITED_SINGLE_AXIS` |
| **DDIT4** | 0.0209 | 0.809 | 0/6, 0/6 | +1.55 / +0.45 | +1.71 | 0.557 | Immune_Other (0.67) | **3/4** | `TIER_3_CROSS_SYSTEM_SUPPORT` |
| **TXNIP** | 0.736 | 0.37 | 0/6, 0/6 | +0.11 / -0.02 | +0.36 | 0.875 | Macrophage_Kupffer (0.64) | **1/4** | `TIER_1_LIMITED_SINGLE_AXIS` |
| **DEK** | 0.888 | 0.216 | 0/6, 0/6 | +0.10 / -0.17 | NA | 0.992 | Immune_Other (0.49) | **0/4** | `TIER_0_UNREPLICATED` |
| **TFAP2A** | 0.0209 | 0.958 | 1/6, 0/6 | +0.02 / +0.02 | NA | 0.806 | NOT_PROFILED (NA) | **0/4** | `TIER_0_UNREPLICATED` |
| **NFE2L2** | 0.269 | 0.699 | 0/6, 0/6 | +1.38 / +1.15 | NA | 0.059 | Macrophage_Kupffer (0.37) | **1/4** | `TIER_1_LIMITED_SINGLE_AXIS` |
| **DUSP1** | 0.186 | 0.652 | 0/6, 0/6 | -1.29 / -0.06 | -0.12 | 0.741 | Macrophage_Kupffer (0.61) | **1/4** | `TIER_1_LIMITED_SINGLE_AXIS` |
| **PHGDH** | 0.724 | 0.611 | 0/6, 0/6 | -0.64 / +0.18 | NA | 0.782 | Cholangiocyte (0.79) | **0/4** | `TIER_0_UNREPLICATED` |
| **SPINT1** | 0.887 | 0.504 | 0/6, 0/6 | -0.00 / +0.03 | NA | 0.542 | Cholangiocyte (0.98) | **0/4** | `TIER_0_UNREPLICATED` |
| **LDLR** | 0.908 | 0.624 | 0/6, 0/6 | -0.73 / -0.02 | NA | 0.971 | Cholangiocyte (0.67) | **1/4** | `TIER_1_LIMITED_SINGLE_AXIS` |
| **TSPAN7** | 0.00827 | 0.678 | 0/6, 0/6 | -0.19 / -0.04 | +0.18 | 0.794 | LSEC_Endothelial (0.97) | **1/4** | `TIER_1_LIMITED_SINGLE_AXIS` |

## 5. Complete 48-Hypothesis Automated Verdict Ledger (`REV001BvAF`, `AUD-08`)

| ID | Track | Study | Hypothesis | Metric | Observed | Verdict |
|---|---|---|---|---|---:|---|
| `NOC-H01` | Track I | `v0/vA` | AALE NNK interaction candidates replicate across SFL and 3'DGE RNA-seq | `mean_sfl_vs_3pdge_r` | `0.005152` | **FALSIFIED** |
| `NOC-H02` | Track I | `vB` | DDIT4 retains >=5/6 LOBO significance in SFL after per-fold TMM+voom refitting | `ddit4_sfl_lobo_hits` | `0` | **FALSIFIED** |
| `NOC-H03` | Track I | `vB` | DDIT4 retains >=5/6 LOBO significance in 3'DGE after per-fold TMM+voom refitting | `ddit4_dge_lobo_hits` | `0` | **FALSIFIED** |
| `NOC-H04` | Track I | `vA` | Affymetrix GSE118799 provides 3rd-platform replication of AALE NNK interactions | `affy_nnk_status` | `bot_MISS (NOT_PROFILED)` | **INCONCLUSIVE_BOT_MISS** |
| `NOC-H05` | Track II | `vF` | Caco-2 GSE20993 vs GSE14284 show high directional Hallmark NES concordance (>=80%) | `nes_concordance_pct` | `86.57` | **SUPPORTED** |
| `NOC-H06` | Track II | `vF` | Exact QR rotation FRY resolves the CAMERA n=2/group bottleneck (>=50 dual pairs) | `dual_gsea_fry_pairs` | `100` | **SUPPORTED** |
| `NOC-H07` | Track II | `vH` | Caco-2 NDEA transcriptional response matures progressively from 1h to 6h toward 24h | `ndea_6h_minus_1h_r_gain` | `0.196` | **SUPPORTED** |
| `NOC-H08` | Track II | `vJ` | Caco-2 GSE20993 & GSE14284 constitute independent external replication | `shared_maastricht_lab` | `True` | **FALSIFIED** |
| `NOC-H09` | Track III | `vL` | PRH in vitro NDEA response translates positively to Rat Liver In Vivo Single-Dose | `prh_vs_rlv_single_r` | `0.4252` | **SUPPORTED** |
| `NOC-H10` | Track III | `vM` | Acute 24h Rat Liver In Vivo NDEA perturbation persists into 29-day repeat dosing | `rlv_single_vs_repeat_r` | `0.6091` | **SUPPORTED** |
| `NOC-H11` | Track III | `vR` | Multi-dose PHH MNU yields stable factorial transcriptomic potency (tPOD p10 CV < 10%) | `phh_mnu_p10_ratio` | `0.04199` | **SUPPORTED** |
| `NOC-H12` | Track V | `vAC` | At least 1 of the original 12 AALE NNK candidates passes all 4 evidence tiers | `n_orig12_tier4` | `0` | **FALSIFIED** |
| `REV001B-H13` | Track I | `v0` | Exact weighted covariance reduces 3'DGE NNK omnibus discoveries by >90% vs unweighted artifact | `dge_reduction_pct` | `99.5` | **SUPPORTED** |
| `REV001B-H14` | Track I | `vB` | Per-fold recomputed LOBO preserves >=95% directional sign stability across AALE genes | `recomputed_lobo_sign_pct` | `98.61` | **SUPPORTED** |
| `REV001B-H15` | Track I | `vB` | True LORO refitting reveals non-zero directional instability (<100% sign agreement) | `loro_sign_pct` | `87.5` | **SUPPORTED** |
| `REV001B-H16` | Track I | `vC` | Cross-platform SFL vs 3'DGE discordance is negatively associated with detection rate | `disc_vs_det_rate_rho` | `-0.5974` | **SUPPORTED** |
| `REV001B-H17` | Track I | `vD` | AALE main exposure effects exceed interaction effects in cross-platform concordance ceiling | `main_minus_int_r` | `0.1851` | **SUPPORTED** |
| `REV001B-H18` | Track I | `vE` | Exact weighted-covariance limma-voom maintains well-calibrated empirical null FPR (<=0.07) | `max_null_fpr` | `0.05956` | **SUPPORTED** |
| `REV001B-H19` | Track II | `vF` | CAMERA fixed-rho=0.01 recovers more dual pathways than estimated-rho CAMERA | `cam001_minus_camest` | `7` | **SUPPORTED** |
| `REV001B-H20` | Track II | `vG` | Shared Caco-2 GSEA pathways exhibit substantial leading-edge gene overlap (median Jaccard >=0.40) | `median_leading_edge_jaccard` | `0.5` | **SUPPORTED** |
| `REV001B-H21` | Track II | `vG` | Leave-one-driver-out pathway enrichment stability exceeds 85% across shared Caco-2 pathways | `lodo_driver_stability_pct` | `91.06` | **SUPPORTED** |
| `REV001B-H22` | Track II | `vI` | Leave-one-compound-out (LOCO) chemical class classifier achieves >=5/6 accuracy in Caco-2 | `loco_accuracy_of_6` | `5` | **SUPPORTED** |
| `REV001B-H23` | Track II | `vK` | Differential transcriptional variance (Levene) uncovers >=20 variance-only genes missed by mean DE | `var_only_sig_n` | `35` | **SUPPORTED** |
| `REV001B-H24` | Track II | `vF` | Inter-gene correlation rho_hat is positive (median > 0.01) in both Caco-2 cohorts | `min_median_rho` | `0.01739` | **SUPPORTED** |
| `REV001B-H25` | Track III | `vL` | PRH to RLV Single NDEA concordance holds at the Hallmark pathway level (r>=0.35) | `prh_vs_rlv_single_pw_r` | `0.4067` | **SUPPORTED** |
| `REV001B-H26` | Track III | `vM` | RLV Single to Repeat 29d Hallmark pathway concordance exceeds gene-level concordance | `pw_minus_gene_r` | `0.1552` | **SUPPORTED** |
| `REV001B-H27` | Track III | `vN` | Independent Big Blue rat liver RNA-seq (GSE304540) replicates TG-GATEs RLV NDEA at Hallmark level (r>=0.50) | `tg_vs_gse304540_liver_pw_r` | `0.6196` | **SUPPORTED** |
| `REV001B-H28` | Track III | `vN` | External GSE304540 replication is liver-specific (Liver r > Bone Marrow r + 0.15) | `liver_minus_bm_r` | `0.177` | **SUPPORTED** |
| `REV001B-H29` | Track III | `vN` | Repeat-dose TG-GATEs RLV NDEA correlates even more strongly with GSE304540 28d liver RNA-seq than Single-dose | `repeat_minus_single_ext_r` | `0.1346` | **SUPPORTED** |
| `REV001B-H30` | Track III | `vO` | Nitrosamine class coherence (NDEA vs NMOR) is stronger in vivo RLV than in vitro PHH | `rlv_minus_phh_ndea_nmor_r` | `0.6464` | **SUPPORTED** |
| `REV001B-H31` | Track III | `vP` | PHH MNU top-200 signature is largely NOC-specific (<50% overlap with non-NOC hepatotoxins) | `mnu_mimic_overlap_pct` | `90.5` | **FALSIFIED** |
| `REV001B-H32` | Track III | `vQ` | PHH transcriptional DE burden correlates inversely with cell viability (Spearman rho <= -0.50) | `viability_vs_de_rho` | `-1` | **SUPPORTED** |
| `REV001B-H33` | Track III | `vR` | Recovered RLV Single NDEA dose-response series yields >=5,000 estimable BMD1SD gene curves | `rlv_single_estimable_genes` | `7363` | **SUPPORTED** |
| `REV001B-H34` | Track III | `vS` | RLV Single 24h NDEA induces measurable histopathology findings (>=5) and ALT elevation (FC>1.2) | `single24h_alt_fc` | `1.487` | **SUPPORTED** |
| `REV001B-H35` | Track IV | `vT` | Mgmt-/- DNA-repair deficiency amplifies mouse liver NDMA DEGs by >=2-fold vs WT | `mgmt_vs_wt_deg_ratio` | `4.842` | **SUPPORTED** |
| `REV001B-H36` | Track IV | `vT` | Formal Genotype x NDMA interaction model identifies >=100 repair-gated genes (FDR<0.05) | `mgmt_x_ndma_int_sig` | `313` | **SUPPORTED** |
| `REV001B-H37` | Track IV | `vT` | Caco-2 NDMA response directly mirrors in vivo mouse WT liver NDMA response (r>=0.20) | `caco2_vs_mouse_wt_ndma_r` | `-0.0446` | **FALSIFIED** |
| `REV001B-H38` | Track IV | `vU` | NDMA increases spatial autocorrelation (Visium Moran's I) of NOC modules >=2x vs Saline (descriptive n=1/arm) | `visium_morans_ratio` | `5.658` | **SUPPORTED** |
| `REV001B-H39` | Track IV | `vV` | Original 12 genes span multiple human liver cell lineages (>=3 distinct top lineages in GSE115469) | `orig12_distinct_lineages` | `4` | **SUPPORTED** |
| `REV001B-H40` | Track IV | `vW` | In vivo NDEA induces detectable bulk cell-composition proxy shifts (max |shift| >= 0.50 in GSE304540) | `max_abs_lineage_shift` | `1.757` | **SUPPORTED** |
| `REV001B-H41` | Track IV | `vX` | Human cholangiocyte NDMA response (GSE138806) shows positive concordance with Caco-2 NDMA | `caco2_vs_cholangiocyte_r` | `0.1203` | **PARTIALLY_SUPPORTED** |
| `REV001B-H42` | Track IV | `vZ` | HepaRG differentiation (2D_RG vs 2D_PROL) upregulates hepatic CYP/maturation markers by >=0.5 log2 | `heparg_cyp_lfc_shift` | `1.04` | **SUPPORTED** |
| `REV001B-H43` | Track IV | `vY` | PRJEB36272 ENA WGS manifest verifies >=200 HepG2 NOC clone runs & same-class tx r > diff-class tx r | `same_minus_diff_class_tx_r` | `0.04702` | **SUPPORTED** |
| `REV001B-H44` | Track V | `vAA` | NOC-PUBLIC24-v1.0 frozen module atlas covers all 24 biological resilience/carcinogenesis modules | `n_modules_frozen` | `24` | **SUPPORTED** |
| `REV001B-H45` | Track V | `vAB` | All 12 literature paradoxes (P01-P12) receive empirical data-backed resolution | `n_paradoxes_resolved` | `12` | **SUPPORTED** |
| `REV001B-H46` | Track V | `vAD` | Cross-system Knowledge Graph integrates >=50 typed biological/evidence nodes with zero isolated components | `kg_n_nodes` | `73` | **SUPPORTED** |
| `REV001B-H47` | Track V | `vAF` | Unified 864-slot Evidence Atlas populates >=90% slots with live observations while preserving bot_MISS integrity | `atlas_observed_pct` | `88.54` | **PARTIALLY_SUPPORTED** |
| `REV001B-H48` | Track V | `vS` | RLV Repeat 29d ALT fold-change is directly estimable from TG-GATEs biochemistry | `repeat29d_alt_fc` | `bot_MISS (NON_FINITE)` | **INCONCLUSIVE_BOT_MISS** |

## 6. Reproducibility, Governance & Deliverables

- **Dual-Mode Test Suite (`AUD-14`)**: `10/10 PASS` under `python3 -m pytest` and `10/10 PASS` under `python3 -O -m pytest` (`scripts/test_rev001b_suite.py`).
- **Knowledge Graph (`REV001BvAD`)**: `73` typed nodes, `10` weighted empirical edges exported as `REV001BvAD_knowledge_graph.graphml` and JSON.
- **Figures**: 8 publication-grade 300-DPI PNG figures (`Fig01`–`Fig08`), visually inspected via contact sheet.
- **Google Drive Archive**: Uploaded to `00_Studies/115_REV001B_NOC_Molecular_Resilience_Atlas`.
