# Study 086S-EnterTWAS vNext — Master Summary (ENTER-SIS 4.4)

**Program:** Pan-Psychiatric Ageing-Pathway Enter-TWAS, Causal Brain xQTL Anchoring, Single-Cell/Spatial Resolution, Epigenetic Ageing Clocks, Dense-LD GReX Dissection, and Live OpenFDA FAERS Pharmacovigilance  
**Governance Standard:** ENTER-SIS 4.4 (`cheungngo/enter-genomics` v0.10.0 / `enter_core` v2.1.0)  
**Epistemic Locks:** `PUBLIC_DATA_ONLY = True` | `BAR_INCREMENT = 0` | `bot_MISS != 0.0` (zero silent `NaN -> 0.0` coercions) | `ENTER-EXECUTION-WITNESS/1.0` SHA-256 provenance  
**Verification:** 10/10 dual-mode `pytest` PASS (`python3 -m pytest -v` and `python3 -O -m pytest -v`), zero warnings under `python3 -W error`, AST-verified unified Colab notebook (`086S_EnterTWAS_vNext.ipynb`, 15 cells / 7 code cells).

---

## Executive Synthesis & Cross-Arm Upgrade Matrix

All 10 original notebook arms from `086S-EnterTWAS_Pan-Psychiatric Ageing-Pathway Enter-TWAS.ipynb` were upgraded into five unified, modular **ENTER-SIS 4.4** pipelines backed by primary Google Drive result tables (`086_PsyDx_Rerun`), freshly recomputed statistical inference (BH-FDR, ACAT, Pareto non-dominance, Kriging reduction), **8/8 live OpenFDA FAERS element-wise True-PS pharmacovigilance audits**, and SHA-256 execution witnesses.

| Upgraded Arm | Original Cells Consolidated | Primary Data Scope | Key Quantitative Result | Epistemic Gate Status |
| :--- | :--- | :--- | :--- | :--- |
| `086S_v4_EnterTWAS.py` | `086Sv3-EnterTWAS` (Cell 01) | 37 traits (32 PASS, 12 Tier 1 PASS, 1 QUARANTINED `FTD`, 4 `bot_MISS`), 51 ageing gene sets | 3 pathways ACAT FDR < 0.05; 4 pathways mean TowerCut PIP >= 0.80 (`REACTOME_TELOMERE_ALL` 0.9888, `KEGG_LTP_ALL` 0.9882, `GOBP_NAD_TRANSPORT_ALL` 0.9076, `REACTOME_GLP1_ALL` 0.9036) | **PASS** (`FTD` quarantine & `BAR_INCREMENT=0` locked) |
| `086SvB_v6_xQTL_SMR_Coloc.py` | `086SvB v5.0` + `086SvBp2 v4.0` (Cells 03, 05) | 1,140 xQTL SMR/HEIDI/Coloc pairs (19 anchors × 6 GWAS × 10 CNS eQTL datasets) + 30 `CD40` cell-type/isoform pairs | **`CD40` (chr20q13.12)** is the sole H2-promoted locus (`H2_FINEMAPPED`, `PP.H4=0.9860` `ROSMAP:brain_naive`, `F=71.35`; `HyPrColoc` 3-trait cluster `PPFC=0.83018` at `rs4239702`) | **PASS** (`H2_FINEMAP_COLOC=0`; `SLC25A17` & `NOS2` remain LD-blocked H1) |
| `086SvC_v7_Unified_NVU_Spatial_CGR.py` | `086SvC v4.0` + `086SvCp2 v5.0` + Drive `v6.0` (Cells 07, 09) | 85 Bryois 8-cell-type eQTLs (17 anchors, 54 strong IVs $F \ge 10$), 203 anchor DE slices, 176 VIF-adjusted pathway rows | Opposite-sign `MAPK3` eQTL (`Inh` +4.43 vs `ExN` -4.22); 2/176 VIF pathways FDR < 0.05; `Gate_1`, `Gate_2A` (16/30 laminar), `Gate_4` **SUPPORTED** | **SPLIT-LOCKED** (3 SUPPORTED / 1 NOT_SUPPORTED `Gate_2B` 0/90 / 1 EXPLORATORY `Gate_3`) |
| `086SvD_v4_AgeingClocks_MultiAxis_FAERS.py` | `086SvD v3.0` + `086SvDp2 v3.0` + `086SvDp3 v3.0` (Cells 11, 13, 15) | 130 psychiatric × ageing-benchmark pairs, 18 geroprotectors, 6 CGR synergy regimens, 8 live OpenFDA FAERS drugs | Rank-1 ageing rejected (`var_frac=0.3142` psy / `0.2690` combined, $p=0.00332$); 0/130 pairs BH-FDR < 0.05; Pareto front = `lithium`, `memantine`, `minocycline`, `parthenolide`; 8/8 live FAERS True-PS (`n=207`) | **PASS / LIVE-VERIFIED** (mTOR inhibitors flagged for high backfire $\ge 0.90$ & serious FAERS AEs) |
| `086SvE_v8_DenseLD_GReX_Extra3p21.py` | `086SvE v7` + `086SvEp2 v2.0` (Cells 17, 19) | 34 dense-LD genes (`chr3p21` 18 + `MHC 6p21` 16), 8 Kriging audits, 77 extra-`chr3p21` cis-locus genes | True GReX $W^T R_{1000G} W$ reduces max coupled Kriging $\varepsilon_{\text{op}}$ from `1.0445` to `0.4474` (**-57.2%**); Tier 1 = `NEK4`, `SEMA3F`, `SPCS1`, `BAG6`; broad extra-`3p21` redox polygenicity falsified (`NULL_AT_FDR05`) | **PASS** (Cis-coloc REST v2 & direct TRS case-case contrast preserved as `PENDING`/`UNRESOLVED`) |

## Arm 1 — `086S_v4_EnterTWAS`: Pan-Psychiatric 51-Pathway Enter-TWAS

Re-auditing the 37-trait inventory confirms **32 QC-PASS traits** (including 12 `Tier1_CorePsy` PASS disorders), **1 quarantined trait (`FTD`)** locked under Pos-Split-A governance, and **4 unavailable traits** typed explicitly as `bot_MISS_UNAVAILABLE` rather than zero-imputed. Live ACAT and Stouffer meta-recomputation across the 12 Tier 1 Core Psychiatric disorders identifies **3 pathways passing ACAT BH-FDR < 0.05** and **4 pathways exceeding mean TowerCut PIP $\ge 0.80$**:

| Pathway Gene Set | Ageing Family | Tier 1 Nominal ($p < 0.05$) | Mean TowerCut PIP | Priority Interpretation |
| :--- | :--- | ---: | ---: | :--- |
| `REACTOME_TELOMERE_ALL` | `F3_Senescence_Telomere` | 2 | 0.9888 | High-PIP telomere/genome-stability axis |
| `KEGG_LTP_ALL` | `F7_Synaptic_Circadian` | 3 | 0.9882 | Pan-psychiatric synaptic LTP core |
| `GOBP_NAD_TRANSPORT_ALL` | `F1_NAD_Sirtuin` | 2 | 0.9076 | NAD+ bioenergetic transport hub |
| `REACTOME_GLP1_ALL` | `F4_Insulin_GLP1_Metab` | 1 | 0.9036 | Metabolic/incretin signalling axis |
| `REACTOME_INTRINSIC_PATHWAY_FOR_APOPTOSIS_ALL` | `F5_Apoptosis_BCL2` | 6 | 0.5498 | Broadest nominal cross-disorder breadth (6 disorders) |

## Arm 2 — `086SvB_v6_xQTL_SMR_Coloc`: Brain cis-eQTL Causal Promotion & `CD40` Deep-Dive

Across **1,140** brain cis-eQTL × GWAS pairs (`19` independent pleiotropic anchors × `6` GWAS × `10` adult CNS eQTL datasets), live BH-FDR recomputation and strict `BAR_INCREMENT=0` gating confirm that **`CD40` (chr20q13.12)** is the **sole H2-promoted locus (`H2_FINEMAPPED`)**:

| Anchor Gene | Role | Max $F$-stat | Min SMR $p$ | Max PP.H4 | Best Trait & CNS Dataset | Promotion Tier |
| :--- | :--- | ---: | ---: | ---: | :--- | :--- |
| `CD40` | Independent Anchor | 71.35 | 2.40e-05 | 0.9860 | `SCZ2026_EUR` (`ROSMAP:brain_naive`) | **`H2_FINEMAPPED`** |
| `SLC25A17` | Independent Anchor | 41.53 | 8.09e-04 | 0.8899 | `OCD` (`GTEx:brain_nucleus_accumbens`) | `H1_ASSOCIATION` (LD-blocked) |
| `NOS2` | Independent Anchor | 122.60 | 4.99e-04 | 0.7775 | `ANX_STROM` (`GTEx:brain_amygdala`) | `H1_ASSOCIATION` (LD-blocked) |
| `FEN1` | Pathway CS95 Hub | 16.87 | 3.29e-03 | 0.7102 | `ANX_STROM` (`GTEx:brain_cortex`) | `H1_ASSOCIATION` |
| `MRPS7` | Independent Anchor | 67.65 | 2.20e-03 | 0.6925 | `SCZ2026_EUR` (`GTEx:brain_putamen`) | `H1_ASSOCIATION` |

In the integrated `086SvBp2` deep-dive, `HyPrColoc` across 1,913 shared SNPs isolates a **3-trait colocalized cluster** (`CD40_ROSMAP_eQTL`, `SCZ2026_EUR`, `ANX_STROM`) with **PPFC = 0.83018** ($P_{\text{reg}}=0.92174$, $P_{\text{align}}=0.90067$) anchored at **`rs4239702`** (explaining 91.11% of posterior probability). No locus attains `H2_FINEMAP_COLOC` (`max PIP <= 0.185` at `CD40`), preserving zero causal inflation.

## Arm 3 — `086SvC_v7_Unified_NVU_Spatial_CGR`: Cell-Type Resolution & Split-Gate Audit

Integrating Bryois 2022 8-cell-type brain cis-eQTLs (`85` anchor-celltype pairs across `17/19` anchors; **54 strong IVs with $F \ge 10$**), donor-collapsed Visium spatial lamination, and VIF-adjusted pathway enrichment (`2/176` passing BH-FDR < 0.05) upholds the strict 5-gate split verdict without overclaiming:

| Gate | Data Availability | Analysis Validity | Hypothesis Result | Verified Empirical Metric |
| :--- | :--- | :--- | :--- | :--- |
| `Gate_1_TrackA_CD40_NVU` | COMPLETE | `VALID_EMPIRICAL` | **SUPPORTED** | `EUR_LD=15`, `AFR_LD=15`, `low_LD_EUR=14`, `subaxis=33` |
| `Gate_2A_TrackB_Laminar_Baseline` | COMPLETE | `VALID_EMPIRICAL` | **SUPPORTED** | `primary_laminar=30`, `laminar_FDR<=0.05=16`, `total=60` |
| `Gate_2B_TrackB_Disease_Spatial` | COMPLETE | `VALID_EMPIRICAL` | **NOT_SUPPORTED** | `disease_spatial_rows=90`, `disease_FDR<=0.05=0` |
| `Gate_3_TrackC_CGRv2_Perturb` | COMPLETE | `EXPLORATORY_ONLY` | **INCONCLUSIVE** | `live_rows=18`, `replicated_single_pareto(N>=3)=1` |
| `Gate_4_TrackD_MAPK3_AP` | COMPLETE | `VALID_EMPIRICAL` | **SUPPORTED** | `mapk3_allele_aligned_susie=2`, `ap_slices=3` |

Cell-type eQTL auditing confirms opposite-sign cortical regulation at `MAPK3` (`16p11.2`: `Inhibitory neurons` vs `Excitatory neurons`) that survives chronic antipsychotic residualization, while `Gate_2B` remains transparently `NOT_SUPPORTED` (`0/90` disease-shifted spatial contrasts at FDR $\le 0.05$).

## Arm 4 — `086SvD_v4_AgeingClocks_MultiAxis_FAERS`: Multi-Axis Ageing, Pareto Frontier & Live OpenFDA FAERS Audit

1. **Multi-Axis Ageing Rejection (`086SvD` / `Dp2`):** Across 130 psychiatric × ageing-benchmark pairs (`0/130` BH-FDR < 0.05 after strict multiplicity control), parametric bootstrap factorization formally rejects a unidimensional Rank-1 psychiatric ageing factor (`rank1_variance_frac = 0.3142` psychiatric-only; `0.2690` combined; $p_{\text{excess\_rank}} = 0.00332$).
2. **Six-Track Validation (`086SvDp3`):** `Track_C_19Anchors_Decoupling` (`PASS`), `Track_E_OCD_vs_Hoarding` (`PASS_POWER_MATCHED`, $r=-0.3379$), `Track_F_SCZ_EAS_TRS_AMPK` (`PASS_NOMINAL_RESIDUAL`, $r_{\text{EUR-EAS}}=0.9274$), `Track_A_Psychosis_LBD` and `Track_D_MDD_EO_vs_LO` (`PASS_PATHWAY_PROXY`), while `Track_B_Mitophagy_Apop_NAD` remains `PENDING_EXTERNAL_CLOCKS_PQTL`.
3. **18-Compound Geroprotector Anti-Backfire Pareto Frontier (`086SvDp2`):** Live non-dominance recomputation isolates **4 Pareto-optimal compounds** (`lithium` Net +4.7516, `memantine` Net +3.8592, `minocycline` Net +3.1958, `parthenolide` Net +3.1275), with `sulforaphane` (+3.5960) and `riluzole` (+3.3508) immediately adjacent. In sharp contrast, **all mTOR inhibitors (`sirolimus` penalty 1.0082, `everolimus` 0.9610, `torin-1` 1.2894) trigger the high-backfire flag ($\ge 0.90$)**.
4. **Live OpenFDA FAERS Element-Wise True-PS Audit (8/8 Clinical Drugs, `n = 207` True-PS Reports):** Every candidate was queried live against `https://api.fda.gov/drug/event.json` (`limit=50`) with strict Python element-wise `drugcharacterization == "1"` (Primary Suspect) attribution:

| Clinical Compound | Total FAERS Hits | True-PS Reports (/50) | True-PS Share | True-PS NeuroPsych AEs (Rate) | Serious True-PS | Top True-PS MedDRA Preferred Terms |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `LITHIUM` | 44,405 | 13 | 26.0% | 4 (30.8%) | 5 | Drug ineffective (3); ADL impaired (2); Fatigue (2); Nausea (2) |
| `MEMANTINE` | 17,440 | 16 | 32.0% | 7 (43.8%) | 16 | Convulsion (3); Blood CPK increased (2); Confusional state (2) |
| `RILUZOLE` | 1,901 | 33 | 66.0% | 8 (24.2%) | 33 | Death (12); Intentional overdose (4); Aplastic anaemia (3) |
| `MINOCYCLINE` | 18,588 | 13 | 26.0% | 3 (23.1%) | 11 | Diarrhoea (2); Drug hypersensitivity (2); Headache (2) |
| `ACETYLCYSTEINE` | 11,161 | 47 | 94.0% | 0 (0.0%) | 46 | Nephropathy toxic (45); Acute pulmonary oedema (1) |
| `METFORMIN` | 439,326 | 7 | 14.0% | 0 (0.0%) | 6 | Maternal exposure during pregnancy (5); Off label use (5) |
| `SIROLIMUS` | 14,410 | 36 | 72.0% | 1 (2.8%) | 36 | Febrile neutropenia (6); Off label use (6); Renal impairment (5); TMA (5) |
| `EVEROLIMUS` | 17,611 | 42 | 84.0% | 12 (28.6%) | 41 | Fatigue (9); Weight decreased (7); Mouth ulceration (6); Nausea (6) |

The live FAERS True-PS audit independently reinforces the transcriptomic backfire screen: **mTOR inhibitors (`sirolimus` 36/36 serious, `everolimus` 41/42 serious with 28.6% neuropsychiatric/fatigue AEs) carry steep systemic toxicity**, whereas `lithium` (5/13 serious) and `minocycline` (11/13 serious, 23.1% neuropsychiatric) show more manageable real-world profiles, and `memantine` warrants seizure/confusion monitoring in psychiatric repurposing.

## Arm 5 — `086SvE_v8_DenseLD_GReX_Extra3p21`: Dense-LD `chr3p21` & `MHC 6p21` + Extra-`3p21` Redox-Chromatin

1. **True GReX Covariance LD Reduces Kriging Discrepancy by -57.2%:** Replacing Tag-SNP LD (`v4`, max coupled $\varepsilon_{\text{op}} = 1.0445$) with true multi-SNP GReX weight covariance LD ($W^T R_{1000G} W$, `v7/v8`) cuts max coupled Kriging $\varepsilon_{\text{op}}$ to **`0.4474`** (-57.2%).
2. **34-Gene Dense-LD Multi-Omic Prioritization:** Four genes achieve **`TIER1_MULTIEVIDENCE_CAUSAL`** (`NEK4` 6.445, `SEMA3F` 6.226, `SPCS1` 5.698 in `chr3p21`; `BAG6` 4.736 in `MHC 6p21`), followed by three **`TIER1B_NEAR_THRESHOLD_CAUSAL`** genes (`GLYCTK` 5.300, `HLA-DMB` 5.057, and 1 additional MHC/3p21 gene), 12 Tier 2 brain-DE-supported, 6 Tier 3 genetic-pleiotropic, and 9 Tier 4 LD-passenger/null genes.
3. **Extra-`chr3p21` Redox-Chromatin Falsification (`086SvEp2`):** Broad extra-`chr3p21` redox-chromatin polygenic enrichment is falsified at FDR < 0.05 (`Gate_P2_Target_Redox_Chromatin = NULL_AT_FDR05`), isolating locus-specific candidates across 77 audited cis-genes at `EP300` (`22q13.2`), `GPX4` (`19p13.3`), and `SOD2` (`6q25.3`). `Gate_4_DenseLD_CisColoc_v7` (`PENDING_EQTL_FETCH_EMPTY`) and `Gate_P6_Direct_TRS` (`UNRESOLVED_NO_DIRECT_CASE_CASE_GWAS`) remain transparently locked.

## Packaged Archive & Reproducibility Manifest

All upgraded scripts, 25 freshly recomputed CSV/JSON result files and SHA-256 `ENTER-EXECUTION-WITNESS/1.0` witnesses, 5 publication-grade 300-DPI figures + stitched contact sheet, the dual-mode `pytest` suite (`10/10 PASS`), the unified AST-verified Colab notebook (`086S_EnterTWAS_vNext.ipynb`), and this Master Summary are packaged inside `Study_086S_vNext_Upgraded_Scripts_and_Results.zip` and uploaded to Google Drive (`086_PsyDx_Rerun`).
