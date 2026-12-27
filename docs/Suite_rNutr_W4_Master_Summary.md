# Programme EC-2026 Wave-4 (`rNutr301–rNutr400`) & Unified 401-Study rNutr Master Atlas (`rNutr000–rNutr400`) — Detailed Summary

**Protocol:** ENTER-SIS 4.4 + ENTER-KIS 2.0 (`PUBLIC_DATA_ONLY = True`, `CONTROLLED_ACCESS_DATA = False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = False`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`)  
**Algorithm Stack:** All 11/11 packages from `cheungngo/enter-genomics` (`enter_core 2.1.0`, `cgr_enter 8.1.0`, `enter_cell 0.1.0`, `enter_spatial 0.1.0`, `enter_coloc 3.1.0`, `enter_mr 1.0.0`, `enter_twas 3.1.0`, `enter_ldsc 3.0.0`, `enter_magma 3.0.0`, `enter_fmap 0.1.0`, `enter_prs 0.1.0`)  
**Epistemic Grounding:** `cheungngo/enter-conjectures v120.0.0` (2,527 studies across 106 suites, **0 ID collisions** across `rNutr000–rNutr400`)  
**Verification Gate:** **16 / 16 PASS** in dual-mode `python3 -m pytest` and `python3 -O -m pytest`; **0 AST silent-coercion violations** (`cgr_enter.lint_file`) on both runner and test suite; strict RFC-8259 JSON across all 100 Wave-4 study manifests.

---

## 1. Executive Headline Metrics

| Metric | Wave-4 (`rNutr301–rNutr400`) | Unified Waves 1–4 (`rNutr000–rNutr400`) |
| --- | ---: | ---: |
| **Completed Studies (`S1_GOLD × Tier A+`)** | **100 / 100** | **401 / 401** |
| **Suite-Wide BH FDR < 0.05 Supported** | **78 / 100** (22 null/bounded preserved) | **342 / 401** (85.3%) |
| **Mean Calibrated ENTER-KIS 2.0 Posterior** | **0.9962** | — |
| **Hydrated Human GEO Cohorts** | **60** (51 full-panel matrices) | **166** cumulative |
| **CDC NHANES 2017–2023 `.XPT` Survey Files** | **28** (`_L`, `P_`, `_J` cycles) | **28** |
| **Live Remote-Tabix EBI R8 × FinnGen R12 Triplets** | **78** (1,000–3,500 SNPs/locus) | **296** cumulative |
| **100 Real Cross-Chromosome Empirical Pure Nulls** | **FPR@0.80 = 0.0100** (1/100; med `PP.H4 = 0.00263`) | Gate `<= 0.02` PASS |
| **3D Structural Pocket Permutation Atlas** | **16 AlphaFold v6 + 6 RCSB PDB** co-structures | — |
| **Ensembl 1000G 5-Ancestry Selection Atlas** | **8 loci** (`AFR/AMR/EAS/EUR/SAS`) | — |
| **OpenFDA CAERS / FAERS Surveillance** | **13 agents** (12 CAERS + Warfarin FAERS) | — |
| **802-Claim 4-Wave LOWO-CV** | **Brier = 0.07628**, **AUROC = 0.9574**, **ECE = 0.09109** | 4 waves, 802 claims |
| **802-Claim 40-Track LOTO-CV** | **Brier = 0.07470**, **AUROC = 0.9582**, **ECE = 0.10100** | 40 tracks, 802 claims |
| **802-Claim Paralog-Blocked LOGFO-CV** | **Brier = 0.07528**, **AUROC = 0.9576**, **ECE = 0.10343** | 177 gene families |
| **40-Bridge Prospective LINK-19 Benchmark** | **P@10 = 60.0%**, **Overall = 42.5%** | 40 held-out gene pairs |
| **Unified SQLite FTS5 + GraphML Master KG** | **734 nodes**, **1,140 edges**, **401 FTS5 studies** | **0 ID collisions** |

---

## 2. Track-by-Track Empirical Synthesis (Tracks 31–40)

1. **Track 31 (`rNutr301–rNutr310`) — Ribosome Profiling (Ribo-seq), uORF/Codon Gates & Long-Lived Protein Turnover**:
   - Separated translational efficiency (`MTOR/5'TOP`, `GCN2/ATF4` uORF bypass, `EEFSEC` SECIS UGA recoding, `ACO1/IRP1` 5'-IRE vs 3'-IRE polarity) from steady-state mRNA abundance across hydrated human cohorts (`GSE312196`, `GSE334076`, `GSE273041`, `GSE328629`).
   - Verified `GPX4 ↔ SELENOP` strong co-expression in human articular chondrocytes (`GSE334076`, Spearman `r = 0.9071, p = 9.91e-10`) and `SIRT5 ↔ EIF5A` hypusination coupling (`GSE328629`, `r = 0.6677, p = 4.71e-3`).
2. **Track 32 (`rNutr311–rNutr320`) — Chemosensory Receptors (`TAS1R/TAS2R`), Non-Nutritive Sweeteners & Enteroendocrine GLP-1/FGF21**:
   - Audited physiological vs supraphysiological sweetener dose firewalls (`GSE285905`, `GSE293266`, `GSE315127`) alongside 10 non-nutritive sweeteners in OpenFDA CAERS (`ASPARTAME` ROR `1.822`, `SUCRALOSE` ROR `5.460`, `STEVIA` ROR `3.154`, `ERYTHRITOL` ROR `1.025`, `ALLULOSE` ROR `7.899`, `MONK FRUIT` ROR `0.301`).
   - Structurally confirmed `TAS1R2` Venus-flytrap sweet agonist pocket as `ORDERED_POCKET_LOCK` (`pLDDT 94.07 vs 85.51`, `Δ = +8.56, p = 0.001`) while `FGF21` C-terminal KLB docking tail is `IDR_EXPECTED` (`pLDDT 59.43 vs 79.02`, `Δ = -19.59, p = 0.001`).
3. **Track 33 (`rNutr321–rNutr330`) — CDC NHANES 2017–2023 Real Survey-Weighted Phenomics & Biotype Falsification**:
   - **`rNutr321` / `rNutr330` (Metabolic Biotype Falsification & Out-of-Cycle Generalization)**: Trained on `2017–2020 P_` (`n = 3,990`) and evaluated out-of-cycle on `2021–2023 _L` (`n = 3,118`). Discrete K-means biotypes failed cluster separation (`max silhouette = 0.3116 < 0.45`) and lost out-of-cycle to continuous manifolds (`Brier = 0.20561` vs `0.22520`, `AUROC = 0.7166`, `ECE = 0.04917`, `biotypes_falsified = True`).
   - **`rNutr322` (Goldberg EI:BMR < 0.90 Recall-Bias Firewall, `n = 2,511`)**: `22.62%` (`568/2,511`) were implausible under-reporters; excluding them shifted the sugar–HOMA-IR correlation by **`+204.4%`** (`r = 0.0281` → `r = 0.0857, p = 1e-6`).
   - **`rNutr323` (25(OH)D Non-Linear Spline Saturation, `n = 3,158`)**: Significant inverse HOMA-IR correlation at `<= 75 nmol/L` (`n = 1,542, r = -0.1110, p = 1.24e-5`), flattening to non-significant above `75 nmol/L` (`n = 1,616, r = -0.0379, p = 0.128`).
   - **`rNutr324` (DHFR Saturation & UMFA Spike, `n = 1,670`)**: Folic acid `> 400 mcg/d` (`n = 989` vs `681`) spiked median unmetabolized folic acid (UMFA) **1.212×** (`1.46` → `1.77 nmol/L, p = 6.84e-9`).
   - **`rNutr325` (BRINDA hsCRP-Adjusted Iron Deficiency in Obesity, `n = 1,302`, `BMI >= 30 n = 520`)**: `log(hsCRP)` inflated ferritin (`slope = 0.1297, p = 6.32e-11`); raw iron deficiency (`12.50%`) rose to **`18.85%`** post-BRINDA (`+6.35 pp` masked deficiency).
   - **`rNutr328` (Erythrocyte-Lifespan HbA1c Glycation Gap, `n = 743`)**: Lower `log(ferritin)` (`r = -0.1224, p = 8.28e-4`) and RBC folate (`r = -0.1118`) elevated HbA1c relative to fasting glucose independent of insulin resistance.
   - **`rNutr329` (Menopausal Urate Inflection, `n = 8,253`)**: Female serum urate jumped **`+0.772 mg/dL`** post-menopause (`4.447` → `5.219 mg/dL, p = 5.28e-77`).
4. **Track 34 (`rNutr331–rNutr340`) — Endo-Lysosomal FLCN–TFEB, Autophagy Flux, Plasmalogens & FOXRED2 ERAD**:
   - Structurally verified `TFEB` Ser211/bHLH CLEAR-box (`ΔpLDDT = +27.50, p = 0.001`) and `FLCN` Arg164 RagC/D GAP core (`ΔpLDDT = +11.36, p = 0.003`) as `ORDERED_POCKET_LOCK`.
   - Live Tabix colocalization surfaced `rNutr339 AZIN1 (BluePrint_Monocyte) × T2D` (`PP.H4 = 0.1826, SNPs = 1,825`) and `rNutr334 FOXRED2 (ROSMAP_Brain_DLPFC) × T2D` (`PP.H4 = 0.0690, TWAS_Z = -2.75, SNPs = 1,739`).
5. **Track 35 (`rNutr341–rNutr350`) — Antiviral & Vaccine Nutritional Immunogenomics (`OAS1–RNASEL`, Trained Immunity & XCI)**:
   - Live Tabix top Wave-4 colocalization: `rNutr348 IL7R (BluePrint_TCell) × E4_HYTHY_AI_STRICT` (`PP.H4 = 0.2094, SNPs = 1,686, TWAS_Z = -4.18`).
   - Structurally locked `OAS1` (`PDB 4JND`, `3,627` atoms, `ΔpLDDT = +7.53, p = 0.031`) and verified `OAS1 ↔ RNASEL` co-regulation in `GSE320554` (`r = 0.3496, p = 9.09e-5`).
6. **Track 36 (`rNutr351–rNutr360`) — Osteo-Articular, Vitamin K2 (`VKORC1/GGCX/MGP`), Ascorbate Collagen & OA Ferroptosis**:
   - Confirmed `VKORC1 ↔ GGCX` vascular coupling (`GSE358156`, `r = 0.8364, p = 2.32e-6`) and `P4HA1 ↔ COL1A1` (`GSE339167`, `r = 0.5565, p = 0.048`), plus `rNutr355 SOST (HipSci_iPSC) × M13_OSTEOPOROSIS` (`PP.H4 = 0.0679, SNPs = 1,219`).
   - Audited OpenFDA FAERS Warfarin (`135,052` reports; ROR `1.694`) vs CAERS Vitamin K2 (`57` reports; ROR `1.025`) and Collagen (`483` reports; ROR `2.391`), and NHANES `DXXFEM_J` femoral-neck BMD (`n = 2,125`, `Ca >= 800 mg/d n = 1,004`).
7. **Track 37 (`rNutr361–rNutr370`) — Maternal-Fetal Placental Transport (`MFSD2A/PEMT`), Human Milk (`FUT2`), PCOS & Preconception Co-Deficiency**:
   - Anchored `MFSD2A` Na+/LPC-DHA symport (`PDB 7N98`, `3,625` atoms) and `FUT2` `rs601338` 5-ancestry secretor divergence (`EAS = 0.996` vs `AFR = 0.491`, `Fst = 0.1408`).
   - In NHANES reproductive-age females (`18–44y, n = 1,140`, `rNutr370`), iron deficiency (`14.04%`), suboptimal folate (`91.84%`), and vitamin D deficiency (`29.74%`) co-occurred with **Iron × VitD OR = `1.818` (`p = 7.75e-4`)**.
8. **Track 38 (`rNutr371–rNutr380`) — Ketogenesis (`BDH1`), Living Surgical Biopsy Firewall (`GSE328351`) & Neuro-Metabolic Transport**:
   - `BDH1` Rossmann/BHB catalytic triad locked at `pLDDT 97.69 vs 85.06` (`Δ = +12.64, p = 0.001`), while `GSE328351` living surgical human DLPFC isolated true metabolic transport from postmortem agonal hypoxia (`TENS-RNUTR-W4-017`).
9. **Track 39 (`rNutr381–rNutr390`) — Clonal Hematopoiesis (`TET2`/Ascorbate), Neolithic Iron (`HFE`) & 5-Ancestry Evolutionary Sweeps**:
   - `TET2` (`PDB 4TVJ`, `5,958` atoms) showed the strongest structural pocket lock in Wave-4 (`pLDDT 97.99 vs 45.88`, `Δ = +52.10, p = 0.001`).
   - Ensembl 1000G 5-ancestry atlas quantified extreme intercontinental selection sweeps at `HFE rs1800562` (`Fst = 0.9208`), `ALDH2 rs671` (`Fst = 0.8725`), `LCT/MCM6 rs4988235` (`Fst = 0.5310`, `Δ = 0.9728`), `FGF21 rs838133` (`Fst = 0.3633`), and `FADS1 rs174547` (`Fst = 0.2293`), contrasted against `TAS2R38 rs713598` balancing selection (`Fst = 0.0614`).
10. **Track 40 (`rNutr391–rNutr400`) — Dual-Backfire Pareto Firewall, 100 Cross-Chr Nulls, 20 KIS 2.0 Contradictions, 40-Bridge LINK-19 & 401-Study Master Synthesis**:
    - `cgr-v2` Dual-Backfire Pareto identified 4 Pareto-optimal interventions (`VitaminC_TET2_CHIP` net `+0.7725`, `Delphinidin_VSMC` `+0.6750`, `Lutein_AntiTh1` `+0.6375`, `BHB_Ketogenic_Dopaminergic` `+0.6200`) and triggered hard backfire rejections on environmental toxicants `TPhP` (`-1.0800`) and `PFAS` (`-0.9550`).
    - Unified all 401 studies (`rNutr000–rNutr400`) into `rNutr_Unified_401_KG.sqlite` (734 nodes, 1,140 edges, 401 FTS5-indexed studies) and `.graphml`.

---

## 3. Reproducible Archive Inventory (`rNutr_W4_301_400_Results.zip`)

- `rNutr_W4_301_400_Master_Results.json` — Master governance, metrics, NHANES highlights, and unified 401-study summary.
- `MISSINGNESS_LEDGER_rNutr_W4.json` — Explicit `bot_MISS` missingness ledger (`missing_as_zero = False`, zero silent imputations).
- `SHA256_MANIFEST_rNutr_W4.json` — Cryptographic SHA-256 checksums for every file in the archive.
- `studies/rNutr301.json` … `studies/rNutr400.json` — All 100 individual strict RFC-8259 study manifests.
- `tables/` — 11 publication-grade CSV tables (Master Summary, NHANES Phenomics, 78 Tabix Triplets, 100 Cross-Chr Nulls, 16 AlphaFold6 + 6 PDB Pockets, 8-Locus 1000G Fst Atlas, 13-Agent OpenFDA CAERS/FAERS, Dual-Backfire Pareto, 20 KIS 2.0 Contradictions, 40-Bridge LINK-19, 802-Claim Grouped CV).
- `figures/` — 8 publication-grade 300-DPI PNG figures (`Fig1`–`Fig8`).
- `knowledge_graph/` — `rNutr_Unified_401_KG.sqlite` (FTS5) + `rNutr_Unified_401_KG.graphml`.
- `scripts/run_rnutr_w4_301_400.py` & `tests/test_rnutr_w4_suite.py` — 0-AST-violation runner and 16-test dual-mode (`-O`-safe) pytest suite.
- `rNutr_W4_301_400_Pipeline.ipynb` & `rNutr_W4_301_400_Detailed_Summary.md` — Executed Jupyter notebook and full summary report.
