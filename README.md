# `enter-conjectures` — Programme EC-2026 (`v3.1.0`)

**72-Study Open-Access Ageing, Longevity & Proteostasis Genomics Repository (`108Bv`, `108Cv`, `108Dv`, `108F`)**

[![Version](https://img.shields.io/badge/version-3.1.0-blue.svg)](#)
[![Studies](https://img.shields.io/badge/studies-72%20across%204%20suites-brightgreen.svg)](#)
[![Governance](https://img.shields.io/badge/governance-ENTER--SIS%204.1-purple.svg)](#)
[![License](https://img.shields.io/badge/license-MIT-lightgrey.svg)](LICENSE)

`enter-conjectures` is the unified, reproducible research repository for **Programme EC-2026**, translating ageing-adjacent molecular hypotheses from Anthropic's *Claude Conjectures* (Catalog I: *Genome Gazing*) into falsifiable human multi-omics, mass-spectrometry proteomics, direct metabolomics, single-cell/single-nucleus, 3D Hi-C chromatin, clinical RCT, comparative-genomics, and epigenetic studies using **100% open-access public data** under the **ENTER-SIS 4.0 / 4.1** statistical governance contract:

- **Zero synthetic or fabricated observations** (`PUBLIC_DATA_ONLY=true`, `CONTROLLED_ACCESS_DATA=false`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`).
- **Explicit boundary provenance** (`bot_MISS != 0.0` — unavailable raw modalities are logged as explicit `bot_MISS[...]` tokens and never zero-imputed).
- **Donor-level inference & zero-leakage validation** (pseudobulk donor contrasts, exact sign-flip paired permutations, TOST equivalence testing, Pagel's $\lambda$ MLE PGLS, and strictly nested inner-CV preprocessing).
- **End-to-end cryptographic verification** (SHA-256 manifests across all 4 suites, verified offline by `pytest`).

---

## Programme Architecture (4 Suites · 72 Studies)

| Suite | Studies | Generation / Focus | Primary Public Modalities & Cohorts | Status & Cryptographic Provenance |
| :--- | :---: | :--- | :--- | :--- |
| **Suite `108B`** (`108BvA`–`108BvL`) | 12 | **Gen-1 Discovery**: SRL muscle ageing, amphibian BRCA1 loss, DNA repair, centenarian checkpoints, polyamine/NAD/CCT/TPE-OLD modules | GEO RNA-seq/microarray (`GSE97084`, `GSE268487`, `GSE268218`, `GSE276957`, `GSE65515`), Ensembl/NCBI Compara, AnAge | **12/12 LIVE** · 34 SHA-256 files (`results/SHA256_MANIFEST.json`) |
| **Suite `108Cv`** (`108CvA`–`108CvT`) | 20 | **Gen-2 Atlas & Multi-Tissue Replication**: 30-module human ageing atlas, 15 protein complexes, exercise reversal, epigenetic memory, familial longevity | `GSE164471` (GESTALT), `GSE157585` (MASTERS), `GSE268218`, `GSE276957` (EPICv2), `GSE113957`, Leiden Longevity | **20/20 LIVE** · 72 SHA-256 files · 6 v2.1 live-recomputed audit fixes |
| **Suite `108Dv`** (`108DvA`–`108DvT`) | 20 | **Gen-3 Single-Cell, Proteomics, Metabolomics, 49-Tissue GTEx, Hi-C & PGLS**: Myonuclei deconvolution, complex stoichiometry, Master Athletes, direct LC-MS NAD+, 4-pop sarcopenia, Ribo-seq TE, Hi-C TPE-OLD, remediated centenarian DNAm, 6-mammal liver PGLS, clock transportability, Atlas 3.0 | 152,403-cell Muscle Atlas, `PXD011967` ($n=58$), `PXD021652` ($n=24$), `GSE51518`, GTEx v8 (49 tissues), `GSE129643`, `GSE28422`, `GSE268218`, Janssens 2022 LC-MS, `GSE111006/10/16`+`GSE167186`, `GSE227766`, `GSE41714`, `GSE268486/7`, `GSE109700`, `GSE157007`, `GSE276957`, `GSE227359`, `GSE226189` | **20/20 LIVE** · **64 SHA-256 files + 4 figures** (`results/108Dv/SHA256_MANIFEST_108Dv.json`) · 5 explicit `bot_MISS` boundaries · 7 v3.0–v3.1 audit fixes (`D1`–`D7`) |
| **Suite `108F`** (`108FvA`–`108FvT`) | 20 | **Gen-4 Clinical RCT Falsification, Isoform, Proteomics & Target Adjudication**: Metformin × Exercise RCT (`MASTERS`, `MILES`), fiber-type proteomics, nuclear envelope, Ribo-seq TE, physical-function CV, final A+–D/M ranking | `PXD011967`, `PXD021652`, `GSE143704`, `GSE157585` (MASTERS), `GSE104815` (MILES), `GSE109700`, `GSE268487`, `GSE132007/8`, `GSE164471`, `GSE8479` | **20/20 LIVE** · 52 SHA-256 files + 3 figures (`results/108F/SHA256_MANIFEST_108F.json`) · 4 v3.0 live-recomputed audit fixes (`F1`–`F4`) |

---

## Executive Scientific Synthesis (Across All 72 Studies)

### Tier 1 — Replicated, Cross-Modal, Clinically Actionable Targets (`Grade A+` & `Grade A`)

1. **Nuclear Lamina & Nuclear Pore Complex Ageing (`A08`) — Grade A+ (`SUPPORTED`)**
   - **Proteomic Ageing Surge (`108DvB` / `108FvG`)**: In human skeletal muscle proteomics (`PXD011967`, $n=58$, ages 22–87y), nuclear lamina ($r = +0.67, p = 1.1 \times 10^{-8}$) and nuclear pore ($r = +0.60, p = 7.1 \times 10^{-7}$) proteins accumulate strongly with age.
   - **Lifelong & Short-Term Exercise Reversal (`108DvC` / `108FvG` / `108FvQ`)**: Reversed in octogenarian Master Athletes (`PXD021652`: Pore $g = -2.06, p = 3.0 \times 10^{-5}$; Lamina $g = -0.99, p = 0.020$) and by 14-week resistance training in MASTERS Placebo (`GSE157585`: $d_z = -0.74, \text{FDR} = 0.0035$).
   - **Quiescence-Independent Senescence Control (`108FvH`, v3.0 live recomputation)**: Survives strict senescence-vs-quiescence falsification in `GSE268487` (`A08_Nuclear_Lamina` $g = -3.29, \text{FDR} = 0.018$; `A29_Chromatin_Maintenance` $g = -9.08, \text{FDR} = 8.0 \times 10^{-4}$).
   - **Top Physical-Function Predictor (`108FvR`)**: `Nuclear_Lamina_Pore` achieves the highest leakage-free CV discrimination between octogenarian Master Athletes and non-athletes ($\text{OOF AUC} = 0.826$, 95% CI $0.622\text{–}0.977$).

2. **Mitochondrial OXPHOS, ATP Synthase Abundance & Direct Muscle `NAD+` (`A16` / `A09`) — Grade A+ in Atlas 3.0 (`108DvT`) & Grade A in Clinical Adjudication (`108FvT`)**
   - **Multi-Omics Convergence (`108DvB` / `108DvC` / `108DvJ` / `108DvK` / `108FvA`)**: In `108DvC` (`PXD021652`), mitochondrial complexes are strongly preserved in octogenarian Master Athletes (mean abundance $g = +1.30$; Complex I $g = +1.40$, Complex II $g = +1.59$, Complex IV $g = +1.49$, ATP Synthase $g = +1.29$, all $\text{FDR} \le 0.025$). In `108DvJ` (Janssens *Nature Aging* 2022, 136 direct LC-MS muscle metabolites), direct **`NAD+`** declines in normal ageing ($\log_2\text{FC} = -1.273, p = 0.0114$) and rebounds in exercise-trained older adults ($\log_2\text{FC} = +0.796, p = 0.077$), converging with 4-population sarcopenia meta-analysis (`108DvK`: pooled `A16_OXPHOS` $g = -0.39$) and MASTERS Placebo resistance training (`GSE157585`: OXPHOS $d_z = +0.69, \text{FDR} = 0.0040$).
   - **Critical Mechanistic Distinction (`108DvB` / `108FvA`)**: Widespread *silent proteomic uncoupling* is falsified — `0/13` complexes in `108DvB` show FDR<0.05 subunit-imbalance increases (`0` strict TOST-stable Category I silent uncoupling vs `5/13` FDR<0.05 mean abundance shifts), and ATP Synthase residual imbalance is null with age ($p = 0.711$) and in Master Athletes ($p = 0.9999$).

3. **Pan-Tissue Cellular Senescence (`A28`) — Sole Pan-Tissue Universal Module in GTEx v8 (`108DvF`, Grade A)**
   - Across **49 eligible GTEx v8 human tissues** ($\ge 80$ donors/tissue, sex + RIN adjusted), `A28_Cellular_Senescence` is the **only** module among 30 passing all 5 strict universality criteria (`89.8%` directional concordance, random-effects $q = 1.29 \times 10^{-23}$).

### Tier 2 — Falsified or Negative Hypotheses (`Grade D`)

4. **Bulk Muscle Genome-Maintenance Ageing Is Composition-Driven (`108DvA`)**: Inside mature myonuclei of the 152,403-cell Human Muscle Ageing Cell Atlas, `M02_Replication_Fidelity` ($g = +0.18, p = 0.732$) and `M03_Chromosome_Structure` ($g = -0.19, p = 0.711$) are null (`COMPOSITION_OR_NULL_IN_MYONUCLEI`).
5. **Metformin as an Exercise Mimetic in Ageing Muscle (`108FvE` / `108FvF`) — Grade D (`CONFLICTING`)**: In MASTERS (`GSE157585`), metformin blunted resistance-training induction of OXPHOS, nuclear lamina, SR calcium, and TFEB with opposite-direction drug × exercise interactions for `Spliceosome_Core` ($p = 0.023$) and `CCT_TRiC` ($p = 0.042$). In MILES (`GSE104815`), metformin reduced adipose OXPHOS ($d_z = -0.70, p = 0.022$) and skeletal muscle SR calcium ($d_z = -0.85, p = 0.0096$).
6. **CCT/TRiC Chaperonin Collapse in Skeletal Muscle (`108BvH` / `108DvB` / `108FvB`) — Grade D**: Confirmed null in octogenarian muscle proteomics (`PXD021652` $g = -0.156, p = 0.697$) and below the 80% pan-tissue concordance bar in GTEx v8 (`108DvF`: `69.4%`).

### Tier 3 — Remediated, Context-Specific & Mechanistically Refined Axes (`Grade B`, `Grade C`, `Grade M`)

- **Myoblast Calcium-Handling Epigenetic Trajectories (`108DvI`, v3.1.0 live recomputation)**: After fixing the `GSE268218` Young/Old age parser and S11 annotation (`0 Unknown` across `660` CpGs), `Age × Time` differentiation interaction identifies **`1/660` CpGs FDR<0.05** (`34` nominal $p < 0.05$; `ATP2A2 = 5` nominal), led by the core store-operated calcium entry / excitation–contraction triad: **`STIM1`** (`cg16105258`, $\beta = +0.186, p = 3.99 \times 10^{-7}, q = 2.63 \times 10^{-4}$), **`ATP2A2`** (`cg25593258`, $q = 0.0628$), **`ORAI1`** (`cg16973694`, $q = 0.0719$), **`JPH2`** (`cg17423264`, $q = 0.0719$), and **`CACNA1S`** (`cg13362272`, $q = 0.0783$).
- **Remediated Centenarian Immune Checkpoint Methylation (`108DvQ`, v3.1.0 live recomputation)**: Fixing `9` misclassified `108CvO` labels (`16` verified Centenarians $\ge 100$y vs `9` $<100$y) and restoring all `290/290` CpG gene symbols yields **`5/290` FDR<0.05 CpGs**: `PDCD1` (`cg07281781`, $q = 0.0114$), `NFKB1` (`cg21583111`, $q = 0.0119$), `TCF7` (`cg06175418`, $q = 0.0223$), `CD28` (`cg20725586`, $q = 0.0287$), and `LAG3` (`cg01820374`, $q = 0.0287$).
- **3D Hi-C Chromatin & TPE-OLD (`108DvN`)**: Across `20,489` matched autosomal genes (`GSE268486` 25 kb CALDER2 Hi-C + `GSE268487` RNA-seq), the 1–5 Mb chromosome-end senescence expression effect not only survives but strengthens after Hi-C compartment and gene-density adjustment ($\beta = +0.145, p = 0.0119 \rightarrow \beta = +0.203, p = 5.08 \times 10^{-4}$).
- **SRL Isoform Ratio (`108DvG` / `108FvO`–`P`)**: In `GSE129643` (`n=53` Salmon transcript quant), `R_SRL` = `0.960` is invariant with age ($\beta = -0.0023/\text{dec}, p = 0.639$), matching `GSE164471` (`108FvO`, $p = 0.423$).
- **Transcriptomic Clock Cross-Cohort Failure (`108DvS`)**: Strictly nested inner-CV across 10 models (`D0`–`D9`) × 4 tracks shows severe zero-shot platform-shift collapse on `GSE226189` (`D2 RawMean` $R^2 = -11.62$, $\text{MAE} = 61.8$y; `D3 WithinSampleRanks` $R^2 = -151.40$, $\rho = +0.07$; longitudinal `GSE51518` directional accuracy = `30%`).

---

## Suite `108Dv` Complete 20-Study Results (`108DvA`–`108DvT`, v3.1.0)

| Study | Status | Primary Live Finding (`results/108Dv/studies/`) |
| :--- | :--- | :--- |
| **108DvA** | `COMPLETED_LIVE` | MACA (152,403 cells/nuclei): Myonuclei `M02` $g = +0.18$ ($p = 0.732$), `M03` $g = -0.19$ ($p = 0.711$) $\rightarrow$ `COMPOSITION_OR_NULL_IN_MYONUCLEI`. |
| **108DvB** | `COMPLETED_LIVE` | `eLife 49874` / `PXD011967` ($n=58$): `0/13` complexes FDR<0.05 imbalance increase (`0` TOST-stable silent), `5/13` FDR<0.05 mean abundance shifts. |
| **108DvC** | `COMPLETED_LIVE` | `eLife 74335` / `PXD021652` (12 MA vs 12 NA): Proteome-wide anti-ageing preservation ($\rho = -0.135, p = 3.83 \times 10^{-17}$); mito complex abundance $g = +1.30$. |
| **108DvD** | `COMPLETED_LIVE` | `GSE51518` ($n=10$ pairs, $+15.7$y): `4/30` nominal (`0` FDR<0.05); `A02 BER` $d_z = +1.14$ (exact $p = 0.00977$); discordant with cross-sectional `GSE113957` ($\rho = -0.466$). |
| **108DvE** | `COMPLETED_LIVE` | 4-cohort validation (`GSE55118`, `GSE131938`, `GSE51518`, `GSE130973` scRNA): `A02 BER` prolif-adj $\beta = -0.062/\text{dec}$ ($p = 0.0489, q = 0.343$) $\rightarrow$ `NOMINAL_TREND_ONLY`. |
| **108DvF** | `COMPLETED_LIVE` | GTEx v8 (49 tissues, sex+RIN adj): **`1/30`** passes all 5 universality criteria (`A28_Cellular_Senescence`, `89.8%` concordance, $q = 1.29 \times 10^{-23}$); `A19 CCT` `69.4%`. |
| **108DvG** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE129643` ($n=53$ Salmon): 3 `SRL` transcripts; mean `R_SRL = 0.960` ($\beta = -0.0023/\text{dec}, p = 0.639$); `bot_MISS[GSE97084_RAW_SRA_JUNCTION_READS]`. |
| **108DvH** | `COMPLETED_LIVE` | `GSE28422` (110 biopsies, 28 paired subjects): Acute 4h vs chronic 12wk timescales separated (`A28` acute $d_z = -0.09$, chronic $d_z = +0.30$; `A16` chronic $d_z = -0.18$). |
| **108DvI** | `COMPLETED_LIVE` | **v3.1.0 upgraded** `GSE268218` (37 cell samples, 0h/72h/7d/10d, 660/660 mapped): **`1/660` FDR<0.05** (`STIM1` $q = 2.63 \times 10^{-4}$; `34` nominal; `ATP2A2 = 5` nominal). |
| **108DvJ** | `COMPLETED_LIVE` | Janssens *Nature Aging* 2022 (136 LC-MS muscle metabolites): Direct **`NAD+`** Normal vs Young $\log_2\text{FC} = -1.273$ ($p = 0.0114$), Trained vs Normal $+0.796$ ($p = 0.077$). |
| **108DvK** | `COMPLETED_LIVE` | 4-pop sarcopenia meta (`GSE111006/10/16`, `GSE167186`): `A16 OXPHOS` $g = -0.39$ ($q = 0.342, I^2 = 54\%$), `A15 MitoRNA` $g = -0.31$ (OXPHOS-adj $p = 0.764$). |
| **108DvL** | `COMPLETED_LIVE` | `GSE227766` Ribo-seq ($n=27$): `A14 Hypusination` Sen vs Qui $\Delta\text{TE} = -0.470$ ($p = 0.0207$), Sen vs Cyc $+0.247$ ($p = 0.239$); `EIF5A` $-0.273$. |
| **108DvM** | `COMPLETED_LIVE` | `GSE41714` ($n=12$ timepoints): `A12 Polyamine` ($\rho = +0.22, t_{50} = 14.7$d) vs `A27 Proliferation` ($\rho = -0.58, t_{50} = 2.5$d) $\rightarrow$ `FOLLOWS_PROLIFERATION_DROP`. |
| **108DvN** | `COMPLETED_LIVE` | `GSE268486` Hi-C + `GSE268487` (20,489 genes): 1–5 Mb TPE-OLD persists & strengthens after Hi-C CALDER2 + density adj ($\beta = +0.203, p = 5.08 \times 10^{-4}$). |
| **108DvO** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE109700` LF1 deep senescence: `A29 Chromatin` $g = -34.11$, ISG/TE-sensor $g = +3.71$, $r = -0.768$ ($p = 0.0157$); `bot_MISS[DIRECT_REPEATMASKER_TE_BAM_QUANTIFICATION]`. |
| **108DvP** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE157007` donor-level PBMC scRNA (17 matched donors): `0` Old-vs-Young and `0` Frail-vs-Old FDR<0.05 contrasts; `bot_MISS[RIKEN_SC2018_SERVER_UNREACHABLE]`. |
| **108DvQ** | `COMPLETED_LIVE_REMEDIATED` | **v3.1.0 upgraded** `GSE276957` (16 $\ge 100$y vs 9 $<100$y, 290/290 mapped): **`5/290` FDR<0.05** (`PDCD1`, `NFKB1` $q = 0.0119$, `TCF7`, `CD28`, `LAG3`). |
| **108DvR** | `COMPLETED_LIVE_WITH_BOUNDARY` | `GSE227359` Liver PGLS ($n=6$ AnAge-verified mammals): `A02 BER` $\beta = +1.32$ ($p = 0.00496, q = 0.149$), `A13 PolyDeg` $\beta = +2.28$ ($p = 0.0172$); `bot_MISS[GSE43013_GI_TO_ORTHOLOG_TABLE]`. |
| **108DvS** | `COMPLETED_LIVE` | 10 clocks (`D0`–`D9`) × 4 tracks (nested inner-CV): Zero-shot `GSE226189` collapse (`D2` $R^2 = -11.62$, `D3` $R^2 = -151.40$); longitudinal dir acc = `30%`. |
| **108DvT** | `COMPLETED_LIVE` | **Molecular Resilience Atlas 3.0** (30 modules × 12 axes): `1` Grade A+ (`A16_OXPHOS`), `1` Grade A (`A28_Cellular_Senescence`), `13` Grade B, `5` Grade C, `10` Grade D. |

### Suite `108Dv` Publication Figures

| Muscle Myonuclei & Proteomics (`108DvA`–`C`) | GTEx v8 49-Tissue Universality (`108DvF`) |
| :---: | :---: |
| ![Fig1](results/108Dv/figures/Fig1_108DvA_DvB_DvC_Myonuclei_Proteomics.png) | ![Fig2](results/108Dv/figures/Fig2_108DvF_GTEx_49Tissues_Universality.png) |

| NAD+ Metabolomics, Sarcopenia & Hi-C (`108DvJ`, `K`, `N`) | Clock Transportability & Atlas 3.0 (`108DvS`, `T`) |
| :---: | :---: |
| ![Fig3](results/108Dv/figures/Fig3_108DvJ_DvK_DvN_NAD_Sarcopenia_HiC.png) | ![Fig4](results/108Dv/figures/Fig4_108DvS_DvT_ClockTransfer_AtlasV3.png) |

---

## Forensic Audit & Upgrade History (`v2.1.0` → `v3.0.0` → `v3.1.0`)

Every suite integrated into `enter-conjectures` undergoes an independent forensic audit before release:

- **v2.0.0 Audit (`Suite 108B`, see [`docs/AUDIT_v1_to_v2.md`](docs/AUDIT_v1_to_v2.md))**: Donor-level pseudobulk and statistical hardening across `108BvA`–`108BvL`.
- **v2.1.0 Audit (`Suite 108Cv` — 6 Fixes, see [`docs/AUDIT_108Cv_v2_to_v2_1.md`](docs/AUDIT_108Cv_v2_to_v2_1.md))**: Fixed `108CvO` verified centenarian split, `108CvS` pediatric calibration & Z-std transfer, `108CvB` `ATP_Synthase` HGNC alias recovery (`ATP5A1`→`ATP5F1A`, 10/10 subunits), `108CvP` `A24_Immune_Differentiation` self-collinearity, `108CvT` true exercise-reversal gate, and `108CvE` strata schema cleanup.
- **v3.0.0 Audit (`Suites 108Dv` & `108F` — 6 Fixes `D1`–`D2`, `F1`–`F4`, see [`docs/AUDIT_108Dv_108F_v3.md`](docs/AUDIT_108Dv_108F_v3.md))**:
  - `D1`–`D2`: Fixed `108Dv` notebook JSON literals & hoisted `from __future__ import annotations`; removed hardcoded sandbox paths.
  - `F1`: Mapped `36,282` Ensembl/Entrez IDs in `GSE268487` via NCBI `Homo_sapiens.gene_info.gz` for `108FvH` and `108FvN`.
  - `F2`: Recomputed exact paired `n=14` `GSE8479` longitudinal $d_z$, uncovered 100% Illumina BeadChip batch collinearity for `OE` (`BATCH_CONFOUNDED_CHIP_COLLINEAR`), and cleaned empty `GSE5086` columns.
  - `F3`–`F4`: Split `108FvA` `effect_metric` schema (`spearman_r` vs `hedges_g`) and annotated `108FvR` `Baseline_BatchOnly` (`SMALL_N_FOLD_PRIOR_ARTIFACT`) with `mean_fold_auc`.
- **v3.1.0 Audit (`Suite 108Dv` Full Incorporation & 5 Live-Recomputed Upgrades `D3`–`D7`, see [`docs/AUDIT_108Dv_108F_v3.md`](docs/AUDIT_108Dv_108F_v3.md))**:
  - `D3`: Fixed `108DvQ` swapped annotation (`290/290` `Unknown` → `100%` mapped across 15 immune genes; `PDCD1`, `NFKB1` $q = 0.0119$, `TCF7`, `CD28`, `LAG3` FDR<0.05).
  - `D4`: Fixed `108DvI` (`GSE268218`) 100%-`Old` age-group bug + swapped S04/S11 annotation (`660/660` mapped; balanced `Old`/`Young` strata across 4 timepoints; `STIM1` $q = 2.63 \times 10^{-4}$ FDR<0.05; `ATP2A2 = 5` nominal).
  - `D5`: Incorporated all `20` `108Dv` study directories (`56` CSV/JSON files), `4` publication figures, master report, and `SHA256_MANIFEST_108Dv.json` (`64` hashed files).
  - `D6`: Added callable `main()` entrypoints to `suite_108dv` modules and fixed `studies/108Dv_run_suite.py --phase {part1,part2,finalize}` CLI dispatch.
  - `D7`: Repaired broken `README.md` doc/notebook links, synced `requirements.txt`, and added automated link + cryptographic integrity tests.

---

## Repository Structure

```text
enter-conjectures/
├── README.md
├── pyproject.toml                                    # v3.1.0 package specification
├── requirements.txt                                  # Full runtime dependencies
├── LICENSE
├── docs/
│   ├── AUDIT_v1_to_v2.md                             # Suite 108B audit (v2.0.0)
│   ├── AUDIT_108Cv_v2_to_v2_1.md                     # Suite 108Cv audit (v2.1.0)
│   ├── AUDIT_108Dv_108F_v3.md                        # Suites 108Dv & 108F audit (v3.0.0 → v3.1.0)
│   ├── Programme_EC2026_108Dv_Design.md              # Full 108Dv architectural specification
│   ├── Programme_EC2026_108F_Design.md               # Full 108F architectural specification
│   └── ec2026_108cv_detailed_interpretation.md       # Detailed 20-study 108Cv interpretation
├── notebooks/
│   ├── 108BvA_vL_enter_conjectures_v2.ipynb          # Suite 108B (12 studies)
│   ├── Programme_108Cv_20Studies.ipynb               # Suite 108Cv (20 studies)
│   ├── Programme_108Dv_20Studies.ipynb               # Suite 108Dv (v3.1.0 self-contained, 14 cells)
│   └── Programme_108F_20Studies.ipynb                # Suite 108F (20 studies)
├── src/enter_conjectures/
│   ├── __init__.py                                   # __version__ = "3.1.0"
│   ├── data_fetch.py                                 # Shared GEO/NCBI/Ensembl caching helpers
│   ├── pipeline_108B.py                              # Suite 108B (12 studies)
│   ├── suite_108cv/                                  # Suite 108Cv (20 studies)
│   ├── suite_108dv/                                  # Suite 108Dv (core, part1, part2, finalize w/ main())
│   └── suite_108f/                                   # Suite 108F (core, phase1–4, package)
├── studies/
│   ├── 108BvA_srl_muscle_ageing/ ... 108BvL_integrated_maintenance_atlas_cv/
│   ├── 108Cv_run_suite.py
│   ├── 108Dv_run_suite.py                            # --summary / --phase {part1,part2,finalize}
│   └── 108F_run_suite.py
├── results/
│   ├── 108BvA_*/ ... 108BvL_*/ + 108B_v2_MASTER_SUMMARY.{json,txt} + SHA256_MANIFEST.json
│   ├── 108Cv/                                        # 20 studies + SHA256_MANIFEST.json (72 files)
│   ├── 108Dv/                                        # 20 studies + 4 figures + MASTER_REPORT + SHA256_MANIFEST_108Dv.json (64 files)
│   └── 108F/                                         # 20 studies + 3 figures + SHA256_MANIFEST_108F.json (52 files)
└── tests/
    └── test_enter_conjectures.py                     # Offline regression, link & SHA-256 verification suite
```

---

## Quickstart (CLI, Pytest & Google Colab)

```bash
# 1. Install in editable mode
pip install -e .

# 2. Run the full offline regression & cryptographic integrity test suite
pytest -v
# (or: python3 -m unittest discover -s tests -v)

# 3. Inspect verified summaries for Suites 108Dv and 108F
python3 studies/108Dv_run_suite.py --summary
python3 studies/108F_run_suite.py --summary

# 4. Re-execute Suite 108Dv phases against staged public data (set EC108DV_BASE)
EC108DV_BASE=./EC2026_108Dv python3 studies/108Dv_run_suite.py --phase part1
EC108DV_BASE=./EC2026_108Dv python3 studies/108Dv_run_suite.py --phase part2
EC108DV_BASE=./EC2026_108Dv python3 studies/108Dv_run_suite.py --phase finalize
```

To run any suite interactively in **Google Colab**, open the corresponding notebook under `notebooks/`:
- [`notebooks/108BvA_vL_enter_conjectures_v2.ipynb`](notebooks/108BvA_vL_enter_conjectures_v2.ipynb)
- [`notebooks/Programme_108Cv_20Studies.ipynb`](notebooks/Programme_108Cv_20Studies.ipynb)
- [`notebooks/Programme_108Dv_20Studies.ipynb`](notebooks/Programme_108Dv_20Studies.ipynb)
- [`notebooks/Programme_108F_20Studies.ipynb`](notebooks/Programme_108F_20Studies.ipynb)

---

## License & Attribution

Released under the [MIT License](LICENSE). All primary datasets remain governed by their respective public repository licenses (NCBI GEO, PRIDE/ProteomeXchange, GTEx Portal, Ensembl, AnAge).
