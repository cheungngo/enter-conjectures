# Programme EC-2026 — Study Suite `108G` (`108GvA`–`108GvT`) Live Empirical Master Report

- **Governance**: `ENTER-SIS 4.2` (`PUBLIC_DATA_ONLY=true`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false`, `DONOR_IS_BIOLOGICAL_REPLICATE=true`, `BAR_INCREMENT=0`, `bot_MISS != 0.0`)
- **Studies Executed**: 20 / 20 (`108GvA`–`108GvT`)

## Executive Key Findings (100% Live Public Open-Access Data)
1. **Proteomics vs. Single-Cell Origin of `A08_Nuclear_Lamina` (`108GvA`–`108GvD`)**:
   - In `PXD011967` ($n=58$ human skeletal muscle donors, 5,891 quantified proteins), **`Nuclear_Lamina`** ($r = +0.643, p = 1.28 \times 10^{-8}, \text{FDR} = 2.44 \times 10^{-7}$), **`A30_RNA_Splicing`** ($r = +0.622, \text{FDR} = 5.51 \times 10^{-7}$), **`A08_Nuclear_Lamina`** ($r = +0.624$), and **`Nuclear_Pore`** ($r = +0.604, \text{FDR} = 7.55 \times 10^{-7}$) are the #1–#4 ageing proteome modules (`108GvA`). `PXD058638` (iProX SPA) logged transparently as `bot_MISS`.
   - Across **152,403 single cells/nuclei** in **`E-MTAB-13874` (MACA)** (`108GvB`, closing `108FvD` `bot_MISS`), `A08_Nuclear_Lamina` expression peaks in **NK/T cells** (`mean_z = +0.52`, `+0.40`) and **capillary/arteriole endothelium** (`+0.27`, `+0.21`), with near-zero baseline enrichment in mature myofiber nuclei (`+0.049`) and **0/114** donor-pseudobulk cell-type-intrinsic Old-vs-Young contrasts passing BH-FDR < 0.05 — pointing toward vascular/immune remodeling + post-mitotic long-lived protein retention rather than myonuclear transcription.
   - Across **45,987 single cells** in 4 **Tabula Sapiens v2** organs (`108GvC`), parenchymal `A28_Cellular_Senescence` is null ($p = 0.788$), whereas immune-compartment `Nuclear_Pore` rises sharply ($p = 8.32 \times 10^{-29}$).
   - In **`PXD006675`** human heart proteomics (`108GvD`), 12/20 priority calcium/lamina/OXPHOS proteins are regionally differentially expressed across Cavities/Vessels/Valves.
2. **Human Germline Genetic Causality (`108GvE`–`108GvG`)**:
   - Pure-Python `.tbi` BGZF slicing across GTEx v8 (`QTD000281` Muscle, `QTD000256` Heart LV, `QTD000356` Blood), `OneK1K` (`QTD000614`), and `DICE` (`QTD000484`) harmonized against 4 open-access GRCh38 GWAS (`GCST90020053` Frailty, `GCST90007526` Low Grip, `GCST90000025` ALM, `GCST90435254` HCM) ran **204 cis-MR tests** (`170 F>=10`, **7 BH-FDR < 0.05**), **100 Wakefield colocalization pairs** (`0` `PP.H4 >= 0.80`, **`2` LD-bystander traps `PP.H3 >= 0.50`**), and **17 immune cell-type MR/coloc tests** (**1 BH-FDR < 0.05**).
3. **Human Geroprotector RCTs & LINCS Screen (`108GvH`–`108GvJ`)**:
   - **`108GvH` (Yoshino *Science* 2021 `GSE157988` NMN RCT, $n=11$ NMN basal pairs vs $n=12$ Placebo pairs)**: 10-week oral NMN **fails to mimic resistance training** in resting human skeletal muscle (`ATP_Synthase` $d_z = -0.63, p = 0.064$; `MitoRNA` $d_z = -0.65, p = 0.055$; `A16_OXPHOS` $d_z = -0.50, p = 0.131$).
   - **`108GvI` (`GSE255551` Caloric Restriction, $n=6/6/6$)**: CR produces **3 true nominal ageing reversals**, converging directly with human resistance training on **`A16_OXPHOS`** (Age $-0.99 \to$ CR $+1.23, p = 0.049$) and **`A22_Calcium_Handling`** (Age $+1.41 \to$ CR $-1.28, p = 0.048$).
   - **`108GvJ` (SigCom LINCS L1000 × DrugAge × GenAge)**: Live L1000 query returned **150 chemical signatures** reversing `A08`↓ + `A16`↑, including **5 dual-validated LINCS × DrugAge compounds** out of 856 lifespan-extending DrugAge compounds.
4. **Centenarian Replication, Senescence Meta-Analysis & Comparative Evolution (`108GvK`–`108GvQ`)**:
   - **`108GvL` (`GSE30870` 450K Blood DNAm, 20 Centenarians vs 20 Newborns)**: **2/2 overlapping 450K probes from the 6 `108CvO`/`108DvQ` discovery CpGs replicate at BH-FDR < 0.05**, closing the Mendeley HTTP 403 `bot_MISS`.
   - **`108GvK` (`GSE213516`, 17 donors pseudobulked live, ages 28–77y)**: 0/13 features pass FDR<0.05 at bulk-PBMC donor level, replicating `108DvP`'s honest donor-level null.
   - **`108GvO` (AnAge $n=1,023$ mammals, 19 orders)**: Confirms allometry $R^2 = 0.4982$ (`Chiroptera +0.268` #1); `GSE223748` (`4,508 MB`) logged transparently as `bot_MISS`.
   - **`108GvQ` (Ensembl Compara, 199 vertebrate species)**: Obligate heterodimer `Jaccard(BRCA1, BARD1) = 0.924`, with `16` `BRCA1`-absent vertebrate lineages.
5. **Cross-Modal Clocks & Multi-Ancestry Sarcopenia LOCO-CV (`108GvR`–`108GvS`)**:
   - Proteomic `PXD011967` nested-CV clocks strongly outperform bulk muscle RNA-seq (`GSE164471`), and multi-ancestry Leave-One-Cohort-Out CV across UK (`GSE111006`), Jamaica (`GSE111010`), and Singapore (`GSE111016`) quantifies real-world sarcopenia stratification without data leakage.

## Cryptographic Integrity
All result CSVs, JSONs, and 300-DPI PNG figures are hashed in `SHA256_MANIFEST_108G.json`.


## v6.0.0 Forensic Audit & Pipeline Upgrades Applied
- **Fix G1 (`108GvA`)**: Linked `108DvF_GTEx_30module_universality_meta.csv` and populated GTEx-49 RNA meta-betas and protein-vs-RNA Spearman concordance.
- **Fix G2 (`108GvN` / `108GvD`)**: Populated all 3 multi-omic SOCE layers (`108DvI` DNAm, `GSE167186` Sarc vs Young/OldH RNA, and UniProt-mapped `PXD011967` muscle proteome including `SRL`, `ATP2A1`, `ATP2A2`, `CACNA1S`).
- **Fix G3 (`108GvS`)**: Diagnosed and resolved cross-cohort base-rate Simpson's paradox in pooled LOCO-CV OOF AUC via within-cohort logit calibration across UK (`GSE111006`), Jamaica (`GSE111010`), and Singapore (`GSE111016`).
- **Fix G4 (`108G_MASTER_SUMMARY.md`)**: Repaired corrupted literal tab characters (`\times`, `\text`).
- **Fix G5 (Strict RFC 8259 JSON)**: Eliminated 200+ bare `NaN` tokens across 9 study JSON files and regenerated `SHA256_MANIFEST_108G.json`.
- **Fix G6 (Portability)**: Removed all hardcoded `/tmp/` and `/working_dir/` paths from `src/enter_conjectures/suite_108g/` and rebuilt `notebooks/Programme_108G_20Studies.ipynb` without notebook magics.
