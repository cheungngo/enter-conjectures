# `enter-conjectures` — Programme EC-2026 (`108BvA`–`108BvL`, v2.0)

[![Governance](https://img.shields.io/badge/Governance-ENTER--SIS%204.0-1f6feb.svg)](#governance--epistemic-contract)
[![Data](https://img.shields.io/badge/Data-100%25%20Public%20Open%20Access-2ea44f.svg)](#public-data-sources)
[![Suite](https://img.shields.io/badge/Suite-108BvA--108BvL%20(v2.0)-8957e5.svg)](#study-registry--v20-empirical-results)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

**`enter-conjectures`** is a standalone, reproducible computational genomics and ageing/longevity research repository testing ageing-adjacent hypotheses inspired by Anthropic's ***Claude Conjectures* (Catalog I: *Genome Gazing*)** exclusively on publicly available human transcriptomic, epigenomic, comparative-genomic, and allometric datasets.

Version **2.0.0** consolidates all 12 studies under canonical **Study Suite `108B` (`108BvA` through `108BvL`)** and resolves all **9 methodological and implementation audit findings** identified in the v1.0 review—including true `SRL` (`ENSG00000185739`) transcript mapping, verified `GSE257558` Infant-vs-Adult polarity, paired longitudinal biopsy statistics, *Xenopus laevis* `.L`/`.S` homoeolog parsing, leukocyte-composition PC adjustment, 1,000-iteration bootstrap/permutation testing, `1–5 Mb` TPE-OLD subtelomeric testing, tissue-aware concordance modeling, timepoint-stratified DNA methylation deconfounding, and strictly leakage-free nested 5-fold cross-validation.

## Governance & Epistemic Contract

All studies in `enter-conjectures` operate under **ENTER-SIS 4.0** rules:

- **`BAR_INCREMENT = 0`**: Statistical thresholds (BH-FDR `< 0.05`, 1,000-iteration permutations/bootstraps, leakage-free out-of-fold CV) are never relaxed to rescue null or confounded results.
- **`bot_MISS != 0.0`**: Missing, unannotated, or externally gated inputs are typed explicitly as `bot_MISS[...]` sentinels and never coerced to `0.0` or imputed silently.
- **Explicit Mechanistic Ceilings**: Transcriptional indices (e.g., `NAD_Balance`, `MAP1LC3B` mRNA) are labeled as transcriptional proxies rather than direct metabolite or flux measurements.
- **Cryptographic Provenance**: Every emitted table, figure, and master summary is checksummed in `results/SHA256_MANIFEST.json`.

## Repository Structure

```text
enter-conjectures/
├── README.md                                       # This file
├── LICENSE                                         # MIT License
├── pyproject.toml                                  # PEP 621 package metadata
├── requirements.txt                                # Minimal dependencies (numpy, scipy, pandas, matplotlib)
├── docs/
│   └── AUDIT_v1_to_v2.md                           # Full v1.0 -> v2.0 remediation ledger
├── src/
│   └── enter_conjectures/
│       ├── __init__.py                             # Version & ENTER-SIS 4.0 governance constants
│       ├── data_fetch.py                           # Self-contained public GEO / Ensembl / NCBI / AnAge downloader
│       └── pipeline_108B.py                        # Upgraded v2.0 12-study engine (108BvA–108BvL)
├── studies/
│   ├── 108BvA_srl_muscle_ageing/run.py             # Study 01 CLI entrypoint
│   ├── 108BvB_amphibian_brca1_loss/run.py          # Study 02 CLI entrypoint
│   ├── 108BvC_dna_repair_longevity/run.py          # Study 03 CLI entrypoint
│   ├── 108BvD_immune_checkpoints_centenarians/run.py
│   ├── 108BvE_polyamine_senescence_quiescence/run.py
│   ├── 108BvF_nad_balance_cross_context/run.py
│   ├── 108BvG_mitorna_oxphos_adjusted/run.py
│   ├── 108BvH_chaperonin_cct_coordination/run.py
│   ├── 108BvI_subtelomeric_tpe_old_senescence/run.py
│   ├── 108BvJ_tissue_aware_module_quadrants/run.py
│   ├── 108BvK_srl_calcium_muscle_methylation/run.py
│   └── 108BvL_integrated_maintenance_atlas_cv/run.py
├── notebooks/
│   └── 108BvA_vL_enter_conjectures_v2.ipynb        # Self-contained Colab / Jupyter notebook with embedded figures
├── results/
│   ├── 108BvA_srl_muscle_ageing/ ... 108BvL_.../   # All 34 verified v2.0 CSVs & PNG figures
│   ├── 108B_v2_MASTER_SUMMARY.json
│   ├── 108B_v2_MASTER_SUMMARY.txt
│   └── SHA256_MANIFEST.json
└── tests/
    └── test_enter_conjectures.py                   # Offline unit tests (stats, .L/.S parser, leakage-free CV)
```

## Study Registry & v2.0 Empirical Results

| Study ID | Legacy ID | Focus & Conjecture Link | Public Cohorts / APIs | v2.0 Headline Empirical Result | Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`108BvA`** | Study 01 | *SRL* & SR $\text{Ca}^{2+}$ handling in muscle ageing & exercise (Conjecture #281) | `GSE97084`, `GSE330697`, `GSE257558`, Ensembl `ENSG00000185739` | True `SRL` (`chr16:4,189,369–4,242,283`, 21/21 transcripts overlap `rs58255304`). Paired chronic exercise in older muscle strongly reduces `SRL` (**$d_z = -0.987$, $p = 0.00174$, $q_{\text{FDR}} = 0.0116$**, $n=14$ pairs). Corrected `GSE257558` (`Adult 30–56y` vs `Infant 7–28m`) shows concordant `SRL` decline ($g = -1.516, p = 0.0438$). | **Validated (Paired FDR Sig)**; $R_{\text{SRL}}$ splicing `bot_MISS` |
| **`108BvB`** | Study 02 | Natural amphibian *BRCA1*–*BARD1* loss & 17q21 synteny (Ch. VIII, XI) | Ensembl Compara, NCBI Datasets (7 amphibian genomes) | Co-absence of `BRCA1`, obligate partner `BARD1`, and head-to-head neighbor `NBR1` in *Leptobrachium leishanense* (`0` each), with intact 17q21 flanks (`VAT1`, `IFI35`, `RPL27`) and core HR/DDR (`BRCA2`, `RAD51`, `PALB2`, `ATM`, `ATR`, `TP53BP1`, `POLE`). Fixed `.L`/`.S` parsing recovers **12/15** genes in *Xenopus laevis* (including `brca1.L`, `bard1.L`, `nbr1.L`). | **Strong Comparative Signal**; *Spea multiplicata* `bot_MISS` |
| **`108BvC`** | Study 03 | DNA repair vs replication fidelity across mammalian longevity & HGPS progeria (Ch. VIII, XIII) | `AnAge` ($n=1,023$ mammals), `GSE113957` ($n=133$ healthy + $10$ HGPS) | AnAge allometry ($R^2 = 0.498$) places Chiroptera ($+0.268$) and Primates ($+0.251$) atop longevity residuals. In human fibroblasts, BER ($r=-0.462$), Replication ($r=-0.450$), RecQ ($r=-0.364$), and HR ($r=-0.345$) decline sharply ($q < 10^{-4}$), while `DDR_Signaling` is flat ($p=0.474$). HGPS selectively collapses `HR_Repair` ($g = -1.067, p = 0.0093$). | **Robust Human Signal**; 41-mammal matrix `bot_MISS` |
| **`108BvD`** | Study 04 | Immune checkpoints & epigenetic remodeling in centenarians | `GSE65515` (CD4 T-cells 0y/40y/90y+), `GSE276957` (PBMC EPIC v2) | Confirmed `TNF` (`ENSG00000232810`) raw count sum `= 0.0` in resting CD4 T-cells; **16** checkpoint DMRs in 40y→90y+ CD4 T-cells. In `GSE276957` PBMCs (`277` CpGs), **3/277** unadjusted FDR hits drop to **0/277** after Sex + leukocyte-composition PC1–PC2 adjustment (top nominal: `TNF cg17741993`, $\Delta\beta_{\text{adj}} = -0.103, p_{\text{adj}} = 0.0025$). | **Deconvolution-Sensitive Null in Bulk PBMC** |
| **`108BvE`** | Study 05 | Polyamine / spermidine / hypusination in senescence vs quiescence (Ch. VII, XVII) | `GSE268487`, `GSE262856` (MRC5), `GSE113957` | Accurately labeled $\Delta\log_2\text{FC}$ sharply separates senescence from quiescence: `ODC1` ($+2.79, q=8.7\times10^{-22}$), `SRM` ($+1.92, q=2.3\times10^{-13}$), `EIF5A` ($+0.70$) higher in senescence vs quiescence; opposite `SAT1`/`SMOX` catabolic switch in Bleo/RAS MRC5. Cell-cycle-adjusted hypusination inversely tracks autophagy ($r=-0.357, p=2.5\times10^{-5}$). | **Strong Context-Specific Signal** |
| **`108BvF`** | Study 06 | Transcriptional $\text{NAD}^+$ biosynthesis vs consumption balance | `GSE113957`, `GSE262856`, `GSE97084`, `GSE268487` | Sample-level `NAD_Balance` rises with fibroblast age ($r=+0.306, q=0.0024$) and bleomycin senescence ($g=+7.42, q=0.013$) while `Z_sirtuins` declines ($r=-0.228, q=0.020$). Explicitly separates `sample_level_Z` from `gene_level_logFC` (`GSE268487`). | **Validated Transcriptional Proxy Paradox** |
| **`108BvG`** | Study 07 | Mitochondrial RNA maintenance adjusted for OXPHOS content (Ch. III–IV) | `GSE113957`, `GSE97084` (paired exercise) | Raw `M08_MitoRNA_Maintenance` declines with fibroblast age ($r=-0.231, p=0.0075$), but reverses sign after OXPHOS adjustment ($\beta = +0.00332/\text{yr}, p = 0.022$). Muscle ageing ($p=0.984$) and paired exercise ($p=0.864$) vanish after OXPHOS adjustment. | **Clean Confounding Resolution** |
| **`108BvH`** | Study 08 | Chaperonin CCT/TRiC 8-subunit coordination & exercise rescue (Ch. VII, V) | `GSE113957`, `GSE97084` | Muscle pairwise $r$ point estimate drops with age (`0.816` [95% CI `0.343–0.932`] → `0.615` [`0.361–0.744`]) and rebounds post-exercise (`0.747` [`0.307–0.867`]), **but 1,000-iter permutation testing shows $\Delta r = -0.201$ is not statistically significant ($P_{\text{perm}} = 0.840$)** due to small $n$ ($14$–$17$). Cohort-standardized paired dispersion rises modestly post-exercise ($p_{\text{Wilcoxon}} = 0.035$). | **Hypothesis-Generating (Underpowered at $n=14$–$17$)** |
| **`108BvI`** | Study 09 | Subtelomeric (`<1 Mb` & `1–5 Mb` TPE-OLD) dysregulation in senescence (Ch. V–VI) | `GSE268487` ($n=21,907$ mapped genes) | 1,000 chr-aware permutations confirm **null classical TPE (`<1 Mb`)** ($\Delta|\log_2\text{FC}| = -0.0072, P_{\text{perm}} = 0.907$), **but detect significant `1–5 Mb` TPE-OLD enrichment** ($\Delta|\log_2\text{FC}| = +0.1785$, **$P_{\text{perm}} = 0.0010$**). `Low_CPM` tertile drives subtelomeric variance ($p = 0.0043$). | **Null `<1 Mb` TPE; Significant `1–5 Mb` TPE-OLD** |
| **`108BvJ`** | Study 10 | Tissue-aware ageing concordance across 12 maintenance modules | `GSE113957`, `GSE97084`, `GSE65515` | Replaces invalid $r+g$ averaging with common $r$-equivalent axes ($r_{\text{eq}} = g/\sqrt{g^2+4}$), exposing the **mitotic fibroblast (DOWN) vs post-mitotic muscle (UP)** divergence across `M01`–`M04` and concordant UP stress axis (`M05`, `M09`). | **Clean Tissue-Stratified Architecture** |
| **`108BvK`** | Study 11 | Epigenetic remodeling of *SRL* & $\text{Ca}^{2+}$ genes in aged muscle (`GSE268218`) | `GSE268218` (EPIC), GENCODE v36 (`660` CpGs) | **Critical v2.0 Deconfounding Catch:** `GSE268218` contains `Tissue_Aged = 10` and **`Tissue_Young = 0`**. Adjusting for timepoint (`0h`, `72h`, `7d`, `10d`, `Tissue`) drops FDR-significant CpGs from **258/660 (v1.0 pooled) → 0/660 (v2.0 timepoint-adjusted)**, proving v1.0 hits were tissue-vs-myoblast confounding. | **Confounded Artifact Eliminated (0/660 Adjusted)** |
| **`108BvL`** | Study 12 | Integrated 12-module atlas & leakage-free nested 5-fold CV age clock | All 7 harmonized expression contrasts (`84` tests) + `GSE113957` ($n=133$) | **28/84** module-contrast cells pass BH-FDR `< 0.05`. Strictly leakage-free nested 5-fold CV (gene $Z$-scaler fit inside training folds only, HGPS excluded) achieves **$R^2 = 0.2425$, Spearman $r = 0.4674$ ($p = 1.42\times10^{-8}$), MAE $= 20.43\text{ yr}$** (vs baseline MAE `25.87 yr`, $R^2 = -0.025$). | **Leakage-Free Validated Benchmark** |

## Summary of v1.0 → v2.0 Audit Remediations

Full details are documented in [`docs/AUDIT_v1_to_v2.md`](docs/AUDIT_v1_to_v2.md). Five remediations materially altered biological conclusions:

1. **`108BvA` (`SRL` Gene & Cohort Polarity + Pairing):** Replaced erroneous `NRG3` transcript JSON with true `SRL` (`ENSG00000185739`, chr16); verified `GSE257558` `I*`/`A*` labels directly from GEO series matrix (`I*` = Infant 7–28 months, `A*` = Adult 30–56 years); switched longitudinal biopsies (`GSE97084`, `GSE330697`) to paired Cohen's $d_z$ (elevating older-muscle `SRL` exercise downregulation to $q_{\text{FDR}} = 0.0116$).
2. **`108BvB` (*Xenopus laevis* Homoeolog Fix):** Stripped `.L`/`.S` allotetraploid suffixes when querying NCBI gene symbols, recovering `12/15` genes in *X. laevis* (`0` in v1.0) and sharpening *L. leishanense* `BRCA1`/`BARD1`/`NBR1` co-loss specificity.
3. **`108BvH` (Honest Uncertainty Quantification):** Added 1,000-iteration bootstrap 95% CIs and a 1,000-iteration permutation test on `Older_Pre vs Young_Pre` $\Delta r$ ($P_{\text{perm}} = 0.840$), downgrading the muscle CCT coordination drop from over-confident to hypothesis-generating.
4. **`108BvI` (TPE-OLD Discovery):** Added 1,000-iteration chr-aware permutations for `1–5 Mb` TPE-OLD ($P_{\text{perm}} = 0.0010$) and `logCPM`-tertile sensitivity while preserving the clean `<1 Mb` null ($P_{\text{perm}} = 0.907$).
5. **`108BvK` (`GSE268218` Timepoint Confounding Catch):** Auditing sample design revealed `Tissue_Aged = 10` vs `Tissue_Young = 0`. Timepoint-adjusted OLS (`beta ~ is_aged + C(timepoint)`) reduced significant CpGs from `258/660` to `0/660`.

## Explicit `bot_MISS` Boundary Ledger

| Study | Missing / Gated Resource | Typed Sentinel | Next Step to Resolve |
| :--- | :--- | :--- | :--- |
| `108BvA` | Raw FASTQ / junction reads for `SRL` long-exon ratio $R_{\text{SRL}}$ | `bot_MISS[RAW_FASTQ_SPLICING_NOT_STAGED_IN_COUNT_MATRIX_MODE]` | Run STAR/rMATS or leafcutter on SRA FASTQs (`SRP102542`) |
| `108BvB` | Unannotated GenBank phased assemblies for *Spea multiplicata* (`GCA_054668525.1` / `GCA_054668515.1`) | `bot_MISS[UNANNOTATED_GENBANK_GCA_054668525_REQUIRES_TBLASTN_MINIPROT]` | Run `miniprot` / `tblastn` of human & *X. tropicalis* BRCA1/BARD1 proteins against raw FASTA |
| `108BvC` | 41-species mammalian cross-species RNA-seq matrix (`ursueugen/cross-species-linear-models`) | `bot_MISS[URSUEUGEN_GDRIVE_GATED_EXTERNAL_FILES]` | Stage external Google Drive matrix locally and point `EC_DATA_DIR` |

## Quickstart & Reproduction

### 1. Install & Run Offline Unit Tests

```bash
git clone https://github.com/cheungngo/enter-conjectures.git
cd enter-conjectures
pip install -r requirements.txt
pip install -e .
python3 -m unittest discover -s tests -v
```

### 2. Fetch Public Data & Run All 12 Studies (`108BvA`–`108BvL`)

```bash
# Download & cache all public GEO, Ensembl, NCBI, EPIC, and AnAge files (~330 MB)
python3 -m enter_conjectures.data_fetch --out-dir ./data

# Run the complete v2.0 12-study pipeline
EC_DATA_DIR=./data EC_RES_DIR=./results python3 -m enter_conjectures.pipeline_108B
```

### 3. Run an Individual Study CLI

```bash
EC_DATA_DIR=./data EC_RES_DIR=./results python3 studies/108BvA_srl_muscle_ageing/run.py
EC_DATA_DIR=./data EC_RES_DIR=./results python3 studies/108BvH_chaperonin_cct_coordination/run.py
```

### 4. Google Colab / Jupyter Notebook

Open [`notebooks/108BvA_vL_enter_conjectures_v2.ipynb`](notebooks/108BvA_vL_enter_conjectures_v2.ipynb) directly in Google Colab or JupyterLab. All v2.0 figures and executed JSON summaries are pre-embedded.

## Public Data Sources

- **NCBI GEO:** `GSE97084`, `GSE330697`, `GSE257558`, `GSE113957`, `GSE262856`, `GSE268487`, `GSE65515`, `GSE276957`, `GSE268218`
- **Ensembl REST & Compara:** `ENSG00000185739` (`SRL`), amphibian orthologue panels (*X. tropicalis*, *L. leishanense*)
- **NCBI Datasets API & Gene Info:** Amphibian genome QC (`7` assemblies), amphibian gene tables, `Homo_sapiens.gene_info.gz`
- **Epigenetic Annotation:** Zhou Lab Infinium EPIC GRCh38 GENCODE v36 manifest (`EPIC.hg38.manifest.gencode.v36.tsv.gz`)
- **Comparative Longevity:** AnAge Build (`genomics.senescence.info/species/dataset.zip`)

## License

Released under the [MIT License](LICENSE).
