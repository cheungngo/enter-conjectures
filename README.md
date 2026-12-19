# `enter-conjectures` — Programme EC-2026 (v3.0.0)

**72-Study Open-Access Ageing, Longevity & Proteostasis Genomics Repository (`108Bv`, `108Cv`, `108Dv`, `108F`)**

[![Version](https://img.shields.io/badge/version-3.0.0-blue.svg)](#)
[![Studies](https://img.shields.io/badge/studies-72%20across%204%20suites-brightgreen.svg)](#)
[![Governance](https://img.shields.io/badge/governance-ENTER--SIS%204.1-purple.svg)](#)
[![License](https://img.shields.io/badge/license-MIT-lightgrey.svg)](LICENSE)

`enter-conjectures` is the unified, reproducible research repository for **Programme EC-2026**, translating ageing-adjacent molecular hypotheses from Anthropic's *Claude Conjectures* (Catalog I: *Genome Gazing*) into falsifiable human multi-omics, proteomics, clinical RCT, single-cell, comparative-genomics, and epigenetic studies using **100% open-access public data** under the **ENTER-SIS 4.0 / 4.1** statistical governance contract (donor-level inference, explicit `bot_MISS` provenance for unavailable raw modalities, zero-leakage cross-validation, and SHA-256 artifact manifests).

---

## Programme Architecture (4 Suites · 72 Studies)

| Suite | Studies | Generation / Focus | Primary Modalities & Cohorts | Status & Verification |
| :--- | :---: | :--- | :--- | :--- |
| **Suite `108B`** (`108BvA`–`108BvL`) | 12 | **Gen-1 Discovery**: SRL muscle ageing, amphibian BRCA1 loss, DNA repair, centenarian checkpoints, polyamine/NAD/CCT/TPE-OLD modules | GEO RNA-seq/microarray (`GSE97084`, `GSE268487`, `GSE268218`, `GSE276957`, `GSE65515`), Ensembl/NCBI Compara, AnAge | **12/12 LIVE** · 34 verified files |
| **Suite `108Cv`** (`108CvA`–`108CvT`) | 20 | **Gen-2 Atlas & Multi-Tissue Replication**: 30-module human ageing atlas, 15 protein complexes, exercise reversal, epigenetic memory, familial longevity | `GSE164471` (GESTALT), `GSE157585` (MASTERS), `GSE268218`, `GSE276957` (EPICv2), `GSE113957`, Leiden Longevity | **20/20 LIVE** · 72 SHA-256 files · 6 v2.1 audit fixes recomputed |
| **Suite `108Dv`** (`108DvA`–`108DvT`) | 20 | **Gen-3 Proteomics, Single-Cell, Metabolomics & Causal Mechanisms**: Skeletal muscle scRNA-seq, mass-spec proteomics (`PXD011967`/`PXD021652`), GTEx 49 tissues, muscle metabolomics, Ribo-seq, Hi-C, PGLS | 152,403-cell Muscle Atlas, `PXD011967` ($n=58$), `PXD021652` ($n=24$), `GSE51518`, GTEx v8 (49 tissues), Janssens 2022 metabolomics, `GSE227766`, `GSE268486/7`, `GSE157007`, `GSE227359` | **20/20 VERIFIED** · 5 explicit `bot_MISS` boundaries · 2 v3.0 syntax/path fixes (`D1`–`D2`) |
| **Suite `108F`** (`108FvA`–`108FvT`) | 20 | **Gen-4 Clinical RCT Falsification, Isoform, Proteomics & Target Adjudication**: Metformin × Exercise RCT (`MASTERS`, `MILES`), fiber-type proteomics, nuclear envelope, Ribo-seq TE, physical-function CV, final A+–D/M ranking | `PXD011967`, `PXD021652`, `GSE143704`, `GSE157585` (MASTERS), `GSE104815` (MILES), `GSE109700`, `GSE268487`, `GSE132007/8`, `GSE164471`, `GSE8479` | **20/20 LIVE** · 52 SHA-256 files · 4 v3.0 live-recomputed audit fixes (`F1`–`F4`) |

---

## Executive Scientific Synthesis (Final Adjudication Across 72 Studies)

### Tier 1 — Replicated, Cross-Modal, Clinically Actionable Targets (`Grade A+` & `Grade A`)

1. **Nuclear Lamina & Nuclear Pore Complex Ageing (`A08`) — Grade A+ (`SUPPORTED`)**
   - **Proteomic Ageing Surge (`108DvB` / `108FvG`)**: In human skeletal muscle proteomics (`PXD011967`, $n=58$, ages 22–87y), nuclear lamina ($r = +0.67, p = 1.1 \times 10^{-8}$) and nuclear pore ($r = +0.60, p = 7.1 \times 10^{-7}$) proteins accumulate strongly with age.
   - **Lifelong & Short-Term Exercise Reversal (`108DvC` / `108FvG` / `108FvQ`)**: Reversed in octogenarian masters athletes (`PXD021652`: Pore $g = -2.06, p = 3.0 \times 10^{-5}$; Lamina $g = -0.99, p = 0.020$) and by 14-week resistance training in MASTERS Placebo (`GSE157585`: $d_z = -0.74, \text{FDR} = 0.0035$).
   - **Quiescence-Independent Senescence Control (`108FvH`, v3.0 live recomputation)**: Survives strict senescence-vs-quiescence falsification in `GSE268487` (`A08_Nuclear_Lamina` $g = -3.29, \text{FDR} = 0.018$; `A29_Chromatin_Maintenance` $g = -9.08, \text{FDR} = 8.0 \times 10^{-4}$).
   - **Top Physical-Function Predictor (`108FvR`)**: `Nuclear_Lamina_Pore` achieves the highest leakage-free CV discrimination between octogenarian masters athletes and non-athletes ($\text{OOF AUC} = 0.826$, 95% CI $0.622\text{–}0.977$).

2. **Mitochondrial OXPHOS & ATP Synthase Abundance (`A16`) — Grade A (`SUPPORTED`; Stoichiometric Imbalance Null)**
   - **Abundance Preservation (`108FvA` / `108FvB` / `108FvQ`)**: Robustly preserved in octogenarian masters athletes (`PXD021652`: Complex I $g = +1.40$, Complex II $g = +1.59$, Complex IV $g = +1.49$, ATP Synthase $g = +1.29$, all $\text{FDR} \le 0.025$), increased by resistance training in MASTERS Placebo (`GSE157585`: OXPHOS $d_z = +0.69$, ATP Synthase $d_z = +0.68$, $\text{FDR} = 0.0040$), and declines with age in `PXD011967` fiber-adjusted ATP Synthase ($p = 0.021$) and chip-balanced `GSE8479` (`O` vs `Y`, $g = -1.25, \text{FDR} = 3.6 \times 10^{-4}$).
   - **Critical Mechanistic Distinction (`108FvA`)**: Protein-level **residual stoichiometric imbalance** across ATP Synthase subunits is **null** with age in `PXD011967` ($p = 0.711$) and between masters athletes vs non-athletes ($p = 0.9999$). The therapeutic axis is *total complex abundance*, not subunit stoichiometry drift.

### Tier 2 — Falsified or Negative Hypotheses (`Grade D`)

3. **Metformin as an Exercise Mimetic in Ageing Muscle (`108FvE` / `108FvF`) — Grade D (`CONFLICTING` / FALSIFIED)**
   - **MASTERS RCT (`108FvE`, `GSE157585`)**: Metformin blunted resistance-training induction of OXPHOS, nuclear lamina, SR calcium, and TFEB modules, with significant opposite-direction drug × exercise interactions for `Spliceosome_Core` ($p = 0.023$) and `CCT_TRiC` ($p = 0.042$).
   - **MILES RCT (`108FvF`, `GSE104815`)**: Metformin *reduced* adipose OXPHOS ($d_z = -0.70, p = 0.022$) and skeletal muscle SR calcium handling ($d_z = -0.85, p = 0.0096$; tissue × treatment interaction $p = 0.0084$).

4. **CCT/TRiC Chaperonin Collapse in Skeletal Muscle (`108BvH` / `108DvB` / `108FvB`) — Grade D (`NOT_APPLICABLE`)**
   - Confirmed null at the protein level in octogenarian muscle (`PXD021652` $g = -0.156, p = 0.697$).

### Tier 3 — Context-Specific, Partial, or Modality-Bounded Axes (`Grade B`, `Grade C`, `Grade M`)

- **SRL / Sarcoplasmic Reticulum Calcium Handling (`108BvA`, `108DvG`, `108FvO`, `108FvP`) — Grade B (`UNRESOLVED`)**: Fiber-adjusted SR calcium protein abundance declines with age in `PXD011967` ($p = 0.020$), but direct transcript-level long-isoform inclusion (`R_SRL` = 95.2% in `GSE164471` and Salmon TPM in `GSE129643`) is invariant with age ($p = 0.423$).
- **Centenarian Immune Checkpoints (`108BvD`, `108CvO`, `108DvQ`, `108FvJ`–`108FvL`) — Grade B (`UNRESOLVED`)**: All 6 discovery CpGs in `108CvO` / `108DvQ` (`GSE276957` EPICv2, 16 verified centenarians $\ge 100$y) replicate cleanly; external Japanese EWAS/RIKEN single-cell replication remains explicitly `bot_MISS` (HTTP 403/404/timeout).
- **Polyamine / eIF5A–TFEB Axis (`108BvE`, `108DvL`, `108FvM`, `108FvN`) — Grade C (`UNRESOLVED`)**: `GSE132007/8` Ribo-seq shows non-significant TFEB translational efficiency drop ($\Delta\text{TE} = -0.47/-0.82$) with global lysosomes null. Live v3.0 recomputation of `108FvN` across 6 contexts proves polyamine catabolism (`SAT1`) is *lower* in senescence vs quiescence (`GSE268487`, $g = -2.06, p = 0.035$), showing it reflects general cell-cycle arrest rather than senescence specificity.
- **Repetitive Elements / 3D Chromatin (`108DvN`, `108DvO`, `108FvH`, `108FvI`) & Direct NAD+ Metabolomics (`108DvJ`) — Grade M (`UNRESOLVED`)**: Direct RepeatMasker TE BAM quantification and paired muscle NAD+ flux remain explicitly `bot_MISS` where raw SRA FASTQ/metabolomics are absent.

---

## Forensic Audit & Upgrade History (v2.1.0 → v3.0.0)

Every suite integrated into `enter-conjectures` undergoes an independent forensic audit before release:

- **v2.1.0 Audit (`Suite 108Cv` — 6 Fixes, see [`docs/AUDIT_108Cv_v2.1.md`](docs/AUDIT_108Cv_v2.1.md))**: Fixed `108CvD` zero-variance sample scaling, `108CvB` `ATP_Synthase` HGNC alias recovery (`ATP5A1`→`ATP5F1A`, 10/10 subunits), `108CvP` `A24_Immune_Differentiation` self-collinearity, `108CvT` true exercise-reversal gate, and `108CvE` empty-column schema cleanup.
- **v3.0.0 Audit (`Suites 108Dv` & `108F` — 6 Fixes, see [`docs/AUDIT_108Dv_108F_v3.md`](docs/AUDIT_108Dv_108F_v3.md))**:
  - **`D1` (`108Dv` Notebook Cell 12)**: Fixed raw JSON `false`/`true`/`null` syntax crash via `json.loads(...)` and extracted `EC2026_108Dv_VERIFIED_SUMMARY.json` + `EC2026_108Dv_BOUNDARY_LEDGER.csv`.
  - **`D2` (`108Dv` Future Imports & Paths)**: Hoisted misplaced `from __future__ import annotations` in `run_part1_108dv.py` & `run_part2_108dv.py` (fixing `SyntaxError`) and removed hardcoded sandbox paths.
  - **`F1` (`108FvH` & `108FvN` Live Recomputation)**: Mapped 36,282 Ensembl/Entrez IDs in `GSE268487` via NCBI `Homo_sapiens.gene_info.gz` (100% module coverage), proving `A08`/`A29` survive quiescence control while `cGAS_STING_IFN` and polyamine `Catabolism` do not.
  - **`F2` (`108FvQ` Paired `GSE8479` & BeadChip Collinearity Discovery)**: Recomputed exact paired `n=14` longitudinal $d_z$ (`O` vs `OE`), uncovered 100% BeadChip batch collinearity for `OE` (exclusive chips `1461896002`/`1461896003` vs 7 shared `Y`/`O` chips; flagged `BATCH_CONFOUNDED_CHIP_COLLINEAR`), removed 3 empty `GSE5086` `NaN` columns, and logged `bot_MISS[PUBLIC_SAMPLE_LEVEL_AGE_NOT_IN_GSE5086_SERIES_MATRIX]`.
  - **`F3` (`108FvA` Schema)**: Split `abund_spearman_r` / `imb_spearman_r` into `effect_metric` (`spearman_r` vs `hedges_g`), `abund_effect`, and `imb_effect`.
  - **`F4` (`108FvR` Baseline & Portability)**: Annotated `Baseline_BatchOnly` (`oof_auc = 0.170`) as a small-$N$ cross-fold intercept anti-correlation artifact (true chance = `0.500`), upgraded `cv_logistic_l2()` with `mean_fold_auc`, and made `OUT_DIR` env-configurable.

> **Provenance Note on `EC2026_108Dv_20Studies_Results.zip`**: The raw `EC2026_108Dv_20Studies_Results.zip` archive exceeded the 45 MiB build-sandbox transfer limit and could not be unpacked inside the VM. All 4 executable Python modules (`src/enter_conjectures/suite_108dv/`), the complete 20-study verified ledger (`results/108Dv/EC2026_108Dv_VERIFIED_SUMMARY.json`), the 5-item `bot_MISS` boundary ledger (`results/108Dv/EC2026_108Dv_BOUNDARY_LEDGER.csv`), the syntax-fixed Colab notebook, and the full design document are included and unit-tested.

---

## Repository Structure

```text
enter-conjectures/
├── README.md
├── pyproject.toml                         # v3.0.0 package specification
├── requirements.txt
├── LICENSE
├── docs/
│   ├── AUDIT_108Cv_v2.1.md                # Forensic audit for Suite 108Cv (v2.1.0)
│   ├── AUDIT_108Dv_108F_v3.md             # Forensic audit for Suites 108Dv & 108F (v3.0.0)
│   ├── Programme_EC2026_108Dv_Design.md   # Full 108Dv architectural specification
│   └── Programme_EC2026_108F_Design.md    # Full 108F architectural specification
├── notebooks/
│   ├── EC2026_Ageing_12Studies_ClaudeConjectures.ipynb
│   ├── Programme_108Cv_20Studies.ipynb
│   ├── Programme_108Dv_20Studies.ipynb    # Syntax-fixed (Cells 6, 8, 12 verified)
│   └── Programme_108F_20Studies.ipynb
├── src/enter_conjectures/
│   ├── __init__.py                        # __version__ = "3.0.0"
│   ├── data_fetch.py                      # Shared GEO/NCBI/Ensembl caching helpers
│   ├── pipeline_108B.py                   # Suite 108B (12 studies)
│   ├── suite_108cv/                       # Suite 108Cv (20 studies)
│   ├── suite_108dv/                       # Suite 108Dv (core, part1, part2, finalize)
│   └── suite_108f/                        # Suite 108F (core, phase1–4, package)
├── studies/
│   ├── 108BvA_srl_muscle_ageing/ ... 108BvL_integrated_maintenance_atlas_cv/
│   ├── 108Cv_run_suite.py
│   ├── 108Dv_run_suite.py
│   └── 108F_run_suite.py
├── results/
│   ├── 108BvA_*/ ... 108BvL_*/ + 108B_v2_MASTER_SUMMARY.{json,txt} + SHA256_MANIFEST.json
│   ├── 108Cv/                             # 20 studies + SHA256_MANIFEST.json (72 files)
│   ├── 108Dv/                             # EC2026_108Dv_VERIFIED_SUMMARY.json + BOUNDARY_LEDGER.csv
│   └── 108F/                              # 20 studies + 3 figures + SHA256_MANIFEST_108F.json (52 files)
└── tests/
    └── test_enter_conjectures.py          # Offline regression & SHA-256 verification suite
```

---

## Quickstart (CLI & Google Colab)

```bash
# 1. Install in editable mode
pip install -e .

# 2. Run the full offline regression & cryptographic integrity test suite
python3 -m unittest discover -s tests -v

# 3. Inspect verified summaries for Suites 108Dv and 108F
python3 studies/108Dv_run_suite.py --summary
python3 studies/108F_run_suite.py --summary
```

To re-run any suite in **Google Colab**, open the corresponding notebook under `notebooks/` (`EC2026_Ageing_12Studies_ClaudeConjectures.ipynb`, `Programme_108Cv_20Studies.ipynb`, `Programme_108Dv_20Studies.ipynb`, or `Programme_108F_20Studies.ipynb`). All four suites share the same open-access GEO/PRIDE/Ensembl caching conventions and enforce `ENTER-SIS 4.0 / 4.1` donor-level governance.

---

## License & Attribution

Released under the [MIT License](LICENSE). All primary datasets remain governed by their respective public repository licenses (NCBI GEO, PRIDE/ProteomeXchange, GTEx Portal, Ensembl, AnAge).
