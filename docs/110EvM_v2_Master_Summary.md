# Study 110EvM v2.0.0 (`110E-R3`) — Master Summary

**Direct ALS-FTD Splice-Junction Forensics (`GSE116622`), Resolution of the LeafCutter Alphabetical Contrast Sign-Flip Artifact, and Paired Frontal Cortex / Cerebellum Expression Atlas (`GSE67196`) across ALS20 & CGR12 Synapse Ledger Modules**

- **Study ID**: `110EvM` | **Version**: `2.0.0` | **Suite**: Programme EC-2026 `110E` (Track III — RNA Processing, Synaptic & ALS-FTD; Revision `110E-R3`) | **Governance**: `ENTER-SIS 4.4`
- **Primary Public Datasets**:
  - NCBI GEO `GSE116622` (Conlon et al. 2018 — `77` cerebellar RNA-seq samples, `109,608` LeafCutter splice junctions, `50,397` published significant junctions, `49,793` matched directly to raw sample-level PSI ratios)
  - NCBI GEO `GSE67196` (Prudencio et al. 2015 — `53` brain RNA-seq samples across `27` Frontal Cortex and `26` Cerebellum libraries = `26` paired within-donor `FCX`/`CER` donors across `c9ALS`, `sALS`, and `Healthy`)
- **Live Upstream Algorithms**: [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`enter_core 2.1.0`, `enter_cell 0.1.0`, `cgr_enter 8.1.0`)
- **Cross-Study Blueprints**: [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`110E`, `102BvD`/`102EvA`, `110EvZ`, `110EvY`, `110EvAE`/`110EvAF`) and [`cgr-v2.grok.me`](https://cgr-v2.grok.me) (Synapse Ledger / Cheung Glutamatergic Regimen)
- **Execution Timestamp (UTC)**: `2026-12-22T16:44:03Z`
- **Verification Status**: `19/19` sealed artifacts SHA-256 verified (`0 FAILED`); `7/7` dual-mode `pytest` PASS (`python3 -m pytest` and `python3 -O -m pytest`); `PUBLIC_DATA_ONLY=True`; `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`; `BAR_INCREMENT=0`.

---

## 1. Executive Upgrade Rationale: Two Major Forensic Corrections over `110EvM` (`110E-R2`)

Auditing the original `110E-R2` run of Study `110EvM` against the raw NCBI GEO supplementary files and series matrices uncovered **two critical upstream data/parsing bugs** that `110EvM v2.0.0` (`110E-R3`) definitively resolves:

1. **Resolution of the `GSE116622` LeafCutter Alphabetical Contrast Sign-Flip Artifact (`H110EvM_01: CONTRADICTED`)**:
   - In `110E-R2`, `110EvM` correlated the published summary table `GSE116622_sig.junctions.txt.gz` directly and reported **strongly negative** splicing correlations between ALS and FTD (`ALShigh vs FTD` $\rho = -0.467$, `C9 vs FTD` $\rho = -0.470$), making ALS and FTD appear transcriptionally opposite.
   - `110EvM v2.0.0` ingested the full **77-sample raw LeafCutter PSI ratio matrix** (`GSE116622_DS_leafcutter.ratios_Conlon_et_al_2018.txt.gz`, `109,608` junctions x `77` samples), matched all `77/77` samples via `!Sample_description_2` in `GSE116622_series_matrix.txt.gz`, and recomputed true `Case - Control` $\Delta\text{PSI}$ across all `49,793` matched significant junctions.
   - **Forensic Proof**: Because LeafCutter orders group levels alphabetically (`"ALShigh" < "Control"`, `"ALSlow" < "Control"`, `"C9" < "Control"`, whereas `"Control" < "FTD"`), the published table exported `ALShigh`, `ALSlow`, and `C9` as **`Control - Case`** (inverted: $\rho = -0.940$, $-0.957$, and $-0.934$ against true `Case - Control`), while exporting `FTD` as **`FTD - Control`** ($\rho = +0.949$). In addition, the published table masked non-significant entries to `0.0` (`61.1%` in `ALShigh`, `59.4%` in `C9`, `99.9%` in `ALSlow`).
   - When recomputed directly from the raw 77-sample PSI matrix (`Case - Control`), ALS and FTD are **strongly concordant in the same direction**: `ALShigh vs FTD` $\rho = +0.7641$ (active $|\Delta\text{PSI}|>0.05$: **$+0.8225$**), `C9 vs FTD` $\rho = +0.7152$ (active: **$+0.7905$**), and `ALShigh vs C9` $\rho = +0.8028$ (active: **$+0.8244$**). Meanwhile, `SOD1`-ALS (which lacks TDP-43 pathology) is decoupled (`FTD vs SOD1` $\rho = +0.0285$; `SOD1` SDI vs Control CR2 $p = 0.5946$).

2. **Full Rescue of `GSE67196` Frontal Cortex & Cerebellum Cohorts (`0 CTRL, 0 CER` -> `53/53` Samples, `26` Paired Donors)**:
   - In `110E-R2`, `110EvM` inferred diagnosis and tissue from raw count column names (`c.startswith("ALS")` and `c.endswith("_cer")`). Because every column in `GSE67196_Petrucelli2015_ALS_genes.rawcount.txt.gz` uses the cohort prefix `ALS###` (even for Healthy controls!) and the suffix `_cereb` (not `_cer`), `110E-R2` recorded `CTRL: 0`, `CER: 0`, and `20/20 null` module scores.
   - `110EvM v2.0.0` joins `GSE67196_series_matrix.txt.gz` cleanly across all `53/53` samples: **Frontal Cortex (`FCX`, `n=27`)** (`8 c9ALS`, `10 sALS`, `9 Healthy`) and **Cerebellum (`CER`, `n=26`)** (`8 c9ALS`, `10 sALS`, `8 Healthy`), unlocking **26 paired within-donor `FCX vs CER` contrasts** (`8 c9ALS`, `10 sALS`, `8 Healthy`) and confirming `C9ORF72` haploinsufficiency in `c9ALS` as an internal positive control (`FCX` $g = -1.99, p = 0.000568$; `CER` $g = -2.44, p = 0.000403$).

| Upgrade Dimension | `110EvM` (`110E-R2`) | `110EvM v2.0.0` (`110E-R3`) |
| :--- | :--- | :--- |
| `GSE116622` Splicing Data | Summary `sig.junctions` only (sign-flipped & zero-masked) | Full 77-sample raw LeafCutter PSI matrix (`109,608` junctions; `49,793` matched) + forensic sign-flip audit |
| `GSE116622` `ALShigh`/`C9` vs `FTD` | Reported `-0.467` / `-0.470` (sign-flip artifact) | Proved **+0.764 / +0.715** (`+0.823 / +0.790` on active junctions); `SOD1` negative genetic control verified |
| `GSE116622` Donor Inference | None | 77-sample Splicing Dysregulation Index (SDI) + CR2 donor-clustered OLS (clustering repeated subjects `NEUPK732LNT`, `NEUCW292DYJ`) |
| `GSE67196` Cohort Resolution | `FCX ALS: 27`, `CTRL: 0`, `CER: 0` (`20/20 null`) | `53/53` resolved (`FCX`: `8 c9ALS, 10 sALS, 9 Healthy`; `CER`: `8 c9ALS, 10 sALS, 8 Healthy`; `26` paired donors) |
| Module Architecture | 20 `ALS` modules (null in `GSE67196`) | 20 frozen `ALS` + 12 `CGR` Synapse Ledger modules (`cgr-v2.grok.me`), `32/32` certified via `enter_cell` |
| Paired Within-Donor Regional Polarity | None | `n=26` paired `FCX vs CER` contrasts via `enter_cell.paired_donor_contrast` + `cgr_enter.exact_donor_signflip_test` + Disease x Region interaction |
| Cross-Cohort & Robustness Audits | None | `GSE116622` splicing <-> `GSE67196` expression convergence (`5,580` genes), 35-target atlas, 15-gene LODO (`29/30`), Brown-Forsythe variance, 12-hypothesis Falsification Ledger, 6 300-DPI figures, SHA-256 seal (`19/19`), dual-mode `pytest` (`7/7`) |

---

## 2. Live `enter-genomics` Wiring & Cross-Study Inspirations

All core inferential primitives are imported and executed live from [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`enter_core 2.1.0`, `enter_cell 0.1.0`, `cgr_enter 8.1.0`) via `src/enter_110evm/enter_genomics_bridge.py`:

1. **`cgr_enter.singlecell_audit.audit_expression_scale`**: Audited `GSE67196` raw count matrix (`53` samples x `23,344` unique genes) prior to $\log_2(\text{CPM}+1)$ transformation (`detected_scale=RAW_COUNTS`, `integer_valued_fraction=1.000`, `max_sampled_count=1,188,198`, `is_consistent=True`).
2. **`enter_cell.scoring.compute_gene_universe_certificate`** (`CellScoringMethod.ENTER_PB_MATCHED_SCORE`): Certified all **32/32** modules (`ALS01`–`ALS20` and `CGR01`–`CGR12`) in `GSE67196` (`coverage_adequate=True`, weighted coverage $\ge 0.50$).
3. **`enter_cell.inference.donor_clustered_ols` (`ClusterVarianceKind.CR2`)**: Executed CR2 donor-clustered inference on `GSE116622` 77-sample SDI and top 60 ALS/CGR splice junctions (clustering repeated subjects `NEUPK732LNT` and `NEUCW292DYJ`) and on all `GSE67196` `FCX` and `CER` module contrasts (`ALS vs Healthy`, `c9ALS vs Healthy`, `sALS vs Healthy`, `c9ALS vs sALS`), paired with Huber M-estimation (`RLM`) and Brown-Forsythe dispersion tests (`110EvY` blueprint).
4. **`enter_cell.inference.paired_donor_contrast`**, **`cgr_enter.donor_inference.donor_cluster_interval`** (`2,000` bootstraps), and **`cgr_enter.donor_inference.exact_donor_signflip_test`**: Executed paired within-donor `Frontal Cortex vs Cerebellum` contrasts across all 32 modules in the `26` paired `GSE67196` donors (`102BvD`/`102EvA` paired-niche blueprint).
5. **Cross-Study Blueprints**: `ALS01`–`ALS20` and 35 priority targets (Suite `110E`); 12 `CGR01`–`CGR12` synaptogenesis/redox/bioenergetic modules (`cgr-v2.grok.me`); 15-gene LODO ablation (`110EvZ`); Brown-Forsythe variance-vs-mean (`110EvY`); 12-hypothesis Falsification Ledger, `bot_MISS[...]` witnesses, SHA-256 sealing, and dual-mode zero-bare-`assert` `pytest` (`110EvAE`/`110EvAF`).

---

## 3. `GSE116622` Forensic Splicing Audit & 77-Sample Spectrum

### 3.1 Proof of LeafCutter Alphabetical Contrast Sign-Flip (`n = 49,793` Matched Junctions)

| Published Column | Matched Junctions | Non-Zero Published | Zero Fraction Published | Spearman $\rho$ (Raw `Case-CTL` vs Published, NZ) | Same-Sign Fraction (NZ) | Inverted? | Inferred Published Direction |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `ALShigh` | 49,793 | 19,352 | 61.1% | **-0.9400** ($p < 10^{-300}$) | 8.9% | **Yes** | `Control - ALShigh` (INVERTED) |
| `ALSlow` | 49,793 | 53 | 99.9% | **-0.9568** ($p = 5.1 \times 10^{-29}$) | 3.8% | **Yes** | `Control - ALSlow` (INVERTED) |
| `C9` | 49,793 | 20,240 | 59.4% | **-0.9339** ($p < 10^{-300}$) | 9.4% | **Yes** | `Control - C9` (INVERTED) |
| `FTD` | 49,793 | 45,948 | 7.7% | **+0.9491** ($p < 10^{-300}$) | 92.2% | **No** | `FTD - Control` (STANDARD) |

### 3.2 True Raw `Case - Control` Cross-Group Splicing Concordance vs `110E-R2` Naive

| Group Pair | Raw $\rho$ (All `49,793`) | Active Junctions ($|\Delta\text{PSI}|>0.05$) | Raw $\rho$ (Active) | `110E-R2` Naive $\rho$ (All) | `110E-R2` Naive $\rho$ (Both NZ) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **`ALShigh` vs `FTD`** | **+0.7641** | 19,850 | **+0.8225** | -0.4679 | -0.8438 |
| **`C9` vs `FTD`** | **+0.7152** | 19,928 | **+0.7905** | -0.4706 | -0.8570 |
| **`ALShigh` vs `C9`** | **+0.8028** | 9,431 | **+0.8244** | +0.5093 | +0.8996 |
| **`ungrouped ALS` vs `ALShigh`** | **+0.8046** | 8,390 | **+0.8369** | — | — |
| `ALShigh` vs `ALSlow` | +0.5165 | 8,722 | +0.6200 | +0.0102 | +0.8679 |
| `C9` vs `ALSlow` | +0.5406 | 8,349 | +0.6365 | +0.0166 | +0.6591 |
| `C9` vs `SOD1` | +0.2532 | 9,277 | +0.3049 | — | — |
| `ALShigh` vs `SOD1` | +0.2442 | 9,625 | +0.2934 | — | — |
| **`FTD` vs `SOD1`** | **+0.0285** | 20,371 | **+0.0277** | — | — |

### 3.3 77-Sample Splicing Dysregulation Index (SDI) — CR2 Donor-Clustered Severity Staircase (`H110EvM_02: SUPPORTED`)

Scoring all 77 samples on the top `2,000` sign-concordant `C9`/`FTD` consensus splice junctions relative to `Control` (`n=6`, mean SDI `0.000`) reproduces a crisp biological severity hierarchy, with `SOD1` indistinguishable from `Control`:

| Sample Group | Samples (Clusters) | Mean SDI | SD | Hedges' $g$ vs CTL | CR2 $p$ | CR2 FDR | Huber $p$ | BF Var $p$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **`FTD`** | 8 (8) | **0.2910** | 0.0718 | **+4.479** | `2.92e-07` | **`2.04e-06`** | `5.32e-14` | `0.1808` |
| **`ALShigh`** | 14 (13) | **0.1114** | 0.0808 | **+1.482** | `0.000700` | **`0.00245`** | `0.000875` | `0.2239` |
| **`C9`** | 13 (13) | **0.1151** | 0.0904 | **+1.390** | `0.001234` | **`0.00288`** | `0.00964` | `0.0740` |
| **`ungrouped ALS`** | 17 (17) | **0.0815** | 0.0827 | **+1.049** | `0.004867` | **`0.00852`** | `0.01358` | `0.2646` |
| `ungrouped FTD` | 6 (6) | 0.0393 | 0.0379 | +0.922 | `0.1114` | `0.1560` | `0.05179` | `0.9397` |
| `ALSlow` | 8 (7) | 0.0371 | 0.0426 | +0.832 | `0.1353` | `0.1578` | `0.04324` | `0.6026` |
| **`SOD1`** (Neg. Control) | 5 (5) | **0.0095** | 0.0105 | **+0.279** | **`0.5946`** | **`0.5946`** | `0.09019` | `0.2539` |

### 3.4 Pervasive ALS20 & CGR12 Synapse Ledger Splice Disruption (`H110EvM_04: SUPPORTED`)

Across all 32 modules, **30/32 modules** harbor significant splice junctions (`1,051` junctions across `134` module-gene hits). The highest mean $|\Delta\text{PSI}|$ modules are `ALS12` (Lysosomal trafficking, `0.0918`), `ALS05` (ER stress/folding, `0.0790`), `ALS14` & `CGR07` (Glutathione/NAC redox, `0.0729`), `CGR01` (LTP Initiation, `0.0713`, `56` junctions), `CGR02` (TrkB/mTOR local translation, `0.0693`, `95` junctions), `ALS09` (TDP-43 RNA processing, `0.0682`), and `CGR10` (DXM/SIGMAR1 ER, `0.0678`).

Top individual `ALS20`/`CGR12` splice junctions at true raw `Case - Control` $\Delta\text{PSI}$ (note uniform same-sign agreement across `ALShigh`, `C9`, and `FTD`, contrasted with near-zero `SOD1`):

| Coordinate | Gene | Modules | Raw $\Delta\text{PSI}$ `ALShigh` | Raw $\Delta\text{PSI}$ `C9` | Raw $\Delta\text{PSI}$ `FTD` | Raw $\Delta\text{PSI}$ `SOD1` | CR2 FDR (`C9`) | CR2 FDR (`FTD`) |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `chr6:33441759:33442889` | **`SYNGAP1`** | `CGR04` | +0.107 | +0.125 | **+0.462** | -0.063 | `0.168` | **`0.000178`** |
| `chr4:138183305:138214585` | **`SLC7A11`** | `ALS14;CGR07` | +0.140 | +0.095 | **+0.388** | +0.019 | `0.168` | **`0.00123`** |
| `chr5:39021136:39074329` | **`RICTOR`** | `CGR02` | +0.120 | +0.103 | **+0.358** | -0.019 | `0.139` | **`0.000097`** |
| `chr5:150238748:150245161` | **`CAMK2A`** | `CGR01` | +0.075 | +0.156 | **+0.309** | +0.096 | `0.127` | **`0.000450`** |
| `chr3:173585034:173604279` | **`NLGN1`** | `CGR04` | +0.058 | +0.116 | **+0.304** | +0.055 | `0.083` | **`0.000450`** |
| `chr12:64495604:64496367` | **`TBK1`** | `ALS11` | +0.051 | +0.058 | **+0.282** | -0.011 | `0.168` | **`0.00184`** |
| `chr14:104792722:104795011` | **`AKT1`** | `CGR02` | +0.132 | +0.038 | **+0.281** | -0.026 | `0.168` | **`0.00225`** |
| `chr9:137163904:137167774` | **`GRIN1`** | `ALS07;CGR01;CGR10` | -0.079 | -0.083 | **-0.278** | +0.015 | `0.145` | **`0.000097`** |
| `chr9:27567164:27571136` | **`C9ORF72`** | `ALS12` | +0.066 | **+0.113** | **+0.273** | +0.044 | **`0.0310`** | **`0.000941`** |
| `chr7:44219522:44220060` | **`CAMK2B`** | `CGR01` | +0.105 | +0.170 | **+0.249** | -0.017 | `0.168` | **`0.0246`** |

---

## 4. `GSE67196` Rescued Frontal Cortex & Cerebellum Atlas (`n = 53` Samples, `26` Paired Donors)

### 4.1 Cohort Verification & `C9ORF72` Haploinsufficiency Positive Control

All `53/53` samples in `GSE67196_rawcount.txt.gz` (`23,344` unique genes; `100.0%` raw integer counts via `cgr_enter`) matched `GSE67196_series_matrix.txt.gz`:
- **Frontal Cortex (`FCX`, `n=27`)**: `8 c9ALS`, `10 sALS`, `9 Healthy`.
- **Cerebellum (`CER`, `n=26`)**: `8 c9ALS`, `10 sALS`, `8 Healthy`.
- **Paired Within-Donor Set (`n=26`)**: Every donor except `ALS100` (Healthy `FCX`-only, logged in `bot_MISS[GSE67196_UNPAIRED_DONOR_AND_NO_DEMOGRAPHICS]`).
- **Genotype-Specific `C9ORF72` Haploinsufficiency Control**:
  - `FCX`: `c9ALS vs Healthy` **$g = -1.986$ ($p = 0.000568$)**; `c9ALS vs sALS` **$g = -2.792$ ($p = 0.000012$)**; `sALS vs Healthy` $g = +0.520$.
  - `CER`: `c9ALS vs Healthy` **$g = -2.436$ ($p = 0.000403$)**; `c9ALS vs sALS` **$g = -2.323$ ($p = 0.000627$)**; `sALS vs Healthy` $g = -0.228$.

### 4.2 Regional ALS20 + CGR12 Module Differential Expression (`H110EvM_06: INCONCLUSIVE`, `H110EvM_07: PARTIALLY_SUPPORTED`)

At $n = 8$–$10$ per genotype arm, no single module clears `CR2 FDR < 0.05` across 32 tests (`H110EvM_06: INCONCLUSIVE`), but nominal CR2 + Huber M-estimation highlights biologically coherent, cross-study signals:

| Region | Contrast | Module | Module Name | Hedges' $g$ | CR2 $p$ | CR2 FDR | Huber $p$ | BF Var $p$ |
| :--- | :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| `FCX` | `c9ALS vs sALS` | **`ALS03`** | Sirtuin-associated metabolism | **+1.420** | `0.00363` | `0.116` | `0.000113` | `0.2596` |
| `FCX` | `ALS vs Healthy` | **`ALS05`** | ER stress and protein folding | **+1.223** | `0.00449` | `0.144` | `0.000651` | `0.5985` |
| `CER` | `ALS vs Healthy` | **`ALS10`** | ALS-associated RNA-binding proteins | **-1.142** | `0.00678` | `0.217` | `0.00697` | `0.4952` |
| `CER` | `c9ALS vs sALS` | **`CGR11`** | 11_Core_Piracetam_AMPA | **-1.399** | `0.00705` | `0.175` | `0.00339` | `0.8071` |
| `FCX` | `sALS vs Healthy` | `ALS05` | ER stress and protein folding | +1.361 | `0.00731` | `0.111` | `0.00193` | **`0.0407`** |
| `FCX` | `c9ALS vs Healthy` | `ALS03` | Sirtuin-associated metabolism | +1.379 | `0.00771` | `0.247` | `0.00721` | `0.3361` |
| `FCX` | `sALS vs Healthy` | `CGR08` | 08_Bioenergetic_NMN_NAD | +1.299 | `0.00980` | `0.111` | `0.00738` | `0.2062` |
| `FCX` | `sALS vs Healthy` | `CGR12` | 12_cAMP_PDE4_HAT_Axis | +1.247 | `0.01071` | `0.111` | `0.01887` | `0.8094` |
| `FCX` | `c9ALS vs sALS` | `ALS16` | Axonal metabolic support | -1.365 | `0.01088` | `0.160` | `0.00343` | `0.5054` |
| `CER` | `c9ALS vs Healthy` | `ALS10` | ALS-associated RNA-binding proteins | -1.368 | `0.01114` | `0.321` | `0.00707` | `0.3863` |
| `FCX` | `c9ALS vs sALS` | `ALS04` | ER-mitochondrial communication | -1.261 | `0.01628` | `0.160` | `0.000398` | `0.4118` |

- **Regional & Genotype Concordance (32 Modules)**: `c9ALS` and `sALS` correlate significantly in Cerebellum ($\rho = +0.516, p = 0.00250$) but diverge more strongly in Frontal Cortex ($\rho = +0.252, p = 0.164$). `FCX` vs `CER` overall ALS concordance is modest ($\rho = +0.319, p = 0.0749$).

### 4.3 Paired Within-Donor `Frontal Cortex vs Cerebellum` Polarity (`n = 26` Donors, `H110EvM_08: SUPPORTED`)

Across the `26` paired donors, **23 of 32 modules** pass exact donor sign-flip `FDR < 0.05`, establishing a sharp baseline cortical-vs-cerebellar transcriptional division of labor:

| Module | Module Name | Mean $\Delta (\text{FCX} - \text{CER})$ | Donors $\text{FCX} > \text{CER}$ | Exact Sign-Flip FDR | ALS vs CTL Delta $g$ ($p$) | `c9ALS` vs `sALS` Delta $g$ ($p$) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **`ALS10`** | **ALS-associated RNA-binding proteins** | **-1.329** | **0 / 26** | **`0.0004`** | **+0.816 (`0.0248`)** | **+1.021 (`0.0512`)** |
| `ALS15` | Oligodendrocyte maintenance | +1.288 | 24 / 26 | `0.0004` | -0.127 (`0.770`) | +0.383 (`0.420`) |
| `CGR05` | 05_Synaptic_Vesicle_Cycle | +1.278 | **26 / 26** | `0.0004` | +0.631 (`0.164`) | +0.729 (`0.160`) |
| `ALS07` | Glutamatergic signaling | +1.040 | **26 / 26** | `0.0004` | +0.398 (`0.268`) | +0.355 (`0.466`) |
| `CGR03` | 03_Actin_Spine_Remodeling | +0.944 | **26 / 26** | `0.0004` | -0.001 (`0.998`) | -0.200 (`0.690`) |
| `ALS13` | Chaperonin coordination | -0.829 | 3 / 26 | `0.0004` | -0.351 (`0.395`) | -0.797 (`0.127`) |
| `ALS05` | ER stress and protein folding | -0.685 | 1 / 26 | `0.0004` | -0.125 (`0.712`) | -0.264 (`0.596`) |
| `CGR10` | 10_Core_DXM_SIGMAR1_ER | +0.623 | **26 / 26** | `0.0004` | +0.160 (`0.722`) | +0.679 (`0.162`) |
| `CGR07` | 07_NAC_Redox_GSH_Core | +0.470 | **26 / 26** | `0.0004` | -0.428 (`0.329`) | -0.359 (`0.488`) |

**Mechanistic Insight**: `ALS10` (ALS-associated RNA-binding proteins: `FUS`, `HNRNPA1`, `HNRNPA2B1`, `MATR3`, `TIA1`, `TAF15`, `EWSR1`) is normally far higher in Cerebellum than Frontal Cortex in **26/26 donors** (`mean_diff = -1.329`, `FDR = 0.0004`). It is the **sole module showing a nominal Disease x Region interaction** (`ALS vs Healthy` delta $g = +0.816, p = 0.0248$; `c9ALS vs sALS` delta $g = +1.021, p = 0.0512$) because ALS—especially `c9ALS`—selectively erodes cerebellar `ALS10` RBP reserves, directly linking the cerebellar splicing explosion in `GSE116622` to cerebellar RBP depletion in `GSE67196`.

---

## 5. Cross-Cohort Convergence, LODO Sensitivity & 35-Target Atlas

- **Cross-Cohort `GSE116622` Splicing <-> `GSE67196` Expression Convergence (`H110EvM_09: SUPPORTED`)**: Across `n = 5,580` shared spliced genes, genes with larger `C9` cerebellar splicing shifts (`max |raw dPSI|`) in `GSE116622` exhibit significantly larger `c9ALS vs Healthy` expression perturbation (`|Cohen's d|`) in `GSE67196` **Cerebellum** ($\rho = +0.0783, p = 4.71 \times 10^{-9}$) and **Frontal Cortex** ($\rho = +0.0672, p = 5.05 \times 10^{-7}$).
- **15-Gene Leave-One-Driver-Out (LODO) Ablation (`H110EvM_10: SUPPORTED`)**: Across `FCX` and `CER` (`30` total prespecified ablations), **29/30 (96.7%)** preserve module effect sign.
- **35-Priority-Target Atlas (`H110EvM_11: INCONCLUSIVE` at `FDR < 0.05`)**: While `0` target-region pairs pass within-region `FDR < 0.05` for pooled `ALS vs Healthy`, top nominal shifts include `FCX | FUS` ($g = -0.849, p = 0.00842$), `CER | C9ORF72` ($g = -0.879, p = 0.00844$; driven by `c9ALS` $g = -2.436, p = 0.000403$), `FCX | NAMPT` ($g = +1.047, p = 0.0187$), `CER | KALRN` ($g = +1.126, p = 0.0220$), `FCX | TARDBP` ($g = +0.922, p = 0.0292$), `CER | NAMPT` ($g = +0.955, p = 0.0319$), `CER | GRIN1` ($g = -0.781, p = 0.0477$), and `CER | FUS` ($g = -0.686, p = 0.0482$).

---

## 6. 12-Hypothesis Falsification Ledger & Missingness Witnesses

**Verdict Distribution**: `SUPPORTED: 6` | `PARTIALLY_SUPPORTED: 2` | `INCONCLUSIVE: 2` | `CONTRADICTED: 1` | `NOT_IDENTIFIABLE: 1`

| ID | Prespecified Hypothesis | Verdict | Grounded Evidence |
| :--- | :--- | :--- | :--- |
| `H110EvM_01` | Apparent negative ALS-vs-FTD splicing correlation in `110E-R2` ($\rho=-0.47$) reflects true biological opposition. | **CONTRADICTED** | Raw 77-sample recomputation proves alphabetical contrast inversion (`ALShigh` $\rho=-0.940$, `C9` $\rho=-0.934$, `FTD` $\rho=+0.949$). True `Case-Control` correlations are strongly positive: `ALShigh vs FTD` $\rho=+0.7641$, `C9 vs FTD` $\rho=+0.7152$. |
| `H110EvM_02` | TDP-43-spectrum groups (`FTD`, `C9`, `ALShigh`) show elevated donor-clustered SDI vs Controls in `GSE116622`. | **SUPPORTED** | `FTD` $g=+4.48$ (`FDR=2.04e-06`), `ALShigh` $g=+1.48$ (`FDR=0.00245`), `C9` $g=+1.39$ (`FDR=0.00288`). |
| `H110EvM_03` | `SOD1`-ALS acts as a negative genetic control decoupled from the `C9`/`ALShigh`/`FTD` splicing axis. | **PARTIALLY_SUPPORTED** | `FTD vs SOD1` $\rho=+0.0285$ and `SOD1` SDI vs CTL $g=+0.28$ ($p=0.5946$), with weak residual `C9 vs SOD1` $\rho=+0.2532$. |
| `H110EvM_04` | `ALS20` and `CGR12` Synapse Ledger modules exhibit pervasive splice-junction disruption in `GSE116622`. | **SUPPORTED** | `30/32` modules hit (`1,051` junctions across `134` module-gene hits); top mean $|\Delta\text{PSI}|$: `ALS12`, `ALS05`, `ALS14`. |
| `H110EvM_05` | `GSE67196` passes `cgr_enter` raw-count audit and `32/32` modules achieve $\ge 50\%$ coverage with full `FCX`+`CER` resolution. | **SUPPORTED** | `RAW_COUNTS` (`100%` integer); `32/32` pass coverage; `53/53` samples resolved (`27 FCX`, `26 CER`). |
| `H110EvM_06` | `GSE67196` `FCX` or `CER` shows `CR2 FDR < 0.05` module dysregulation. | **INCONCLUSIVE** | `0` modules clear `CR2 FDR < 0.05` at $n=8$–$10$/arm (strongest nominal: `FCX\|ALS05` $p=0.00449$, `CER\|ALS10` $p=0.00678$, `FCX\|c9 vs sALS\|ALS03` $p=0.00363$). |
| `H110EvM_07` | `c9ALS` and `sALS` diverge transcriptionally in `GSE67196` `FCX` or `CER`. | **PARTIALLY_SUPPORTED** | `0` `CR2 FDR < 0.05` modules, but `FCX` `c9 vs sALS` concordance is low ($\rho=+0.252$) vs `CER` ($\rho=+0.516$), and `C9ORF72` haploinsufficiency is sharp (`FCX` $g=-1.99$, `CER` $g=-2.44$). |
| `H110EvM_08` | Paired within-donor `FCX vs CER` contrasts (`n=26`) reveal robust regional `ALS20`/`CGR12` polarity. | **SUPPORTED** | `23/32` modules pass exact sign-flip `FDR < 0.05`; `ALS10` shows nominal Disease x Region interaction ($p=0.0248$). |
| `H110EvM_09` | Splicing dysregulation in `GSE116622` converges with expression perturbation magnitude in `GSE67196`. | **SUPPORTED** | Across `5,580` shared genes: `CER` $\rho=+0.0783$ ($p=4.71\times 10^{-9}$), `FCX` $\rho=+0.0672$ ($p=5.05\times 10^{-7}$). |
| `H110EvM_10` | `GSE67196` module directions survive 15-gene LODO ablation across `FCX` and `CER`. | **SUPPORTED** | `29/30` (`96.7%`) preserve sign. |
| `H110EvM_11` | Suite `110E` 35 priority targets show `FDR < 0.05` pooled `ALS vs Healthy` shifts in `GSE67196`. | **INCONCLUSIVE** | `0` pooled `ALS vs Healthy` target-region pairs pass `FDR < 0.05` (genotype-specific `C9ORF72` in `c9ALS` reaches $p=0.000403$). |
| `H110EvM_12` | Bulk cerebellar/cortical RNA-seq and PSI ratios alone establish cell-autonomous causality or electrophysiology. | **NOT_IDENTIFIABLE** | Governed by `ENTER-SIS 4.4` claim ceiling. |

### Missingness Witnesses (`MISSINGNESS_LEDGER_110EvM_v2.json`)
- `bot_MISS[GSE116622_SUBJECT_ID_NA]`: `47/77` samples have `subject_id=NA`; known repeated subjects (`NEUPK732LNT`, `NEUCW292DYJ`) are clustered via CR2 OLS while `NA` samples remain singleton clusters without fabricated links.
- `bot_MISS[GSE116622_PUBLISHED_ZERO_MASKING_AND_SIGNFLIP]`: Published `sig.junctions` zero-masks non-significant cells and inverts `ALShigh`/`ALSlow`/`C9` signs; all primary analyses use the raw 77-sample PSI matrix.
- `bot_MISS[GSE67196_UNPAIRED_DONOR_AND_NO_DEMOGRAPHICS]`: Donor `ALS100` lacks Cerebellum RNA-seq (excluded from `n=26` paired test without imputation); GEO series matrix omits Age/Sex/PMI.
- `bot_MISS[NYGC_SUPERSERIES_OVERLAP_GSE137810]`: `GSE116622` belongs to NYGC SuperSeries `GSE137810` (shared with `GSE153960` and `GSE308462`); do not pool as independent replication cohorts.

---

## 7. Publication-Grade Figures & Cryptographic Seal

All 6 figures (`results/figures/`, 300 DPI) and all 13 JSON/TSV files are SHA-256 sealed in `results/SHA256_MANIFEST_110EvM_v2.json` (`19 OK, 0 FAILED`):

1. `Fig01_GSE116622_SignFlip_Forensics_and_Concordance.png` — Proof of LeafCutter alphabetical sign-flip (`ALShigh`, `C9` inverted vs `FTD` standard) and true raw `Case - Control` concordance vs `110E-R2` naive correlations.
2. `Fig02_GSE116622_77Sample_SDI_Spectrum.png` — 77-sample cerebellar Splicing Dysregulation Index distribution across all 8 groups (`FTD > ALShigh ~ C9 > ungrouped ALS > ALSlow > SOD1 ~ Control`) and CR2 Hedges' $g$.
3. `Fig03_ALS20_CGR12_Module_Splicing_and_Top_Junctions.png` — Top 18 spliced `ALS20`/`CGR12` modules and heatmap of the top 16 ALS/CGR/Target-35 splice junctions (`SYNGAP1`, `SLC7A11`, `RICTOR`, `CAMK2A`, `NLGN1`, `TBK1`, `GRIN1`, `C9ORF72`) at true raw $\Delta\text{PSI}$.
4. `Fig04_GSE67196_FCX_CER_ALS20_CGR12_Heatmap.png` — Full `32`-module x `8`-contrast (`FCX` & `CER`: `ALS`, `c9ALS`, `sALS`, `c9 vs sALS`) Hedges' $g$ atlas in `GSE67196`.
5. `Fig05_GSE67196_Paired_FCX_vs_CER_Polarity.png` — Paired within-donor `FCX - CER` polarity (`n=26`, `23/32` exact sign-flip `FDR < 0.05`) and ALS Disease x Region interaction (`ALS10`).
6. `Fig06_Target35_Atlas_and_LODO_Sensitivity.png` — Top 16 Suite `110E` Priority-35 target shifts across `FCX`/`CER` and 15-gene LODO ablation (`29/30` sign-preserved).
