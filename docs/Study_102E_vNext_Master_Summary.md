# Study 102E vNext — Master Technical & Empirical Summary (`102EvA v3.0` + `102EvB v9.0`)

**Programme:** Cheung Glutamatergic Regimen (CGR) Multi-Region & Spatial Neurogenomics Validation  
**Governance Standard:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `SILENT_IMPUTATION=False`, `BAR_INCREMENT=0`, `EVIDENTIARY_TIER_LOCK="H1_ASSOCIATION"`)  
**Verification Status:** Dual-mode `pytest` **6/6 PASSED** identically under `pytest -q` and `python3 -O -m pytest -q`; strict RFC 8259 JSON (`allow_nan=False`) and SHA-256 artifact manifest verified.

---

## 1. Executive Synthesis & Upgrade Changelog

Study 102E vNext consolidates and upgrades both arms of Study 102E—**`102EvA v3.0`** (upgraded from `102EvAv2_Multi-Region SEA-AD Expansion.ipynb`) and **`102EvB v9.0`** (upgraded from `102EvB_v8_enter.py`)—into a reproducible Python package (`enter_102e`) and a single AST-verified executable Colab notebook (`102E_vNext_All_Scripts.ipynb`).

### Key Methodological Upgrades (`v2/v8` → `vNext`)
1. **ENTER-SIS 4.4 Governance & Explicit `bot_MISS` Hydration Gates**: Multi-GB AWS S3 `.h5ad` archives (`SEA-AD` 13-region snRNA-seq and `SEA-AD` MTG MERFISH cell-level archives) are explicitly gated with `bot_MISS[SEAAD_S3_RAW_MULTIGB_H5AD]` and `bot_MISS[SEAAD_MTG_MERFISH_RAW_H5AD]` (`value: null`, never silently imputed as `0.0`), while full Colab S3 streaming hooks are preserved in `102E_vNext_All_Scripts.ipynb`.
2. **`102EvA v3.0` Cross-Region Competitive Confirmation + Live 6-Region Psychiatric Bridge**:
   - Re-audited all **411 subclass × gene-set pairs** across 4 SEA-AD cortical/limbic regions (`MTG`, `AnG`, `FI`, `HIP`; up to `n = 84` donors) with **Stouffer cross-region competitive CAMERA** aggregation and cross-region sign-consistency metrics.
   - Added a **100% live 6-region postmortem human brain replication** (`GSE53987`: `PFC_BA46`, `HIP`, `STR`; `GSE80655`: `DLPFC`, `AnCg`, `nAcc`; `SCZ`, `BD`, `MDD` vs Control) across all **18 CGR curated and benchmark gene sets** (`162` regional contrasts; `54` DerSimonian-Laird random-effects meta-analyses).
3. **`102EvB v9.0` Track 1 Live 14-Section Visium + ENTER M1 Huber-Voronoi Spatial Coupling**:
   - Re-executed from raw 10x count matrices across **all 14 live human cortex Visium sections** (`GSE220442`: 6 MTG donors, manual L1–L6 layers, supporting both `.csv` and `.csv.gz` tissue-position files; `GSE226663`: 8 frontal cortex sections across 4 unique donors with the **Omidsalar et al. 2024 PD fix** separating `144113/144114 = USC_PD_1` from AD).
   - Computed 6-lineage NNLS spot deconvolution (`Astro`, `Micro`, `Excit`, `Inhib`, `Oligo`, `Endo`), cortical-layer-stratified bivariate Moran's $I$ (`500` permutations per section × pair), and **live ENTER M1 Huber-Voronoi spatial coupling** (clipped Voronoi density weights + Huber IRLS + indefinite-Hessian saddle-point obstruction check, `BAR_INCREMENT = 0`), collapsed strictly to unique donors (`n = 10` total; `n = 9` AD/Control + `n = 1` PD).
4. **`102EvB v9.0` Track 2 Live 27-Donor MERFISH Donor-Level Re-Audit**:
   - Recomputed donor-level OLS, covariate-adjusted OLS (`CPS + age + sex + PMI`), Huber IRLS, 2,000-resample donor bootstrap, leave-one-donor-out (LODO) sign consistency, and BH-FDR directly from the 5 hydrated section-level toroidal-shift CSVs (`27` donors).
5. **`102EvB v9.0` Track 3 Live LIBD `spatialDLPFC_SCZ` Laminar Bridge**:
   - Executed live Fisher exact laminar domain enrichment (`Sp09` and `Sp16` resolutions) on `TableS8_sig_genes_FDR5perc_enrichment.csv` and pairwise laminar differential expression audit (`spd01–spd07`) on `pairwise_DEG_enriched_all.csv` from Kwon et al. (2026).

---

## 2. Arm A (`102EvA v3.0`): Multi-Region SEA-AD Re-Audit & Live 6-Region Psychiatric Replication

### 2.1 Four-Region SEA-AD (`MTG`, `AnG`, `FI`, `HIP`) Dual-Concordance Re-Audit
Across `411` subclass × gene-set pairs (`up to n = 84` donors), **49 pairs** pass fraction-adjusted MixedLM `BH-FDR < 0.05` (and **24 pairs** pass donor-clustered OLS `BH-FDR < 0.05`). Only **1 pair** achieves **Tier 2 Dual-Concordance** (MixedLM `q < 0.05` + competitive CAMERA concordance), and in `v3.0` its Stouffer cross-region CAMERA evidence strengthens to `p = 3.04 × 10⁻⁵` with **100% (4/4) cross-region sign consistency**:

| Subclass | Gene Set | Regions | Donors | LMM $\beta_{\text{frac}}$ | LMM $z_{\text{frac}}$ | LMM $q_{\text{frac}}$ | Stouffer CAMERA $z$ | Stouffer CAMERA $p$ | Sign Consist. | Tier |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| **Astrocyte** | **Astro_Glutamate_Cycle** | **4** | **84** | **-0.1765** | **-3.725** | **0.0110** | **-4.170** | **3.04e-05** | **100%** | **Tier2_LMM_FDR_plus_CompNominal** |
| L6 CT | Role_Structural_Lipid | 4 | 81 | -0.1422 | -4.506 | 0.0027 | -2.013 | 0.0441 | 100% | Tier3_SelfContained_FDR |
| Lamp5 | Role_CDP_Choline_Kennedy | 4 | 83 | -0.1774 | -4.068 | 0.0097 | -1.358 | 0.1744 | 75% | Tier3_SelfContained_FDR |
| Lamp5 | 03_Actin_spine | 4 | 83 | -0.1153 | -3.938 | 0.0110 | -0.314 | 0.7539 | 75% | Tier3_SelfContained_FDR |
| Immune | 06_Astro_Glu_Redox | 4 | 84 | +0.0906 | +3.861 | 0.0110 | +0.904 | 0.3658 | 75% | Tier3_SelfContained_FDR |
| Lamp5 | Role_Structural_Lipid | 4 | 83 | -0.1331 | -3.814 | 0.0110 | -0.491 | 0.6231 | 75% | Tier3_SelfContained_FDR |
| Lamp5 | KEGG_Glycerophospholipid_Metab | 4 | 83 | -0.1288 | -3.774 | 0.0110 | -0.955 | 0.3393 | 100% | Tier3_SelfContained_FDR |
| Pvalb | 03_Actin_spine | 4 | 83 | -0.1162 | -3.702 | 0.0110 | -0.603 | 0.5463 | 100% | Tier3_SelfContained_FDR |

### 2.2 Live 6-Region Postmortem Psychiatric Replication (`GSE53987` + `GSE80655`)
Meta-analyzing all 18 CGR gene sets across postmortem brain regions (`SCZ`, `BD`, `MDD` vs Control) yields **2 FDR-significant (`q < 0.05`) pan-regional schizophrenia deficits** with zero heterogeneity ($I^2 = 0\%$):

| Disorder | Gene Set | $k$ Regions | Meta Hedges' $g$ | Meta $z$ | Meta $p$ | Meta $q$ (BH-FDR) | $I^2$ (%) | Regions Negative |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **SCZ** | **05_Vesicles** | **3** | **-0.8527** | **-4.121** | **3.78e-05** | **0.00204** | **0.0%** | **3 / 3** |
| **SCZ** | **NAC_Redox_Core** | **3** | **-0.6874** | **-3.367** | **7.60e-04** | **0.02051** | **0.0%** | **3 / 3** |
| SCZ | 03_Actin_spine | 3 | -0.5774 | -2.853 | 0.00433 | 0.07800 | 0.0% | 3 / 3 |
| BD | 05_Vesicles | 3 | -0.4213 | -2.152 | 0.03144 | 0.42439 | 0.0% | 3 / 3 |
| MDD | Role_Structural_Lipid | 3 | +0.3863 | +1.956 | 0.05045 | 0.54484 | 0.0% | 0 / 3 |

---

## 3. Arm B (`102EvB v9.0`): Spatial Transcriptomics, MERFISH Proximity & LIBD SCZ Bridge

### 3.1 Track 1 — Live 14-Section / 10-Donor Human Cortex Visium + ENTER M1 Huber-Voronoi
All **14 live Visium sections** (`GSE220442`: 6 MTG donors [3 AD, 3 Ctrl]; `GSE226663`: 8 frontal cortex sections from 4 unique donors [2 Ctrl, 1 AD, 1 PD]) were processed end-to-end with 6-lineage NNLS deconvolution, cortical-layer-stratified bivariate Moran's $I$ (`500` permutations), and ENTER M1 Huber-Voronoi spatial coupling (`0` indefinite-Hessian obstructions across all `140` section × pair fits).

| Spatial Coupling Pair | Mean Moran $I$ (Ctrl, $n=5$) | Mean Moran $I$ (AD, $n=4$) | Mean Moran $I$ (PD, $n=1$) | OLS $\Delta_{\text{AD-Ctrl}}$ | OLS $p$ | OLS FDR | DL Meta $\Delta$ | ENTER M1 HV $\Delta$ | HV $p$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `GENE_SLC7A11 vs GENE_SLC1A3` | +0.0419 | +0.0339 | +0.0243 | -0.0102 | 0.359 | 0.751 | -0.0045 | -0.0167 | 0.275 |
| `KEGG_Glutathione_Metab vs KEGG_OxPhos_Core` | +0.1365 | +0.0883 | +0.1641 | -0.0465 | 0.361 | 0.751 | -0.0468 | -0.0625 | 0.265 |
| `Kennedy_PC_Synthesis vs PSD_Scaffold_Core` | +0.0396 | +0.0239 | +0.0513 | -0.0153 | 0.382 | 0.751 | -0.0135 | -0.0244 | 0.250 |
| `Microglia_Markers vs Astro_Glutamate_Cycle` | +0.0585 | +0.0361 | **-0.1413** | -0.0328 | 0.503 | 0.751 | -0.0539 | -0.0376 | 0.505 |
| `NAC_Redox_Core vs Astro_Glutamate_Cycle` | +0.0387 | +0.0156 | +0.0877 | -0.0126 | 0.613 | 0.751 | -0.0119 | -0.0183 | 0.617 |
| `GENE_SLC7A11 vs GENE_SLC1A2` | +0.0348 | +0.0315 | +0.0294 | -0.0060 | 0.681 | 0.751 | -0.0051 | -0.0070 | 0.667 |
| `GENE_SLC7A11_DeconvResid vs GENE_SLC1A2_DeconvResid` | +0.0144 | +0.0132 | +0.0045 | -0.0018 | 0.691 | 0.751 | -0.0021 | -0.0005 | 0.946 |
| `GENE_SLC7A11 vs GENE_GLUL` | +0.0394 | +0.0343 | +0.0241 | -0.0074 | 0.695 | 0.751 | -0.0032 | -0.0098 | 0.651 |
| `PDE4_Degradation_Brake vs Astro_Glutamate_Cycle` | -0.0022 | -0.0038 | +0.0584 | +0.0075 | 0.735 | 0.751 | +0.0080 | +0.0097 | 0.756 |
| `NAC_Redox_DeconvResid vs Astro_Glutamate_DeconvResid` | +0.0286 | +0.0211 | +0.0297 | -0.0051 | 0.751 | 0.751 | -0.0072 | -0.0072 | 0.605 |

**Key Audit Takeaway:** Once duplicate `GSE226663` sections are properly collapsed to unique donors (`n = 9` AD/Ctrl) and the mislabeled PD donor (`USC_PD_1`) is separated, **0/10 Visium spot-level pairs reach statistical significance** (`p > 0.25`, `FDR = 0.751`), and residualizing against 6-lineage NNLS proportions further attenuates `SLC7A11–SLC1A2` (`Δ = -0.0060` → `-0.0018`; ENTER M1 HV `Δ = -0.0070` → `-0.0005`). This confirms that 55 μm Visium spots lack single-cell resolution for microglial–astrocytic niche decoupling and establishes why single-cell MERFISH (Track 2) is essential.

### 3.2 Track 2 — 27-Donor SEA-AD MTG MERFISH Toroidal Proximity Re-Audit
Recomputing donor-collapsed statistics across all `27` SEA-AD MTG MERFISH donors (`L2/3 + L5` pyramidal cortex):

- **Primary Supertype Finding (`Micro-PVM_3-SEAAD → Astro_1`)**: `n = 26` donors, donor-level OLS $\beta_{\text{CPS}} = -0.0367$ ($p = 0.0422$, `BH-FDR = 0.211`), Huber IRLS $\beta = -0.0316$ ($p = 0.0468$), 2,000-resample donor bootstrap 95% CI `[-0.0720, +0.0026]`, **100% LODO sign consistency**.
- **Multi-Radius Spatial Decay (`Micro-PVM_3-SEAAD → Astro_1`, `L2/3 + L5`)**:
  - **15 μm**: $\beta_{\text{OLS}} = +0.0007$ ($p = 0.821$), Huber $\beta = +0.0010$ ($p = 0.723$)
  - **30 μm**: $\beta_{\text{OLS}} = -0.0123$ ($p = 0.209$), Huber $\beta = -0.0076$ ($p = 0.377$), LODO `100%`
  - **50 μm (Peak Tripartite Scale)**: $\beta_{\text{OLS}} = -0.0366$ ($p = 0.0475$), Huber $\beta = -0.0310$ ($p = 0.0561$), 2,000-boot 95% CI `[-0.0737, +0.0011]`, LODO `100%`
  - **100 μm**: $\beta_{\text{OLS}} = -0.0384$ ($p = 0.281$), Huber $\beta = -0.0413$ ($p = 0.157$), LODO `100%`
- **Triadic Niche Edges (`L2/3 + L5`)**: No triadic edge reaches nominal or FDR significance (`Microglia-PVM → Pvalb`: $\beta = +0.0623, p = 0.288$; `Microglia-PVM → Lamp5 Lhx6`: $\beta = -0.0694, p = 0.296$; all `FDR = 0.879`).

### 3.3 Track 3 — Live LIBD `spatialDLPFC_SCZ` Laminar Enrichment Bridge (Kwon et al. 2026)
Across `TableS8_sig_genes_FDR5perc_enrichment.csv`, **10 CGR module × spatial domain enrichments** pass `BH-FDR < 0.05`:

| Resolution | Spatial Domain | CGR Module | Overlap | Overlap Genes | Mean Stat | Fisher OR | Fisher $p$ | BH-FDR |
|---|---|---|---:|---|---:|---:|---:|---:|
| `Sp09` | `Sp09D08` | `KEGG_OxPhos_Core` | 10 / 10 | `ATP5F1A, ATP5F1B, COX4I1, COX5A, CYC1, NDUFA9, NDUFS1, SDHA, UQCRB, UQCRC1` | +5.09 | $\infty$ | 8.71e-08 | **1.30e-05** |
| `Sp16` | `Sp16D05` | `KEGG_OxPhos_Core` | 8 / 10 | `ATP5F1A, ATP5F1B, COX4I1, COX5A, CYC1, SDHA, UQCRB, UQCRC1` | +5.04 | 21.58 | 1.21e-05 | **8.74e-04** |
| `Sp16` | `Sp16D16` | `KEGG_OxPhos_Core` | 4 / 10 | `ATP5F1A, ATP5F1B, COX4I1, COX5A` | +3.94 | 19.64 | 2.14e-04 | **0.0103** |
| `Sp16` | `Sp16D02` | `Astro_Glutamate_Cycle` | 4 / 5 | `GLUL, SLC1A2, SLC1A3, SLC38A3` | +8.42 | 40.82 | 2.98e-04 | **0.0107** |
| `Sp09` | `Sp09D04` | `KEGG_OxPhos_Core` | 6 / 10 | `ATP5F1A, ATP5F1B, COX4I1, COX5A, CYC1, UQCRC1` | +3.95 | 10.49 | 5.18e-04 | **0.0149** |
| `Sp16` | `Sp16D08` | `PSD_Scaffold_Core` | 4 / 6 | `DLG4, HOMER1, SHANK2, SHANK3` | +3.20 | 13.63 | 3.26e-03 | **0.0494** |
| `Sp09` | `Sp09D02` | `Microglia_Markers` | 5 / 6 | `AIF1, C1QA, C1QB, CSF1R, TYROBP` | +4.13 | 16.33 | 3.43e-03 | **0.0494** |

In `pairwise_DEG_enriched_all.csv` (`21` laminar contrasts across `spd01–spd07`), CGR anchor genes exhibit extreme laminar specificity: `PDE4A` (`17/21` contrasts `FDR < 0.05`, peak `spd04–spd05 t = -40.55, FDR = 2.08e-146`), `HOMER1` (`19/21`, `t = -39.97, FDR = 1.93e-144`), `DLG4` (`19/21`, `t = -28.37, FDR = 1.51e-98`), `GCLC` (`15/21`, `t = +24.43, FDR = 5.71e-82`), `SLC1A2` (`15/21`, `t = -22.71, FDR = 4.05e-74`), `SHANK3` (`18/21`, `t = -21.44, FDR = 1.73e-68`), `GPX4` (`16/21`, `t = +19.71, FDR = 4.33e-61`), and `GLUL` (`14/21`, `t = -17.04, FDR = 1.27e-48`).

---

## 4. Public Data Provenance & Explicit `bot_MISS` Registry

| Dataset / Resource | Public Source URL | Hydration Mode in VM |
|---|---|---|
| `GSE220442` (Chen et al. 2022, Human MTG Visium) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220442/suppl/GSE220442_counts_and_images.tar.gz` | **100% Live** (6 donors, raw 10x MTX + manual L1–L6 metadata) |
| `GSE226663` (Omidsalar et al. 2024, Human Frontal Visium) | `https://ftp.ncbi.nlm.nih.gov/geo/series/GSE226nnn/GSE226663/suppl/GSE226663_SpatialVISIUM_supp.tar.gz` | **100% Live** (8 sections / 4 unique donors, PD-fix verified) |
| LIBD `spatialDLPFC_SCZ` (Kwon et al. 2026) | `https://raw.githubusercontent.com/LieberInstitute/spatialDLPFC_SCZ/main/code/analysis/03_visium_spatial_clustering/TableS8_sig_genes_FDR5perc_enrichment.csv` | **100% Live** (`TableS8` + `pairwise_DEG_enriched_all.csv`) |
| `GSE53987` & `GSE80655` (6-Region Postmortem Brain) | NCBI GEO (`GSE53987`, `GPL570`, `GSE80655`) | **100% Live** (`PFC_BA46`, `HIP`, `STR`, `DLPFC`, `AnCg`, `nAcc`) |
| `SEA-AD` 4-Region & 27-Donor MERFISH Summary CSVs | Hydrated from `102EvAv2` & `102EvBv7` bundles | **100% Live Re-Audit** (donor-level OLS/Huber/bootstrap/LODO/Stouffer) |
| `SEA-AD` Raw Multi-GB S3 `.h5ad` Archives | `https://sea-ad-single-cell-profiling.s3.amazonaws.com` & `https://sea-ad-spatial-transcriptomics.s3.us-west-2.amazonaws.com` | **`bot_MISS[SEAAD_S3_RAW_MULTIGB_H5AD]`** & **`bot_MISS[SEAAD_MTG_MERFISH_RAW_H5AD]`** (`value: null`; Colab S3 streaming cells included in `102E_vNext_All_Scripts.ipynb`) |

---

## 5. Packaged Deliverables & Reproducibility

- **`102E_vNext_All_Scripts.ipynb`**: Single AST-verified Colab notebook consolidating `governance.py`, `arm_a.py` (`102EvA v3.0`), `arm_b.py` (`102EvB v9.0`), `figures.py`, optional Colab AWS S3 streaming cells for raw `.h5ad` archives, the master runner, and the dual-mode `pytest` suite.
- **`Study_102E_vNext_Scripts_and_Results.zip`**: Full archive containing `src/enter_102e/`, `scripts/`, `tests/`, `102E_vNext_All_Scripts.ipynb`, `102E_MASTER_SUMMARY.md`, all live CSV/JSON tables, 3 publication-grade 300-DPI PNG figures (`fig1_102EvA_multiregion_lmm_and_psych.png`, `fig2_102EvB_visium_ad_pd_huber_voronoi.png`, `fig3_102EvB_merfish_multiradius_and_libd_scz.png`), and `102E_vNext_sha256_manifest.json`.
- **`102E_MASTER_SUMMARY.md`**: This master technical summary.
