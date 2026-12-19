# ENTER-CONJECTURES (`enter-conjectures`, v2.1.0)

**Programme EC-2026: 32-Study Open-Access Ageing & Longevity Genomics Repository**  
*Empirically testing ageing-adjacent hypotheses from Anthropic's Claude Conjectures (Catalog I: Genome Gazing) under strict `ENTER-SIS 4.0` epistemic governance (`BAR_INCREMENT = 0`, `bot_MISS != 0.0`, zero synthetic data, leakage-free validation, SHA-256 provenance).*

`enter-conjectures` v2.1 consolidates **two complete open-access computational ageing & longevity programmes** into a single reproducible repository:

1. **Suite 108B (`108BvA`–`108BvL`, 12 studies, v2.0)** — First-generation live-data validation of 12 ageing-adjacent Claude Conjectures across skeletal muscle, human dermal fibroblasts, primary myoblasts, amphibian comparative genomes, AnAge longevity traits, and leakage-free Ridge biological age clocks.
2. **Suite 108Cv (`108CvA`–`108CvT`, 20 studies, v2.1 Audit-Remediated)** — Second-generation deep dissection across **13 harmonized live public expression cohorts**, **2 EPIC/EPICv2 methylation cohorts (`GSE268218`, `GSE276957`)**, Ensembl Compara (9 vertebrates), NCBI Datasets v2 (6 amphibian genomes + *X. laevis* homoeologs), AnAge, and GRCh38.p14 coordinates — **upgraded in v2.1 with all 6 forensic code/data audit hotfixes patched in source code and live-recomputed**.

---

## Key Scientific Headlines (v2.1 Verified)

- **Chaperone & Stoichiometric Collapse (`108BvH`, `108CvA`, `108CvB`)**: Using shared-reference individual complex imbalance (`D_{complex,i}`), **CCT/TRiC** does **not** collapse in aged skeletal muscle (`GSE117525` `g = +0.024, p = 0.89`; `GSE167186` `g = -0.33, p = 0.28`), whereas **ATP Synthase (`Cat_I_DoubleCollapse` in 3 cohorts after v2.1 legacy HGNC alias recovery)**, **Mitochondrial Complex I**, **Mitochondrial Ribosome**, and **Nuclear Pore** undergo coordinated stoichiometric decoupling and abundance loss (`19/60` imbalance tests FDR < 0.05).
- **Centenarian Immune Epigenetic Remodeling (`108CvO` — v2.1 Critical Fix)**: Fixing an `EL`-prefix sample-splitting bug in `GSE276957` (`n=16` verified centenarians aged 100–110+ vs `n=9` controls aged 60–82) **eliminated** the v2.0 false-positive `cg13727808` (`p = 0.751, FDR = 0.871`) and unmasked **6 true FDR-significant centenarian immune CpGs**: hypomethylation at **`PDCD1` (`cg07281781`, `Δβ = -0.034, FDR = 0.0025, FDR_sex_adj = 0.0055`)**, **`NFKB1` (`cg21583111`, `Δβ = -0.050, FDR = 0.0210, FDR_sex_adj = 0.0039`)**, and **`LAG3` (`cg01820374`, `Δβ = -0.055, FDR = 0.0288`)**, paired with hypermethylation at naive T-cell identity loci **`TCF7` (`+0.090, FDR = 0.0210`)**, **`CD28` (`+0.120, FDR = 0.0251`)**, and **`IL7R` (`+0.098, FDR = 0.0489`)**.
- **Exercise-Reversible vs Non-Reversible Ageing Modules (`108BvA`, `108CvD`, `108CvT`)**:
  - True `SRL` (`ENSG00000185739`, `chr16:4189369-4242283`, `21/21` transcripts overlapping `rs58255304`) declines with resistance training in older muscle (`dz = -0.987, p = 0.00174, q = 0.0116`) and declines from infant to adult muscle (`GSE257558` `g = -1.516, p = 0.0438`).
  - Under the tightened v2.1 exercise-reversal gate in `108CvT`, **3 modules show genuine bidirectional reversal** against frailty or pan-tissue ageing: **`A27_Cellular_Proliferation`** (`Frail g = -0.428` → `Ex dz = +0.636`), **`A16_OXPHOS`** (`Frail g = -0.684, Meta β = -0.070` → `Ex dz = +0.575`), and **`A08_Nuclear_Lamina`** (`Frail g = +0.446` → `Ex dz = -0.512`).
- **Leakage-Free Biological Age Clock & Pediatric-Calibrated HGPS (`108BvL`, `108CvS`)**:
  - Internal nested 5-fold CV on healthy `GSE113957` (`n=133`, HGPS held out) achieves `M3 R² = 0.391, r = 0.629, MAE = 16.5y` (vs random-module negative control `R² = -0.011`).
  - External validation on `GSE226189` (`n=82` GESTALT) under v2.1 within-cohort z-standardization reduces `M3` `MAE` from `79.7y` (`R² = -18.01`) to `17.2y` (`R² = -0.317`), yet `Pearson r = 0.117` remains flat — proving a genuine cross-cohort fibroblast rank-order failure for compact 12-module clocks.
  - Benchmarking held-out HGPS (`n=10`) against held-out healthy children (`age <= 10y`) separates Ridge regression-to-the-mean (`+30.3y` to `+34.6y`) from **true pediatric-calibrated HGPS biological age acceleration: `+20.0y` (`M1 Mean`, `g = 2.23, p = 3.12e-6`) and `+13.9y` (`M3 Combined`, `g = 1.54, p = 0.0167`)**, whereas dispersion-only `M2` is null (`+9.4y, p = 0.235`).
- **TPE-OLD Telomere Distance Gradient (`108BvI`, `108CvM`)**: Age-associated transcriptional shifts are null in the immediate `<1 Mb` subtelomere (`P_perm = 0.907`) but significantly enriched in the `1–5 Mb` TPE-OLD chromatin-looping zone (`P_perm = 0.0010`).
- **Familial Longevity Null in Offspring (`108CvP`)**: After removing `A24_Immune_Differentiation` self-collinearity (`age+sex` model: `β = -0.117, SE = 0.131, p = 0.374`), **0/30 modules** differ between Leiden Longevity Study offspring and partner controls (`FDR < 0.05`), while **3/30 modules** differ in long-lived nonagenarian siblings (`FDR < 0.05`).

---

## v2.0 → v2.1 Forensic Audit Remediations (Suite `108Cv`)

Full technical audit trail is archived in [`docs/AUDIT_108Cv_v2_to_v2_1.md`](docs/AUDIT_108Cv_v2_to_v2_1.md) and [`docs/ec2026_108cv_detailed_interpretation.md`](docs/ec2026_108cv_detailed_interpretation.md).

| # | Severity | Study | Defect Caught in v2.0 Audit | v2.1 Fix & Live-Recomputed Impact |
|---|---|---|---|---|
| 1 | **CRITICAL** | `108CvO` | `EL`-prefix string filter misassigned 6 centenarians to `Ctrl` and 8 controls to `EL` (`n=18` vs `n=7`). | Replaced with canonical numeric-ID join to verified metadata (`age_num >= 100`: `n=16` EL vs `n=9` Ctrl) + sex-adjusted OLS + GENCODE v36 gene map. False `cg13727808` vanished (`p = 0.751`); **6 true FDR < 0.05 CpGs** emerged (`PDCD1`, `TCF7`, `NFKB1 cg21583111`, `CD28`, `LAG3`, `IL7R`), with **`PDCD1` & `NFKB1`** surviving sex-adjusted FDR < 0.01. |
| 2 | **HIGH** | `108CvS` | Zero-shot `GSE226189` collapsed (`R² = -18.0`); raw HGPS acceleration (`+48.6y`) lacked pediatric baseline. | Added within-cohort z-std transfer check (`M3 MAE = 17.2y, r = 0.117`, separating scale offset from rank failure) and pediatric (`<=10y`) calibration (**true HGPS acceleration = `+13.9y` (`M3`, `p = 0.0167`) / `+20.0y` (`M1`, `p = 3.12e-6`)**). |
| 3 | **MODERATE** | `108CvB` | `ATP_Synthase` modern HGNC symbols (`ATP5F1A–ATP5PO`) gave `n_subunits = 0` (`NaN`) in both fibroblast cohorts. | Added `HGNC_LEGACY_ALIAS_MAP` & `resolve_genes()` in `core_108cv.py`; recovered **10/10 subunits** in both cohorts. `GSE113957` now classifies as **`Cat_I_DoubleCollapse`** (`imb rho = +0.201, p = 0.0205`; `abund rho = -0.462, p = 2.17e-8`), joining both muscle cohorts. |
| 4 | **MODERATE** | `108CvP` | `A24_Immune_Differentiation` self-collinearity (`y = A24` adjusted for `immune_proxy = A24` → `β = -3.93e-15`). | Excluded `immune_proxy` when modeling `y = A24` (`age+sex` only): `β = -0.1173, SE = 0.1314, p = 0.3741, FDR = 0.9837`. |
| 5 | **MODERATE** | `108CvT` | `ex_rev` ignored `Frail_p < 0.05`, falsely ranking `A28_Cellular_Senescence` (`Frail p = 0.619`) `#1`. | Tightened `ex_rev` to require opposite-sign `Frail_p < 0.05` or `Meta_Age_p < 0.05`, synced fixed `A24`, and filtered `top_exercise_reversed` to the **3 true reversals** (`A27`, `A16`, `A08`). |
| 6 | **MINOR** | `108CvE` | `108CvE_epigenetic_memory_classification.csv` emitted 100%-`NaN` `db_Tissue`/`db_10d` columns. | Replaced with observed `GSE268218` strata (`db_0h/q_0h`, `db_72h/q_72h`, `db_7d/q_7d`); zero empty columns. |

---

## Complete Study Index (32 Studies)

### Suite 108B (`108BvA`–`108BvL`, v2.0)

| Study ID | Topic & Claude Conjecture Link | Primary Live Cohorts / Databases | Verified v2.0 Outcome |
|---|---|---|---|
| `108BvA` | `SRL` (`ENSG00000185739`) muscle calcium & exercise | Ensembl GRCh38, `GSE117525`, `GSE257558` | `21/21` transcripts overlap `rs58255304`; paired older exercise `dz = -0.987 (q = 0.0116)`; Adult vs Infant `g = -1.516 (p = 0.0438)` |
| `108BvB` | Amphibian `BRCA1` / HRR backup (`Ch. VIII, XI`) | NCBI Datasets v2 (6 species) | *X. laevis* `.L`/`.S` fix recovered `12/15` genes; *L. leishanense* co-absent `BRCA1`/`BARD1`/`NBR1` |
| `108BvC` | `POLE1` replication fidelity in ageing (`Ch. VIII, XIII`) | `GSE113957`, `GSE268487` | Senescence repression of `POLE`/`POLE2`; fibroblast age correlation mapped |
| `108BvD` | `NAD+` salvage/cleavage (`NAMPT`/`CD38`/`SARM1`) | `GSE117525`, `GSE113957`, `GSE268487` | Muscle frailty & senescence imbalance quantified across 12 NAD genes |
| `108BvE` | Polyamine / hypusination (`DHPS`/`DOHH`/`EIF5A`) | `GSE268487`, `GSE262856`, `GSE113957` | Senescence vs quiescence & fibroblast age trajectories |
| `108BvF` | Mitochondrial RNA maintenance (`Ch. III/IV`) | `GSE117525`, `GSE167186`, `GSE113957` | Coordinated mito-RNA processing decline in frailty & sarcopenia |
| `108BvG` | Arisong-adjacent UBE2/proteostasis axis (`Ch. VII, XVI`) | `GSE113957`, `GSE268487` | UBE2 family senescence/ageing shifts catalogued |
| `108BvH` | Chaperonin CCT/TRiC coordination (`Ch. VII, V`) | `GSE117525`, `GSE113957` | Muscle CCT `Δr = -0.2005`, 1,000-iter perm `p = 0.8402` (underpowered; resolved in `108CvA`) |
| `108BvI` | Telomere TPE-OLD distance gradient (`Ch. V/VI`) | `GSE113957`, GRCh38 coords | `<1 Mb` null (`P_perm = 0.907`); **`1–5 Mb` TPE-OLD enriched (`P_perm = 0.0010`)** |
| `108BvJ` | Centenarian immune & checkpoint remodelling | `GSE65515`, `GSE237029`, `GSE276957` | CD4/PBMC immune ageing profiles |
| `108BvK` | Myoblast calcium-locus epigenetic memory (`GSE268218`) | `GSE268218` (660 EPIC CpGs) | `Tissue_Aged = 10` vs `Tissue_Young = 0`; timepoint-adjusted FDR hits `0/660` |
| `108BvL` | 12-module ageing atlas & leakage-free Ridge clock | `GSE113957` (`n=133`), AnAge | `28/84` atlas FDR hits; nested 5-fold CV `R² = 0.2425, r = 0.4674, MAE = 20.43y` |

### Suite 108Cv (`108CvA`–`108CvT`, v2.1 Audit-Remediated)

| Study ID | Focus | Key Cohorts / Sources | Verified v2.1 Finding |
|---|---|---|---|
| `108CvA` | CCT/TRiC shared-reference imbalance & exercise | `GSE113957`, `GSE226189`, `GSE117525`, `GSE167186` | CCT does not decouple in frail/sarcopenic muscle; modest fibroblast age abundance shift |
| `108CvB` | 15-complex stoichiometric imbalance atlas (**v2.1 Fixed**) | 4 cohorts (60 complex-cohort tests) | `ATP_Synthase` recovered (`10/10` subunits) → **`Cat_I_DoubleCollapse` in 3/4 cohorts**; `19/60` imbalance FDR < 0.05 |
| `108CvC` | Bulk deconvolution vs snRNA-seq inversion check | `GSE117525`, `GSE167186` | Bulk fiber-type/immune deconvolution completed (`h5py` snRNA-seq typed `bot_MISS`) |
| `108CvD` | `SRL` splicing, muscle ageing & exercise reversal | `GSE117525`, `GSE167186`, `GSE257558` | Exercise downregulates `SRL` in older muscle; developmental decline confirmed |
| `108CvE` | Calcium-handling myoblast epigenetic memory (**v2.1 Fixed**) | `GSE268218` (660 EPIC CpGs) | Clean `0h/72h/7d` schema: `648 Null_No_Stratum_FDR05`, `12 3_Emerging_During_Diff` |
| `108CvF` | Polyamine/spermidine senescence dynamics | `GSE268487`, `GSE262856`, `GSE113957`, `GSE226189` | Unpooled senescence conditions & fibroblast age trajectories |
| `108CvG` | Hypusination-translation coupling (`DHPS/DOHH/EIF5A`) | `GSE113957`, `GSE226189` | Age- & proliferation-adjusted partial correlations |
| `108CvH` | `NAD+` salvage vs consumption & LOO sensitivity | 4 cohorts (`GSE113957`, `GSE226189`, `GSE117525`, `GSE167186`) | Leave-one-gene-out stability across NAD modules |
| `108CvI` | Mitochondrial RNA processing & preservation | 4 cohorts | Mitochondrial transcript processing declines strongly in frailty/sarcopenia |
| `108CvJ` | DNA repair & replication fidelity across ageing | 4 cohorts + `GSE268487` | HRR/NHEJ/BER pathway divergence between replicative senescence and donor age |
| `108CvK` | Amphibian genome integrity (`BRCA1`/`BARD1`/`NBR1`) | NCBI Datasets v2 (6 amphibian genomes) | Co-loss architecture verified across spadefoot/mustache toad assemblies |
| `108CvL` | Vertebrate HRR gene co-occurrence phylogeny | Ensembl Compara (9 vertebrates) | Phylogenetic conservation & co-occurrence matrix |
| `108CvM` | Telomere TPE-OLD distance-binned enrichment | `GSE113957`, `GSE226189`, GRCh38.p14 | Replicated `1–5 Mb` TPE-OLD enrichment vs `<1 Mb` subtelomeric null |
| `108CvN` | Transposable element / heterochromatin deterioration | `GSE113957`, `GSE226189`, `GSE268487` | Chromatin-silencing module erosion in senescence & donor age |
| `108CvO` | Exceptional longevity immune architecture (**v2.1 Fixed**) | `GSE65515`, `GSE237029`, `GSE276957` | Verified `n=16` EL vs `n=9` Ctrl: **6 FDR < 0.05 CpGs** (`PDCD1`, `TCF7`, `NFKB1`, `CD28`, `LAG3`, `IL7R`); `PDCD1` & `NFKB1` survive sex-adj FDR < 0.01 |
| `108CvP` | Leiden Familial Longevity Study (**v2.1 Fixed**) | `GSE16717` (`n=150`: 50 off / 50 ctrl / 50 sib) | `A24` fixed (`age+sex` `β = -0.117, p = 0.374`); `0/30` offspring FDR < 0.05, `3/30` long-lived sib FDR < 0.05 |
| `108CvQ` | Cross-species longevity (body-mass-adjusted MLS) | AnAge + multi-species expression | Weight-adjusted `log10(MLS)` module regression across 30 modules |
| `108CvR` | Pan-tissue random-effects meta-analysis (`I²`) | 6 cohorts across Fibroblast, Muscle, Blood | Tissue-specific vs universal ageing axis decomposition |
| `108CvS` | Leakage-free BioAge clock + HGPS (**v2.1 Fixed**) | `GSE113957` (`n=133+10`), `GSE226189` (`n=82`) | Z-std `GSE226189` `MAE = 17.2y, r = 0.117`; **pediatric-calibrated HGPS = `+13.9y` (`M3`, `p = 0.0167`) / `+20.0y` (`M1`, `p = 3.12e-6`)** |
| `108CvT` | 30-Module Molecular Resilience Atlas (**v2.1 Fixed**) | All 9 ageing, clinical, exercise & longevity axes | `2` Grade A, `24` Grade B, `3` Grade C, `1` Grade D; **3 true exercise reversals** (`A27`, `A16`, `A08`) |

---

## `bot_MISS` Epistemic Honesty Ledger

Under `ENTER-SIS 4.0`, uncomputed or unstaged modalities are typed explicitly as `bot_MISS` and **never** imputed as `0.0`:

- `108CvC`: `bot_MISS[H5PY_NOT_INSTALLED_IN_SANDBOX_BULK_DECONVOLUTION_COMPLETED]` (bulk fiber-type & immune deconvolution completed; raw `.h5ad` single-nucleus matrix parsing requires `h5py`).
- `108CvO`: `bot_MISS[RIKEN_SC2018_AND_GSE157007_SINGLE_CELL_NOT_STAGED]` (`GSE65515` CD4, `GSE237029` PBMC, and verified `GSE276957` 290-CpG EPICv2 analyses completed).
- `108BvK` / `108CvE`: `GSE268218` contains `0h`, `72h`, and `7d` myoblast differentiation strata (`Tissue` and `10d` strata absent from public GEO matrix; schema harmonized in v2.1).

---

## Repository Layout

```text
enter-conjectures/
├── README.md                                  # Master documentation (Suites 108B + 108Cv v2.1)
├── pyproject.toml                             # Package metadata (v2.1.0)
├── requirements.txt                           # Python dependencies
├── LICENSE                                    # MIT License
├── docs/
│   ├── AUDIT_108Cv_v2_to_v2_1.md              # Forensic audit & remediation table (v2.0 -> v2.1)
│   ├── ec2026_ageing_12studies_detailed_interpretation.md
│   └── ec2026_108cv_detailed_interpretation.md
├── notebooks/
│   ├── 108BvA_vL_enter_conjectures_v2.ipynb   # Google Colab notebook for Suite 108B (12 studies)
│   └── Programme_108Cv_20Studies.ipynb        # Google Colab notebook for Suite 108Cv (20 studies)
├── src/enter_conjectures/
│   ├── __init__.py                            # v2.1.0
│   ├── data_fetch.py                          # Suite 108B live GEO/NCBI/Ensembl/AnAge downloader
│   ├── pipeline_108B.py                       # Suite 108B (108BvA–108BvL) core engine
│   └── suite_108cv/
│       ├── core_108cv.py                      # Suite 108Cv core + v2.1 HGNC_LEGACY_ALIAS_MAP
│       ├── stage1_download.py                 # Live GEO/NCBI/Ensembl acquisition
│       ├── stage1b_refs.py                    # EPIC/GENCODE/AnAge reference staging
│       ├── run_part1_studies.py               # 108CvA–108CvJ (v2.1 patched)
│       ├── run_part2_studies.py               # 108CvK–108CvT (v2.1 patched)
│       └── v2_1_recompute.py                  # Deterministic live recomputation of all 6 v2.1 fixes
├── studies/
│   ├── 108BvA_srl_muscle_calcium.py ... 108BvL_ageing_atlas_clock.py  # 12 thin CLI entrypoints
│   └── 108Cv_run_suite.py                     # Unified CLI runner & SHA-256 verifier for Suite 108Cv
├── results/
│   ├── 108BvA_... ... 108BvL_...              # 34 verified v2.0 output files for Suite 108B
│   └── 108Cv/                                 # All 20 study folders, 7 figures, master JSON/MD & SHA256
└── tests/
    └── test_enter_conjectures.py              # 14 offline unit & v2.1 audit regression tests
```

---

## Quickstart & Verification

```bash
# 1. Install dependencies
pip install -r requirements.txt

# 2. Run all 14 offline unit & v2.1 forensic-audit regression tests
python3 -m unittest discover -s tests -v

# 3. Verify SHA-256 integrity of all 72 files in results/108Cv/
python3 studies/108Cv_run_suite.py --stage verify

# 4. Run individual Suite 108B studies or Suite 108Cv stages
python3 studies/108BvA_srl_muscle_calcium.py
python3 studies/108Cv_run_suite.py --stage part1
python3 studies/108Cv_run_suite.py --stage part2
```

For Google Colab execution, open `notebooks/108BvA_vL_enter_conjectures_v2.ipynb` (Suite 108B) or `notebooks/Programme_108Cv_20Studies.ipynb` (Suite 108Cv).
