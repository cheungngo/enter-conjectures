# Programme EC-2026 — Suites 111C-R2 & 111D-R2 (`v2.0.0`) Master Summary

**Schizophrenia Molecular Resilience, Donor-Clustered Neurogenomics, 11-Package `enter-genomics` Verification & CGR-v2 Synapse Ledger Crosswalk**

- **Governance**: `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `STRICT_RFC8259_JSON=True`, `BAR_INCREMENT=0`, primary inference unit = `donor`)
- **Packages Executed Live (`11/11` `cheungngo/enter-genomics`)**: `enter_core` `2.1.0`, `enter_coloc` `3.1.0`, `enter_twas` `3.1.0`, `enter_mr` `1.0.0`, `enter_fmap` `0.1.0`, `enter_ldsc` `3.0.0`, `enter_magma` `3.0.0`, `enter_prs` `0.1.0`, `enter_cell` `0.1.0`, `enter_spatial` `0.1.0`, `cgr_enter` `8.1.0`
- **Repositories Delivered**:
  - `Programme_111C_R2_Repo.zip` — Suite **111C-R2** (`17` studies: `111Cv0` + `111CvA`–`111CvP`, `48` modules `M01`–`M48`, `12` axes `MR01`–`MR12`, `30` claims `111C-H01`–`111C-H30`, `6` dual-format 300-DPI PNG + SVG figures, GraphML KG, CLI, dual-mode `pytest`, dual-schema `ENTER-SHA256-MANIFEST/2.0`)
  - `Programme_111D_R2_Repo.zip` — Suite **111D-R2** (`24` studies: `111DvA`–`111DvX`, `72` modules `M01`–`M72`, `18` axes `MR01`–`MR18`, `48` claims `111D-H01`–`111D-H48`, `6` preserved `ENTER-KIS 1.1` contradictions, `6` dual-format 300-DPI PNG + SVG figures, GraphML KG, CLI, dual-mode `pytest`, dual-schema `ENTER-SHA256-MANIFEST/2.0`)

---

## 1. Executive Comparison: R1 Baseline vs. R2 Live Upgraded Architecture

Suites **111C** (`v26.0.0`, `DRIFT-20`) and **111D** (`v27.0.0`, `DRIFT-22`) previously carried identical mean grader priorities (`73.6`) in `cheungngo/enter-conjectures` because both suites shared three Profile-1 bottlenecks: unhydrated spatial Visium spot matrices (`Tier M`), deferred multi-tissue genetic colocalization/MR (`111CvM` `Tier M`, `111DvQ`/`R` `Tier B`), and limited pharmacology/stacking geometry diagnostics.

Revision **R2 (`v2.0.0`)** upgrades and reruns both suites on **100% live public datasets** hydrated fresh during execution (9 NCBI GEO cohorts, 32 Ensembl GRCh38 genes, 31/32 GTEx v2 54-tissue + BA9/Whole_Blood cis-eQTL profiles, and 32 Open Targets v4 4-disorder profiles), while wiring all **11/11 `cheungngo/enter-genomics` packages** and the **CGR-v2 Synapse Ledger** 4-pillar + 4-role taxonomy (`cgr_enter`).

| Dimension | Suite 111C-R1 → 111C-R2 | Suite 111D-R1 → 111D-R2 |
|---|---|---|
| **Studies / Claims** | 17 studies (`111Cv0`, `111CvA`–`111CvP`) / 30 claims | 24 studies (`111DvA`–`111DvX`) / 48 claims |
| **Modules / Axes** | 48 modules (`M01`–`M48`) / 12 axes (`MR01`–`MR12`) | 72 modules (`M01`–`M72`) / 18 axes (`MR01`–`MR18`) |
| **enter-genomics Integration** | Upgraded to 11/11 live verified packages | Upgraded to 11/11 live verified packages |
| **Donor-Level Multi-Region Inference** | Added `enter_cell.donor_clustered_ols` (`25/48` BH-FDR < 0.05, `n=103` donors) | Added `enter_cell.donor_clustered_ols` + `enter_core.adjust_pvalues` |
| **Genetics / eQTL Coloc & MR** | `111CvM` upgraded with 94 live BA9 + 306 Blood GTEx v2 eQTLs & `enter_coloc` | `111DvQ`/`S` upgraded with live BA9–Blood `PP.H4` (`EIF5A=0.996`, `C4A=0.995`) + 4-disorder OT v4 |
| **1 Mb LOLO Cis-Collision Audit** | Added `enter_cell.leave_one_locus_out_genes` (`SLC12A5–CD40` chr20, `HSPA1A–C4A` chr6) | Integrated into `111DvL` (proteostasis) & `111DvN` (CD40/NVU) |
| **CGR-v2 Pharmacology & Firewall** | 4-pillar + 4-role Synapse Ledger + 54-tissue covariance firewall (5 pairs `\|ρ\| ≥ 0.75`) | Live `enter_core.score_l1000_reversal` on `GSE6467` Clozapine (`11,060` orthologs) |
| **Transfer Geometry** | `enter_prs.assess_stacking_geometry` (`cond# = 2727.69`, `min λ = 0.0041`) | 12-pair locked external transfer across 4 SCZ cohorts (max AUROC `0.7895`) |
| **Spatial & Stage-2 Honesty** | `enter_spatial.layer_restricted_permutation_test` + explicit `ASSAY_NOT_MEASURED` | Preserved 7 `bot_MISS` Stage-2/3/4 boundaries (zero `MISSING_AS_ZERO`) |
| **Contradiction Ledger** | Linked to `111D-R2` cross-suite audit | 6 `111C ↔ 111D` contradictions explicitly preserved (`ENTER-KIS 1.1`, 0 auto-resolved) |

## 2. Live Public Data Hydration & Provenance

All quantitative results in **111C-R2** and **111D-R2** were recomputed live from primary open-access repositories:

1. **NCBI GEO Transcriptomic Cohorts (GPL570 human & GPL1261 mouse)**:
   - `GSE53890`: Healthy human PFC ageing (`21,753` genes × `41` samples).
   - `GSE53987`: Multi-region SCZ, BD, MDD, and Control across PFC, Striatum (STR), and Hippocampus (HIP) (`21,753` genes × `205` samples, `103` SCZ+CTRL donors).
   - `GSE21138`: SCZ vs. Control BA46 PFC (`14,881` genes × `59` samples).
   - `GSE17612`: SCZ vs. Control BA10 PFC (`21,753` genes × `51` samples).
   - `GSE21935`: SCZ vs. Control BA22 STG (`21,753` genes × `42` samples).
   - `GSE93577` (L3 PV interneurons) & `GSE93987` (L3/L5 Pyramidal neurons): Cached for cell-type verification.
   - `GSE6467` (Mouse Clozapine, `n=20` drug vs. `10` vehicle, `11,060` shared human-mouse orthologs) & `GSE6511` (Mouse Haloperidol, `n=6` vs. `3`).
2. **Ensembl GRCh38 REST API**: `32/32` priority SCZ resilience and CGR-v2 targets verified for exact coordinates, chromosome domains (`enter_ldsc.ChromosomeDomain`), subtelomeric distances, and 1 Mb LOLO cis-window collisions.
3. **GTEx v2 API (`gtex_v8`)**: `31/32` genes hydrated across all `54` human tissues (`13` brain regions vs. `41` non-brain tissues), yielding `94` live `Brain_Frontal_Cortex_BA9` cis-eQTLs and `306` live `Whole_Blood` cis-eQTLs (**Blood/BA9 eQTL power ratio = 3.255×**).
4. **Open Targets v4 GraphQL API**: `32/32` genes queried across 4 psychiatric disorders — **SCZ** (`MONDO_0005090`, `23/32` hits), **BD** (`MONDO_0004985`), **MDD** (`MONDO_0002050`), and **ASD** (`EFO_0003756`) — plus small-molecule clinical/approved tractability flags.

## 3. Core Live Empirical Findings (`111C-R2` & `111D-R2`)

### 3.1 Regional Gradient of SCZ–Ageing Convergence (`111CvA` / `111DvA`)

Comparing `GSE53890` healthy PFC ageing module correlations against 4 independent SCZ brain cohorts reveals a clear prefrontal-to-temporal gradient rather than a uniform pan-cortical effect:

| Target SCZ Cohort | Brain Region | Modules Scored | Spearman ρ vs. Healthy Ageing | p-value | Interpretation |
|---|---|---:|---:|---:|---|
| `GSE53987_PFC_SCZ` | Prefrontal Cortex (BA46) | 48 | **+0.547** | `5.84e-05` | Strong replicated PFC convergence |
| `GSE21138_SCZ` | Dorsolateral PFC (BA46) | 45 | **+0.442** | `2.38e-03` | Replicated BA46 convergence |
| `GSE17612_SCZ` | Frontopolar Cortex (BA10) | 48 | +0.271 | `6.20e-02` | Borderline anterior frontal attenuation |
| `GSE21935_SCZ` | Superior Temporal Gyrus (BA22) | 48 | +0.089 | `5.49e-01` | Null in temporal cortex (region-specific) |

### 3.2 Multi-Region Donor-Clustered OLS (`enter_cell.donor_clustered_ols` + `enter_core.adjust_pvalues`)

Pooling all 3 brain regions of `GSE53987` (PFC, STR, HIP) with donor-clustered standard errors (`n = 103` donors) and region covariates confirms **25/48 modules survive `enter_core` BH-FDR < 0.05**. Top bioenergetic and synaptic resilience modules:

| Module | Donor-Clustered β (SCZ) | SE | t-stat | Raw p-value | `enter_core` BH-FDR q |
|---|---:|---:|---:|---:|---:|
| `M41` | -0.275 | 0.048 | -5.78 | `8.31e-08` | `3.99e-06` |
| `M07` (OXPHOS) | -0.351 | 0.067 | -5.22 | `9.55e-07` | `1.82e-05` |
| `M23` | -0.115 | 0.022 | -5.18 | `1.14e-06` | `1.82e-05` |
| `M08` (ATP) | -0.339 | 0.066 | -5.09 | `1.63e-06` | `1.95e-05` |
| `M44` | -0.287 | 0.062 | -4.67 | `9.25e-06` | `8.57e-05` |
| `M35` | -0.220 | 0.048 | -4.63 | `1.09e-05` | `8.57e-05` |
| `M18` | -0.279 | 0.061 | -4.59 | `1.25e-05` | `8.57e-05` |
| `M27` | -0.264 | 0.063 | -4.20 | `5.83e-05` | `3.50e-04` |
| `M47` | +0.251 | 0.062 | +4.05 | `9.85e-05` | `5.25e-04` |
| `M05` | -0.233 | 0.059 | -3.93 | `1.57e-04` | `7.53e-04` |

### 3.3 Cross-Disorder PFC Architecture (`111CvN` / `111DvT`)

Live `GSE53987` PFC contrasts confirm a **strong shared SCZ–BD maintenance signature** ($\rho = +0.631$, $p = 1.52 \times 10^{-6}$) contrasted with a **null SCZ–MDD relationship** ($\rho = +0.114$, $p = 0.442$). This aligns with `111D-H40` (`SUPPORTED_INDEPENDENT_REPLICATION`) and clarifies why strict SCZ-only module replication (`111D-H39`) fails across cohorts.

### 3.4 Ensembl GRCh38 1 Mb LOLO Cis-Collision & Subtelomeric Audit (`enter_cell` + `enter_ldsc`)

Running `enter_cell.leave_one_locus_out_genes` across the 32 live GRCh38 targets identifies **2 critical cis-1 Mb gene pairs (4 directional collisions)** that directly affect genetic enrichment interpretation:

- **chr20**: `SLC12A5` (KCC2 chloride transporter, `111CvC`) ↔ `CD40` (NVU/immune receptor, `111DvN`) — within 1 Mb.
- **chr6 (MHC)**: `HSPA1A` (HSP70 proteostasis, `111CvH`/`111DvL`) ↔ `C4A` (complement/SCZ MHC anchor) — within 1 Mb, proving that proteostasis genetic enrichment requires MHC-excluded sensitivity checks.

Five priority targets lie within **≤ 5 Mb of a chromosome telomere** (`enter_ldsc.ChromosomeDomain.AUTOSOMAL`): `SHANK3` (chr22, `0.085 Mb`), `GPER1` (chr7, `1.082 Mb`), `GRIN1` (chr9, `1.226 Mb`), `MBP` (chr18, `3.240 Mb`), and `COX4I1` (chr16, `4.528 Mb`).

### 3.5 Live GTEx v2 54-Tissue Covariance Firewall & BA9 eQTL `enter_coloc` / `enter_mr` (`111CvM` / `111DvQ`)

Five gene pairs exceed the **CGR-v2 54-Tissue Peripheral Covariance Firewall** (`|Spearman ρ| ≥ 0.75`):

| Gene A | Gene B | 54-Tissue Spearman ρ | p-value | Cross-Axis Interpretation |
|---|---|---:|---:|---|
| `NFE2L2` | `CD40` | +0.7775 | `4.71e-12` | P2 NRF2 redox ↔ P3 NVU/immune co-regulation |
| `GRIN1` | `GRIN2B` | +0.7631 | `1.97e-11` | Core P1 NMDAR subunit stoichiometry |
| `DHPS` | `CCT2` | +0.7619 | `2.21e-11` | Hypusination (`111CvG`/`111DvK`) ↔ CCT/TRiC proteostasis (`111CvH`/`111DvL`) |
| `SIGMAR1` | `NFE2L2` | +0.7605 | `2.54e-11` | P1 ER-Ca2+ chaperone ↔ P2 NRF2 antioxidant defense |
| `GRM3` | `SLC12A5` | +0.7600 | `2.65e-11` | P1 mGluR3 ↔ KCC2 chloride extrusion (`111CvC`) |

Live `enter_coloc` cancellation-free Wakefield ABF and `enter_mr` instrument strength audits across the 6 genes with ≥ 3 live `Brain_Frontal_Cortex_BA9` cis-eQTLs (all `STRONG_IV`, $F \ge 10$):

| Gene | BA9 eQTLs | Blood eQTLs | Lead BA9 SNP | Lead NES | Lead F-stat | Max logABF | OT v4 SCZ Gen | BA9 vs. Blood `PP.H4` (n shared) |
|---|---:|---:|---|---:|---:|---:|---:|---|
| `EIF5A` | 25 | 25 | `rs7503161` | -0.388 | 58.7 | 26.19 | 0.000 | **0.9960** (`n=23`) |
| `ABCA8` | 3 | 0 | `rs34931250` | +0.710 | 57.7 | 22.82 | 0.000 | BA9-specific (0 blood) |
| `NDUFS1` | 25 | 0 | `rs12618490` | +0.270 | 46.5 | 20.73 | 0.000 | BA9-specific (0 blood) |
| `C4A` | 25 | 25 | `rs3130574` | -0.492 | 26.7 | 10.06 | 0.000 | **0.9949** (`n=21`) |
| `CD40` | 11 | 25 | `rs1883832` | +0.296 | 20.1 | 7.90 | **0.168** | Non-overlapping leads |
| `DISC1` | 3 | 25 | `rs9787273` | +0.215 | 19.2 | 7.60 | 0.000 | Non-overlapping leads |

### 3.6 Open Targets v4 4-Disorder Crosswalk & CGR-v2 Synapse Ledger (`cgr_enter`)

Top priority targets ranked by live Open Targets v4 SCZ overall score alongside 4-disorder breadth and CGR-v2 role assignment (`Initiator`, `Amplifier`, `Structural`, `Permissive`):

| Gene | CGR-v2 Role | CGR-v2 Pillar | SCZ Overall (Genetic) | BD | MDD | ASD | Small-Molecule Status |
|---|---|---|---:|---:|---:|---:|---|
| `DRD2` | Initiator | `Guard_D2_AP_Ctrl` | 0.749 (0.654) | 0.726 | 0.660 | 0.000 | Approved |
| `GRIN2A` | Initiator | `P1_Glutamate_NMDAR` | 0.642 (0.727) | 0.583 | 0.605 | 0.000 | Approved |
| `GRM3` | Initiator | `P1_Glutamate_NMDAR` | 0.612 (0.855) | 0.443 | 0.000 | 0.000 | Clinical |
| `ESR2` | Permissive | `P1_Glutamate_NMDAR` | 0.444 (0.589) | 0.256 | 0.095 | 0.000 | Approved |
| `GRIN2B` | Initiator | `P1_Glutamate_NMDAR` | 0.423 (0.059) | 0.410 | 0.596 | 0.000 | Approved |
| `GRIN1` | Initiator | `P1_Glutamate_NMDAR` | 0.412 (0.000) | 0.405 | 0.597 | 0.000 | Approved |
| `ATP2A2` | Amplifier | `P1_Glutamate_NMDAR` | 0.406 (0.658) | 0.000 | 0.000 | 0.000 | Clinical |
| `ESR1` | Permissive | `P1_Glutamate_NMDAR` | 0.402 (0.052) | 0.000 | 0.405 | 0.000 | Approved |
| `SHANK3` | Structural | `P1_Glutamate_NMDAR` | 0.337 (0.503) | 0.000 | 0.000 | 0.000 | Unannotated |
| `NDUFS1` | Permissive | `P2_Redox_GSH_NRF2` | 0.272 (0.000) | 0.259 | 0.000 | 0.000 | Approved |
| `NR4A2` | Permissive | `P4_Myelin_Membrane_Oligo` | 0.223 (0.328) | 0.076 | 0.000 | 0.000 | Unannotated |
| `SLC12A5` | Structural | `P1_Glutamate_NMDAR` | 0.211 (0.299) | 0.184 | 0.055 | 0.000 | Unannotated |

Live `enter_core.score_l1000_reversal` on mouse Clozapine (`GSE6467`, `n=20` vs. `10`, `11,060` shared orthologs vs. live human `GSE53987` PFC SCZ signature) yields $\rho = +0.019$ ($p = 0.0484$), confirming that atypical antipsychotic exposure induces weak positive concordance rather than broad reversal of postmortem SCZ transcriptional shifts (`Guard_Atypical_AP_Ctrl`).

### 3.7 External Cross-Cohort Transfer & `enter_prs` Stacking Geometry (`111CvP` / `111DvW`)

Locked external logistic-Ridge transfer across all 12 directed pairs of the 4 independent human SCZ cohorts yields a mean external AUROC of **0.612**, peaking at **0.7895** (`GSE17612 → GSE21935`), **0.7407** (`GSE21935 → GSE17612`), **0.7011** (`GSE53987_PFC → GSE21138`), and **0.6877** (`GSE21138 → GSE53987_PFC`). Critically, `enter_prs.assess_stacking_geometry` on the top 12 resilience modules reports **condition number = 2727.69** and **minimum eigenvalue = 0.0041**, proving severe collinearity among resilience modules: composite prediction transfers well, but individual-module attribution requires strong L2 regularization or orthogonalization.

## 4. Preserved `111C ↔ 111D` Contradiction Ledger (`ENTER-KIS 1.1`, Zero Auto-Resolution)

Per `ENTER-KIS 1.1`, all 6 cross-suite divergences between **111C** and **111D** are explicitly preserved rather than silently overwritten:

| ID | Domain | Suite 111C Outcome | Suite 111D Outcome | Mechanistic / Statistical Cause |
|---|---|---|---|---|
| `KIS-111-C01` | GPER1 Developmental Surge | `111C-H09`: `SUPPORTED_REPLICATED` (`p=5.23e-70`) | `111D-H13`: `NOT_SUPPORTED` | Fails donor-level random-effects correction (`111DvG`) |
| `KIS-111-C02` | MitoRNA Beyond OXPHOS | `111C-H12`: `NOT_SUPPORTED` | `111D-H17`/`H18`: `SUPPORTED_INDEPENDENT_REPLICATION` | Expanded ER-mito contact & subsystem panel in `111DvI` |
| `KIS-111-C03` | Proteostasis Covariance | `111C-H18`/`H19`: `NOT_SUPPORTED` (CCT/TRiC) | `111D-H24`: `SUPPORTED_INDEPENDENT_REPLICATION` (8-system) | Broad 8-system covariance; `HSPA1A–C4A` chr6 LOLO flagged |
| `KIS-111-C04` | Subtelomeric Depletion | `111C-H26`: `NOT_SUPPORTED` | `111D-H31`/`H32`: `SUPPORTED_INDEPENDENT_REPLICATION` | Chromosome-arm + expression-matched modeling (`111DvP`) |
| `KIS-111-C05` | SCZ-Specific vs. Shared BD | `111C-H28`: `SUPPORTED_REPLICATED` (SCZ-specific) | `111D-H39` `NOT_SUPPORTED`, `H40` `SUPPORTED` (shared BD) | Live `GSE53987` confirms SCZ–BD `ρ=+0.631` vs. SCZ–MDD `ρ=+0.114` |
| `KIS-111-C06` | Peripheral `M21` Replication | `111C-H29`: `SUPPORTED_SINGLE_COHORT` (`GSE243841`) | `111D-H41`: `DIRECTIONALLY_DISCORDANT` (`GSE165604`) | Leukocyte sensitivity & `3.255x` Blood/BA9 eQTL power asymmetry |

## 5. Honest `bot_MISS` Stage-2/3/4 Boundaries (Zero Imputation)

- **Spatial Visium Spot Matrices (`111CvI`, `111DvF`)**: `enter_spatial.classify_spatial_feature_status` returns `SpatialAbsenceReason.ASSAY_NOT_MEASURED` (`GSE307403` 2.6 GB / `Zenodo 6921620` 14.7 GB deferred to Profile 3).
- **Single-Nucleus & Independent DNAm (`111DvA`, `111DvO`)**: `GSE254569` (10.7 GB H5AD), `GSE254293` (420 MB EPIC), `GSE74193`, and `GSE152027` remain deferred to Profiles 2–3.
- **Cell-Type eQTL & eRNA-GReX (`111CvM`, `111DvQ`, `111DvR`, `111DvS`)**: While live GTEx v2 BA9/Blood `enter_coloc` & `enter_mr` were executed in R2, Bryois cell-type eQTLs (`Zenodo 7276971`), MPRA/ATAC raw barcode matrices (`GSE225815`/`GSE225816`), and eRNA-GReX (`Zenodo 14027849`, 25.3 GB) remain explicitly marked as Stage-2/4 boundaries.

## 6. Verification & Reproducibility

Both packaged repositories (`Programme_111C_R2_Repo.zip` and `Programme_111D_R2_Repo.zip`) include full source scripts (`src/`), unified CLIs (`studies/`), strict RFC-8259 JSON results, CSV ledgers, GraphML knowledge graphs, 6 dual-format 300-DPI PNG + SVG figures each, dual-schema `ENTER-SHA256-MANIFEST/2.0` seals, and zero-bare-assert test suites verified under both `python3 -m pytest -q` and `python3 -O -m pytest -q`.
