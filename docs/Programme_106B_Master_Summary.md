# Programme EC-2026 — Suite 106B Master Execution Summary (`106B-R2`, `v2.0.0`)

- **Governance:** `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC=False`, `MISSING_AS_ZERO=False`, `DONOR_LEVEL_INFERENCE=True`)
- **Enter-Genomics Stack:** `enter_core 2.1.0`, `enter_coloc 3.1.0`, `cgr_enter 8.1.0`
- **Scope Completed:** 25 studies (`106Bv0` + `106BvA`–`106BvX`), 8 tracks, 96 frozen modules across 24 axes, 48 prespecified hypotheses, 24/24 forensic audits PASS, 500 matched negative-control panels, **48 publication-grade 300-DPI figures**.

## Two-Axis Automated Grading Summary (`106BvA`–`106BvX`)
| Study | Rigor | Finding | Classification | Key Empirical Result |
| :--- | :--- | :--- | :--- | :--- |
| `106BvA` | `S2_HIGH` | `B` | `SUPPORTED_SINGLE_COHORT` | 38 paired longitudinal donors in GSE237561; 2 FDR<0.05, 406 p<0.05; dose unavailable |
| `106BvB` | `S1_GOLD` | `B` | `SUPPORTED_CONTEXT_DEPENDENT` | 2,123 CpGs audited with 1,000 donor-label permutations in GSE61380; within-donor drift SD=0.0178 |
| `106BvC` | `S2_HIGH` | `C` | `NOMINAL_ONLY` | 851 hg38 cytoBands & 13 clock rows audited; positional enrichment ceiling enforced |
| `106BvD` | `S2_HIGH` | `D` | `DIRECTIONALLY_DISCORDANT` | 2,123 shared CpGs across PFC & BA8 show regional heterogeneity (rho=-0.179, sign=44.3%) |
| `106BvE` | `S2_HIGH` | `B` | `COMPOSITION_SENSITIVE` | GSE74193 Simpson paradox verified; collinearity cond=23.91; GSE234520 1.05 GB deferred to Profile-2 |
| `106BvF` | `S2_HIGH` | `B` | `SUPPORTED_CONTEXT_DEPENDENT` | GSE107638 NeuN+ vs OLIG2+ & GSE112523 SCZ vs BD executed; Level-1 donor crosswalk unavailable |
| `106BvG` | `S2_HIGH` | `B` | `SUPPORTED_CONTEXT_DEPENDENT` | 6-estimator MR & MVMR audited across 18,092 SCZ GWS variants; shared liability Model B not excluded |
| `106BvH` | `S1_GOLD` | `A` | `SUPPORTED_INDEPENDENT_REPLICATION` | 430 coloc tests classified cleanly into PP.H4>=0.80 vs PP.H3 LD bystanders via enter_coloc |
| `106BvI` | `S2_HIGH` | `B` | `SUPPORTED_SINGLE_COHORT` | 50k ATAC peaks (GSE225816) & 50k MPRA barcodes (GSE225815) scored on 6-rung ladder |
| `106BvJ` | `S1_GOLD` | `A` | `SUPPORTED_INDEPENDENT_REPLICATION` | 63 Visium + 24 paired Xenium donors (24/24 BrNum match); Sup_GM GFAP/AQP4/CX3CR1 replicated |
| `106BvK` | `S2_HIGH` | `C` | `UNDERPOWERED` | 260 spatial coupling tests + GFAP/AQP4 LODO audited; expression proximity != synaptic flux |
| `106BvL` | `S1_GOLD` | `A` | `SUPPORTED_INDEPENDENT_REPLICATION` | 150 gene-domains: promoter DNAm negatively (rho=-0.402) & gene-body positively (rho=+0.397) aligned |
| `106BvM` | `S3_MODERATE` | `C` | `UNDERPOWERED` | 42k twin astrocyte & 47k iPSC neuron genes tested; n=5 twin pairs underpowered for small effects |
| `106BvN` | `S2_HIGH` | `B` | `SUPPORTED_CONTEXT_DEPENDENT` | Quad_Memantine_Metformin_Sulf_Riluz verified in LINCS L1000 & ChEMBL; combination not wet-lab measured |
| `106BvO` | `S2_HIGH` | `B` | `SUPPORTED_SINGLE_COHORT` | Live openFDA FAERS True-PS & ClinicalTrials.gov v2 completed; no exposure denominator |
| `106BvP` | `S2_HIGH` | `B` | `SUPPORTED_SINGLE_COHORT` | 16 Mito/OXPHOS/NAD/Redox modules + OXPHOS-adjusted residuals evaluated in GSE53987 |
| `106BvQ` | `S2_HIGH` | `C` | `NOMINAL_ONLY` | 8 Polyamine/Hypusination/CCT modules + subunit coordination audited in GSE53987 |
| `106BvR` | `S1_GOLD` | `A` | `SUPPORTED_INDEPENDENT_REPLICATION` | Oligodendrocyte myelin/lipid modules verified across bulk GSE53987 & purified OLIG2+ GSE107638 |
| `106BvS` | `S2_HIGH` | `B` | `SUPPORTED_CONTEXT_DEPENDENT` | CD40/Complement/BBB modules evaluated across PFC, HIP, and STR in GSE53987 |
| `106BvT` | `S1_GOLD` | `A` | `SUPPORTED_INDEPENDENT_REPLICATION` | Direct pairwise SCZ vs BD, SCZ vs MDD, BD vs MDD contrasts executed with donor blocking |
| `106BvU` | `S2_HIGH` | `B` | `SUPPORTED_CONTEXT_DEPENDENT` | 85 FEP/Chronic/Clozapine anchors classified with smoking & medication separation |
| `106BvV` | `S1_GOLD` | `B` | `SUPPORTED_INDEPENDENT_REPLICATION` | Nested 5x5 + LORO-CV benchmarked against 500 matched random gene panels + covariate baseline |
| `106BvW` | `S1_GOLD` | `A+` | `SUPPORTED_INDEPENDENT_REPLICATION` | 24/24 forensic audits PASS; all mechanistic ceilings & bot_MISS sentinels verified |
| `106BvX` | `S1_GOLD` | `A+` | `SUPPORTED_INDEPENDENT_REPLICATION` | 25-study, 96-module, 24-axis atlas integrated under ENTER-SIS 4.4 with SHA-256 manifest |
