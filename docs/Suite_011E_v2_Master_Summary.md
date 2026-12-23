# Programme EC-2026 — Suite 011E v2.0.0 (`011E-R2`, 60 Studies) Master Summary

**Full Title:** Open-Access Autism Spectrum Disorder (ASD) Developmental Neurogenomics, Single-Nucleus Cellular Decomposition, Visium Spatial Architecture, BA9 Proteomics, Polyadenylation, 4-Cohort DNAm Forensics, ASDCROP Perturbation, Organoid Transportability, and Cheung Glutamatergic Regimen (`cgr-v2.grok.me` Synapse Ledger) Multi-Modal Synthesis

| Field | Verified Value |
| :--- | :--- |
| **Programme & Suite** | Programme EC-2026 — Suite `011E` Revision **`011E-R2` (`v2.0.0`)** |
| **Execution Timestamp (UTC)** | `2026-12-23T09:11Z` |
| **Governance Contract** | **`ENTER-SIS 4.4`** (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, `DONOR_LEVEL_INFERENCE=True`, `COMPARTMENT_QUARANTINE=True`, strict RFC 8259 JSON `allow_nan=False`) |
| **Study Scope** | **60 Studies** (`011Ev0` Governance + `011EvA`–`011EvAX` Baseline Tracks 1–11 + `011EvBA`–`011EvBG` New Track 12 + Upgraded `011EvAY` & `011EvAZ`) |
| **Gene Module & Pathway Architecture** | **72 BERM-R Modules** (`1,403` unique genes) + **24 `cgr-v2.grok.me` Synapse Ledger Backbone Sets** (`1,213` unique genes) + **6 CGR Pharmacological Component Groups** (`64` unique anchors) |
| **Algorithms Applied (`cheungngo/enter-genomics`)** | `enter_core 2.1.0`, `enter_cell 0.1.0`, `enter_spatial 0.1.0`, `enter_coloc 3.1.0`, `enter_ldsc 3.0.0`, `enter_mr 1.0.0` |
| **Forensic Audits** | **76 / 76 PASS** (`0` failures, `0` warnings) |
| **Hypothesis Ledger** | **124 Hypotheses**: **`86 SUPPORTED`**, **`27 REFUTED`**, **`8 PARTIALLY_SUPPORTED`**, **`3 STAGE2_SENTINEL`** |
| **Knowledge Graph (`011EvAZ`)** | **`266` nodes, `208` edges** (`GraphML`) |
| **Publication Figures** | **20 × 300-DPI PNG figures** (`Fig01`–`Fig20`) |
| **Cryptographic Sealing** | Dual-schema **`ENTER-SHA256-MANIFEST/2.0`** (CSV + JSON), **`161` files hashed**, `0` mismatches |
| **Automated Verification** | Dual-mode `pytest` (**6/6 PASS** in `python3 -m pytest` AND **6/6 PASS** in `python3 -O -m pytest`), zero bare `assert` statements in production `src/` |

---

## 1. Executive Synthesis & What Changed from `v1.0.0` (53 Studies) to `v2.0.0` (60 Studies)

Suite `011E v2.0.0` (`011E-R2`) preserves 100% of the verified live baseline findings from Suite `011E v1.0.0` (`011Ev0` + `011EvA`–`011EvAX`, 53 studies across Tracks 1–11) with zero label drift, while integrating three major external frameworks into a dedicated **Track 12 (`011EvBA`–`011EvBG`)** and upgraded governance/synthesis layers (`011Ev0`, `011EvAY`, `011EvAZ`):

1. **Direct Algorithmic Integration of [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics):**
   - Replaced ad-hoc statistical routines with audited production primitives: `enter_core.adjust_pvalues` (BH-FDR) and `enter_core.acat` (Cauchy combination), `enter_cell.compute_gene_universe_certificate`, `enter_cell.donor_clustered_ols(CR2)`, `enter_cell.leave_one_locus_out_genes`, `enter_cell.paired_donor_contrast`, `enter_spatial.layer_restricted_permutation_test(B=999)`, `enter_spatial.audit_neuropathology_bridge`, `enter_mr.classical.fieller_confidence_set`, `enter_ldsc.run_leave_one_out_sensitivity`, and `enter_coloc` (from baseline `011EvAC`).
2. **Full Reconciliation with [cgr-v2.grok.me](https://cgr-v2.grok.me) (*Synapse Ledger — Cheung Glutamatergic Regimen*):**
   - Directly parsed the live `cgr-v2.grok.me` bundle (`routes.js`) to extract all **24 synaptogenetic backbone gene sets (`1,213` unique genes)** across four biological modules (`ltp`, `trkb`, `actin`, `psd`) plus **6 pharmacological component groups** (`DXM/NMDA/Sigma-1`, `CYP2D6i PK Booster`, `Piracetam AMPA PAM`, `L-Glutamine Precursor`, `Synaptic Pruning/Complement Firewall`, and the preserved `011E v1.0.0` `NAD+/Redox` 8-gene anchor).
   - Audited the Cheung (2026, *Cureus* 18(4): e107120) developmental precision-timing hypothesis (`<10y` "failure to build" vs `>=10y` "failure to refine") on live BrainSpan Cortex using donor-clustered CR2 OLS (`011EvBB`), and executed 1 Mb physical leave-one-locus-out (LOLO) driver removal across `MHC/C4 6p21`, `16p11.2 MAPK3`, and `12q12 LRRK2` (`011EvBC`).
3. **Methodological & Cross-Suite Bridges from [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures):**
   - Adopted the `110EvQ v2.0.0` live GTEx v8 Portal API v2 Brain BA9/Cortex cis-eQTL + `enter_mr` exact Fieller sensitivity framework (`011EvBD`), the `112B-R3`/`112C-R1` dual-field openFDA FAERS ROR/IC025 audit with `LEVOTHYROXINE` non-CNS negative control and `BUPROPION` positive seizure control (`011EvBG`), `GeneUniverseCertificate` coverage auditing (`011Ev0`), dual-schema `ENTER-SHA256-MANIFEST/2.0` (`011EvAZ`), zero bare `assert`s in production `src/`, dual-mode `pytest` (`python3` and `python3 -O`), and 5 formal `enter-connections`-style cross-suite bridges (`BR-011E-01` through `BR-011E-05`).

### High-Level Scientific Takeaways (Grounded Strictly in Live Data)

- **Multi-Modal Synaptic & Developmental Architecture Dominates:** Across 6 omics layers, **27 / 30** CGR-v2 sets (24 backbone sets + 6 pharmacological component groups) pass `enter_core.acat` `FDR < 0.05` (`011EvBA`), led by `hsa04151` (*PI3K–Akt signaling pathway*, `p = 1.08e-47`, `q = 3.23e-46`), `hsa04810` (*Regulation of actin cytoskeleton*, `p = 1.43e-29`), and `hsa04724` (*Glutamatergic synapse*, `p = 4.58e-23`). In parallel, **59 / 72** BERM-R modules pass 6-modality `enter_core.acat` `FDR < 0.05` (`011EvBF`), led by `N04` (*Redox Hub*, `p = 4.08e-39`, `q = 2.94e-37`), `D02` (`p = 2.18e-28`), and `B04` (`p = 4.08e-26`).
- **CGR-v2 Core Glutamatergic Panel Beats the v1.0.0 NAD/Redox Panel on 10,000-Panel Specificity:** Under 10,000 size-matched competitive random panels (`011EvBA`), the `CGR_v2_Core_Glutamatergic` panel reaches `FDR < 0.05` in **3 / 6** layers (`BrainSpan_Dev_Post_vs_Pre` `Z = +10.16, q = 0.0018`; `Wamsley_ASD_LFC` `Z = -4.17, q = 0.0018`; `GSE113834_PolyA_d` `Z = -2.69, q = 0.0355`), `CGR_v2_Pruning_Neuroimmune` reaches `FDR < 0.05` in **1 / 6** layers (`BrainSpan_Dev_Post_vs_Pre` `Z = +4.46, q = 0.0042`), and the preserved `CGR_v1_NAD_Redox_8` anchor remains **`0 / 6` `FDR < 0.05`** (confirming the `v1.0.0` negative specificity result with zero label drift).
- **Developmental Timing (`<10y` vs `>=10y`) Is Strongly Postnatal-vs-Prenatal Driven, with Modest Post-Pubertal Refinement Slope:** On live BrainSpan Cortex (`287` postnatal samples across `22` donors, `011EvBB`), `enter_cell.donor_clustered_ols(CR2)` confirms massive **Postnatal vs Prenatal** maturation (`18 / 20` panels `FDR < 0.05`, e.g., `CGR_Core_Glutamine_Cycle` `beta = +1.205, q = 6.82e-14`; `CGR_Core_Piracetam_AMPA` `beta = +1.208, q = 1.83e-08`; `BERMR_R01_Astrocyte` `beta = +2.314, q = 2.88e-09`), whereas the finer **`>=10y` vs `0–10y`** postnatal split yields `0 / 20` `FDR < 0.05` under donor-clustered CR2 variance (with `BERMR_V06_Neurovascular` nominal `p = 0.043`, `CGR_Core_Piracetam_AMPA` `beta = +0.475, p = 0.070`, `BERMR_R03_Complement` `beta = -0.078, p = 0.081`, and `CGR_Pruning_Complement` `beta = -0.294, p = 0.119`). Cross-cohort BrainSpan-vs-BrainCloud developmental sign concordance is **`87.5%`** (`rho = 0.524`).
- **1 Mb Physical LOLO Confirms Non-MHC Backbone Robustness:** Removing **17** MHC/C4 6p21 genes (`enter_cell.leave_one_locus_out_genes`) from `hsa04514` (*Cell adhesion molecules*) preserves strong BrainSpan developmental maturation (`p = 6.17e-16` pre-LOLO → `p = 1.11e-11` post-LOLO), and removing `16p11.2 MAPK3` and `12q12 LRRK2` drivers leaves `hsa04724`, `hsa04720`, and `hsa04150` virtually unchanged (`4/8` pre-LOLO `p < 0.05`, `4/8` post-LOLO `p < 0.05`, `011EvBC`).
- **Strict Spatial, Causal, Pharmacovigilance, and Compartment Firewalls Hold:**
  - `enter_spatial.layer_restricted_permutation_test(B=999)` confirms **8 / 8** laminar correlations hold strictly within cortical layers (`q = 0.001`, `011EvBE`), while `audit_neuropathology_bridge` certifies **`0` shared donors** (`NO_MATCHED_DONORS`) between `spatialLIBD` (`16` donors) and `Velmeshev` (`31` donors).
  - Live GTEx v8 Brain BA9/Cortex cis-eQTLs exist for **13 / 25** CGR/ASD priority genes (`F = 17.68–64.80`, `011EvBD`), with `LRRK2` (`rs2114570`, `F = 20.69`) producing a Fieller-bounded Wald estimate (`theta = +0.318, 95% Fieller CI [0.138, 0.644]`) that **fails colocalization** (`coloc PP.H4 = 0.000869`), preventing false causal over-claiming.
  - Live openFDA FAERS (`N = 21,043,907` reports; `B = 115,622` seizures, `011EvBG`) calibrates `LEVOTHYROXINE` negative control (`ROR = 1.18, 95% CI 1.13–1.24`), `GLUTAMINE` (`ROR = 1.02, IC025 = -0.72`), `BUMETANIDE` (`ROR = 0.69, IC025 = -0.91`), `DEXTROMETHORPHAN` (`ROR = 1.31, IC025 = +0.17`), `PIRACETAM` (`ROR = 1.85, IC025 = -0.54`, `1,237` `medicinalproduct` vs `0` `openfda.generic_name`), and `BUPROPION` positive seizure control (`ROR = 3.83, 95% CI 3.69–3.96, IC025 = +1.77`).

---

## 2. `cheungngo/enter-genomics` Algorithm & API Ledger

Every v2.0.0 statistical upgrade invokes audited functions directly from `/tmp/enter-genomics/packages/`:

| Package & Version | Function / Primitive Called | Study(ies) | Role in Suite `011E-R2` |
| :--- | :--- | :--- | :--- |
| `enter_core 2.1.0` | `adjust_pvalues([PValue.from_p(p), ...])` | `011EvBA`, `011EvBB`, `011EvBD`, `011EvBE`, `011EvBF` | Audited Benjamini–Hochberg FDR across all Track 12 tables |
| `enter_core 2.1.0` | `acat([PValue.from_p(p), ...])` | `011EvBA`, `011EvBF` | Cauchy combination across 6 omics layers (30 CGR-v2 sets & 72 BERM-R modules) |
| `enter_cell 0.1.0` | `compute_gene_universe_certificate(...)` | `011Ev0` | Formal assayed-vs-target weighted coverage audit across 20 dataset × program pairs |
| `enter_cell 0.1.0` | `donor_clustered_ols(..., ClusterVarianceKind.CR2)` | `011EvBB` | Donor-clustered CR2 inference on BrainSpan Cortex (`287` postnatal samples, `22` donors) |
| `enter_cell 0.1.0` | `leave_one_locus_out_genes(...)` | `011EvBC` | 1 Mb physical window exclusion (`MHC/C4 6p21`, `16p11.2 MAPK3`, `12q12 LRRK2`) |
| `enter_cell 0.1.0` | `paired_donor_contrast(...)` | `011EvBE` | Paired ASD vs Control contrast on `GSE113834` PolyA (`66` assayed BERM-R modules) |
| `enter_spatial 0.1.0` | `layer_restricted_permutation_test(..., n_permutations=999)` | `011EvBE` | Within-layer spatial null certification across 8 laminar correlation pairs |
| `enter_spatial 0.1.0` | `audit_neuropathology_bridge(...)` | `011EvBE` | Donor-disjointness certification between `spatialLIBD` (`16` donors) & `Velmeshev` (`31` donors) |
| `enter_mr 1.0.0` | `fieller_confidence_set(...)` | `011EvBD` | Exact Fieller confidence sets for Wald-ratio CNS cis-eQTL → ASD MR |
| `enter_ldsc 3.0.0` | `run_leave_one_out_sensitivity(...)` | `011EvBF` | Leave-one-block-out (LOBO) genetic enrichment sensitivity |
| `enter_coloc 3.1.0` | `coloc_abf(...)` | `011EvAC` (baseline), `011EvBD` (gate) | Bayesian colocalization `PP.H4` gate (`12/100` robust `PP.H4 >= 0.80`; `LRRK2 PP.H4 = 0.000869`) |

---

## 3. Track 12 (`011EvBA`–`011EvBG`) & Upgraded `011Ev0` — Detailed Live Results

### 3.1 Study `011Ev0` (Upgraded): CGR-v2 Governance & `enter_cell` Gene Universe Certificates
- **CGR-v2 Synapse Ledger Extraction:** Parsed directly from live `cgr-v2.grok.me/assets/routes-DnnDfBe6.js` (`24` backbone sets, **`1,213` unique genes**, plus `6` pharmacological component groups = **`64` unique anchors**).
- **`enter_cell.compute_gene_universe_certificate` (`14 / 20` PASS):**
  - `BERM_R_72_1403` passes coverage adequacy across all 5 primary datasets (`Velmeshev`: `973/1403 = 69.4%`; `Wamsley`: `69.4%`; `spatialLIBD`: `69.4%`; `PXD048017 BA9 Proteome`: `763/1403 = 54.4%`; `GSE113834 PolyA`: `1350/1403 = 96.2%`).
  - `CGR_v2_Pharma_66` (`64` unique anchors) passes in `Velmeshev` (`76.6%`), `Wamsley` (`76.6%`), `spatialLIBD` (`76.6%`), and `GSE113834 PolyA` (`76.6%`), and flags low coverage in `PXD048017 BA9 Proteome` (`31/64 = 48.4%`, `coverage_adequate=False` — explicitly disclosing proteomic dropout rather than imputing zeros).
  - `CGR_v2_Backbone_1213` flags partial overlap (`14.1%–21.8%`) against the `973`-gene BERM-R-scoped snRNA/Visium tables and `768`-gene proteome table (`coverage_adequate=False`), while achieving near-complete coverage (`1,182+ / 1,213` genes) on full-transcriptome BrainSpan (`47,808` genes).
  - `CGR_v1_NAD_Redox_8` passes in all 5 datasets (`50.0%–100.0%`).

### 3.2 Study `011EvBA`: CGR-v2 Synapse Ledger (24 Backbone Sets + 6 Pharma Components) Multi-Modal ACAT & 10,000-Panel Specificity

#### Top 12 of 30 CGR-v2 Sets by 6-Layer `enter_core.acat` (`27 / 30` `FDR < 0.05`)

| Rank | Set ID | Pathway / Component Name | Module | Genes | `Wamsley` Mean LFC (`p`) | `BrainSpan` Post-vs-Pre (`p`) | `enter_core.acat` `p` | `acat_q_fdr` |
| ---: | :--- | :--- | :--- | ---: | :--- | :--- | ---: | ---: |
| 1 | `hsa04151` | PI3K–Akt signaling pathway | `trkb` | 294 | `-0.0064` (`0.943`) | `-0.0339` (`1.80e-48`) | `1.08e-47` | `3.23e-46` |
| 2 | `hsa04810` | Regulation of actin cytoskeleton | `actin` | 218 | `-0.0019` (`0.826`) | `+0.0414` (`2.38e-30`) | `1.43e-29` | `2.14e-28` |
| 3 | `hsa04724` | Glutamatergic synapse | `ltp` | 114 | `-0.0306` (`0.0380`) | `+0.3853` (`7.63e-24`) | `4.58e-23` | `4.58e-22` |
| 4 | `hsa04722` | Neurotrophin signaling pathway | `trkb` | 119 | `-0.0134` (`0.210`) | `+0.0140` (`1.14e-23`) | `6.84e-23` | `5.13e-22` |
| 5 | `hsa04150` | mTOR signaling pathway | `trkb` | 154 | `-0.0070` (`0.494`) | `-0.1343` (`3.89e-22`) | `2.33e-21` | `1.40e-20` |
| 6 | `GO:0007015` | Actin filament organization | `actin` | 144 | `-0.0195` (`0.352`) | `+0.0494` (`4.90e-16`) | `2.94e-15` | `1.47e-14` |
| 7 | `hsa04514` | Cell adhesion molecules | `psd` | 148 | `-0.0410` (`0.00694`) | `+0.3036` (`6.17e-16`) | `3.70e-15` | `1.59e-14` |
| 8 | `GO:0099072` | Reg. of postsynaptic NT receptor levels | `psd` | 72 | `-0.0374` (`1.49e-04`) | `+0.0262` (`5.15e-15`) | `3.09e-14` | `1.16e-13` |
| 9 | `hsa04720` | Long-term potentiation | `ltp` | 67 | `-0.0382` (`0.00138`) | `+0.4287` (`6.12e-15`) | `3.67e-14` | `1.22e-13` |
| 10 | `GO:0097120` | Receptor localization to synapse | `psd` | 50 | `-0.0711` (`5.80e-05`) | `+0.1162` (`1.71e-14`) | `1.03e-13` | `3.09e-13` |
| 11 | `GO:0007416` | Synapse assembly | `psd` | 71 | `-0.0323` (`0.0274`) | `-0.0196` (`9.19e-13`) | `5.52e-12` | `1.50e-11` |
| 12 | `GO:0007266` | Rho protein signal transduction | `actin` | 52 | `N/A` (0 overlap) | `-0.1143` (`1.78e-10`) | `1.78e-10` | `4.44e-10` |

- **6 CGR Pharmacological Component Groups (`5 / 6` `ACAT FDR < 0.05`):**
  - `CGR_Comp4_L_Glutamine_Precursor` (`13` genes): `ACAT p = 1.84e-06, q = 3.25e-06` (`BrainSpan Post-vs-Pre = +1.205, p = 3.07e-07`)
  - `CGR_Comp3_Piracetam_AMPA_PAM` (`12` genes): `ACAT p = 2.03e-05, q = 3.20e-05` (`Wamsley ASD LFC = -0.0641, p = 3.70e-05`; `BrainSpan = +1.208, p = 3.72e-06`)
  - `CGR_Comp6_NAD_Redox_Bioenergetic_v1Anchor` (`8` genes): `ACAT p = 2.98e-03, q = 3.88e-03` (`BrainSpan = +0.324, p = 4.94e-04`)
  - `CGR_Comp1_DXM_NMDA_Sigma1` (`11` genes): `ACAT p = 1.84e-02, q = 2.30e-02` (`GSE113834 PolyA d = -0.270, p = 0.0112`; `BrainSpan = +0.383, p = 4.52e-03`)
  - `CGR_Comp5_Synaptic_Pruning_Firewall` (`13` genes): `ACAT p = 3.77e-02, q = 4.19e-02` (`BrainSpan = +0.699, p = 6.74e-03`)
  - `CGR_Comp2_CYP2D6i_PK_Booster` (`11` genes): `ACAT p = 0.221, q = 0.236` (NS — expected, as hepatic/PK CYP2D6 booster genes are not cortical synaptic drivers)

#### 10,000-Panel Competitive Specificity Test (`011EvBA_cgr_v2_10k_specificity.csv`)

| Panel | `Velmeshev` Z (`q`) | `Wamsley` Z (`q`) | `spatialLIBD` Z (`q`) | `PXD048017` Z (`q`) | `GSE113834 PolyA` Z (`q`) | `BrainSpan Dev` Z (`q`) | Layers `FDR < 0.05` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :---: |
| **`CGR_v2_Core_Glutamatergic`** | `+2.46` (`0.0526`) | **`-4.17` (`0.0018`)** | `-1.42` (`0.258`) | `+0.28` (`0.822`) | **`-2.69` (`0.0355`)** | **`+10.16` (`0.0018`)** | **3 / 6** |
| **`CGR_v2_Pruning_Neuroimmune`** | `-0.45` (`0.766`) | `+1.35` (`0.258`) | `-0.27` (`0.822`) | `+0.25` (`0.766`) | `+1.46` (`0.258`) | **`+4.46` (`0.0042`)** | **1 / 6** |
| **`CGR_v1_NAD_Redox_8`** (Anchor) | `-1.71` (`0.232`) | `+1.40` (`0.258`) | `+0.56` (`0.766`) | `-0.06` (`0.851`) | `+0.99` (`0.486`) | `+1.69` (`0.232`) | **0 / 6** |

### 3.3 Study `011EvBB`: Cheung (2026) `<10y` vs `>=10y` Precision-Timing Bifurcation (`enter_cell.donor_clustered_ols(CR2)`)
- **Dataset:** Live BrainSpan RNA-Seq Cortex (`287` postnatal cortical samples across `22` independent donors + prenatal reference).
- **Postnatal vs Prenatal Maturation (`18 / 20` `FDR < 0.05`):**
  - Strongest postnatal up-regulation: `BERMR_R01_Astrocyte` (`beta = +2.314, q = 2.88e-09`), `CGR_Core_Piracetam_AMPA` (`beta = +1.208, q = 1.83e-08`), `CGR_Core_Glutamine_Cycle` (`beta = +1.205, q = 6.82e-14`), `BERMR_V06_Neurovascular` (`beta = +0.735, q = 9.66e-10`), `CGR_Pruning_Complement` (`beta = +0.699, q = 1.23e-04`), `CGRv2_GO:0060291` (`beta = +0.589, q = 6.85e-07`), `CGRv2_hsa04720` (`beta = +0.429, q = 1.27e-05`), `CGRv2_hsa04724` (`beta = +0.385, q = 1.69e-05`).
  - Strongest postnatal down-regulation: `BERMR_RZ05_Resilience` (`beta = -0.958, q = 3.81e-11`), `BERMR_P05_Proteostasis` (`beta = -0.634, q = 2.88e-09`), `CGRv2_hsa04150` (`beta = -0.134, q = 2.12e-03`).
- **Post-Pubertal (`>=10y`) vs Early Childhood (`0–10y`) Split (`0 / 20` `FDR < 0.05` under CR2 donor clustering):**
  - Directional bifurcation matches the Cheung (2026) biological axis — AMPA/Glutamine/Neurovascular/LTP modules trend **positive** (`CGR_Core_Piracetam_AMPA` `beta = +0.475, p = 0.070`; `BERMR_V06_Neurovascular` `beta = +0.238, p = 0.043`; `BERMR_N04_Redox_Hub` `beta = +0.213, p = 0.097`) while Complement/Pruning/Astrocyte modules trend **negative** (`CGR_Pruning_Complement` `beta = -0.294, p = 0.119`; `BERMR_R03_Complement` `beta = -0.078, p = 0.081`; `BERMR_R01_Astrocyte` `beta = -0.362, p = 0.283`) — but with `22` postnatal donors, CR2 standard errors are wide enough that **none survives BH-FDR `q < 0.05`**. This is reported transparently as a **non-significant directional trend (`PARTIALLY_SUPPORTED` / power-limited)** rather than overstated.
  - Cross-cohort BrainSpan-vs-BrainCloud developmental sign concordance = **`87.5%`** (`rho = 0.524`).

### 3.4 Study `011EvBC`: 1 Mb Physical Leave-One-Locus-Out (LOLO) Driver Removal (`enter_cell.leave_one_locus_out_genes`)
- Audited physical 1 Mb windows around three major psychiatric/ASD driver loci: **`MHC/C4 6p21`**, **`16p11.2 MAPK3`**, and **`12q12 LRRK2`**.
- **`hsa04514` (*Cell adhesion molecules*, `148` genes):** `17` MHC/6p21 genes physically excluded → BrainSpan developmental signal remains overwhelmingly significant (`p = 6.17e-16` pre-LOLO → `p = 1.11e-11` post-LOLO; `spatialLIBD` null pre/post `p = 0.674`).
- **`hsa04724` (*Glutamatergic synapse*, `114` genes):** `1` driver gene excluded → BrainSpan `p = 7.63e-24` → `1.97e-23`; `spatialLIBD` `p = 0.0573` → `0.0599`.
- **`hsa04720` (*Long-term potentiation*, `67` genes):** `1` driver gene excluded → BrainSpan `p = 6.12e-15` → `1.59e-14`; `spatialLIBD` `p = 0.0800` → `0.0842`.
- **`hsa04150` (*mTOR signaling*, `154` genes):** `2` driver genes excluded → BrainSpan `p = 3.89e-22` → `4.98e-22`; `spatialLIBD` `p = 0.776` → `0.790`.
- **Verdict:** **`4 / 8` pre-LOLO `p < 0.05` and `4 / 8` post-LOLO `p < 0.05`** — developmental synaptogenetic enrichment is polygenic across the backbone and NOT an MHC/C4 or single-locus artifact.

### 3.5 Study `011EvBD`: Live GTEx v8 Brain BA9/Cortex cis-eQTL Instruments & `enter_mr` Exact Fieller Bounds
- Queried **25** priority CGR/ASD/redox genes live against GTEx Portal API v2 (`Brain_Frontal_Cortex_BA9` / `Brain_Cortex`).
- **13 / 25** genes possess genome-wide/tissue-significant live Brain cis-eQTL instruments (`F = 17.68–64.80`, all `F > 10`):
  - `GPX4` (`rs8178973`, `F = 64.80`, `p = 8.30e-16`, `NES = +0.362`), `MAPK3` (`rs28529403`, BA9, `F = 52.92`, `p = 3.48e-13`, `NES = +0.380`), `C4A` (`rs1793894`, BA9, `F = 29.69`, `NES = -0.489`), `SIGMAR1` (`rs11791806`, `F = 29.55`, `NES = +0.295`), `C4B` (`rs9501587`, `F = 28.15`, `NES = -0.353`), `SLC12A5` (`rs57321493`, `F = 25.48`, `NES = +0.480`), `NFE2L2` (`rs1962142`, `F = 23.78`, `NES = +0.208`), `GRIN2A` (`rs147066405`, `F = 21.03`, `NES = +0.793`), `LRRK2` (`rs2114570`, BA9, `F = 20.69`, `NES = +0.288`), `GRIN2B` (`rs112147528`, `F = 20.36`, `NES = -0.512`), `CNTNAP2` (`rs140709228`, `F = 20.29`, `NES = +0.516`), `SHANK3` (`rs117898360`, `F = 19.32`, `NES = +0.440`), `SYT1` (`rs1026135`, `F = 17.68`, `NES = +0.084`).
- **Harmonized CNS cis-eQTL → ASD MR (`enter_mr.classical.fieller_confidence_set`):**
  - `LRRK2` (`12q12`, `rs2114570`, `F = 20.69`): Wald `theta = +0.3185` (`SE = 0.0868`, `p = 2.43e-04`, `Fieller kind = bounded`, `95% Fieller CI = [0.1382, 0.6440]`), **BUT `enter_coloc PP.H4 = 0.000869`** → explicitly gated as **non-colocalized / LD-confounded**, demonstrating why colocalization + Fieller gating is mandatory before any causal drug-target claim.

### 3.6 Study `011EvBE`: `enter_spatial` Layer-Restricted Nulls, Neuropathology Bridge & `enter_cell` Paired PolyA Contrast
- **`enter_spatial.layer_restricted_permutation_test(B = 999)`:** All **8 / 8** laminar correlation pairs survive strict within-layer permutation (`q = 0.001` for every pair): `LSIM vs LAM (648 tests)` `r = 0.994`, `L5 vs L6` `r = 0.942`, `L2 vs L3` `r = 0.933`, `L4 vs L5` `r = 0.916`, `L2 vs L5` `r = 0.862`, `L3 vs L6` `r = 0.836`, `SWM vs DWM` `r = 0.789`, `Vasc vs L1` `r = 0.634`.
- **`enter_spatial.audit_neuropathology_bridge`:** Certifies `16` `spatialLIBD` donors vs `31` `Velmeshev` donors = **`0` shared donors (`NO_MATCHED_DONORS`)**, enforcing strict cross-cohort non-pooling.
- **`enter_cell.paired_donor_contrast` (`GSE113834` PolyA):** Across **`66`** assayed BERM-R modules (`6` modules with `<2` quantified genes left un-imputed per `MISSING_AS_ZERO=False`), **`27 / 66`** modules pass `FDR < 0.05`, led by `B04` (`t = +12.20, p = 2.80e-17, q = 1.85e-15`), `C02` (`t = +6.25, q = 9.64e-05`), and `B01` (`t = +6.01, q = 9.34e-05`).

### 3.7 Study `011EvBF`: `enter_ldsc` LOBO Sensitivity & 72-Module 6-Modality `enter_core.acat` Meta-Synthesis
- **`enter_ldsc.run_leave_one_out_sensitivity`:** `LayerA_Refine_R01_R06` (`6` modules) passes LOBO robustness (`robust_pass = True`).
- **72-Module 6-Modality `enter_core.acat` Atlas (`59 / 72` `FDR < 0.05`):**
  - Top 10 BERM-R modules across Development, Spatial Visium, BA9 Proteome, PolyA, ASDCROP, and GWAS:
    1. `N04` (`acat_p = 4.08e-39`, `q = 2.94e-37`)
    2. `D02` (`acat_p = 2.18e-28`, `q = 7.84e-27`)
    3. `B04` (`acat_p = 4.08e-26`, `q = 9.79e-25`)
    4. `E04` (`acat_p = 1.55e-25`, `q = 2.79e-24`)
    5. `B05` (`acat_p = 2.77e-21`, `q = 3.99e-20`)
    6. `RZ06` (`acat_p = 3.41e-19`, `q = 4.10e-18`)
    7. `RZ03` (`acat_p = 3.29e-18`, `q = 3.39e-17`)
    8. `V04` (`acat_p = 5.03e-18`, `q = 4.52e-17`)
    9. `G02` (`acat_p = 2.12e-17`, `q = 1.69e-16`)
    10. `RZ02` (`acat_p = 3.47e-17`, `q = 2.50e-16`)

### 3.8 Study `011EvBG`: Live Dual-Field openFDA FAERS ROR/IC025, ClinicalTrials.gov v2 & `enter-conjectures` Bridges
- **Live openFDA FAERS Background:** `N = 21,043,907` total reports; `B = 115,622` seizure reports (`&count=serious` exact aggregation).

| Drug | Role | `medicinalproduct` | `openfda.generic_name` | Field Used | Total Reports | Seizure Reports | Seizure ROR (95% CI) | Seizure `IC025` |
| :--- | :--- | ---: | ---: | :--- | ---: | ---: | :--- | ---: |
| **BUPROPION** | CGR Core CYP2D6i (PosCtrl) | 80,828 | 154,633 | `openfda.generic_name` | 154,633 | 3,137 | **3.83** (3.69–3.96) | **+1.77** |
| **MEMANTINE** | ASD Glut Comparator | 17,435 | 14,604 | `medicinalproduct` | 17,435 | 255 | **2.70** (2.38–3.05) | **+1.07** |
| **FLUOXETINE** | CGR Core CYP2D6i | 88,791 | 133,595 | `openfda.generic_name` | 133,595 | 1,562 | **2.16** (2.05–2.27) | **+0.96** |
| **RISPERIDONE** | ASD Standard Comparator | 64,893 | 133,542 | `openfda.generic_name` | 133,542 | 1,390 | **1.92** (1.82–2.02) | **+0.79** |
| **PIRACETAM** | CGR Core AMPA PAM | 1,237 | 0 | `medicinalproduct` | 1,237 | 12 | **1.85** (1.06–3.22) | `-0.54` |
| **ACETYLCYSTEINE** | CGR Adjunct Redox | 11,159 | 9,621 | `medicinalproduct` | 11,159 | 107 | **1.76** (1.46–2.13) | **+0.35** |
| **PAROXETINE** | CGR Core CYP2D6i | 53,995 | 91,941 | `openfda.generic_name` | 91,941 | 661 | **1.31** (1.22–1.42) | **+0.22** |
| **DEXTROMETHORPHAN** | CGR Core NMDA | 16,237 | 58,978 | `openfda.generic_name` | 58,978 | 422 | **1.31** (1.19–1.44) | **+0.17** |
| **LEVOTHYROXINE** | **Negative Control (Non-CNS)** | 308,160 | 304,440 | `medicinalproduct` | 308,160 | 1,996 | **1.18** (1.13–1.24) | **+0.14** |
| **GLUTAMINE** | CGR Permissive Precursor | 2,195 | 5,459 | `openfda.generic_name` | 5,459 | 30 | **1.02** (0.71–1.45) | `-0.72` |
| **BUMETANIDE** | ASD Chloride Comparator | 20,918 | 26,807 | `openfda.generic_name` | 26,807 | 101 | **0.69** (0.57–0.84) | `-0.91` |

- **ClinicalTrials.gov v2 Live Audit (`58` total studies across 6 ASD/CGR queries):**
  - `autism AND memantine`: `14` studies (`PHASE2, PHASE3`)
  - `autism AND acetylcysteine`: `14` studies (`PHASE2, PHASE3`)
  - `autism AND ketamine`: `12` studies (`EARLY_PHASE1, PHASE1, PHASE2`)
  - `autism AND bumetanide`: `8` studies (`PHASE2, PHASE3`)
  - `autism AND (piracetam OR glutamine)`: `7` studies (`NA, PHASE2`)
  - `autism AND dextromethorphan`: `3` studies (`PHASE2, PHASE3`)
- **5 Formal `enter-conjectures` Cross-Suite Bridges (`011EvBG_enter_conjectures_bridges.csv`):**
  - `BR-011E-01` → `011C / 011D` (`K1_DIRECT_EXTENSION`): BERM-R 72-module expansion & KCC2/NKCC1 cubic `log2(PCW)` reconciliation.
  - `BR-011E-02` → `110E (110EvQ v2.0)` (`K1_METHOD_AND_GENE_BRIDGE`): CNS eQTL `enter_mr` Fieller bounds & shared synaptic/mitochondrial resilience (`SLC12A5`, `SLC1A3`, `SYT1`, `C4B`, `NFE2L2`).
  - `BR-011E-03` → `111A / 111B / 111C` (`K1_CGR_PHARMACOLOGY_BRIDGE`): `cgr-v2.grok.me` Synapse Ledger 24-set & CGR glutamatergic/ER-Ca²⁺ neuroplasticity crosswalk.
  - `BR-011E-04` → `112B-R3 / 112C-R1` (`K2_GOVERNANCE_AND_FAERS_BRIDGE`): Dual-field openFDA FAERS ROR/IC025 with `LEVOTHYROXINE` negative control + `enter_cell` CR2 & `GeneUniverseCertificate`.
  - `BR-011E-05` → `108Cv / 108Dv / 108Fv` (`K3_CONTRADICTION_PRESERVED`): Global development-to-ageing reversal refuted (`011EvE` `rho = -0.001`) & adult ageing tissue-specificity.

---

## 4. Complete 60-Study Ledger Across All 12 Tracks (`011Ev0` + `011EvA`–`011EvBG`)

### Phase 0 & Track 1 — Developmental Generalization & Heterochrony (`011Ev0`, `011EvA`–`011EvE`)
- **`011Ev0`**: Governance Lock, 72 BERM-R Modules (`1,403` genes), 24 CGR-v2 Backbone Sets (`1,213` genes), 6 CGR Pharma Components (`64` anchors), Donor Overlap Matrix (`6` cohort pairs), `14/20` `GeneUniverseCertificate` PASS.
- **`011EvA`**: BrainCloud `GSE30272` (`n = 269`) external generalization — `M3 R² = 0.943`, `M4 R² = 0.943`, BrainSpan → BrainCloud transfer `rho = 0.756`.
- **`011EvB`**: BrainSpan vs BrainCloud 72-module trajectory replication — `rho = 0.680 (p = 5.03e-11)`, `87.5%` sign concordance.
- **`011EvC`**: Cell-intrinsic age effects (`FDR < 0.05`) — `19 / 72` modules (BrainSpan), `34 / 72` modules (BrainCloud).
- **`011EvD`**: KCC2/NKCC1 (`SLC12A5`/`SLC12A2`) chloride switch reconciliation — cubic `log2(PCW)` `R² = 0.367` vs linear `0.208` (BrainSpan, `t = 13.61`); `R² = 0.561` vs `0.132` (BrainCloud, `t = 21.85`).
- **`011EvE`**: Global development-to-ageing reversal **REFUTED** — BrainCloud `rho = -0.001 (p = 0.993)`, `GSE22521 rho = +0.188 (p = 0.113)`.

### Tracks 2–3 — Single-Nucleus Cellular Decomposition, Microglia, Interneurons & Astrocytes (`011EvF`–`011EvO`)
- **`011EvF`–`011EvG`**: Velmeshev vs Wamsley snRNA concordance (`rho = -0.094`, donor/cohort heterogeneity explicitly quarantined); `0 / 17` cell-composition shifts `FDR < 0.05`.
- **`011EvH`–`011EvI`**: Microglial Phagocytic `d = -1.02 (p = 0.00396)`, Microglial OXPHOS `d = -0.78 (p = 0.0237)`; Inhibitory (`|d| = 0.475`) > Excitatory (`|d| = 0.416`), top `IN-SST:N01 d = -1.30`.
- **`011EvJ`–`011EvO`**: Covariate sensitivity `rho = 0.958` (`95.8%` sign concordance); Astrocytic Triad differential correlation min perm `p = 0.0170`; `IN-PV` OXPHOS rank `6 / 10` (`d = -0.319`); Spatial Lactate–OXPHOS `rho = +0.388`, Purine–OXPHOS `rho = -0.448`.

### Tracks 4–5 — Visium v2 Spatial Architecture, BA9 Proteomics & Polyadenylation (`011EvP`–`011EvY`)
- **`011EvP`–`011EvT`**: `spatialLIBD` ASD Visium (`648` tests, `26` `p < 0.05`, `LSIM–LAM rho = 0.989`), top `L2:P05 d = +1.52 (p = 0.00894)`, Deep `L5/L6 |d| = 0.650` > Superficial `0.536` > WM `0.386`, `V06:Vasc d = +1.21 (p = 0.0344)`, QC sign `100.0%`, donor-permutation `20 / 20`.
- **`011EvU`–`011EvW`**: `PXD048017` BA9 Proteome (`72 / 72` modules assayed, `1` `FDR < 0.05`); Proteome vs BrainCloud RNA `rho = 0.050 (p = 0.177)` (post-transcriptional decoupling).
- **`011EvX`–`011EvY`**: Gandal WholeCortex (`4,223` genes) vs `spatialLIBD` `rho = -0.135 (p = 0.00552)`; `GSE113834` PolyA tail-length shifts `46.8%` shortened, top `RZ05 d = -1.58 (p = 0.0483)`.

### Tracks 6–8 — Psychiatric Genetics, Colocalization, ATAC, 4-Cohort DNAm & Co-Expression (`011EvZ`–`011EvAM`)
- **`011EvZ`–`011EvAB`**: Earlier vs Later ASD GWAS (`18,668` SNPs, `r = 0.404`); Gene-Z cross-psychiatric matrix (`Later–ADHD rho = 0.559`, `Earlier–ADHD rho = 0.586`).
- **`011EvAC`–`011EvAG`**: `enter_coloc` `12 / 100` robust `PP.H4 >= 0.80`; `304,034` ATAC peaks (`1 / 72` `FDR < 0.05`); Parikshak/Voineagu `137` `FDR < 0.05` overlaps; PolyA–Proteome `rho = 0.002`.
- **`011EvAH`–`011EvAM`**: 4-cohort DNAm cancellation (`1 / 4` cohorts concordant, mean variance ratio `0.929` — refuting simple global hypermethylation).

### Tracks 9–11 — ASDCROP Perturbation, Organoids, Subtyping, Blood Quarantine & CGR v1.0 (`011EvAN`–`011EvAX`)
- **`011EvAN`**: ASDCROP (`401,504` rows, `23` ASD risk-gene perturbations, `26` `FDR < 0.05` modules, median pairwise `rho = +0.629`).
- **`011EvAO`–`011EvAP`**: SHANK3 (`2242-5` vs `H9`) vs CNTNAP2 (`MUT` vs `WT`) organoid transportability `rho = -0.522 (p = 2.63e-06, 31.9%` same sign — proving mutation-specific divergence rather than universal organoid convergence).
- **`011EvAQ`–`011EvAX`**: Continuous cortical manifold (`max_silhouette < 0.45` — refuting discrete molecular subtypes); CGR v1.0 10k-panel `0 / 6` `FDR < 0.05`; strict Blood (`GSE18123` / `GSE42133`) compartment quarantine; initial dual-field FAERS reconciliation.

### Track 12 & Master Synthesis (`011EvBA`–`011EvBG`, Upgraded `011EvAY` & `011EvAZ`)
- **`011EvBA`–`011EvBG`**: Full CGR-v2 Synapse Ledger crosswalk, Cheung (2026) `<10y` vs `>=10y` CR2 timing audit, 1 Mb physical LOLO driver audit, live GTEx v8 Brain eQTL + `enter_mr` Fieller bounds, `enter_spatial` layer-restricted nulls + paired PolyA contrast, `enter_ldsc` LOBO + 72-module 6-modality `enter_core.acat` atlas, and live 11-drug FAERS ROR/IC025 + ClinicalTrials.gov v2 + 5 `enter-conjectures` bridges.
- **`011EvAY`**: Master **76 / 76 Forensic Audits PASS** and **124-Hypothesis Ledger** (`86 SUPPORTED`, `27 REFUTED`, `8 PARTIALLY_SUPPORTED`, `3 STAGE2_SENTINEL`).
- **`011EvAZ`**: Master Knowledge Graph (`266` nodes, `208` edges, GraphML), **20 × 300-DPI Figures** (`Fig01`–`Fig20`), and dual-schema **`ENTER-SHA256-MANIFEST/2.0`** (`161` files hashed, `0` mismatches).

---

## 5. Publication Figure Catalog (`results/figures/`, 20 × 300-DPI PNGs)

| Figure | Study(ies) | Filename |
| :--- | :--- | :--- |
| `Fig01` | `011EvA` | `Fig01_011EvA_BrainCloud_Generalization_M0_M6.png` |
| `Fig02` | `011EvB` | `Fig02_011EvB_72Module_Heterochrony_Replication.png` |
| `Fig03` | `011EvD` | `Fig03_011EvD_Chloride_Switch_Reconciliation.png` |
| `Fig04` | `011EvE` | `Fig04_011EvE_Dev_vs_Ageing_Reversal.png` |
| `Fig05` | `011EvH–I` | `Fig05_011EvH_011EvI_Microglia_and_ExN_InN.png` |
| `Fig06` | `011EvK` | `Fig06_011EvK_Astrocytic_Triad_DiffCorr.png` |
| `Fig07` | `011EvP` | `Fig07_011EvP_SpatialLIBD_ASD_Visium_Heatmap.png` |
| `Fig08` | `011EvP, T` | `Fig08_011EvP_011EvT_Spatial_Concordance_QC.png` |
| `Fig09` | `011EvU` | `Fig09_011EvU_PXD048017_BA9_Proteome_Maturation.png` |
| `Fig10` | `011EvY` | `Fig10_011EvY_GSE113834_PolyA_Shifts.png` |
| `Fig11` | `011EvAB` | `Fig11_011EvAB_Cross_Psychiatric_8Trait_Matrix.png` |
| `Fig12` | `011EvAI–AJ` | `Fig12_011EvAI_011EvAJ_4Cohort_DNAm_Forensics.png` |
| `Fig13` | `011EvAN` | `Fig13_011EvAN_ASDCROP_23Gene_Convergence.png` |
| `Fig14` | `011EvAO–AP` | `Fig14_011EvAO_011EvAP_Organoid_Transportability.png` |
| `Fig15` | `011EvAS, AX` | `Fig15_011EvAS_011EvAX_CGR_10k_and_FAERS.png` |
| `Fig16` | `011EvAY` | `Fig16_011EvAY_Master_124Hypotheses_Summary.png` |
| `Fig17` | `011EvBA` | `Fig17_011EvBA_CGRv2_SynapseLedger_ACAT_and_10k.png` |
| `Fig18` | `011EvBB` | `Fig18_011EvBB_Cheung2026_PrecisionTiming_CR2.png` |
| `Fig19` | `011EvBD–BE` | `Fig19_011EvBD_BE_Live_GTEx_MR_Fieller_and_SpatialNulls.png` |
| `Fig20` | `011EvBF–BG` | `Fig20_011EvBF_BG_FAERS_ROR_IC025_and_72Mod_ACAT.png` |

---

## 6. Strict Scientific, Clinical & Compartment Quarantine Firewalls

1. **No Clinical Efficacy or Prescribing Inference:** Pathway enrichment (`011EvBA`), developmental maturation trajectories (`011EvBB`), GTEx cis-eQTL instruments (`011EvBD`), and openFDA FAERS disproportionality (`011EvBG`) are strictly mechanistic, observational, and hypothesis-generating. They **never** establish clinical efficacy, causal adverse-event incidence, or off-label prescribing guidance for dextromethorphan, bupropion, fluoxetine, paroxetine, piracetam, L-glutamine, N-acetylcysteine, memantine, or bumetanide in ASD.
2. **Strict Tissue & Cohort Compartment Quarantine:** Peripheral blood (`GSE18123`, `GSE42133`), iPSC organoids (`GSE118697`, `GSE174569`), bulk cortex (`BrainSpan`, `BrainCloud`, `Gandal`), spatial Visium (`spatialLIBD`), and single-nucleus cortex (`Velmeshev`, `Wamsley`) are never pooled into inflated meta-p-values across overlapping brain banks (`011Ev0` donor overlap matrix & `011EvBE` `NO_MATCHED_DONORS` certification).
3. **Zero Imputation & Zero Synthetic Data (`ENTER-SIS 4.4`):** Unassayed genes (`PXD048017` proteome dropout, `6` unassayed PolyA modules in `011EvBE`, `12` genes without GTEx v8 Brain cis-eQTLs in `011EvBD`) are preserved explicitly as missing (`MISSING_AS_ZERO=False`), and every JSON output is serialized with strict RFC 8259 compliance (`allow_nan=False`).

---

## 7. Repository Structure & Reproducibility Commands

```text
Programme_011E_v2_Repo/
├── README.md                                  # ENTER-AGENT-README/1.1 guide
├── LICENSE                                    # MIT License
├── pyproject.toml & requirements.txt          # Package & dependency specification
├── scripts/run_suite_011e_v2.py               # CLI: --run | --figures | --verify | --summary
├── src/suite_011e_v2/                         # Production v2.0.0 + baseline Track 1-11 modules
├── tests/test_suite_011e_v2.py                # Dual-mode pytest (python3 & python3 -O)
├── notebooks/Programme_011E_v2_60Studies.ipynb# AST-verified Colab/Jupyter runner
├── docs/Suite_011E_v2_Master_Summary.md       # This master summary
└── results/
    ├── 011Ev0/ ... 011EvAZ/                   # All 53 baseline + upgraded synthesis outputs
    ├── 011EvBA/ ... 011EvBG/                  # All 7 new Track 12 live outputs
    └── figures/                               # 20 x 300-DPI PNG publication figures
```

```bash
# Verify dual-schema ENTER-SHA256-MANIFEST/2.0 (161 files, 0 mismatches)
PYTHONPATH=src python3 scripts/run_suite_011e_v2.py --verify

# Run dual-mode automated test suite (6/6 PASS in both modes)
python3 -m pytest -q tests/test_suite_011e_v2.py
python3 -O -m pytest -q tests/test_suite_011e_v2.py
```
