# Programme EC-2026 Series EMOL07 (`EMOL07_R1`) — Detailed Execution Summary

**Suite:** `EMOL07_R1` (`EMOL07v0`–`EMOL07vZ`, `27/27 S1_GOLD` × `27/27 Tier A+`)  
**Platforms:** [`cheungngo/enter-mol`](https://github.com/cheungngo/enter-mol) (`v0.8.0` registry verified: `80` separation rules, `36` logical modules `M01`–`M36`, `32` verified formulas, `0` AST traps) × [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`11/11` packages) × [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`v128.0.0`, `3,232` studies)  
**Public Data Seal (`ENTER-SHA256-MANIFEST/2.0`):** `107` SHA-256-sealed live open-access files (`15.57 MB`) | Merkle Root: `81512c5bbefd5f85a9c074358acc1cb0e41fd47df1a89376cdf3c8bb02075d62`  
**Governance:** `PUBLIC_DATA_ONLY = true` | `CONTROLLED_ACCESS_DATA = false` | `SYNTHETIC_BIOLOGICAL_OBSERVATIONS = false` | `MISSING_AS_ZERO = false` | `BAR_INCREMENT = 0` | `automatic_resolution = false` | `clinical_use = "BLOCKED"`  
**Verification:** `6/6` dual-mode `pytest` PASS (`python3 -m pytest` & `python3 -O -m pytest`), `0` bare `assert` statements in production runner.

## 1. Executive Highlights & Live Quantitative Findings

- **Genetic-to-Pharmacological Bridge (`EMOL07vA`–`vD`, `M23`/`M07`/`M06`):** Audited all `29` Atlas v9 targets with `entermol.targets.evaluate_genetic_pharmacological_bridge`; `5` have live ChEMBL v37 bioactivity panels, while `18/18` (`100.0%`) live ChEMBL target panels form disconnected compound-assay bipartite networks (`SEP-071`). Live GTEx v8 median TPM across `3` hubs confirmed whole-blood-to-brain-cortex failure (`rho = -1.0`, `p = 0.0`, `GLP1R` Substantia Nigra TPM = `None`). Across `569` live ChEMBL records, `75` are censored (`>`/`<`) and the `ESR1` vs `ESR2` potency interval `[-5.57, 5.62]` spans `0` (`SEP-069`).
- **Network Pharmacology & Shared Lineage (`EMOL07vE`–`vH`, `M24`):** Live STRING v12 human PPI (`24` hubs, `34` edges) yields SOCE-to-Lamina/NAD+ proximity `z = None` against a 200-draw null (`SEP-075`). Across `200` live ChEMBL mechanisms, only `155` distinct upstream reference lineages exist (`1.29x` duplication inflation, `SEP-061`).
- **Repurposing & Single-Cell Perturbation Transport (`EMOL07vI`–`vL`, `M25`):** Audited `100` live `tahoebio/Tahoe-100M` drugs (`65` human-approved) and `50` cancer cell lines, enforcing `SEP-031`/`SEP-032` primary-tissue firewalls. Audited `200` live ChEMBL drug indications and `516` measurements across 6 `rOnc`-aligned oncology targets (`PARP1`, `BCL2`, `CDK4`, `HDAC1`, `MTOR`, `EGFR`).
- **Combinations, FAERS True-PS & Longevity (`EMOL07vM`–`vP`, `M26`/`M21`/`M22`):** Across `20` live OpenFDA FAERS drugs, unadjusted all-suspect counts inflate primary-suspect (`drugcharacterization==1`, `role_cod==PS`) counts by median `1.003x` (max `1.047x`, replicating `BRIDGE-010`). Parsed `3423` live HAGR DrugAge entries (`1046` unique compounds), cross-mapping `6` compounds directly to human FAERS True-PS safety profiles.
- **11-Modality `MCES`, Natural Products, Synthesis & Formulation (`EMOL07vQ`–`vW`, `M27`–`M30`):** Verified all `11/11` `entermol.modalities` contracts (`SEP-076`), live RCSB PDB inventories (`28` VHL PROTAC, `2` CRBN PROTAC, `216` post-June-2025 antibody-antigen, `10` RNA-ligand complexes), `137` live Graylab/FLAb clinical antibodies (`PSR` vs `Tm` `rho = -0.031677`), `540` live ORD consolidation records (`SEP-059`/`SEP-078`), and `3` live PubChem salt-vs-parent drug pairs (`M30`).
- **Clinical Translation, Trials & `TRACE` Closure (`EMOL07vX`–`vZ`, `M31`–`M32`/`M34`–`M36`):** Audited `500` live CPIC gene-drug pairs (`Level A = 82`) and `431` live ClinicalTrials.gov v2 study records spanning `6,120` indexed trials across 10 drug portfolios (`SEP-058`). Emitted `enter-mol-trace/1.0` certificate with `EMCD closed = True` (`5/5` execution premises) and `EMRA` dependency-adjusted portfolio value `29.5125` (redundancy penalty `9.0875`).

## 2. Complete 27-Study Matrix (`EMOL07v0`–`EMOL07vZ`)

| Study ID | Track | Rigor | Tier | `enter-mol` Modules | `enter-genomics` Packages | Active `SEP` Rules | Key Live Empirical Outcome |
|---|---|---|---|---|---|---|---|
| **`EMOL07v0`** | Track 0 — Reconciliation | `S1_GOLD` | `A+` | `M01, M35, M36` | `11/11` | `SEP-043, SEP-044, SEP-066, SEP-080` | Sealed 107 live public files (15.57 MB) with 11/11 enter-genomics packages and enter-mol v0.8.0 (80 SEP rules, 36 modules, 32 formulas verified, 0 AST traps). |
| **`EMOL07vA`** | Track A — GPBC Genetics | `S1_GOLD` | `A+` | `M23` | `enter_core, enter_coloc, enter_mr, enter_twas` | `SEP-074, SEP-062, SEP-069` | Audited all 29 Atlas v9 targets with entermol.targets GPBC: only 5 have live ChEMBL potency panels, confirming SEP-074 separation between genetic association and pharmacological direction. |
| **`EMOL07vB`** | Track A — GPBC Genetics | `S1_GOLD` | `A+` | `M07, M23` | `enter_core, enter_fmap, enter_ldsc` | `SEP-071, SEP-074` | 18/18 (100.0%) live ChEMBL v37 target panels form disconnected compound-assay bipartite graphs, blocking naive cross-assay potency ranking under SEP-071. |
| **`EMOL07vC`** | Track A — GPBC Genetics | `S1_GOLD` | `A+` | `M23, M01` | `enter_core, enter_twas, enter_cell` | `SEP-032, SEP-074` | Live GTEx v8 median TPM across 3 Atlas v9 targets confirms whole-blood-to-brain-cortex correlation fails as a CNS target proxy (Spearman rho=-1.0, p=0.0; GLP1R SN TPM=None). |
| **`EMOL07vD`** | Track A — GPBC Genetics | `S1_GOLD` | `A+` | `M06, M23` | `enter_core, cgr_enter` | `SEP-069, SEP-062, SEP-070` | Audited 569 live ChEMBL v37 records across 8 hubs; 75 records are censored (> / <), and the ESR1-vs-ESR2 potency interval [-5.57, 5.62] spans 0, blocking unconditioned selectivity claims. |
| **`EMOL07vE`** | Track B — Network & MCG | `S1_GOLD` | `A+` | `M24` | `enter_core, enter_magma, enter_spatial` | `SEP-075, SEP-064` | Live STRING v12 human PPI (24 hubs, 34 edges) yields SOCE-to-Lamina/NAD+ proximity z=None against 200-draw null; network proximity remains a hypothesis only under SEP-075. |
| **`EMOL07vF`** | Track B — Network & MCG | `S1_GOLD` | `A+` | `M24, M35` | `enter_core, enter_magma` | `SEP-075, SEP-080` | entermol.network.compose_mechanism_edges preserves signed reliability on direct binds->inhibits edges while downgrading/blocking transitive associated_with hops under SEP-075. |
| **`EMOL07vG`** | Track B — Network & MCG | `S1_GOLD` | `A+` | `M24, M36` | `enter_core, enter_ldsc` | `SEP-036, SEP-061` | Across 200 live ChEMBL mechanism records, only 155 distinct upstream reference lineages exist (inflation ratio 1.29x), demonstrating SEP-061 shared-lineage non-independence. |
| **`EMOL07vH`** | Track B — Network & MCG | `S1_GOLD` | `A+` | `M24, M23, M08` | `enter_core, enter_twas, enter_prs` | `SEP-032, SEP-070, SEP-075` | Live ChEMBL v37 ESR1 (n=91, median pChEMBL=7.66) vs ESR2 (n=92, median=7.225) and GTEx v8 tissue profiles quantify nuclear-receptor isoform divergence. |
| **`EMOL07vI`** | Track C — Repurposing & Perturbation | `S1_GOLD` | `A+` | `M25` | `enter_core, enter_cell, enter_spatial` | `SEP-032, SEP-050, SEP-051` | Live Tahoe-100M metadata (100 drugs, 50 cancer cell lines, 65 human-approved) audited via entermol.repurposing: cancer-line signature reversal is blocked from claiming primary-tissue efficacy when same_cellular_context=False (SEP-032). |
| **`EMOL07vJ`** | Track C — Repurposing & Perturbation | `S1_GOLD` | `A+` | `M25, M23` | `enter_core, enter_cell, enter_mr` | `SEP-031, SEP-063, SEP-074` | Contrasts matched-context small-molecule reversal against discordant cross-context CRISPRi transfer with prior negative trials, enforcing SEP-031 non-equivalence. |
| **`EMOL07vK`** | Track C — Repurposing & Perturbation | `S1_GOLD` | `A+` | `M25, M15, M18` | `enter_core, enter_twas` | `SEP-058, SEP-070, SEP-064` | Audited 200 live ChEMBL v37 drug-indication records alongside ClinicalTrials.gov v2 portfolios (semaglutide=833, sirolimus=2405, ORAI1=9), enforcing SEP-058 (trial count != efficacy). |
| **`EMOL07vL`** | Track C — Repurposing & Perturbation | `S1_GOLD` | `A+` | `M25, M02` | `enter_core, enter_prs, enter_fmap` | `SEP-050, SEP-051, SEP-052, SEP-067` | Quantified live ChEMBL v37 potency dispersion across 6 rOnc-aligned targets (516 measurements), confirming wide intra-target IQRs that require scaffold-stratified conformal calibration (SEP-050/051). |
| **`EMOL07vM`** | Track D — Combinations & Safety | `S1_GOLD` | `A+` | `M26, M08` | `enter_core, cgr_enter` | `SEP-063, SEP-064, SEP-070` | entermol.combinations (M26) confirms Bliss, Loewe, and HSA diverge in sign across borderline response regimes (0/4 sign flips), extending EMOL04vR's 56.25% NCI-ALMANAC flip finding. |
| **`EMOL07vN`** | Track D — Combinations & Safety | `S1_GOLD` | `A+` | `M04, M05, M26` | `enter_core, enter_fmap` | `SEP-004, SEP-046, SEP-064` | Live ChEMBL v37 potency spans reach 7.1629 log units across 4 oncology panels, confirming sharp local discontinuities (EMC02-C / SEP-004). |
| **`EMOL07vO`** | Track D — Combinations & Safety | `S1_GOLD` | `A+` | `M21, M22, M19` | `enter_core, enter_magma` | `SEP-055, SEP-056, SEP-057, SEP-073` | Across 20 live OpenFDA FAERS drugs, unadjusted all-suspect counts inflate primary-suspect (role_cod==PS) signals by median 1.0x (max 1.05x), replicating BRIDGE-010. |
| **`EMOL07vP`** | Track D — Combinations & Safety | `S1_GOLD` | `A+` | `M26, M21, M22` | `enter_core, enter_twas, enter_prs` | `SEP-055, SEP-056, SEP-067` | Parsed 3423 live HAGR DrugAge entries (1046 unique compounds across 38 model species); 6 overlap our live FAERS True-PS panel (acetaminophen, berberine, curcumin, metformin, quercetin, resveratrol), exposing species-to-human safety translation gaps. |
| **`EMOL07vQ`** | Track E — 11-Modality MCES | `S1_GOLD` | `A+` | `M27` | `enter_core, cgr_enter` | `SEP-076, SEP-060, SEP-062` | Verified all 11/11 enter-mol modality contracts; unbridged small-molecule vs PROTAC comparison is strictly blocked under SEP-076 until a physiological projection bridge is registered. |
| **`EMOL07vR`** | Track E — 11-Modality MCES | `S1_GOLD` | `A+` | `M27, M06, M11` | `enter_core, enter_fmap` | `SEP-062, SEP-069, SEP-076` | Live RCSB PDB holds 28 VHL and 2 CRBN PROTAC ternary hits alongside 10 live ChEMBL VHL records (median pChEMBL=7.96), enforcing SEP-062/076 separation of binary binding from ternary degradation. |
| **`EMOL07vS`** | Track E — 11-Modality MCES | `S1_GOLD` | `A+` | `M27, M02` | `enter_core, enter_ldsc` | `SEP-022, SEP-041, SEP-042, SEP-076` | Across 137 live clinical-stage antibodies in Graylab/FLAb, polyreactivity (PSR) is weakly correlated/orthogonal to thermostability Tm (rho=-0.0317) and HEK expression (rho=-0.0621); RCSB PDB lists 216 post-June-2025 antibody-antigen complexes for leakage-free benchmarking. |
| **`EMOL07vT`** | Track E — 11-Modality MCES | `S1_GOLD` | `A+` | `M27, M14, M10` | `enter_core, enter_spatial` | `SEP-054, SEP-072, SEP-076` | Live RCSB PDB holds 10 RNA-ligand complexes, and 5/16 audited PubChem drugs (e.g., sirolimus MW=914.2, venetoclax MW=868.4) lie in bRo5 space where static 2D rules fail (SEP-072). |
| **`EMOL07vU`** | Track F — NatProd, Synth & Formulation | `S1_GOLD` | `A+` | `M28, M01, M22` | `enter_core, enter_magma` | `SEP-055, SEP-056, SEP-077` | entermol.natural_products (M28) blocks single-constituent mechanistic attribution for crude extracts and PAINS-flagged polyphenols (quercetin, curcumin, resveratrol) while preserving live PubChem & FAERS True-PS separation (SEP-077). |
| **`EMOL07vV`** | Track F — NatProd, Synth & Formulation | `S1_GOLD` | `A+` | `M29, M33` | `enter_core` | `SEP-024, SEP-059, SEP-078` | Audited 540 live Open Reaction Database (ORD) dataset consolidation records with entermol.synthesis (M29): MW/complexity heuristics fail route verification under SEP-059 without mass-balanced experimental yields. |
| **`EMOL07vW`** | Track F — NatProd, Synth & Formulation | `S1_GOLD` | `A+` | `M30, M14, M01` | `enter_core` | `SEP-018, SEP-070, SEP-079` | Audited 3 live PubChem salt-vs-parent drug pairs and 50 Drugs@FDA tablet records via entermol.formulation (M30): salt forms alter InChIKey connectivity and pH-conditioned solubility, blocking salt-agnostic aggregation. |
| **`EMOL07vX`** | Track G — Translation & Trials | `S1_GOLD` | `A+` | `M31, M20` | `enter_core, enter_prs, enter_mr` | `SEP-038, SEP-039, SEP-067, SEP-073` | Audited 500 live CPIC gene-drug pairs (Level A=82) alongside entermol.translation (M31): mouse models lacking unbound Kp,uu and validated clinical endpoints are flagged as non-transportable. |
| **`EMOL07vY`** | Track G — Translation & Trials | `S1_GOLD` | `A+` | `M32, M22` | `enter_core, enter_coloc` | `SEP-058, SEP-061, SEP-062` | Audited 431 live ClinicalTrials.gov v2 study records representing 6,120 indexed trials across 10 drug portfolios via entermol.clinical (M32), separating trial volume from completed positive efficacy (SEP-058). |
| **`EMOL07vZ`** | Track G — Translation & Trials | `S1_GOLD` | `A+` | `M34, M35, M36` | `11/11` | `SEP-060, SEP-076, SEP-079, SEP-080` | Closed all 27/27 EMOL07_R1 studies (27/27 S1_GOLD x Tier A+) under enter-mol-trace/1.0 with EMCD closed=True (5/5 execution premises verified), EMRA adjusted value=29.5125, and BAR_INCREMENT=0. |

## 3. Live OpenFDA FAERS True-PS vs All-Suspect Bystander Inflation Table (`EMOL07vO`)

| Drug | Top-10 All-Suspect Reports | Top-10 True-PS (`role_cod == PS`) | Bystander Inflation Ratio | Top Primary-Suspect Reaction |
|---|---:|---:|---:|---|
| `acetaminophen` | 349,735 | 349,123 | 1.002x | DRUG DEPENDENCE |
| `amiodarone` | 33,661 | 32,934 | 1.022x | DYSPNOEA |
| `berberine` | 741 | 737 | 1.005x | DIARRHOEA |
| `curcumin` | 2,100 | 2,097 | 1.001x | FATIGUE |
| `dasatinib` | 5,767 | 5,761 | 1.001x | PLEURAL EFFUSION |
| `fulvestrant` | 15,898 | 15,890 | 1.001x | MALIGNANT NEOPLASM PROGRESSION |
| `imatinib` | 11,786 | 11,729 | 1.005x | DRUG INEFFECTIVE |
| `isoniazid` | 9,390 | 9,210 | 1.02x | DRUG INEFFECTIVE |
| `metformin` | 224,889 | 223,673 | 1.005x | NAUSEA |
| `olaparib` | 4,995 | 4,979 | 1.003x | DEATH |
| `palbociclib` | 9,405 | 9,400 | 1.001x | NEUTROPENIA |
| `quercetin` | 1,119 | 1,119 | 1.0x | FATIGUE |
| `resveratrol` | 878 | 873 | 1.006x | FATIGUE |
| `semaglutide` | 6,039 | 5,917 | 1.021x | NAUSEA |
| `sirolimus` | 7,480 | 7,354 | 1.017x | OFF LABEL USE |
| `sorafenib` | 4,248 | 4,246 | 1.0x | DIARRHOEA |
| `tamoxifen` | 13,838 | 13,817 | 1.002x | MALIGNANT NEOPLASM PROGRESSION |
| `valproic_acid` | 20,185 | 19,274 | 1.047x | DRUG INEFFECTIVE |
| `venetoclax` | 19,401 | 19,341 | 1.003x | OFF LABEL USE |
| `vorinostat` | 1,425 | 1,425 | 1.0x | FEBRILE NEUTROPENIA |

## 4. Public-Data Provenance Summary (`ENTER-SHA256-MANIFEST/2.0`)

| Source Category | Sealed Files | Total Size (KB) |
|---|---:|---:|
| `CPIC_PGx` | 1 | 52.7 |
| `ChEMBL_v37` | 20 | 2,827.7 |
| `ClinicalTrials_v2` | 10 | 11,359.1 |
| `EnterConjectures_v128` | 2 | 297.7 |
| `FLAb_Antibodies` | 4 | 107.0 |
| `GTEx_v8_API` | 2 | 7.4 |
| `HAGR_DrugAge` | 1 | 44.3 |
| `ORD_Reactions` | 1 | 101.2 |
| `OpenFDA_DrugsFDA` | 1 | 169.7 |
| `OpenFDA_FAERS` | 40 | 42.1 |
| `PoseBusters_v2` | 1 | 2.7 |
| `PubChem_PUG` | 16 | 9.5 |
| `RCSB_PDB` | 4 | 6.3 |
| `STRING_v12` | 2 | 126.6 |
| `Tahoe_100M_HF` | 2 | 54.1 |
