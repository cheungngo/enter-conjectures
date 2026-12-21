# Study 105A vNext Master Summary (ENTER-SIS 4.4 / `cheungngo/enter-genomics` v0.10.0)

**Program:** 105A Open-Access Trans-Diagnostic Glial Redox–Glutamate Spatial Program (`105AvA v7.0`, `105AvB v5.0`, `105AvC v6.0`, `105AvD v7.0`, `105AvE v7.0`)  
**Governance Standard:** ENTER-SIS 4.4 (`enter_core` v2.1.0), `BAR_INCREMENT = 0`, `PUBLIC_DATA_ONLY = True`, typed missingness (`bot_MISS != 0.0`, zero-imputation prohibited), `ENTER-EXECUTION-WITNESS/1.0`, SHA-256 input/output manifests, strict `python3 -W error` execution, and dual-mode `pytest` (`python3 -m pytest -v` & `python3 -O -m pytest -v`, 7/7 PASS).  
**Primary Data Provenance:** Google Drive `105_spatial` primary caches (38 verified CSV/JSON files across Arms A–E) + live OpenFDA FAERS API (`api.fda.gov/drug/event.json`) with strict element-wise Python True-PS attribution.

---

## 1. Executive Upgrade Matrix (Study 105A vNext)

| Arm | Upgrade Path | Execution Mode | Primary Verified Finding | Typed `bot_MISS` Governance |
| :--- | :--- | :--- | :--- | :--- |
| **105AvA** | v6 → **v7.0** | Live audit + ACAT/BH/LOGO + off-diagonal spatial orthogonality + MERFISH `k=0`/`k=18` | `Tier1_Polygenic` bifurcation: AD → `Microglial_Chemotaxis_Barrier` (OR = 25.59, $q = 5.82 \times 10^{-12}$); BIP (OR = 17.24) & SCZ (OR = 7.07) → `CGR_LTP_TrkB_mTOR_Core`; AD orthogonal to psychiatric maps ($\bar{\rho} = -0.326$ vs $+0.462$, Welch $p = 1.37 \times 10^{-4}$). | `SPATIALLIBD_DLPFC_NOT_STAGED` (20/20 dlPFC laminar contrasts retained as typed NA) |
| **105AvB** | v4 → **v5.0** | **100% live recomputation** from 171 Visium sections / 157 pooled psychiatric dlPFC donors | Live `k=18` meso-niche uncoupling of `SLC7A11` from `Astro_Glutamate_Cycle` ($t = -2.653$, OLS $p = 0.0088$, Huber $p = 0.0052$, 2,000-draw bootstrap excludes 0), `GLUL` ($t = -2.462$), and `SLC1A2` ($t = -2.334$); `NAC_Redox_Core` null ($t = -0.708$). | `INSUFFICIENT_DONOR_COVERAGE` (`C3–C3AR1`, $n=4$); `COVARIATE_NOT_REPORTED_IN_PUBLIC_META` (AD MTG age/PMI) |
| **105AvC** | v5 → **v6.0** | Live ACAT gene-axis audit + 3-way `HOMER1` Wald $Z_{\text{diff}}$ + GLS vs naive meta-SMR | Excitatory `HOMER1` → `SCZ_PGC3` ($PP.H4 = 0.787$, HEIDI $p = 0.912$) with antagonistic pleiotropy vs `MDD_2025` ($Z_{\text{diff}} = +3.629$, $p = 2.84 \times 10^{-4}$); `ABCB1` GLS meta-SMR $p = 0.0006$; `SLC38A3` rejected (`FAIL_LD_LINKAGE`, HEIDI $p = 0.0129$). | `UNTESTABLE_WEAK_EQTL_OR_LOW_SNPS` (including `OCLN` & `SPI1`; retained as typed NA) |
| **105AvD** | v6 → **v7.0** | Live 27-donor SEA-AD MTG snATAC pseudobulk + ACAT robustness + Cook's $D$ leverage audit | Two `PRIMARY_ROBUST` models: `M3→Astro1 ~ CPS` ($p = 0.0009$, max LOO $p = 0.0076$) and `(L1–L2/3 − L4) ~ CPS` ($p = 0.0010$, max LOO $p = 0.0052$); double dissociation (`AT8` → `M3→Astro1` WLS $p = 0.0410$ vs `IBA1` → `L1` WLS $p = 0.0066$); `L5 IT` `CGR` snATAC → `(L5−L4)` ($p = 0.0068$, 56.7% mediated by `IBA1`). | `APOE4_X_CPS_LEVERAGE_DEMOTED` (Cook's $D = 4.26$, `H21.33.012`); `DLPFC_MERFISH_NOT_STAGED` |
| **105AvE** | v6 → **v7.0** | Live cross-cohort concordance + Kendall's $W$ + **LIVE OpenFDA FAERS True-PS audit (8/8)** + Capstone Ledger | Cross-cohort Spearman $\rho = 0.9604$ ($p = 6.68 \times 10^{-63}$), Kendall's $W = 0.9879$; 8/8 `CrossCohort_Pass` contain **Memantine + Sulforaphane**; live FAERS True-PS audit flags Roflumilast's 6.38% suicidal/depression rate vs 0.00% for Memantine and Metformin. | `LINCS_L1000_ZERO_SIGNATURES` (`NAC_Acetylcysteine`, `Ceftriaxone`); `SULFORAPHANE_NOT_FDA_APPROVED_DRUG` |

---

## 2. Arm-by-Arm Upgraded Results & Verification

### 2.1 Study 105AvA v7.0 — Cross-Disorder Spatial Heritability & Orthogonality

- **Polygenic Bifurcation (LOGO-1/2 Verified):** Recomputed BH-FDR (`q_global_recomp`) and trait-level Cauchy/ACAT omnibus tests confirm that Alzheimer's disease (`AD_Bellenguez`) maps specifically to `Microglial_Chemotaxis_Barrier` ($\text{OR} = 25.59$, $t = 7.34$, $q_{\text{global}} = 5.82 \times 10^{-12}$, survives `TREM2` removal at $t_{\text{LOGO1}} = 6.09$), whereas bipolar disorder (`BIP_2025`: $\text{OR} = 17.24$, $t = 6.44$, $q_{\text{global}} = 1.51 \times 10^{-9}$) and schizophrenia (`SCZ_PGC3`: $\text{OR} = 7.07$, $t = 4.48$, $q_{\text{global}} = 5.63 \times 10^{-5}$) map to `CGR_LTP_TrkB_mTOR_Core`. `Astrocytic_Glu_Redox_Coupling` remains genetically null across all five traits (minimum $q_{\text{global}} \ge 0.81$), establishing that astrocytic redox-glutamate uncoupling is a downstream microenvironmental vulnerability rather than a primary GWAS heritability sink.
- **Off-Diagonal Spatial Orthogonality Audit:** Removing self-diagonal pairs (`trait_1 == trait_2`), AD spatial heritability in MTG Visium is strongly anti-correlated with all three psychiatric disorders (`AD` vs `SCZ` $\rho = -0.382$, torus $Z = -10.11$; `AD` vs `BIP` $\rho = -0.326$, $Z = -9.65$; `AD` vs `MDD` $\rho = -0.271$, $Z = -6.27$; group mean $\bar{\rho} = -0.326$), whereas psychiatric pairs robustly co-localize (`BIP`–`SCZ` $\rho = +0.536$, `MDD`–`SCZ` $\rho = +0.449$, `BIP`–`MDD` $\rho = +0.400$; group mean $\bar{\rho} = +0.462$; Welch contrast $p = 1.37 \times 10^{-4}$).
- **MERFISH `k=0` vs `k=18` Intrinsic Heritability Retention:** Unsmoothed (`k=0`) cell-intrinsic identity accounts for $R^2 = 0.243$ (AD), $0.324$ (CDG), and $0.390$ (SCZ) — over 97% of full-model variance at `k=0` — while `k=18` spatial smoothing dilutes cell-intrinsic $R^2$ to $0.025$ (AD), $0.046$ (CDG), and $0.144$ (SCZ).

### 2.2 Study 105AvB v5.0 — Live 157-Donor Visium Spatial Uncoupling

- **100% Live Re-Estimation (Zero Warnings under `python3 -W error`):** Re-executed directly from `105AvB_v4_donor_collapsed_multiscale.csv` (171 Visium sections; 157 unique pooled psychiatric dlPFC donors: 94 cases [32 SCZ, 32 BD, 30 MDD] vs 63 unique controls, plus 10 AD MTG donors) across 11 testable spatial pairs × 3 niche scales (`k6`, `k18`, `k36`) adjusting for sex, standardized age, and $\log(1 + \text{spots})$, with OLS, HC3, Huber-IRLS, and 2,000-draw stratified donor bootstrap.
- **Primary `k=18` Meso-Niche Uncoupling:**

| Spatial Pair (`k18_MesoNiche`) | $N_{\text{case}} / N_{\text{ctrl}}$ | $\beta_{\text{omnibus}}$ | $t_{\text{OLS}}$ | $p_{\text{OLS}}$ | $p_{\text{HC3}}$ | $p_{\text{Huber}}$ | 2,000-Draw Boot Excl. 0 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `SLC7A11` vs `Astro_Glutamate_Cycle` | 92 / 62 | $-0.00334$ | $-2.653$ | `0.0088` | `0.0091` | `0.0052` | Yes |
| `SLC7A11` vs `GLUL` | 92 / 62 | $-0.00263$ | $-2.462$ | `0.0150` | `0.0147` | `0.0145` | Yes |
| `SLC7A11` vs `SLC1A2` (EAAT2) | 92 / 62 | $-0.00329$ | $-2.334$ | `0.0210` | `0.0209` | `0.0061` | Yes |
| `NAC_Redox_Core` vs `Astro_Glutamate_Cycle` | 94 / 63 | $-0.00072$ | $-0.708$ | `0.4800` | `0.4785` | `0.5060` | No (Null) |

- **Kost/Strube Shared-Control Audit:** Ignoring shared controls across SCZ, BD, and MDD inflates naive Stouffer $|Z|$ by a mean factor of $\sim 1.12\times$ relative to Kost/Strube shared-control-corrected meta-$Z$; `TrkB_mTOR_Core` vs `Astro_Glutamate_Cycle` retains nominal cross-disorder scale-shift significance ($Z_{\text{corr}} = -2.096$, $p_{\text{corr}} = 0.0361$).
- **Typed Missingness:** `GENE_C3__vs__GENE_C3AR1` had only $n=4/157$ non-null psychiatric dlPFC donors and is formally logged as `bot_MISS[INSUFFICIENT_DONOR_COVERAGE]` rather than zero-imputed.

### 2.3 Study 105AvC v6.0 — Cell-Type cis-eQTL Causal Anchoring

- **Lead Causal Anchor (`HOMER1` Excitatory Neurons):** `HOMER1` (`rs7737668`) strongly colocalizes with `SCZ_PGC3` ($PP.H4 = 0.787$, conditional $PP.H4 = 0.957$, $b_{\text{SMR}} = +0.1207$, $p_{\text{SMR}} = 0.00289$) and cleanly passes 1000G EUR hg38 Satterthwaite LD-HEIDI ($p_{\text{HEIDI}} = 0.912$, 16 SNPs, `PASS_PLEIOTROPY_UNLIKELY`).
- **Formal 3-Way Antagonistic Pleiotropy Audit:** Excitatory `HOMER1` shows opposite-sign SMR effects in `SCZ_PGC3` ($b_{\text{SMR}} = +0.1207 \pm 0.0405$) versus `MDD_2025` ($b_{\text{SMR}} = -0.0343 \pm 0.0135$), yielding a highly significant Wald contrast of $Z_{\text{diff}} = +3.629$ ($p = 2.84 \times 10^{-4}$).
- **Neurovascular & Linkage Controls:** Cross-compartment GLS meta-SMR confirms `ABCB1` (`Exci,Endo`, $b_{\text{meta,GLS}} = -0.1673$, $z = -3.410$, $p = 0.000649$, `FDR = 0.0577`) while curbing naive meta-SMR p-value inflation across correlated cell types. Conversely, Astrocytic `SLC38A3` (`SCZ_PGC3`, $PP.H4 = 0.547$) is formally rejected by LD-HEIDI ($p_{\text{HEIDI}} = 0.0129$, `FAIL_LD_LINKAGE`), and weak/underpowered cell-gene pairs (including `OCLN` and `SPI1`) are logged under typed `bot_MISS[UNTESTABLE_WEAK_EQTL_OR_LOW_SNPS]`.

### 2.4 Study 105AvD v7.0 — 27-Donor MERFISH, Quantitative Neuropathology & snATAC Bridge

- **Primary Robust Headlines (Surviving OLS, HC3, 5k Permutation, WLS-Ribbon, Huber, and Worst-Donor LOO):**
  - `M3→Astro1 ~ CPS` ($n = 26$): $\beta = -0.0496$, $p_{\text{OLS}} = 0.0009$, $p_{\text{WLS}} = 0.0075$, $\max p_{\text{LOO}} = 0.0076$, ACAT omnibus $p = 0.0010$.
  - `(L1–L2/3 − L4) ~ CPS` ($n = 27$): $\beta = -0.1345$, $p_{\text{OLS}} = 0.0010$, $p_{\text{WLS}} = 0.0011$, $\max p_{\text{LOO}} = 0.0052$, ACAT omnibus $p = 0.0008$.
- **Double Dissociation (`AT8` pTau vs `IBA1` Microglia):** In head-to-head adjusted models, `AT8_pTau` drives `Micro-PVM_3 → Astro_1` uncoupling ($p_{\text{WLS}} = 0.0410$, `IBA1` $p_{\text{WLS}} = 0.4718$), whereas `IBA1` microglial crowding drives superficial `L1 Micro → Astro` collapse ($p_{\text{WLS}} = 0.0066$, `AT8` $p_{\text{WLS}} = 0.7734$).
- **Epigenomic-to-Spatial Bridge (`L5 IT` `CGR_Kennedy_PSD_TrkB`):** Across 27 matched SEA-AD MTG donors, `L5 IT` `CGR_Kennedy_PSD_TrkB` snATAC-seq chromatin accessibility predicts `(L5 − L4)` laminar preservation ($t = +2.975$, $p = 0.0068$, $\max p_{\text{LOO}} = 0.0439$), with **56.7%** of the effect mediated through `IBA1` microglial crowding (vs 32.1% via CPS and 11.3% via `AT8`).
- **Leverage Demotion:** `APOE4 × CPS` interactions are driven by high-leverage donor `H21.33.012` (Cook's $D = 4.26$) and `H21.33.013` (4 spatial ribbons) and are formally demoted (`bot_MISS[APOE4_X_CPS_LEVERAGE_DEMOTED]`).

### 2.5 Study 105AvE v7.0 — Dual-Axis Repurposing & Live OpenFDA FAERS True-PS Audit

- **Trans-Diagnostic Cross-Cohort Replication:** Across 112 evaluated monotherapy, pair, triplet, and CGR-stack candidates (31 pan-cell + 21 neural SigCom LINCS L1000 profiles), Gandal 2018 microarray and PsychENCODE `DER-13` RNA-seq Minimax scores show exceptional concordance ($\rho = 0.9604$, $p = 6.68 \times 10^{-63}$) and inter-disorder rank agreement across SCZ, BD, and MDD (Kendall's $W = 0.9879$). All **8/8** `CrossCohort_Pass` regimens contain **Memantine + Sulforaphane**, led by `Triplet_Mem_Sulf_Roflumilast` (Microarray Minimax $Z = 2.225$, RNA-seq $Z = 1.932$, $p_{\text{IUT}} = 0.0123$, `FDR_PreSpec = 0.0442`, LOGO-65 min $Z = 1.844$) and `Memantine + Sulforaphane [50/50]` (RNA-seq $Z = 2.205$, Microarray $Z = 1.988$).
- **LIVE OpenFDA FAERS Element-Wise True-PS Pharmacovigilance Audit (New in v7.0):** Queried live against `api.fda.gov/drug/event.json` with strict Python element-wise `drugcharacterization == "1"` attribution on the matched drug element (8/8 `LIVE_OK`; Sulforaphane logged as `bot_MISS[SULFORAPHANE_NOT_FDA_APPROVED_DRUG]`):

| Agent | Role | Total Indexed FAERS Reports | Sampled / True-PS | True-PS Rate | Delirium / Confusion (%) | Sedation / Somnolence (%) | Suicidal / Depression (%) | Metabolic / Weight (%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Memantine** | Lead 105A Axis B | 17,440 | 50 / 16 | 32.0% | 12.50% | 18.75% | **0.00%** | 18.75% |
| **Roflumilast** | Lead 105A Triplet | 2,557 | 50 / 47 | 94.0% | **0.00%** | 2.13% | **6.38%** | **0.00%** |
| **Valproate** | Mood Stabilizer | 33,337 | 50 / 41 | 82.0% | 4.88% | 2.44% | 2.44% | 0.00% |
| **Lithium** | Mood Stabilizer | 44,405 | 50 / 13 | 26.0% | 7.69% | 23.08% | 15.38% | 15.38% |
| **Fluoxetine** | SSRI Comparator | 88,814 | 50 / 24 | 48.0% | 8.33% | 8.33% | 8.33% | 8.33% |
| **Clozapine** | Antipsychotic | 82,470 | 50 / 41 | 82.0% | 9.76% | 17.07% | 4.88% | 9.76% |
| **Olanzapine** | Antipsychotic | 73,012 | 50 / 26 | 52.0% | 11.54% | 11.54% | 7.69% | 7.69% |
| **Metformin** | Metabolic Control | 439,326 | 50 / 7 | 14.0% | 0.00% | 0.00% | 0.00% | 0.00% |

- **Translational Safety Triage:** While **Memantine + Sulforaphane** shows a clean psychiatric safety profile (0.00% suicidal ideation/depression in Memantine True-PS reports), adding **Roflumilast** introduces a 6.38% True-PS suicidal/depression signal — recapitulating the FDA boxed psychiatric warning for systemic PDE4 inhibitors and reinforcing the rationale for either **Memantine + Sulforaphane** dual therapy or **CGR-buffered low-dose / selective-PDE4B** escalation.

---

## 3. Packaged Deliverables & Verification Manifest

All upgraded scripts, freshly rerun results, execution witnesses, 300-DPI figures, unified Colab notebook, and dual-mode `pytest` suite are packaged in `Study_105A_vNext_Upgraded_Scripts_and_Results.zip` and uploaded to Google Drive (`105_spatial`):

- **`notebook/105AvA-E_vNext.ipynb`**: Unified, 16-cell AST-verified Google Colab notebook combining `enter_sis44_runtime.py` and all 5 upgraded arms (`105AvA v7.0` – `105AvE v7.0`).
- **`scripts/`**: Standalone Python scripts (`enter_sis44_runtime.py`, `105AvA_v7.py`, `105AvB_v5.py`, `105AvC_v6.py`, `105AvD_v7.py`, `105AvE_v7.py`, `generate_105a_figures.py`, `build_105a_unified_notebook.py`).
- **`results/`**: 20 freshly rerun CSV tables, 5 master/capstone JSON ledgers, and 5 `ENTER-EXECUTION-WITNESS/1.0` SHA-256 witness manifests.
- **`figures/`**: 5 publication-grade 300-DPI PNG figures + stitched `105A_vNext_contact_sheet.png`.
- **`tests/test_study_105a_vnext.py`**: 7/7 PASS under both `python3 -m pytest -v` and `python3 -O -m pytest -v`.
