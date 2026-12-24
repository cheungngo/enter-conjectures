# Programme EC-2026 Wave-3 — Suite CONN01C-R1 Master Summary

**Suite ID:** `CONN01C-R1` (9 Studies: `CONN01Cv0` + `CONN01CvA`–`CONN01CvH`)  
**Governance Protocol:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = 1`, `MISSING_AS_ZERO = 0`, `BAR_INCREMENT = 0`, RFC-8259 Strict JSON)  
**Algorithmic Backbone:** `cheungngo/enter-genomics` (`enter_core`, `enter_coloc`, `enter_cell` CR2 donor-clustered inference, Gavish-Donoho SVHT)  
**Conceptual Framework:** `cheungngo/enter-conjectures` (`CONN-00337`, `CONN-00329`, `HYP-EC-0009`, `HYP-EC-0039`, `HYP-EC-0053`, `cgr-v2`)  
**Verification:** 6/6 dual-mode `pytest` PASS (`python3 -m pytest` & `python3 -O -m pytest`, zero bare `assert`s), 12 dual-format 300-DPI figures (24 PNG/SVG), GraphML Knowledge Graph, and `ENTER-SHA256-MANIFEST/2.0` (40 hashed artifacts).

---

## Executive Synthesis

Suite `CONN01C-R1` directly tests the Wave-3 senescence–SOCE–cardiac splicing hypotheses (`CONN-00337`: `SENESCENCE <-> ORAI1` and `CONN-00329`: `SRL <-> SENESCENCE`) across 100% live public datasets (`GSE130727`, `GSE43292`, `GSE57338`, `GSE113957`, GTEx v8 54-tissue & cis-eQTL API, Broad MitoCarta 3.0, ChEMBL v34, ClinicalTrials.gov v2, and OpenFDA FAERS). Five headline discoveries emerge:

1. **Multi-Scale Simpson's Paradox in `ORAI1 <-> SASP` (`CONN-00337` / `HYP-EC-0039`):** Across 54 GTEx v8 tissues, `ORAI1` and `SASP` co-vary positively ($\rho = +0.467 \to +0.503$ after proliferation + OXPHOS adjustment, $p = 1.06 \times 10^{-4}$), and bulk carotid atheroma (`GSE43292`) initially mirrors this ($\rho_{\text{raw}} = +0.345$, $p = 5.27 \times 10^{-3}$). However, inside **vascular endothelial cells (`HAEC` + `HUVEC`, $n = 11$, `GSE130727`)**, `ORAI1 <-> SASP` flips to a stark **inverse coupling ($\rho = -0.864$, $p = 6.12 \times 10^{-4}$)**. Equally striking, in donor-clustered CR2 OLS of paired carotid atheroma (`GSE43292`, $N = 64$, 32 donors) controlling for `CCDC71L`, macrophage fraction ($\beta_{\text{MAC}} = +0.419, p = 6.79 \times 10^{-3}$), and VSMC fraction, `ORAI1` flips to an **independent negative effect ($\beta_{\text{ORAI1}} = -0.524, p = 2.12 \times 10^{-3}$)** while 7q22.3 `CCDC71L` retains an independent positive SASP coupling ($\beta_{\text{CCDC71L}} = +0.569, p = 3.70 \times 10^{-3}$).
2. **`CONN-00329` (`SRL <-> SENESCENCE` / `HYP-EC-0053`) Bounded Null & Compartment Exclusion:** In failing human left ventricle (`GSE57338`, $N = 313$), raw `SRL <-> SASP` ($\rho = -0.191, p = 6.82 \times 10^{-4}$) attenuates after fibroblast, T-cell, and proliferation adjustment to $\rho_{\text{adj}} = -0.103$ ($p = 0.0698$) and passes **TOST statistical equivalence to null** at bound $\pm 0.20$ ($p_{\text{TOST}} = 0.0395$). In aging/HGPS human dermal fibroblasts (`GSE113957`, $N = 143$), `SRL` is effectively unexpressed (median `0.009 FPKM`) and formally locked as `bot_MISS[SRL_STRIATED_MUSCLE_RESTRICTED_UNEXPRESSED_IN_FIBROBLASTS]`.
3. **GTEx v8 Wakefield ABF & `HYP-EC-0009` Prior-Sensitivity Firewall (`CONN01CvD`):** Although `ORAI1` achieves strong single-prior default colocalization ($p_{12} = 10^{-5}$) between `Whole_Blood` and `Artery_Aorta` ($\text{PP.H4} = 0.923, F = 44.9$) and between `Whole_Blood` and `Muscle_Skeletal` ($\text{PP.H4} = 0.874, F = 79.9$), sweeping $p_{12} \in \{10^{-6}, 10^{-5}, 10^{-4}\}$ exposes severe prior instability ($\Delta \text{PP.H4} = 0.446$ and $0.576$), triggering an automatic downgrade to **`DOWNGRADED_PRIOR_SENSITIVE`**. By contrast, `SRL` (`Heart_Left_Ventricle` vs `Heart_Atrial_Appendage`, $n = 14$, $F = 41.8$) achieves **`PASS_ROBUST_COLOC`** ($\text{PP.H4} = [0.943, 0.994, 0.999], \Delta = 0.056$).
4. **Orthogonal Bioenergetic Architecture & `cgr-v2` Backfire Guardrails (`CONN01CvE`–`CONN01CvF`):** Across 54 GTEx v8 tissues (36 registry genes), Gavish-Donoho SVHT recovers optimal rank $k = 9$ (threshold `6.34`; top 3 singular values explain `66.1%` variance), with `SASP` strictly orthogonal to Broad MitoCarta 3.0 `OXPHOS` ($\rho = +0.024, p = 0.865$). In the 12-pair `cgr-v2` backfire screen, `ORAI1` exhibits strong inverse coupling with `ATP2A2` (SERCA2) in carotid atheroma ($\rho = -0.551, p = 2.38 \times 10^{-6}$), while `SRC` shows inverse coupling with `OXPHOS` in failing human LV ($\rho = -0.327, p = 3.24 \times 10^{-9}$).
5. **Pharmacovigilance & Bystander Inflation Audit (`CONN01CvG`):** Live element-wise OpenFDA FAERS True-PS filtering exposes a **103.3x bystander inflation** for `QUERCETIN` (1,550 any-role reports vs 1/100 True-PS = 1.0%) and **100% bystander** status for `FISETIN` (0/8 True-PS). Conversely, clinically potent senolytics carry steep True-PS organ liabilities: `DASATINIB` (`SRC/ABL`, 88.0% True-PS, 413 CT.gov trials) shows **26.14% cardiac/pleural effusion/PAH** and **12.50% thrombocytopenia/hematologic** burden in True-PS reports, while `NAVITOCLAX` (`BCL2L1`, 92.0% True-PS, 45 CT.gov trials) shows **28.26% thrombocytopenia/hematologic** toxicity. `ZEGOCRACTIN` (`ORAI1`, 7 Phase 1–2 CT.gov trials, 20 ChEMBL v34 hits $\ge 6.0$, max pChEMBL `8.92`) has `0` FAERS reports and is preserved cleanly as `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS:ZEGOCRACTIN]`.

---

## Study-by-Study Empirical Ledger (`CONN01Cv0`–`CONN01CvH`)

| Study ID | Focus & Datasets | Key Quantitative Results | Governance / Verdict |
| :--- | :--- | :--- | :--- |
| **CONN01Cv0** | Frozen `CONN01C-SEN42` registry & Broad MitoCarta 3.0 lock | `42/42` genes mapped to GTEx v8 GENCODE v26 (`bot_MISS = 0`); `169` OXPHOS core genes (`1,136` total MitoCarta 3.0); `0` SASP–proliferation overlap; GRCh37 `ORAI1` verified as `ENSG00000182500` | `PASS_LOCKED` |
| **CONN01CvA** | `CONN-00337` (`SENESCENCE <-> ORAI1`) across 4 triggers & 4 cell lines (`GSE130727`, $N = 37$) | Overall `ORAI1 <-> SASP` raw $\rho = +0.144$ ($p = 0.396$), prolif-adj $\rho = +0.269$ ($p = 0.107$), CR2 $\beta = +0.172$ ($p = 0.172$); **vascular endothelium (`HAEC` + `HUVEC`, $n = 11$): $\rho = -0.864$ ($p = 6.12 \times 10^{-4}$)**; `SASP` score $\Delta = +0.704$ ($p = 7.52 \times 10^{-7}$), `STIM1` $\Delta = +0.381$ ($p = 8.26 \times 10^{-3}$) | `SUPPORTED` (Endothelial Inversion) |
| **CONN01CvB** | Paired human carotid atheroma (`GSE43292`, $N = 64$, 32 donors) | Raw `ORAI1 <-> SASP` $\rho = +0.345$ ($p = 5.27 \times 10^{-3}$) $\to$ partial $\rho = -0.015$ ($p = 0.905$) $\to$ **donor-clustered CR2 OLS $\beta_{\text{ORAI1}} = -0.524$ ($p = 2.12 \times 10^{-3}$)**, $\beta_{\text{CCDC71L}} = +0.569$ ($p = 3.70 \times 10^{-3}$), $\beta_{\text{MAC}} = +0.419$ ($p = 6.79 \times 10^{-3}$) | `SUPPORTED` (Macrophage Confounding & CR2 Sign Flip) |
| **CONN01CvC** | `CONN-00329` (`SRL <-> SENESCENCE`) in failing LV (`GSE57338`, $N = 313$) & aging fibroblasts (`GSE113957`, $N = 143$) | `GSE57338` LV: raw $\rho = -0.191$ $\to$ fib/T-cell/prolif-adj $\rho = -0.103$ ($p = 0.0698$, **`TOST_null = True`** at $\pm 0.20$, $p_{\text{TOST}} = 0.0395$); `GSE113957` fibroblasts: `SRL` median `0.009 FPKM` (`bot_MISS`), `ORAI1 <-> SASP` raw $\rho = -0.254$ ($p = 2.24 \times 10^{-3}$) $\to$ adj $\rho = -0.150$ ($p = 0.0732$) | `SUPPORTED` (Bounded Null + Compartment Lock) |
| **CONN01CvD** | GTEx v8 Wakefield ABF colocalization + `HYP-EC-0009` prior-sensitivity firewall (6 tissue pairs) | `ORAI1` Blood–Aorta ($n = 33, F = 44.9$): $\text{PP.H4} = [0.546, 0.923, 0.992], \Delta = 0.446$ (`DOWNGRADED_PRIOR_SENSITIVE`); `ORAI1` Blood–Muscle ($n = 113, F = 79.9$): $\text{PP.H4} = [0.409, 0.874, 0.986], \Delta = 0.576$ (`DOWNGRADED_PRIOR_SENSITIVE`); **`SRL` LV–Atrial ($n = 14, F = 41.8$): $\text{PP.H4} = [0.943, 0.994, 0.999], \Delta = 0.056$ (`PASS_ROBUST_COLOC`)**; `CCDC71L`, `CDKN1A`, `GDF15` = `bot_MISS[NO_SHARED_EQTL]` | `SUPPORTED` (Firewall Active) |
| **CONN01CvE** | 54-tissue GTEx v8 orthogonal decomposition & Gavish-Donoho SVHT (`54 x 36`) | Optimal rank $k = 9$ (SVHT threshold `6.34`, top 3 SVs = `66.1%` variance); `SASP <-> OXPHOS` $\rho = +0.024$ ($p = 0.865$, orthogonal); `ORAI1 <-> SASP` cross-tissue $\rho = +0.467 \to +0.503$ ($p = 1.06 \times 10^{-4}$), proving Simpson's reversal vs intra-endothelial and carotid CR2 | `SUPPORTED` |
| **CONN01CvF** | `cgr-v2` senolytic & SOCE backfire screen (12 cohort × target pairs) | Carotid atheroma: `ORAI1 <-> ATP2A2` $\rho = -0.551$ ($p = 2.38 \times 10^{-6}$), `ORAI1 <-> NAMPT` $\rho = +0.343$ ($p = 5.49 \times 10^{-3}$), `PIK3CA <-> ATP2A2` $\rho = +0.440$; Failing LV: `SRC <-> OXPHOS` $\rho = -0.327$ ($p = 3.24 \times 10^{-9}$), `BCL2L1 <-> NAMPT` $\rho = +0.494$ ($p = 1.22 \times 10^{-20}$) | `SUPPORTED` |
| **CONN01CvG** | ChEMBL v34 potency, ClinicalTrials.gov v2 & live OpenFDA FAERS True-PS audit | ChEMBL hits ($\ge 6.0$): `ORAI1` 20 (max 8.92), `BCL2L1` 1,506 (11.0), `SRC` 3,938 (10.8), `PIK3CA` 7,190 (10.8); FAERS True-PS: `DASATINIB` 88% (26.1% card/pleural, 12.5% heme), `NAVITOCLAX` 92% (28.3% heme/thrombo), `QUERCETIN` 1% (**103.3x bystander inflation**), `FISETIN` 0/8 (100% bystander), `ZEGOCRACTIN` 0 (`bot_MISS`) | `SUPPORTED` |
| **CONN01CvH** | Master synthesis, ENTER-KIS 2.0 GraphML KG, 12 dual-format figures & SHA256 manifest | `11` nodes / `10` empirical edges in `CONN01C_Senescence_SOCE_KG.graphml`; `8` machine-readable claims in `CONN01C_claims.jsonl`; `12` dual-format 300-DPI figures (`24` PNG/SVG); `40` SHA256-verified files; `6/6` dual-mode `pytest` PASS | `PASS_COMPLETE` |

---

## Live OpenFDA FAERS Element-Wise True-PS Audit (`CONN01CvG`)

| Drug | Target | CT.gov v2 Trials | FAERS Any-Role | Sampled ($n$) | Element-Wise True-PS | Bystander Inflation | Cardiac / Pleural / PAH (in True-PS) | Thrombocytopenia / Heme (in True-PS) | Governance Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **ZEGOCRACTIN** | `ORAI1` | 7 | 0 | 0 | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS` | `bot_MISS[FAERS_PREMARKET_OR_ZERO_REPORTS]` |
| **DASATINIB** | `SRC/ABL` | 413 | 9,666 | 100 | 88 (88.0%, est. 8,487) | 1.139x | **26.14%** | 12.50% | `OK_LIVE_TRUE_PS` |
| **NAVITOCLAX** | `BCL2L1` | 45 | 180 | 100 | 92 (92.0%, est. 166) | 1.084x | 9.78% | **28.26%** | `OK_LIVE_TRUE_PS` |
| **QUERCETIN** | `PIK3CA` | 137 | 1,550 | 100 | 1 (1.0%, est. 15) | **103.333x** | 0.00% | 0.00% | `OK_LIVE_TRUE_PS` |
| **FISETIN** | `PIK3CA` | 39 | 9 | 8 | 0 (0.0%, est. 0) | `bot_MISS` | `bot_MISS` | `bot_MISS` | `OK_LIVE_ZERO_TRUE_PS_BYSTANDER_ONLY` |

---

## Mechanistic & Translational Takeaways

1. **Why Bulk Correlations Mislead on `ORAI1 <-> SENESCENCE`:** `ORAI1` is highly expressed in infiltrating myeloid/lymphoid cells and in quiescent/vascular compartments. In unadjusted carotid atheroma (`GSE43292`) and cross-tissue GTEx averages, immune infiltration creates a spurious positive `ORAI1 <-> SASP` correlation ($\rho = +0.345$ to $+0.503$). Once vascular cell identity (`HAEC`/`HUVEC` endothelium) or macrophage + VSMC composition (CR2 OLS) is controlled, **intrinsic vascular `ORAI1` tracks inversely with SASP** ($\rho = -0.864$ in endothelium; $\beta = -0.524$ in carotid CR2), suggesting that loss of endothelial/VSMC SOCE homeostasis accompanies senescent secretome activation rather than `ORAI1` driving SASP directly.
2. **Translational Safety Window:** Systemic `SRC/ABL` (`DASATINIB`) and `BCL2L1` (`NAVITOCLAX`) senolytics exhibit unavoidable cardiopulmonary (26.1%) and platelet/hematologic (28.3%) True-PS liabilities in FAERS, whereas polyphenol supplements (`QUERCETIN`, `FISETIN`) suffer from >100x FAERS bystander distortion. Selective `ORAI1` modulation (`ZEGOCRACTIN`) currently lacks post-marketing FAERS data (`bot_MISS`) and requires careful monitoring of vascular `ATP2A2` (SERCA2) coupling ($\rho = -0.551$ in carotid atheroma) and prior-sensitive blood-to-artery eQTL proxy assumptions (`HYP-EC-0009` downgrade).

---

## Artifacts Included in `CONN01C_R1_Results.zip`

- `studies/CONN01Cv0.json` through `studies/CONN01CvH.json` (9 RFC-8259 strict JSON ledgers)
- `tables/` (`CONN01CvA_GSE130727_triggers.csv`, `CONN01CvD_GTEx_coloc_firewall.csv`, `CONN01CvE_GTEx54_modules.csv`, `CONN01CvF_backfire_screen.csv`, `CONN01CvG_FAERS_TruePS_safety.csv`)
- `figures/` (`Fig01`–`Fig12` in dual 300-DPI `.png` + `.svg`, 24 files)
- `CONN01C_Senescence_SOCE_KG.graphml` & `CONN01C_claims.jsonl`
- `SHA256_MANIFEST_CONN01C.json` (`ENTER-SHA256-MANIFEST/2.0`)
- `scripts/` (`stage1_v0_vA_vB_vC.py`, `stage2_vD_vE_vF_vG.py`, `stage3_vH_figs_manifest.py`, `test_suite_conn01c.py`)
- `Programme_CONN01C_9Studies.ipynb` & `Suite_CONN01C_Master_Summary.md`
