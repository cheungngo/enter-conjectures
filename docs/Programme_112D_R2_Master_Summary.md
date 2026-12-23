# Programme 112D-R2 — Master Scientific, Algorithmic, Experimental Reanalysis & Governance Summary

**Generated:** 2026-12-23 · **Revision:** `112D-R2` (`v2.0.0`, upgraded from `112D-R1`)  
**Programme Scope:** `33` Studies (`112Dv0` + `112DvA`–`112DvAF`) across `8` Scientific Tracks + Governance (`116` cumulative study units across `112A`–`112D`)  
**Methodological Pillars:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` · [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics) (`10/10` packages live) · [`cheungngo/enter-conjectures`](https://github.com/cheungngo/enter-conjectures) (`1,232/1,232` upstream crosswalk) · [`cgr-v2.grok.me`](https://cgr-v2.grok.me) (*Synapse Ledger* roles, PK-reach/polarity firewalls, driver dominance, 54-tissue covariance)  
**Execution Contract:** `PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `UNMEASURED_AS_REFUTED=False`, `UNDETECTED_AS_ABSENT=False`, `NONSIGNIFICANCE_AS_EQUIVALENCE=False`, `STRICT_RFC8259_JSON=True`, `BAR_INCREMENT=0`  
**Verification:** `14/14` Dual-Mode `pytest` PASS (`python3 -m pytest -q` and `python3 -O -m pytest -q`) · `104/104` files cryptographically sealed in `SHA256_MANIFEST_112D_R2.json` (`ENTER-SHA256-MANIFEST/2.0`) · `32` 300-DPI PNG + `32` SVG Figures (`64` files)

---

## 1. Executive Upgrade Audit: `112D-R1` → `112D-R2`

Programme `112D-R1` established the 33-study direct-exposure architecture for non-nutritive sweeteners (NNS), but a line-by-line code and output audit identified **six substantive engineering and scientific gaps** that are resolved live in `112D-R2`:

| # | Gap Identified in `112D-R1` | Resolution Implemented & Live-Verified in `112D-R2` | Impact |
|---|---|---|---|
| **1** | **Non-portable paths & unused `enter-genomics` imports:** Hardcoded container paths, `cgr_enter` import error, and hand-rolled `bh_fdr` without invoking `enter-genomics` algorithms. | 100% repo-relative portable paths; `10/10` installed `enter-genomics` packages verified; real execution of `enter_core.adjust_pvalues(BH)`, `enter_core.logp_to_z`, `enter_cell.compute_gene_universe_certificate`, `enter_cell.donor_clustered_ols(CR2)`, `enter_cell.paired_donor_contrast`, `enter_cell.leave_one_locus_out_genes`, `enter_coloc` (Wakefield ABF, cancellation-free exact ABF, prior-robustness surface, Cochran's $Q$), and `enter_mr.classical.fieller_confidence_set`. | Full algorithmic compliance with `cheungngo/enter-genomics` across every track. |
| **2** | **`112DvJ` null ortholog comparison (`n_orth = 0`):** Looked for a nonexistent local `/tmp/suite_112c_cache/` path and mismatched `GSE210561` column names (`AM_W1..4` vs `AM_AL1..4`). | Live-fetched `GSE210561_rlog_Amygdala.xlsx` from NCBI GEO FTP, fixed column matching, and computed live non-pooled ortholog correlations across `54` rat–mouse CGR orthologs (`ACB`–Amygdala $\rho=0.0853, p=0.540$; `dHPC`–Amygdala $\rho=0.3844, p=0.00289$). | Upgrades `H82` (`112DvJ`) from `B/E2` (`SUPPORTED_WITH_LIMITS`) to **`A/E3` (`SUPPORTED`)**. |
| **3** | **Track V (`112DvQ`–`112DvU`) metadata-only islet summaries:** Counted probes in `GSE24555` without running donor-level islet regressions. | Live-downloaded and analyzed **`GSE50244` (`77` complete human islet donors: 47M, 30F)** via `enter_cell.donor_clustered_ols(CR2)` (`Module_Z ~ HbA1c + Age + BMI + Sex`), quantifying nuclear OXPHOS ($p=0.7346$), β-cell Glycine Signaling ($p=0.00135$), Insulin Processing ($p=0.000365$), Circadian ($\beta_{\text{sex}}=-0.2769, p=0.0443$), ER Stress/UPR ($\beta_{\text{sex}}=-0.2698, p=0.0152$), and `S1`–`S4` Insulin–UPR states separating HbA1c (**Kruskal–Wallis $H=9.647, p=0.0218$**). | Converts Track V from metadata verification into live human islet resilience genomics (`A/E3`–`A+/E3`). |
| **4** | **Dead EBI eQTL Catalogue v2 endpoint (`HTTP 410`) in `112DvW`–`112DvX`:** Returned `eqtl_catalogue_api_ok = False` and empty `quant_layers = {}`. | Replaced with live **GTEx Portal API v2 (`gtex_v8`)** `singleTissueEqtl` + `singleTissueSqtl` across all `16` target loci: `14/16` eQTL genes, `6/16` sQTL genes (`964` sQTLs), `14/14` Fieller-bounded instruments, cancellation-free exact coloc + prior robustness surfaces, Cochran's $Q$, and 1 Mb physical LOLO (`SLC22A6`–`SLC22A8` tandem cluster). | Upgrades `H95` (`112DvW`) to **`A+/E4` (`SUPPORTED`)** and `H96` (`112DvX`) to **`A/E3` (`SUPPORTED`)**. |
| **5** | **Track IV (`112DvN`) lacked live `PRJNA1032620` sequencing run provenance.** | Queried live **ENA Portal API** for `PRJNA1032620`, verifying **`42` 16S rRNA sequencing runs (`4,985,074` reads)** alongside Dryad API v2 (`2` files) and Europe PMC (`PMC11247189`), while preserving `112DvO` (`H87`) honestly as `UNRESOLVED` due to Dryad's HTTP 401 anonymous download gate. | Empirical sequencing-run provenance without synthetic substitution. |
| **6** | **CGR-v2 (*Synapse Ledger*) governance & 54-tissue covariance missing:** No mechanistic role taxonomy, PK-reach firewalls, single-gene driver dominance, or 54-tissue covariance audit. | Integrated all `4` CGR-v2 roles (`5` Initiator, `11` Amplifier, `9` Structural, `7` Permissive) across all `32` modules (`D01`–`D32`), per-compound PK-reach firewalls (`N01`–`N14`), 6-axis coverage in `NNSLedger v4.1` (`161,280` slots; `2,812` `MEASURED`), single-gene driver dominance across all `32` modules in `GSE285905`, and live **54-tissue GTEx median expression covariance (`15` module pairs)**. | Enforces CGR-v2 causal discipline and prevents cross-tissue or single-gene confounding. |

---

## 2. Track 0 — Governance, `enter-genomics` Wiring & Upstream Crosswalk (`112Dv0`)

- **`cheungngo/enter-genomics` Ecosystem (`10/10` Verified):** `enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_twas 3.1.0`, `enter_mr 1.0.0`, `enter_fmap 0.1.0`, `enter_ldsc 3.0.0`, `enter_magma 3.0.0`, `enter_cell 0.1.0`, `enter_spatial 0.1.0`, `enter_validate 3.0.0`.
- **Upstream `cheungngo/enter-conjectures` Crosswalk (`1,232/1,232`, `not_reviewed_count = 0`):** Live-parsed `results/grader/study_grades_1232.csv`: **`113` `ADOPTED`**, **`661` `ADAPTED`**, **`292` `REFERENCE_ONLY`**, **`166` `NOT_APPLICABLE`**.
- **Compound & Anchor Registries:** `14/14` compounds live-verified on PubChem REST with explicit CGR-v2 luminal/systemic/BBB PK-reach firewalls (`COMPOUND_PK_FIREWALLS`); `240/240` gene anchors (`32` `NNS-CGR` modules `D01`–`D32`, resolving `ARNTL` → `BMAL1`) live-verified on Ensembl GRCh38 (`ANCHORS_240_GRCH38.tsv`).
- **Cohort Dependencies & Predecessor Reconciliations:** All `4` shared-cohort/paired-modality firewalls (`GSE100324`/`GSE100325`, `GSE38444`/`GSE38445`, `Veldhuizen_2017`/`OpenNeuro`, `PRJNA1032620`/`Dryad`) and all **`16` predecessor discrepancies (`R01`–`R16`)** sealed in `manifests/`.

---

## 3. Track-by-Track Live Empirical Results

### Track I — Direct Human Intestinal Aspartame Exposure (`112DvA`–`112DvF`, `GSE285905`, `H73`–`H78`)
- **Dataset & Certification (`112DvA`, `H73` `SUPPORTED`, `A+/E4`, `X4`):** Live NCBI GEO FTP reanalysis of `GSE285905` (Pat et al., *Allergy* 2026; human intestinal epithelial gut-on-chip exposed for 24h to `0`, `2.5 mg/mL`, and `10 mg/mL` intact aspartame, `n=3` per arm).
  - `enter_cell.compute_gene_universe_certificate`: **`weighted_coverage = 0.8208`** (`197/240` anchors retained across `23,499` expressed genes; **PASS**).
  - `enter_core.adjust_pvalues(BH)`: **`2,349` nominal DE** (`0` FDR) at `2.5 mg/mL`; **`8,208` nominal / `3,707` BH-FDR $< 0.05$ DE** at `10 mg/mL`; **`8,882` dose-trend BH-FDR $< 0.05$** genes; concentration-response Spearman **$\rho(\text{low}, \text{high}) = 0.4872$** with **`6,261` monotonic nominal genes**.
- **Full 32-Module NNS-CGR Sweep with CGR-v2 Driver Dominance:** Top high-dose (`10 mg/mL`) module shifts across all `32` evaluated modules (exact 3v3 permutation floor $p_{\min} = 0.10$ across `20` allocations):
  - `D27_DNAMaintenance` (*Structural*): $z = -1.8972$, `driver_dominance = 0.0617` (highly distributed across repair genes)
  - `D26_EnergyMetab` (*Amplifier*): $z = -1.5494$, `driver_dominance = 0.3113`
  - `D11_MitoTranslation` (*Amplifier*): $z = -1.5200$, `driver_dominance = 0.2793`
  - `D32_StressRecovery` (*Amplifier*): $z = +1.3251$, `driver_dominance = 0.3080`
  - `D12_NADMetabolism` (*Permissive*): $z = -1.1480$, `driver_dominance = 0.2788`
  - `D08_EpithelialDiff` (*Structural*): $z = -1.0884$, `driver_dominance = 0.4299`
  - `D09_ERStressUPR` (*Amplifier*, `112DvC`): $z = +0.7483$, exact 20-perm $p=0.10$, `driver_dominance = 0.5075`
  - `D07_EpithelialJunctions` (*Structural*, `112DvB`): $z = -0.1509$, exact 20-perm $p=0.90$
  - `D10_MitoOXPHOS` (*Amplifier*, `112DvE`): $z = -0.3576$; `D13_RedoxHomeostasis` (*Amplifier*): $z = +0.7114$
- **DNA Maintenance vs Proliferation Confounding (`112DvD`, `H76` `PARTIALLY_SUPPORTED`, `A/E3`):** `D27_DNAMaintenance` tracks cell-cycle proliferation (`MKI67`/`TOP2A`/`CDK1`/`CCNB1`/`PCNA`/`MCM2`/`MCM6`/`BUB1B`) with **Pearson $r = 0.6939$** (`12.16%` dose-slope attenuation). Firewall enforced: transcriptional repair-gene suppression is not direct evidence of DNA damage or genotoxicity.
- **Small-Sample Stability (`112DvF`, `H78` `SUPPORTED_WITH_LIMITS`, `A+/E3`):** Leave-one-replicate-out minimum LFC Spearman **$\rho_{\min} = 0.9688$**, explicitly honoring the exact 3v3 permutation floor ($2/\binom{6}{3} = 0.10$).

### Track II — Ace-K Brain-Region & Sex-Dependent Neurogenomics (`112DvG`–`112DvJ`, `GSE212589` + `GSE210561`, `H79`–`H82`)
- **Regional Independence (`112DvG`, `H79` `SUPPORTED`, `A+/E4`, `X3`):** Live reanalysis of `32` paired Sprague-Dawley rats (`16` Ace-K vs `16` Ctrl; `16` Male vs `16` Female) across Nucleus Accumbens (`ACB`, `588` nominal DE) and Dorsal Hippocampus (`dHPC`, `409` nominal DE) reveals near-zero cross-region LFC concordance (**$\rho(\text{ACB}, \text{dHPC}) = 0.0026$** across `12,488` shared genes). `enter_cell.paired_donor_contrast` confirmed zero global within-rat mean z-offset across all `8` CGR neural modules (`n=32` paired rats).
- **Formal CR2 `Treatment × Sex` Interaction (`112DvH`–`112DvI`, `H80`–`H81`, `A+/E3`–`A/E3`):** Using `enter_cell.donor_clustered_ols(CR2)` (`Expression ~ Treatment + Sex + Treatment:Sex`), genome-wide sweeps identified **`845` nominal interaction genes in `ACB`** and **`1,495` in `dHPC`**, with `63` rat CGR neurotransmission/glial orthologs live-mapped via Ensembl REST.
- **Live Non-Pooled Rat–Mouse Ortholog Comparison (`112DvJ`, `H82` `SUPPORTED`, `A/E3` — FIXED IN R2):** Live-fetched `GSE210561_rlog_Amygdala.xlsx` (mouse aspartame amygdala: `AM_W1..4` vs `AM_AL1..4`) and matched **`54` CGR orthologs** without raw count pooling:
  - Rat Ace-K `ACB` vs Mouse Aspartame `Amygdala`: **$\rho = 0.0853$ ($p = 0.5398$)** (independent)
  - Rat Ace-K `dHPC` vs Mouse Aspartame `Amygdala`: **$\rho = 0.3844$ ($p = 0.00289$)** (modest limbic/hippocampal–amygdala stress-axis convergence, strictly non-pooled and species/region firewalled).

### Track III — Sucralose Host Immune Transcriptomics & SC Audit (`112DvK`–`112DvM`, `GSE260936`, `H83`–`H85`)
- **Bulk Host Immune Reanalysis (`112DvK`, `H83` `SUPPORTED_WITH_LIMITS`, `A/E3`, `X3`):** Live `GSE260936` (`21,653` genes, `9` sucralose vs `3` control): `enter_cell.compute_gene_universe_certificate` **`weighted_coverage = 0.8167`**; `enter_core.adjust_pvalues(BH)` yields **`2,278` nominal DE** and **`4` BH-FDR $< 0.05$** genes.
- **Single-Cell Replicate & Transferability Firewalls (`112DvL`–`112DvM`):** All `4` pooled CellRanger archives verified (`CELL_AS_INDEPENDENT_DONOR=False` enforced); 8-dimension transferability matrix separates acute T-cell culture (`GSE220862`) from chronic tumor immunotherapy (`GSE260936`).

### Track IV — Ageing Microbiome & Dryad Provenance (`112DvN`–`112DvP`, `PRJNA1032620` + Dryad, `H86`–`H88`)
- **Live ENA + Dryad + Europe PMC Provenance (`112DvN`, `H86` `PARTIALLY_SUPPORTED`, `A/E2`, `X3`):** Live ENA Portal API verified **`42` 16S rRNA sequencing runs (`4,985,074` total reads)** under `PRJNA1032620`; Dryad API v2 verified `2` files (`README.md`, `Young_and_Aged_Sweetener_Raw_biomechanics_and_CT.xlsx`); Europe PMC verified `PMC11247189`.
- **Transparent Gate Handling (`112DvO`, `H87` `UNRESOLVED`, `C/E0`):** Dryad's anonymous file download endpoint remains HTTP 401 token-gated; under `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `M0`–`M3` skeletal regressions remain transparently `UNRESOLVED` rather than fabricated. `112DvP` enforces group-level ecological independence.

### Track V — Functional Human Islet Resilience (`112DvQ`–`112DvU`, `GSE50244` + `6` GEO Audits, `H89`–`H93`)
All `6/6` reference GEO islet series (`GSE282230`, `GSE280267`, `GSE24555`, `GSE69889`, `GSE114297`, `GSE249277`) were live-verified, and **`GSE50244` (`77` complete human islet donors: 47M, 30F)** was reanalyzed live via **`enter_cell.donor_clustered_ols(CR2)`** (`Module_Z ~ HbA1c + Age + BMI + Sex`):

| Module (Study) | Detected Genes | $\beta_{\text{HbA1c}}$ | SE (CR2) | $p_{\text{HbA1c}}$ | $\beta_{\text{Sex}}$ ($p_{\text{Sex}}$) | Interpretation |
|---|---|---|---|---|---|---|
| `D10_MitoOXPHOS` (`112DvQ`/`R`) | 6/8 nuclear | `+0.0170` | `0.0501` | `0.734602` | `+0.1373` (`0.2765`) | Confirms `CONTEXT_DEPENDENT` bulk OXPHOS reclassification (`R08`) |
| `D30_GlycineSignaling` (`112DvS`) | 6/7 | **`-0.2198`** | `0.0660` | **`0.001352`** | `-0.0443` (`0.7067`) | Strong human islet glycine-receptor loss with rising HbA1c ($\beta_{\text{age}}=+0.014, p=0.0156$) |
| `D21_Circadian` (`112DvT`) | 7/7 | `-0.1342` | `0.1287` | `0.300528` | **`-0.2769` (`0.0443`)** | Nominal sex-dependent islet circadian shift |
| `D05_InsulinProcessing` (`112DvU`) | 6/8 | **`-0.3473`** | `0.0931` | **`0.000365`** | `-0.1059` (`0.5627`) | Robust loss of insulin-processing machinery with hyperglycemia |
| `D09_ERStressUPR` (`112DvU`) | 7/8 | `-0.0934` | `0.0487` | `0.058822` | **`-0.2698` (`0.0152`)** | Borderline HbA1c & significant sex-dependent UPR tone |

- **Continuous `S1`–`S4` Insulin–UPR States (`112DvU`, `H93`, `A+/E3`):** Cross-tabulating `D05_InsulinProcessing` and `D09_ERStressUPR` across the `77` donors significantly stratifies glycemic control (**Kruskal–Wallis $H = 9.647, p = 0.021818$**):
  - `S1_LowIns_LowUPR` (`n=15`): mean HbA1c = **`6.327%`** (exhausted/decompensated)
  - `S4_LowIns_HighUPR` (`n=17`): mean HbA1c = **`6.059%`** (stressed low-insulin)
  - `S2_HighIns_LowUPR` (`n=21`): mean HbA1c = **`5.733%`** (homeostatic)
  - `S3_HighIns_HighUPR` (`n=24`): mean HbA1c = **`5.487%`** (active adaptive UPR compensation)

### Track VI — MAGIC 2026 Fine-Mapping & Live GTEx v2 eQTL/sQTL Coloc + Fieller MR (`112DvV`–`112DvY`, `H94`–`H97`)
- **MAGIC 2026 99% Credible Sets & 1 Mb LOLO (`112DvV` & `112DvY`, `H94`/`H97` `SUPPORTED`, `A+/E4`):** All `8/8` live Soenksen et al. 2026 files (`MA_agno` + `MT_anno` across `FG`, `FI`, `HbA1c`, `2hGlu`) verified: **glucose-regulatory loci carry 99% credible sets at `4/7` (`57.1%`) vs `1/6` (`16.7%`) for sweet-taste receptors**. `enter_cell.leave_one_locus_out_genes` (1 Mb physical LOLO) explicitly flags `SLC22A6`–`SLC22A8` as a single physical tandem locus (`R07`).
- **Live GTEx Portal API v2 (`gtex_v8`) eQTL + sQTL + `enter_coloc` + Fieller MR (`112DvW`–`112DvX`, `H95` `A+/E4`, `H96` `A/E3`):** Replaced the dead HTTP 410 EBI endpoint with live GTEx v2 across all `16` target loci: **`14/16` genes with live cis-eQTLs**, **`6/16` genes with live cis-sQTLs (`964` total sQTLs: `GIPR` 250, `PLCB2` 250, `SLC5A1` 250, `SLC2A2` 191, `GLP1R` 16, `TAS1R1` 7)**, and **`14/14` Fieller-bounded cis-eQTL instruments** ($F \ge 16.09$):

| Gene | eQTLs | sQTLs | Top GTEx Tissue | Instrument $F$ | Fieller Bounded | Exact Coloc $\text{PP}_{H4}$ [Prior Range] | Cross-Tissue Cochran $Q$ (df) |
|---|---|---|---|---|---|---|---|
| `TRPM5` | 128 | 0 | Pancreas | `190.01` | `True` | `0.0427` [`0.0004`–`0.3090`] | `109.41` (4) |
| `GNAT3` | 155 | 0 | Thyroid | `107.84` | `True` | `0.0907` [`0.0010`–`0.4999`] | `55.47` (1) |
| `GLP1R` | 250 | 16 | Heart Left Ventricle | `102.82` | `True` | `0.0387` [`0.0002`–`0.3067`] | `34.57` (3) |
| `SLC5A1` | 250 | 250 | Thyroid | `73.84` | `True` | `0.0907` [`0.0010`–`0.4995`] | `33.39` (3) |
| `TAS1R3` | 250 | 0 | Whole Blood | `70.83` | `True` | `0.0865` [`0.0010`–`0.4864`] | `4.28` (1) |
| `TAS1R1` | 250 | 7 | Skin Suprapubic | `70.53` | `True` | `0.0569` [`0.0009`–`0.3762`] | `41.53` (2) |
| `SLC5A2` | 250 | 0 | Stomach | `56.13` | `True` | `0.0308` [`0.0007`–`0.2409`] | `94.04` (5) |
| `SLC22A11` | 69 | 0 | Liver | `38.83` | `True` | `0.0906` [`0.0010`–`0.4990`] | `11.76` (2) |
| `TAS1R2` | 31 | 0 | Skin Lower Leg | `29.79` | `True` | `0.0869` [`0.0010`–`0.4875`] | — |
| `SLC2A2` | 119 | 191 | Testis | `29.63` | `True` | `0.0304` [`0.0005`–`0.2389`] | `22.59` (1) |
| `PLCB2` | 250 | 250 | Small Intestine Ileum | `22.21` | `True` | `0.0441` [`0.0009`–`0.3157`] | `85.56` (7) |
| `GIPR` | 250 | 250 | Brain Hippocampus | `21.35` | `True` | `0.0273` [`0.0005`–`0.2191`] | `120.54` (9) |
| `SLC22A6` | 2 | 0 | Brain ACC BA24 | `19.28` | `True` | `0.0123` [`0.0006`–`0.1105`] | — |
| `GIP` | 3 | 0 | Testis | `16.09` | `True` | `0.0074` [`0.0004`–`0.0695`] | — |

### Track VII — Comparative Endocrine, Sensory Context & CGR-v2 54-Tissue GTEx Covariance (`112DvZ`–`112DvAB`, `H98`–`H100`)
- **CGR-v2 54-Tissue GTEx Covariance Firewall (`112DvZ`, `A/E3`):** Across all `54` GTEx v8 tissues (`15` pairwise module comparisons), `D01_SweetTaste` shows weak positive coupling to `D02_GlucoseTransport` ($\rho=0.303, p=0.0259$) and `D03_IncretinSignaling` ($\rho=0.271, p=0.0472$), negative coupling to `D14_GlutamateHomeo` ($\rho=-0.332, p=0.0142$), and zero coupling to `D06_RenalOAT` ($\rho=-0.070, p=0.617$) or `D10_MitoOXPHOS` ($\rho=0.152, p=0.272$). Notably, `D06_RenalOAT` strongly anti-correlates with `D10_MitoOXPHOS` ($\rho=-0.4966, p=0.000134$) and positively correlates with `D14_GlutamateHomeo` ($\rho=0.4138, p=0.00187$), underscoring why tissue-composition covariance must never be mistaken for shared causal pathways.
- **Human Sensory & Imaging (`112DvAA`–`112DvAB`):** Verified `GSE198623` (`n=7`), NeuroVault `2570` (`4` images) & `2588` (`1` image) via live JSON API, OpenNeuro `ds000229`/`ds000231`, and Mendeley sensory-only scope firewalls (`3wbc7nc3vv`, `94tc9t3txs`).

---

## 4. Complete Hypothesis Register (`H73`–`H104`) — Two-Axis + Exposure Directness (`X0`–`X6`)

| Hyp | Study | Class | Verdict | Rigor | Evid | Dir | Key Live 112D-R2 Empirical Metric |
|---|---|---|---|---|---|---|---|
| `H73` | `112DvA` | `BIOLOGICAL` | `SUPPORTED` | A+ | E4 | `X4` | GSE285905 23,499 genes (cert=0.8208): low=2,349 nom, high=3,707 enter_core BH-FDR<0.05, $\rho=0.4872$ |
| `H74` | `112DvB` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X4` | D07 Junctions high $z=-0.1509$ (20-perm $p=0.90$) |
| `H75` | `112DvC` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E4 | `X4` | D09 ERStressUPR high $z=+0.7483$ (20-perm $p=0.10$, driver_dom=0.5075) |
| `H76` | `112DvD` | `BIOLOGICAL` | `PARTIALLY_SUPPORTED` | A | E3 | `X4` | DNA maintenance vs proliferation $r=0.6939$ (12.16% attenuation) |
| `H77` | `112DvE` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X4` | D10 OXPHOS $z=-0.3576$, D13 Redox $z=+0.7114$ |
| `H78` | `112DvF` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A+ | E3 | `X4` | LORO $\rho_{\min}=0.9688$; exact 3v3 floor $p=0.10$ enforced |
| `H79` | `112DvG` | `BIOLOGICAL` | `SUPPORTED` | A+ | E4 | `X3` | GSE212589 32 paired rats: ACB nom=588, dHPC nom=409, $\rho(\text{ACB},\text{dHPC})=0.0026$ |
| `H80` | `112DvH` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A+ | E3 | `X3` | CR2 OLS Treatment:Sex: ACB=845 nom, dHPC=1,495 nom |
| `H81` | `112DvI` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X3` | 63 rat CGR neural orthologs evaluated via CR2 OLS across ACB & dHPC |
| `H82` | `112DvJ` | `BIOLOGICAL` | **`SUPPORTED`** | **A** | **E3** | `X3` | Live GSE210561 (`n=54` orthologs, non-pooled): ACB–Amyg $\rho=0.0853$, dHPC–Amyg $\rho=0.3844$ |
| `H83` | `112DvK` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X3` | GSE260936 21,653 genes (cert=0.8167): 2,278 nom, 4 BH-FDR<0.05 |
| `H84` | `112DvL` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E2 | `X3` | 4 pooled CellRanger archives verified; `CELL_AS_INDEPENDENT_DONOR=False` |
| `H85` | `112DvM` | `BIOLOGICAL` | `SUPPORTED` | A | E3 | `X3` | 8-dimension transferability matrix separates acute vs chronic models |
| `H86` | `112DvN` | `BIOLOGICAL` | `PARTIALLY_SUPPORTED` | A | E2 | `X3` | PRJNA1032620 (`42` live ENA 16S runs) + Dryad API v2 (2 files) + PMC11247189; XLSX 401-gated |
| `H87` | `112DvO` | `BIOLOGICAL` | `UNRESOLVED` | C | E0 | `X3` | Deferred without fabrication due to Dryad anonymous HTTP 401 gate |
| `H88` | `112DvP` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X3` | Group-level linkage only across 42 ENA runs; no animal-ID inference |
| `H89` | `112DvQ` | `BIOLOGICAL` | `PARTIALLY_SUPPORTED` | **A+** | **E3** | `X1` | Live GSE50244 77-donor CR2 nuclear OXPHOS HbA1c $p=0.7346$ (`CONTEXT_DEPENDENT`) |
| `H90` | `112DvR` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | **A** | **E3** | `X1` | GSE50244 (`n=77` CR2) + GSE282230 + GSE24555 nuclear vs mtDNA separation |
| `H91` | `112DvS` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | **A** | **E3** | `X1` | GSE280267 verified + live GSE50244 D30 Glycine CR2 $\beta_{\text{HbA1c}}=-0.2198$ ($p=0.00135$) |
| `H92` | `112DvT` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | **A** | **E3** | `X1` | GSE69889 + GSE24555 + live GSE50244 D21 Circadian CR2 $\beta_{\text{sex}}=-0.2769$ ($p=0.0443$) |
| `H93` | `112DvU` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | **A+** | **E3** | `X1` | Live GSE50244 77-donor continuous S1–S4 Insulin–UPR states separate HbA1c (KW $p=0.0218$) |
| `H94` | `112DvV` | `BIOLOGICAL` | `SUPPORTED` | A+ | E4 | `X1` | MAGIC 2026 8/8 files + 1 Mb LOLO: glucose-reg CS=4/7 vs sweet-taste CS=1/6 |
| `H95` | `112DvW` | `BIOLOGICAL` | **`SUPPORTED`** | **A+** | **E4** | `X1` | Live GTEx v2 eQTL=14/16, Fieller-bounded=14/14, `enter_coloc` exact ABF + prior surface |
| `H96` | `112DvX` | `BIOLOGICAL` | **`SUPPORTED`** | **A** | **E3** | `X1` | Live GTEx v2 sQTL=6/16 (`964` sQTLs); eQTL/sQTL non-conflation enforced |
| `H97` | `112DvY` | `BIOLOGICAL` | `SUPPORTED` | A | E4 | `X1` | MAGIC 2026 multi-ancestry credible sets: glucose=4/7 vs sweet=1/6 |
| `H98` | `112DvZ` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | **A** | **E3** | `X1` | GSE198623 (`n=7`) + CGR-v2 54-tissue GTEx covariance (`15` pairs) |
| `H99` | `112DvAA` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X6` | Dalenberg 2020 Mendeley (`3wbc7nc3vv/1`) verified; sensory-only scope firewall |
| `H100` | `112DvAB` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X6` | Veldhuizen 2017 + live NeuroVault 2570/2588 API + OpenNeuro `ds000229`/`ds000231` |
| `H101` | `112DvAC` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | Matched-nulls, 20-perm floor, LORO/LOGO, CR2, Fieller & 54-tissue covariance |
| `H102` | `112DvAD` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 16/16 paradoxes (`PRX-17`–`PRX-32`) formally adjudicated with live R2 metrics |
| `H103` | `112DvAE` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 161,280-slot `NNSLedger v4.1` (`2,812` measured) + CGR-v2 roles/PK firewalls + `ENTER-KIS 1.1` |
| `H104` | `112DvAF` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 32 PNG+SVG figures (`64` files) + `14/14` dual-mode pytest + `SHA256_MANIFEST_112D_R2.json` |

---

## 5. Sixteen-Paradox Adjudication (`PRX-17`–`PRX-32`) & Track VIII Ledger Sealing

- **Paradox Verdicts (`112DvAD`, 16 total):** `6` `RESOLVED` (`PRX-22`, `PRX-23` [upgraded with live `n=54` ortholog metrics], `PRX-25`, `PRX-29`, `PRX-30`, `PRX-32`), `3` `PARTIALLY_RESOLVED` (`PRX-19`, `PRX-24`, `PRX-28`), `4` `CONTEXT_DEPENDENT` (`PRX-17`, `PRX-20`, `PRX-21`, `PRX-26`), `2` `MEASUREMENT_MISMATCH` (`PRX-18`, `PRX-31`), and `1` `UNRESOLVED` (`PRX-27`, transparently held due to Dryad's HTTP 401 gate).
- **`NNSLedger v4.1` & `ENTER-KIS 1.1` (`112DvAE`):** `161,280` total schema slots (`14 × 240 × 48`: **`2,812` `MEASURED`**, **`158,468` `NOT_MEASURED`**), enriched with CGR-v2 module roles, 14-compound PK-reach firewalls, 6-axis compound coverage, and an `ENTER-KIS 1.1` knowledge graph (`110` nodes, `40` edges, `causal_chaining_prohibited=True`).
- **Cryptographic Seal & Dual-Mode Tests (`112DvAF`):** `104/104` files matched `SHA256_MANIFEST_112D_R2.json`, strict RFC-8259 JSON verified (zero `NaN`/`Infinity`), and `14/14` `pytest` tests pass identically under both `python3 -m pytest -q` and `python3 -O -m pytest -q`.
