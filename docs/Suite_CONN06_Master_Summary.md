# Programme EC-2026 — Suite CONN06 Master Summary (Revision CONN06-R1)

**Title:** Programme-Wide Proliferation Confounding (`CONN-00056`), `SENESCENCE` $\leftrightarrow$ `CCT_TRIC` Folding Boundary, `BRCA1`/`BARD1` Somatic Resilience, `107BvX` (`HDAC1`/`ABAT`) Refutation Boundary & `enter-connections v1.1` Epistemic Schema Upgrade  
**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` · `PUBLIC_DATA_ONLY = True` · `MISSING_AS_ZERO = False` · `BAR_INCREMENT = 0` · `STRICT_RFC8259_JSON = True`  
**Verification:** 9/9 Studies `SUPPORTED` · 6/6 Dual-Mode `pytest` PASS (`python3 -m pytest` & `python3 -O -m pytest`) · 12 Dual-Format 300-DPI Figures (PNG + SVG) · 43 Files Sealed in `ENTER-SHA256-MANIFEST/2.0` · 30-Node / 25-Edge GraphML Knowledge Graph

---

## Executive Summary

Suite `CONN06` executes the programme-wide de-confounding and epistemic governance closure for `cheungngo/enter-conjectures` (`enter-connections`) using `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_cell`, `enter_coloc`, `enter_validate`) across 100% live open-access public datasets (Ensembl REST, GTEx Portal API v2, MyGene v3, GEO `GSE121212`, `GSE98774`, `GSE227766`, `GSE68719`, `GSE49036`, `GSE157988`, `GSE53987`, `GSE35069`, and the live `enter-connections` JSONL knowledge corpus).

1. **Mitotic vs. Post-Mitotic Proliferation Boundary (`CONN06vA` — `CONN-00056`):** Across 5 live GEO cohorts ($N = 298$ analyzed samples), proliferation PC adjustment attenuates bulk module effect sizes by a median of **91.35%** in mitotic epithelial and fibroblast cohorts (`GSE121212` Skin AD/Pso, `GSE98774` Skin AK/Normal, `GSE227766` Fibroblast Senescence) versus **-2.05%** in post-mitotic Parkinson's disease brain cohorts (`GSE68719` BA9 cortex, `GSE49036` SNpc), where proliferation shifts are null ($p = 0.270$ and $p = 0.487$).
2. **`SENESCENCE` $\leftrightarrow$ `CCT_TRIC` Compartment Split (`CONN06vB` — `CONN-00277`, `TENS-0021`/`0028`):** Proliferation–`CCT_TRIC` coupling is high in mitotic tissues (`GSE98774` $\rho = +0.838$, `GSE227766` $\rho = +0.791$, `GSE121212` $\rho = +0.659$) but collapses in post-mitotic PD brain (`GSE68719` $\rho = +0.100$, `GSE49036` $\rho = +0.155$), where cell-cycle-arrest (`CDKN1A`/`CDKN2A`/`TP53`) vs. `CCT_TRIC` coupling stays strongly negative and unchanged after proliferation adjustment ($\rho = -0.365 \to -0.373$ in BA9; $\rho = -0.549 \to -0.571$ in SNpc).
3. **`QUIESCENCE` Non-Replication Confirmed (`CONN06vC` — `TENS-0027`):** Once mitotic genes are strictly excluded (`0.0%` overlap), harmonized `QUIESCENCE` scoring (`CDKN1B`, `FOXO3`, `BTG2`, `RB1`, `RBL2`, `GAS1`, `KLF4`, `NR4A1`) fails to replicate across `GSE227766` fibroblasts (`Q` vs. `C` $p = 0.2668$; after top-3 driver removal $p = 0.1602$), `GSE157988` human skeletal muscle NMN RCT ($d = +0.089, p = 0.671$), and `GSE157988` insulin clamp ($d = -0.218, p = 0.298$).
4. **`BRCA1`–`BARD1` Mitotic Spillover vs. Post-Mitotic Co-Expression (`CONN06vD` — `CONN-00238`, `TENS-0007`/`0008`):** Across GTEx v8 (54 tissues), `BRCA1` (2.48×) and `BARD1` (5.73×) are enriched in mitotic tissues and strongly track proliferation ($\rho = +0.5667$ and $+0.7064$). Yet `BRCA1`–`BARD1` co-expression persists after proliferation control ($\rho = +0.8218 \to +0.7343, p = 7.71 \times 10^{-7}$) and inside strictly post-mitotic tissues ($\rho = +0.7393, p = 0.00164$), backed by active `BARD1` cis-eQTLs in Brain BA9 (`115` eQTLs, $p_{\min} = 7.53 \times 10^{-15}$) and Heart LV (`250` eQTLs, $p_{\min} = 4.46 \times 10^{-27}$).
5. **`107BvX` Compartment Inversion (`CONN06vE` — `TENS-0013` `HDAC1` & `TENS-0005` `ABAT`):** `HDAC1` is **3.63× Whole-Blood enriched** (`51.316` vs. `14.140` TPM in BA9, `0` BA9 cis-eQTLs) and directly exposed to leukocyte lineage confounding (`GSE35069` Reinius 450K DNAm across `485,577` CpGs: median cell-type $\eta^2 = 0.3755$, with **37.8%** of blood CpGs $\eta^2 \ge 0.50$). Conversely, `ABAT` is **29.38× Brain BA9 enriched** (`98.798` vs. `3.363` TPM in Whole Blood, with `2` BA9 cis-eQTLs $p_{\min} = 2.80 \times 10^{-6}$). Across `GSE53987` ($N = 205$, PFC/HIP/STR in SCZ/BD/MDD), `3/18` contrasts pass leukocyte-adjusted $p < 0.05$.
6. **`bot_MISS` Bottleneck & `ENTER-KIS 1.1` Upgrade (`CONN06vF`–`vH`):** Auditing all `543` missingness records (`1,054` `bot_MISS` tokens) confirms `0` `zero_imputed` violations (`MISSING_AS_ZERO = False`) and `5/6` live public v2 endpoints reachable. Under `ENTER-KIS 1.1` predicate decomposition, all `2,483` claims are typed across 8 predicates and `3/3` v1.0 `DIRECT_CONTRADICTION` flags separate cleanly as orthogonal sub-claims (`0` remaining false positives, KIS-1.1 benchmark `PASS`), while `112` connections with `UNKNOWN` suite tags are flagged for metadata normalization.

---

## Study-by-Study Empirical Matrix

| Study ID | Core Target / Anchor | Live Public Datasets | Headline Verified Result | Verdict |
| ----- | ----- | ----- | ----- | ----- |
| **CONN06v0** | Registry & Corpus Audit (`CONN-00056`) | Ensembl REST, GTEx v2 (54 tissues), `enter-connections` JSONL | `69/69` Ensembl & GTEx mapped; `0.0%` proliferation overlap across 8 target modules; `76.4%` (`113/148`) initial contradictions are `CONFOUNDER_ATTENUATION` | `SUPPORTED` |
| **CONN06vA** | Cross-Tissue Proliferation Meta-Audit | `GSE121212` ($n=140$), `GSE98774` ($n=54$), `GSE227766` ($n=8$), `GSE68719` ($n=73$), `GSE49036` ($n=23$) | Mitotic median attenuation **91.35%** vs. post-mitotic brain **-2.05%**; `2` `PROLIFERATION_CONFOUNDED`, `7` `STRONGLY_ATTENUATED`, `8` `PROLIFERATION_INDEPENDENT` | `SUPPORTED` |
| **CONN06vB** | `SENESCENCE` $\leftrightarrow$ `CCT_TRIC` (`TENS-0021`/`0028`) | GTEx v8 (54 tissues), `GSE227766`, `GSE121212`, `GSE98774`, `GSE68719`, `GSE49036` | Prolif–CCT $\rho = +0.659$ to $+0.838$ in mitotic tissues vs. $+0.100$ (BA9) / $+0.155$ (SNpc) in PD brain; arrest–CCT persists post-mitotically (`-0.373` BA9, `-0.571` SNpc) | `SUPPORTED` |
| **CONN06vC** | `QUIESCENCE` (`TENS-0027` `FAILED_REPLICATION`) | `GSE227766` (Q vs C vs Sen), `GSE157988` (Muscle NMN RCT), GTEx v8 | Non-replication confirmed after mitotic exclusion: Fib Q vs C $p=0.2668$ (no-top3 $p=0.1602$); Muscle NMN $d=+0.089, p=0.671$; Insulin $d=-0.218, p=0.298$ | `SUPPORTED` |
| **CONN06vD** | `BRCA1`–`BARD1` (`CONN-00238`, `TENS-0007`/`0008`) | GTEx v8 54-tissue TPM & cis-eQTLs, `GSE68719` PD BA9 | Mitotic enrichment (`2.48×` `BRCA1`, `5.73×` `BARD1`), yet post-mitotic `BRCA1`–`BARD1` $\rho = +0.7393$ ($p = 0.00164$) and `BARD1` BA9 (`115`) / LV (`250`) cis-eQTLs | `SUPPORTED` |
| **CONN06vE** | `107BvX` (`TENS-0013` `HDAC1`, `TENS-0005` `ABAT`) | `GSE53987` ($N=205$), `GSE35069` (`485,577` 450K CpGs), GTEx v8 BA9 & Blood | `HDAC1` `3.63×` Blood-enriched (exposed to `37.8%` leukocyte CpGs $\eta^2 \ge 0.50$) vs. `ABAT` `29.38×` Brain BA9-enriched (`2` BA9 cis-eQTLs); `3/18` `GSE53987` leuk-adj $p<0.05$ | `SUPPORTED` |
| **CONN06vF** | `bot_MISS` Closure Benchmark (`083H`, `104D`, `109A`) | `missingness.jsonl` (`543` records, `1,054` tokens), 6 live public v2 APIs | `0` `zero_imputed` violations; `5/6` public v2 endpoints HTTP 200 (`eQTL_Catalogue_R8` HTTP error logged transparently); `083H` (`21`), `104D` (`20`), `109A` (`18`) audited | `SUPPORTED` |
| **CONN06vG** | `enter-connections v1.1` Predicate Schema Upgrade | `claims.jsonl` (`2,483`), `contradictions.jsonl` (`150`), `connections.jsonl` (`326`) | All `2,483` claims typed across 8 predicates; `3/3` v1.0 `DIRECT_CONTRADICTION` separated as orthogonal sub-claims (`0` false positives, KIS-1.1 `PASS`); `112` `UNKNOWN` suite tags flagged | `SUPPORTED` |
| **CONN06vH** | Master De-Confounding Ledger & Manifest | Upstream `CONN06v0`–`vG` | `9/9` `SUPPORTED`, `43` files sealed in `SHA256_MANIFEST_CONN06.json`, `30`-node / `25`-edge GraphML KG, `12` dual-format 300-DPI figures, `6/6` dual-mode `pytest` PASS | `SUPPORTED` |

---

## Detailed Findings by Domain

### 1. Proliferation Confounding Meta-Audit (`CONN06vA` — `CONN-00056`)

Using `enter_cell.donor_clustered_ols` (CR2) and TOST equivalence ($\pm 0.5$ SD), `CONN06vA` proves that `CONN-00056` is strictly tissue-compartment-dependent:

- **Mitotic Epithelial & Fibroblast Cohorts:**
  - `GSE121212` (Atopic Dermatitis / Psoriasis skin, $n = 140$, 48 lesional vs. 92 control): strong proliferation shift ($d = -0.792, p = 2.77 \times 10^{-7}$).
  - `GSE98774` (Actinic Keratosis vs. Normal skin, $n = 54$, 18 vs. 36): strong mitotic hyper-proliferation ($d = +1.033, p = 3.93 \times 10^{-4}$).
  - `GSE227766` (IR/Etoposide Senescent vs. Cycling fibroblasts, $n = 8$, 6 vs. 2): sharp cell-cycle exit ($d = -2.148, p = 0.0448$).
  - Across active mitotic module signals, proliferation adjustment removes a median of **91.35%** of the raw effect size.
- **Post-Mitotic Brain Cohorts:**
  - `GSE68719` (PD BA9 prefrontal cortex, $n = 73$, 29 PD vs. 44 Ctrl): proliferation shift is null ($d = -0.288, p = 0.270$).
  - `GSE49036` (PD Braak-staged SNpc, $n = 23$, 15 PD vs. 8 Ctrl): proliferation shift is null ($d = -0.304, p = 0.487$).
  - Median attenuation across post-mitotic brain signals is **-2.05%**, confirming that post-mitotic neurodegenerative signatures are structurally insulated from mitotic spillover.

### 2. `SENESCENCE` $\leftrightarrow$ `CCT_TRIC` Disentanglement (`CONN06vB` — `TENS-0021` & `TENS-0028`)

| Cohort / Stratum | $n$ | `PROLIF`–`CCT_TRIC` $\rho$ | `ARREST`–`CCT` Raw $\rho$ | `ARREST`–`CCT` Prolif-Adj $\rho$ | `SASP`–`CCT` Prolif-Adj $\rho$ |
| ----- | ---: | ---: | ---: | ---: | ---: |
| `GSE98774` Skin AK/Normal | 54 | +0.838 | +0.514 | +0.225 | +0.110 |
| `GSE227766` Fibroblast Senescence | 11 | +0.791 | -0.882 | -0.648 | +0.478 |
| `GSE121212` Skin AD/Pso | 146 | +0.659 | +0.171 | +0.133 | +0.251 |
| `GSE68719` Brain PD BA9 | 73 | +0.100 | -0.365 | **-0.373** | -0.181 |
| `GSE49036` Brain PD SNpc | 28 | +0.155 | -0.549 | **-0.571** | -0.330 |
| GTEx All 54 Tissues | 54 | +0.781 | +0.827 | +0.580 | +0.145 |
| GTEx Post-Mitotic Brain (13) | 13 | +0.962 | +0.890 | -0.568 | -0.286 |

**Resolution:** `TENS-0021` and `TENS-0028` are resolved by compartment separation (`COMPARTMENT_SPLIT_MITOTIC_PROLIFERATION_VS_POSTMITOTIC_PROTEOSTASIS`). In dividing skin and fibroblasts, `CCT/TRiC` chaperonin levels co-vary heavily with mitotic demand ($\rho = 0.659$–$0.838$). In post-mitotic PD brain, mitotic coupling disappears ($\rho = 0.100$–$0.155$), revealing a genuine, proliferation-independent inverse relationship between `CDKN1A`/`CDKN2A`/`TP53` arrest signaling and `CCT/TRiC` proteostasis ($\rho = -0.373$ in BA9, $-0.571$ in SNpc).

### 3. `QUIESCENCE` (`CONN06vC`), `BRCA1`–`BARD1` (`CONN06vD`), and `107BvX` (`CONN06vE`)

- **`TENS-0027` (`QUIESCENCE`):** Standardizing `QUIESCENCE` to 8 strictly non-mitotic genes (`CDKN1B`, `FOXO3`, `BTG2`, `RB1`, `RBL2`, `GAS1`, `KLF4`, `NR4A1`) eliminates the apparent replication discrepancy by showing null shifts across fibroblasts (`Q` vs. `C` $p = 0.2668$; top-3 drivers removed $p = 0.1602$), human skeletal muscle NMN RCT (`GSE157988`, $d = +0.089, p = 0.671$), and muscle insulin clamp ($d = -0.218, p = 0.298$).
- **`CONN-00238` / `TENS-0007`–`0008` (`BRCA1`–`BARD1`):** Bulk expression of `BRCA1` (`2.48×`) and `BARD1` (`5.73×`) is dominated by mitotic tissues, but their stoichiometric co-expression survives both genome-wide proliferation residualization ($\rho = +0.7343, p = 7.71 \times 10^{-7}$) and restriction to strictly post-mitotic brain, heart, and skeletal muscle ($\rho = +0.7393, p = 0.00164$), with strong `BARD1` cis-eQTLs in Brain BA9 (`115` eQTLs) and Heart LV (`250` eQTLs).
- **`107BvX` (`TENS-0013` `HDAC1` & `TENS-0005` `ABAT`):** `HDAC1` (`51.316` TPM Whole Blood vs. `14.140` TPM BA9; `3.63×` blood-enriched) sits directly inside the peripheral leukocyte confounding zone calibrated by `GSE35069` (`37.8%` of 450K blood CpGs exhibit lineage $\eta^2 \ge 0.50$, median $\eta^2 = 0.3755$). In stark contrast, `ABAT` (`98.798` TPM BA9 vs. `3.363` TPM Whole Blood; `29.38×` brain-enriched, `2` BA9 cis-eQTLs $p_{\min} = 2.80 \times 10^{-6}$) is a CNS-intrinsic GABAergic signal.

### 4. `bot_MISS` Bottleneck Audit & `ENTER-KIS 1.1` Schema Upgrade (`CONN06vF`–`CONN06vH`)

- **Missingness Governance (`CONN06vF`):** Across `543` records (`1,054` total `bot_MISS` tokens; `083H`: 21, `104D`: 20, `109A`: 18), `zero_imputed_violations = 0` (`MISSING_AS_ZERO = False` strictly respected). Five of six live public v2 endpoints (`GTEx_Portal_v2`, `Ensembl_REST`, `MyGene_v3`, `Bryois_Zenodo_7276971`, `OpenTargets_v4_Health`) returned HTTP 200; `eQTL_Catalogue_R8` directory index returned an HTTP error during probe and is logged transparently.
- **`ENTER-KIS 1.1` Predicate Typing (`CONN06vG`):** Typing all `2,483` claims across 8 epistemic predicates (`GENERAL_ASSOCIATION`: 1,695, `PROLIFERATION_ADJUSTED_DE`: 236, `CIS_EQTL_CAUSALITY`: 180, `COMPOSITION_ADJUSTED_DE`: 140, `DRUG_TRACTABILITY`: 106, `EXPRESSION_CONCORDANCE`: 55, `CROSS_LINEAGE_REPLICATION`: 40, `SPLICE_ISOFORM_DOMINANCE`: 31) cleanly separates `3/3` v1.0 `DIRECT_CONTRADICTION` flags as orthogonal sub-claims (`0` remaining orthogonal false positives; KIS-1.1 benchmark `PASS`) and flags `112` connections carrying `UNKNOWN` suite tags for metadata normalization.
- **Note on External API Edge Cases:** Open Targets v4 GraphQL returned HTTP 400 on the nested `knownDrugs` query in `CONN06vD`/`CONN06vE` (logged transparently inside the JSONs without fallback fabrication), while the health endpoint probe in `CONN06vF` returned HTTP 200.

---

## Inventory of Packaged Artifacts

- **Study JSONs (`studies/CONN06v0.json`–`CONN06vH.json`):** 9 strict RFC-8259 JSON files (`NaN`/`Infinity`-free).
- **Empirical Tables (`tables/`):** 7 CSV tables covering GTEx 54-tissue TPM, cross-cohort proliferation attenuation, `SENESCENCE`–`CCT_TRIC` disentanglement, `QUIESCENCE` harmonization, `BRCA1`/`BARD1` cis-eQTLs, `GSE53987` CNS `HDAC1`/`ABAT` contrasts, `bot_MISS` closure, and KIS-1.1 predicate reclassification.
- **Figures (`figures/Fig01`–`Fig12`):** 12 dual-format 300-DPI publication figures (`.png` + `.svg`, 24 files).
- **Knowledge Graph & Claims:** `CONN06_knowledge_graph.graphml` (30 nodes, 25 edges) and `CONN06_enter_connections_claims.jsonl` (7 KIS-1.1 claims).
- **Manifest & Verification:** `SHA256_MANIFEST_CONN06.json` (`ENTER-SHA256-MANIFEST/2.0`, 43 files sealed), `pytest_normal.log` (`6/6 PASS`), `pytest_opt.log` (`6/6 PASS`), `Programme_CONN06_9Studies.ipynb`, and `Suite_CONN06_Master_Summary.md`.
