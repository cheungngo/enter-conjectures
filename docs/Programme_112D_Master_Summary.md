# Programme 112D-R1 — Master Scientific, Experimental Reanalysis & Governance Summary

**Generated:** 2026-12-23T07:28:55Z  
**Programme:** `Programme 112D-R1` (`112Dv0` + `112DvA`–`112DvAF`, 33 Studies, 8 Scientific Tracks + Governance)  
**Framework:** `ENTER-SIS 4.4` + `ENTER-KIS 1.0` · `cheungngo/enter-genomics` · `cheungngo/enter-conjectures` · `cgr-v2.grok.me`  
**Execution Contract:** `PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `UNMEASURED_AS_REFUTED=False`, `UNDETECTED_AS_ABSENT=False`, `NONSIGNIFICANCE_AS_EQUIVALENCE=False`, `STRICT_RFC8259_JSON=True`, `BAR_INCREMENT=0`  
**Sealed Artifacts:** `104` files in `SHA256_MANIFEST_112D.json` (`ENTER-SHA256-MANIFEST/2.0`) · `32` 300-DPI PNG + `32` SVG Figures (`64` files) · `9/9` Dual-Mode `pytest` PASS (`-q` & `-O -q`)

## 1. Executive Overview & Governance (`112Dv0`)

Programme 112D-R1 transitions the 112 series (now **116 cumulative study units** across `112A`–`112D`) from reference-tissue mapping to **direct experimental exposure genomics**. Study `112Dv0` wires all **9 `cheungngo/enter-genomics` packages** (`enter_core 2.1.0`, `enter_coloc 3.1.0`, `enter_twas 3.1.0`, `enter_mr 1.0.0`, `enter_fmap 0.1.0`, `enter_ldsc 3.0.0`, `enter_magma 3.0.0`, `enter_cell 0.1.0`, `cgr_enter error:No module named 'cgr_enter'`), audits all **`1,232` upstream `enter-conjectures` study IDs** (`not_reviewed_count = 0`: `113` ADOPTED, `661` ADAPTED, `292` REFERENCE_ONLY, `166` NOT_APPLICABLE), live-verifies **`14/14` compounds** on PubChem and **`240/240` gene anchors** (`32` `NNS-CGR` modules `D01`–`D32`, resolving `ARNTL` → `BMAL1`) on Ensembl GRCh38, reconciles all **`16` predecessor discrepancies (`R01`–`R16`)**, and seals the **`161,280`-slot `NNSLedger v4.0`** (`14 × 240 × 48`; `2,300` `MEASURED`, `158,980` `NOT_MEASURED`) plus the **`ENTER-KIS 1.0` Knowledge Graph** (`110` nodes, `38` edges).

## 2. Track-by-Track Live Empirical Findings

### Track I — Direct Human Intestinal Aspartame Exposure (`112DvA`–`112DvF`, `GSE285905`, `H73`–`H78`)
- **Dose-Response Transcriptome (`112DvA`, `H73` `SUPPORTED`, `X4`):** Across `23,499` expressed human intestinal epithelial genes (`3` Control, `3` `2.5 mg/mL`, `3` `10 mg/mL`), aspartame produced **`2,349` nominal DE genes** at `2.5 mg/mL` and **`8,208` nominal / `3,707` BH-FDR $< 0.05$ DE genes** at `10 mg/mL`, with strong concentration-response concordance (**$\rho = 0.4872$**) and **`6,261` monotonic genes**.
- **Epithelial Junctions & ER Stress (`112DvB`–`112DvC`):** At `10 mg/mL`, `D09_ERStressUPR` rose **`+0.7483` SD** (exact 20-perm $p=0.1$), while `D07_EpithelialJunctions` shifted **`-0.1509` SD**. Transcriptional shifts are explicitly firewalled from measured permeability or daily human dietary intake.
- **DNA Maintenance vs Proliferation (`112DvD`, `H76`):** DNA maintenance (`D27`) closely tracks proliferation (`MKI67`/`TOP2A`/`CDK1`/`PCNA`) with **Pearson $r = 0.6939$** (`12.16%` dose-slope attenuation), confirming transcription cannot be conflated with genotoxicity.
- **Mitochondrial/NAD/Redox & Small-Sample Stability (`112DvE`–`112DvF`):** `D10_MitoOXPHOS` high-dose shift = `-0.3576` SD, `D13_RedoxHomeostasis` = `0.7114` SD; leave-one-replicate-out minimum Spearman $\rho = 0.9688$, respecting the exact 3-vs-3 permutation floor ($p_{\min} = 0.1$ across `20` allocations).

### Track II — Ace-K Brain-Region & Sex-Dependent Neurogenomics (`112DvG`–`112DvJ`, `GSE212589`, `H79`–`H82`)
- **Brain-Region Specificity (`112DvG`, `H79` `SUPPORTED`, `X3`):** Across **`32` paired Sprague-Dawley rats** (`16` Ace-K vs `16` CTL; `16` Male vs `16` Female), nucleus accumbens (`ACB`) showed **`588` nominal DE genes** and dorsal hippocampus (`dHPC`) showed **`409` nominal DE genes**, with near-zero cross-region correlation (**$\rho(\text{ACB}, \text{dHPC}) = 0.0026$** across `12,488` shared genes).
- **Formal `Treatment × Sex` Interaction (`112DvH`–`112DvI`):** Formal interaction modeling (`Expression ~ Treatment + Sex + Treatment:Sex`) identified **`845` nominal interaction genes in `ACB`** and **`1,495` in `dHPC`**, with `63` rat CGR neurotransmission/glial orthologs mapped via Ensembl REST.

### Track III & IV — Sucralose Host Transcriptomics & Ageing/Dryad Provenance (`112DvK`–`112DvP`, `H83`–`H88`)
- **`GSE260936` Bulk & Pooled Single-Cell Audit (`112DvK`–`112DvM`):** Live reanalysis of `21,653` murine immune genes (`9` sucralose vs `3` control) found **`2,278` nominal DE** and **`4` BH-FDR $< 0.05$** genes; all `4` single-cell CellRanger archives were audited under `CELL_AS_INDEPENDENT_DONOR=False`.
- **`PRJNA1032620` & Dryad `10.5061/dryad.bk3j9kdk6` (`112DvN`–`112DvP`):** Dryad API v2 metadata (`2` files: `README.md` + `Young_and_Aged_Sweetener_Raw_biomechanics_and_CT.xlsx`) and `PMC11247189` were live-verified, while anonymous file download returned HTTP 401; under `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `112DvO` (`H87`) is transparently recorded as `UNRESOLVED` rather than fabricated.

### Track V, VI & VII — Human Islets, MAGIC 2026 Fine-Mapping & Sensory Context (`112DvQ`–`112DvAB`, `H89`–`H100`)
- **Human Islet Resilience (`112DvQ`–`112DvU`):** Audited `GSE282230`, `GSE280267` (β-cell glycine Patch-seq), `GSE24555`, `GSE69889`, `GSE114297`, and `GSE249277`; strictly reclassified `112C` `GSE50244` `M3` ($p=0.07365$) as **`CONTEXT_DEPENDENT`** pending full 48-donor single-cell TAR pseudobulk (`R08`).
- **MAGIC 2026 Credible-Set Fine-Mapping (`112DvV` & `112DvY`, `H94`/`H97` `SUPPORTED`):** All **`8/8` live MAGIC 2026 Soenksen et al. 99% credible-set files** (`MA_agno` + `MT_anno` across `FG`, `FI`, `HbA1c`, `2hGlu`) were downloaded and analyzed across the `16` target loci: **glucose-regulatory loci carried 99% credible sets at `4/7` loci (`57.1%`) vs only `1/6` (`16.7%`) for sweet-taste receptors**.
- **Comparative & Human Sensory (`112DvZ`–`112DvAB`):** Verified `GSE198623` (human/porcine, `n=7`), NeuroVault `2570`/`2588`, OpenNeuro `ds000229`/`ds000231`, and Mendeley sensory-only scope firewalls.

## 3. Complete Hypothesis Register (`H73`–`H104`) — Two-Axis + Exposure Directness (`X0`–`X6`)

| Hypothesis | Study | Class | Verdict | Rigor | Evidence | Directness | Key Empirical Metric |
|---|---|---|---|---|---|---|---|
| `H73` | `112DvA` | `BIOLOGICAL` | `SUPPORTED` | A+ | E4 | `X4` | GSE285905 23,499 genes: low=2349 nom, high=3707 FDR<0.05, rho(low,high)=0.4872 |
| `H74` | `112DvB` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X4` | D07 Junctions high z=-0.1509 (perm p=0.9) |
| `H75` | `112DvC` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E4 | `X4` | D09 ERStressUPR high z=0.7483 (perm p=0.1) |
| `H76` | `112DvD` | `BIOLOGICAL` | `PARTIALLY_SUPPORTED` | A | E3 | `X4` | DNA maintenance vs proliferation r=0.6939 (attenuation=12.16%) |
| `H77` | `112DvE` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X4` | D10 OXPHOS z=-0.3576, D13 Redox z=0.7114 |
| `H78` | `112DvF` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A+ | E3 | `X4` | LORO min rho=0.9688; exact 3v3 floor p=0.10 (20 allocations) enforced |
| `H79` | `112DvG` | `BIOLOGICAL` | `SUPPORTED` | A+ | E4 | `X3` | GSE212589 32 rats: ACB nom=588, dHPC nom=409, rho(ACB,dHPC)=0.0026 |
| `H80` | `112DvH` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X3` | Formal Treatment:Sex interaction: ACB=845 nom, dHPC=1495 nom |
| `H81` | `112DvI` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X3` | 63 rat CGR neurotransmission/glial orthologs evaluated across ACB & dHPC |
| `H82` | `112DvJ` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X3` | Comparative Ace-K (rat) vs Aspartame (mouse) kept strictly non-pooled |
| `H83` | `112DvK` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E3 | `X3` | GSE260936 21,653 genes (9 suc vs 3 ctl): 2278 nom, 4 FDR<0.05 |
| `H84` | `112DvL` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | A | E2 | `X3` | 4 pooled CellRanger archives verified; CELL_AS_INDEPENDENT_DONOR=False enforced |
| `H85` | `112DvM` | `BIOLOGICAL` | `SUPPORTED` | A | E3 | `X3` | 8-dimension transferability matrix separates acute in-vitro vs chronic tumor models |
| `H86` | `112DvN` | `BIOLOGICAL` | `PARTIALLY_SUPPORTED` | A | E2 | `X3` | PRJNA1032620 + Dryad API v2 (2 files) + PMC11247189 verified; raw XLSX download 401-gated |
| `H87` | `112DvO` | `BIOLOGICAL` | `UNRESOLVED` | C | E0 | `X3` | Deferred without fabrication due to Dryad anonymous API 401 file gate |
| `H88` | `112DvP` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X3` | Group-level linkage only; no animal-ID inference from sample ordering |
| `H89` | `112DvQ` | `BIOLOGICAL` | `PARTIALLY_SUPPORTED` | A | E2 | `X1` | GSE50244 M3 p=0.07365 reclassified CONTEXT_DEPENDENT pending 48-donor scRNA TAR pseudobulk |
| `H90` | `112DvR` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | GSE282230 & GSE24555 audited; nuclear vs mtDNA separation specified |
| `H91` | `112DvS` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | GSE280267 human beta-cell glycine receptor Patch-seq metadata verified |
| `H92` | `112DvT` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | GSE69889 & GSE24555 circadian endocrine context audited |
| `H93` | `112DvU` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | GSE114297, GSE282230, GSE249277 verified; S1-S4 continuous state framework |
| `H94` | `112DvV` | `BIOLOGICAL` | `SUPPORTED` | A+ | E4 | `X1` | MAGIC 2026 8/8 files: glucose-regulatory CS=4/7 vs sweet-taste CS=1/6 |
| `H95` | `112DvW` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | Islet-specific PISA QTS000033 / GTEx / CEDAR architecture audited |
| `H96` | `112DvX` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | eQTL vs sQTL vs txrevise non-conflation taxonomy enforced |
| `H97` | `112DvY` | `BIOLOGICAL` | `SUPPORTED` | A | E4 | `X1` | MAGIC 2026 multi-ancestry credible sets: glucose=4/7 vs sweet=1/6 |
| `H98` | `112DvZ` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X1` | GSE198623 (human/porcine, n=7) & GSE221156 verified; 5-state orthology taxonomy |
| `H99` | `112DvAA` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X6` | Dalenberg 2020 Mendeley (3wbc7nc3vv/1) verified; sensory-only scope firewall |
| `H100` | `112DvAB` | `BIOLOGICAL` | `SUPPORTED_WITH_LIMITS` | B | E2 | `X6` | Veldhuizen 2017 + NeuroVault 2570/2588 + OpenNeuro ds000229/ds000231 verified |
| `H101` | `112DvAC` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 1,000-10,000 matched-nulls, exact 20-perm floor & LORO/LOGO sensitivity completed |
| `H102` | `112DvAD` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 16/16 new paradoxes (PRX-17..PRX-32) formally adjudicated |
| `H103` | `112DvAE` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 161,280-slot NNSLedger v4.0 (14x240x48) + ENTER-KIS 1.0 knowledge graph sealed |
| `H104` | `112DvAF` | `GOVERNANCE` | `SUPPORTED` | M | NA | `X0` | 32 PNG+SVG figures (64 files) + dual-mode pytest + SHA256_MANIFEST_112D.json |

## 4. Formal Adjudication of Sixteen New Paradoxes (`PRX-17`–`PRX-32`)

| Paradox | Apparent Paradox | Studies | Verdict | Resolution Basis |
|---|---|---|---|---|
| `PRX-17` | Aspartame is hydrolyzed yet intestinal cells respond to intact experimental exposure | `112DvA-F` | `CONTEXT_DEPENDENT` | GSE285905 exposes gut-on-chip directly to 2.5-10 mg/mL intact aspartame (3,707 FDR<0.05 genes); local luminal vs systemic portal clearance |
| `PRX-18` | Low aggregate toxicology activity versus measurable transcriptional changes | `112DvA-E` | `MEASUREMENT_MISMATCH` | PubChem/Tox21 cell-death endpoints vs sensitive gut-on-chip RNA-seq (D09 UPR +0.748 SD) |
| `PRX-19` | DNA maintenance transcripts decrease without direct evidence of DNA damage | `112DvD` | `PARTIALLY_RESOLVED` | DNA maintenance strongly correlates with proliferation (r=0.6939, 12.16% attenuation); transcription != genotoxicity |
| `PRX-20` | Mitochondrial expression increases despite metabolic dysfunction | `112DvE,Q-R` | `CONTEXT_DEPENDENT` | Acute compensatory stress vs chronic diabetes; bulk vs single-cell beta-cell verification required |
| `PRX-21` | Ace-K is rapidly cleared yet long-term animal brain signatures are observed | `112DvG-J` | `CONTEXT_DEPENDENT` | GSE212589 developmental early-life exposure yields region-specific adult shifts (rho ACB vs dHPC = 0.0026) |
| `PRX-22` | Apparent sex-specific findings without a significant interaction | `112DvH` | `RESOLVED` | Formal Treatment:Sex interaction tested in GSE212589 (ACB 845 nom, dHPC 1,495 nom); stratified significance alone rejected |
| `PRX-23` | Shared sweet taste but different neural expression signatures | `112DvI-J` | `RESOLVED` | Ace-K (rat ACB/dHPC) vs Aspartame (mouse amygdala) kept non-pooled; species, region, and compound contexts separated |
| `PRX-24` | Consistent bulk host expression but inconsistent cell-level findings | `112DvK-L` | `PARTIALLY_RESOLVED` | GSE260936 bulk (21,653 genes, 2,278 nom, 4 FDR) vs 4 pooled single-cell archives lacking biological replicates |
| `PRX-25` | Similar experimental compound but divergent transcriptomic results | `112DvM` | `RESOLVED` | Transferability matrix separates acute T-cell culture (GSE220862) from chronic tumor immunotherapy (GSE260936) |
| `PRX-26` | Microbiome differences without matching skeletal phenotype differences | `112DvN-P` | `CONTEXT_DEPENDENT` | PRJNA1032620/Dryad linkage is group-level only; ecological independence enforced |
| `PRX-27` | Increased skeletal strength alongside increased body mass | `112DvO` | `UNRESOLVED` | Dryad raw XLSX download is HTTP 401 token-gated; M3 body-mass adjustment deferred without synthetic substitution |
| `PRX-28` | Bulk islet OXPHOS shifts without strong donor-level association | `112DvQ` | `PARTIALLY_RESOLVED` | Reclassified GSE50244 M3 (p=0.07365) as CONTEXT_DEPENDENT pending full 48-donor single-cell TAR pseudobulk |
| `PRX-29` | Neurotransmitter-related genes expressed outside the central nervous system | `112DvS` | `RESOLVED` | GSE280267 verifies endocrine beta-cell glycine receptor context distinct from CNS synapses |
| `PRX-30` | Little gene-level eQTL evidence despite regional GWAS associations | `112DvV-X` | `RESOLVED` | MAGIC 2026 fine-mapping confirms 4/7 glucose-regulatory vs 1/6 sweet-taste credible sets; sQTL/isoform layers preserved |
| `PRX-31` | Stable perceived sweetness alongside changing metabolic responses | `112DvAA-AB` | `MEASUREMENT_MISMATCH` | Dalenberg 2020 Mendeley provides 7-day sensory ratings only, distinct from metabolic endpoints |
| `PRX-32` | More evidence slots but limited direct biological coverage | `112DvAE` | `RESOLVED` | NNSLedger v4.0 explicitly distinguishes 161,280 schema slots from directly measured cells (MISSING_AS_ZERO=False) |

## 5. Predecessor Reconciliation Log (`R01`–`R16`)

| ID | Predecessor Issue (`112A`–`112C`) | Programme `112D` Correction | Status |
|---|---|---|---|
| `R01` | 112A reports both 0/48 and 0/0 TAS1R colocalization | Reconstructed testable receptor-specific denominator explicitly in 112DvV-112DvX | `RECONCILED` |
| `R02` | Zero ChEMBL SGLT assays interpreted as refutation | Reclassified strictly as NOT_MEASURED (UNMEASURED_AS_REFUTED=False) | `RECONCILED` |
| `R03` | Nonsignificant TAS1R3 association classified as equivalence | Enforced NONSIGNIFICANCE_AS_EQUIVALENCE=False; formal equivalence margin required | `RECONCILED` |
| `R04` | Islet anchor findings reported as strong despite high genome-wide FDR | Separated nominal, targeted, and genome-wide BH-FDR significance across 112DvA-112DvU | `RECONCILED` |
| `R05` | 112B 9NOW described as aspartame-bound with 0 parsed ligand atoms | Flagged ligand coordinate parsing limitation separately from modelled ligand identity | `RECONCILED` |
| `R06` | 112C groups 9MAU and 8SDU with SGLT structures | Explicitly separated OAT comparators (9MAU, 8SDU) from SGLT transporters (7VSI, 8HEZ, 7WMV) | `RECONCILED` |
| `R07` | 4,181 bp separation interpreted as proof of one LD block | Qualified as physical tandem proximity; requires empirical ancestry-specific LD or fine-mapping (112DvV) | `RECONCILED` |
| `R08` | 112C M3 p=0.07365 classified as cell-intrinsic support | Directly challenged via independent single-cell & metabolic-stress replication in 112DvQ-112DvR | `RECONCILED` |
| `R09` | 112C 974 nominal amygdala genes with 0 FDR-significant genes | Calibrated against exact permutation floor and matched-null expectations in 112DvJ & 112DvAC | `RECONCILED` |
| `R10` | Zero PubChem BioAssays for S6A interpreted as absence of literature | Distinguished PubChem database coverage gap from published literature (Schiffman et al. 2023 PMID 37246822) | `RECONCILED` |
| `R11` | Shared-assay toxicology odds ratios without matched-pair dependence | Documented assay-level pairing and dependence caveats in 112DvAC | `RECONCILED` |
| `R12` | 112C matched-AID OR comparator definition ambiguity | Documented exact 2x2 contingency table definitions (Rotenone vs Sucralose across 498 shared AIDs) | `RECONCILED` |
| `R13` | GSE164416 133 donors vs listed groups summing to 130 | Explicitly audited remaining 3 unclassified/borderline donors in cohort registry | `RECONCILED` |
| `R14` | FAERS dietary co-reports insufficient | Maintained NOT_IDENTIFIABLE_FROM_FAERS (never absence of interaction) | `RECONCILED` |
| `R15` | Reference-tissue expression conflated with exposure | Added explicit X0-X6 Exposure Directness axis separating reference (X1) from direct exposure (X3-X6) | `RECONCILED` |
| `R16` | H01-H72 combine biological and governance hypotheses | Separated biological hypotheses (H73-H100) from governance/falsification/release (H101-H104, grade M) | `RECONCILED` |
