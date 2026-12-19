# Programme EC-2026-108Dv — Third-Generation Computational Ageing & Longevity Research

**Proposed Study Suite: `108DvA`–`108DvT` — 20 new computational studies**

Building upon the 12 studies in [enter-conjectures — 108Bv](https://github.com/cheungngo/enter-conjectures), the 20 studies in `108Cv`, your detailed scientific interpretation, and the supplied Jupyter notebook, I would recommend moving the next programme beyond identifying transcriptional associations toward **independent replication, cell-type resolution, multi-omics validation, longitudinal ageing, comparative evolution, and molecular resilience**.

The proposed `108Dv` programme is designed to address the most scientifically interesting findings and unresolved boundaries of both previous programmes, while introducing genuinely new hypotheses.

Every proposed study uses publicly available datasets or publicly released supplementary data. No new biological experiments, patient recruitment, private clinical records, or controlled-access genomic data are required.

I have located relevant public dataset records and included their links below. These are **proposed studies, not executed analyses**; individual file integrity, sample matching, metadata completeness and assay coverage still need to be verified during execution.

---

# 1. Executive research strategy

## 1.1 Programme evolution

| Dimension | 108Bv | 108Cv | Proposed 108Dv |
|---|---|---|---|
| Studies | 12 | 20 | **20** |
| Primary purpose | Initial hypothesis testing | Expanded replication and confounding analysis | Independent validation and mechanistic discrimination |
| Biological modules | 12 | 30 | 30 frozen modules + targeted extensions |
| Tissue resolution | Bulk | Primarily bulk | Bulk, single-cell and single-nucleus |
| Proteomics | Limited | Transcriptional proxies | **Direct protein abundance** |
| Metabolomics | Not staged | Not staged | **Direct NAD+ metabolomics** |
| Ageing design | Primarily cross-sectional | Primarily cross-sectional | Cross-sectional and longitudinal |
| Chromatin | Genomic distance | Distance-adjusted regression | Hi-C, accessibility and chromatin compartments |
| Comparative longevity | Allometry | Seven-species expression analysis | Expanded phylogenetically adjusted analysis |
| Age clocks | Internal nested CV | External validation failure identified | Cross-platform transportability and longitudinal validation |
| Primary scientific objective | Discovery | Refinement | **Falsification, replication and biological interpretation** |

## 1.2 Five central research questions

1. **Does molecular ageing involve loss of coordination between proteins, rather than simply declining gene expression?**
2. **Which ageing signatures remain after resolving cell composition, proliferation, developmental age and technical platform effects?**
3. **Is base-excision repair a conserved molecular correlate of longevity and healthy ageing?**
4. **Can mitochondrial maintenance, NAD+ metabolism and exercise-associated resilience be validated at the protein and metabolite levels?**
5. **Can molecular resilience be measured independently of chronological-age prediction?**

---

# 2. Master registry — 20 proposed studies

| Study ID | Proposed study | Builds upon | Primary new dataset | Priority |
|---|---|---|---|---|
| **108DvA** | Single-nucleus resolution of genome-maintenance inversion | 108CvC/J/R | Human Muscle Ageing Cell Atlas | Critical |
| **108DvB** | Protein-level validation of silent stoichiometric uncoupling | 108CvA/B | PXD011967 | Critical |
| **108DvC** | Proteomic resilience in high-functioning octogenarians | 108CvB/T | PXD021652 | Very High |
| **108DvD** | Longitudinal within-person fibroblast ageing | 108CvC/J | GSE51518 | Critical |
| **108DvE** | Base-excision repair replication and pathway specificity | 108CvJ/Q | GSE55118, GSE131938 | Critical |
| **108DvF** | Multi-organ universality of CCT, senescence and mitochondrial maintenance | 108CvR | GTEx | Critical |
| **108DvG** | SRL alternative-splicing and long-exon usage | 108BvA, 108CvD | GSE129643, GSE97084 | Very High |
| **108DvH** | Acute versus chronic exercise-associated molecular reversal | 108CvD/T | GSE28422 | Very High |
| **108DvI** | Calcium-handling epigenetic trajectories during differentiation | 108BvK, 108CvE | GSE268218, GTEx methylation | High |
| **108DvJ** | Direct NAD+ metabolomics and muscle resilience | 108CvH | Janssens human muscle metabolomics | Critical |
| **108DvK** | Multi-population mitochondrial and NAD+ sarcopenia atlas | 108CvH/I/T | GSE111017 | Critical |
| **108DvL** | Independent ribosome-profiling validation of hypusination | 108CvF/G | GSE227766 | Critical |
| **108DvM** | Temporal ordering of polyamine decline and cellular senescence | 108CvF/G | GSE41714, GSE63577 | High |
| **108DvN** | Three-dimensional genome architecture and TPE-OLD | 108BvI, 108CvM | GSE268486, GSE146585 | Very High |
| **108DvO** | Repetitive-element expression and chromatin ageing | 108CvN | GSE109700, GSE268487 | Very High |
| **108DvP** | Single-cell immune architecture of exceptional longevity | 108CvO/P | RIKEN SC2018, GSE157007 | Very High |
| **108DvQ** | Corrected centenarian methylation and epigenetic ageing | 108BvD, 108CvO | GSE276957, MethAgingDB | Critical |
| **108DvR** | Phylogenetically adjusted mammalian longevity genomics | 108BvC, 108CvQ | GSE43013, AnAge | Critical |
| **108DvS** | Transportable transcriptomic ageing clocks | 108BvL, 108CvS | GSE51518, GSE55118, GTEx | Very High |
| **108DvT** | Integrated molecular resilience atlas 3.0 | All preceding studies | All eligible public cohorts | Flagship |

---

# 3. Detailed study plans

# Part I — Genome maintenance, proteostasis and tissue specificity

## 108DvA — Single-nucleus resolution of genome-maintenance inversion

**Proposed folder:** `108DvA_myonuclear_genome_maintenance`

### Background

`108CvC` found that skeletal-muscle replication and chromosome-structure modules remained elevated after six-marker-panel composition adjustment.

Specifically:

- `M02_Replication_Fidelity`: adjusted β = +0.510 in GSE117525.
- `M03_Chromosome_Structure`: adjusted β = +0.302.
- Both also retained positive associations in GSE167186.

However, the supplied implementation uses marker-expression covariates rather than directly estimated cellular proportions. This leaves the cellular origin unresolved.

### Central hypothesis

Age-associated genome-maintenance expression in skeletal muscle represents either:

- An intrinsic transcriptional change in mature myonuclei;
- A shift in the abundance of proliferative or regenerative cell populations;
- A combination of both.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| Human Skeletal Muscle Aging Atlas | Single-cell and single-nucleus profiles from 8 young and 9 older human donors | [Muscle Ageing Cell Atlas](https://www.muscleageingcellatlas.org/) |
| GSE167186 | Skeletal-muscle ageing and sarcopenia, including single-nucleus data | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186) |
| GSE117525 | Bulk skeletal-muscle validation | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) |

The Human Muscle Ageing Cell Atlas provides downloadable processed and raw-count H5AD objects, allowing this analysis without obtaining controlled-access sequencing reads. ([muscleageingcellatlas.org](https://www.muscleageingcellatlas.org/?utm_source=openai))

### Proposed analyses

1. Generate donor-by-cell-type pseudobulk expression profiles.
2. Separate type I, IIa and IIx myonuclei where supported by annotations.
3. Independently evaluate satellite cells, fibro-adipogenic progenitors, endothelial cells and immune populations.
4. Test `M01–M04` and `A01–A07` using donor-level age contrasts.
5. Repeat proliferation adjustment with non-overlapping marker sets.
6. Reconstruct the expected bulk age difference attributable to changing cell proportions.

### Primary endpoint

Age-associated `M02` and `M03` expression changes **within mature myonuclei**.

### Decisive result

If both modules remain elevated within myonuclei across independent cohorts, the bulk inversion becomes considerably more biologically interesting.

If they disappear, the original bulk signal is more consistent with tissue composition.

**Novelty potential:** Very high.

---

## 108DvB — Direct proteomic validation of silent stoichiometric uncoupling

**Proposed folder:** `108DvB_protein_complex_stoichiometry`

### Background

`108CvB` reported 31 significant imbalance results across 60 planned complex-cohort combinations, including six Category I findings.

However, those results were based on mRNA dispersion, not measured protein stoichiometry. Two fibroblast ATP synthase tests were also missing.

### Central hypothesis

Selected macromolecular complexes exhibit age-associated increases in protein-subunit imbalance that are not explained by changes in average protein abundance.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| PXD011967 | Human skeletal-muscle ageing proteomics | [ProteomeXchange](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD011967) |
| eLife 49874 | Downloadable quantitative protein source tables | [Article and source data](https://elifesciences.org/articles/49874) |
| GSE129643 | Corresponding skeletal-muscle transcriptomics | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129643) |

The original study provides quantitative muscle proteomics covering 58 donors and a corresponding public RNA-sequencing series containing 53 samples. Donor-level overlap must be verified before claiming paired multi-omics analysis. ([elifesciences.org](https://elifesciences.org/articles/49874?utm_source=openai))

### Proposed analyses

Evaluate the original 15 complexes, prioritizing:

- Proteasome 20S and 19S;
- CCT/TRiC;
- Mitochondrial complexes I and III;
- ATP synthase;
- Nuclear pore;
- LINC complex;
- Cytosolic and mitochondrial ribosomes.

Calculate two complementary measurements:

**Protein abundance**

\[
A_{ci}=\frac{1}{k_c}\sum_{j=1}^{k_c}Z_{ji}
\]

**Protein imbalance**

\[
D_{ci}=\operatorname{SD}_{j\in c}(Z_{ji})
\]

Additionally, evaluate dispersion of protein log-ratios to reduce dependence on reference-cohort standardization.

### Required controls

- Protein-detection completeness.
- Abundance-matched random protein complexes.
- Complex-size-matched null distributions.
- Mass-spectrometry batch adjustment.
- Alternative normalization methods.
- Equivalence testing for claims of stable mean abundance.

### Primary endpoint

The number of complexes showing increased protein imbalance with age while satisfying a prespecified equivalence criterion for mean abundance.

### Scientific significance

This would test whether the proposed **silent uncoupling phenomenon survives the transition from transcriptomics to proteomics**.

Protein abundance remains distinct from direct measurement of assembled functional complexes.

---

## 108DvC — Proteomic resilience in high-functioning octogenarians

**Proposed folder:** `108DvC_octogenarian_proteomic_resilience`

### Central hypothesis

Exceptionally high physical function in advanced age is associated with preservation of mitochondrial complexes and lower molecular imbalance.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| PXD021652 / MSV000086195 | Skeletal-muscle proteomics of 15 octogenarian master athletes and 14 matched non-athletes | [MassIVE](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195) |
| GSE165630 | Lifelong trained versus sedentary older adults | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165630) |
| PXD011967 | Reference ageing proteome | [ProteomeXchange](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD011967) |

The octogenarian proteomics resource is particularly valuable because it includes nearly 6,000 quantified proteins and compares individuals of similar chronological ages but substantially different physical-function profiles. ([massive.ucsd.edu](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195&utm_source=openai))

### Proposed analyses

1. Reproduce the 15-complex protein imbalance atlas.
2. Compare athletes against age-matched controls.
3. Test mitochondrial maintenance relative to mitochondrial protein content.
4. Evaluate whether proteins declining with age in `108DvB` are relatively preserved in athletes.
5. Examine nuclear pore, RNA-splicing, CCT and calcium-handling modules.
6. Construct a prespecified proteomic preservation score.

### Primary endpoint

Difference in mitochondrial protein-complex imbalance between the two octogenarian groups.

### Important interpretation boundary

This observational comparison cannot establish that lifelong exercise caused molecular preservation. Survivor selection, inherited differences and prior health remain competing explanations.

---

## 108DvD — Longitudinal within-person ageing of human fibroblasts

**Proposed folder:** `108DvD_longitudinal_fibroblast_ageing`

### Background

One of the most important discoveries of `108Cv` was the difference between:

- GSE113957: 24/30 nominally age-associated modules.
- GSE226189: 0/30 nominally age-associated modules.

A cross-sectional comparison cannot distinguish ageing from stable differences between donors.

### Public datasets

| Dataset | Design | Link |
|---|---|---|
| GSE51518 | Longitudinal paired fibroblast samples from 10 individuals | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51518) |
| GSE203034 | Single-cell fibroblast profiles from one donor at ages 36.2 and 72.8 | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE203034) |
| GSE113957 | Cross-sectional reference | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957) |
| GSE226189 | Healthy adult replication reference | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226189) |

GSE51518 provides the unusually valuable opportunity to examine paired middle-to-late-age transitions in skin fibroblasts. GSE203034 provides complementary within-person cellular observations, although its single donor precludes population-level inference. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51518&utm_source=openai))

### Proposed analyses

- Calculate within-person changes for all 30 modules.
- Evaluate age-associated changes with paired tests.
- Compare longitudinal and cross-sectional effect directions.
- Repeat after accounting for proliferation.
- Estimate donor-specific molecular trajectories.
- Use exact paired permutations where appropriate.

### Primary candidate modules

| Module | Prior prediction |
|---|---|
| A02 — Base-excision repair | Down |
| A08 — Nuclear lamina | Down |
| A15 — MitoRNA maintenance | Down before adjustment |
| A16 — OXPHOS | Down |
| A19 — CCT | Down |
| A28 — Cellular senescence | Up |

### Primary endpoint

Concordance of within-person ageing directions with the independently reported `108Cv` cross-sectional results.

**This is one of the most important and relatively inexpensive studies in the entire proposed programme.**

---

## 108DvE — Is base-excision repair a conserved ageing vulnerability?

**Proposed folder:** `108DvE_BER_cross_cohort_validation`

### Background

`108CvJ` identified A02 as the only DNA-repair module with a significant negative proliferation-adjusted age slope in GSE113957.

`108CvQ` independently identified it as one of the strongest nominal body-mass-adjusted comparative longevity associations.

These findings are promising, but external replication remains incomplete.

### Public datasets

| Dataset | Description | Link |
|---|---|---|
| GSE55118 | Low-passage dermal fibroblasts from women aged 20–67 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55118) |
| GSE131938 | Five young and five older male fibroblast donors | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131938) |
| GSE51518 | Longitudinal fibroblast ageing | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51518) |
| GSE130973 | Single-cell ageing of sun-protected human skin | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130973) |
| GSE307377 | Four young and five older primary fibroblast donors | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307377) |

These datasets provide independent donor populations, alternative expression platforms and a small in-vivo skin reference. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55118&utm_source=openai))

### Proposed analyses

1. Freeze the original `A02` gene list.
2. Estimate age effects separately in each cohort.
3. Perform leave-one-gene-out sensitivity analysis, especially for `PARP1`.
4. Compare BER with the other six genome-maintenance pathways.
5. Adjust for proliferation without overlapping outcome genes.
6. Conduct random-effects meta-analysis.
7. Test whether the association persists within skin fibroblast subpopulations.

### Primary endpoint

Pooled age-associated change in the BER transcriptional module across previously unused validation cohorts.

### Falsification criterion

The hypothesis should be downgraded if the pooled association is null, driven by one gene, dependent on a single cohort or attributable primarily to proliferation.

A transcriptional association would not, by itself, demonstrate reduced DNA-repair activity.

---

## 108DvF — Multi-organ universality of molecular ageing

**Proposed folder:** `108DvF_GTEx_universal_ageing`

### Background

`108CvR` found:

- 0/30 universal modules.
- 29/30 heterogeneous modules.
- A19 CCT declining in all seven cohorts.
- A28 senescence increasing in all seven cohorts.

The CCT result narrowly missed the programme's universality threshold.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GTEx Adult | Open-access bulk tissue expression, public metadata and transcript quantification | [GTEx downloads](https://gtexportal.org/home/datasets/) |
| GTEx paired blood–brain dataset | Age- and sex-preserving normalized expression | [Zenodo 7526415](https://zenodo.org/records/7526415) |
| Human brain ageing single-nucleus atlas | Four brain regions, expression matrices and processed age-association tables | [Zenodo 17784771](https://zenodo.org/records/17784771) |

GTEx provides open-access expression resources across 54 tissue sites from nearly 1,000 individuals. Raw sequence data and full donor metadata are controlled-access and should not be used in this programme. ([gtexportal.org](https://gtexportal.org/home/datasets/?utm_source=openai))

### Proposed scope

Target at least 20 tissues with sufficient sample sizes and usable public metadata.

### Primary hypotheses

- `A19_CCT` declines across multiple organs.
- `A28_Cellular_Senescence` increases across multiple organs.
- `A15_MitoRNA_Maintenance` exhibits tissue-specific decline.
- `A02_BER` is preferentially associated with ageing in selected tissues.

### Statistical requirements

- Use public age brackets as ordinal or interval-censored variables.
- Avoid treating artificial age-bracket midpoints as exact donor ages.
- Account for repeated tissues from the same donor.
- Adjust for available technical covariates.
- Separate age direction from magnitude heterogeneity.
- Calculate tissue-specific effect sizes and prediction intervals.

### Proposed universality criteria

A module qualifies as a **candidate broadly shared ageing signature** only if it satisfies:

1. Meta-analysis FDR < 0.05.
2. At least 80% directional concordance among eligible tissues.
3. Stability under leave-one-tissue-out analysis.
4. No single tissue dominates the pooled estimate.
5. Adequate gene coverage across tissues.

Report heterogeneity separately rather than declaring a module universal solely because it crosses an arbitrary \(I^2\) threshold.

---

# Part II — Muscle ageing, calcium biology, NAD+ and exercise

## 108DvG — Direct SRL long-exon splicing and isoform usage

**Proposed folder:** `108DvG_SRL_exon_junction`

### Background

This addresses the original unresolved `SRL` conjecture from both `108BvA` and `108CvD`.

The previous studies established gene-level expression changes but did not directly quantify the proposed long-exon inclusion ratio.

### Public datasets

| Dataset | Application | Link |
|---|---|---|
| GSE97084 | Paired exercise and ageing RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084) |
| GSE129643 | Independent muscle ageing RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129643) |
| GTEx | Public skeletal-muscle transcript expression and aggregate splicing resources | [GTEx](https://gtexportal.org/home/datasets/) |
| Ensembl SRL | Transcript and exon annotation | [ENSG00000185739](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000185739) |

Raw sequencing reads for the GEO muscle exercise and GESTALT muscle studies are available through SRA. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2551328&utm_source=openai))

### Proposed analyses

- Establish a versioned GRCh38 SRL exon map.
- Resolve the discrepancy between the previously reported 21/21 and 20/21 transcript-span counts.
- Distinguish genomic transcript span from actual exonic inclusion.
- Quantify exon-junction-supported inclusion and exclusion.
- Compare age-associated isoform usage.
- Examine within-subject training-associated changes.
- Compare isoform usage against total SRL expression.

### Primary endpoint

\[
R_{\mathrm{SRL}}=
\frac{\mathrm{inclusion\ evidence}}
{\mathrm{inclusion\ evidence}+\mathrm{exclusion\ evidence}}
\]

The exact effective-length and junction-count definition must be frozen after confirming the transcript architecture.

### Interpretation ceiling

Do not infer an effect of `rs58255304` without appropriate genotype-linked evidence. The primary study concerns isoform usage, not variant causality.

---

## 108DvH — Acute versus chronic exercise-associated molecular reversal

**Proposed folder:** `108DvH_exercise_temporal_reversal`

### Background

The previous programmes observed:

- Lower SRL after a training intervention.
- Higher SRL in lifelong trained older adults.
- Increased OXPHOS after exercise.
- Increased senescence-module expression after exercise.

These observations may reflect fundamentally different physiological timescales.

### Public datasets

| Dataset | Design | Link |
|---|---|---|
| GSE28422 | Acute exercise before and after 12 weeks of training, young and older adults | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28422) |
| GSE97084 | Multiple exercise modalities | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084) |
| GSE117525 | Healthy and frail older adults undergoing training | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) |
| GSE165630 | Lifelong trained versus sedentary older individuals | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165630) |

GSE28422 is especially informative because it includes 28 participants, with muscle biopsies before and four hours after exercise at the beginning and end of a 12-week training programme. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28422&utm_source=openai))

### Proposed analyses

Separate four effects:

1. Acute exercise response before training.
2. Chronic resting-state training adaptation.
3. Acute response after training.
4. Lifelong training-associated differences.

### Primary modules

`A08`, `A09`, `A15`, `A16`, `A19`, `A22`, `A27`, `A28`.

### Main scientific question

Does the positive A28 exercise response represent a short-term stress response rather than increased persistent cellular senescence?

### Reversal classification

| Classification | Requirement |
|---|---|
| Genuine directional reversal | Significant baseline deficit and significant opposite exercise response |
| Reinforcement | Significant effects in the same direction |
| Exercise-specific response | Exercise significant, baseline difference unsupported |
| Inconclusive | Insufficient statistical evidence |
| Missing | Required contrast unavailable |

This directly corrects the `108CvT` exercise-ranking issue.

---

## 108DvI — Differentiation-dependent calcium-handling epigenetic ageing

**Proposed folder:** `108DvI_calcium_epigenetic_trajectory`

### Background

`108CvE` reported 11 age-associated methylation sites at day 7, eight mapping to ATP2A2.

The most interesting unresolved question is whether these differences genuinely **emerge during differentiation**.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GSE268218 | Human muscle and muscle-derived cell DNA methylation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268218) |
| GTEx methylation | Public multi-tissue methylation resources, including skeletal muscle | [GTEx](https://gtexportal.org/home/downloads/egtex) |
| MethAgingDB | Harmonized methylation resources across human and mouse tissues | [Zenodo](https://zenodo.org/records/15714493) |

The official GSE268218 description includes tissue and differentiation measurements at 0 hours, 72 hours, 7 days and 10 days. Therefore, the earlier claim that only three timepoints exist should be re-examined: some strata may exist but fail eligibility criteria because of sample imbalance. ([ncbi.nlm.nih.gov](https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268218&utm_source=openai))

### Proposed analyses

Fit a repeated-measures model wherever donor identifiers permit:

\[
M_{ijt}=
\beta_0+
\beta_1 AgeGroup_i+
\beta_2 Time_t+
\beta_3(AgeGroup_i\times Time_t)+
u_i+\epsilon_{ijt}
\]

### Primary endpoint

The age-group-by-differentiation-time interaction for the original calcium-handling CpG panel.

### Secondary endpoints

- Regional ATP2A2 methylation.
- RYR1 methylation trajectory.
- SRL methylation stability.
- Reproducibility in eligible independent muscle methylation datasets.
- Enrichment relative to probe-density-matched background genes.

**Critical distinction:** Significant day-7 differences and nonsignificant baseline differences do not themselves establish a significant change over time. The interaction must be tested directly.

---

## 108DvJ — Direct NAD+ metabolomics and muscle resilience

**Proposed folder:** `108DvJ_NAD_direct_metabolomics`

### Background

`108CvH` identified a major limitation:

```text
bot_MISS[DIRECT_NAD_METABOLOMICS]
```

The previous NAD+ balance score was strongly influenced by PARP1 and PARP2 transcription, making its metabolic interpretation uncertain.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| Janssens et al., Nature Aging | Human skeletal-muscle metabolomics across age and physical-function groups | [Public source data](https://www.nature.com/articles/s43587-022-00174-3#Sec27) |
| Human sarcopenia study | NAD+ and mitochondrial measurements, published source data | [Nature Communications](https://www.nature.com/articles/s41467-019-13694-1) |
| GSE111017 | Complementary sarcopenia transcriptomics | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111017) |

The Janssens study provides downloadable metabolomics source-data files and comparisons involving young, normally active older, trained older and physically impaired older adults. ([nature.com](https://www.nature.com/articles/s43587-022-00174-3?utm_source=openai))

### Proposed analyses

Assess measured abundance of available metabolites, including:

- NAD+;
- NADH, where measured;
- Nicotinamide;
- NAD-related precursors;
- NAD-related degradation products;
- Relevant mitochondrial metabolites.

Compare:

- Young versus older adults.
- Trained versus normally active older adults.
- Physically impaired versus normally active older adults.

### Main research question

Does directly measured NAD+ abundance show the same age and functional-status pattern as the transcriptional NAD+ salvage and transport modules?

### Primary endpoint

Standardized difference in measured muscle NAD+ between physically impaired and normally active older adults.

### Interpretation ceiling

Cross-cohort agreement between metabolomics and transcriptomics is **triangulation**, not individual-level molecular correlation, unless verified sample-level matching is available.

This study could close one of the most important original mechanistic boundaries.

---

## 108DvK — Multi-population mitochondrial and NAD+ sarcopenia atlas

**Proposed folder:** `108DvK_sarcopenia_multi_population`

### Central hypothesis

Mitochondrial RNA maintenance, oxidative phosphorylation and NAD+ salvage exhibit reproducible associations with sarcopenia across geographically distinct older populations.

### Public datasets

| Cohort | Accession | Link |
|---|---|---|
| Hertfordshire Sarcopenia Study | GSE111006 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111006) |
| Jamaica Sarcopenia Study | GSE111010 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111010) |
| Singapore Sarcopenia Study | GSE111016 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111016) |
| Combined registry | GSE111017 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111017) |
| Independent validation | GSE167186 | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186) |

GSE111017 comprises three component studies with 119 samples in total. The component studies were sequenced at different times, supporting separate cohort-level analysis rather than naive pooling. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111017&utm_source=openai))

### Primary modules

- A09 — NAD salvage.
- A15 — MitoRNA maintenance.
- A16 — OXPHOS.
- A17 — Mitophagy.
- A19 — CCT.
- A22 — Calcium handling.

### Proposed analyses

1. Estimate sarcopenia-associated changes within each cohort.
2. Compare mitochondrial RNA maintenance before and after OXPHOS adjustment.
3. Evaluate the NAD salvage and mitochondrial transport components separately.
4. Conduct random-effects meta-analysis.
5. Assess between-cohort heterogeneity.
6. Validate against skeletal-muscle proteomics from `108DvB/C`.

### Primary endpoint

Whether A15 remains negatively associated with sarcopenia after OXPHOS adjustment across independent older-adult cohorts.

### Scientific contribution

This distinguishes changes associated with **chronological ageing** from those associated with **loss of physical function**.

---

# Part III — Translational regulation, senescence and chromatin architecture

## 108DvL — Independent ribosome-profiling validation of the hypusination bottleneck

**Proposed folder:** `108DvL_hypusination_riboseq_replication`

### Background

`108CvG` found:

- EIF5A translational efficiency change: approximately −1.70.
- DOHH: approximately −1.90.
- Increased lysosomal translation.
- Divergence between mRNA expression and ribosome footprints.

The original GSE42509 accession contains limited replication for the fully senescent condition.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GSE227766 | Parallel RNA-seq and Ribo-seq of cycling, quiescent and senescent human fibroblasts | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227766) |
| GSE42509 | Original transcription and translation reference | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42509) |

GSE227766 provides an especially strong independent follow-up because it contains parallel transcriptomic and ribosome-profiling measurements in multiple fibroblast states, including replicated observations. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227766&utm_source=openai))

### Proposed analyses

- Estimate differential translation using an assay-by-condition interaction.
- Test senescence versus quiescence separately from senescence versus proliferation.
- Compare coordinated transcriptional and translational changes.
- Evaluate reproducibility across the independent fibroblast models.
- Compare results against expression-matched background genes.

### Primary targets

`EIF5A`, `DHPS`, `DOHH`.

### Secondary targets

Lysosomal, autophagy-initiation and protein-quality-control modules.

### Primary endpoint

Replication of reduced relative translation of the original hypusination module.

### Interpretation ceiling

Ribosome profiling measures translation-associated activity. It does not directly quantify hypusinated eIF5A protein or autophagic flux.

---

## 108DvM — Temporal ordering of polyamine remodeling and senescence

**Proposed folder:** `108DvM_polyamine_temporal_ordering`

### Central hypothesis

The polyamine transcriptional changes identified in `108CvF` occur at different stages of replicative ageing rather than as a single coordinated transition.

### Public datasets

| Dataset | Description | Link |
|---|---|---|
| GSE41714 | Time-series replicative senescence in human fibroblasts | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41714) |
| GSE63577 | Fibroblast replicative ageing expression series | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63577) |
| GSE262856 | Multiple senescence contexts | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262856) |
| GSE268487 | Proliferating, quiescent and senescent reference | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487) |

GSE41714 provides a time-resolved dataset covering multiple reported stages of cellular senescence. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41714&utm_source=openai))

### Proposed analyses

Estimate transcriptional trajectories for:

1. Polyamine synthesis.
2. Polyamine degradation.
3. Hypusination.
4. Proliferation.
5. Mitochondrial maintenance.
6. Cellular senescence.

Use segmented regression and bootstrap uncertainty estimates where the number of independent observations supports them.

### Primary endpoint

Whether the estimated decline in the polyamine synthesis score precedes, coincides with or follows the decline in proliferation.

### Novel contribution

This extends the earlier static comparisons into a **temporal molecular atlas**.

Temporal precedence should not be interpreted as causation.

---

## 108DvN — Three-dimensional genome architecture and TPE-OLD

**Proposed folder:** `108DvN_TPEOLD_chromatin_architecture`

### Background

The previous programmes reported:

| Study | Finding |
|---|---|
| 108BvI | Significant 1–5 Mb chromosome-end enrichment |
| 108CvM | Relative expression difference +0.0419 log2 units |
| 108CvM | Chromosome-stratified permutation p = 0.021 |
| 108CvM | Mixed covariate-adjusted distance results |

Chromosomal distance alone cannot establish a telomere-dependent mechanism.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GSE268486 | Hi-C data associated with the original senescence study | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268486) |
| GSE268487 | Corresponding RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487) |
| GSE146585 | Independent senescence chromatin, accessibility and transcriptomic assays | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146585) |

The original chromatin study released its Hi-C, RNA-seq and long-read resources under GSE268486–GSE268488. The separate GSE146585 resource contains complementary functional-genomics assays. ([pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC12262444/pdf/?utm_source=openai#page=18))

### Proposed analyses

- Integrate chromosome-end distance with chromatin compartment annotations.
- Examine compartment changes during senescence.
- Test whether the original 1–5 Mb expression pattern remains after accounting for local chromatin architecture.
- Evaluate chromosome-arm consistency.
- Use spatially constrained permutation controls.
- Replicate the association in an independent senescence dataset.

### Primary endpoint

The residual chromosome-end-distance association after adjusting for local chromatin state and spatial correlation.

### Competing explanations

- Telomere-associated regulation.
- Broad chromatin compartment remodeling.
- Gene-density differences.
- Regional expression correlation.
- Chromosome-specific structural effects.

The study should explicitly distinguish these explanations rather than labeling every subtelomeric expression change as TPE-OLD.

---

## 108DvO — Repetitive-element expression and chromatin ageing

**Proposed folder:** `108DvO_repeat_expression_ageing`

### Background

`108CvN` investigated chromatin and inflammatory expression but did not directly measure repetitive-element transcription.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GSE109700 | Replicative and deep senescence transcriptomics | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109700) |
| GSE268487 | Senescence and quiescence RNA profiles | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487) |
| GSE113957 | Human chronological fibroblast ageing | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957) |
| GSE146585 | Independent chromatin-state reference | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146585) |

Public studies have previously examined repetitive-element expression using GSE113957, and GSE109700 includes early and deep senescence observations. ([pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC7412685/?utm_source=openai))

### Proposed analyses

- Compare aggregate repetitive-element expression across ageing and senescence states.
- Evaluate associations with chromatin-maintenance module abundance.
- Distinguish changes in repetitive transcription from changes in overall RNA abundance.
- Compare chronological ageing against replicative senescence.
- Assess sensitivity to sequencing-library and annotation differences.

### Primary endpoint

Association between aggregate repetitive-element transcription and the A29 chromatin-maintenance score.

### Interpretation ceiling

Repeat-associated RNA abundance does not establish genomic mobilization, insertion events or a causal mechanism of ageing.

---

# Part IV — Exceptional longevity and comparative evolution

## 108DvP — Single-cell immune architecture of exceptional human longevity

**Proposed folder:** `108DvP_supercentenarian_single_cell`

### Background

The original `108CvO` sorted-CD4 analysis is limited by small numbers of pooled samples.

The GEO documentation clarifies that GSE65515 combined 90 people per age category into three pools rather than providing individual-level sequencing from three independent persons per category. This matters for inference and meta-analysis. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65515&utm_source=openai))

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| RIKEN SC2018 | Seven supercentenarians and five controls, public count matrices | [RIKEN SC2018](http://gerg.gsc.riken.jp/SC2018/) |
| GSE157007 | Young, healthy older and frail PBMC single-cell study | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157007) |
| GSE275067 | Longitudinal healthy immune-cell ageing reference | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275067) |
| GSE65515 | Pooled sorted-CD4 reference | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65515) |

The RIKEN publication releases UMI counts and normalized expression matrices publicly. Individual sequencing reads require additional approval and should be excluded. GSE157007 additionally provides a public comparison involving healthy older and frail donors. ([pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883788/))

### Proposed analyses

1. Reproduce broad immune-cell composition differences at the donor level.
2. Separate changes in cell abundance from within-cell-type transcriptional changes.
3. Evaluate maintenance, mitochondrial and proteostasis modules across immune-cell populations.
4. Compare ordinary ageing, frailty and exceptional longevity.
5. Assess whether apparent exceptional-longevity signatures remain after age-distribution and cohort sensitivity analyses.

### Primary endpoint

Whether exceptional longevity is associated with a distinct distribution of molecular maintenance signatures within comparable immune-cell populations.

### Important statistical requirement

Tens of thousands of cells do not constitute tens of thousands of independent biological samples. The donor remains the primary unit of inference.

---

## 108DvQ — Corrected centenarian methylation and epigenetic-age architecture

**Proposed folder:** `108DvQ_centennial_methylation_validation`

### Background

This study must begin from the critical quarantine identified in `108CvO`.

The previous NFKB1 result must not be carried forward as a validated discovery.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GSE276957 | Public EPICv2 methylation profiles and processed beta values | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957) |
| MethAgingDB | 93 curated methylation datasets covering 11,474 profiles | [Zenodo](https://zenodo.org/records/15714493) |
| GSE65515 | Complementary sorted-CD4 epigenomic data | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65515) |

GSE276957 contains 25 deposited samples and publicly downloadable processed methylation beta values. Importantly, the research design involves centenarians and their offspring, meaning younger individuals should not automatically be labeled unrelated population controls. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957&utm_source=openai))

### Phase 1 — Mandatory metadata remediation

- Reconstruct the complete sample identifier crosswalk.
- Verify age from sample metadata.
- Verify offspring and other relationship labels.
- Confirm one-to-one methylation-column matching.
- Audit sex and technical-batch representation.
- Resolve the actual eligible group sizes from metadata rather than hard-coding them.

### Phase 2 — Corrected methylation analysis

- Re-evaluate the original 290 CpGs.
- Report unadjusted and adjusted estimates.
- Account for available leukocyte-composition information.
- Apply frozen multiple-testing correction.
- Retain the original NFKB1 finding as a quarantined historical result until independently resolved.

### Phase 3 — External age reference

Use compatible independent public blood methylation datasets to estimate ordinary age-associated methylation trajectories.

Investigate whether the centenarian observations depart from those trajectories, explicitly reporting extrapolation uncertainty.

### Primary endpoint

Reproducibility of the age-associated methylation contrasts after the sample-mapping correction.

A complete adjusted null would be a valid scientific result.

---

## 108DvR — Phylogenetically corrected mammalian longevity genomics

**Proposed folder:** `108DvR_mammalian_longevity_phylogenetics`

### Background

`108CvQ` found two particularly interesting nominal associations:

- A02 BER: p = 0.00388, FDR = 0.070.
- A13 Polyamine Degradation: p = 0.00467, FDR = 0.070.

Neither passed the declared FDR threshold.

The previous seven-species design was also underpowered for robust comparative inference.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| GSE43013 | Mammalian comparative RNA-seq study spanning liver, kidney and brain | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43013) |
| Original 33-species study | Comparative expression analyses and supplementary information | [Open-access publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC4406664/) |
| AnAge | Longevity and life-history traits | [AnAge](https://genomics.senescence.info/species/index.html) |
| GSE227359 | Original seven-species follow-up resource | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227359) |
| GSE75606 | Human, mouse and naked mole-rat comparison | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75606) |

The GSE43013-associated publication describes 33 mammals and reports depositing gene-expression and sequencing data for 143 biological samples. The exact number of usable species per tissue must be reconstructed from the deposited files rather than assuming complete coverage of all 33 species. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43013&utm_source=openai))

### Proposed analyses

1. Establish species-verified expression and life-history tables.
2. Restrict primary analysis to sufficiently conserved, comparable orthologues.
3. Use exact species matches rather than substituting another member of the same genus.
4. Analyze liver, kidney and brain separately.
5. Account for shared ancestry using phylogenetic generalized least squares.
6. Adjust for adult body mass.
7. Conduct leave-one-species-out and leave-one-clade-out sensitivity analysis.
8. Compare longevity associations against the human ageing directions from `108DvD–F`.

### Primary statistical model

\[
Expression_s=
\beta_0+
\beta_1\log_{10}(MLS_s)+
\beta_2\log_{10}(Mass_s)+
\epsilon_s
\]

where the residual covariance reflects the species phylogeny.

### Primary modules

- A02 — Base-excision repair.
- A13 — Polyamine degradation.

### Secondary modules

- A08 — Nuclear lamina.
- A15 — MitoRNA maintenance.
- A16 — OXPHOS.
- A19 — CCT.
- A20 — Proteasome.
- A29 — Chromatin maintenance.

### Decisive result

A positive BER association with longevity that survives phylogenetic adjustment, body-mass adjustment and clade exclusion would be substantially stronger evidence than the original seven-species association.

---

# Part V — Predictive modelling and integrated molecular resilience

## 108DvS — External transportability of transcriptomic ageing clocks

**Proposed folder:** `108DvS_transportable_ageing_clocks`

### Background

`108CvS` generated one of the most important negative findings of the entire programme.

| Model | Internal R² | External R² |
|---|---:|---:|
| Mean modules | 0.279 | −39.787 |
| Dispersion | 0.052 | −24.011 |
| Combined | 0.212 | −19.682 |

The new programme should not simply train a more complicated model. It should determine **why the previous clock failed to transfer**.

### Public datasets

| Dataset | Role | Link |
|---|---|---|
| GSE113957 | Discovery and training | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957) |
| GSE226189 | Previously evaluated external cohort | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226189) |
| GSE51518 | Longitudinal validation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51518) |
| GSE55118 | Independent microarray cohort | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55118) |
| GSE131938 | Independent age-group validation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131938) |
| GTEx | Cultured fibroblast age-bracket validation | [GTEx](https://gtexportal.org/home/datasets/) |

The independent healthy GESTALT cohort includes 82 individuals aged 22–89, while GSE51518 provides an opportunity for within-person validation rather than another exclusively cross-sectional benchmark. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226189&utm_source=openai))

### Proposed model registry

| Model | Features |
|---|---|
| D0 | Training-set median age |
| D1 | Original 12-module mean clock |
| D2 | Expanded 30-module mean clock |
| D3 | Within-sample pathway ranks |
| D4 | Within-sample gene-expression ratios |
| D5 | Proliferation-adjusted modules |
| D6 | Selected molecular imbalance features |
| D7 | Matched random gene modules |
| D8 | Regularized transcriptome-wide benchmark |
| D9 | Explicitly recalibrated cross-cohort model |

### Mandatory evaluation tracks

**Track A — Locked, zero-shot transfer**

No test-cohort label fitting or test-cohort-derived normalization.

**Track B — Unsupervised cohort adaptation**

Target-cohort distributional normalization is allowed but must be labeled separately from zero-shot validation.

**Track C — Supervised recalibration**

A designated calibration subset may be used, followed by evaluation on an untouched test subset.

**Track D — Longitudinal validation**

Test whether predicted age increases within the same person over time.

### Required metrics

- MAE.
- RMSE.
- R².
- Spearman correlation.
- Pearson correlation.
- Calibration intercept.
- Calibration slope.
- Age-stratified residuals.
- Directional accuracy for longitudinal ageing.

### HGPS correction

Compare held-out HGPS predictions against held-out healthy children of comparable chronological ages.

Do not interpret an age prediction near the adult training average as evidence of premature ageing without this control.

### Special implementation correction

In the supplied `108CvS` code, gene standardization occurs within the outer training fold but before the inner hyperparameter-validation splits.

For rigorous nested model selection, all data-derived feature preprocessing should also be refitted within each inner training fold.

Additionally, the previous internal and external models use different feature transformations. `108DvS` should evaluate the **same preprocessing pipeline** both internally and externally.

---

## 108DvT — Integrated molecular resilience atlas 3.0

**Proposed folder:** `108DvT_molecular_resilience_atlas_v3`

### Purpose

This is the flagship synthesis of the entire third-generation programme.

Instead of simply counting the number of nominally significant contrasts, construct an evidence atlas that distinguishes:

- Age-associated decline.
- Functional impairment.
- Exercise-associated preservation.
- Exceptional longevity.
- Protein-level confirmation.
- Metabolite-level confirmation.
- Evolutionary conservation.
- Independent reproducibility.

### Proposed 12 evidence axes

| Axis | Domain | Supporting studies |
|---|---|---|
| D01 | Cross-sectional human ageing | DvE/F |
| D02 | Within-person longitudinal ageing | DvD |
| D03 | Cell-type-resolved ageing | DvA/P |
| D04 | Protein abundance | DvB/C |
| D05 | Protein-complex imbalance | DvB/C |
| D06 | Sarcopenia and frailty | DvK |
| D07 | Chronic exercise adaptation | DvH |
| D08 | Direct metabolite abundance | DvJ |
| D09 | Translational regulation | DvL |
| D10 | Epigenetic and chromatin ageing | DvI/N/O/Q |
| D11 | Exceptional longevity | DvC/P/Q |
| D12 | Comparative mammalian longevity | DvR |

### Proposed evidence classification

| Grade | Definition |
|---|---|
| **A+ — Multi-omics convergence** | Independent replication across at least two cohorts and supporting evidence from at least two molecular measurement types, with appropriate multiplicity control |
| **A — Independently replicated** | Consistent and statistically supported results in at least two independent cohorts |
| **B — Context-specific** | Strong evidence within one tissue, cellular compartment or biological context |
| **C — Preliminary** | Single-cohort or nominal evidence awaiting replication |
| **D — Unsupported** | Adequately evaluated but statistically unsupported |
| **X — Discordant** | Reproducible opposing effects across contexts |
| **Q — Quarantined** | Invalid metadata, implementation or statistical analysis |
| **M — Missing** | Required measurements unavailable or insufficient |

### Candidate modules to prioritize

These are prospective research priorities, not predicted results.

| Candidate | Why it warrants further investigation |
|---|---|
| **A02 — BER** | Convergence between fibroblast ageing and comparative longevity |
| **A08 — Nuclear lamina** | Opposing tissue associations and exercise-related changes |
| **A09 — NAD salvage** | Strong muscle transcriptional association and direct metabolomics opportunity |
| **A14 — Hypusination** | RNA–translation discordance |
| **A15 — MitoRNA maintenance** | Persistent adjusted muscle decline |
| **A16 — OXPHOS** | Strongest multi-context signal in 108Cv |
| **A19 — CCT** | Directionally consistent decline across seven cohorts |
| **A20 — Proteasome** | Potential silent transcriptional uncoupling |
| **A22 — Calcium handling** | Gene-specific and methylation findings despite weak aggregate signal |
| **A28 — Cellular senescence** | Consistent cross-cohort increase but ambiguous exercise response |
| **A29 — Chromatin maintenance** | Potential connection to genomic architecture and repetitive transcription |

### Flagship output

```text
108DvT_MOLECULAR_RESILIENCE_ATLAS_V3.csv
```

Minimum recommended columns:

```text
module_id
module_name
tissue
cell_type
measurement_type
cohort_id
independent_donor_n
effect_size
effect_metric
ci_lower
ci_upper
p_value
q_value
replication_status
direction_concordance
heterogeneity_I2
longitudinal_support
proteomic_support
metabolomic_support
exercise_support
comparative_support
confounding_sensitivity
evidence_grade
mechanistic_ceiling
bot_MISS_status
```

A cohort appearing in several upstream studies should not receive multiple independent replication votes.

---

# 4. Highest-value newly identified public datasets

These are the resources I would prioritize downloading or staging first.

| Rank | Dataset | New scientific capability | Links |
|---:|---|---|---|
| 1 | **Human Muscle Ageing Cell Atlas** | Resolves myonuclear versus composition effects | [Download portal](https://www.muscleageingcellatlas.org/) |
| 2 | **PXD011967** | Direct protein-level validation of ageing imbalance | [Source tables](https://elifesciences.org/articles/49874) |
| 3 | **GSE51518** | Within-person longitudinal ageing | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE51518) |
| 4 | **GSE227766** | Independent replicated RNA/Ribo-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE227766) |
| 5 | **GTEx Adult** | Multi-organ ageing validation | [GTEx](https://gtexportal.org/home/datasets/) |
| 6 | **Janssens muscle metabolomics** | Direct NAD+ measurements | [Source data](https://www.nature.com/articles/s43587-022-00174-3) |
| 7 | **GSE111017** | Three-population sarcopenia validation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111017) |
| 8 | **PXD021652** | High-functioning octogenarian proteomics | [MassIVE](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195) |
| 9 | **GSE43013** | Expanded comparative mammalian longevity | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE43013) |
| 10 | **GSE28422** | Separation of acute and chronic exercise | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28422) |
| 11 | **GSE268486** | Three-dimensional genome architecture | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268486) |
| 12 | **GSE146585** | Independent chromatin and senescence multi-omics | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146585) |
| 13 | **GSE55118** | Low-passage ageing fibroblast validation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55118) |
| 14 | **GSE130973** | In-vivo skin single-cell ageing | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130973) |
| 15 | **MethAgingDB** | Independent methylation reference cohorts | [Zenodo](https://zenodo.org/records/15714493) |
| 16 | **RIKEN SC2018** | Supercentenarian single-cell count matrices | [Public data portal](http://gerg.gsc.riken.jp/SC2018/) |
| 17 | **GSE157007** | Single-cell ageing and frailty | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157007) |
| 18 | **Brain ageing atlas** | Multi-region single-nucleus external validation | [Zenodo](https://zenodo.org/records/17784771) |
| 19 | **GSE41714** | Temporal senescence trajectories | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41714) |
| 20 | **GSE129643** | Independent skeletal-muscle RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129643) |

---

# 5. Mandatory methodological upgrades from 108Cv

Before executing `108Dv`, I would implement the six previously identified corrections and the additional issues visible in the supplied notebook.

## 5.1 Additional audit findings

| ID | Issue identified in supplied implementation | Required 108Dv correction |
|---|---|---|
| D-A01 | Notebook depends on `__file__` and external `core_108cv` imports | Provide a genuinely self-contained notebook or installable package |
| D-A02 | Methylation and GRCh38 processed inputs are referenced without complete staging code | Include reproducible preparation steps for every required input |
| D-A03 | Inner-CV preprocessing is not completely nested | Refit all learned preprocessing within inner folds |
| D-A04 | Missing module values are silently replaced by zero in clock features | Preserve missingness and report coverage failures |
| D-A05 | Protein stoichiometry inferred from mRNA dispersion | Label transcriptional imbalance explicitly; validate using proteomics |
| D-A06 | Nonsignificant abundance classified as stable abundance | Require equivalence testing |
| D-A07 | Paired exercise correlation permutations use unrestricted sample shuffling | Preserve donor pairing during resampling |
| D-A08 | Some longitudinal GSE117525 contrasts are analyzed as unpaired | Reconstruct subject-level matching |
| D-A09 | Six expression marker scores labeled as deconvolution | Distinguish marker adjustment from cell-fraction estimation |
| D-A10 | Five synteny genes were evaluated despite not being included in the preceding Compara query | Distinguish unqueried genes from absent orthologues |
| D-A11 | Missing comparative annotations displayed as zero identity | Use explicit missing-value visualization |
| D-A12 | Some cross-species traits can fall back to another species from the same genus | Require exact taxonomic matching |
| D-A13 | Group ages are replaced by fixed numerical ages in meta-analysis | Use grouped-age models or sensitivity analyses |
| D-A14 | Atlas grades rely on nominal p-values and correlated evidence axes | Apply multiplicity correction and account for cohort reuse |
| D-A15 | Metadata and analysis success statements are partly hard-coded | Generate completion status from machine-verifiable execution records |
| D-A16 | Effectively unmeasured 72-hour methylation changes can be omitted from memory classification | Include all eligible timepoints |
| D-A17 | Partial-correlation p-values use ordinary residual Pearson inference | Account for degrees of freedom consumed by covariates |
| D-A18 | Small-sample correlation permutations can be unstable | Include exact tests where feasible and report uncertainty |
| D-A19 | HGPS identification differs between Parts 1 and 2 | Create one canonical metadata registry |
| D-A20 | Output checksums verify file consistency but do not prove input authenticity or scientific correctness | Separate provenance, execution, statistical and reproducibility verification |

## 5.2 Proposed governance contract

```yaml
PROGRAMME: EC-2026-108Dv
PROGRAMME_VERSION: 3.0.0
GOVERNANCE: ENTER-SIS_4.0

PUBLIC_DATA_ONLY: true
CONTROLLED_ACCESS_DATA: false
SYNTHETIC_BIOLOGICAL_OBSERVATIONS: false

BAR_INCREMENT: 0
MISSING_IS_ZERO: false
SILENT_IMPUTATION: false

PRIMARY_FDR_THRESHOLD: 0.05
PRIMARY_PERMUTATIONS: 10000
PRIMARY_BOOTSTRAPS: 2000

DONOR_LEVEL_INFERENCE: true
PAIRED_DESIGN_WHERE_APPLICABLE: true
PSEUDOREPLICATION_ALLOWED: false

FROZEN_DISCOVERY_MODULES: true
INDEPENDENT_REPLICATION_REQUIRED: true
COHORT_REUSE_TRACKING: true

NESTED_PREPROCESSING: true
LOCKED_EXTERNAL_VALIDATION: true
NEGATIVE_CONTROLS_REQUIRED: true

MECHANISTIC_CEILINGS_REQUIRED: true
NULL_RESULTS_RETAINED: true
QUARANTINED_RESULTS_EXCLUDED: true

SHA256_INPUT_MANIFEST: true
SHA256_OUTPUT_MANIFEST: true
ENVIRONMENT_LOCKFILE: true
EXECUTION_LEDGER: true
```

Permutation and bootstrap counts should be increased where the requested significance resolution requires it; exact enumeration should be preferred when practical.

---

# 6. Proposed execution roadmap

## Phase 1 — Independent validation and high-value discoveries

These studies should be executed first because they address important previous findings without necessarily requiring large raw-sequencing downloads.

| Order | Study | Computational burden |
|---:|---|---|
| 1 | 108DvD — Longitudinal fibroblast ageing | Low |
| 2 | 108DvE — BER replication | Low |
| 3 | 108DvL — Independent ribosome profiling | Low–Medium |
| 4 | 108DvJ — Direct NAD+ metabolomics | Low |
| 5 | 108DvK — Multi-population sarcopenia | Low–Medium |
| 6 | 108DvH — Exercise timescale separation | Low |
| 7 | 108DvQ — Corrected methylation | Medium |
| 8 | 108DvB — Protein-complex validation | Low–Medium using source tables |

## Phase 2 — Higher-resolution biological analysis

| Order | Study | Computational burden |
|---:|---|---|
| 9 | 108DvA — Muscle single-nucleus analysis | Medium–High |
| 10 | 108DvC — Octogenarian proteomics | Medium |
| 11 | 108DvF — GTEx multi-organ analysis | Medium–High |
| 12 | 108DvI — Epigenetic differentiation trajectories | Medium |
| 13 | 108DvM — Temporal polyamine analysis | Low |
| 14 | 108DvP — Exceptional longevity single-cell analysis | Medium–High |
| 15 | 108DvR — Comparative longevity | Medium–High |

## Phase 3 — Computationally intensive boundary closure

| Order | Study | Computational burden |
|---:|---|---|
| 16 | 108DvG — SRL exon-junction quantification | High |
| 17 | 108DvN — Three-dimensional chromatin architecture | High |
| 18 | 108DvO — Repetitive-element transcriptomics | High |
| 19 | 108DvS — Transportable ageing clocks | Medium |
| 20 | 108DvT — Integrated resilience atlas | Medium |

The computational classifications are planning estimates, not measured runtime benchmarks.

---

# 7. Proposed GitHub repository structure

I would extend the existing `enter-conjectures` repository while preserving the original 108Bv results as an immutable historical benchmark.

```text
enter-conjectures/
├── README.md
├── LICENSE
├── pyproject.toml
├── requirements.txt
├── environment.lock
│
├── docs/
│   ├── PROGRAMME_108Dv.md
│   ├── HYPOTHESES_108Dv.md
│   ├── STATISTICAL_ANALYSIS_PLAN.md
│   ├── DATASET_REGISTRY.md
│   ├── AUDIT_108Cv_to_108Dv.md
│   ├── GOVERNANCE_ENTER_SIS_4.md
│   └── MECHANISTIC_CEILINGS.md
│
├── registry/
│   ├── public_datasets.yaml
│   ├── sample_metadata.csv
│   ├── cohort_overlap.csv
│   ├── module_definitions.json
│   ├── gene_aliases.tsv
│   └── input_sha256.json
│
├── src/enter_conjectures/
│   ├── data_fetch_108dv.py
│   ├── metadata_validation.py
│   ├── harmonization.py
│   ├── statistics.py
│   ├── single_cell.py
│   ├── proteomics.py
│   ├── metabolomics.py
│   ├── methylation.py
│   ├── splicing.py
│   ├── comparative.py
│   ├── meta_analysis.py
│   ├── nested_validation.py
│   ├── evidence_grading.py
│   └── pipeline_108dv.py
│
├── studies/
│   ├── 108DvA_myonuclear_genome_maintenance/
│   ├── 108DvB_protein_complex_stoichiometry/
│   ├── 108DvC_octogenarian_proteomic_resilience/
│   ├── 108DvD_longitudinal_fibroblast_ageing/
│   ├── 108DvE_BER_cross_cohort_validation/
│   ├── 108DvF_GTEx_universal_ageing/
│   ├── 108DvG_SRL_exon_junction/
│   ├── 108DvH_exercise_temporal_reversal/
│   ├── 108DvI_calcium_epigenetic_trajectory/
│   ├── 108DvJ_NAD_direct_metabolomics/
│   ├── 108DvK_sarcopenia_multi_population/
│   ├── 108DvL_hypusination_riboseq_replication/
│   ├── 108DvM_polyamine_temporal_ordering/
│   ├── 108DvN_TPEOLD_chromatin_architecture/
│   ├── 108DvO_repeat_expression_ageing/
│   ├── 108DvP_supercentenarian_single_cell/
│   ├── 108DvQ_centennial_methylation_validation/
│   ├── 108DvR_mammalian_longevity_phylogenetics/
│   ├── 108DvS_transportable_ageing_clocks/
│   └── 108DvT_molecular_resilience_atlas_v3/
│
├── notebooks/
│   ├── Programme_108Dv_20Studies.ipynb
│   ├── Programme_108Dv_Lightweight.ipynb
│   └── Programme_108Dv_Validation.ipynb
│
├── results/
│   ├── 108Bv/
│   ├── 108Cv/
│   └── 108Dv/
│       ├── tables/
│       ├── figures/
│       ├── validation/
│       ├── EC2026_108Dv_MASTER_SUMMARY.json
│       ├── EC2026_108Dv_MASTER_REPORT.md
│       ├── EC2026_108Dv_BOUNDARY_LEDGER.csv
│       └── SHA256_MANIFEST.json
│
└── tests/
    ├── test_metadata.py
    ├── test_missingness.py
    ├── test_pairing.py
    ├── test_statistics.py
    ├── test_module_coverage.py
    ├── test_leakage.py
    ├── test_evidence_grading.py
    └── test_reproducibility.py
```

---

# 8. Prospective scientific value and prioritization

The following are **subjective research-planning scores**, not empirical findings, probabilities of success or independently established assessments of novelty.

| Study | Novelty /100 | Potential impact /100 | Feasibility /100 |
|---|---:|---:|---:|
| 108DvA — Myonuclear genome maintenance | 91 | 94 | 85 |
| 108DvB — Protein stoichiometry | 94 | 95 | 88 |
| 108DvC — Octogenarian resilience | 87 | 91 | 84 |
| 108DvD — Longitudinal ageing | 83 | 93 | 95 |
| 108DvE — BER replication | 84 | 94 | 94 |
| 108DvF — Multi-organ universality | 82 | 94 | 88 |
| 108DvG — SRL splicing | 90 | 82 | 70 |
| 108DvH — Exercise temporal reversal | 82 | 88 | 95 |
| 108DvI — Calcium epigenetic trajectories | 86 | 85 | 88 |
| 108DvJ — NAD+ metabolomics | 77 | 91 | 94 |
| 108DvK — Sarcopenia replication | 79 | 90 | 94 |
| 108DvL — Hypusination translation | 91 | 91 | 92 |
| 108DvM — Polyamine temporal ordering | 83 | 81 | 92 |
| 108DvN — TPE-OLD architecture | 92 | 88 | 70 |
| 108DvO — Repeat expression | 78 | 85 | 74 |
| 108DvP — Exceptional longevity | 81 | 89 | 81 |
| 108DvQ — Centenarian methylation | 74 | 84 | 90 |
| 108DvR — Comparative longevity | 88 | 94 | 78 |
| 108DvS — Transportability | 86 | 93 | 92 |
| 108DvT — Resilience atlas | 91 | 96 | 85 |

---

# 9. Potential publication architecture

Rather than producing one extremely broad manuscript covering 20 heterogeneous studies, I would organize the programme into five coherent potential publications.

## Paper 1 — Molecular stoichiometric imbalance in human ageing

**Studies:** 108DvA, 108DvB, 108DvC, 108DvK.

**Proposed title:**

> Beyond Differential Abundance: Transcriptomic and Proteomic Coordination of Macromolecular Complexes in Human Muscle Ageing and Physical Resilience

Central novelty: investigating whether complex imbalance carries biological information not captured by mean abundance.

## Paper 2 — Genome maintenance and longevity

**Studies:** 108DvD, 108DvE, 108DvF, 108DvR.

**Proposed title:**

> Separating Proliferation from Ageing: Longitudinal, Multi-Tissue and Comparative Evidence for Selective Genome-Maintenance Vulnerability

Central novelty: distinguishing intrinsic ageing associations from proliferation and tissue-composition changes, with comparative-longevity validation.

## Paper 3 — Bioenergetic and calcium-handling resilience

**Studies:** 108DvG, 108DvH, 108DvI, 108DvJ, 108DvK.

**Proposed title:**

> Multi-Omic Dissection of Mitochondrial, NAD-Metabolic and Calcium-Handling Adaptations in Human Skeletal Muscle Ageing

Central novelty: integration of isoform usage, methylation, direct metabolites, protein abundance and exercise timescales.

## Paper 4 — Translational and chromatin remodeling during senescence

**Studies:** 108DvL, 108DvM, 108DvN, 108DvO.

**Proposed title:**

> Temporal and Multi-Omic Resolution of Translational and Chromatin Remodeling during Human Cellular Senescence

Central novelty: independent translation analysis and discrimination between chromosome-end effects and broader chromatin remodeling.

## Paper 5 — Measuring molecular resilience beyond chronological age

**Studies:** 108DvP, 108DvQ, 108DvS, 108DvT.

**Proposed title:**

> Beyond Chronological Age Prediction: An Externally Evaluated Multi-Omic Framework for Human Molecular Resilience and Exceptional Longevity

Central novelty: separating age prediction, functional preservation and exceptional longevity, including negative transfer results.

---

# 10. My strongest recommendations

If computational resources are limited, I would prioritize these **six studies above all others**:

| Rank | Study | Reason |
|---:|---|---|
| **1** | **108DvB** | Determines whether silent uncoupling survives direct protein measurement |
| **2** | **108DvD** | Tests whether previous cross-sectional ageing findings occur within the same individuals |
| **3** | **108DvA** | Resolves the principal biological ambiguity in the muscle genome-maintenance inversion |
| **4** | **108DvL** | Provides an independent, replicated test of the EIF5A translational finding |
| **5** | **108DvE + 108DvR** | Tests the promising BER hypothesis across independent human and evolutionary evidence |
| **6** | **108DvJ** | Replaces a potentially misleading transcriptional NAD+ proxy with measured metabolites |

The most important conceptual advance for `108Dv` would be to investigate whether **molecular resilience is better characterized by preservation of coordinated biological systems than by the ability to predict chronological age**.

Your `108CvS` finding that adding dispersion worsened age prediction does not invalidate molecular imbalance as a biological phenomenon. It instead motivates a more interesting question: does imbalance distinguish individuals of similar chronological age who differ substantially in physical function, frailty, or molecular preservation?

That question is directly testable with the public proteomic, longitudinal, single-cell and metabolomic datasets identified above.