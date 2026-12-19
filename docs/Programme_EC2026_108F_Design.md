# Programme EC-2026 — Study Suite 108F
## Public-Data Translational Genomics of Ageing, Longevity and Gerotherapeutic Targets

**Proposed studies: `108FvA`–`108FvT` (20 studies)**  
**Scope:** Computational bioinformatics, comparative transcriptomics, proteomics, single-cell genomics, epigenomics, pharmacogenomics and human intervention-data reanalysis.

I would position **108F as the translational validation layer** of `enter-conjectures`, rather than simply extending the number of ageing-associated pathways examined.

- **108B:** Initial biological conjecture testing and methodological remediation.
- **108C:** Mechanistic refinement, pathway prioritization and identification of candidate therapeutic axes.
- **108F:** Independent replication, orthogonal molecular validation, cell-type resolution, human intervention analysis and therapeutic hypothesis falsification.

The central question should now be:

> Which ageing-associated molecular signatures survive independent human cohorts, different measurement technologies, cell-composition correction and comparison against actual human intervention data?

I found the public GitHub repository, although the README exposed through the accessible version contains the 108B registry rather than the full 108C registry. I therefore treat your supplied 108C results as the working evidence base, rather than claiming to have independently reproduced them. ([github.com](https://github.com/cheungngo/enter-conjectures))

All studies below are designed around **publicly accessible datasets**, without requiring new biological samples, animal experiments, private clinical records or controlled-access individual-level genomic data.

---

# 1. Executive study registry

| Study ID | Proposed study | Primary axis | Data modality | Priority |
|---|---|---|---|---|
| **108FvA** | ATP synthase protein stoichiometry in human muscle ageing | Mitochondria | Proteomics | **P0** |
| **108FvB** | Mitochondrial preservation in exceptionally fit octogenarians | Mitochondria | Clinical proteomics | **P0** |
| **108FvC** | Fiber-type-specific mitochondrial ageing | Mitochondria | Single-fiber proteomics | **P0** |
| **108FvD** | Cell-resolved ageing of the mitochondrial maintenance network | Mitochondria | scRNA/snRNA-seq | **P0** |
| **108FvE** | Metformin versus exercise molecular adaptation | Pharmacogenomics | Randomized human trial RNA-seq | **P0** |
| **108FvF** | Tissue-specific metformin response in older humans | Pharmacogenomics | Crossover trial transcriptomics | **P0** |
| **108FvG** | Nuclear lamina and nuclear pore protein ageing | Nuclear architecture | Proteomics | **P0** |
| **108FvH** | Direct LINE-1 and repetitive-element expression during senescence | Chromatin | Repeat-aware RNA-seq | **P0** |
| **108FvI** | Three-dimensional chromatin organization and senescence | Chromatin | Hi-C / RNA-seq | **P1** |
| **108FvJ** | Centenarian checkpoint signatures at single-cell resolution | Immunosenescence | scRNA-seq | **P0** |
| **108FvK** | Independent supercentenarian DNA methylation replication | Immunosenescence | EWAS | **P0** |
| **108FvL** | Exceptional longevity versus ordinary immune ageing | Immunosenescence | Single-cell meta-analysis | **P1** |
| **108FvM** | eIF5A-dependent translational regulation of lysosomal genes | Polyamine/autophagy | Ribo-seq | **P0** |
| **108FvN** | Senescence-trigger specificity of polyamine metabolism | Polyamine/autophagy | Multi-cohort RNA-seq | **P1** |
| **108FvO** | SRL alternative splicing in human exercise training | Calcium handling | Junction-level RNA-seq | **P0** |
| **108FvP** | Sarcoplasmic-reticulum calcium-handling proteome | Calcium handling | Proteomics | **P0** |
| **108FvQ** | Independent replication of exercise-reversible ageing modules | Exercise biology | Transcriptomics | **P0** |
| **108FvR** | Muscle biological-age signatures versus physical function | Translational biomarkers | Clinical multi-omics | **P1** |
| **108FvS** | Cross-modal therapeutic target evidence atlas | All five axes | Integrated multi-omics | **P1** |
| **108FvT** | Independent falsification and final gerotherapeutic evidence ranking | All five axes | Meta-analysis | **P0** |

**Priority definitions**

- **P0:** Directly resolves an important uncertainty or missing endpoint from 108B/108C.
- **P1:** Mechanistic expansion or integration that depends partly on other 108F results.

---

# 2. Axis I — Mitochondrial stoichiometry and bioenergetics

## 108FvA — ATP synthase protein stoichiometry in human skeletal muscle ageing

**Extends:** `108CvB`, `108CvI`, `108CvT`, `108BvG`

### Scientific question

Does the reported transcriptional collapse of ATP synthase subunit coordination correspond to a measurable imbalance in protein abundance?

This is arguably the most important immediate follow-up to the mitochondrial findings.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| `PXD011967` | Human skeletal-muscle ageing proteomics across adulthood | [PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD011967) |
| `PXD006182` | Young and older human single-muscle-fiber proteomics | [PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD006182) |
| `PXD021652` | High-functioning octogenarians and matched controls | [MassIVE](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195) |
| Source tables | Published age-associated muscle protein measurements | [eLife source data](https://elifesciences.org/articles/49874) |

These resources provide complementary evidence from bulk muscle, individual muscle fibers and exceptionally high-functioning older adults. ([elifesciences.org](https://elifesciences.org/articles/49874?utm_source=openai))

### Primary analysis

Construct separate abundance and coordination scores for:

- Complex I
- Complex II
- Complex III
- Complex IV
- Complex V / ATP synthase
- Mitochondrial ribosome
- Mitochondrial import machinery
- Mitochondrial protein quality control

Distinguish:

1. General loss of mitochondrial content.
2. Selective reduction in ATP synthase abundance.
3. Disproportionate loss of particular subunits.
4. Increased residual dispersion among complex members.
5. Fiber-type-dependent effects.

### Primary endpoint

Age-associated change in ATP synthase protein-level imbalance after accounting for overall mitochondrial protein abundance.

### Decision rule

- **Support:** Concordant protein-level imbalance across independent datasets.
- **Partial support:** ATP synthase abundance declines without increased imbalance.
- **Deprioritize:** Transcriptional imbalance is absent at the protein level.
- **Unresolved:** Insufficient quantified subunits.

### Mechanistic ceiling

Protein abundance ratios do not establish physical supercomplex assembly, ATP synthesis rate, membrane potential or cardiolipin integrity.

---

## 108FvB — Mitochondrial preservation in exceptionally fit octogenarians

**Extends:** `108CvI`, `108CvT`

### Scientific question

Are the molecular abnormalities identified in ordinary muscle ageing attenuated in exceptionally high-functioning older humans?

### Primary dataset

**[PXD021652 / MSV000086195 — Skeletal Muscle Proteomics of High Functioning Octogenarians](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195)**

This public dataset contains:

- 15 octogenarian world-class track-and-field masters athletes.
- 14 age- and sex-matched non-athletes.
- Approximately 6,000 quantified proteins.
- Associated assessments of muscle function and mitochondrial health in the original study. ([massive.ucsd.edu](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195&utm_source=openai))

### Primary analysis

Transfer the frozen 108C ageing modules to the protein-level dataset.

Compare:

| Module | Proposed question |
|---|---|
| `A16_OXPHOS` | Is abundance preserved in masters athletes? |
| `ATP_Synthase` | Is subunit balance preserved? |
| `A08_Nuclear_Lamina` | Does the ageing-associated signature differ? |
| `MitoRNA_Maintenance` | Is the effect independent of mitochondrial content? |
| `Lysosomal_TFEB` | Is the protein-level signature preserved? |
| `Spliceosome_Core` | Does the biomarker distinguish functional ageing? |
| `CCT_TRiC` | Does the previous null replicate? |

### Novel endpoint

**Exceptional-function concordance:** whether a module altered during ordinary ageing shows the opposite association in exceptionally fit individuals of advanced age.

Do not interpret this cross-sectional association as evidence that exercise caused the difference.

---

## 108FvC — Fiber-type-specific mitochondrial ageing

**Extends:** `108CvB`, `108CvR`

### Public dataset

**[PXD006182 — Single Muscle Fiber Proteomics Reveals Fiber-Type-Specific Features of Human Muscle Aging](https://www.ebi.ac.uk/pride/archive/projects/PXD006182)**

The original study identified divergent age-associated metabolic and protein-quality-control changes between slow and fast skeletal muscle fibers. ([proteomecentral.proteomexchange.org](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD006182-3&test=no&utm_source=openai))

### Scientific question

Is the apparent mitochondrial stoichiometric collapse a universal myofiber phenomenon or predominantly associated with fast-fiber ageing?

### Comparisons

- Young versus older slow fibers.
- Young versus older fast fibers.
- Age-by-fiber-type interaction.
- Mitochondrial abundance versus residual subunit imbalance.
- Calcium-handling proteins as secondary endpoints.

### Critical statistical requirement

Treat individual humans as the biological replicates.

Multiple fibers collected from one donor must not be treated as independent participants.

### Translational significance

A fiber-specific result would substantially refine the interpretation of bulk-muscle ageing and sarcopenia biomarkers.

---

## 108FvD — Single-cell localization of mitochondrial ageing

**Extends:** `108CvR`, `108CvT`, `108BvJ`

### Public datasets

| Dataset | Link |
|---|---|
| Human Skeletal Muscle Aging Atlas | [Official download portal](https://www.muscleageingcellatlas.org/) |
| `E-MTAB-13874` | [BioStudies / ArrayExpress](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13874) |
| `GSE167186` | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186) |
| `GSE143704` | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143704) |
| Public human muscle single-cell dataset | [Dryad](https://doi.org/10.7272/Q65X273X) |

The atlas provides downloadable processed single-cell and single-nucleus data, including a newly generated human cohort of eight younger and nine older adults. ([nature.com](https://www.nature.com/articles/s43587-024-00613-3?utm_source=openai))

### Scientific question

Which cells are actually responsible for the ageing signatures observed in bulk skeletal muscle?

### Cell populations

- Type I myonuclei
- Type II myonuclei
- Muscle satellite cells
- Fibro-adipogenic progenitors
- Endothelial cells
- Pericytes
- Macrophages
- Other immune populations

### Primary analysis

Use donor-level pseudobulk profiles for each cell population.

Separate:

- Cell-intrinsic expression differences.
- Age-related population abundance changes.
- Differences between single-cell and single-nucleus technologies.
- Changes driven primarily by infiltrating immune or stromal populations.

### Expected deliverable

A matrix of:

```text
Ageing module × Cell type × Cohort × Effect size × FDR
```

### Important caveat

Mitochondrially encoded transcripts are not captured equivalently by single-nucleus and whole-cell RNA sequencing. Nuclear-encoded OXPHOS modules should therefore be evaluated separately.

---

# 3. Axis II — Human pharmacogenomics and intervention validation

These studies are particularly valuable because they move beyond computational predictions of drug activity and use existing human intervention datasets.

## 108FvE — Does metformin reproduce or antagonize exercise-associated molecular adaptations?

**Extends:** `108CvI`, `108CvT`

### Primary dataset

**[GSE157585 — Metformin Alters Skeletal Muscle Transcriptome Adaptations to Resistance Training in Older Adults](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157585)**

The MASTERS study was a randomized, controlled, double-blind human trial comparing metformin and placebo during 14 weeks of progressive resistance training in adults aged 65 years and older. The associated clinical publication reported attenuation of muscle hypertrophy with metformin. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157585&utm_source=openai))

### Scientific question

Does metformin reinforce the same ageing-associated molecular changes that exercise reverses, or does it attenuate some beneficial adaptations?

### Prespecified modules

- `A16_OXPHOS`
- `ATP_Synthase`
- `A08_Nuclear_Lamina`
- `MitoRNA_Maintenance`
- `Lysosomal_TFEB`
- `SR_Calcium`
- `NAD_Balance`
- `Spliceosome_Core`

### Primary statistical contrast

\[
\Delta_{\mathrm{interaction}}
=
(\mathrm{Post}-\mathrm{Pre})_{\mathrm{Metformin}}
-
(\mathrm{Post}-\mathrm{Pre})_{\mathrm{Placebo}}
\]

Use paired donor information wherever available.

### Classification

| Classification | Interpretation |
|---|---|
| Concordant enhancement | Larger exercise-associated molecular change |
| Attenuation | Smaller exercise-associated molecular change |
| Opposite response | Molecular changes in opposing directions |
| No supported interaction | Insufficient evidence of differential response |

### Why this matters

This study can directly challenge the assumption that a compound associated with longevity biology necessarily reproduces the molecular benefits of exercise.

It should be considered a **falsification study**, not an exercise-mimetic confirmation exercise.

---

## 108FvF — Tissue-specific metformin pharmacogenomics

**Extends:** `108CvR`, `108CvH`, `108CvT`

### Primary dataset

**[GSE107894 — Metformin Regulates Metabolic and Non-Metabolic Pathways in Skeletal Muscle and Subcutaneous Adipose Tissues of Older Adults](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107894)**

The MILES study includes 14 older participants in a randomized, double-blind, placebo-controlled crossover design, with six weeks each of metformin and placebo exposure. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107894&utm_source=openai))

### Comparisons

1. Metformin versus placebo in skeletal muscle.
2. Metformin versus placebo in adipose tissue.
3. Tissue-by-treatment interaction.
4. Concordance with the original 108C ageing modules.
5. Concordance with the MASTERS intervention results.

### Primary question

Does the same pharmacological exposure produce consistent or divergent molecular signatures in different ageing tissues?

### Special methodological safeguards

- Retain within-person pairing.
- Account for treatment period and sequence when available.
- Do not treat muscle and adipose samples from one individual as independent participants.
- Do not infer whole-body longevity effects from short-term transcriptional changes.

---

# 4. Axis III — Nuclear lamina, chromatin architecture and repetitive elements

## 108FvG — Nuclear lamina and nuclear pore proteomic validation

**Extends:** `108CvN`, `108CvS`, `108CvT`

### Public datasets

- [PXD011967 — Human muscle ageing proteomics](https://www.ebi.ac.uk/pride/archive/projects/PXD011967)
- [PXD021652 — High-functioning octogenarians](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195)
- [PXD006182 — Single-fiber ageing proteomics](https://www.ebi.ac.uk/pride/archive/projects/PXD006182)

The octogenarian dataset is especially relevant because the original investigators identified differences involving nuclear pore and pre-RNA processing proteins. ([massive.ucsd.edu](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195&utm_source=openai))

### Prespecified molecular groups

| Group | Representative genes |
|---|---|
| Nuclear lamina | `LMNA`, `LMNB1`, `LMNB2` |
| Nuclear envelope | `EMD`, `LBR`, `LEMD2` |
| LINC complex | `SUN1`, `SUN2`, `SYNE1`, `SYNE2` |
| Nuclear pore | `NUP93`, `NUP107`, `NUP153`, `NUP205`, `NUP210` |
| Nuclear transport | `RAN`, `RANBP1`, `XPO1`, `KPNA2` |

### Primary endpoints

- Lamina protein abundance.
- Nuclear pore protein abundance.
- Lamina–pore relative abundance.
- Associations with chronological age.
- Associations with exceptional physical function.
- Concordance between transcriptional and protein-level directionality.

### Mechanistic ceiling

Conventional proteomics does not necessarily distinguish lamin A from progerin or establish nuclear-envelope structural integrity. Isoform-specific conclusions require appropriate unique peptide evidence.

---

## 108FvH — Direct LINE-1 and repetitive-element expression in human senescence

**Extends:** `108CvN`, `108CvS`

**Resolves:** The missing direct transposable-element expression endpoint.

### Public datasets

| Dataset | Biological context | Link |
|---|---|---|
| `GSE109700` | Proliferating, early-senescent and late-senescent LF1 fibroblasts | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109700) |
| `GSE268487` | Proliferating, quiescent and replicatively senescent fibroblasts | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487) |
| `GSE63577` | Replicative senescence across fibroblast strains | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63577) |

`GSE109700` was specifically generated to investigate LINE-1 derepression during cellular senescence. Its RNA-seq data have also been used for detailed repeat-element expression analyses. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109700&utm_source=openai))

### Scientific question

Does deterioration of the nuclear-lamina transcriptional signature coincide with measurable repetitive-element RNA accumulation?

### Primary measurements

- LINE-1 family-level RNA abundance.
- Alu family-level RNA abundance.
- Endogenous retroviral transcript abundance.
- Nuclear-lamina module expression.
- Heterochromatin-associated expression signatures.
- Early versus late senescence differences.

### Essential methodological distinctions

Separate:

1. Repeat-associated RNA reads.
2. Reads attributable to host-gene transcription through repetitive sequences.
3. Ambiguously mapped repeat reads.
4. Evidence consistent with autonomous repeat transcription.

### Primary falsification test

Determine whether the apparent association remains after accounting for replicative arrest and quiescence.

### Mechanistic ceiling

Repeat RNA abundance does **not** demonstrate retrotransposition, reverse-transcriptase activity, genomic insertion events or causal activation of inflammatory signaling.

---

## 108FvI — Three-dimensional chromatin reorganization versus transcriptional ageing

**Extends:** `108BvI`, `108CvN`, `108CvS`

### Public resources

- [GSE268487 — RNA-seq](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487)
- [Associated study and linked sequencing datasets](https://pubmed.ncbi.nlm.nih.gov/40666907/)
- [NCBI GEO search for associated Hi-C datasets](https://www.ncbi.nlm.nih.gov/gds/?term=40666907)

The originating study generated high-resolution Hi-C maps alongside transcriptomic and long-read DNA sequencing measurements in human fibroblast senescence. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487&utm_source=openai))

### Scientific question

Are ageing-associated maintenance genes disproportionately located in genomic regions undergoing chromatin compartment or contact changes?

### Proposed analyses

- A/B compartment membership.
- Compartment switching.
- Chromatin-loop-associated differential expression.
- Subtelomeric versus chromosome-interior effects.
- Nuclear-lamina-associated gene-set enrichment.
- Concordance with the 108BvI TPE-OLD findings.

### Specific additional hypothesis

The previous 1–5 Mb subtelomeric signal may reflect broader regional chromatin remodeling rather than a strictly telomere-specific mechanism.

### Required negative controls

- Chromosome-matched regions.
- Gene-density-matched regions.
- Expression-matched genes.
- Randomized genomic intervals.
- Exclusion of poorly mappable genomic regions.

**Access rule:** Run Hi-C analyses only after confirming that the specific associated contact matrices or underlying reads are publicly downloadable. Otherwise emit a typed missing-data result.

---

# 5. Axis IV — Centenarian immune calibration

## 108FvJ — Single-cell replication of centenarian immune-checkpoint signatures

**Extends:** `108BvD`, `108CvO`

### Public datasets

| Dataset | Description | Link |
|---|---|---|
| RIKEN SC2018 | Original supercentenarian PBMC single-cell expression dataset | [RIKEN](http://gerg.gsc.riken.jp/SC2018/) |
| OUKA 104062 | Processed single-cell data from supercentenarians, centenarians and controls | [Osaka University archive](https://ir.library.osaka-u.ac.jp/repo/ouka/all/104062/) |
| `GSE276957` | Centenarian and offspring EPICv2 methylation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957) |

The original Japanese study included seven supercentenarians and five controls. An additional 2026 resource provides freely accessible processed single-cell matrices through Osaka University, although its underlying raw sequencing data are controlled-access and should not be used in this programme. ([pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC6883788/pdf/?utm_source=openai#page=2))

### Scientific question

Do the reported centenarian methylation differences correspond to within-cell-type transcriptional differences, or are they primarily explained by different immune-cell proportions?

### Prespecified panel

| Biological category | Genes |
|---|---|
| Checkpoint-associated markers | `PDCD1`, `LAG3`, `TIGIT`, `CTLA4` |
| Naive T-cell identity | `TCF7`, `LEF1`, `CCR7`, `IL7R`, `CD28` |
| NF-κB-associated markers | `NFKB1`, `NFKBIA`, `RELA` |
| Differentiation markers | `CD27`, `KLRG1`, `B3GAT1` |

### Primary analysis

- Donor-level pseudobulk comparisons.
- Separate CD4 and CD8 populations.
- Separate naive, memory and differentiated populations where supported.
- Compare within-population effects against compositional effects.
- Report the proportion of donors with measurable expression.

### Critical interpretation

Even concordant DNA methylation and RNA expression findings would not establish whether checkpoint agonism, antagonism or another intervention direction would be beneficial.

That therapeutic direction should remain unresolved without functional evidence.

---

## 108FvK — Independent Japanese supercentenarian epigenome replication

**Extends:** `108CvO`

### Primary dataset

**[Epigenetic Profile of Japanese Supercentenarians — Public EWAS and mQTL Results](https://data.mendeley.com/datasets/cg475bbzmf/1)**

This resource includes published epigenome-wide association results, methylation quantitative-trait-locus results and lists of relevant CpG sites. ([data.mendeley.com](https://data.mendeley.com/datasets/cg475bbzmf/1?utm_source=openai))

### Discovery dataset

[GSE276957 — Centenarian EPICv2 methylation](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957)

### Scientific question

Do the exact checkpoint-associated CpG sites discovered in 108CvO replicate across a geographically and ancestrally distinct exceptional-longevity population?

### Analysis hierarchy

1. Exact CpG-ID replication.
2. Same genomic region replication.
3. Same regulatory annotation replication.
4. Same-gene replication.
5. Pathway-level replication.

These evidence levels must not be treated as interchangeable.

### Primary panel

- `PDCD1`
- `LAG3`
- `NFKB1`
- `TCF7`
- `CD28`
- `IL7R`

### Critical caveat

The Japanese resource provides summary-level results. Individual-level deconvolution or covariate adjustment cannot be rerun unless those inputs are independently public.

An absent EPICv2-specific probe should be classified as:

```text
bot_MISS[CPG_NOT_PRESENT_ON_REPLICATION_PLATFORM]
```

Not as failed replication.

---

## 108FvL — Exceptional longevity versus ordinary immune ageing

**Extends:** `108CvO`, `108CvR`

### Public resources

- [Osaka University processed single-cell longevity data](https://ir.library.osaka-u.ac.jp/repo/ouka/all/104062/)
- [RIKEN supercentenarian PBMC profiles](http://gerg.gsc.riken.jp/SC2018/)
- [GSE65515 — Age-stratified CD4 T-cell profiles](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65515)
- [Karagiannis et al. multi-cohort longevity study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10114155/)

The Karagiannis study combined seven newly profiled centenarians with additional publicly available single-cell ageing and longevity resources. This also creates an important donor-overlap issue for meta-analysis. ([pmc.ncbi.nlm.nih.gov](https://pmc.ncbi.nlm.nih.gov/articles/PMC10114155/?utm_source=openai))

### Scientific question

Are centenarian immune signatures:

- A continuation of ordinary ageing?
- A reversal of ordinary ageing?
- A distinct exceptional-longevity phenotype?
- Predominantly a consequence of cellular redistribution?

### Proposed classification

| Class | Ordinary ageing | Exceptional longevity |
|---|---|---|
| Accelerated | Increases | Further increases |
| Preserved | Declines | Relatively maintained |
| Reversed | Increases | Decreases |
| Longevity-specific | Minimal change | Distinct change |
| Composition-dependent | Bulk change | No comparable within-cell change |

### Key deliverable

A cell-type-resolved **exceptional-longevity residual atlas**, with overlapping donors and reused source datasets identified explicitly.

---

# 6. Axis V — Polyamine, eIF5A and lysosomal autophagy

## 108FvM — eIF5A-dependent translation of lysosomal and autophagy-associated genes

**Extends:** `108CvF`, `108CvG`, `108BvE`

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| `GSE132007` | Human eIF5A/DOHH perturbation ribosome profiling | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132007) |
| `GSE132008` | Matched RNA sequencing | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132008) |
| `GSE145722` | Human eIF5A-associated ribosome collision profiling | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145722) |

The first two datasets provide complementary ribosome profiling and RNA sequencing from the same human-cell experimental study. Its design includes six biological samples across the principal conditions. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132007&utm_source=openai))

### Scientific question

Is the previously observed hypusination–lysosomal association accompanied by selective differences in the translational behavior of lysosomal and autophagy-associated transcripts?

### Prespecified transcript groups

| Module | Representative genes |
|---|---|
| TFEB network | `TFEB`, `TFE3`, `MITF` |
| Lysosomal machinery | `LAMP1`, `LAMP2`, `CTSB`, `CTSD`, `MCOLN1` |
| Autophagosome | `ATG5`, `ATG7`, `BECN1`, `MAP1LC3B` |
| Selective autophagy | `SQSTM1`, `OPTN`, `NBR1` |
| Hypusination | `EIF5A`, `DHPS`, `DOHH` |

### Primary analysis

Evaluate the interaction between assay type and experimental condition rather than relying exclusively on simple ribosome-footprint-to-RNA ratios.

Compare:

- Changes in transcript abundance.
- Changes in ribosome occupancy.
- Relative translation-associated changes.
- Gene-set specificity against expression-matched controls.

### Key falsification criterion

If lysosomal gene changes are indistinguishable from general translation disruption, downgrade the hypothesis of selective TFEB-network regulation.

### Mechanistic ceiling

These datasets originate from human cancer-derived cells, not aged primary human tissue. Ribosome occupancy can also reflect pausing rather than productive protein synthesis.

If `GSE132007/8` was already used in 108CvG, this is a **secondary mechanistic analysis**, not independent replication.

---

## 108FvN — Senescence-trigger and fibroblast-line specificity of polyamine metabolism

**Extends:** `108BvE`, `108CvF`

### Public datasets

- [GSE63577 — Multiple human fibroblast strains](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63577)
- [GSE64553 — Replicative senescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64553)
- [GSE109700 — Early and late replicative senescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109700)
- [GSE268487 — Senescence versus quiescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487)
- [GSE262856 — MRC5 senescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262856)

### Scientific question

Is the apparent reversal of `ODC1` and `SRM` directionality primarily explained by:

- Senescence trigger?
- Cell line?
- Tissue of origin?
- Senescence duration?
- Proliferative versus quiescent reference?
- Cell-cycle composition?

### Prespecified modules

| Module | Representative genes |
|---|---|
| Biosynthesis | `ODC1`, `AMD1`, `SRM`, `SMS` |
| Catabolism | `SAT1`, `SMOX`, `PAOX` |
| Hypusination | `DHPS`, `DOHH`, `EIF5A` |
| Regulation | `OAZ1`, `OAZ2`, `AZIN1` |

### Novel endpoint

Estimate how much observed effect-size heterogeneity is attributable to each experimental context.

Report the following separately:

- Context-invariant signatures.
- Context-dependent signatures.
- Directionally inconsistent signatures.
- Insufficiently covered genes.

### Translational value

This study could establish whether the polyamine axis is best interpreted as a general ageing-associated signature or a collection of context-specific responses.

---

# 7. Axis VI — SRL and sarcoplasmic-reticulum calcium handling

## 108FvO — Direct SRL isoform and exon-usage analysis

**Extends:** `108BvA`, `108CvD`

**Resolves:** One of the longest-standing missing-data boundaries in the programme.

### Public datasets

| Dataset | Contents | Link |
|---|---|---|
| `GSE97084` | Young and older human exercise-training muscle biopsies | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084) |
| `SRP102542` | Associated sequencing study identified in the 108B ledger | [SRA](https://www.ncbi.nlm.nih.gov/sra/?term=SRP102542) |
| `GSE330697` | Exercise and physical-function-stratified muscle RNA-seq | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330697) |
| `GSE164471` | Healthy skeletal-muscle ageing transcriptome | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164471) |
| `ENSG00000185739` | Correct SRL gene annotation | [Ensembl](https://www.ensembl.org/Homo_sapiens/Gene/Summary?g=ENSG00000185739) |
| `rs58255304` | Variant annotation | [dbSNP](https://www.ncbi.nlm.nih.gov/snp/rs58255304) |

Public SRA availability is documented for samples in `GSE97084`, including older resistance-training participants. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2551360&utm_source=openai))

### Primary questions

1. Does exercise reduce all measurable SRL transcripts proportionally?
2. Is the decrease concentrated in one transcript class?
3. Does alternative exon usage change independently of total SRL expression?
4. Do older and younger participants show distinct isoform responses?
5. Is the result reproducible across exercise cohorts?

### Primary endpoint

A validated long-versus-short isoform usage estimate, provided that the relevant transcript structures and unique distinguishing junctions can be established.

Conceptually:

\[
R_{\mathrm{SRL}}=
\frac{\text{long-isoform informative evidence}}
{\text{long- and short-isoform informative evidence}}
\]

### Critical additional control

Do not assume that overlap with `rs58255304` establishes allele-dependent splicing.

Variant overlap, isoform abundance and genotype-dependent splicing are three separate questions.

### Missing-data policy

```text
bot_MISS[SRL_TRANSCRIPT_STRUCTURE_UNRESOLVED]
bot_MISS[INSUFFICIENT_ISOFORM_INFORMATIVE_READS]
bot_MISS[NO_PUBLIC_GENOTYPE_LINKAGE]
bot_MISS[PAIRED_DONOR_METADATA_UNAVAILABLE]
```

### Why this is P0

The existing total-expression result cannot distinguish a potentially important isoform change from a uniform reduction in SRL transcription.

---

## 108FvP — Calcium-handling proteomic architecture in ageing muscle

**Extends:** `108BvA`, `108CvD`, `108CvE`

### Public datasets

- [PXD011967](https://www.ebi.ac.uk/pride/archive/projects/PXD011967)
- [PXD006182](https://www.ebi.ac.uk/pride/archive/projects/PXD006182)
- [PXD021652](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195)
- [Human Muscle Aging Atlas](https://www.muscleageingcellatlas.org/)

### Molecular panel

| Functional group | Genes |
|---|---|
| SR calcium buffering | `SRL`, `CASQ1`, `CASQ2` |
| Calcium uptake | `ATP2A1`, `ATP2A2` |
| Calcium release | `RYR1`, `RYR3` |
| Excitation–contraction coupling | `CACNA1S`, `STAC3` |
| SR structural organization | `TRDN`, `ASPH`, `JPH1`, `JPH2` |
| Calcium pump regulation | `SLN`, `PLN` |

### Primary questions

- Does SRL protein abundance decline with chronological age?
- Does SRL track SERCA abundance or broader SR protein abundance?
- Are associations specific to fast or slow fibers?
- Do exceptionally fit octogenarians retain a different calcium-handling architecture?
- Is the SRL signal independent of fiber composition?

### Critical interpretation

Total protein abundance does not establish calcium uptake kinetics, channel leakage, channel oxidation or excitation–contraction efficiency.

These remain separate functional endpoints.

---

# 8. Axis VII — Independent replication, clinical relevance and evidence integration

## 108FvQ — Independent replication of exercise-reversible ageing modules

**Extends:** `108CvT`

### Public datasets

| Dataset | Purpose | Link |
|---|---|---|
| `GSE8479` | Independent resistance-training replication | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8479) |
| `GSE157585` | Placebo-arm resistance-training replication | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157585) |
| `GSE164471` | Independent skeletal-muscle ageing association | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164471) |
| `GSE5086` | Broad adult human muscle age range | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5086) |

`GSE8479` contains 25 older and 26 younger adults, including 14 older individuals sampled before and after six months of resistance training. `GSE5086` contains 81 muscle samples spanning ages 16–89, although anatomical sampling site must be considered. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8479&utm_source=openai))

### Primary hypothesis

The two Grade A modules from 108CvT should demonstrate both:

1. Independent age-associated differences.
2. Opposite-direction longitudinal exercise-associated changes.

### Prespecified replication panel

```text
A16_OXPHOS
A08_Nuclear_Lamina
ATP_Synthase
SR_Calcium
Lysosomal_TFEB
NAD_Balance
MitoRNA_Maintenance
Spliceosome_Core
CCT_TRiC
```

### Replication rule

Freeze the original 108C module membership and direction before examining new outcomes.

A study cannot redefine a module using the validation cohort and then count its result as independent replication.

### Output

| Module | Age replication | Exercise replication | Protein replication | Final status |
|---|---|---|---|---|
| A16_OXPHOS | Pending | Pending | Pending | Pending |
| A08_Nuclear_Lamina | Pending | Pending | Pending | Pending |
| ATP_Synthase | Pending | Pending | Pending | Pending |
| SR_Calcium | Pending | Pending | Pending | Pending |

---

## 108FvR — Molecular ageing signatures versus physical function

**Extends:** `108CvA`, `108CvT`, `108BvL`

### Public datasets

- [GSE8479](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8479)
- [GSE330697](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330697)
- [PXD021652](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195)

### Central question

Which molecular modules distinguish preserved physical function independently of chronological age?

### Candidate endpoints

Use only endpoints that can be linked to publicly available sample-level records:

- Muscle strength.
- Physical-function category.
- Exercise-training status.
- Muscle cross-sectional area.
- Aerobic fitness.
- Exceptional athletic function.
- Longitudinal improvement in physical performance.

### Benchmark models

| Model | Inputs |
|---|---|
| Baseline | Age and sex |
| Mitochondrial | Baseline + OXPHOS/ATP synthase |
| Nuclear | Baseline + nuclear-lamina module |
| Calcium | Baseline + calcium-handling module |
| Integrated | All independently validated modules |

### Statistical requirements

- Donor-grouped cross-validation.
- Training-fold-only scaling and feature selection.
- External-cohort evaluation where possible.
- Comparison with age-only and sex-adjusted baselines.
- Confidence intervals for incremental predictive performance.

### Critical distinction

A dataset publication mentioning a clinical measurement is not evidence that the individual-level phenotype is publicly downloadable.

Where unavailable:

```text
bot_MISS[PUBLIC_SAMPLE_LEVEL_PHENOTYPE_NOT_RELEASED]
```

---

## 108FvS — Cross-modal therapeutic target evidence atlas

**Extends:** All five priority axes.

This study integrates the independent evidence accumulated in `108FvA–108FvR`.

### Additional public reference databases

| Resource | Purpose | Link |
|---|---|---|
| Human Protein Atlas | Normal tissue and cell-type protein expression | [Download portal](https://www.proteinatlas.org/about/download) |
| GTEx | Public aggregate tissue expression and QTL summaries | [GTEx downloads](https://gtexportal.org/home/downloads) |
| Reactome | Curated biological pathways | [Downloads](https://reactome.org/download-data) |
| CORUM | Mammalian protein complexes | [CORUM](https://mips.helmholtz-muenchen.de/corum/) |
| MitoCarta | Mitochondrial gene and pathway annotations | [MitoCarta 3.0](https://www.broadinstitute.org/mitocarta/mitocarta30-inventory-mammalian-mitochondrial-proteins-and-pathways) |
| Open Targets | Published target–disease evidence | [Open Targets Platform](https://platform.opentargets.org/) |
| ChEMBL | Published compound–target annotations | [ChEMBL](https://www.ebi.ac.uk/chembl/) |
| GWAS Catalog | Public genetic-association summaries | [GWAS downloads](https://www.ebi.ac.uk/gwas/docs/file-downloads) |
| UniProt | Protein identity and functional annotations | [UniProt](https://www.uniprot.org/) |

Use openly downloadable releases and aggregate summaries only. Record database versions, access terms and file availability before inclusion.

### Evidence dimensions

For every candidate molecular target or module, record:

1. Human ageing association.
2. Independent replication.
3. Cell-type localization.
4. Protein-level validation.
5. Exercise-associated reversibility.
6. Physical-function association.
7. Human intervention evidence.
8. Published human genetic evidence.
9. Tissue specificity.
10. Directional consistency.
11. Contradictory evidence.
12. Missing mechanistic measurements.

### Proposed output

```text
target_symbol
ensembl_id
axis
source_studies
human_ageing_effect
independent_cohort_replication
cell_type_resolution
protein_level_support
exercise_response
physical_function_support
human_intervention_support
genetic_support
directional_consistency
contradiction_count
mechanistic_ceiling
missing_evidence
final_evidence_grade
```

### Important principle

The atlas should distinguish:

- An ageing-associated biomarker.
- A plausible biological mediator.
- A pharmacologically accessible protein.
- A target with supported therapeutic direction.
- A target with demonstrated clinical benefit.

These are five different evidence categories.

---

## 108FvT — Final falsification and independent gerotherapeutic evidence ranking

**Extends:** `108CvT`

### Objective

Produce a final evidence-based reassessment of the five existing priority axes, including explicit downgrades and negative results.

### Proposed evidence grading

| Grade | Requirements |
|---|---|
| **A+** | Independent human replication, orthogonal molecular validation, functional association and relevant human intervention support |
| **A** | Independent replication plus orthogonal molecular evidence |
| **B** | Reproducible human association with incomplete mechanistic validation |
| **C** | Context-specific or inconsistent evidence |
| **D** | Adequately powered evidence against the prespecified hypothesis |
| **M** | Essential measurements missing, incompatible or inaccessible |

Use a separate field for therapeutic direction:

```text
SUPPORTED
CONFLICTING
UNRESOLVED
NOT_APPLICABLE
```

A target can have strong ageing-associated evidence while its therapeutic direction remains unresolved.

### Final hypothesis matrix

| Hypothesis | Evidence needed to retain priority | Evidence prompting downgrade |
|---|---|---|
| ATP synthase imbalance | Replicated protein-level residual imbalance | Explained entirely by mitochondrial abundance |
| Nuclear lamina ageing | Independent protein and cell-type replication | Restricted to bulk cellular composition |
| Repetitive-element derepression | Repeat-aware RNA evidence | Readthrough or mapping artifacts explain signal |
| Centenarian checkpoint calibration | Independent methylation and within-cell replication | Cell-composition differences explain signal |
| eIF5A–TFEB coupling | Selective translation-associated evidence | Nonspecific global translation disruption |
| SRL calcium handling | Isoform or protein-level replication | Total expression only, with no additional support |
| Metformin exercise mimicry | Concordant human intervention response | Attenuation or opposing molecular response |
| CCT/TRiC | Independent functional evidence | Replication of previous null |
| NAD salvage | Direct biochemical evidence | Transcriptional compensation alone |

---

# 9. Consolidated public dataset acquisition manifest

The following is a practical starting manifest for implementation.

## 9.1 New high-value datasets

| Public accession | Modality | Assigned studies | Dataset link |
|---|---|---|---|
| `PXD011967` | Muscle proteomics | A, G, P, S | [PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD011967) |
| `PXD006182` | Single-fiber proteomics | A, C, G, P | [PRIDE](https://www.ebi.ac.uk/pride/archive/projects/PXD006182) |
| `PXD021652` | Octogenarian proteomics | A, B, G, P, R | [MassIVE](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000086195) |
| `E-MTAB-13874` | Muscle scRNA/snRNA | D, P | [BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13874) |
| `GSE167186` | Muscle single-cell data | D | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186) |
| `GSE143704` | Muscle single-cell data | D | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE143704) |
| `GSE157585` | Metformin resistance-training trial | E, Q | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157585) |
| `GSE107894` | Metformin crossover trial | F | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE107894) |
| `GSE109700` | LINE-1 and senescence | H, N | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109700) |
| `GSE63577` | Fibroblast senescence | H, N | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63577) |
| `GSE64553` | Fibroblast senescence | N | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE64553) |
| `OUKA104062` | Longevity single-cell matrices | J, L | [Osaka University](https://ir.library.osaka-u.ac.jp/repo/ouka/all/104062/) |
| `SC2018` | Supercentenarian PBMCs | J, L | [RIKEN](http://gerg.gsc.riken.jp/SC2018/) |
| `cg475bbzmf` | Supercentenarian EWAS | K | [Mendeley Data](https://data.mendeley.com/datasets/cg475bbzmf/1) |
| `GSE132007` | Ribo-seq | M | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132007) |
| `GSE132008` | Matched RNA-seq | M | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132008) |
| `GSE145722` | Ribosome collision profiling | M | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145722) |
| `GSE8479` | Ageing and resistance training | Q, R | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE8479) |
| `GSE164471` | Healthy muscle ageing | O, Q | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164471) |
| `GSE5086` | Human muscle ageing | Q | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE5086) |

Here, “new” means additional to the supplied 108B registry; possible overlap with 108C must be checked before claiming independent replication.

## 9.2 Existing datasets requiring deeper reanalysis

| Accession | Existing analysis | Proposed new information | Link |
|---|---|---|---|
| `GSE97084` | Gene-level exercise response | SRL isoform and junction usage | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084) |
| `GSE330697` | Exercise and ageing | Isoforms and physical-function association | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330697) |
| `GSE268487` | Senescence expression | Repeat RNA and chromatin integration | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487) |
| `GSE276957` | Checkpoint methylation | Independent EWAS and single-cell triangulation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957) |
| `GSE113957` | Fibroblast ageing | Frozen module benchmark | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113957) |
| `GSE262856` | Senescence response | Trigger-dependent heterogeneity | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262856) |
| `GSE65515` | CD4 T-cell ageing | Ordinary-ageing comparison | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE65515) |

---

# 10. Proposed ENTER-SIS 4.1 governance additions

I would preserve the existing epistemic contract and extend it for multimodal and clinical dataset analysis.

## 10.1 Existing invariants

```python
BAR_INCREMENT = 0

BH_FDR_THRESHOLD = 0.05

MIN_BOOTSTRAP_ITERATIONS = 1000
MIN_PERMUTATION_ITERATIONS = 1000

MISSING_IS_ZERO = False

ALLOW_SILENT_IMPUTATION = False
ALLOW_THRESHOLD_RELAXATION = False

REQUIRE_SHA256_MANIFEST = True
REQUIRE_EXPLICIT_MECHANISTIC_CEILINGS = True
```

## 10.2 Proposed new invariants

```python
PUBLIC_DATA_ONLY = True

ALLOW_CONTROLLED_ACCESS_DATA = False
ALLOW_PRIVATE_CLINICAL_DATA = False
ALLOW_AUTHOR_REQUEST_ONLY_DATA = False

DONOR_IS_BIOLOGICAL_REPLICATE = True

ALLOW_SINGLE_CELL_PSEUDOREPLICATION = False
ALLOW_SINGLE_FIBER_PSEUDOREPLICATION = False

REQUIRE_COHORT_OVERLAP_AUDIT = True
REQUIRE_FROZEN_VALIDATION_MODULES = True

REQUIRE_PAIRED_ANALYSIS_IF_LONGITUDINAL = True

REQUIRE_ASSAY_LEVEL_EVIDENCE_LABELS = True

ALLOW_TRANSCRIPT_TO_FLUX_INFERENCE = False
ALLOW_ASSOCIATION_TO_CAUSALITY_INFERENCE = False
ALLOW_BIOMARKER_TO_DRUG_DIRECTION_INFERENCE = False

REQUIRE_NEGATIVE_CONTROL_MODULES = True
REQUIRE_NULL_RESULT_PUBLICATION = True
```

## 10.3 Recommended new `bot_MISS` sentinels

| Sentinel | Meaning |
|---|---|
| `bot_MISS[CONTROLLED_ACCESS_ONLY]` | Data require application or approval |
| `bot_MISS[AUTHOR_REQUEST_REQUIRED]` | Data are not openly downloadable |
| `bot_MISS[PUBLIC_DOWNLOAD_UNAVAILABLE]` | Public record exists but files cannot be retrieved |
| `bot_MISS[DONOR_ID_UNRESOLVED]` | Biological replicates cannot be established |
| `bot_MISS[COHORT_OVERLAP_UNRESOLVED]` | Independence cannot be demonstrated |
| `bot_MISS[PROTEIN_NOT_QUANTIFIED]` | Protein is absent from measured proteome |
| `bot_MISS[INSUFFICIENT_COMPLEX_COVERAGE]` | Too few subunits are measured |
| `bot_MISS[ISOFORM_NOT_DISTINGUISHABLE]` | Alternative transcripts cannot be resolved |
| `bot_MISS[NO_UNIQUE_PEPTIDE_EVIDENCE]` | Protein isoform cannot be established |
| `bot_MISS[REPEAT_MAPPING_AMBIGUOUS]` | Repeat signal cannot be reliably assigned |
| `bot_MISS[INSUFFICIENT_DONOR_LEVEL_COVERAGE]` | Single-cell evidence lacks donor-level support |
| `bot_MISS[PUBLIC_PHENOTYPE_LINKAGE_UNAVAILABLE]` | Clinical outcome cannot be linked to molecular sample |
| `bot_MISS[DIRECT_METABOLITE_NOT_MEASURED]` | Direct metabolomics unavailable |
| `bot_MISS[THERAPEUTIC_DIRECTION_UNRESOLVED]` | Molecular evidence does not establish drug direction |

An underpowered null, an inaccessible measurement and a well-supported negative result should have distinct status codes.

---

# 11. Proposed repository structure

```text
enter-conjectures/
├── docs/
│   ├── PROGRAMME_108F.md
│   ├── PREREGISTRATION_108F.md
│   ├── DATA_ACCESS_LEDGER_108F.md
│   ├── COHORT_OVERLAP_AUDIT_108F.md
│   └── MECHANISTIC_CEILINGS_108F.md
│
├── config/
│   ├── datasets_108F.yaml
│   ├── frozen_modules_108C.json
│   ├── target_panels_108F.json
│   └── statistical_contract_108F.yaml
│
├── src/enter_conjectures/
│   ├── data_fetch_108F.py
│   ├── pipeline_108F.py
│   ├── accession_registry.py
│   ├── cohort_overlap.py
│   ├── proteomics.py
│   ├── singlecell_pseudobulk.py
│   ├── transcript_isoforms.py
│   ├── repeat_expression.py
│   ├── chromatin.py
│   ├── intervention_stats.py
│   ├── meta_analysis.py
│   └── evidence_grading.py
│
├── studies/
│   ├── 108FvA_atp_synthase_proteomics/
│   ├── 108FvB_octogenarian_mito_preservation/
│   ├── 108FvC_fiber_specific_mito_ageing/
│   ├── 108FvD_singlecell_mito_atlas/
│   ├── 108FvE_metformin_exercise_interaction/
│   ├── 108FvF_metformin_tissue_specificity/
│   ├── 108FvG_nuclear_envelope_proteomics/
│   ├── 108FvH_repeat_rna_senescence/
│   ├── 108FvI_chromatin_3d_ageing/
│   ├── 108FvJ_cent_singlecell_checkpoints/
│   ├── 108FvK_cent_ewas_replication/
│   ├── 108FvL_exceptional_longevity_residuals/
│   ├── 108FvM_eif5a_lysosomal_translation/
│   ├── 108FvN_polyamine_trigger_heterogeneity/
│   ├── 108FvO_srl_isoform_exercise/
│   ├── 108FvP_sr_calcium_proteomics/
│   ├── 108FvQ_exercise_module_replication/
│   ├── 108FvR_physical_function_benchmark/
│   ├── 108FvS_crossmodal_target_atlas/
│   └── 108FvT_final_evidence_ranking/
│
├── notebooks/
│   ├── 108FvA_vF_mito_interventions.ipynb
│   ├── 108FvG_vL_chromatin_longevity.ipynb
│   ├── 108FvM_vP_translation_calcium.ipynb
│   └── 108FvQ_vT_translational_validation.ipynb
│
├── results/
│   ├── 108FvA_.../
│   ├── ...
│   ├── 108FvT_.../
│   ├── 108F_MASTER_SUMMARY.json
│   ├── 108F_MASTER_SUMMARY.md
│   ├── 108F_TARGET_EVIDENCE_MATRIX.csv
│   ├── 108F_NEGATIVE_RESULTS.csv
│   ├── 108F_BOT_MISS_LEDGER.json
│   ├── 108F_COHORT_OVERLAP_MATRIX.csv
│   └── SHA256_MANIFEST_108F.json
│
└── tests/
    ├── test_proteomic_coverage.py
    ├── test_donor_pseudobulk.py
    ├── test_paired_interventions.py
    ├── test_cohort_overlap.py
    ├── test_missing_data.py
    ├── test_module_freezing.py
    └── test_evidence_grading.py
```

---

# 12. Recommended execution order

I would not execute the 20 studies alphabetically. Their dependencies and potential information value suggest four phases.

## Phase 1 — Highest information gain with processed public data

| Order | Study | Reason |
|---:|---|---|
| 1 | **108FvQ** | Establish whether the Grade A modules replicate independently |
| 2 | **108FvA** | Test whether ATP synthase imbalance survives proteomics |
| 3 | **108FvB** | Examine exceptional physical function |
| 4 | **108FvE** | Evaluate actual randomized human intervention evidence |
| 5 | **108FvF** | Determine treatment-related tissue heterogeneity |
| 6 | **108FvG** | Validate the second Grade A axis at protein level |
| 7 | **108FvK** | Test cross-population centenarian CpG replication |
| 8 | **108FvP** | Test SR calcium protein-level evidence |

## Phase 2 — Cell-type and biological-context resolution

| Order | Study |
|---:|---|
| 9 | 108FvC — Single-fiber proteomics |
| 10 | 108FvD — Single-cell muscle atlas |
| 11 | 108FvJ — Centenarian single-cell replication |
| 12 | 108FvL — Exceptional-longevity residuals |
| 13 | 108FvN — Polyamine context heterogeneity |

## Phase 3 — Computationally intensive unresolved endpoints

| Order | Study |
|---:|---|
| 14 | 108FvO — SRL isoform analysis |
| 15 | 108FvH — Repeat-aware expression |
| 16 | 108FvM — Translation-associated analysis |
| 17 | 108FvI — Three-dimensional chromatin integration |

## Phase 4 — Final translational synthesis

| Order | Study |
|---:|---|
| 18 | 108FvR — Physical-function prediction |
| 19 | 108FvS — Cross-modal target atlas |
| 20 | 108FvT — Final evidence adjudication |

---

# 13. The eight most important studies to prioritize

If computational resources are limited, I would select the following minimum viable 108F programme.

| Rank | Study | Critical uncertainty resolved |
|---:|---|---|
| **1** | **108FvA** | Is ATP synthase collapse a real protein-level phenomenon? |
| **2** | **108FvE** | Does metformin reproduce or attenuate exercise-associated adaptations? |
| **3** | **108FvQ** | Do the two Grade A modules replicate independently? |
| **4** | **108FvJ** | Is the centenarian immune signal cell-intrinsic? |
| **5** | **108FvO** | Does SRL exercise responsiveness involve alternative splicing? |
| **6** | **108FvG** | Does nuclear-lamina ageing survive protein-level validation? |
| **7** | **108FvH** | Is repetitive-element transcription directly measurable? |
| **8** | **108FvB** | Are the signatures associated with exceptional late-life physical function? |

---

## Final recommendation

The biggest scientific opportunity for `enter-conjectures` is now **not the discovery of another large collection of statistically significant ageing genes**. It is determining which of the existing findings survive increasingly demanding biological tests.

The most informative possible 108F result would be a demonstration that a candidate pathway satisfies all five of the following:

1. **It changes reproducibly during ordinary human ageing.**
2. **The change is observed at the protein level, not just the transcript level.**
3. **It persists within relevant cell types after composition correction.**
4. **It is associated with preserved physical function or exceptional longevity.**
5. **It responds consistently in independent human intervention datasets.**

Even that would not, by itself, demonstrate that targeting the pathway extends human lifespan. But it would provide a substantially stronger foundation for subsequent translational research than transcriptional association alone.

**108F should be designed so that eliminating four of the five proposed therapeutic axes, if the evidence warrants it, is considered a successful scientific outcome.**