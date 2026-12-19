# Programme EC-2026 — Proposed Suite `108Ev`
## 20 Further Open-Access Bioinformatics, Genomics, Epigenomics & Molecular Ageing Studies

**Proposed designation:** `108EvA`–`108EvT`  
**Proposed repository version:** `v4.0.0`  
**Research programme:** [cheungngo/enter-conjectures](https://github.com/cheungngo/enter-conjectures)  
**Proposed title:** *Molecular Resilience Atlas 4.0 — Causal Discrimination, Cellular Specificity, Molecular Reversibility and Independent Replication in Human Ageing*

Based on the supplied `README.md` v3.1.0, I recommend expanding the existing 72-study programme with a further **20 computational studies**, bringing the proposed repository to **92 studies across five suites**.

Rather than simply increasing the number of ageing-associated genes and pathways, Suite `108Ev` should concentrate on determining **which previous discoveries survive independent replication, alternative biological explanations, cellular-composition adjustment, longitudinal analysis and molecular perturbation comparisons**.

The proposed studies use existing public datasets. I have checked the relevant public repository records and included direct dataset links. However, I have not downloaded and audited every individual data file or executed these analyses. Consequently, all results below are **prospective hypotheses and study designs**, not fabricated empirical findings.

---

# 1. Scientific rationale

The existing studies reveal several particularly interesting unresolved questions.

| Previous finding | Existing study | Remaining scientific question | Proposed follow-up |
|---|---|---|---|
| Nuclear lamina and pore proteins accumulate with age | `108DvB`, `108FvG` | Is this intrinsic nuclear ageing, altered nuclear density, or tissue composition? | `108EvA–C` |
| Nuclear envelope signatures associate with athletic status | `108FvR` | Do they generalize to frailty and biological muscle ageing? | `108EvD–E` |
| OXPHOS is preserved in Master Athletes | `108DvC` | Is mitochondrial preservation simply the inverse of inactivity? | `108EvF–G` |
| Direct NAD+ declines with age | `108DvJ` | Do transcriptional NAD pathways reflect activity-dependent metabolic adaptation? | `108EvH` |
| STIM1 methylation survives multiple-testing correction | `108DvI` | Is the same locus responsive to exercise and retained after detraining? | `108EvI–J` |
| Cellular senescence is the only universal 30-module signal | `108DvF` | Is this genuine senescence or a general stress and proliferation signature? | `108EvK–L` |
| TPE-OLD persists after Hi-C adjustment | `108DvN` | Does it replicate independently and relate to nuclear lamina organization? | `108EvM–N` |
| Chromatin maintenance declines in deep senescence | `108DvO` | Is chromatin deterioration associated with directly measured repeat expression? | `108EvO` |
| Five centenarian-associated immune CpGs | `108DvQ` | Do these CpGs reflect longitudinal ageing rather than exceptional longevity? | `108EvP` |
| Genome maintenance appears composition-dependent | `108DvA` | Which muscle cell populations account for the association? | `108EvQ` |
| CCT/TRiC collapse was unsupported | `108FvB` | Is coordination preserved while other proteostasis systems change? | `108EvR` |
| Cross-cohort transcriptomic clocks failed | `108DvS` | Can molecular resilience scores generalize better than chronological-age clocks? | `108EvS` |
| Atlas 3.0 evidence grading | `108DvT`, `108FvT` | Which findings survive systematic independent adjudication? | `108EvT` |

A particularly important distinction for the next suite is that **statistical support for an ageing association is not equivalent to evidence that a molecular target is clinically actionable or causally responsible for ageing**.

---

# 2. Proposed programme architecture

| Research track | Studies | Number | Main objective |
|---|---|---:|---|
| I. Nuclear architecture and biological muscle ageing | `108EvA–E` | 5 | Validate nuclear-envelope findings and distinguish tissue composition from intrinsic ageing |
| II. Mitochondrial resilience and physical inactivity | `108EvF–H` | 3 | Separate exercise adaptation, inactivity and chronological ageing |
| III. Calcium signalling and epigenetic memory | `108EvI–J` | 2 | Determine whether calcium-handling methylation persists through training cycles |
| IV. Senescence and three-dimensional genome architecture | `108EvK–O` | 5 | Establish senescence specificity, chromatin architecture and repeat-expression relationships |
| V. Longevity, cellular composition and proteostasis | `108EvP–R` | 3 | Validate immune methylation, resolve cellular heterogeneity and reassess proteostasis |
| VI. Predictive transportability and integrated adjudication | `108EvS–T` | 2 | Develop an externally evaluated molecular resilience benchmark |
| **Total** | **`108EvA–T`** | **20** | **Molecular Resilience Atlas 4.0** |

---

# 3. Detailed research plans

## Track I — Nuclear architecture and biological muscle ageing

---

## `108EvA` — Independent replication of nuclear lamina and nuclear pore ageing

**Priority: ★★★★★ — Very high**

### Background

The strongest new finding in the supplied repository is the apparent accumulation of nuclear lamina and nuclear pore proteins with age, together with their lower abundance in Master Athletes.

However, the existing result depends substantially on a small number of proteomic cohorts.

### Hypothesis

A nuclear-envelope-associated transcriptional signature is reproducibly associated with skeletal muscle ageing across independent human cohorts.

### Public datasets

| Dataset | Design | Link |
|---|---|---|
| `GSE117525` | 53 young, 73 healthy older and 61 frail older participants at baseline, with training follow-up | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) |
| `GSE1428` | 10 young and 12 older male skeletal muscle samples | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1428) |
| `GSE175495` | Skeletal muscle and adipose tissue from 12 young and 12 older physically active men | [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175495) |

These are public human muscle expression studies with complementary age and physical-activity designs. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525&utm_source=openai))

### Analysis plan

- Freeze the existing `A08_Nuclear_Lamina` gene definition.
- Separate nuclear lamina and nuclear pore complexes.
- Estimate age-associated effects independently in each cohort.
- Conduct random-effects meta-analysis.
- Compare adjusted and unadjusted estimates.
- Assess heterogeneity and leave-one-cohort-out sensitivity.

**Primary genes of interest:**

`LMNA`, `LMNB1`, `LMNB2`, `EMD`, `LBR`, `SUN1`, `SUN2`, `NUP93`, `NUP107`, `NUP153`, `NUP205`, `TPR`.

### Primary endpoint

Pooled standardized expression difference between older and younger muscle.

### Falsification criterion

The transcriptional replication hypothesis is unsupported if effects materially disagree across independent cohorts or do not survive prespecified multiple-testing correction.

**Mechanistic ceiling:** RNA expression cannot establish protein accumulation, protein turnover or nuclear-envelope damage.

---

## `108EvB` — Cell-type-resolved nuclear envelope ageing

**Priority: ★★★★★**

### Hypothesis

The bulk-muscle nuclear-envelope ageing signature arises predominantly from particular nuclear or cellular populations rather than uniformly across mature myofibers.

### Public dataset

- [GSE167186 — Single-nuclei profiling of aged skeletal muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186)
- [Supplementary data directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE167nnn/GSE167186/suppl/)

The study includes bulk RNA-seq from 72 participants and single-nucleus RNA-seq from 17 participants. GEO lists downloadable CSV and H5 resources. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186&utm_source=openai))

### Analysis plan

Evaluate nuclear-envelope expression separately in:

- Type I myonuclei.
- Type II myonuclei.
- Satellite cells.
- Fibro-adipogenic progenitors.
- Endothelial cells.
- Immune populations.
- Other sufficiently represented populations.

Construct donor-level pseudobulk profiles and estimate:

\[
Y_{dc}=\beta_0+\beta_1AgeGroup_d+
\beta_2CellType_c+
\beta_3(AgeGroup_d\times CellType_c)+u_d+\epsilon_{dc}
\]

where \(d\) denotes donor and \(c\) denotes cell type.

### Primary endpoint

Age-by-cell-type interaction for the nuclear-envelope module.

### Scientific contribution

Distinguishes among:

1. Myofiber-intrinsic nuclear ageing.
2. Stromal-cell expansion.
3. Immune infiltration.
4. Tissue-wide nuclear remodelling.
5. Insufficient statistical power.

This is a new cellular analysis of a previously used dataset, **not an independent cohort replication**.

---

## `108EvC` — Spatial localization of exercise-associated nuclear remodelling

**Priority: ★★★★★**

### Hypothesis

Exercise-associated nuclear-envelope transcriptional changes are spatially concentrated in particular myofiber or interstitial regions.

### Public dataset

- [GSE270703 — Exercise-induced spatial transcriptomic remodelling of human skeletal muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270703)
- [Direct supplementary directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE270nnn/GSE270703/suppl/)

This dataset contains ten spatial transcriptomic samples from five paired young donors, with downloadable spatial matrices, coordinates and tissue images. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270703&utm_source=openai))

### Analysis plan

- Construct spatial module-expression maps.
- Distinguish myofiber-rich and interstitial regions.
- Compare nuclear lamina, nuclear pore, mitochondrial and calcium-handling modules.
- Quantify spatial autocorrelation.
- Aggregate effects by donor and tissue compartment.
- Evaluate paired exercise-associated changes.

### Primary endpoint

Donor-level exercise-associated change in spatially resolved nuclear-envelope expression.

### Important statistical boundary

With only five complete donor pairs, the smallest attainable two-sided exact sign-flip permutation \(p\)-value is:

\[
p_{\min}=\frac{2}{2^5}=0.0625
\]

Therefore, this should be explicitly designated an **exploratory spatial localization study**, not a confirmatory significance test.

Thousands of spatial spots must not be treated as thousands of independent participants.

---

## `108EvD` — Nuclear envelope signatures versus frailty

**Priority: ★★★★★**

### Hypothesis

Nuclear-envelope signatures distinguish frail older adults from healthy older adults independently of their chronological-age associations.

### Public datasets

- [GSE117525 — Young, healthy older and frail older muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525)
- [GSE167186 — Young, older and sarcopenic muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186)

The first cohort also includes six-month training measurements in 31 frail and 41 healthy older participants. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525&utm_source=openai))

### Analysis plan

Prespecify four comparisons:

1. Healthy older versus young.
2. Frail older versus healthy older.
3. Sarcopenic versus non-sarcopenic older muscle.
4. Paired post-training versus baseline expression.

Compare:

- `A08_Nuclear_Lamina`
- Nuclear pore complex.
- `A16_OXPHOS`
- `A28_Cellular_Senescence`
- Calcium-handling modules.

### Primary endpoint

Adjusted frailty-associated nuclear-envelope effect.

### Key methodological improvement

A classifier distinguishing athletes from non-athletes should not automatically be described as a physical-function predictor.

This study evaluates whether the earlier signature relates to a more directly relevant impairment phenotype.

---

## `108EvE` — Biological muscle ageing at approximately fixed chronological age

**Priority: ★★★★★**

### Hypothesis

Among adults of approximately the same chronological age, molecular maintenance pathways distinguish individuals with different muscle-ageing trajectories.

### Public dataset

- [GSE174106 — Biological Aging of Human Skeletal Muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174106)
- [Supplementary data directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE174nnn/GSE174106/suppl/)

The PROOF cohort study describes 72 approximately 80-year-old participants with differing muscle loss or gain histories. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174106&utm_source=openai))

### Analysis plan

Subject to publicly available participant annotations:

- Compare muscle-loss and muscle-preservation groups.
- Estimate associations with longitudinal muscle change if numerical phenotypes are provided.
- Evaluate whether `A08`, `A16`, `A28` and calcium-handling modules distinguish trajectories.
- Compare predictive value against demographic baselines.
- Evaluate sex-specific heterogeneity where sufficiently powered.

### Primary endpoint

Association between prespecified molecular modules and observed muscle preservation.

### Boundary condition

If participant-level muscle trajectory labels are not publicly deposited:

```text
bot_MISS[PROOF_INDIVIDUAL_MUSCLE_TRAJECTORY_NOT_PUBLIC]
```

The study must not infer clinical labels from expression clusters.

**This is one of the most scientifically valuable proposed studies**, because it reduces the dependence on chronological age as a surrogate for biological deterioration.

---

# Track II — Mitochondrial resilience and physical inactivity

---

## `108EvF` — Is skeletal muscle ageing partially a molecular signature of disuse?

**Priority: ★★★★★**

### Hypothesis

A substantial fraction of the apparent skeletal muscle ageing transcriptome is reproduced by short-term physical inactivity.

### Public datasets

- [GSE126865 — Ten days of complete bed rest in older adults](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126865)
- [GSE117525 — Ageing, frailty and resistance training](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525)
- [GSE1428 — Independent young–older muscle comparison](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1428)

`GSE126865` contains muscle biopsies before and after ten days of bed rest in older individuals. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126865&utm_source=openai))

### Analysis plan

For each module, construct three separate effects:

\[
A_m=\text{Older}-\text{Young}
\]

\[
D_m=\text{Post-bed-rest}-\text{Pre-bed-rest}
\]

\[
E_m=\text{Post-training}-\text{Pre-training}
\]

Classify modules using effect directions and uncertainty.

| Ageing | Bed rest | Exercise | Interpretation |
|---|---|---|---|
| ↓ | ↓ | ↑ | Disuse-compatible decline |
| ↑ | ↑ | ↓ | Disuse-compatible accumulation |
| Significant | Equivalent to zero | Variable | Candidate ageing-specific association |
| Variable | Significant | Opposite | Activity-sensitive pathway |
| Inconsistent | Inconsistent | Inconsistent | Context-dependent or unresolved |

### Primary endpoint

Concordance between independently estimated ageing and bed-rest effects.

### Scientific contribution

This could substantially refine the interpretation of the existing Grade A mitochondrial and nuclear-envelope findings.

It would not, by itself, establish that inactivity causes the entire ageing signature.

---

## `108EvG` — Acute exercise responsiveness versus chronic molecular resilience

**Priority: ★★★★☆**

### Hypothesis

Physically active older adults exhibit different molecular response dynamics following exercise, rather than merely different resting expression.

### Public datasets

- [GSE151066 — Acute endurance exercise in active and sedentary older adults](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151066)
- [GSE330697 — Fitness-dependent muscle ageing and acute exercise responses](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330697)
- [GSE28422 — Acute and chronic resistance exercise](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28422)

`GSE151066` includes measurements before exercise, immediately afterwards and three hours later. `GSE28422` includes measurements before and four hours after exercise in untrained and trained states. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151066&utm_source=openai))

### Analysis plan

Quantify:

- Baseline module differences.
- Acute response amplitude.
- Delayed transcriptional responses.
- Training-status-by-time interactions.
- Exercise modality specificity.
- Responses independent of baseline expression.

### Primary endpoint

Fitness-by-time interaction for OXPHOS and nuclear-envelope modules.

### New output

A proposed **Molecular Response Profile**, separating:

- Baseline maintenance.
- Acute responsiveness.
- Delayed adaptation.
- Chronic training association.

Do not infer complete recovery kinetics when the final measurement does not establish recovery.

---

## `108EvH` — NAD+ transcriptional compensation versus mitochondrial abundance

**Priority: ★★★★☆**

### Background

The supplied repository reports an interesting apparent paradox:

- `108BvF`: transcriptional NAD-balance scores increase with fibroblast ageing.
- `108DvJ`: directly measured muscle NAD+ declines with ageing.

These results involve different tissues and modalities, so they do not yet demonstrate a within-tissue biochemical contradiction.

### Hypothesis

NAD-associated transcriptional changes reflect compensatory regulation or mitochondrial composition rather than directly predicting NAD+ concentration.

### Public datasets

- [GSE175495 — Active young and older muscle and adipose tissue](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175495)
- [GSE126865 — Bed rest](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126865)
- [GSE151066 — Exercise responsiveness](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151066)
- [GSE117525 — Frailty and training](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525)

### Analysis plan

Separate the previous composite NAD score into:

| Submodule | Example genes |
|---|---|
| Salvage pathway | `NAMPT`, `NMNAT1`, `NMNAT2`, `NMNAT3` |
| Precursor utilization | `NMRK1`, `NMRK2` |
| Consumption-associated enzymes | `CD38`, `PARP1`, `PARP2` |
| Sirtuin-associated regulation | `SIRT1`–`SIRT7` |
| Mitochondrial context | Existing `A16_OXPHOS` module |

Compare each submodule before and after OXPHOS and cellular-composition adjustment.

### Primary endpoint

Residual association between NAD-related transcription and age, frailty or physical activity.

### Mechanistic ceiling

Report this as **NAD-related transcriptional regulation**, not direct NAD+ concentration, enzymatic consumption or metabolic flux.

---

# Track III — Calcium signalling and epigenetic memory

---

## `108EvI` — Independent evaluation of the STIM1 calcium methylation finding

**Priority: ★★★★★**

### Background

`108DvI` identified `STIM1 cg16105258` as the only FDR-significant CpG among 660 calcium-associated sites after remediation.

This deserves immediate prospective follow-up.

### Hypothesis

The STIM1-associated CpG and related calcium-handling loci exhibit reproducible methylation responsiveness across human muscle adaptation datasets.

### Public datasets

| Dataset | Design | Link |
|---|---|---|
| `GSE114763` | Resistance training, unloading and reloading | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114763) |
| `GSE268211` | High-intensity interval training, detraining and retraining | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268211) |
| `GSE60655` | Endurance-training-associated muscle methylation | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60655) |

The first two provide longitudinal EPIC methylation resources; the third provides an additional endurance-training methylation cohort. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114763&utm_source=openai))

### Prespecified CpGs

| Gene | CpG | Previous reported result |
|---|---|---:|
| `STIM1` | `cg16105258` | \(q=0.000263\) |
| `ATP2A2` | `cg25593258` | \(q=0.0628\) |
| `ORAI1` | `cg16973694` | \(q=0.0719\) |
| `JPH2` | `cg17423264` | \(q=0.0719\) |
| `CACNA1S` | `cg13362272` | \(q=0.0783\) |

### Analysis plan

- Verify exact probe availability and genomic annotation.
- Prespecify `STIM1 cg16105258` as the primary endpoint.
- Treat the other four CpGs as a secondary family.
- Model paired methylation changes.
- Test sensitivity to array position, chip effects and tissue composition.
- Report methylation differences in interpretable \(\Delta\beta\) units.

### Critical interpretation

Exercise responsiveness in mature muscle is **not a direct replication** of an age-by-differentiation interaction in cultured myoblasts. It is a cross-context test of the locus's biological relevance.

---

## `108EvJ` — Persistence of calcium and nuclear-envelope epigenetic memory

**Priority: ★★★★★**

### Hypothesis

A subset of exercise-associated methylation changes remains detectable after detraining and displays reproducible responses during retraining.

### Public datasets

- [GSE114763 — Resistance exercise epigenetic memory](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114763)
- [GSE268211 — High-intensity interval training epigenetic memory](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268211)
- [GSE180433 — Mouse nucleus-type-specific methylation during exercise and detraining](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180433)

The human studies include repeated training and detraining measurements. The mouse dataset provides a complementary nucleus-type-specific methylation design. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114763&utm_source=openai))

### Analysis plan

Define four timepoints where available:

- \(T_0\): baseline.
- \(T_1\): trained.
- \(T_2\): detrained.
- \(T_3\): retrained.

Classify methylation trajectories:

| Class | Definition |
|---|---|
| Transient | Training-associated change returns to baseline |
| Persistent | Change remains after detraining |
| Enhanced retraining | Retraining response exceeds initial response |
| Delayed | Change emerges later |
| Opposite-direction | Direction reverses |
| Unresolved | Confidence intervals too wide |

### Primary endpoint

Persistent methylation differences after detraining in prespecified calcium-handling and nuclear-envelope regions.

### Statistical safeguards

- Do not count technical duplicates as independent participants.
- Use equivalence testing before concluding return to baseline.
- Treat the five-participant HIIT methylation cohort as exploratory.
- Use mouse data only as secondary cross-species evidence.

---

# Track IV — Senescence and 3D genome architecture

---

## `108EvK` — Is `A28_Cellular_Senescence` genuinely senescence-specific?

**Priority: ★★★★★**

### Background

The existing report identifies `A28_Cellular_Senescence` as the sole module meeting all five universality criteria across 49 GTEx tissues.

However, a universal age-associated expression signature may also reflect inflammation, stress or reduced proliferation.

### Hypothesis

`A28` distinguishes senescence from reversible growth arrest across different biological models.

### Public datasets

- [GSE133292 — Multi-omic cellular senescence and quiescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292)
- [GSE173879 — Single-cell transcriptomics across three senescence types](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173879)
- [GSE282425 — Context-specific senescence classification in dermal fibroblasts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282425)
- [GSE268487 — Replicative senescence versus quiescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487)

These datasets provide complementary senescence states, cell models and single-cell or bulk transcriptomic designs. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292&utm_source=openai))

### Analysis plan

Evaluate the existing frozen `A28` module against:

1. Senescent versus proliferating cells.
2. Senescent versus quiescent cells.
3. Deep versus earlier senescence.
4. Different senescence contexts.
5. Independent dermal versus lung fibroblast datasets.

Compare with proliferation, generic stress and inflammatory expression controls.

### Primary endpoint

Senescence-versus-quiescence discrimination in independent datasets.

### Falsification criterion

If `A28` cannot distinguish senescent cells from non-senescent growth arrest, downgrade its interpretation from a specific senescence marker to a broader ageing-associated stress signature.

---

## `108EvL` — Cellular heterogeneity of the universal senescence module

**Priority: ★★★★☆**

### Hypothesis

The apparent universality of the senescence signature arises from a combination of distinct cellular states rather than a single conserved transcriptional phenotype.

### Public datasets

- [GSE173879 — Single-cell senescence heterogeneity](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173879)
- [GSE282425 — Dermal fibroblast senescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282425)
- [GSE167186 — Human muscle single-nucleus ageing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186)

### Analysis plan

Decompose `A28` into prespecified expression categories:

- Cell-cycle arrest.
- Secretory phenotype.
- Lysosomal remodelling.
- Chromatin maintenance.
- DNA damage-associated transcription.
- General cellular stress.

Quantify their independent and shared contributions.

### Primary endpoint

Cross-dataset reproducibility of senescence-associated expression components.

### Expected scientific output

A revised set of interpretable scores:

```text
A28a_Cell_Cycle_Arrest
A28b_Secretory_Phenotype
A28c_Lysosomal_Remodelling
A28d_Chromatin_Association
A28e_Stress_Association
```

These should remain transcriptional signatures and should not be equated automatically with direct measurements of senescent-cell burden.

---

## `108EvM` — Independent replication of TPE-OLD using matched Hi-C and RNA-seq

**Priority: ★★★★★**

### Background

The reported `108DvN` finding is among the most interesting chromatin results:

\[
\beta=+0.203,\quad p=5.08\times10^{-4}
\]

for the 1–5 Mb chromosome-end-associated expression effect after Hi-C compartment and gene-density adjustment.

An independent multi-omic replication would materially strengthen this result.

### Public dataset

- [GSE133292 — Three-dimensional genome reorganization during cellular senescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292)
- [Supplementary data directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE133nnn/GSE133292/suppl/)

This resource includes human BJ fibroblast RNA-seq, Hi-C and chromatin profiling. Public records describe downloadable expression counts and contact maps at multiple resolutions. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3905164&utm_source=openai))

### Analysis plan

Prespecify chromosome-end distance intervals:

| Region | Distance from chromosome end |
|---|---:|
| Classical TPE | 0–1 Mb |
| Primary TPE-OLD | 1–5 Mb |
| Extended region | 5–10 Mb |
| Interior reference | Greater than 10 Mb |

Adjust for:

- Baseline expression.
- Local gene density.
- Chromosome identity.
- Hi-C compartment.
- GC content.
- Gene length.
- Mappability where available.

Use chromosome-arm-aware genomic block permutations to account for spatial dependence.

### Primary endpoint

Adjusted senescence-associated expression difference in the prespecified 1–5 Mb interval.

### Critical boundary

A chromosome-end association is not direct proof that telomere shortening causes altered gene expression.

Without measured telomere lengths, use:

```text
bot_MISS[MATCHED_TELOMERE_LENGTH_NOT_AVAILABLE]
```

---

## `108EvN` — Nuclear lamina-associated domains versus subtelomeric ageing

**Priority: ★★★★★**

### Hypothesis

Part of the apparent TPE-OLD signal reflects broader changes in lamina-associated chromatin domains rather than chromosome-end distance alone.

### Public datasets

- [GSE49341 — Lamin B1 genomic binding redistribution during senescence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49341)
- [GSE36616 — Lamin B1 and senescence-associated chromatin landscape](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36616)
- [GSE133292 — Senescence Hi-C and transcriptomics](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292)

The first two provide public Lamin B1 chromatin-binding resources. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49341&utm_source=openai))

### Analysis plan

Compare nested statistical models:

\[
M_0:\Delta Expression\sim Distance+Covariates
\]

\[
M_1:\Delta Expression\sim Distance+LAD+Covariates
\]

\[
M_2:\Delta Expression\sim Distance+LAD+
Compartment+Covariates
\]

where `LAD` denotes lamina-associated domain annotation.

Evaluate:

- Change in the chromosome-end coefficient.
- Incremental explanatory power.
- Genomic block-bootstrap confidence intervals.
- Sensitivity to the source of LAD annotations.

### Primary endpoint

Attenuation of the 1–5 Mb chromosome-end association after incorporating lamina-associated chromatin annotation.

### Scientific importance

This directly connects two of the repository's most interesting findings:

- Nuclear-envelope ageing.
- Subtelomeric transcriptional dysregulation.

Because the LAD maps and expression profiles may come from different fibroblast models, distinguish cross-dataset annotation from matched-sample evidence.

---

## `108EvO` — Chromatin deterioration and directly measured repetitive-element transcription

**Priority: ★★★★☆**

### Background

`108DvO` previously reported indirect evidence involving chromatin maintenance and transcriptional sensor signatures, while direct repeat quantification remained unresolved.

### Hypothesis

Loss of chromatin-maintenance expression is associated with increased aggregate repetitive-element transcription during cellular senescence.

### Public dataset

- [GSE133292 — Senescence-associated transcriptome and chromatin changes](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292)
- [Example RNA-seq sample and processed-data description](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3905164)

The deposited data description explicitly identifies expression tables containing genes and repetitive elements, making this a promising alternative to relying exclusively on indirect expression proxies. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3905164&utm_source=openai))

### Analysis plan

Use deposited quantitative expression tables to examine:

- Aggregate repetitive-element expression.
- Chromatin-maintenance module expression.
- Quiescence versus senescence differences.
- Earlier versus deeper senescence differences.
- Sensitivity to normalization and sequencing coverage.

### Primary endpoint

Association between the frozen `A29_Chromatin_Maintenance` score and aggregate repeat-associated transcription.

### Mechanistic ceiling

Repeat-associated RNA expression does not establish genomic mobilization, insertion events or translation.

This study may help resolve part of the earlier `bot_MISS` boundary without requiring the previously unavailable BAM-based analysis.

---

# Track V — Longevity, cellular composition and proteostasis

---

## `108EvP` — Longitudinal validation of centenarian-associated methylation loci

**Priority: ★★★★★**

### Background

`108DvQ` identified five FDR-significant CpGs in a small centenarian comparison.

The critical next question is whether the same methylation patterns arise during ordinary ageing within individuals.

### Public datasets

- [GSE73115 — Ten-year longitudinal epigenetic follow-up in older adults](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73115)
- [GSE276957 — Existing centenarian and offspring methylation cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957)

`GSE73115` provides repeated whole-blood methylation measurements from 1997 and 2007 using the Illumina 450K platform. ([ncbi.nlm.nih.gov](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73115&utm_source=openai))

### Prespecified targets

| Gene | CpG | Previous reported FDR |
|---|---|---:|
| `PDCD1` | `cg07281781` | 0.0114 |
| `NFKB1` | `cg21583111` | 0.0119 |
| `TCF7` | `cg06175418` | 0.0223 |
| `CD28` | `cg20725586` | 0.0287 |
| `LAG3` | `cg01820374` | 0.0287 |

### Analysis plan

- Establish exact 450K–EPICv2 probe overlap.
- Confirm genomic coordinates and annotation.
- Calculate within-participant methylation changes.
- Adjust for available blood-cell composition estimates.
- Compare longitudinal direction against the previous cross-sectional result.
- Investigate whether batch and collection year are identifiable separately.

### Primary endpoint

Ten-year within-person methylation change for each measurable candidate CpG.

### Interpretation framework

| Result | Interpretation |
|---|---|
| Same direction | Compatible with ordinary ageing |
| Opposite direction | Candidate exceptional-longevity divergence |
| Statistically equivalent to zero | No meaningful longitudinal change within the prespecified margin |
| Wide confidence interval | Unresolved |
| Probe unavailable | Explicit missing modality |

This design cannot independently establish a longevity-specific mechanism, but it can challenge that interpretation.

---

## `108EvQ` — Cellular decomposition of the genome-maintenance ageing paradox

**Priority: ★★★★★**

### Background

`108DvA` found no significant ageing effect for replication fidelity and chromosome structure inside mature myonuclei.

The remaining question is which other populations contribute to the bulk-muscle result.

### Public datasets

- [GSE167186 — Bulk and single-nucleus muscle ageing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186)
- [GSE270703 — Spatial muscle transcriptomics](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270703)
- [GSE117525 — Independent bulk muscle cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525)

### Analysis plan

For existing modules `M01–M04`, estimate contributions from:

1. Within-cell-type transcriptional changes.
2. Cell-population proportion differences.
3. Cell-type-by-age interactions.
4. Proliferation-associated transcription.
5. Residual unexplained differences.

Conceptually:

\[
\Delta Y_{\text{bulk}}=
\Delta Y_{\text{composition}}+
\Delta Y_{\text{within-cell}}+
\Delta Y_{\text{interaction}}
\]

Use donor-level uncertainty propagation and evaluate the stability of estimated cell fractions.

### Primary endpoint

Estimated proportion of the bulk ageing association attributable to cellular composition.

### Proposed output

A **Cellular Attribution Atlas** for the existing 30 maintenance modules.

This would be more informative than simply reporting another bulk RNA-seq differential-expression result.

---

## `108EvR` — Proteostasis network redistribution rather than global chaperonin collapse

**Priority: ★★★★☆**

### Background

The previous CCT/TRiC collapse hypothesis was not supported convincingly.

A productive alternative is to ask whether the wider proteostasis network changes while CCT/TRiC remains relatively stable.

### Hypothesis

Ageing and exercise are associated with redistribution among protein-quality-control systems rather than uniform failure of the entire proteostasis network.

### Public datasets

- [GSE117525 — Frailty and resistance training](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525)
- [GSE165630 — Lifelong training in elderly skeletal muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165630)
- [GSE126865 — Physical inactivity](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126865)
- [GSE175495 — Active younger and older adults](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175495)

`GSE165630` provides an additional public resource comparing sedentary older adults with long-term endurance- and resistance-trained older adults. ([ncbi.nlm.nih.gov](https://ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165630&utm_source=openai))

### Proposed submodules

| Module | Biological system |
|---|---|
| `P01` | CCT/TRiC |
| `P02` | HSP70-associated chaperones |
| `P03` | HSP90-associated chaperones |
| `P04` | Small heat-shock proteins |
| `P05` | Proteasome core |
| `P06` | Proteasome regulatory particles |
| `P07` | Lysosomal maintenance |
| `P08` | Autophagy-associated transcription |
| `P09` | Endoplasmic-reticulum protein folding |
| `P10` | Mitochondrial protein-quality control |

### Analysis plan

Separately estimate:

- Mean expression.
- Within-module coordination.
- Between-donor variability.
- Intermodule correlations.
- Exercise-associated changes.
- Physical-inactivity-associated changes.

### Primary endpoint

Differential proteostasis-module associations after adjustment for cellular composition and mitochondrial abundance.

Use equivalence tests where sufficiently powered before declaring a module preserved.

---

# Track VI — Predictive transportability and integrated adjudication

---

## `108EvS` — Cross-cohort molecular resilience prediction without chronological-age dependence

**Priority: ★★★★★**

### Background

`108DvS` demonstrated severe external failure of transcriptomic age clocks.

One reported model produced:

\[
R^2=-151.40
\]

This suggests that constructing another chronological-age regression model on the same design would have limited scientific value.

### Hypothesis

Predicting an observed muscle impairment or resilience phenotype using frozen molecular modules generalizes better than predicting chronological age from unrestricted gene-expression features.

### Public datasets

| Role | Dataset | Link |
|---|---|---|
| Primary model development | `GSE117525` | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) |
| External impairment comparison | `GSE167186` | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186) |
| Approximately age-matched resilience comparison | `GSE174106` | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174106) |
| Physical activity comparison | `GSE165630` | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165630) |
| Activity perturbation sensitivity | `GSE126865` | [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126865) |

### Candidate models

| Model | Features |
|---|---|
| `E0` | Intercept or prevalence baseline |
| `E1` | Available demographic covariates |
| `E2` | OXPHOS module |
| `E3` | Nuclear-envelope modules |
| `E4` | Cellular senescence module |
| `E5` | Calcium-handling modules |
| `E6` | Previous 30-module atlas |
| `E7` | Composition-adjusted modules |
| `E8` | Within-sample pathway ranks |
| `E9` | Prespecified compact resilience panel |

### Validation architecture

- Nested donor-level cross-validation.
- Frozen external test cohorts.
- Training-only scaling and feature selection.
- No normalization using the combined training and test cohorts.
- Explicit platform-shift reporting.
- No threshold selection using external test outcomes.
- Separate analyses for materially different phenotype definitions.

### Primary metrics

- AUROC.
- Area under the precision-recall curve.
- Balanced accuracy.
- Brier score.
- Calibration slope.
- Calibration intercept.
- Bootstrap confidence intervals.

### Important distinction

Frailty, sarcopenia, athletic status and muscle preservation are related but nonidentical phenotypes.

Cross-phenotype performance must be reported as **transportability evidence**, not identical-endpoint clinical validation.

### Proposed output

```text
Molecular_Resilience_Score_v1
```

This should be a research benchmark, not a clinical diagnostic tool.

---

## `108EvT` — Molecular Resilience Atlas 4.0 and final evidence adjudication

**Priority: ★★★★★**

This is the proposed integrative study for the entire suite.

### Objective

Combine the existing 72 studies and the 19 preceding proposed analyses into a transparent, independently auditable evidence matrix.

### Inputs

- Existing `108B` results.
- Existing `108Cv` results.
- Existing `108Dv` results.
- Existing `108F` results.
- All completed `108EvA–S` results.
- Public source datasets used by those studies.

No new biological observations are required.

### Proposed 16 evidence dimensions

| Axis | Evidence type |
|---|---|
| `E01` | Cross-sectional ageing |
| `E02` | Longitudinal ageing |
| `E03` | Independent cohort replication |
| `E04` | Cross-platform replication |
| `E05` | Direct protein abundance |
| `E06` | Direct metabolite abundance |
| `E07` | Cell-type specificity |
| `E08` | Spatial localization |
| `E09` | Exercise responsiveness |
| `E10` | Disuse responsiveness |
| `E11` | Frailty or sarcopenia association |
| `E12` | Epigenetic persistence |
| `E13` | Chromatin architecture |
| `E14` | Confounding robustness |
| `E15` | External prediction |
| `E16` | Negative-control and equivalence evidence |

### Proposed expanded evidence grading

| Grade | Definition |
|---|---|
| **A+** | Independent replication across multiple cohorts and multiple relevant measurement modalities, with strong confounding controls |
| **A** | Replicated association with consistent direction and suitable statistical support |
| **B** | Supported association with incomplete external or mechanistic validation |
| **C** | Context-dependent or predominantly exploratory evidence |
| **D** | Contradicted hypothesis or adequately powered evidence against a meaningful effect |
| **U** | Uncertain because of insufficient precision or statistical power |
| **M** | Required modality or dataset unavailable |
| **X** | Invalidated by confounding, leakage, annotation error or nonidentifiability |

The addition of **Grade U** is particularly important. A nonsignificant result should not automatically be classified as a falsified hypothesis.

### Candidate targets for adjudication

| Target | Previous evidence | Main question in Atlas 4.0 |
|---|---|---|
| Nuclear lamina | A+ | Does it survive cellular-composition adjustment? |
| Nuclear pore complex | A+ | Does it replicate in frailty and independent ageing cohorts? |
| OXPHOS | A+/A | How much is attributable to physical inactivity? |
| NAD+ | A/B | Do expression proxies agree with directly measured metabolites? |
| Cellular senescence | A | Is it specific to senescence? |
| `STIM1` | Emerging | Is the CpG independently responsive and persistent? |
| `ATP2A2` | Nominal | Does independent evidence support the calcium-handling association? |
| TPE-OLD | B | Does it survive independent data and LAD adjustment? |
| CCT/TRiC | D | Is equivalence demonstrated or is uncertainty still substantial? |
| DNA repair | Context-dependent | How much is explained by population composition? |
| Centenarian methylation | Emerging | Is the signature distinct from ordinary longitudinal ageing? |
| Molecular resilience prediction | Unresolved | Does predictive information generalize across cohorts? |

---

# 4. Consolidated public dataset registry

The following **19 distinct GEO accessions** support the proposed suite. Several were not explicitly listed in the supplied v3.1.0 README, while others are reused for genuinely different analytical questions.

## 4.1 Human muscle ageing, exercise and frailty

| Dataset | Modality | Primary application | Public link |
|---|---|---|---|
| `GSE117525` | Microarray | Ageing, frailty, training | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525) |
| `GSE1428` | Microarray | Independent young–older comparison | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE1428) |
| `GSE175495` | RNA-seq | Muscle and adipose ageing | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE175495) |
| `GSE174106` | RNA-seq | Biological muscle ageing | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174106) |
| `GSE126865` | RNA-seq | Bed rest and disuse | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126865) |
| `GSE151066` | RNA-seq | Acute exercise in older adults | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151066) |
| `GSE165630` | RNA-seq | Lifelong physical training | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165630) |
| `GSE330697` | RNA-seq | Fitness-dependent ageing | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330697) |
| `GSE28422` | Microarray | Acute versus chronic resistance exercise | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE28422) |
| `GSE167186` | Bulk and snRNA-seq | Cellular muscle ageing | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE167186) |
| `GSE270703` | Spatial transcriptomics | Spatial exercise responses | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE270703) |

## 4.2 Epigenomics and molecular memory

| Dataset | Modality | Primary application | Public link |
|---|---|---|---|
| `GSE114763` | EPIC methylation | Resistance-training memory | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE114763) |
| `GSE268211` | EPIC methylation | HIIT memory | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268211) |
| `GSE60655` | DNA methylation | Endurance training | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60655) |
| `GSE180433` | RRBS | Mouse nucleus-specific methylation | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE180433) |
| `GSE73115` | 450K methylation | Longitudinal blood ageing | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE73115) |
| `GSE276957` | EPICv2 methylation | Centenarian methylation | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276957) |

## 4.3 Senescence, chromatin and nuclear architecture

| Dataset | Modality | Primary application | Public link |
|---|---|---|---|
| `GSE133292` | Hi-C, RNA-seq, ATAC-seq, ChIP-seq | Independent multi-omic senescence analysis | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292) |
| `GSE173879` | scRNA-seq | Senescence heterogeneity | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE173879) |
| `GSE282425` | scRNA-seq | Senescence context specificity | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE282425) |
| `GSE268487` | RNA-seq | Senescence versus quiescence | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268487) |
| `GSE49341` | ChIP-seq | Lamin B1 redistribution | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE49341) |
| `GSE36616` | ChIP-seq | Senescence-associated lamina and chromatin | [Dataset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE36616) |

**Registry total: 23 distinct GEO accessions** — 11 muscle expression/spatial resources, six methylation resources and six chromatin/senescence resources.

---

# 5. Recommended implementation priorities

I would not execute all 20 studies simultaneously. Instead, I recommend four implementation phases.

## Phase 1 — High-value independent replication

| Order | Study | Reason |
|---:|---|---|
| 1 | `108EvA` | Independent nuclear-envelope transcriptional replication |
| 2 | `108EvD` | Frailty association |
| 3 | `108EvF` | Separating ageing from physical inactivity |
| 4 | `108EvI` | Follow-up of the STIM1 CpG |
| 5 | `108EvM` | Independent TPE-OLD replication |

These studies have particularly favorable scientific value relative to their computational demands.

## Phase 2 — Cellular and biological specificity

| Order | Study | Reason |
|---:|---|---|
| 6 | `108EvB` | Cellular origin of nuclear ageing |
| 7 | `108EvQ` | Genome-maintenance composition decomposition |
| 8 | `108EvK` | Senescence specificity |
| 9 | `108EvP` | Longitudinal methylation |
| 10 | `108EvE` | Approximately age-matched muscle preservation |

## Phase 3 — Multi-modal mechanistic discrimination

| Order | Study | Reason |
|---:|---|---|
| 11 | `108EvC` | Spatial transcriptomics |
| 12 | `108EvG` | Acute molecular responsiveness |
| 13 | `108EvH` | NAD transcriptional compensation |
| 14 | `108EvJ` | Epigenetic persistence |
| 15 | `108EvL` | Senescence heterogeneity |
| 16 | `108EvN` | Lamina–chromatin relationship |
| 17 | `108EvO` | Direct repeat-expression evidence |
| 18 | `108EvR` | Proteostasis network redistribution |

## Phase 4 — Integrated validation

| Order | Study | Reason |
|---:|---|---|
| 19 | `108EvS` | External predictive transportability |
| 20 | `108EvT` | Molecular Resilience Atlas 4.0 |

---

# 6. Proposed statistical governance — ENTER-SIS 4.2

I recommend extending the existing governance contract with an explicit replication and uncertainty framework.

```yaml
programme: EC-2026
suite: 108Ev
proposed_version: 4.0.0
governance: ENTER-SIS-4.2

data:
  PUBLIC_DATA_ONLY: true
  CONTROLLED_ACCESS_DATA: false
  SYNTHETIC_BIOLOGICAL_OBSERVATIONS: false
  FABRICATED_OBSERVATIONS: false
  REQUIRE_SOURCE_ACCESSION: true
  REQUIRE_SAMPLE_METADATA_AUDIT: true
  REQUIRE_INPUT_SHA256: true
  REQUIRE_OUTPUT_SHA256: true

statistics:
  BAR_INCREMENT: 0
  BH_FDR_THRESHOLD: 0.05
  CONFIDENCE_LEVEL: 0.95
  MIN_MONTE_CARLO_PERMUTATIONS: 10000
  EXACT_PERMUTATION_WHEN_FEASIBLE: true
  BOOTSTRAP_ITERATIONS: 10000
  REQUIRE_EFFECT_SIZE: true
  REQUIRE_CONFIDENCE_INTERVAL: true
  REQUIRE_PRESPECIFIED_PRIMARY_ENDPOINT: true
  REQUIRE_MULTIPLICITY_FAMILY: true

replication:
  FREEZE_GENE_SETS_BEFORE_VALIDATION: true
  REQUIRE_COHORT_OVERLAP_AUDIT: true
  REQUIRE_INDEPENDENT_DONOR_AUDIT: true
  REUSED_COHORT_IS_INDEPENDENT_REPLICATION: false
  CROSS_MODAL_REPLICATION_EQUALS_DIRECT_REPLICATION: false
  REPORT_NEGATIVE_RESULTS: true

inference:
  DONOR_LEVEL_INFERENCE: true
  CELL_LEVEL_PSEUDOREPLICATION: false
  SPOT_LEVEL_PSEUDOREPLICATION: false
  TECHNICAL_REPLICATES_AS_DONORS: false
  REQUIRE_BATCH_IDENTIFIABILITY: true
  REQUIRE_EQUIVALENCE_FOR_PRESERVATION_CLAIMS: true
  NONSIGNIFICANCE_EQUALS_FALSIFICATION: false

prediction:
  NESTED_CROSS_VALIDATION: true
  TRAINING_ONLY_PREPROCESSING: true
  DONOR_GROUPED_SPLITS: true
  EXTERNAL_TEST_SET_LOCKED: true
  REQUIRE_CALIBRATION: true
  REQUIRE_BASELINE_COMPARISON: true

interpretation:
  TRANSCRIPTION_EQUALS_METABOLITE: false
  TRANSCRIPTION_EQUALS_PROTEIN_ABUNDANCE: false
  ASSOCIATION_EQUALS_CAUSATION: false
  BIOMARKER_EQUALS_THERAPEUTIC_TARGET: false
  MISSING_EQUALS_ZERO: false
```

## Additional `bot_MISS` ledger

| Sentinel | Meaning |
|---|---|
| `bot_MISS[PHENOTYPE_NOT_PUBLIC]` | Required participant phenotype is not provided |
| `bot_MISS[PROBE_NOT_ON_ARRAY]` | Exact target CpG absent from the platform |
| `bot_MISS[DONOR_ID_UNRESOLVED]` | Donor pairing cannot be established |
| `bot_MISS[INSUFFICIENT_BIOLOGICAL_REPLICATES]` | Independent biological replication inadequate |
| `bot_MISS[BATCH_CONFOUNDED_WITH_PHENOTYPE]` | Biological and technical effects cannot be separated |
| `bot_MISS[EXTERNAL_ENDPOINT_NOT_COMPARABLE]` | External outcome cannot support identical-endpoint validation |
| `bot_MISS[MATCHED_TELOMERE_LENGTH_NOT_AVAILABLE]` | Direct telomere measurement unavailable |
| `bot_MISS[MATCHED_METABOLOMICS_NOT_AVAILABLE]` | Expression cannot be directly compared with matched metabolites |
| `bot_MISS[COHORT_OVERLAP_UNRESOLVED]` | Independence of two datasets cannot be established |
| `bot_MISS[GENOME_BUILD_MAPPING_AMBIGUOUS]` | Cross-build genomic mapping cannot be resolved reliably |

---

# 7. Proposed repository structure

```text
enter-conjectures/
├── docs/
│   ├── Programme_EC2026_108Ev_Design.md
│   ├── Programme_EC2026_108Ev_Preregistration.md
│   ├── AUDIT_108Ev_v4.md
│   ├── DATASET_REGISTRY_108Ev.csv
│   ├── COHORT_OVERLAP_108Ev.csv
│   └── STATISTICAL_ANALYSIS_PLAN_108Ev.md
│
├── notebooks/
│   └── Programme_108Ev_20Studies.ipynb
│
├── src/enter_conjectures/
│   └── suite_108ev/
│       ├── __init__.py
│       ├── config.py
│       ├── data_registry.py
│       ├── data_fetch.py
│       ├── metadata_audit.py
│       ├── module_registry.py
│       ├── statistics.py
│       ├── meta_analysis.py
│       ├── phase1_replication.py
│       ├── phase2_cellular.py
│       ├── phase3_multiomics.py
│       ├── phase4_prediction.py
│       ├── evidence_adjudication.py
│       └── finalize.py
│
├── studies/
│   ├── 108Ev_run_suite.py
│   ├── 108EvA_nuclear_envelope_replication/
│   ├── 108EvB_celltype_nuclear_ageing/
│   ├── 108EvC_spatial_nuclear_remodelling/
│   ├── 108EvD_nuclear_frailty/
│   ├── 108EvE_fixed_age_muscle_resilience/
│   ├── 108EvF_disuse_ageing_decomposition/
│   ├── 108EvG_exercise_response_dynamics/
│   ├── 108EvH_nad_compensation/
│   ├── 108EvI_stim1_methylation_validation/
│   ├── 108EvJ_calcium_epigenetic_memory/
│   ├── 108EvK_senescence_specificity/
│   ├── 108EvL_senescence_heterogeneity/
│   ├── 108EvM_tpe_old_replication/
│   ├── 108EvN_lamina_subtelomere_architecture/
│   ├── 108EvO_repeat_expression_chromatin/
│   ├── 108EvP_longitudinal_immune_methylation/
│   ├── 108EvQ_genome_maintenance_decomposition/
│   ├── 108EvR_proteostasis_redistribution/
│   ├── 108EvS_resilience_transportability/
│   └── 108EvT_molecular_resilience_atlas_v4/
│
├── results/
│   └── 108Ev/
│       ├── studies/
│       ├── figures/
│       ├── audit/
│       ├── dataset_manifest.json
│       ├── cohort_overlap_matrix.csv
│       ├── evidence_matrix.csv
│       ├── bot_MISS_ledger.json
│       ├── MASTER_REPORT_108Ev.md
│       ├── MASTER_SUMMARY_108Ev.json
│       └── SHA256_MANIFEST_108Ev.json
│
└── tests/
    ├── test_108ev_metadata.py
    ├── test_108ev_statistics.py
    ├── test_108ev_independence.py
    ├── test_108ev_leakage.py
    ├── test_108ev_provenance.py
    └── test_108ev_evidence_grades.py
```

---

# 8. Proposed computational resource requirements

These are approximate planning estimates for analyses using deposited processed datasets wherever possible, not measured execution benchmarks.

| Analysis category | Suggested RAM | Working storage | Colab suitability |
|---|---:|---:|---|
| Bulk microarray | 8 GB | 2–10 GB | Excellent |
| Processed bulk RNA-seq | 8–16 GB | 5–20 GB | Excellent |
| EPIC methylation arrays | 16–32 GB | 10–30 GB | Good |
| Single-nucleus RNA-seq | 16–32 GB | 10–40 GB | Good with sparse matrices |
| Spatial transcriptomics | 16–32 GB | 5–20 GB | Good |
| Processed Hi-C | 32–64 GB | 20–100 GB | Conditional |
| ChIP-seq processed tracks | 16–32 GB | 10–40 GB | Good |
| Meta-analysis | 8 GB | Under 5 GB | Excellent |
| Nested predictive validation | 16–32 GB | Under 10 GB | Good |

I would prioritize the deposited count matrices, normalized expression tables, processed spatial matrices and processed chromatin tracks over raw sequencing reprocessing for the initial implementation.

---

# 9. Six proposed publication-quality figures

| Figure | Title | Studies |
|---|---|---|
| **Figure 1** | Nuclear-envelope ageing from bulk tissue to spatial and cellular resolution | `108EvA–E` |
| **Figure 2** | Molecular triangulation of chronological ageing, physical inactivity and exercise | `108EvF–H` |
| **Figure 3** | Calcium-handling methylation during training, detraining and retraining | `108EvI–J` |
| **Figure 4** | Senescence specificity, cellular heterogeneity and genome architecture | `108EvK–O` |
| **Figure 5** | Longitudinal methylation, cellular composition and proteostasis redistribution | `108EvP–R` |
| **Figure 6** | External prediction and Molecular Resilience Atlas 4.0 | `108EvS–T` |

---

# 10. My strongest recommendations

If research resources permit only five studies initially, I would prioritize the following.

| Rank | Study | Scientific value |
|---:|---|---|
| **1** | **`108EvF` — Disuse versus ageing** | Could fundamentally alter the interpretation of multiple existing ageing-associated pathways. |
| **2** | **`108EvM` — Independent TPE-OLD replication** | Tests one of the most distinctive findings using an independent multi-omic fibroblast dataset. |
| **3** | **`108EvE` — Biological ageing at fixed chronological age** | Moves the programme beyond conventional young-versus-old comparisons, provided public phenotype labels are available. |
| **4** | **`108EvN` — Nuclear lamina versus chromosome-end architecture** | Connects two otherwise separate discoveries into a falsifiable biological explanation. |
| **5** | **`108EvK` — Senescence specificity** | Tests whether the only reported universal ageing module actually measures senescence rather than generic stress. |

The **single most useful newly identified dataset** for extending this programme is arguably [GSE133292](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133292), because its complementary transcriptomic, chromatin and genomic architecture resources could support four proposed studies: `108EvK`, `108EvM`, `108EvN` and `108EvO`.

The most useful human muscle dataset for broad clinical-phenotype-oriented follow-up is [GSE117525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE117525), because it combines ageing, frailty and longitudinal exercise-training observations.

---

**Overall recommendation:** Position Suite `108Ev` as the programme's independent replication, biological discrimination and falsification suite, rather than another discovery-only atlas.

If completed, the repository would have the following proposed architecture:

| Suite | Studies | Scientific role |
|---|---:|---|
| `108B` | 12 | Initial hypothesis discovery |
| `108Cv` | 20 | Multi-tissue atlas and replication |
| `108Dv` | 20 | Single-cell and multi-omic evaluation |
| `108F` | 20 | Clinical and molecular adjudication |
| **`108Ev`** | **20** | **Independent replication, mechanistic discrimination and resilience validation** |
| **Programme EC-2026 total** | **92** | **Molecular Resilience Atlas 4.0** |

The central scientific question should evolve from **“Which molecular pathways change with age?”** to **“Which molecular changes remain associated with functional deterioration after separating chronological age, physical inactivity, cellular composition, measurement platform and generic cellular stress?”**

That distinction would make the proposed programme substantially more informative and scientifically defensible.