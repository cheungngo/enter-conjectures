# `enter-conjectures-grader` (`v2.0.0`)

> **Deterministic Two-Axis Study Rigor, Finding Evidence & Conjecture Grading Engine for Programme EC-2026 (`cheungngo/enter-conjectures` `v16.0.0`)**  
> **Governance**: `ENTER-SIS 4.3` (`PUBLIC_DATA_ONLY=true` · `CONTROLLED_ACCESS_DATA=false` · `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=false` · `DONOR_LEVEL_INFERENCE=true` · `BAR_INCREMENT=0` · `bot_MISS != 0.0` · `TWO_AXIS_DECOUPLING=true`)  
> **Live Verified Coverage**: **371 / 371 studies** across all **17 suites** (**259** Core `v1`–`v10` + **112** New `v11`–`v16` across `083E`, `083F`, `083G`, `083H`, `109A`, `109B`), **371 primary study findings**, **37 sub-study conjectures & hypotheses** (`083H` `H01`–`H17` + `109B` `H01`–`H20`), **29 / 29 Atlas v9.0 targets/modules** (zero `NaN` grades), and **10 programmatically verified cross-suite drift audits** (`DRIFT-01`–`DRIFT-10`).

---

## 1. What's New in `v2.0.0` (Upgraded for `enter-conjectures v16.0.0`)

`v2.0.0` is a full architectural upgrade from `v1.0.0` (259 studies / 11 suites) to **`cheungngo/enter-conjectures v16.0.0`** (371 studies / 17 suites):

1. **Full Extraction & Regrading of All 6 New Suites (`112` New Studies, `v11.0.0`–`v16.0.0`)**:
   - **`083E`** (12 studies, `083EvA`–`083EvL`): Three-arm vascular/metabolic/senescence live reconciliation (`083DE_EVIDENCE_MATRIX.csv`).
   - **`083F`** (20 studies, `083FvA`–`083FvT`): Integrative longevity genomics v2.0 (SRL isoforms, MitoRNA/OXPHOS joint M0/M1/M2, arterial quercetin RCT `GSE278420`, metformin 4-context atlas, 10-vector muscle resilience geometry).
   - **`083G`** (20 studies, `083GvA`–`083GvT`): Dynamic molecular resilience & repeated disuse memory (`GSE310344`, `GSE224900`, `PROOF`, 24×12 SVD atlas) with explicit `outcome_class` mapping.
   - **`083H`** (24 studies, `083HvA`–`083HvX` + **17 conjectures `H01`–`H17`**): Multilayer brain/glial redox, circadian, translational buffering, chromatin, evolutionary opposition, and 170-row multi-signal genetic adjudication.
   - **`109A`** (24 studies, `109AvA`–`109AvX`): Comparative cancer genomics, HIV host immunogenomics & molecular compensation (MC38 provenance, amphibian BRCA1/BARD1, POLE hypermutation, natural PD-1 loss, hummingbird MHC-I, cXnorep39, hippo Ig).
   - **`109B`** (12 studies, `109BvA`–`109BvL` + **20 hypotheses `109B-H01`–`109B-H20`**): Comparative cancer × HIV host molecular resilience atlas v2.0.
2. **Dedicated New-Suites & Sub-Study Conjecture Ledgers**:
   - `outputs/new_suites_112_findings.csv/.json` spotlights all 112 newly added studies (`cohort_wave = NEW_V11_TO_V16`).
   - `outputs/conjecture_hypothesis_grades_37.csv/.json` grades every explicit sub-study conjecture (`083H` `H01`–`H17`) and hypothesis (`109B` `H01`–`H20`) individually, preventing parent-study grades (`A`/`B`) from masking unassayed (`M`) or non-identifiable (`U`) sub-claims.
3. **New `PROVENANCE_CONFOUNDED` Confounder Class**: Added to `ConfounderFlag` for MC38 genomic subline provenance confounding (`109AvA`, `109BvA`, `109B-H01`), applying the same anti-inflation `Tier B` cap and `-10.0` penalty as composition/proliferation confounding.
4. **Expanded Cross-Suite Drift Auditor (`DRIFT-01`–`DRIFT-10`)**: Added `DRIFT-08` (status vocabulary proliferation across `083E`–`109B`), `DRIFT-09` (`083F` `LIVE_COMPLETED` co-occurring with non-empty `bot_miss_witnesses`), and `DRIFT-10` (`109B` study-vs-hypothesis granularity masking).
5. **Dual-Mode `python3 -O` Safe Test Suite**: All tests in `tests/test_grader.py` use explicit `pytest.fail(...)` checks (zero bare `assert`s), passing identically under both `python3 -m pytest` and `python3 -O -m pytest`.

---

## 2. Repository Structure

```text
enter-conjectures-grader/
├── LICENSE                                      # MIT License
├── README.md                                    # Full v2.0.0 specification, live tables & audit
├── pyproject.toml                               # PEP 621 metadata & `enter-grade` CLI entry point
├── requirements.txt                             # Runtime & test dependencies (pandas, numpy, pytest)
├── src/
│   └── enter_conjectures_grader/
│       ├── __init__.py                          # Public Python API exports (v2.0.0)
│       ├── schemas.py                           # ENTER-SIS 4.3 Enums, Dataclasses, RFC 8259 JSON, SHA-256
│       ├── rubric.py                            # Deterministic Axis 1, Axis 2 & Conjecture grading engine
│       ├── extractors.py                        # Live parsers for all 17 suites (371 studies) & 37 conjectures
│       ├── atlas_adjudicator.py                 # Atlas v9.0 adjudicator (29 targets) & DRIFT-01..10 audit
│       └── cli.py                               # CLI (`enter-grade run` / `enter-grade audit`)
├── tests/
│   └── test_grader.py                           # Dual-mode (python3 & python3 -O) invariant & output tests
└── outputs/                                     # Pre-generated live run against enter-conjectures v16.0.0
    ├── study_grades_371.csv / .json             # Axis 1 grades for all 371 studies across 17 suites
    ├── finding_grades_all_371_studies.csv/.json # Axis 2 grades + 0-100 scores for all 371 study findings
    ├── new_suites_112_findings.csv / .json      # Dedicated spotlight on the 112 new studies (083E-109B)
    ├── conjecture_hypothesis_grades_37.csv/.json# Individual grades for 083H (H01-H17) & 109B (H01-H20)
    ├── atlas_v9_target_grades_29.csv / .json    # Unified Atlas v9.0 grades for all 29 targets (zero NaNs)
    ├── legacy_drift_audit.csv / .json           # All 10 programmatically verified drift/bug records
    ├── GRADING_MASTER_REPORT.md                 # Executive summary, 17-suite matrix & ranked tables
    └── SHA256_MANIFEST.json                     # Cryptographic SHA-256 manifest of all 13 output files
```

---

## 3. Complete Specification of the Two-Axis Grading Architecture

### Axis 1: Study-Level Grading (`StudyGradeRecord`)

Axis 1 evaluates **methodological execution and audit rigor**, strictly independent of whether the biological conjecture was supported or refuted.

- **`execution_status`** (strict 3-value enum, normalizing 15+ legacy/per-suite status strings while preserving `raw_status_original`):
  - `LIVE_COMPLETE` — All primary endpoints executed live with `bot_miss_count == 0`.
  - `PARTIAL_BOT_MISS` — Primary endpoints executed live, with $\ge 1$ explicit `bot_MISS` or Stage-2 boundary witness (`bot_MISS != 0.0`).
  - `STAGED_COLAB` — Multi-GB execution staged for Colab without local live summary outputs yet.
- **`audit_status`** (strict 5-value enum): `CERTIFIED` | `GUARDED` | `CAPPED` | `CONFOUNDED` | `UNAUDITED`.
- **`rigor_score` (0–100) & `rigor_tier`**:

| Component | Max Pts | Deterministic Rule |
| :--- | ---: | :--- |
| Live Execution Completeness | 25.0 | `LIVE_COMPLETE` = 25.0 · `PARTIAL_BOT_MISS` = 18.0 · `STAGED_COLAB` = 8.0 |
| Donor-Level Inference | 20.0 | Donor-level biological replicate (no cell/sample pseudoreplication) = 20.0; else 5.0 |
| Confounder / Covariate Control | 15.0 | Age/sex/RIN/PC/DTHHRDY/cell-fraction adjustment = 15.0; else 6.0 |
| Cohort & Modal Breadth | 15.0 | Base 6.0 + 5.0 ($\ge 2$ cohorts/datasets) + 4.0 (multi-omic, cross-species/ancestry, or RCT) |
| Multiple-Testing Control | 10.0 | BH-FDR / Holm-FWER / exact permutation = 10.0; else 3.0 |
| Negative Control / TOST / Perm | 10.0 | Explicit negative control, TOST equivalence, or block permutation = 10.0; else 3.0 |
| Cryptographic Provenance | 5.0 | Verified `SHA256_MANIFEST*.json` = 5.0; else 0.0 |
| **Total** | **100.0** | **`S1_GOLD`** ($\ge 88$) · **`S2_HIGH`** ($76\text{–}87.9$) · **`S3_STANDARD`** ($62\text{–}75.9$) · **`S4_EXPLORATORY`** ($< 62$) · **`S5_STAGED_ONLY`** (`STAGED_COLAB`) |

---

### Axis 2: Finding, Conjecture & Target-Level Grading

Axis 2 evaluates **what the empirical evidence supports** using a strict 9-level base tier, three orthogonal structured modifier columns, and a peer-review calibrated 0–100 3-axis score.

#### Base Evidence Tier (`finding_tier` — Strict 9-Level Enum)

| Tier | Label | Deterministic Admission Criteria |
| :---: | :--- | :--- |
| **`A++`** | Causal-Genetic + Multi-Modal Replicated | Multi-modal replication + `cis-MR FDR < 0.05` + Wakefield `PP.H4 >= 0.80` + `confounder_flag == PASS` + no `PP.H3 >= 0.50` trap |
| **`A+`** | Multi-Omic / Interventional Replicated | Cross-modal (protein/metabolite/organ-chip/RCT) convergence + independent-cohort replication + `confounder_flag == PASS` |
| **`A`** | Independently Replicated (Confounder-Controlled) | Independently replicated within modality after donor-level & confounder control |
| **`B`** | Context-Specific or Heterogeneous Replication | Single-axis replication, high heterogeneity ($I^2 \ge 50\%$), `CONTEXT_DEPENDENT`, or confounder-capped (`CONFOUNDED` / `PROVENANCE_CONFOUNDED`) |
| **`C`** | Preliminary / Nominal / Exploratory | Single-cohort, nominal, `EXPLORATORY_ONLY`, or `DIRECTIONAL_ONLY` |
| **`D`** | Refuted / TOST-Null / Negative Control | Empirically falsified, TOST-equivalent to null, or confirmed negative control (`TCP1`/CCT) |
| **`X`** | Replicated Directional Contradiction | Replicated opposite-sign effect across cohorts, tissues, or modalities (e.g., `LMNB1`, `TENSION_PRESERVED`) |
| **`U`** | Assayed but Underpowered / Unresolved | Assayed but `UNDERPOWERED`, `INCONCLUSIVE`, or `NON_IDENTIFIABLE` (`NOT_IDENTIFIABLE`) |
| **`M`** | Unassayed Modality (`bot_MISS`) | Unassayed primary modality (`bot_MISS`, `NOT_MEASURED`, `STAGED_COLAB`; strictly `bot_MISS != 0.0`) |

#### Structured Orthogonal Modifier Columns (Never Concatenated into Tier Strings)
- `causal_genetic_flag`: `COLOC_H4_CONFIRMED` | `MR_FDR_ONLY` | `LD_BYSTANDER_H3` | `NULL` | `M`
- `confounder_flag`: `PASS` | `COMPOSITION_CONFOUNDED` | `DTHHRDY_ATTENUATED` | `PROLIFERATION_CONFOUNDED` | `PROVENANCE_CONFOUNDED` | `M`
- `intervention_flag`: `REVERSED` | `NULL_TOST` | `ANTAGONIZED` | `BACKFIRE_GUARDED` | `M`

#### Peer-Review 3-Axis Calibration (0–100) & Composite Priority Formula

$$\text{CompositePriority} = \operatorname{clip}_{[0, 100]}\!\Big(0.25 \cdot \text{Novelty} + 0.35 \cdot \text{Impact} + 0.40 \cdot \text{Robustness} - 0.50 \cdot \sum \text{Penalties}\Big)$$

Explicit forensic penalties: `LD_BYSTANDER_H3` ($-12.0$), `COMPOSITION_CONFOUNDED` / `PROLIFERATION_CONFOUNDED` / `PROVENANCE_CONFOUNDED` ($-10.0$), `DUAL_BACKFIRE_GUARDED` ($-8.0$), `DTHHRDY_ATTENUATED` ($-6.0$ to $-8.0$), `HIGH_HETEROGENEITY_I2` ($-5.0$), `METFORMIN_ANTAGONIZED` ($-4.0$).

---

## 4. Live Verified Results Against `cheungngo/enter-conjectures v16.0.0`

### 4.1 Suite-by-Suite Finding Tier Matrix (All 17 Suites, 371 Studies)

| Suite | Wave | N | A++ | A+ | A | B | C | D | X | U | M | Mean Priority |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **108B** | CORE (v1–v10) | 12 | 0 | 2 | 0 | 2 | 8 | 0 | 0 | 0 | 0 | 66.4 |
| **108Cv** | CORE (v1–v10) | 20 | 0 | 1 | 11 | 0 | 7 | 0 | 1 | 0 | 0 | 72.7 |
| **108Dv** | CORE (v1–v10) | 20 | 0 | 3 | 2 | 4 | 11 | 0 | 0 | 0 | 0 | 69.5 |
| **108F** | CORE (v1–v10) | 20 | 0 | 6 | 2 | 0 | 8 | 2 | 0 | 2 | 0 | 72.8 |
| **108Ev** | CORE (v1–v10) | 20 | 0 | 0 | 4 | 7 | 6 | 2 | 0 | 1 | 0 | 70.4 |
| **108Hv** | CORE (v1–v10) | 26 | 0 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 0 | 66.8 |
| **108G** | CORE (v1–v10) | 20 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | 0 | 0 | 77.6 |
| **083D** | CORE (v1–v10) | 8 | 0 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 1 | 81.7 |
| **ENTERGENO** | CORE (v1–v10) | 34 | 0 | 1 | 23 | 3 | 3 | 0 | 3 | 1 | 0 | 76.9 |
| **CROSSWALK_ENTERGENO** | CORE (v1–v10) | 59 | 0 | 23 | 17 | 0 | 0 | 6 | 12 | 1 | 0 | 82.1 |
| **108I** | CORE (v1–v10) | 20 | 0 | 4 | 5 | 3 | 5 | 1 | 1 | 1 | 0 | 75.3 |
| **`083E`** | **NEW (v11–v16)** | **12** | 0 | **2** | **2** | 0 | 0 | **4** | 0 | **1** | **3** | **72.2** |
| **`083F`** | **NEW (v11–v16)** | **20** | 0 | **10** | 0 | **1** | **4** | **3** | 0 | **2** | 0 | **82.4** |
| **`083G`** | **NEW (v11–v16)** | **20** | 0 | **4** | 0 | **6** | **3** | 0 | 0 | **5** | **2** | **70.9** |
| **`083H`** | **NEW (v11–v16)** | **24** | 0 | **5** | **8** | **1** | **6** | **1** | **3** | 0 | 0 | **77.3** |
| **`109A`** | **NEW (v11–v16)** | **24** | 0 | **2** | **5** | **9** | **7** | 0 | 0 | **1** | 0 | **72.1** |
| **`109B`** | **NEW (v11–v16)** | **12** | 0 | **5** | **4** | **2** | **1** | 0 | 0 | 0 | 0 | **80.6** |
| **TOTAL** | **17 Suites** | **371** | **0** | **78** | **92** | **50** | **84** | **26** | **20** | **15** | **6** | — |

### 4.2 Axis 1 Study-Level Summary (All 371 Studies)
- **Execution Status**: `LIVE_COMPLETE` = **211** · `PARTIAL_BOT_MISS` = **157** · `STAGED_COLAB` = **3**
- **Audit Status**: `CERTIFIED` = **323** · `GUARDED` = **21** · `CAPPED` = **15** · `CONFOUNDED` = **9** · `UNAUDITED` = **3**
- **Study Rigor Tier**: `S1_GOLD` = **325** · `S2_HIGH` = **43** · `S5_STAGED_ONLY` = **3**

### 4.3 Deep-Dive: The 6 New Suites (`083E`–`109B`, 112 Studies + 37 Sub-Study Conjectures)
- **Suite `083E` (12 studies)**: High falsification discipline — **4** clean `D` nulls (`083EvC`, `083EvE`, `083EvF`, `083EvI`), **3** honest `M` boundaries (`083EvH`, `083EvJ` retired API, `083EvL`), **2** `A+` (`083EvD` 17,382-sample GTEx composition-adjusted association, `083EvK` OpenFDA/CT.gov v2), and **2** `A` (`083EvA`, `083EvB`).
- **Suite `083F` (20 studies)**: Highest mean priority (**82.4**) among new suites — **10** `A+` multi-omic/interventional studies led by `083FvQ` (Metformin 4-context atlas, **94.4**), `083FvS` (Arterial quercetin exact-randomization RCT `GSE278420`, **94.4**), and `083FvA` (SRL isoform usage + M11 calcium handling, **94.1**). `DRIFT-09` caught 6 studies (`083FvA`, `D`, `F`, `H`, `M`, `N`) labeled `LIVE_COMPLETED` despite carrying active `bot_miss_witnesses` and normalized them honestly to `PARTIAL_BOT_MISS`.
- **Suite `083G` (20 studies)**: Explicit `outcome_class` taxonomy yields **4** `A+` replicated associations (`083GvN` **92.0**, `083GvA` repeated disuse memory **91.9**, `083GvT` 24×12 SVD atlas **89.9**, `083GvC` biological vs chronological aging **87.8**), **6** `B` context/confounded findings, **5** `U` underpowered/inconclusive, and **2** honest `M` (`083GvL`, `083GvM`).
- **Suite `083H` (24 studies + 17 conjectures `H01`–`H17`)**: **5** `A+` (`083HvU` **90.9**, `083HvQ` **90.7**, `083HvP` **88.9**, etc.), **8** `A`, **3** `X` contradictions, **1** `D` null (`083HvB`). Across its 17 explicit conjectures (`outputs/conjecture_hypothesis_grades_37.csv`), **2** reach `A` (`083H-H09` senescence proliferation mimicry, `083H-H15` SRL isoform maintenance), **3** reach `B` (`H01`, `H05`, `H13`), and **12** remain conservative `C` (Stage-2 gated or RNA-proxy only).
- **Suite `109A` (24 studies)**: Comparative cancer × HIV foundation — **2** `A+`, **5** `A`, **9** `B` (including `109AvA` capped at `B` under `PROVENANCE_CONFOUNDED`), **7** `C` exploratory, **1** `U` (`109AvJ`).
- **Suite `109B` (12 studies + 20 hypotheses `109B-H01`–`109B-H20`)**: Strong mean priority (**80.6**) — **5** `A+` (`109BvD` natural PD-1 loss & irAE **90.9**, `109BvB`, `109BvC`, `109BvF`, `109BvL`), **4** `A`, **2** `B` (`109BvA` `PROVENANCE_CONFOUNDED`, `109BvJ` `COMPOSITION_CONFOUNDED`), **1** `C` (`109BvK`). Sub-hypothesis grading (`DRIFT-10`) surfaces **10** `A`, **4** `B`, **2** `C`, **1** `U` (`109B-H03` unannotated *Spea* BRCA1), and **3** `M` (`109B-H14`, `109B-H16`, `109B-H17` `NOT_MEASURED`).

### 4.4 Cross-Suite Drift & Bug Audit (`DRIFT-01`–`DRIFT-10`)
All 10 issues (`DRIFT-01`–`DRIFT-07` from `v1`–`v10` plus `DRIFT-08`–`DRIFT-10` from `v11`–`v16`) are verified programmatically in `outputs/legacy_drift_audit.csv`.

---

## 5. Installation, CLI Usage & Verification

```bash
# Install editable with pytest
pip install -e ".[dev]"

# Run full grading pipeline against cheungngo/enter-conjectures v16.0.0
enter-grade run --repo /path/to/enter-conjectures --out outputs/

# Run cross-suite drift & bug audit only
enter-grade audit --repo /path/to/enter-conjectures

# Dual-mode test verification (standard and optimized -O mode)
python3 -m pytest -v
python3 -O -m pytest -v
```

### Python API Example
```python
from pathlib import Path
from enter_conjectures_grader import (
    extract_all_studies,
    extract_all_conjectures,
    grade_study,
    grade_finding,
    grade_conjecture_hypothesis,
    adjudicate_atlas_v9,
    audit_legacy_drift,
)

repo = Path("/path/to/enter-conjectures")
raw_studies = extract_all_studies(repo)                 # 371 studies across 17 suites
study_grades = [grade_study(ev) for ev in raw_studies]  # Axis 1
finding_grades = [grade_finding(ev, sg) for ev, sg in zip(raw_studies, study_grades)]  # Axis 2
conjectures = [grade_conjecture_hypothesis(c) for c in extract_all_conjectures(repo)]  # 37 claims
atlas_v9 = adjudicate_atlas_v9(repo)                    # 29 targets, zero NaNs
drift = audit_legacy_drift(repo)                        # DRIFT-01..10
```
