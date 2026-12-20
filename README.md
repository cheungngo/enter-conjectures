---
schema: ENTER-AGENT-README/1.0
repository: cheungngo/enter-conjectures
programme: EC-2026
version: 16.0.0
atlas_edition: "Molecular Resilience Atlas 16.0"
governance_spec: "ENTER-SIS 4.2 / 4.3"
total_studies: 371
total_suites: 17
pytest_count: 132
pytest_modes: ["python3 -m pytest", "python3 -O -m pytest"]
public_data_only: true
controlled_access_data: false
synthetic_biological_observations: false
missing_as_zero: false
bar_increment: 0
strict_rfc8259_json: true
companion_repos:
  grader: "https://github.com/cheungngo/enter-conjectures-grader"
  grader_version: "2.0.0"
  methods_engine: "https://github.com/cheungngo/enter-genomics"
  lockfile: "integration/enter_ec.lock.json"
---

# `cheungngo/enter-conjectures` (`v16.0.0`) — LLM & Autonomous Agent Specification

> **Programme EC-2026 · Molecular Resilience Atlas 16.0**  
> **Scope:** **371 empirical studies** across **17 suites** (`108B` → `109B`) testing ageing, longevity, proteostasis, comparative cancer genomics, HIV host immunogenomics, and molecular resilience conjectures strictly on **100% open-access public data** under **`ENTER-SIS 4.2 / 4.3`** governance.  
> **Companion Automated Grader:** [`cheungngo/enter-conjectures-grader`](https://github.com/cheungngo/enter-conjectures-grader) (`v2.0.0`) — deterministic Two-Axis Study Rigor & Finding Evidence Grading Engine covering all **371/371 studies**, **37 sub-study conjectures**, **29 Atlas v9.0 targets**, and **10 cross-suite drift audits (`DRIFT-01`–`DRIFT-10`)**.

---

## 1. Quick Orientation for LLM Bots & Autonomous Agents

This document is structured as a **machine-navigable contract** so LLM agents, research bots, and automated pipelines can parse, query, verify, re-execute, or grade `enter-conjectures` without hallucinating file paths, misinterpreting missingness, or conflating study rigor with biological confirmation.

### 1.1 Hard Invariants (Mandatory Agent Guardrails)

Any bot or agent reading, summarizing, or extending this repository **MUST** obey these seven invariants:

| Invariant | Canonical Flag / Rule | Agent Parsing & Reasoning Requirement |
| :--- | :--- | :--- |
| **1. Typed Missingness** | `MISSING_AS_ZERO = False` (`bot_MISS != 0.0`) | Never treat `bot_MISS[...]` tokens, `null` JSON fields, or unassayed modalities as `0.0`, `p = 1.0`, or biological absence. Always preserve `zero_imputed: false`. |
| **2. Two-Axis Decoupling** | `TWO_AXIS_DECOUPLING = True` | Never conflate **Axis 1 (Study Rigor: `S1_GOLD`–`S5_STAGED_ONLY`)** with **Axis 2 (Finding Evidence Tier: `A++`–`M`)**. A gold-standard `S1_GOLD` study can produce a `D` (Refuted/Null) or `U` (Underpowered) finding. |
| **3. Non-Equivalence of `p > 0.05`** | TOST Required | Never classify `p > 0.05` as "no effect" or "equivalent to null" unless an explicit TOST equivalence test passes (`EQUIVALENT_WITHIN_MARGIN` / `EQUIVALENT_TO_NULL`). Otherwise classify as `INCONCLUSIVE` / `U`. |
| **4. Donor-Level Inference** | `DONOR_LEVEL_INFERENCE = True` | Never cite cell-level or sample-level pseudoreplicated p-values over donor-level pseudobulk / CR2-clustered / exact donor sign-flip results. |
| **5. Strict RFC 8259 JSON** | `allow_nan = False` | Reject bare `NaN`, `Infinity`, or `-Infinity` tokens in any JSON artifact. Always parse with `parse_constant` rejection and serialize with `allow_nan=False`. |
| **6. Dual-Mode Verification** | `python3` & `python3 -O` | Never rely on bare `assert` statements in verification gates (stripped under `python3 -O`). All new tests and gates must use explicit `pytest.fail(...)` or `raise RuntimeError(...)`. |
| **7. Immutable Prior Suites** | `PRIOR_STUDIES_PRESERVED` | When adding a new suite, never overwrite or mutate results from prior suites (`108B`–`109B`). Version-bump cleanly and record upgrades in `docs/AUDIT_<suite>_v<N>.md`. |

### 1.2 Fast-Path Decision Tree for Agents

- **Want pre-graded, normalized tables across all 371 studies without writing custom parsers?**  
  → Use [`cheungngo/enter-conjectures-grader`](https://github.com/cheungngo/enter-conjectures-grader) (`outputs/study_grades_371.json`, `outputs/finding_grades_all_371_studies.json`, `outputs/conjecture_hypothesis_grades_37.json`, `outputs/atlas_v9_target_grades_29.json`).
- **Want to verify cryptographic integrity of this repo offline?**  
  → Run `python3 -m pytest -q && python3 -O -m pytest -q` (expects **`132 passed`** in both modes).
- **Want raw empirical JSON/CSV outputs for a specific study ID (e.g., `109AvN`, `109BvD`, `083HvP`)?**  
  → Look up the suite's `results/<SUITE>/` directory in **Section 2** and read `<STUDY_ID>_*.json` + `SHA256_MANIFEST*.json`.
- **Want to inspect known cross-suite schema quirks before writing a parser?**  
  → Read **Section 5.3 (`DRIFT-01`–`DRIFT-10`)** first.

---

## 2. Master 17-Suite Machine-Indexable Registry (`371` Studies)

Every suite in `enter-conjectures v16.0.0` maps deterministically to a Python package under `src/enter_conjectures/`, a CLI runner under `studies/`, a results directory under `results/`, a cryptographic SHA-256 manifest, an audit document under `docs/`, and a portable Jupyter notebook under `notebooks/`.

| # | Suite ID | Wave | Studies | Release | Governance | Package (`src/enter_conjectures/`) | CLI Runner (`studies/`) | Results Dir & Manifest | Audit Doc (`docs/`) |
| :-: | :--- | :--- | :-: | :---: | :---: | :--- | :--- | :--- | :--- |
| 1 | **`108B`** | `CORE_V1_V10` | 12 | `v2.0.0` | `ENTER-SIS 4.0` | `pipeline_108B.py` | `studies/108Bv*/` | `results/108Bv*/` · `results/SHA256_MANIFEST.json` | `AUDIT_v1_to_v2.md` |
| 2 | **`108Cv`** | `CORE_V1_V10` | 20 | `v2.1.0` | `ENTER-SIS 4.1` | `suite_108cv/` (7 mods) | `108Cv_run_suite.py` | `results/108Cv/` · `SHA256_MANIFEST.json` | `AUDIT_108Cv_v2_to_v2_1.md` |
| 3 | **`108Dv`** | `CORE_V1_V10` | 20 | `v3.1.0` | `ENTER-SIS 4.1` | `suite_108dv/` (5 mods) | `108Dv_run_suite.py` | `results/108Dv/` · `SHA256_MANIFEST_108Dv.json` | `AUDIT_108Dv_108F_v3.md` |
| 4 | **`108F`** | `CORE_V1_V10` | 20 | `v3.2.0` | `ENTER-SIS 4.1` | `suite_108f/` (7 mods) | `108F_run_suite.py` | `results/108F/` · `SHA256_MANIFEST_108F.json` | `AUDIT_108Dv_108F_v3.md` |
| 5 | **`108Ev`** | `CORE_V1_V10` | 20 | `v4.0.0` | `ENTER-SIS 4.2` | `suite_108ev/` (7 mods) | `108Ev_run_suite.py` | `results/108Ev/` · `SHA256_MANIFEST_108Ev.json` | `AUDIT_108Ev_v4.md` |
| 6 | **`108Hv`** | `CORE_V1_V10` | 26 | `v5.0.0` | `ENTER-SIS 4.2` | `suite_108hv/` (7 mods) | `108Hv_run_suite.py` | `results/108Hv/` · `SHA256_MANIFEST_108Hv.json` | `AUDIT_108Hv_v5.md` |
| 7 | **`108G`** | `CORE_V1_V10` | 20 | `v6.0.0` | `ENTER-SIS 4.2` | `suite_108g/` (8 mods) | `108G_run_suite.py` | `results/108G/` · `SHA256_MANIFEST_108G.json` | `AUDIT_108G_v6.md` |
| 8 | **`083D`** | `CORE_V1_V10` | 8 | `v7.0.0` | `ENTER-SIS 4.2` | `suite_083d/` (9 mods) | `083D_run_suite.py` | `results/083D/` · `SHA256_MANIFEST_083D.json` | `AUDIT_083D_v7.md` |
| 9 | **`ENTERGENO`** | `CORE_V1_V10` | 34 | `v8.0.0` | `ENTER-SIS 4.2` | `suite_entergeno/` (2 mods) | `entergeno_run_suite.py` | `results/entergeno/` · `SHA256_MANIFEST_entergeno.json` | `AUDIT_entergeno_v8.md` |
| 10 | **`CROSSWALK_ENTERGENO`** | `CORE_V1_V10` | 59 | `v9.0.0` | `ENTER-SIS 4.2` | `suite_crosswalk_entergeno/` (2 mods) | `crosswalk_entergeno_run_suite.py` | `results/crosswalk_entergeno/` · `SHA256_MANIFEST_crosswalk_entergeno.json` | `AUDIT_crosswalk_entergeno_v9.md` |
| 11 | **`108I`** | `CORE_V1_V10` | 20 | `v10.0.0` | `ENTER-SIS 4.2` | `suite_108i/` (8 mods) | `108I_run_suite.py` | `results/108I/` · `SHA256_MANIFEST_108I.json` | `AUDIT_108I_v10.md` |
| 12 | **`083E`** | `NEW_V11_V16` | 12 | `v11.0.0` | `ENTER-SIS 4.2` | `suite_083e/` (13 mods) | `083E_run_suite.py` | `results/083E/` · `SHA256_MANIFEST_083E.json` | `AUDIT_083E_v11.md` |
| 13 | **`083F`** | `NEW_V11_V16` | 20 | `v12.0.0` | `ENTER-SIS 4.2` | `suite_083f/` (5 mods) | `083F_run_suite.py` | `results/083F/` · `SHA256_MANIFEST.json` | `AUDIT_083F_v12.md` |
| 14 | **`083G`** | `NEW_V11_V16` | 20 | `v13.0.0` | `ENTER-SIS 4.2` | `suite_083g/` (5 mods) | `083G_run_suite.py` | `results/083G/` · `SHA256_MANIFEST.json` | `AUDIT_083G_v13.md` |
| 15 | **`083H`** | `NEW_V11_V16` | 24 | `v14.0.0` | `ENTER-SIS 4.3` | `suite_083h/` (11 mods) | `083H_run_suite.py` | `results/083H/` · `SHA256_MANIFEST_083H.json` | `AUDIT_083H_v14.md` |
| 16 | **`109A`** | `NEW_V11_V16` | 24 | `v15.1.0` | `ENTER-SIS 4.3` | `suite_109a/` (8 mods) | `109A_run_suite.py` | `results/109A/` · `SHA256_MANIFEST_109A.json` | `AUDIT_109A_v15.md` |
| 17 | **`109B`** | `NEW_V11_V16` | 12 | `v16.0.0` | `ENTER-SIS 4.2` | `suite_109b/` (6 mods) | `109B_run_suite.py` | `results/109B/` · `SHA256_MANIFEST_109B.json` | `AUDIT_109B_v16.md` |
| **Total** | **17 Suites** | **2 Waves** | **371** | **`v16.0.0`** | **ENTER-SIS 4.3** | **113 Python files** | **16 unified CLIs** | **964 result files · 17 manifests** | **25 docs** |

> **Arithmetic Check:** `12 + 20 + 20 + 20 + 20 + 26 + 20 + 8 + 34 + 59 + 20` (`259` Core) `+ 12 + 20 + 20 + 24 + 24 + 12` (`112` New) `= 371` studies.

---

## 3. Repository Layout & Deterministic File Discovery

```text
enter-conjectures/
├── README.md                                  # This agent-first specification (v16.0.0)
├── pyproject.toml                             # PEP 621 metadata (version = "16.0.0")
├── requirements.txt                           # Core scientific stack (numpy, pandas, scipy, etc.)
├── LICENSE                                    # MIT License
├── integration/
│   └── enter_ec.lock.json                     # Pinned schema ENTER-EC-LOCK/1.0 (version, study counts, algorithms)
├── src/enter_conjectures/
│   ├── __init__.py                            # __version__ = "16.0.0", __suites__ (17-tuple)
│   ├── data_fetch.py                          # Shared public GEO/NCBI/Ensembl HTTP caching helpers
│   ├── pipeline_108B.py                       # Suite 108B pipeline
│   └── suite_{108cv,108dv,108f,108ev,108hv,108g,083d,entergeno,crosswalk_entergeno,108i,083e,083f,083g,083h,109a,109b}/
├── studies/
│   ├── 108BvA_*/ ... 108BvL_*/                # Suite 108B per-study folders
│   └── {108Cv,108Dv,108F,108Ev,108Hv,108G,083D,entergeno,crosswalk_entergeno,108I,083E,083F,083G,083H,109A,109B}_run_suite.py
├── notebooks/                                 # 17 portable, AST-verified Jupyter/Colab notebooks (1 per suite)
├── results/                                   # 964 verified JSON, CSV, 300-DPI PNG, and SHA-256 manifest files
├── docs/                                      # 16 forensic AUDIT_*.md reports + 4 master summaries + 5 design specs
└── tests/                                     # 7 pytest modules (132/132 PASS under python3 & python3 -O)
    ├── test_enter_conjectures.py              # Cross-repo regression, lockfile, CLI & manifest suite
    └── test_suite_{083f,083g,083h,108i,109a,109b}.py
```

### 3.1 Deterministic Glob Patterns for Bots

- **Find repo version & active suites:** `import enter_conjectures; enter_conjectures.__version__, enter_conjectures.__suites__`
- **Find lockfile contract:** `integration/enter_ec.lock.json`
- **Find all cryptographic manifests:** `results/**/SHA256_MANIFEST*.json`
- **Find study JSONs for newer suites (`083F`–`109B`):** `results/<SUITE>/<SUITE_PREFIX>*.json` (excluding `*MASTER*`, `*MANIFEST*`, `*LEDGER*`)
- **Find study CSV tables:** `results/<SUITE>/tables/*.csv` and `results/<SUITE>/*.csv`
- **Find 300-DPI publication figures:** `results/<SUITE>/figures/*.png`
- **Find forensic upgrade audits:** `docs/AUDIT_*.md`

---

## 4. Machine-Readable Artifact Schemas & Parsing Recipes

### 4.1 Canonical Study JSON Schema (`ENTER-SIS 4.2 / 4.3`, Suites `083F`–`109B`)

```json
{
  "study_id": "109BvA",
  "title": "MC38 Genomic Provenance & Immunotherapy Reproducibility Atlas",
  "status": "PARTIAL_LIVE_WITH_BOT_MISS",
  "outcome_class": "CONFOUNDED",
  "evidence_grade": "B",
  "governance": {
    "GOVERNANCE_SPEC": "ENTER-SIS 4.2",
    "PUBLIC_DATA_ONLY": true,
    "CONTROLLED_ACCESS_DATA": false,
    "SYNTHETIC_BIOLOGICAL_OBSERVATIONS": false,
    "MISSING_AS_ZERO": false,
    "BAR_INCREMENT": 0
  },
  "bot_miss_witnesses": [
    {
      "sentinel": "bot_MISS[...]",
      "status": "bot_MISS",
      "zero_imputed": false,
      "reason": "Explicit provenance boundary description"
    }
  ]
}
```

> **Parser Note (`bot_MISS` Witness Keys):** Across suites, witness objects use `"zero_imputed": false` (`083G`, `083H`, `109A`, `109B`) or `"imputed_as_zero": false` (`109A` legacy helper). Always assert `w.get("zero_imputed") is False or w.get("imputed_as_zero") is False` — never default missing keys to `False`.

### 4.2 Canonical SHA-256 Manifest Formats

Manifests under `results/**/SHA256_MANIFEST*.json` appear in two deterministic shapes:
1. **Rich object format** (`083H`, `109A`, `109B`, etc.): `{"files": {"rel/path.json": {"sha256": "<hex>", "bytes": 1234}}}`
2. **Flat map format** (earlier suites): `{"files": {"rel/path.json": "<hex>"}}` or top-level `{"rel/path.json": "<hex>"}`

### 4.3 Copy-Pasteable Python Parsing & Verification Snippet for Agents

```python
import hashlib
import json
from pathlib import Path
from typing import Any, Dict


def strict_json_load(path: Path) -> Any:
    """RFC 8259 strict loader rejecting NaN / Infinity / -Infinity."""
    def _reject(token: str) -> None:
        raise ValueError(f"Non-RFC8259 constant {token!r} in {path}")
    obj = json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject)
    json.dumps(obj, allow_nan=False)
    return obj


def verify_manifest(manifest_path: Path) -> int:
    """Verify every file listed in a SHA256_MANIFEST*.json relative to its parent directory."""
    base = manifest_path.parent
    data = strict_json_load(manifest_path)
    files: Dict[str, Any] = data.get("files", data) if isinstance(data, dict) else {}
    checked = 0
    for rel, meta in files.items():
        if not isinstance(rel, str) or rel in ("programme", "suite", "version", "file_count", "n_files"):
            continue
        expected_sha = meta["sha256"] if isinstance(meta, dict) else meta
        expected_bytes = meta.get("bytes") if isinstance(meta, dict) else None
        fp = base / rel
        if not fp.exists():
            raise FileNotFoundError(f"Missing manifest artifact: {fp}")
        raw = fp.read_bytes()
        if expected_bytes is not None and len(raw) != expected_bytes:
            raise ValueError(f"Byte-size mismatch for {fp}: {len(raw)} != {expected_bytes}")
        if hashlib.sha256(raw).hexdigest() != expected_sha:
            raise ValueError(f"SHA-256 mismatch for {fp}")
        checked += 1
    return checked
```

---

## 5. Companion Grading & Methods Ecosystem

### 5.1 Automated Grading with [`cheungngo/enter-conjectures-grader`](https://github.com/cheungngo/enter-conjectures-grader) (`v2.0.0`)

LLM bots and downstream synthesis pipelines **should not invent ad-hoc grades** from raw study prose. Instead, pair this repository with [`cheungngo/enter-conjectures-grader`](https://github.com/cheungngo/enter-conjectures-grader) (`v2.0.0`), which parses all **17 suites / 371 studies**, **37 explicit sub-study conjectures (`083H` `H01`–`H17` + `109B` `H01`–`H20`)**, and **29 Atlas v9.0 targets** deterministically under `ENTER-SIS 4.3`.

#### Two-Axis Grading Contract

- **Axis 1 — Study Rigor (`StudyGradeRecord`):**
  - `execution_status`: `LIVE_COMPLETE` (`211`) · `PARTIAL_BOT_MISS` (`157`) · `STAGED_COLAB` (`3`)
  - `audit_status`: `CERTIFIED` (`323`) · `GUARDED` (`21`) · `CAPPED` (`15`) · `CONFOUNDED` (`9`) · `UNAUDITED` (`3`)
  - `rigor_score` (`0–100`) → `rigor_tier`: **`S1_GOLD`** ($\ge 88$, `325`) · **`S2_HIGH`** ($76\text{–}87.9$, `43`) · **`S3_STANDARD`** ($62\text{–}75.9$) · **`S4_EXPLORATORY`** ($< 62$) · **`S5_STAGED_ONLY`** (`3`)
- **Axis 2 — Finding, Conjecture & Target Evidence (`finding_tier`, strict 9-level enum):**
  - **`A++`** (Causal-Genetic `cis-MR FDR < 0.05` + `PP.H4 >= 0.80` + Multi-Modal, `0`) · **`A+`** (Multi-Omic / Interventional Replicated, `78`) · **`A`** (Independently Replicated & Confounder-Controlled, `92`) · **`B`** (Context-Specific / Heterogeneous / Confounder-Capped, `50`) · **`C`** (Preliminary / Nominal / Exploratory, `84`) · **`D`** (Refuted / TOST-Null / Negative Control, `26`) · **`X`** (Replicated Directional Contradiction, `20`) · **`U`** (Assayed, Underpowered / Non-Identifiable, `15`) · **`M`** (Unassayed `bot_MISS`, `6`).
- **Three Orthogonal Structured Modifier Flags (never concatenated into tier strings):**
  - `causal_genetic_flag`: `COLOC_H4_CONFIRMED` | `MR_FDR_ONLY` | `LD_BYSTANDER_H3` | `NULL` | `M`
  - `confounder_flag`: `PASS` | `COMPOSITION_CONFOUNDED` | `DTHHRDY_ATTENUATED` | `PROLIFERATION_CONFOUNDED` | `PROVENANCE_CONFOUNDED` | `M`
  - `intervention_flag`: `REVERSED` | `NULL_TOST` | `ANTAGONIZED` | `BACKFIRE_GUARDED` | `M`
- **Composite Priority Score (`0–100`):**
  $$\text{CompositePriority} = \operatorname{clip}_{[0, 100]}\!\Big(0.25 \cdot \text{Novelty} + 0.35 \cdot \text{Impact} + 0.40 \cdot \text{Robustness} - 0.50 \cdot \sum \text{Penalties}\Big)$$
  Penalties: `LD_BYSTANDER_H3` (`-12.0`), `COMPOSITION_CONFOUNDED` / `PROLIFERATION_CONFOUNDED` / `PROVENANCE_CONFOUNDED` (`-10.0`), `DUAL_BACKFIRE_GUARDED` (`-8.0`), `DTHHRDY_ATTENUATED` (`-6.0` to `-8.0`), `HIGH_HETEROGENEITY_I2` (`-5.0`), `METFORMIN_ANTAGONIZED` (`-4.0`).

#### Live `enter-conjectures-grader v2.0.0` Suite Matrix (All 17 Suites, `371` Studies)

| Suite | Wave | N | A++ | A+ | A | B | C | D | X | U | M | Mean Priority |
| :--- | :--- | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: | --: |
| `108B` | CORE | 12 | 0 | 2 | 0 | 2 | 8 | 0 | 0 | 0 | 0 | 66.4 |
| `108Cv` | CORE | 20 | 0 | 1 | 11 | 0 | 7 | 0 | 1 | 0 | 0 | 72.7 |
| `108Dv` | CORE | 20 | 0 | 3 | 2 | 4 | 11 | 0 | 0 | 0 | 0 | 69.5 |
| `108F` | CORE | 20 | 0 | 6 | 2 | 0 | 8 | 2 | 0 | 2 | 0 | 72.8 |
| `108Ev` | CORE | 20 | 0 | 0 | 4 | 7 | 6 | 2 | 0 | 1 | 0 | 70.4 |
| `108Hv` | CORE | 26 | 0 | 0 | 1 | 10 | 10 | 5 | 0 | 0 | 0 | 66.8 |
| `108G` | CORE | 20 | 0 | 6 | 5 | 2 | 5 | 2 | 0 | 0 | 0 | 77.6 |
| `083D` | CORE | 8 | 0 | 4 | 3 | 0 | 0 | 0 | 0 | 0 | 1 | 81.7 |
| `ENTERGENO` | CORE | 34 | 0 | 1 | 23 | 3 | 3 | 0 | 3 | 1 | 0 | 76.9 |
| `CROSSWALK_ENTERGENO` | CORE | 59 | 0 | 23 | 17 | 0 | 0 | 6 | 12 | 1 | 0 | 82.1 |
| `108I` | CORE | 20 | 0 | 4 | 5 | 3 | 5 | 1 | 1 | 1 | 0 | 75.3 |
| `083E` | NEW | 12 | 0 | 2 | 2 | 0 | 0 | 4 | 0 | 1 | 3 | 72.2 |
| `083F` | NEW | 20 | 0 | 10 | 0 | 1 | 4 | 3 | 0 | 2 | 0 | 82.4 |
| `083G` | NEW | 20 | 0 | 4 | 0 | 6 | 3 | 0 | 0 | 5 | 2 | 70.9 |
| `083H` | NEW | 24 | 0 | 5 | 8 | 1 | 6 | 1 | 3 | 0 | 0 | 77.3 |
| `109A` | NEW | 24 | 0 | 2 | 5 | 9 | 7 | 0 | 0 | 1 | 0 | 72.1 |
| `109B` | NEW | 12 | 0 | 5 | 4 | 2 | 1 | 0 | 0 | 0 | 0 | 80.6 |
| **TOTAL** | **17 Suites** | **371** | **0** | **78** | **92** | **50** | **84** | **26** | **20** | **15** | **6** | — |

#### Running the Grader Against This Repository

```bash
# Clone & install companion grader
git clone https://github.com/cheungngo/enter-conjectures-grader.git
cd enter-conjectures-grader && pip install -e ".[dev]"

# Grade all 371 studies, 37 conjectures & 29 Atlas v9.0 targets
enter-grade run --repo /path/to/enter-conjectures --out outputs/

# Run DRIFT-01..DRIFT-10 cross-suite schema & drift audit only
enter-grade audit --repo /path/to/enter-conjectures
```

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
studies = extract_all_studies(repo)                                          # 371 studies
axis1 = [grade_study(ev) for ev in studies]                                  # Study rigor
axis2 = [grade_finding(ev, sg) for ev, sg in zip(studies, axis1)]            # Finding evidence
conjectures = [grade_conjecture_hypothesis(c) for c in extract_all_conjectures(repo)]  # 37 claims
atlas_v9 = adjudicate_atlas_v9(repo)                                         # 29 targets (0 NaNs)
drift = audit_legacy_drift(repo)                                             # DRIFT-01..DRIFT-10
```

### 5.2 Companion Statistical Engine: `cheungngo/enter-genomics`

Suites `ENTERGENO`, `CROSSWALK_ENTERGENO`, `108I`, `083E`–`083H`, `109A`, and `109B` integrate directly with [`cheungngo/enter-genomics`](https://github.com/cheungngo/enter-genomics):
- **`enter_core`**: `adjust_pvalues(BH)`, `acat`, `pool_effects(RE_PM_HKSJ)`, `calibrated_deattenuated_r`, `leave_one_gene_out_jackknife`, `efficacy_gated_pareto_frontier`, `Lifted` / `bot_MISS` bridge.
- **`cgr_enter`**: `tost_equivalence_test`, `exact_donor_signflip_test`, `wild_cluster_bootstrap_paired`, `score_dual_backfire_reversal`.
- **`enter_cell`**: `donor_clustered_ols(CR2)`, cellular composition decomposition.
- **`enter_mr` & `enter_coloc`**: `wald_ratio`, `fieller_confidence_set`, `anderson_rubin_test`, `seesaw_coloc_power_budget`, `kriging_rss`.
- **`enter_spatial`**: `minimum_empirical_p`, spatial permutation nulls.
- **Pinned Crosswalk Algorithms (`integration/enter_ec.lock.json`)**: `ALG-01`–`ALG-10`, `ALG-11` (`ALG-mvldsc-cfa-residual`), `ALG-12` (`ALG-lincs-dual-backfire`), plus `ENTER-RESILIENCE` `RSL-R01`–`RSL-R20`.

### 5.3 Known Cross-Suite Schema & Drift Warnings (`DRIFT-01`–`DRIFT-10`)

LLM bots writing parsers across all 17 suites should account for the 10 programmatic drift items audited by `enter-conjectures-grader` (`outputs/legacy_drift_audit.csv`):
- **`DRIFT-08` (Status Vocabulary Proliferation):** Legacy and newer suites emit 15+ raw status strings (`LIVE_COMPLETED`, `COMPLETED_LIVE`, `COMPLETED_LIVE_WITH_BOUNDARY`, `PARTIAL_LIVE_WITH_BOT_MISS`, etc.). Normalize them to the 3-value `execution_status` enum (`LIVE_COMPLETE`, `PARTIAL_BOT_MISS`, `STAGED_COLAB`) using `bot_miss_count`.
- **`DRIFT-09` (`083F` `LIVE_COMPLETED` + `bot_MISS` Co-occurrence):** Six studies in `083F` (`083FvA`, `D`, `F`, `H`, `M`, `N`) carry `"status": "LIVE_COMPLETED"` while also recording non-empty `bot_miss_witnesses`. Always check `len(bot_miss_witnesses) > 0` to classify execution as `PARTIAL_BOT_MISS`.
- **`DRIFT-10` (`109B` Study vs. Hypothesis Granularity Masking):** Parent study grades in `109B` (`A`/`A+`) can mask individual sub-hypotheses that are unassayed (`M`: `109B-H14`, `H16`, `H17`) or underpowered (`U`: `109B-H03`). Always inspect `results/109B/109B_HYPOTHESIS_LEDGER.csv` (and `results/083H/` for `H01`–`H17`) when answering sub-claim queries.

---

## 6. CLI Verification, Hydration & Testing Matrix

### 6.1 Offline Full-Repository Verification (Zero Network Required)

```bash
pip install -e .

# Dual-mode test verification (MUST pass identically in both modes: 132/132 PASS)
python3 -m pytest -q
python3 -O -m pytest -q
```

### 6.2 Per-Suite CLI Entry Points

| Suite | Read-Only Summary / Integrity Verify | Live Re-Execution / Stage-2 Hydration |
| :--- | :--- | :--- |
| **`109B`** | `python3 studies/109B_run_suite.py summary` · `verify` | `python3 studies/109B_run_suite.py run` |
| **`109A`** | `python3 studies/109A_run_suite.py summary` · `verify` | `python3 studies/109A_run_suite.py hydrate-profile1` · `hydrate-stage2` · `run` |
| **`083H`** | `python3 studies/083H_run_suite.py summary` · `verify` | `python3 studies/083H_run_suite.py run` |
| **`083G`** | `python3 studies/083G_run_suite.py summary` · `verify` | `python3 studies/083G_run_suite.py run` |
| **`083F`** | `python3 studies/083F_run_suite.py summary` · `verify` | `python3 studies/083F_run_suite.py run` |
| **`083E`** | `python3 studies/083E_run_suite.py verify` | See `notebooks/Programme_083E_12Studies.ipynb` |
| **`108I`** | `python3 studies/108I_run_suite.py` | See `notebooks/Programme_108I_20Studies.ipynb` |
| **`CROSSWALK_ENTERGENO`** | `python3 studies/crosswalk_entergeno_run_suite.py` | Deterministic `enter-genomics` crosswalk |
| **`ENTERGENO`** | `python3 studies/entergeno_run_suite.py` | Deterministic `ENTER-RESILIENCE` suite |
| **`083D`** | `python3 studies/083D_run_suite.py summary` · `test` | `291/291` unit tests across `083DvA`–`083DvH` |
| **`108G`** | `python3 studies/108G_run_suite.py` | See `notebooks/Programme_108G_20Studies.ipynb` |
| **`108Hv` / `108Ev` / `108F` / `108Dv`** | `python3 studies/<SUITE>_run_suite.py --summary` | `--phase` flags (see each script's `--help`) |

---

## 7. Scientific Knowledge Index (Structured for Agent Retrieval)

### 7.1 Wave 2 — New Suites (`v11.0.0`–`v16.0.0`, `112` Studies)

- **Suite `109B` (`109BvA`–`109BvL`, 12 studies, `v16.0.0`, `ENTER-SIS 4.2`) — Comparative Cancer Genomics × HIV Host Immunogenomics & Molecular Resilience Atlas v2.0:**  
  Direct `enter_core` (`adjust_pvalues`, `acat`, `pool_effects`), `cgr_enter` (`tost_equivalence_test`), and `enter_cell` (`donor_clustered_ols` CR2) integration; **18/18 ledgers PASS**, **20 hypotheses**, **15 `bot_MISS` witnesses**, **6 300-DPI figures**, **35 SHA-256 files**. Key findings: `109BvA` confirms `GSE84264` is `YUMM` melanoma (MC38 provenance confounded, Grade `B`); `109BvB`–`109BvC` separate TCGA BRCA1/POLE/MMR hypermutator signatures (`A+`); `109BvD` isolates clinical irAE toxicity (`GSE186143`, `GSE78220`, `A+`); `109BvE`/`109BvH` audit HIV host immune exhaustion and leukocyte-confounded epigenetic aging; `109BvF` quantifies 4-cancer `B2M` genomic vs low-RNA discordance (`A+`); `109BvI` resolves `LINC01278` across 54 GTEx v8 tissues while logging `bot_MISS[CXNOREP39_NOT_RESOLVED]`.
- **Suite `109A` (`109AvA`–`109AvX`, 24 studies across 8 axes, `v15.1.0`, `ENTER-SIS 4.3`):**  
  **12/12 ledgers (`L33`–`L44`) PASS**, **19 conjectures (`109-H01`–`109-H19`)**, **10 300-DPI figures**, **64 SHA-256 files**, plus repo-native `stage2_hydration_109a.py` (31 Profile-1 URLs + 4 Stage-2 DepMap 24Q4/GEO archives with atomic `.part` staging, chunk-safe `LikelyLoF` parsing, and strict non-imputed finite BH-FDR). Key findings: *Pelobates fuscus* (`GCF_036172605.1`) `BRCA1=Absent, NBR1=Absent, BARD1=Retained` (`109AvD`); `POLE` vs MSI meta $\log_{10}(\text{TMB})$ $\theta = +2.14, I^2 = 0\%$ (`109AvH`); 4-cancer `B2M` genomic-damaging vs WT-low-RNA discordance $\theta = +1.79, z = 10.82$ (`109AvN`); paired `GSE244125`/`GSE244176` RNA explains $R^2 = 67.6\%$ of Ribo-seq (`109AvQ`).
- **Suite `083H` (`083HvA`–`083HvX`, 24 studies + 17 conjectures `H01`–`H17`, `v14.0.0`, `ENTER-SIS 4.3`):**  
  **32/32 ledgers PASS**, **6 300-DPI figures**, **58 SHA-256 files**. Key findings: Ledoit-Wolf pure coordination shift significant in 4/4 human cohorts ($p \le 0.0009$, AUROC `0.989` in `GSE167186`, `083HvV`); zero-refit `Q4_Locked_MRSv2` reaches AUROC `0.696` in `GSE167186` and `0.953` in `GSE242202` (`083HvQ`); `A27` explains `84.2%` of `A28` variance (`H09`, `083HvJ`); `SRL` carries `105` muscle sQTLs vs `1` eQTL (`H15`, `083HvP`); `A19_Chaperonin_CCT` is the sole module concordantly elevated across human Metformin+RT and mouse Rapamycin (`083HvU`).
- **Suite `083G` (`083GvA`–`083GvT`, 20 studies, `v13.0.0`, `ENTER-SIS 4.2`):**  
  **24/24 ledgers PASS**, **10 300-DPI figures**, **40 SHA-256 files**. Repeated disuse memory (`GSE310344`, `GSE224900`, $\rho = 0.846$ and $0.903$, `083GvA`); GTEx v8 ($n = 17{,}382$) OXPHOS–GSH brain ($r = 0.893$) vs non-brain ($r = 0.566$) decomposition (`083GvJ`); unified $24 \times 12$ Dynamic Resilience SVD Atlas (effective rank `5.585`, `083GvT`).
- **Suite `083F` (`083FvA`–`083FvT`, 20 studies, `v12.0.0`, `ENTER-SIS 4.2`):**  
  **20/20 ledgers PASS**, **7 300-DPI figures**, **39 SHA-256 files**. Flagship NAD+ NR vs NMN TOST (`083FvE`, `0/8` pass BH-FDR TOST at $\pm 0.35\text{ SD}$ → `INCONCLUSIVE`); human CABG arterial quercetin exact $\binom{12}{6} = 924$ randomization RCT (`GSE278420`, `083FvS`); 10-vector muscle resilience geometry (`083FvT`).
- **Suite `083E` (`083EvA`–`083EvL`, 12 studies, `v11.0.0`, `ENTER-SIS 4.2`):**  
  **4 300-DPI figures**, **98 SHA-256 files**. Live unblocked `GSE220442` Visium AD vs Control (`25,293` spots, `083EvI` donor-level null); cross-batch shared-reference audit collapsing `GSE330098` organ-chip reversal (`083EvG`); calibrated Hedges' $g$ TOST on `GSE157988` NMN RCT (`083EvF` null for large reversal).

### 7.2 Wave 1 — Core Suites (`v1.0.0`–`v10.0.0`, `259` Studies)

- **`108I` (20 studies, `v10.0.0`):** Full 17,382-sample GTEx `DTHHRDY` & immune attenuation (`108IvD`), 170-row live `enter-mr` + Wakefield coloc (`3` `PP.H3 >= 0.50` LD-bystander traps isolated, `108IvG`), OpenFDA/CT.gov Pareto frontier (`108IvJ`), and Molecular Resilience Score v2 (`108IvS`).
- **`CROSSWALK_ENTERGENO` (59 `-entergeno` studies, `v9.0.0`) & `ENTERGENO` (34 `-entergeno` studies, `v8.0.0`):** `enter-genomics`-powered forensic upgrades across legacy suites plus 22 new `EGC-S01`–`EGC-S22` crosswalk studies enforcing `RSL-R01`–`RSL-R20` and `ALG-01`–`ALG-12`.
- **`083D` (8 studies, `v7.0.0`, `291/291` unit tests):** Frontiers in Aging (2026) three-arm oral healthspan framework — `7q22.3` `CCDC71L` fine-mapping (`083DvA`), LINCS L1000 dual-backfire guard (`083DvE`), GTEx v8 17,382-sample CNS OXPHOS–GSH coupling (`083DvF`), OpenFDA True-PS bystander collapse & Norén $\Omega$ DDI (`083DvG`), and Multivariable LDSC / 4-trait CFA / Cholesky GWAS-by-Subtraction (`Prop_DP = 0.651`, `Prop_DI = 0.349`, `083DvH`).
- **`108B`–`108G` (138 studies, `v1.0.0`–`v6.0.0`):** Foundational human muscle proteomics (`PXD011967`, `PXD021652`, `PXD006182`), 152,403-cell MACA & 45,987-cell Tabula Sapiens v2 deconvolution, MASTERS/MILES metformin RCT falsification, 49-tissue GTEx v8 universality (`A28` sole universal module), 25 kb Hi-C TPE-OLD falsification, centenarian DNAm remediation, Ribo-seq hypusination, and cohort-calibrated multi-ancestry LOCO-CV.

---

## 8. Forensic Audit & Release Provenance Ledger (`v1.0.0` → `v16.0.0`)

| Release | Suite Added | Studies Added | Cumulative Studies | Forensic Upgrade IDs | Audit Report |
| :---: | :--- | --: | --: | :--- | :--- |
| `v2.0.0` | `108B` | 12 | 12 | Donor-level hardening | `docs/AUDIT_v1_to_v2.md` |
| `v2.1.0` | `108Cv` | 20 | 32 | 6 live recomputation fixes | `docs/AUDIT_108Cv_v2_to_v2_1.md` |
| `v3.1.0` | `108Dv` | 20 | 52 | `D1`–`D7` | `docs/AUDIT_108Dv_108F_v3.md` |
| `v3.2.0` | `108F` | 20 | 72 | `F1`–`F10` | `docs/AUDIT_108Dv_108F_v3.md` |
| `v4.0.0` | `108Ev` | 20 | 92 | `E1`–`E6` | `docs/AUDIT_108Ev_v4.md` |
| `v5.0.0` | `108Hv` | 26 | 118 | `H1`–`H6` | `docs/AUDIT_108Hv_v5.md` |
| `v6.0.0` | `108G` | 20 | 138 | `G1`–`G6` | `docs/AUDIT_108G_v6.md` |
| `v7.0.0` | `083D` | 8 | 146 | `D1`–`D6` (`291` unit tests) | `docs/AUDIT_083D_v7.md` |
| `v8.0.0` | `ENTERGENO` | 34 | 180 | `RSL-R01`–`RSL-R20` | `docs/AUDIT_entergeno_v8.md` |
| `v9.0.0` | `CROSSWALK_ENTERGENO` | 59 | 239 | `ALG-01`–`ALG-12` | `docs/AUDIT_crosswalk_entergeno_v9.md` |
| `v10.0.0` | `108I` | 20 | 259 | `I1`–`I5` | `docs/AUDIT_108I_v10.md` |
| `v11.0.0` | `083E` | 12 | 271 | `E1`–`E4` | `docs/AUDIT_083E_v11.md` |
| `v12.0.0` | `083F` | 20 | 291 | `F1`–`F5` | `docs/AUDIT_083F_v12.md` |
| `v13.0.0` | `083G` | 20 | 311 | `G1`–`G5` | `docs/AUDIT_083G_v13.md` |
| `v14.0.0` | `083H` | 24 | 335 | `H1`–`H5` | `docs/AUDIT_083H_v14.md` |
| `v15.1.0` | `109A` | 24 | 359 | `A1`–`A8` (incl. Stage-2 hydration) | `docs/AUDIT_109A_v15.md` |
| `v16.0.0` | `109B` | 12 | **371** | `B1`–`B5` | `docs/AUDIT_109B_v16.md` |

---

## 9. License & Attribution

Released under the [MIT License](https://www.google.com/search?q=LICENSE). All primary biological datasets remain governed by their respective open-access repository licenses (NCBI GEO, ENA, PRIDE/ProteomeXchange, TCGA/cBioPortal, DepMap, GTEx Portal, Ensembl, OpenFDA, ClinicalTrials.gov, Open Targets, and AnAge).
