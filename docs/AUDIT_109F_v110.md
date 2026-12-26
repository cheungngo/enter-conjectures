# Forensic Audit & Integration Ledger — Suite `109F` (`109F-R2`, `v2.0.0`) → `enter-conjectures v110.0.0` (`DRIFT-104`)

**Release:** `enter-conjectures v110.0.0` (`Molecular Resilience Atlas 52.0`, **`2,056` studies / `100` suites** — crossing the 100-suite milestone)  
**Grader:** `enter-conjectures-grader v2.94.0` (`DRIFT-104`, `RESOLVED`)  
**Knowledge Graph:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)  
**Governance:** `ENTER-SIS 4.4 + ENTER-KIS 2.0` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0` | `STRICT_RFC8259_JSON = True`

## 1. Incoming Forensic Audit & Hardening Fixes (`DRIFT-104`)

| Defect Category | Incoming State (`Programme_109F_R2`) | Resolution in `v110.0.0` |
|---|---|---|
| **Bare `assert` (`-O` unsafe)** | `stage3_figures_tests_notebook.py:448` contained `assert r1.returncode == 0 and r2.returncode == 0, log_txt` | Replaced with explicit `if not (...): raise RuntimeError(...)` guard; AST-verified `0` bare `assert` statements across all `6` scripts in `src/suite_109f/` and wrapper `src/enter_conjectures/suite_109f/`. |
| **Hardcoded Container Paths** | `25` hardcoded `/working_dir/...` paths across `6` Python scripts, `Programme_109F_25Studies.ipynb`, and `provenance/pytest_dual_mode_log.txt` | Scrubbed `100%` of container paths to portable `os.environ.get("PROGRAMME_109F_BASE", ...)` / repo-relative `results/109F` paths; verified `0` residual `/working_dir/` tokens. |
| **Manifest Schema Compatibility** | `SHA256_MANIFEST_109F.json` lacked `sha256_by_path`, `checksums`, and `hashes` aliases | Sealed `54` artifacts in `results/109F/` under tri-schema `ENTER-SHA256-MANIFEST/2.0` (`sha256_by_path`, `sha256`, `checksums`, `hashes`, `files`, `entries`) in both `SHA256_MANIFEST_109F.json` and `sha256_manifest.json`. |
| **ENTER-KIS 2.0 Claims Metadata** | `109F_enter_connections_claims.jsonl` used `suite` + `"ENTER-KIS 2.0"` without `suite_id` / `kis_version="2.0"` | Normalized all `24` JSONL claims with `suite_id="109F"`, `kis_version="2.0"`, and `kis_spec="ENTER-KIS 2.0"` under strict RFC-8259 JSON (`allow_nan=False`). |
| **Governance Test Portability** | `tests/test_109F_governance.py` assumed flat archive layout | Adapted `tests/109F/test_109F_governance.py` to auto-resolve `<repo>/results/109F`; `12/12` dual-mode `pytest` PASS (`python3` & `python3 -O`). |

## 2. Two-Axis Grader Adjudication (`enter-conjectures-grader v2.94.0`)

- **Suite `109F` (`25` studies: `109Fv0` + `109FvA`–`109FvX`):**
  - **Rigor Axis:** **`25/25 S1_GOLD`** (mean rigor **`99.16`**: `22` `LIVE_COMPLETE` at `100.0` + `3` `PARTIAL_BOT_MISS` at `93.0` for `109FvG`, `109FvI`, `109FvQ` with zero-imputation `bot_MISS` witnesses).
  - **Finding Axis:** **`23 A+` + `2 D`** (mean composite priority **`87.86`**; top `109FvR` = `92.3`, `109FvJ` & `109FvU` = `90.3`, `109FvT` = `89.8`).
  - **Grounded Refutation / Null Tier (`D`):**
    - `109FvN` (`BOUNDED_NULL_FALSIFICATION_CALIBRATED`, priority `85.3`): `0/327,214` `FDR < 0.05` CpGs & `cgr_enter` TOST `±0.01 β` equivalence for pure `NAMPT-KO` NAD⁺ depletion vs `77,801 (23.78%)` age CpGs (`GSE282353`).
    - `109FvP` (`ATTENUATED_CONFOUNDED`, priority `83.3`): `enter_core` Huber-IRLS (`136` genes, `r = 0.9133`) confirms `83.72%` mitotic proliferation confounding (`DNMT1 Z: 3.99 → 0.58`, `HDAC2 Z: 2.01 → -0.11`).
- **Corpus Totals (`v110.0.0`):** `2,056` studies / `100` suites | `1,896 S1_GOLD` (92.2%), `140 S2_HIGH`, `6 S3_STANDARD`, `4 S4_EXPLORATORY`, `10 S5_STAGED_ONLY` | `1,110 A+`, `203 A`, `369 B`, `111 C`, `163 D`, `53 M`, `27 U`, `20 X` | Mean rigor **`95.27`**, mean priority **`80.72`**, **`104`** drift records (`DRIFT-01`–`DRIFT-104`).

## 3. `enter-connections v2.0.0` Knowledge Graph Integration

- **Updated KG Totals:** `2,673` nodes (+41), `6,075` edges (+79), `3,165` atomic claims (+36), `517` canonical entities (+15), `452` connections, `160` preserved contradictions, `20` scientific bridges, `53` prioritized/proposed hypotheses, `30/30` KIS PASS.
- **Suite `109F` Cross-Suite Linkages (`53` connections, `36` ingested claims, `1` tension `TENS-0021`):**
  - Convergent `K1_ESTABLISHED` gene & target hubs: `IL7R` (`CONN-00018`, `6` suites / `12` studies; `CONN-00414`, `CONN-00439`), `PDCD1` (`CONN-00032`, `5` suites / `6` studies; `CONN-00416`, `CONN-00450`), `NFKB1` (`CONN-00027`, `5` suites / `5` studies; `CONN-00404`, `CONN-00445`).
  - Predicted cross-suite bridges: `IL7R <-> PDCD1` (`CONN-00381`, Adamic-Adar `5.17`), `GLP1R <-> PDCD1` (`CONN-00385`, Adamic-Adar `3.95`).
  - Confounder firewall linkage: `CONN-00070` (`KX_CONFOUNDED`, mitotic proliferation across `28` studies / `18` suites).
