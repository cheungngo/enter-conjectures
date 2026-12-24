# Forensic Integration & Pipeline Upgrade Audit: Suite `CONN01B` (`CONN01B-R1 v1.0.0` -> `enter-conjectures v92.0.0`)

**Audit Date:** 2026-12-24  
**Repository Release:** `cheungngo/enter-conjectures v92.0.0` (`Molecular Resilience Atlas 34.0`)  
**Grader Release:** `enter-conjectures-grader v2.76.0` (`DRIFT-86`, `1,737` studies across `83` suites)  
**Knowledge Graph Release:** `enter-connections v1.0.0` (`30/30` `ENTER-KIS 1.0` PASS)  
**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` | `PUBLIC_DATA_ONLY = True` | `MISSING_AS_ZERO = False` | `BAR_INCREMENT = 0`

## 1. Incoming Defects Identified & Remediated (`DRIFT-86`)

| Defect ID | Component | Issue Found in Incoming `CONN01B_R1_Results.zip` | Remediation Applied in `v92.0.0` |
| :--- | :--- | :--- | :--- |
| `C01B-1` | Stage 1–3 scripts (`stage1_v0_vA_vB_vC.py`, `stage2_vD_vE_vF_vG.py`, `stage3_vH_figs_manifest.py`) | Contained `18` hardcoded `/tmp/` paths (`/tmp/conn01b_cache`, `/tmp/conn01b_results`, `/tmp/conn05_cache/...`, `/tmp/conn06_cache/...`, `/tmp/enter-genomics/...`) and executed `os.makedirs`/network logic at module import time. | Packaged into `src/enter_conjectures/suite_conn01b/` with `EC2026_CONN01B_*` / `EC2026_ENTER_GENOMICS_DIR` env-configurable `tempfile.gettempdir()` defaults and `main()` entry guards (`0` bare asserts, `0` forbidden paths, AST-verified). |
| `C01B-2` | `Programme_CONN01B_9Studies.ipynb` | Contained `23` hardcoded `/tmp/` path references across code cells. | Scrubbed all code cells to portable `os.environ.get("EC2026_...", str(Path(tempfile.gettempdir()) / ...))` expressions (`11` cells, `0` forbidden paths, strict RFC-8259 JSON). |
| `C01B-3` | `SHA256_MANIFEST_CONN01B.json` | Used `entries` + `files` only without the repository-standard dual-schema `sha256_by_path` / `checksums` maps or `sha256_manifest.json` alias, and bundled scripts/notebook inside results. | Relocated scripts to `src/enter_conjectures/suite_conn01b/`, notebook to `notebooks/`, summary to `docs/`, and sealed all `47` `results/CONN01B/` artifacts in dual-schema `ENTER-SHA256-MANIFEST/2.0` (`sha256_by_path == checksums == files` + `entries`) at both `SHA256_MANIFEST_CONN01B.json` and `sha256_manifest.json`. |
| `C01B-4` | `CONN01B_claims.jsonl` | Omitted `suite_id`, `verdict`, and typed `ENTER-KIS 1.1` `predicate` fields. | Upgraded to `results/CONN01B/CONN01B_enter_connections_claims.jsonl` (`8` claims with `claim_id`, `study_id`, `suite_id`, `predicate`, `verdict`, `status`, `statement`), renamed GraphML to `CONN01B_knowledge_graph.graphml`, and updated `CONN01BvH.json` pointers plus `upstream_bot_MISS_total = 7`. |
| `C01B-5` | `Suite_CONN01B_Master_Summary.md` | Archive inventory listed "10 CSV data tables" whereas `tables/` contains `12` CSV files (`CONN01BvC_oxphos_subcomplex_backfire.csv` and `CONN01BvC_subcomplex_summary.csv` are byte-identical 8-row alias files). | Preserved all `12` CSV files intact and corrected the inventory text in `docs/Suite_CONN01B_Master_Summary.md` to document all `12` tables and canonical filenames. |
| `C01B-6` | Grader & Connections integration | Suite `CONN01B` was not yet registered in `__suites__`, `enter-conjectures-grader`, `enter-connections`, or `README.md`. | Wired `_extract_conn01b` in `enter-conjectures-grader v2.76.0` (`DRIFT-86`), added `studies/CONN01B_run_suite.py` & `tests/test_suite_conn01b.py`, rebuilt `enter-connections` (`30/30` `ENTER-KIS 1.0` PASS), and updated `README.md` (also unwrapping legacy Google-search redirect wrappers on relative links). |

## 2. Two-Axis Grader Verification (`enter-conjectures-grader v2.76.0`)

| Study ID | Rigor Tier | Rigor Score | Execution Status | `bot_MISS` | Finding Tier | Composite Priority |
| :--- | :--- | ---: | :--- | ---: | :--- | ---: |
| `CONN01Bv0` | `S1_GOLD` | `100.0` | `LIVE_COMPLETE` | `0` | `A+` | `85.8` |
| `CONN01BvA` | `S1_GOLD` | `93.0` | `PARTIAL_BOT_MISS` | `1` | `A+` | `87.5` |
| `CONN01BvB` | `S1_GOLD` | `100.0` | `LIVE_COMPLETE` | `0` | `A+` | `87.8` |
| `CONN01BvC` | `S1_GOLD` | `100.0` | `LIVE_COMPLETE` | `0` | `A+` | `87.8` |
| `CONN01BvD` | `S1_GOLD` | `100.0` | `LIVE_COMPLETE` | `0` | `D` | `83.3` |
| `CONN01BvE` | `S1_GOLD` | `93.0` | `PARTIAL_BOT_MISS` | `3` | `A+` | `90.0` |
| `CONN01BvF` | `S1_GOLD` | `93.0` | `PARTIAL_BOT_MISS` | `1` | `A+` | `87.5` |
| `CONN01BvG` | `S1_GOLD` | `93.0` | `PARTIAL_BOT_MISS` | `2` | `A+` | `87.5` |
| `CONN01BvH` | `S1_GOLD` | `100.0` | `LIVE_COMPLETE` | `0` | `A+` | `85.8` |

- **Suite Totals:** `9/9 S1_GOLD` (mean rigor **`96.89`**), `8 A+` / `1 D` (`CONN01BvD` resolving `TENS-0018` `ODC1` as uniform proliferation/macrophage confounding null), mean composite priority **`87.0`** (top study `CONN01BvE` = **`90.0`**), `7` explicit typed `bot_MISS` records preserved (`0` zero-imputation violations).

## 3. `enter-connections v1.0.0` Knowledge Graph Impact

- **Corpus Scale:** `1,737` studies across `83` suites, `2,588` atomic claims (`+36` from `CONN01B`), `463` entities, `2,283` KG nodes, `4,698` edges, `773` dataset-overlap pairs, `393` discovered connections (`50` directly linked to `CONN01B`), `20` scientific bridges, `51` falsifiable hypotheses, `552` missingness records (`1,036` `bot_MISS` tokens, `0` zero-imputation violations).
- **New Data-Driven Bridges Promoted:** `ORAI1` (`BRIDGE-014` `LINK-01`, `BRIDGE-015` `LINK-20`, `BRIDGE-016` `LINK-25`, priority `75.25`–`78.95`, 4 suites / 12 studies) and `DOHH` (`BRIDGE-017` `LINK-01`, `BRIDGE-018` `LINK-20`, `BRIDGE-019` `LINK-25`, priority `78.25`–`79.55`, 5 suites / 7 studies) now rank among the top 10 data-driven bridges across the entire EC-2026 corpus.
- **Governance:** `30/30` `ENTER-KIS 1.0` rules PASS; `55/55` connections manifest files SHA-256 verified.
