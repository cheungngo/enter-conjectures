# Forensic Audit & Upgrade Report — Study `110EvQ v2.0.0` (`110E-R3`, `enter-conjectures v67.0.0`, `DRIFT-62`)

- **Study**: `110EvQ v2.0.0` (`110E-R3` in-place deep forensic upgrade inside Suite `110E`, Track IV — Causal Genetics).
- **Governance**: `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON `allow_nan=False`, zero bare asserts, dual-mode `pytest`).
- **Live Engines**: `cheungngo/enter-genomics` (`enter_core 2.1.0`, `enter_mr 1.0.0`, `enter_coloc 3.1.0`) across `24` live eQTL Catalogue R8 datasets (`15` CNS sQTL/exon/txrev + `7` matched CNS `ge` + `2` GTEx Whole Blood controls) and full GRCh38 van Rheenen et al. (2021) ALS GWAS (`GCST90027164`, `10,461,362` variants).
- **Grader Integration**: `enter-conjectures-grader v2.52.0` (`DRIFT-62`, `1,232` studies across `63` suites; preserves original `results/110E/110EvQ/` untouched alongside `results/110E/110EvQ_v2/`).

## Forensic Defects Identified & Resolved (`C110EvQ-1`–`C110EvQ-4`)

| ID | Defect / Finding | Resolution in `v67.0.0` |
|---|---|---|
| `C110EvQ-1` | Flat `src/enter_110evq/` imports and 3 hardcoded temp directory defaults in `config.py` | Packaged all 8 modules + `gene_ensembl_map.json` into `src/enter_conjectures/suite_110e/study_110evq_v2/` with package-qualified imports, `EC2026_REPO_ROOT` / `tempfile.gettempdir()` defaults, and sibling `enter-genomics` auto-discovery. |
| `C110EvQ-2` | `results/sha256_manifest.json` had list-only `files` without `ENTER-SHA256-MANIFEST/2.0` dual-schema `entries` and `sha256` lookup dict | Upgraded `results/110E/110EvQ_v2/sha256_manifest.json` to full dual-schema `ENTER-SHA256-MANIFEST/2.0` (`files` + `entries` + `sha256` dict, `16/16` verified). |
| `C110EvQ-3` | Suite `110E-R2` `110EvQ` stopped at descriptive 9-dataset × 35-target CS counts without live `enter_mr`/`enter_coloc` ALS GWAS linkage, blood polarity controls, or `110EvM` triangulation | Upgraded `110EvQ` in-place to `v2.0.0` (`24` R8 datasets, `228` genes, `115/228` CNS sQTL genes / `825` CS, `64` sQTL-beyond-eQTL, `73.9%` CNS-specific, `100.0%` exact intron CNS-vs-Blood concordance vs `58.3%` naive, `7` ACAT FDR < 0.05 `enter_mr` genes including microglia `AIF1`, `16` CS `PP.H4 >= 0.80`, `71/228` `110EvM`×`110EvQ` Double-Hit genes). |
| `C110EvQ-4` | No repository CLI under `studies/` or Grader `v2.51.0` enrichment/drift record for `110EvQ v2.0.0` | Added `studies/110EvQ_v2_run.py` (`--verify`/`--summary`/`--run`), enriched `110EvQ` in `_extract_110e` & logged `DRIFT-62` in Grader `v2.52.0`, and installed `tests/test_study_110evq_v2.py` (`11/11` dual-mode PASS). |
