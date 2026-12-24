# Programme EC-2026 — Suite CONN01 (CONN01-R1) Integration & Hardening Audit (v81.0.0)

**Release:** `cheungngo/enter-conjectures` `v81.0.0`  
**Suite:** `CONN01` (`CONN01-R1`, `v1.0.0`) — 9 Live Public-Data Studies (`CONN01v0` + `CONN01vA`–`CONN01vH`)  
**Target Axis:** `enter-connections` `LINK-19` (Polyamine -> eIF5A Hypusination -> SOCE Ca2+ & Nuclear Pore Integrity -> NAD+/SARM1 Bioenergetic Resilience)  
**Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`)

## 1. Defects Found & Resolved (DRIFT-75)

1. **C01-1 (Hardcoded Temporary, Colab & Container Paths):** Incoming `test_suite_conn01.py` hardcoded temporary and container workspace paths, and `Programme_CONN01_9Studies.ipynb` cells hardcoded temporary and Colab Drive paths. All paths were replaced with `EC2026_CONN01_CACHE_DIR`, `EC2026_CONN01_OUT_DIR`, `EC2026_ENTER_GENOMICS_DIR`, and `tempfile.gettempdir()`.
2. **C01-2 (Unpackaged Pipeline Scripts & Import-Time `mkdir`):** The 3 stage execution scripts were previously embedded only inside notebook cells with top-level directory creation. Extracted and packaged as importable modules under `src/enter_conjectures/suite_conn01/` (`stage1_ribo_senescence.py`, `stage2_gtex_coloc_brain.py`, `stage3_nmn_translation_kg.py`) with lazy `ensure_dirs()`.
3. **C01-3 (Dual-Schema Manifest & Strict RFC-8259 Verification):** Re-verified and sealed all 9 study JSONs (`allow_nan=False`), 5 CSV tables, 12 dual-format 300-DPI figures (6 PNG + 6 SVG), 80-node/75-edge GraphML knowledge graph, and 8-claim JSONL under dual-schema `ENTER-SHA256-MANIFEST/2.0` (`results/CONN01/SHA256_MANIFEST_CONN01.json` and `results/CONN01/sha256_manifest.json`).
4. **C01-4 (Typed Missingness & Species Quarantine Preservation):** Preserved all 23 typed `bot_MISS[...]` tokens (9 low-expression Ribo-seq transcripts, 13 underpowered GTEx cross-tissue pairs, 1 quarantined *Rattus norvegicus* dataset `GSE255551`) plus the OpenFDA `IncompleteRead` witness with zero silent zero-imputations.
5. **C01-5 (Grader `v2.65.0` & `enter-connections` Integration):** Added `_extract_conn01` and `DRIFT-75` in `enter-conjectures-grader v2.65.0`, added CLI `studies/CONN01_run_suite.py`, added 10 dual-mode tests (`tests/test_suite_conn01.py`), and executed `enter-connections v1.0.0` + 10/10 benchmarks live across all 1,562 studies / 73 suites.
