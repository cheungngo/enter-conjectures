# Forensic Audit & Hardening Report — Suite `CONN03B` (`v94.0.0`, `DRIFT-88`)

**Suite:** `CONN03B` (`CONN03B-R1 v1.0.0` — 9 Live Studies: `CONN03Bv0` + `CONN03BvA`–`CONN03BvH`)  
**Repository Release:** `enter-conjectures v94.0.0` | **Grader:** `enter-conjectures-grader v2.78.0` (`1,755` studies / `85` suites)  
**Drift Record:** `DRIFT-88` (`RESOLVED`) | **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1`

## Forensic Findings & Resolutions

1. **Hardcoded `/tmp/` Paths Scrubbed (`34` hits → `0`):** Replaced 15 `/tmp/` references across `stage1_v0_vA_vB_vC.py` (7), `stage2_vD_vE_vF_vG.py` (7), and `stage3_vH_figs_manifest.py` (1) with `EC2026_ENTER_GENOMICS_DIR`, `EC2026_CONN03B_CACHE_DIR`, `EC2026_CONN01B_CACHE_DIR`, `EC2026_CONN06_CACHE_DIR`, and `EC2026_CONN03B_RES_DIR` defaulting to `tempfile.gettempdir()`. Scrubbed all 19 `/tmp/` references in `notebooks/Programme_CONN03B_9Studies.ipynb`.
2. **Dual-Schema Cryptographic Manifest (`45` sealed files):** Upgraded `results/CONN03B/SHA256_MANIFEST_CONN03B.json` to `ENTER-SHA256-MANIFEST/2.0` with synchronized `sha256_by_path == checksums == files` maps and `entries`, plus `results/CONN03B/sha256_manifest.json` alias.
3. **`ENTER-KIS 1.1` Claims Upgrade (`8` claims):** Materialized `results/CONN03B/CONN03B_enter_connections_claims.jsonl` with required `suite_id`, `predicate`, `verdict`, `status`, and `statement` fields, and synced `CONN03BvH.json` (`kg_summary.file = "CONN03B_knowledge_graph.graphml"`, `upstream_bot_MISS_total = 5`, `n_tables_csv = 10`).
4. **Dual-Mode Zero-Bare-Assert Verification:** Added `studies/CONN03B_run_suite.py` (`--verify --summary`) and `tests/test_suite_conn03b.py` (10 dual-mode tests passing under both `python3 -m pytest` and `python3 -O -m pytest`).
