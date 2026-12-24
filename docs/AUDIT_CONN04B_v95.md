# Forensic Audit & Hardening Report — Suite `CONN04B` (`v95.0.0`, `DRIFT-89`)

**Suite:** `CONN04B` (`CONN04B-R1 v1.0.0` — 9 Live Studies: `CONN04Bv0` + `CONN04BvA`–`CONN04BvH`)  
**Repository Release:** `enter-conjectures v95.0.0` | **Grader:** `enter-conjectures-grader v2.79.0` (`1,764` studies / `86` suites)  
**Drift Record:** `DRIFT-89` (`RESOLVED`) | **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1`

## Forensic Findings & Resolutions

1. **Hardcoded `/tmp/` Paths Scrubbed (`35` hits → `0`) & Import-Time Execution Guarded:** Replaced 14 `/tmp/` references across `stage1_v0_vA_vB_vC.py` (6), `stage2_vD_vE_vF_vG.py` (7), and `stage3_vH_figs_manifest.py` (1) with `EC2026_ENTER_GENOMICS_DIR`, `EC2026_CONN04B_CACHE_DIR`, `EC2026_CONN03B_CACHE_DIR`, `EC2026_CONN06_CACHE_DIR`, and `EC2026_CONN04B_RES_DIR` defaulting to `tempfile.gettempdir()`, and wrapped all three stage scripts in `main()` + `if __name__ == "__main__":` guards. Scrubbed all 21 `/tmp/` references in `notebooks/Programme_CONN04B_9Studies.ipynb`.
2. **Dual-Schema Cryptographic Manifest (`46` sealed files):** Upgraded `results/CONN04B/SHA256_MANIFEST_CONN04B.json` from `n_files` to canonical `ENTER-SHA256-MANIFEST/2.0` (`total_files`, `sha256_by_path == checksums == files`, `entries`), plus `results/CONN04B/sha256_manifest.json` alias.
3. **`ENTER-KIS 1.1` Claims Upgrade (`8` claims):** Normalized `study` → `study_id` and added `suite_id`, `predicate`, and `verdict` in `results/CONN04B/CONN04B_enter_connections_claims.jsonl`, and synced `CONN04BvH.json` (`kg_summary.file = "CONN04B_knowledge_graph.graphml"`, `upstream_bot_MISS_total = 19`, `n_tables_csv = 11`).
4. **Dual-Mode Zero-Bare-Assert Verification:** Added `studies/CONN04B_run_suite.py` (`--verify --summary`) and `tests/test_suite_conn04b.py` (10 dual-mode tests passing under both `python3 -m pytest` and `python3 -O -m pytest`).
