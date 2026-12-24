# Forensic Audit & Hardening Report — Suite `REV002C` (`v96.0.0`, `DRIFT-90`)

**Suite:** `REV002C` (`REV002C-R1 v1.0.0` — 41 Live Studies: `REV002Cv0` + `REV002CvA`–`REV002CvAN` across 10 Tracks)  
**Repository Release:** `enter-conjectures v96.0.0` | **Grader:** `enter-conjectures-grader v2.80.0` (`1,805` studies / `87` suites)  
**Drift Record:** `DRIFT-90` (`RESOLVED`) | **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1`

## Forensic Findings & Resolutions

1. **Bare `assert` Eliminated (`1` → `0`):** Replaced bare `assert rel != "CAUSES"` in `stage6a_track9_10_analysis.py` with an explicit `if rel == "CAUSES": raise ValueError(...)` guard so the non-causal KG invariant remains enforced under `python3 -O`.
2. **Hardcoded Container/Temporary Paths Scrubbed (`14` hits → `0`):** Replaced 5 container/tmp paths in `rev002c_common.py` and 2 `/tmp/REV002B_data/nhanes` paths in `stage5_tracks7_8.py` with `tempfile.gettempdir()` + `REV002C_*` / `REV002B_DATA_ROOT` / `EC2026_ENTER_GENOMICS_DIR` environment overrides; scrubbed all 7 forbidden paths in `notebooks/Programme_REV002C_41Studies.ipynb`.
3. **Dual-Schema Cryptographic Manifest (`141` sealed files):** Upgraded `SHA256_MANIFEST.json` (`['programme', 'n_files', 'files']`) to dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_REV002C.json` + `sha256_manifest.json` alias, `sha256_by_path == checksums == files` + `entries`).
4. **`ENTER-KIS 1.1` Claims Upgrade (`9` claims):** Materialized `results/REV002C/REV002C_enter_connections_claims.jsonl` with required `suite_id`, `predicate`, `verdict`, `status`, and `statement` fields alongside `REV002C_knowledge_graph.graphml` (`62` nodes, `14` non-causal edges, `0` `CAUSES` edges).
5. **CLI & Dual-Mode Verification:** Added `studies/REV002C_run_suite.py` (`--verify --summary`) and `tests/test_suite_rev002c.py` (10 dual-mode tests passing under both `python3 -m pytest` and `python3 -O -m pytest`).
