# Programme EC-2026 Suite `110B` Forensic Audit & Upgrade Ledger (`v22.0.0`)

**Suite**: `110B` (Revision `110B-R1`, `ENTER-SIS 4.4`, 13 studies: `110Bv0` preflight + `110BvA`–`110BvL`)
**Grader Release**: `enter-conjectures-grader v2.6.0` (507 studies, 23 suites, 248 new v11–v22 studies, 132 conjectures, 29 Atlas v9.0 targets, 16 drift audits)

## Upgrades Applied (`B10-1`–`B10-6` + `DRIFT-16`)

1. **`B10-1` (Portability & Strict RFC 8259 JSON)**:
   - Removed all hardcoded sandbox container paths and `/tmp/` scratch paths across `fetch_data.py`, `fetch_gpls.py`, `stream_gse80970.py`, `core_110b.py`, and `track3_neurodegeneration.py` (redirecting `110A` signature lookup to repo-relative `results/110A/tables`).
   - Enforced `allow_nan=False` on all `json.dump`/`json.dumps` calls in `fetch_data.py` and `fetch_gpls.py`.
2. **`B10-2` (Scientific & Statistical Annotation Fixes — `DRIFT-16`)**:
   - Corrected the `LINC03112` (`ENSG00000289007`) note string in `track1_neurogenomics.py` and `results/110B/tables/110BvA_par1_identifier_crosswalk.tsv` to match its verified boolean flags (`in_gencode_v26=False`, `in_gencode_v39=True`, `in_gtex_v8=False`, `in_gtex_v10=True`).
   - Upgraded permutation p-value computation in `track4_resilience_atlas.py` (`_complex_coord_stats`) and `track3_neurodegeneration.py` (`t2_chr_stratified_perm_p`) to the Phipson-Smyth `(k + 1) / (B + 1)` estimator, eliminating exact `0.0000` p-values (such as `GSE117525_Muscle | Spliceosome`, floor `0.000999` at `B = 1000`).
   - Added legacy GPL570/GPL2700 HGNC symbol aliases (`ATP5A1`–`ATP5O`) to `ATP_Synthase` in `core_110b.py` and documented both findings in `forensic_audit_v22` inside `110BvA.json` and `110BvK.json` plus `DRIFT-16` in `atlas_adjudicator.py`.
3. **`B10-3` (Notebook Portability & Dual-Schema SHA-256 Manifest)**:
   - Removed hardcoded Colab Drive mount paths from `notebooks/Programme_110B_12Studies.ipynb` in favor of `$EC2026_110B_CACHE_DIR` and AST-verified all code cells.
   - Rebuilt `results/110B/SHA256_MANIFEST_110B.json` with dual-compatible `"files"` (parent-relative) and `"sha256"` (repo-root relative) maps sealing all 53 result files.
4. **`B10-4` (Zero-Bare-Assert Dual-Mode Test Suite)**:
   - Rewrote `tests/test_suite_110b.py` with zero bare `assert` statements so `python3 -m pytest` and `python3 -O -m pytest` execute identically.
5. **`B10-5` (Native `enter-conjectures-grader v2.6.0` Integration)**:
   - Added `_extract_110b` (13 studies), 12 Suite `110B` conjectures (`110B-H01`–`110B-H12`), `"110B"` in `schemas.py` & `cli.py`, and `DRIFT-16` in `atlas_adjudicator.py`, then ran `studies/run_grader.py run` live.
6. **`B10-6` (Unified CLI & Comprehensive `README.md` `v22.0.0` Synchronization)**:
   - Added `studies/110B_run_suite.py` (`summary` and `verify` modes) and updated every section of `README.md` with zero broken links.
