# Forensic Audit & Upgrade Report — Suite `ENTERGENO3` (`v19.0.0`)

- **Target Release:** `cheungngo/enter-conjectures v19.0.0` (468 studies across 20 suites; all 407 prior studies across 19 suites preserved untouched)
- **Engine & Governance:** `cheungngo/enter-genomics v0.9.0` (`31` ADR-005-quarantined v16/v17 guards & verification algorithms), `ENTER-SIS 4.4` (`PUBLIC_DATA_ONLY=True`, `BAR_INCREMENT=0`, `zero_imputed=False`, strict RFC 8259 JSON, full SHA-256 provenance)

## Summary of Remediations (`E3-1`–`E3-6`)

| ID | Category | Finding in Attached `ENTERGENO-3_Results.zip` | Remediation Applied in `v19.0.0` |
| :--- | :--- | :--- | :--- |
| **E3-1** | Portability, Packaging & Strict JSON | `src/suite_entergeno3_runner.py` hardcoded 3 container `/working_dir/c_0ac18d7fc29f03ee/...` paths (lines 41, 47, 53) and omitted `allow_nan=False` on `json.dumps` (line 1015). | Packaged as `src/enter_conjectures/suite_entergeno3/runner.py`, scrubbed all `/working_dir/` paths to portable `Path` / env defaults, and enforced `allow_nan=False`. |
| **E3-2** | Manifest Dual Compatibility | `SHA256_MANIFEST_ENTERGENO3.json` stored repo-root paths under `"sha256"` without a manifest-parent `"files"` map. | Verified all `129/129` files and preserved `"sha256"` while adding a manifest-parent `"files"` map (`sha256` + `bytes`) so both repo-root and parent-relative verifiers succeed. |
| **E3-3** | CLI, Notebook & Docs | Standalone archive lacked a unified repo CLI and `docs/` archival. | Added `studies/entergeno3_run_suite.py` (`summary`/`verify`/`run`), installed AST-verified `notebooks/Programme_EC2026_ENTERGENO3_Upgrades.ipynb` (0 hardcoded paths), and archived `docs/Programme_ENTERGENO3_Master_Summary.md`. |
| **E3-4** | Dual-Mode `pytest` Suite | Standalone `test_suite_entergeno3.py` covered 3 core checks only. | Upgraded `tests/test_suite_entergeno3.py` to 6 dual-mode tests (zero bare `assert`s) verifying strict RFC 8259 `parse_constant`, all 61 summaries + witnesses, 129 SHA-256 digests, 4 PNG figures, zero `/working_dir/` paths, notebook AST, and CLI smoke tests. |
| **E3-5** | Integrated Grader `v2.3.0` | `enter-conjectures-grader v2.2.0` covered 407 studies / 19 suites / 12 drift audits. | Upgraded `src/enter_conjectures_grader/` to `v2.3.0` adding `_extract_entergeno3` (61 studies) and `DRIFT-13` (`ALG-v16-13` 61/61 distinct-fingerprint audit + `E3-1` path scrub), and ran `studies/run_grader.py run` live into `results/grader/` (**468 studies / 20 suites / 97 conjectures / 29 Atlas v9 targets / 13 drift audits**). |
| **E3-6** | Release Lock, README & Dual-Mode Verification | Package metadata, lockfile, legacy tests, and `README.md` referenced `v18.0.0` (407 studies). | Bumped `pyproject.toml`, `__init__.py`, `integration/enter_ec.lock.json`, `README.md`, and test suites to `v19.0.0`, passing 100% of `pytest` under both `python3` and `python3 -O`. |
