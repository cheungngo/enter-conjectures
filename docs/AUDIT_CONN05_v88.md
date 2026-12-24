# Suite `CONN05` (`CONN05-R1`, v1.0.0) Forensic Audit & Hardening Report (`v88.0.0`, `DRIFT-82`)

- **Scope:** 8 live public-data studies (`CONN05v0` + `CONN05vA`–`CONN05vG`) disentangling 7q22.3 (`rs12705390` / `CCDC71L`–`PRKAR2B`–`HBP1`–`PIK3CG`, `TENS-0011`) and testing all four `LINK-19` axes (`NFKB1`, `NUP153`/`NUP93`, `ODC1`) under `ENTER-SIS 4.4` + `ENTER-KIS 1.1`.
- **Findings Audited & Resolved (`DRIFT-82`):**
  1. **Portability & Import-Time Isolation:** Incoming notebook cells 1, 3, 5, 7, 9 hardcoded temporary, Colab, and Google Drive paths; extracted 4 hardened modules in `src/enter_conjectures/suite_conn05/` with `EC2026_CONN05_*` env-configurable `tempfile.gettempdir()` defaults, `main()` guards, `0` bare asserts, and `0` forbidden paths; scrubbed `notebooks/Programme_CONN05_8Studies.ipynb`.
  2. **Redirect URL Hygiene:** Decoded `1` Google Search redirect URL (`GSE330098`) in `docs/Suite_CONN05_Master_Summary.md` to its canonical NCBI GEO URL.
  3. **Dual-Schema Cryptographic Manifest:** Upgraded `results/CONN05/SHA256_MANIFEST_CONN05.json` (`31` sealed files) to `ENTER-SHA256-MANIFEST/2.0` dual-schema (`sha256_by_path` + `checksums`) with `results/CONN05/sha256_manifest.json` alias.
  4. **Grader & Knowledge-Graph Integration:** Wired `_extract_conn05` and `DRIFT-82` into `enter-conjectures-grader v2.72.0` (`1,639` studies across `79` suites) and rebuilt `enter-connections v1.0.0` (`30/30` `ENTER-KIS 1.0 PASS`, `10/10` benchmarks).
