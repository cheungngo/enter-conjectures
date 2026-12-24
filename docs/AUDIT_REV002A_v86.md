# Forensic Audit & Upgrade Report — Suite REV002A (`REV002A-R1`, v1.0.0) in `enter-conjectures` v86.0.0

- **Repository Release:** `v86.0.0` (`enter-conjectures-grader v2.70.0`, `DRIFT-80`, `enter-connections v1.0.0`)
- **Suite Scope:** 9 live public-data studies (`REV002Av0` + `REV002AvA`–`REV002AvH`) independently replicating, mechanistically dissecting, and translationally extending Lin, Liou, Chen et al. (`JPSYCHIATRRES-D-26-04027`) HIMS/LIMS immunometabolic biotypes in major affective disorders.
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 1.1` (`PUBLIC_DATA_ONLY=True`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-schema `ENTER-SHA256-MANIFEST/2.0`, zero bare asserts).

## Findings & Remediations Applied

1. **Hardcoded Container/Temporary Paths & Import-Time `mkdir` (`DRIFT-80`):**
   - *Finding:* Incoming `stage1_v0_vA_vB.py`, `stage2_vC_vD_vE.py`, and `stage3_vF_vG_vH.py` hardcoded `/working_dir/...` and `/tmp/REV002A_data` paths with top-level `RES_DIR.mkdir(...)` / `FIG_DIR.mkdir(...)`; notebook cells 1, 2, 4, 6, and 8 referenced `/tmp/` and `/content/`.
   - *Remediation:* Hardened all 3 stage modules in `src/enter_conjectures/suite_rev002a/` with env-configurable `EC2026_REV002A_BASE` / `EC2026_REV002A_DATA` / `tempfile.gettempdir()` defaults, `main()` guards (zero import-time side effects), 0 bare asserts, and 0 forbidden path literals; scrubbed `notebooks/Programme_REV002A_9Studies.ipynb`.
2. **Per-Study JSON Materialization & Dual-Schema Manifest Upgrade:**
   - *Finding:* Incoming `REV002A_R1/results/SHA256_MANIFEST.json` lacked the dual-schema `checksums` map and `path` keys, and results were bundled only in aggregate stage/master JSONs without individual per-study records.
   - *Remediation:* Synthesized all 9 strict RFC-8259 per-study JSONs (`results/REV002A/studies/REV002Av0.json`–`REV002AvH.json`) preserving all `24` typed `bot_MISS` tokens, sealed all `42` files with dual-schema `ENTER-SHA256-MANIFEST/2.0` (`SHA256_MANIFEST_REV002A.json` + `sha256_manifest.json` alias), and added `studies/REV002A_run_suite.py`.
3. **Google Search Redirect URL Scrub:**
   - *Remediation:* Decoded the `www.google.com/search?q=` redirect URL in `docs/Suite_REV002A_Master_Summary.md` to canonical `https://github.com/cheungngo/enter-genomics`.
