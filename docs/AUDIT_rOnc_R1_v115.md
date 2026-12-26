# Forensic Audit & Hardening Report — Suite `rOnc` (`rOnc_R1`, `v115.0.0`, `DRIFT-109`)

## 1. Scope & Governance
- **Suite:** `rOnc` (`rOnc_R1`, `v1.0.0`, `21` live multi-omic oncology studies `rOnc000`–`rOnc020` across Preflight + Tracks A–E).
- **Standards:** `ENTER-SIS 4.4 + ENTER-KIS 2.0`, `PUBLIC_DATA_ONLY=True`, `CONTROLLED_ACCESS_DATA=False`, `SYNTHETIC_BIOLOGICAL_OBSERVATIONS=False`, `MISSING_AS_ZERO=False`, `BAR_INCREMENT=0`, strict RFC-8259 JSON, dual-mode `-O`-safe `pytest`.
- **Atlas Integration:** `enter-conjectures v115.0.0` (`2,294` studies across `104` suites), `enter-conjectures-grader v2.99.0` (`DRIFT-109`), `enter-connections v2.0.0` (`ENTER-KIS 2.0`).

## 2. Forensic Audit Findings & Upgrades
1. **Source & Archive Hygiene (Verified Clean):**
   - `rOnc000_rOnc020_R1_Results.zip` (`86` entries, `testzip() == None`): `0` cache/junk files, `0` RFC-8259 JSON/JSONL errors, `0` `Lifted(` string leaks, `0` Python syntax errors, `0` bare `assert`s across all `10` Python modules (`src/ronc_suite/*.py` + `test_ronc_suite.py`), and `0` hardcoded container/Colab path leaks across source code and all `48` notebook cells.
   - All `73` incoming `ENTER_SHA256_MANIFEST.json` artifact hashes verified `73/73` match (`0` missing, `0` mismatches).
2. **Manifest Tri-Schema Upgrade (`ENTER-SHA256-MANIFEST/2.0`):**
   - *Finding:* Incoming `ENTER_SHA256_MANIFEST.json` provided `entries`, `files`, and `artifacts` with `n_files`, but omitted `sha256_by_path`, `checksums`, `hashes`, and `file_count` aliases used by repo-level verifiers.
   - *Fix:* Upgraded `results/rOnc/ENTER_SHA256_MANIFEST.json`, `SHA256_MANIFEST_rOnc.json`, and `SHA256_MANIFEST_rOnc_R1.json` to full tri-schema `ENTER-SHA256-MANIFEST/2.0` sealing all `74` artifacts (`73` incoming + normalized `rOnc_enter_connections_claims.jsonl`) while preserving `entries`, `files`, and `artifacts` invariants.
3. **`ENTER-KIS 2.0` Claims Normalization & Upstream Version Re-Anchoring:**
   - *Finding:* Incoming `ronc_claims.jsonl` lacked `suite_id="rOnc"` and `kis_version="2.0"` fields and referenced `enter-conjectures v110.0.0` (`452` frozen edges).
   - *Fix:* Emitted normalized `results/rOnc/rOnc_enter_connections_claims.jsonl` (`21` claims with `suite_id="rOnc"`, `source_suite="rOnc"`, `kis_version="2.0"`) while preserving `ronc_claims.jsonl`, `ronc_connections.jsonl` (`16` `CONN-RONC-*` edges), `ronc_contradictions.jsonl` (`6` `TENS-RONC-*` tensions, `automatic_resolution=False`), and `ronc_missingness.jsonl` (`21` typed `bot_MISS` records, `zero_imputed=False`) with `0` ID collisions against `v114.0.0` / `v115.0.0`.
4. **Repo-Portable Test Wiring (`tests/rOnc/test_ronc_suite.py` & `tests/test_suite_ronc.py`):**
   - *Finding:* Incoming `test_ronc_suite.py` defaulted `_out_dir()` to `Path.cwd() / "rOnc_R1_Results"` and `_ec_root()` to `tempfile.gettempdir() / "ronc_stage" / "enter-conjectures"`.
   - *Fix:* Adapted `tests/rOnc/test_ronc_suite.py` to default cleanly to `REPO_ROOT / "results" / "rOnc"`, `REPO_ROOT / "src" / "ronc_suite"`, and `REPO_ROOT` (preserving `RONC_OUT_DIR` / `RONC_PKG_SRC` / `ENTER_CONJECTURES_ROOT` env overrides), and added repo-level `-O`-safe `tests/test_suite_ronc.py`.
5. **Decoupled Empirical Grading Preserved (`enter-conjectures-grader v2.99.0`):**
   - All `21/21` studies earn **`S1_GOLD`** methodological rigor with decoupled finding tiers faithfully preserved: **`15 A+`**, **`3 A`** (`rOnc004`, `rOnc005`, `rOnc009`), **`1 B`** (`rOnc014` paired EOCRC confirmed / cross-patient MSI & sidedness attenuation boundary), and **`2 D`** (`rOnc008` direct tumor-intrinsic `GLP1R` falsified; `rOnc013` standalone Stage-I MCED cfDNA sufficiency falsified).
