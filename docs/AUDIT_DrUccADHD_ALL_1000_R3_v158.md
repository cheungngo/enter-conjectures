# Forensic Audit Report — Suite `DrUccADHD` (`DrUccADHD_ALL_1000_R3`, `v158.0.0`, `DRIFT-154`)

- **Repository Release:** `v158.0.0` (*Molecular Resilience Atlas 100.0* — First **11,700+ Study** & Second **1,000-Study Single Suite** Milestone)
- **Grader Version:** `enter-conjectures-grader v2.142.0` (`ENTER-SIS 4.4`)
- **Drift Audit ID:** `DRIFT-154` (`NEW_SUITE_HARDENING_AND_CAPSTONE_DECOUPLING`)
- **Suite:** `DrUccADHD` (`DrUccADHD001`–`DrUccADHD1000`, `10` Waves `W1`–`W10`, `100` Tracks `T01`–`T100`, `10` Super-Domains `SD01`–`SD10`, `6,000` orthogonal sub-claims)
- **Quad-Alias Merkle Seal:** `1016` sealed files (`merkle_root_sha256 = f6a5e74e9e40cf7c0e15efab9afbf988d3d1df31881a024b1e51c57f3a095d5a`)

## 1. Incoming Pipeline Hardening (`0` Bare Asserts, `0` Container/Temp Path Leaks)

1. **Container Path Remediation:** Replaced hardcoded `/working_dir/c_bdf6fc9353a13c2f` in `src/suite_drucc_adhd/run_drucc_adhd_all_1000_r3.py` with env/repo-relative resolution (`ENTER_CONJECTURES_WORK_ROOT` / `DRUCC_ADHD_RESULTS_DIR`).
2. **`python3 -O` & AST Safety:** Verified `0` bare `assert` statements, `0` `/tmp/` leaks, and `0` `/dev/shm/` leaks across `src/suite_drucc_adhd/run_drucc_adhd_all_1000_r3.py` and `src/suite_drucc_adhd/verify_drucc_adhd_all_1000_r3.py`.
3. **Strict RFC-8259 JSON & Quad-Alias Merkle Reseal:** Expanded `DrUccADHD_ALL_1000_R3_Master.json` into `1,000` individual strict RFC-8259 study JSONs (`results/DrUccADHD/studies/`), exported `6,000` `enter-connections` claims JSONL (`DrUccADHD_ALL_1000_R3_6000_enter_connections_claims.jsonl`), and resealed all `1016` artifacts under `ENTER-SHA256-MANIFEST/2.0` quad-alias manifests (`DrUccADHD_ALL_1000_R3_SHA256_MANIFEST.json`, `ENTER_SHA256_MANIFEST.json`, `MANIFEST_SHA256.json`, `SHA256_MANIFEST.json`).

## 2. ENTER-SIS 4.4 Decoupled Grading (`DRIFT-154`)

| Metric | Source (`DrUccADHD_ALL_1000_R3`) | Certified (`v158.0.0`, `DRIFT-154`) | Delta |
| :--- | :---: | :---: | :---: |
| Total Studies (`S1_GOLD`) | `1,000` (`100%`) | `1,000` (`100%`) | `0` |
| `Tier A+` (High-Confidence Support) | `772` | **`754`** | `-18` |
| `Tier A` (Moderate / Governance Support) | `110` | **`128`** | `+18` |
| `Tier B` (Preliminary / Bounded) | `7` | **`7`** | `0` |
| `Tier D` (Honest Falsification Firewall) | `111` | **`111`** (`100%` preserved) | `0` |

- **18 Decoupled Wave-End Packaging, AST-Governance & T100 Capstone Studies (`A+ -> A`):** `DrUccADHD100`, `DrUccADHD200`, `DrUccADHD299`, `DrUccADHD399`, `DrUccADHD499`, `DrUccADHD599`, `DrUccADHD699`, `DrUccADHD799`, `DrUccADHD899`, `DrUccADHD991`–`DrUccADHD999`.
- **Honest Tier D Preservation:** All `111` honest `Tier D` falsification studies (including the 8 macro-wave firewall capstones `DrUccADHD300`, `400`, `500`, `600`, `700`, `800`, `900`, `1000`) are preserved verbatim.
