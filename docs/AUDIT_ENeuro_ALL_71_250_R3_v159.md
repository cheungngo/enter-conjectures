# Forensic Audit Report — Suite `ENeuro` 71–250 R3 (`ENeuro_ALL_71_250_R3`, `v159.0.0`, `DRIFT-155`)

- **Repository Release:** `v159.0.0` (*Molecular Resilience Atlas 101.0* — Quarter-Millennium 250-Study `ENeuro` Milestone)
- **Grader Version:** `enter-conjectures-grader v2.143.0` (`ENTER-SIS 4.4`)
- **Drift Audit ID:** `DRIFT-155` (`SUITE_R3_UPGRADE_EXPANSION_AND_CAPSTONE_DECOUPLING`)
- **Suite:** `ENeuro` (`ENeuro71`–`ENeuro250` R3: upgrades `ENeuro71`–`ENeuro100` from R1 to R3 and adds `+150` new studies `ENeuro101`–`ENeuro250`, expanding Suite `ENeuro` to **`250/250 S1_GOLD`** studies and `930` cumulative sub-claims)
- **Quad-Alias Merkle Seal:** `202` sealed files (`merkle_root_sha256 = 5462b0531fd52c39ae1f5d42a160d99746f11a657374ac41f5c02e44e56e38ac`)

## 1. Incoming Pipeline Hardening

1. **Container Path Remediation:** Replaced all `5` hardcoded `/working_dir/c_ad3665db83e96d1a/...` container paths across `eg_deep_r3.py`, `figures_71_250_r3.py`, `runner_71_250_r3.py`, and `notebooks/ENeuro_ALL_71_250_R3_All_Studies.ipynb` with env/repo-relative defaults (`ENEURO_INTERMEDIATE_DIR`).
2. **`python3 -O` & AST Safety:** Verified `0` bare `assert` statements and `0` `/tmp/` or `/dev/shm/` leaks across `src/suite_eneuro_71_250/`.
3. **Strict RFC-8259 JSON & Quad-Alias Merkle Reseal:** Harmonized all `180` R3 study JSONs (`results/ENeuro_71_250/studies/ENeuro71.json`–`ENeuro250.json`), exported `720` `enter-connections` claims JSONL, and resealed `202` artifacts under `ENTER-SHA256-MANIFEST/2.0` quad-alias manifests.

## 2. ENTER-SIS 4.4 Decoupled Grading (`DRIFT-155`)

| Scope | `S1_GOLD` | `A+` | `A` | `B` | `D` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `ENeuro71`–`ENeuro250` Source (`R3`) | `180` | `176` | `0` | `1` | `3` |
| **`ENeuro71`–`ENeuro250` Certified (`DRIFT-155`)** | **`180`** | **`166`** | **`10`** | **`1`** | **`3`** |
| **Cumulative `ENeuro` (`ENeuro01`–`ENeuro250`)** | **`250`** | **`215`** | **`21`** | **`6`** | **`8`** |

- **10 Decoupled Master Atlas / Governance / Martingale Capstone Studies (`A+ -> A`):** `ENeuro100`, `ENeuro130`, `ENeuro160`, `ENeuro180`, `ENeuro190`, `ENeuro200`, `ENeuro219`, `ENeuro220`, `ENeuro249`, `ENeuro250`.
- **Preserved Non-A+ Controls:** `ENeuro91` (`Tier B`), and `ENeuro92`, `ENeuro106`, `ENeuro133` (`Tier D`).
