# Forensic Integration & Decoupled Grading Audit — Suites `CONN16`–`CONN23` -> `v135.0.0` (`DRIFT-129`)

- **Repository Release:** `v135.0.0` (*Molecular Resilience Atlas 77.0*, `3,479` studies / `132` suites)
- **Prior Baseline:** `v134.0.0` (*Molecular Resilience Atlas 76.0*, `3,423` studies / `124` suites)
- **Grader Version:** `enter-conjectures-grader v2.119.0` (`DRIFT-129`)
- **Suite Scope:** `CONN16`–`CONN23` (`8` suites, `+56` studies `CONN16vA`–`CONN23vG`, `15` typed `bot_MISS[...]` tokens preserved)
- **Sealed Files:** `73` files in `results/CONN16_CONN23/`, Merkle root `63284ab7b699236de088cec805c3ff4928e4a1925405b040695bdb265b49dfca`

## Forensic Findings & Remediation
1. **Hardcoded Path Leaks (`14` scrubbed -> `0`) & Bare Asserts (`29` eliminated -> `0`):**
   - Scrubbed `6` `/tmp/` leaks in `src/suite_conn16_conn23/run_conn16_to_conn23.py`, `1` in `stage1_fetch_conn16_23.py`, `5` `/tmp/` + `/content/` leaks in `notebooks/Programme_CONN16_CONN23_56Studies.ipynb`, and replaced `tests/test_conn16_23_invariants.py` (`29` bare `assert`s + `2` `/tmp/` leaks) with `-O`-safe `tests/CONN16_CONN23/test_conn16_conn23_suites.py`.
2. **Root-Cause Diagnosis of Upstream Ephemeral Cache Failures:**
   - `run_conn16_to_conn23.py` depended on an external `/tmp/conn08_15/cache` directory whose ChEMBL 37 activity bundle, `EUR/EAS/AFR` 1000G LD bundle, and GEO gene-ID tables were empty or mismatched, causing `0` ChEMBL records across `CONN18vA`–`vG` + `CONN21vF`, `Hedges g=0.000` in `CONN17vE`, `dz=0.00` in `CONN16vD`, `0` shared genes (`rho=nan`) in `CONN19vC`, empty `loci ()` in `CONN20vD`, and `EUR=0/EAS=0/AFR=0` in `CONN20vE`.
3. **Honest Decoupled Grading (`48 S1_GOLD / 8 S3_STANDARD`; `23 A+ / 19 A / 6 B / 8 M`):**
   - **Tier A+ (`23`):** Live, non-degenerate empirical studies (`CONN16vA`–`vC`, `CONN17vA`–`vD`, `CONN19vD`–`vF`, `CONN20vC`/`vF`, `CONN21vA`–`vD`, `CONN22vA`–`vF`, `CONN23vE`).
   - **Tier A (`19`):** `7` baseline/MR/boundary studies + `12` series-closure/governance-certificate studies (`vG` + `CONN23vA`–`vD`/`vF`/`vG`).
   - **Tier B (`6`):** Partial-stream / cache-mismatch caveat studies (`CONN16vD`, `CONN17vE`, `CONN19vB`, `CONN19vC`, `CONN20vD`, `CONN20vE`).
   - **Tier M (`8`, `S3_STANDARD`):** Empty ChEMBL 37 activity stream studies quarantined from self-graded `A+` (`CONN18vA`–`CONN18vG`, `CONN21vF`).
