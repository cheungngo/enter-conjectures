# Audit Record — Suite `CONN01B-R2` (`v2.0.0`) Incorporation (`v100.0.0`, `DRIFT-94`)

- **Release:** `enter-conjectures v100.0.0` (`Molecular Resilience Atlas 42.0`)
- **Grader:** `enter-conjectures-grader v2.84.0` (`1,906` studies / `90` suites / `DRIFT-01`–`DRIFT-94`)
- **Connections:** `enter-connections v2.0.0` (`ENTER-KIS 2.0`, `30/30` KIS PASS)
- **Governance:** `ENTER-SIS 4.4` + `ENTER-KIS 2.0` (`PUBLIC_DATA_ONLY = True`, `MISSING_AS_ZERO = False`, `BAR_INCREMENT = 0`, strict RFC-8259 JSON, zero bare `assert`s)

## 1. Debugging & Pipeline Upgrades Applied
1. **Repo-Root Resolution Fix (`stage4`–`stage7`):** Repaired `Path(__file__).resolve().parents[2]` (which resolved to `src/` after porting from standalone `src/tri_axis_orai1/` into `src/enter_conjectures/suite_conn01b_r2/`) to `Path(__file__).resolve().parents[3]` so all four Wave-3 stages resolve `results/CONN01B_R2/` deterministically from inside the unified package.
2. **Stage 1–3 Default Output Path Hardening:** Upgraded `stage1_v0_vA_vB_vC.py`, `stage2_vD_vE_vF_vG.py`, and `stage3_vH_figs_manifest.py` so default output resolution targets `results/CONN01B_R2` via `EC2026_CONN01B_R2_RESULTS` / `EC2026_CONN01B_RESULTS_DIR` rather than an ephemeral temporary directory.
3. **Offline Verification CLI & Package Helper:** Added `enter_conjectures.suite_conn01b_r2.verify_artifacts()` and `studies/CONN01B_R2_run_suite.py --verify --summary` matching the `CONN01B`/`CONN06B` verification contract.
4. **AST & Portability Audit:** Verified 0 bare `assert` statements (`python3 -O` safe), 0 forbidden container/temp paths, 13/13 strict RFC-8259 study JSONs (`allow_nan=False`), and 74/74 SHA-256 matches across both `SHA256_MANIFEST_CONN01B_R2.json` and `sha256_manifest.json` (`ENTER-SHA256-MANIFEST/2.0`).

## 2. Wave-3 Empirical & Governance Contributions (`DRIFT-94`)
- **`CONN01BvI` (`S1_GOLD`, `A+`):** 49-tissue GTEx v8 `ORAI1` cis-eQTL conditional fine-mapping (1,471 significant across 17 tissues; 20 independent signals), pan-ancestry 1000G LD (`EUR`/`EAS`/`AFR`), prior-sensitivity Wakefield ABF sweep ($p_{12} \in \{10^{-6}, 10^{-5}, 5\times 10^{-5}, 10^{-4}\}$), and Open Targets v4 constraint (`LOEUF = 1.263`, myopathy `MONDO_0014383`, immunodeficiency `MONDO_0013007`).
- **`CONN01BvJ` (`S1_GOLD`, `A+`):** Live human aorta scRNA-seq (`GSE155468`, 48,128 QC cells, 11 donors) closing `bot_MISS[ORAI1_NOT_IN_AORTA_CACHE]` (cell-type-adjusted `CCDC71L`–`ORAI1` $\rho=+0.3290$, $p=6.15\times 10^{-3}$; macrophage $\rho=+0.6818$, $p=0.0208$) plus 10,000-permutation & exact Mann-Whitney OXPHOS robustness upgrade on `GSE132007`/`GSE132008` ($N=7,924$; `OXPHOS_ALL` $p=2.14\times 10^{-19}$).
- **`CONN01BvK` (`S1_GOLD`, `A+`):** Indication-matched OpenFDA FAERS True-PS disproportionality (`Deferiprone` vs `Deferasirox` Cardiomyopathy ROR = `5.662`, $p=0.0216$; `Ciclopirox` vs `Terbinafine` Cardiac Failure ROR = `4.545`, $p=1.12\times 10^{-4}$), ChEMBL v34 compound-vs-target separation (`bot_MISS[NO_PCHEMBL_ON_TARGET]`), and 8/8 `Zegocractin` (`CM4620`/`Auxora`) CT.gov v2 critical-care trial audit.
- **`CONN01BvH_R2` (`S1_GOLD`, `M`):** Integrated 12-study synthesis ledger, 22-node / 13-edge GraphML KG, 6 `ENTER-KIS 1.1` claims, and 74-file dual-schema SHA-256 seal.
