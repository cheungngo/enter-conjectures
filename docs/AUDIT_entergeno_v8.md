# Forensic Audit & Upgrade Report — Suite ENTERGENO (`v8.0.0` / `enter-genomics v0.5.0`)

## Governance & Invariants (ENTER-SIS 4.2)
- **`BAR_INCREMENT = 0`**, **`MISS != 0.0`**, **`EXPERIMENTAL_ADR_005`** quarantine on all newly introduced `ENTER-RESILIENCE` (`RSL-R01`–`RSL-R20`) and Pillar-3 algorithms.
- **Non-destructive policy**: All **146 legacy studies** (`108B`, `108Cv`, `108Dv`, `108F`, `108Ev`, `108Hv`, `108G`, `083D`) remain untouched. All **34 upgraded studies** carry the explicit `-entergeno` suffix under `results/entergeno/`.
- **Strict RFC 8259 JSON**: Zero bare `NaN`/`Infinity` tokens (fixing legacy `108BvL` bare `NaN` in `Baseline_TrainMean`).
- **Pinned Integration Lock**: `integration/enter_ec.lock.json` pins `enter-conjectures==8.0.0` to `enter-genomics==0.5.0`.

## Summary of 34 `-entergeno` Empirical Upgrades

| Study ID | Legacy ID | Suite | Status | Algorithms Applied | Key Forensic Outcome |
|---|---|---|---|---|---|
| `108BvA-entergeno` | `108BvA` | 108B | `CERTIFIED` | RSL-R04 ENTER-MODULE-CERT, P3-TabixRangeSpec, Age_x_Training_Interaction | SRL (16:4189369-4242283) module coverage kappa=0.90; age x training interaction p=0.5521 (guards against unsupported aged-only rescue claims). |
| `108BvB-entergeno` | `108BvB` | 108B | `CERTIFIED` | RSL-R15 ENTER-ORTHO-OBSERVE | Typed absence across 7 amphibian assemblies separates Leptobrachium syntenic loss (1) from Spea unannotated assembly gap (3; MISS != 0.0). |
| `108BvC-entergeno` | `108BvC` | 108B | `CERTIFIED` | P3-PGLS, Holm_FWER_8Pathway_Repair | PGLS residualization verified across mammalian orders (AnAge n=1023) with 8-pathway Holm FWER control on human repair/HGPS signatures. |
| `108BvD-entergeno` | `108BvD` | 108B | `CERTIFIED` | RSL-R01 ENTER-PHENOLOCK, RSL-R19 ENTER-PROXY-LADDER | PHENOLOCK exact-token parser eliminates Male-in-Female and EL-in-CONTROL traps; GSE276957 retains 0 FDR<0.05 CpGs after PC+Sex adjustment. |
| `108BvE-entergeno` | `108BvE` | 108B | `CERTIFIED` | RSL-R03 ENTER-TRIAD, RSL-R19 ENTER-PROXY-LADDER | ENTER-TRIAD direct Senescence-vs-Quiescence contrast accounts for shared Proliferating comparator covariance (direct diff=1.418, p=1.35e-01). |
| `108BvF-entergeno` | `108BvF` | 108B | `OVERCLAIM_CAPPED` | RSL-R09 ENTER-BALANCE-ID, RSL-R19 ENTER-PROXY-LADDER | BALANCE-ID dominant component=Z_salvage (D_max=0.7783143791867893); PROXY-LADDER caps transcript-only NAD index strictly at TRANSCRIPT_PROXY (not METABOLITE_FLUX). |
| `108BvG-entergeno` | `108BvG` | 108B | `SIGN_REVERSAL_DETECTED` | RSL-R05 ENTER-SIGNPATH | ENTER-SIGNPATH certifies the OXPHOS-confounded sign reversal on common OLS scale (unadjusted=-0.250 vs OLS-adjusted=0.088, flip lambda=33.27189195329102). |
| `108BvH-entergeno` | `108BvH` | 108B | `CONTRADICTION_DETECTED` | RSL-R06 ENTER-COMPLEX-GEOMETRY | COMPLEX-GEOMETRY verifies exact (1/n)sum(D_i^2)=((p-1)/p)(1-r_bar) identity (err=5.55e-17) and guards against sign-claim contradictions. |
| `108BvI-entergeno` | `108BvI` | 108B | `CERTIFIED` | RSL-R08 ENTER-GENOME-NULL, RSL-R17 ENTER-PERM-CERT | GENOME-NULL separates unsigned |LFC| dysregulation (p=0.0020) from signed directional bias (p=0.2355); PERM-CERT verifies B>=120 needed for 6-test BH feasibility. |
| `108BvJ-entergeno` | `108BvJ` | 108B | `CERTIFIED` | RSL-R07 ENTER-QUADRANT-CERT | QUADRANT-CERT certifies 3/12 tissue-aware modules under Holm-adjusted intersection-union conjunction. |
| `108BvK-entergeno` | `108BvK` | 108B | `TISSUE_AGE_CONTRAST_NOT_ESTIMABLE` | RSL-R01 ENTER-PHENOLOCK, RSL-R02 ENTER-DESIGN-CERT | DESIGN-CERT blocks GSE268218 Tissue-only age contrast (TISSUE_AGE_CONTRAST_NOT_ESTIMABLE, rho=0.707; 10 Aged vs 0 Young tissue samples) while certifying timepoint-adjusted design. |
| `108BvL-entergeno` | `108BvL` | 108B | `CERTIFIED` | RSL-R12 ENTER-FOLD-WITNESS, RSL-R18 ENTER-REUSE-BUDGET, P3-PREFLIGHT-GATE | FOLD-WITNESS certifies nested CV & RIDGE_LAMBDA_0.0001 identity; REUSE-BUDGET corrects 7 reported contrasts to N_eff=5 unique GEO accessions; legacy bare NaN sanitized to RFC 8259 null. |
| `108CvB-entergeno` | `108CvB` | 108Cv | `CERTIFIED` | RSL-R01 ENTER-PHENOLOCK, RSL-R04 ENTER-MODULE-CERT, enter-core.lifted | 108CvB upgraded with ENTER-PHENOLOCK & MODULE-CERT (kappa=1.00) retiring ad-hoc ddof/CI drift. |
| `108CvO-entergeno` | `108CvO` | 108Cv | `CERTIFIED` | RSL-R05 ENTER-SIGNPATH, RSL-R19 ENTER-PROXY-LADDER | 108CvO upgraded with SIGNPATH confounder sensitivity and TRANSCRIPT_PROXY ceiling enforcement. |
| `108DvF-entergeno` | `108DvF` | 108Dv | `CERTIFIED` | RSL-R11 ENTER-CLOCK-TRANSPORT, RSL-R12 ENTER-FOLD-WITNESS | 108DvF upgraded with enter-prs LOCO-CV MSE decomposition and nested fold-leakage witness. |
| `108EvB-entergeno` | `108EvB` | 108Ev | `CERTIFIED` | enter-cell.cr2, RSL-R10 ENTER-COMPOSITION-ID | 108EvB single-cell module hardened with donor-clustered CR2 & Kitagawa intrinsic-vs-compositional decomposition. |
| `108EvC-entergeno` | `108EvC` | 108Ev | `CERTIFIED` | enter-spatial.nulls, RSL-R17 ENTER-PERM-CERT | 108EvC spatial enrichment audited with layer-restricted permutation floor & BH feasibility certificate. |
| `108EvI-entergeno` | `108EvI` | 108Ev | `CERTIFIED` | RSL-R06 ENTER-COMPLEX-GEOMETRY, RSL-R09 ENTER-BALANCE-ID | 108EvI stoichiometry/balance audited for single-gene dominance and exact dispersion identity. |
| `108EvM-entergeno` | `108EvM` | 108Ev | `CERTIFIED` | RSL-R08 ENTER-GENOME-NULL, RSL-R17 ENTER-PERM-CERT | 108EvM positional/subtelomeric audit upgraded with Freedman-Lane QR chr-arm block permutation. |
| `108EvQ-entergeno` | `108EvQ` | 108Ev | `CERTIFIED` | RSL-R11 ENTER-CLOCK-TRANSPORT, RSL-R12 ENTER-FOLD-WITNESS | 108EvQ cross-cohort clock transport audited with Simpson's paradox sign-reversal guard. |
| `108EvR-entergeno` | `108EvR` | 108Ev | `CERTIFIED` | RSL-R18 ENTER-REUSE-BUDGET, RSL-R20 ENTER-RESILIENCE-ATLAS | 108EvR synthesis enforces cohort-reuse N_eff ledger across Suite 108Ev. |
| `108FvE-entergeno` | `108FvE` | 108F | `CERTIFIED` | RSL-R03 ENTER-TRIAD, RSL-R07 ENTER-QUADRANT-CERT, P3-PREFLIGHT-GATE | 108FvE upgraded with ENTER-TRIAD covariance bounds and strict RFC 8259 preflight verification. |
| `108HvC-entergeno` | `108HvC` | 108Hv | `COMPOSITION_CONFOUNDED` | enter-cell.decomposition, RSL-R10 ENTER-COMPOSITION-ID | 108HvC bulk-vs-cell-type shift audited via Kitagawa donor bootstrap separating intrinsic vs compositional fractions. |
| `108HvF-entergeno` | `108HvF` | 108Hv | `CERTIFIED` | enter-magma.competitive, RSL-R04 ENTER-MODULE-CERT, RSL-R17 ENTER-PERM-CERT | 108HvF pathway enrichment upgraded with gene-length/LD-aware competitive framing and PERM-CERT. |
| `108HvI-entergeno` | `108HvI` | 108Hv | `CERTIFIED` | RSL-R18 ENTER-REUSE-BUDGET, RSL-R19 ENTER-PROXY-LADDER | 108HvI genetic-evidence synthesis hardened with ReuseBudget and ProxyLadder epistemic tags. |
| `108GvB-entergeno` | `108GvB` | 108G | `CERTIFIED` | enter-cell.cr2, RSL-R10 ENTER-COMPOSITION-ID | 108GvB single-cell resilience upgraded with CR2 donor-clustered SEs and Kitagawa bootstrap. |
| `108GvC-entergeno` | `108GvC` | 108G | `CERTIFIED` | enter-spatial.nulls, RSL-R08 ENTER-GENOME-NULL | 108GvC spatial audit upgraded with minimum_empirical_p floor and Freedman-Lane spatial null. |
| `108GvE-entergeno` | `108GvE` | 108G | `CERTIFIED` | enter-mr.CisMRStudy, enter-mr.fieller_confidence_set | 108GvE cis-MR upgraded with weak-IV Fieller confidence sets and sample-overlap graph audit. |
| `108GvF-entergeno` | `108GvF` | 108G | `CERTIFIED` | enter-coloc.seesaw_coloc_power_budget, enter-coloc.kriging_rss | 108GvF colocalization upgraded with seesaw power budget and conditional Kriging RSS mismatch filter. |
| `108GvG-entergeno` | `108GvG` | 108G | `CERTIFIED` | enter-mr.SampleOverlapGraph, RSL-R18 ENTER-REUSE-BUDGET | 108GvG multi-ancestry MR audited for shared-eQTLGen exposure overlap via SampleOverlapGraph. |
| `108GvJ-entergeno` | `108GvJ` | 108G | `CERTIFIED` | cgr-enter.score_dual_backfire_reversal, cgr-enter.efficacy_gated_pareto_frontier | 108GvJ perturbation ranking upgraded with pre-dominance dual-backfire filtering (MISS != 0.0). |
| `108GvL-entergeno` | `108GvL` | 108G | `COMPOSITION_CONFOUNDED` | enter-cell.decomposition, RSL-R10 ENTER-COMPOSITION-ID | 108GvL tissue-composition audit quantifies compositional vs intrinsic expression share via Kitagawa bootstrap. |
| `108GvS-entergeno` | `108GvS` | 108G | `CERTIFIED` | RSL-R11 ENTER-CLOCK-TRANSPORT, RSL-R12 ENTER-FOLD-WITNESS | 108GvS multi-cohort transport benchmark audited with LOCO-CV MSE decomposition. |
| `108GvT-entergeno` | `108GvT` | 108G | `CERTIFIED` | RSL-R18 ENTER-REUSE-BUDGET, RSL-R20 ENTER-RESILIENCE-ATLAS | 108GvT Atlas synthesis enforces cross-suite EvidenceIndependenceLedger and Enter-ReuseBudget. |
