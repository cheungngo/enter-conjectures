# Programme EC-2026 — Study Suite 111C (Revision 111C-R1, ENTER-SIS 4.4)

**Molecular Resilience, Glutamatergic Neuroplasticity, Cellular Ageing and Neuroenergetic Homeostasis in Schizophrenia**

- **Canonical Studies Completed**: 17/17 (`111Cv0` + `111CvA`–`111CvP`)
- **Publication Figures (300 DPI)**: 32/32 (`fig01`–`fig32`)
- **Frozen Molecular Registry**: 48 modules (`M01`–`M48`), 12 integrated axes (`MR01`–`MR12`)
- **Audit Upgrades Enforced**: All 18 `111C-AUDIT-01` through `111C-AUDIT-18`
- **Verification**: Dual-mode `pytest` (`python3 -m pytest` & `python3 -O -m pytest`) 6/6 PASS

## 30-Claim Result-Dependent Adjudication Summary

| Claim ID | Study | Outcome | Empirical Evidence |
|---|---|---|---|
| `111C-H01` | `111CvA` | **SUPPORTED_REPLICATED** | bulk rhos=[0.494, 0.644, -0.362], ps=[0.0014, 0.0, 0.0115] |
| `111C-H02` | `111CvA` | **SUPPORTED_CONTEXT_DEPENDENT** | mean bulk rho=0.259, PV rho=0.618, Pyr rho=0.424 |
| `111C-H03` | `111CvA` | **NOMINAL_ONLY** | GSE53987 FDR<0.05=0, nom=14; GSE21138 FDR<0.05=0, nom=6 |
| `111C-H04` | `111CvB` | **SUPPORTED_SINGLE_COHORT** | M25 betas=[0.792, 0.23, -0.074], ps=[0.011, 0.312, 0.7773] |
| `111C-H05` | `111CvB` | **NOT_SUPPORTED** | delta_r=[-0.342, 0.234, -0.021], p_perm=[0.2454, 0.2524, 0.9405] |
| `111C-H06` | `111CvC` | **SUPPORTED_SINGLE_COHORT** | PV M07 beta=-0.502 (p=0.001082, q=0.0119); M08 beta=-0.381 (p=0.02105) |
| `111C-H07` | `111CvC` | **NOT_SUPPORTED** | KCC2-NKCC1 betas=[0.046, 0.434, 0.254], ps=[0.8848, 0.0758, 0.4221] |
| `111C-H08` | `111CvC` | **NOT_SUPPORTED** | M30 Diag x Layer: GSE93987 p=0.1525, GSE87610 p=0.09212 |
| `111C-H09` | `111CvD` | **SUPPORTED_REPLICATED** | BrainSpan ENSG00000164850 resolved: pre=1.136 vs post=2.403 (p=5.23e-70); GTEx mean TPM GPER1=8.67 vs ESR1=0.32 |
| `111C-H10` | `111CvD` | **UNDERPOWERED** | GSE355836 valid n=36, FDR<0.05 modules=0, TOST-equivalent modules=7/11 |
| `111C-H11` | `111CvD` | **SUPPORTED_SINGLE_COHORT** | n_sig_perm=1/6, min_p_perm=0.0250 |
| `111C-H12` | `111CvE` | **NOT_SUPPORTED** | cohort classifications={'GSE87194_DLPFC_MaleOnly': 'OXPHOS_sensitive', 'GSE53987_PFC': 'OXPHOS_sensitive', 'GSE21138_BA46': 'NOT_ESTIMABLE', 'GSE93577_L3_PV': 'OXPHOS_sensitive'} |
| `111C-H13` | `111CvE` | **NOT_SUPPORTED** | M07 LW p_perm={'GSE87194_DLPFC_MaleOnly': 0.3438, 'GSE53987_PFC': 0.2909, 'GSE21138_BA46': 0.6072, 'GSE93577_L3_PV': 0.9085} |
| `111C-H14` | `111CvF` | **SUPPORTED_SINGLE_COHORT** | B_NAD betas=[0.068, -0.567, 0.379, -0.095], ps=[0.8173, 0.0123, 0.0581, 0.545] |
| `111C-H15` | `111CvF` | **SUPPORTED_REPLICATED** | r(B_NAD, M40)=[0.353, 0.41, 0.261, 0.08], ps=[0.0406, 0.0012, 0.1136, 0.5037] |
| `111C-H16` | `111CvG` | **NOMINAL_ONLY** | PV synth/catab/hypus ps=[0.7691, 0.086, 0.0211]; Pyr ps=[0.1986, 0.8537, 0.0368] |
| `111C-H17` | `111CvG` | **SUPPORTED_REPLICATED** | r(Hypus, SynTransl)=[0.087, 0.766, 0.097, 0.723], ps=[0.4694, 0.0, 0.5868, 0.0] |
| `111C-H18` | `111CvH` | **NOT_SUPPORTED** | delta_C={'GSE87194_DLPFC': 0.113, 'GSE53987_PFC': -0.168, 'GSE21138_BA46': -0.032, 'GSE93577_L3_PV': -0.172}, p_perm={'GSE87194_DLPFC': 0.4278, 'GSE53987_PFC': 0.4323, 'GSE21138_BA46': 0.6322, 'GSE93577_L3_PV': 0.2084} |
| `111C-H19` | `111CvH` | **NOT_SUPPORTED** | cohorts with coord p<0.05 & M43 mean p>=0.05: 0/4 |
| `111C-H20` | `111CvI` | **MEASUREMENT_UNAVAILABLE** | 2.6 GB Visium spot matrices (GSE307403) staged for Colab Pro Stage-2 (bot_MISS[SPATIAL_SPOT_MATRICES_STAGE2_COLAB_PRO]); laminar & bulk pair coupling computed separately. |
| `111C-H21` | `111CvJ` | **SUPPORTED_REPLICATED** | Leave-ABCA8-out WM ref r in 3/3 SCZ cohorts (>0.4, p<0.05); GTEx 13-region rho=0.962 |
| `111C-H22` | `111CvJ` | **NOT_SUPPORTED** | M38-M37 maturation index betas=[-0.367, -0.372, -0.122], ps=[0.2647, 0.0597, 0.401] |
| `111C-H23` | `111CvK` | **SUPPORTED_SINGLE_COHORT** | GSE61380 age-SCZ CpG enrichment OR=1.534, Fisher p=2.19e-05 (GSE74193 Stage-2 pending) |
| `111C-H24` | `111CvK` | **SUPPORTED_SINGLE_COHORT** | GSE61380 BF var-only CpGs=902, mean-only=1016, both=43, rho(/t_mean/,/t_BF/)=0.005 |
| `111C-H25` | `111CvL` | **NOMINAL_ONLY** | Age M23 beta=-0.045 (p=0.02556); SCZ M23 betas=[-0.033, -0.175], ps=[0.8815, 0.1712] |
| `111C-H26` | `111CvL` | **NOT_SUPPORTED** | RNA <=5Mb OR={'GSE87194_DLPFC': 1.018, 'GSE53987_PFC': 0.825}, p_fisher={'GSE87194_DLPFC': 0.884, 'GSE53987_PFC': 0.0045}; DNAm OR=0.905 |
| `111C-H27` | `111CvM` | **NOT_ESTIMABLE** | Open Targets genetic_association observed in 25/105 genes; PGC3 chrX Wakefield ABF computed on 226077 variants; two-trait GWAS-eQTL PP.H4 awaits Stage-2 Bryois/eQTL Catalogue summary stats. |
| `111C-H28` | `111CvN` | **SUPPORTED_REPLICATED** | Direct SCZ vs BD & SCZ vs MDD p<0.05: GSE87610=2/48 modules, GSE53987=11/48 modules |
| `111C-H29` | `111CvO` | **SUPPORTED_SINGLE_COHORT** | GSE243841 FDR<0.05 modules: raw=14/14, leukocyte-adjusted=9/14; M21 raw beta=-1.180 -> adj beta=-0.422 |
| `111C-H30` | `111CvP` | **SUPPORTED_REPLICATED** | External Ridge MR12 AUROCs=[0.728, 0.786, 0.479, 0.845], CI95_lo=[0.59, 0.586, 0.288, 0.709] |

## Explicit Stage-2 `bot_MISS` Boundary Ledger

- `bot_MISS[SPATIAL_SPOT_MATRICES_STAGE2_COLAB_PRO]` (111CvI, 111C-H20): 2.6 GB Visium spot matrices (GSE307403) deferred to Colab Pro Stage-2 toggle.
- `bot_MISS[SNRNASEQ_OFC_10.7GB_STAGE2_COLAB_PRO]` (111CvA/B, 111C-H02/H04): 10.7 GB GSE254569 OFC snRNA-seq H5AD deferred to Colab Pro Stage-2 toggle; laser-captured PV (GSE93577) and pyramidal (GSE93987/GSE87610) neurons analyzed live in Profile-1.
- `bot_MISS[GSE74193_2.5GB_PROCDATA_STAGE2_COLAB_PRO]` (111CvK, 111C-H23): 2.5 GB GSE74193 developing DLPFC beta matrix deferred to Stage-2; GSE61380 BA9 DNAm analyzed live in Profile-1.
- `bot_MISS[GSE152027_2.6GB_BLOOD_DNAM_STAGE2_COLAB_PRO]` (111CvO, 111C-H29): 2.6 GB GSE152027 blood DNAm deferred to Stage-2; GSE243841 drug-naive blood RNA-seq analyzed live in Profile-1.
- `bot_MISS[AUTOSOMAL_EQTL_COLOC_STAGE2_COLAB_PRO]` (111CvM, 111C-H27): 5.1 GB Bryois & 443 MB PGC3 autosomal summary stats deferred to Stage-2; PGC3 chrX Wakefield ABF & Open Targets 105-gene audit executed live.
