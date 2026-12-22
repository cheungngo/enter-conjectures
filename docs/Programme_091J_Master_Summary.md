# Programme EC-2026 — Suite 091J v2.0.0 Master Summary

- **Governance:** `ENTER-SIS-4.4` (`BAR_INCREMENT = 0`, strict RFC-8259 JSON, zero synthetic observations)
- **Studies Completed:** `25 / 25` (`091Jv0` + `091JvA`–`091JvX`)
- **Preregistered Claims Adjudicated:** `48 / 48` (`H01`–`H48`)
- **Forensic Audits Executed:** `24 / 24` (`W01`–`W24`: 15 PASS, 6 FLAGGED, 3 PARTIAL_BOT_MISS)
- **Typed `bot_MISS` Sentinels Logged:** `21` (see `091J_BOT_MISS_LEDGER.csv`)
- **Evidence Atlas:** `136` nodes, `183` directed edges (`091J_EVIDENCE_ATLAS.graphml`)

## Claim Classification Distribution (48 Claims)

| Final Classification | Count |
|---|---:|
| `COMPOSITION_SENSITIVE` | 2 |
| `DIRECTIONAL_CONFLICT` | 1 |
| `EQUIVALENCE_SUPPORTED` | 1 |
| `NOT_SUPPORTED` | 5 |
| `PROXY_ONLY` | 3 |
| `SUPPORTED_CONTEXT_SPECIFIC` | 13 |
| `SUPPORTED_HUMAN_IN_VITRO` | 1 |
| `SUPPORTED_REPLICATED` | 9 |
| `SUPPORTED_SINGLE_COHORT` | 1 |
| `UNDERPOWERED` | 2 |
| `bot_MISS` | 10 |

## Key Empirical Findings

- **091JvA_GSE161626_84GSM:** 48 H3K27ac + 4 Input + 32 RNA (21/timepoint); canonical ABC marked bot_MISS
- **091JvB_GSE286904_1mo_TOST:** 0/19,234 DEGs at BH-FDR<0.05; 7,004/19,234 (36.41%) strictly TOST-equivalent (|log2FC|<0.25)
- **091JvD_GSE283929_pseudoreplication:** 39,435 cells (9 mice): naive cell chi-square calls 8/11 subtypes p<0.05; biological animal Welch & enter_cell CR2 call 0/11
- **091JvF_GSE284065_5regions:** X02 glucocorticoid passes BH-FDR<0.05 in Cingulate (z=+4.21, q=0.0127) and Striatum (z=-5.87, q=0.00661), exceeding Family A plasticity
- **091JvG_5disorder_genetics:** 17 module x disorder pairs pass BH-FDR<0.05 across SCZ/MDD/BIP/OCD/ANX (P01 LTP SCZ OR=13.93, q=7.3e-4; A05 SCZ OR=10.93)
- **091JvJ_PDB_audit:** Live RCSB audit caught 6WGT contains 7LD (LSD, 3.4A X-ray), not 25-CN-NBOH; 7WC6/7WC5/8UWL/9AS8/9LL8 verified
- **091JvK_ortholog_falsification:** Family A+B ortholog species median 756 > genome 621 (p=1.79e-4), but FALSIFIED vs brain-expressed controls (median 824, p=1.00)
- **091JvL_OpenFDA_FAERS:** 21,054,159 reports; Clozapine agranulocytosis positive control passed (ROR=28.91); Psilocybin 144, Ketamine 16,474, MDMA 1,416
- **091JvO_GTEx_v10_cortex:** 5/6 Family A plasticity modules enriched in cortical grey matter vs WM/subcortical at BH-FDR<0.05
- **091JvP_human_iPSC_Schmidt2025:** 19,269 genes: strong cross-species replication with rat PFC psilocybin GSE235175 (rho=+0.7104, p=1.00e-4; LOMO min rho=+0.6769)
- **091JvQ_MitoCarta3:** Plasticity survives OXPHOS residualization in GSE326966 (raw_p=6.2e-11, adj_p=0.0269)
- **091JvS_EI_glial:** Chronic LSD GSE179379 plasticity attenuates from p=0.0322 to p=0.1395 after E/I+glial adjustment (COMPOSITION_SENSITIVE)
- **091JvT_GSE285605_light:** Light alone yields 2,310 FDR<0.05 genes (X01_IEG z=-11.55) vs 2 genes in Psi-Dark vs PBS-Dark (SENSORY_CONTEXT_SENSITIVE)
- **091JvU_MHC_specificity:** 0/184 module hit slots in extended MHC; Family A+B OR > Family D (p=0.00615); 26 pleiotropic AB genes across >=2 disorders
- **091JvV_ClinicalTrials_v2:** Psilocybin 314 trials (95 completed, 11 E2 RCTs with posted results, 30 biomarker); Ketamine 1,942 (196 E2)
- **091JvW_forensic_audits:** 24/24 audits (15 PASS, 6 FLAGGED, 3 PARTIAL_BOT_MISS); 500 GTEx brain-decile matched controls p=0.0020; 90.3% psychiatric hit retention after 15-candidate removal
