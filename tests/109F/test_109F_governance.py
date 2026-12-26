"""Zero-bare-assert dual-mode pytest suite for Programme EC-2026 Suite 109F-R2 (v2.0.0, 25 studies).

Uses explicit pytest.fail(...) via _check(...) rather than bare assert statements so every check
executes identically under both `python3 -m pytest` and `python3 -O -m pytest` (ENTER-SIS 4.4).
"""
import os, json, glob, math, csv
import pytest

BASE = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results", "109F")

def _check(cond: bool, msg: str) -> None:
    if not cond:
        pytest.fail(msg)

def _reject_const(tok: str):
    raise ValueError(f"Non-RFC8259 JSON token: {tok}")

def _strict_json(path: str):
    with open(path, "r", encoding="utf-8") as f:
        raw = f.read()
    obj = json.loads(raw, parse_constant=_reject_const)
    json.dumps(obj, allow_nan=False)
    return obj

def test_01_all_25_studies_strict_rfc8259_and_r2_counts():
    files = sorted(glob.glob(os.path.join(BASE, "study_results", "109Fv*.json")))
    _check(len(files) == 25, f"Expected 25 study JSONs, found {len(files)}")
    live_n, part_n = 0, 0
    for fp in files:
        d = _strict_json(fp)
        _check(d.get("revision") == "109F-R2", f"Missing 109F-R2 revision in {fp}")
        gov = d.get("governance", {})
        _check(gov.get("PUBLIC_DATA_ONLY") is True, "PUBLIC_DATA_ONLY must be True")
        _check(gov.get("SYNTHETIC_BIOLOGICAL_OBSERVATIONS") is False, "SYNTHETIC_BIOLOGICAL_OBSERVATIONS must be False")
        _check(gov.get("MISSING_AS_ZERO") is False, "MISSING_AS_ZERO must be False")
        _check(gov.get("BAR_INCREMENT") == 0, "BAR_INCREMENT must be 0")
        _check(len(d.get("enter_genomics_versions", {})) == 9, "Expected 9 enter-genomics packages recorded")
        if d.get("status") == "LIVE_COMPLETED":
            live_n += 1
        elif d.get("status") == "PARTIAL_LIVE_WITH_BOT_MISS":
            part_n += 1
    _check(live_n == 22 and part_n == 3, f"Expected 22 LIVE_COMPLETED + 3 PARTIAL, got {live_n} + {part_n}")

def test_02_109Fv0_fmap_and_ldsc_chrx():
    s0 = _strict_json(os.path.join(BASE, "study_results", "109Fv0.json"))
    _check(s0["metrics"]["enter_fmap_independent_sources"] == 25, "Expected 25 independent sources via enter_fmap")
    _check(s0["metrics"]["enter_genomics_packages_wired"] == 9, "Expected 9 enter-genomics packages wired")
    _check("KDM6A" in s0["metrics"]["enter_ldsc_chrx_domain_audit"], "Missing KDM6A in enter_ldsc chrX audit")

def test_03_109FvA_cr2_tost_and_wild_bootstrap():
    sA = _strict_json(os.path.join(BASE, "study_results", "109FvA.json"))
    _check(sA["metrics"]["n_paired_donors"] == 183, "Expected 183 paired donors in GSE217633")
    _check(sA["r2_upgrades"]["n_q1_clocks_tost_equivalent"] == 4, "Expected 4/4 Q1 clocks TOST equivalent within ±0.02")
    _check(sA["r2_upgrades"]["enter_core_li_ji_meff_44_sentinels"]["m_eff"] > 10.0, "Invalid Li & Ji Meff")

def test_04_109FvC_exact_signflip_and_109FvD_steiger():
    sC = _strict_json(os.path.join(BASE, "study_results", "109FvC.json"))
    sf = sC["r2_upgrades"]["cgr_enter_exact_donor_signflip_dCA"]["F01_IFN_STAT1_MHC1"]
    _check(sf["all_5_donors_suppressed"] is True and abs(sf["exact_signflip_p_less"] - 0.03125) < 1e-6, "dCA exact signflip mismatch")
    sD = _strict_json(os.path.join(BASE, "study_results", "109FvD.json"))
    stg = sD["r2_upgrades"]["enter_core_steiger_tpe_old_decoupling_test"]
    _check(stg["steiger_z"] > 3.0 and stg["steiger_p"] < 0.005, f"Unexpected Steiger test: {stg}")
    _check(0.4 < sD["r2_upgrades"]["enter_core_normalized_fragmentation_entropy_delta_beta"] < 0.95, "Invalid fragmentation entropy")

def test_05_newly_unlocked_single_cell_cohorts_E_F_G_H_L():
    sE = _strict_json(os.path.join(BASE, "study_results", "109FvE.json"))
    _check(sE["status"] == "LIVE_COMPLETED" and sE["r2_live_gse332711_single_cell"]["total_valid_single_cells"] > 150000, "109FvE GSE332711 cell count low")
    sF = _strict_json(os.path.join(BASE, "study_results", "109FvF.json"))
    _check(sF["status"] == "LIVE_COMPLETED" and sF["r2_live_gse299348_colon_single_cell"]["total_mucosal_t_cells_quantified"] > 500000, "109FvF GSE299348 cell count low")
    sG = _strict_json(os.path.join(BASE, "study_results", "109FvG.json"))
    _check(sG["r2_live_gse328561_longitudinal_single_cell"]["n_h5_libraries_executed"] == 13, "109FvG expected 13 TARA .h5 libraries")
    sH = _strict_json(os.path.join(BASE, "study_results", "109FvH.json"))
    _check(sH["status"] == "LIVE_COMPLETED" and sH["r2_live_gse332837_nk_single_cell"]["total_nk_cells_quantified"] > 25000, "109FvH GSE332837 NK count low")
    sL = _strict_json(os.path.join(BASE, "study_results", "109FvL.json"))
    _check(sL["status"] == "LIVE_COMPLETED" and sL["r2_live_gse319646_lung_single_cell"]["n_lung_donors_executed"] == 15, "109FvL expected 15 lung donors")

def test_06_109FvJ_wakefield_coloc_and_109FvK_sign_cancellation():
    sJ = _strict_json(os.path.join(BASE, "study_results", "109FvJ.json"))
    col = sJ["r2_upgrades"]["enter_coloc_gtex_v8_lymphoid_vs_vascular_abf"]
    _check(col["CD40"]["pp_h3_distinct"] > 0.99, "CD40 GTEx v8 lymphoid vs vascular PP.H3 should exceed 0.99")
    sK = _strict_json(os.path.join(BASE, "study_results", "109FvK.json"))
    rc = sK["r2_upgrades"]["enter_core_relative_sign_cancellation_audit"]
    _check(rc["ATP2A2_vs_IL7R"]["cancellation_flagged"] is True, "ATP2A2_vs_IL7R cancellation flag expected")

def test_07_109FvM_jackknife_109FvN_327k_tost_and_109FvP_huber():
    sN = _strict_json(os.path.join(BASE, "study_results", "109FvN.json"))
    _check(sN["metrics"]["n_cpgs_audited"] > 300000 and sN["metrics"]["n_fdr05_NAD_KO_vs_WT"] == 0, "109FvN 327K NAD KO FDR check failed")
    _check(sN["r2_upgrades"]["cgr_enter_tost_global_nad_depletion_0p01_margin"]["equivalent_within_0p01"] is True, "109FvN TOST equivalence failed")
    sP = _strict_json(os.path.join(BASE, "study_results", "109FvP.json"))
    hub = sP["r2_upgrades"]["enter_core_huber_irls_confounder_residualization"]
    _check(hub["corr_r_disease_vs_proliferation"] > 0.85 and hub["f13_residualized_z"]["DNMT1"] < hub["f13_raw_z"]["DNMT1"], "109FvP Huber residualization failed")

def test_08_109FvQ_nigerian_epic_and_109FvR_1000g_ld_fieller_mr():
    sQ = _strict_json(os.path.join(BASE, "study_results", "109FvQ.json"))
    _check(sQ["r2_live_nigerian_epic_gse298812"]["n_samples_streamed"] == 245, "Expected 245 Nigerian PLWH EPIC samples")
    _check(sQ["r2_live_nigerian_epic_gse298812"]["cross_ancestry_EUR_blood_to_AFR_Nigerian_cfDNA_transfer"]["spearman_rho"] > 0.85, "Nigerian transfer rho low")
    sR = _strict_json(os.path.join(BASE, "study_results", "109FvR.json"))
    ens = sR["r2_upgrades"]["live_ensembl_1000g_ceu_yri_chb_ld_decoupling"]
    _check(ens["OAS1"]["enter_core_decoupling_index"] > 0.95, "OAS1 1000G CEU->YRI decoupling index expected > 0.95")
    _check(len(sR["r2_upgrades"]["enter_mr_gtex_v8_cis_wald_and_fieller"]) == 5, "Expected 5 GTEx v8 cis-MR Fieller analyses")

def test_09_109FvS_tb_epicv2_and_cannabis_snmultiome_live():
    sS = _strict_json(os.path.join(BASE, "study_results", "109FvS.json"))
    _check(sS["status"] == "LIVE_COMPLETED", "109FvS must be LIVE_COMPLETED")
    _check(sS["r2_live_comorbidity_specificity"]["gse304107_epicv2"]["n_collapsed_panel_cpgs"] > 2500, "GSE304107 EPICv2 probe count low")
    _check(sS["r2_live_comorbidity_specificity"]["gse356640_cannabis_snmultiome"]["n_donors_streamed"] == 12, "GSE356640 donor count != 12")

def test_10_109FvV_sigcom_lincs_and_109FvW_faers_ror():
    sV = _strict_json(os.path.join(BASE, "study_results", "109FvV.json"))
    _check(sV["r2_live_sigcom_lincs_l1000"]["n_cns_signatures"] == 500, "Expected 500 live SigCom LINCS CNS signatures")
    sW = _strict_json(os.path.join(BASE, "study_results", "109FvW.json"))
    ror = sW["r2_upgrades"]["faers_art_coadmin_immune_hepato_ror_vs_metformin"]
    _check(ror["Pembrolizumab_PD1"]["ror_vs_metformin_art_backbone"] > 5.0, "Pembrolizumab+ART immune ROR expected > 5.0")
    _check(ror["Semaglutide_GLP1R"]["safety_tier"] == "CLEAN_REAL_WORLD_CO_ADMIN_PROFILE", "Semaglutide+ART safety tier mismatch")

def test_11_ledgers_claims_jsonl_and_zero_imputation_bot_miss():
    with open(os.path.join(BASE, "ledgers", "109F_CONJECTURES_H01_H24.csv"), encoding="utf-8") as fh:
        conjs = list(csv.DictReader(fh))
    _check(len(conjs) == 24, f"Expected 24 conjectures, got {len(conjs)}")
    with open(os.path.join(BASE, "ledgers", "109F_20LEDGER_AUDIT.csv"), encoding="utf-8") as fh:
        ledgers = list(csv.DictReader(fh))
    _check(len(ledgers) == 20 and all(r["status"] == "PASS" for r in ledgers), "20-ledger audit did not pass 20/20")
    with open(os.path.join(BASE, "bot_miss", "109F_BOT_MISS_REGISTRY.csv"), encoding="utf-8") as fh:
        bms = list(csv.DictReader(fh))
    _check(len(bms) == 3 and all(r["zero_imputed"] == "False" for r in bms), f"Expected 3 zero-imputation bot_MISS rows, got {len(bms)}")
    with open(os.path.join(BASE, "knowledge_graph", "109F_enter_connections_claims.jsonl"), encoding="utf-8") as fh:
        claims = [json.loads(ln, parse_constant=_reject_const) for ln in fh if ln.strip()]
    _check(len(claims) == 24, "Expected 24 ENTER-KIS 2.0 JSONL claims")

def test_12_eight_300dpi_figures_and_interactive_dashboard():
    figs = sorted(glob.glob(os.path.join(BASE, "figures", "Fig*_109F_R2_*.png")))
    _check(len(figs) == 8, f"Expected 8 R2 300-DPI figures, found {len(figs)}")
    for fp in figs:
        _check(os.path.getsize(fp) > 30000, f"Figure too small: {fp}")
    dash = os.path.join(BASE, "109F_Interactive_Dashboard.html")
    _check(os.path.isfile(dash) and os.path.getsize(dash) > 4000, "Missing interactive HTML dashboard")
