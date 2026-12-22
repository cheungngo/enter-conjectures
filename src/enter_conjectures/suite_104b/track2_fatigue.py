"""Track 2 — Cross-syndrome mitochondrial translation replication (104BvD), paired human perturbations (104BvE), and frozen FRS 1.0 (104BvF)."""
from __future__ import annotations

import re
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd

from . import common, config, geo_loader


def _nlr_proxy(expr: pd.DataFrame) -> np.ndarray:
    neut, _ = common.module_score_z(expr, config.FROZEN_GENE_SETS["Neutrophil_Proxy"])
    lymp, _ = common.module_score_z(expr, config.FROZEN_GENE_SETS["Lymphocyte_Proxy"])
    return (neut - lymp).to_numpy(dtype=float)


def _extract_cohort_case_ctrl(acc: str) -> Tuple[pd.DataFrame, np.ndarray, np.ndarray, str, str]:
    """Return (expr_df, case_mask, ctrl_mask, compartment, phenotype_label) using strictly verified metadata."""
    if acc == "GSE19738":
        expr, meta, _ = geo_loader.load_geo_gene_matrix("GSE19738")
        txt = meta["combined_text"].str.lower()
        # Baseline MDD vs Control (separate from LPS challenge!)
        is_basal = txt.str.contains("basal")
        case = (is_basal & txt.str.contains("mdd")).to_numpy()
        ctrl = (is_basal & txt.str.contains("control")).to_numpy()
        return expr, case, ctrl, "WHOLE_BLOOD", "MDD_Baseline"
    if acc == "GSE98793":
        expr, meta, _ = geo_loader.load_geo_gene_matrix("GSE98793")
        txt = meta["combined_text"].str.lower()
        ctrl = txt.str.contains("cntl|healthy control|whole_blood_control").to_numpy()
        case = (~ctrl) & txt.str.contains("mdd|major depressive").to_numpy()
        return expr, case, ctrl, "WHOLE_BLOOD", "MDD"
    if acc == "GSE76826":
        expr, meta, _ = geo_loader.load_geo_gene_matrix("GSE76826")
        txt = meta["combined_text"].str.lower()
        ctrl = txt.str.contains("state: healthy").to_numpy()
        case = txt.str.contains("state: depression").to_numpy()
        return expr, case, ctrl, "WHOLE_BLOOD", "MDD_Acute"
    if acc == "GSE38206":
        expr, meta, _ = geo_loader.load_geo_gene_matrix("GSE38206")
        txt = meta["combined_text"].str.lower()
        # Acute (0w / 1 wk) MDE vs baseline Control (0w / 1 wk)
        w0 = meta["title"].str.contains("-0w", case=False, na=False)
        case = (w0 & txt.str.contains("mde|major depressive")).to_numpy()
        ctrl = (w0 & txt.str.contains("status: control")).to_numpy()
        return expr, case, ctrl, "PBMC", "MDD_Acute"
    if acc == "GSE39653":
        expr, meta, _ = geo_loader.load_geo_gene_matrix("GSE39653")
        txt = meta["combined_text"].str.lower()
        case = txt.str.contains("major depressive disorder").to_numpy()
        ctrl = txt.str.contains("healthy control").to_numpy()
        return expr, case, ctrl, "PBMC", "MDD"
    raise ValueError(f"Unsupported cohort {acc}")


def run_104bvd(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvD — Cross-syndrome mitochondrial translation replication (compartment-quarantined + NLR-adjusted + LOO)."""
    out_dir = config.RESULTS_DIR / "104BvD"
    out_dir.mkdir(parents=True, exist_ok=True)

    core4 = config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]
    mc = geo_loader.load_mitocarta3()
    mc_transl = []
    if not mc.empty and "MitoCarta3.0_MitoPathways" in mc.columns:
        mask = mc["MitoCarta3.0_MitoPathways"].astype(str).str.contains("Mitochondrial central dogma > Translation", case=False, na=False)
        mc_transl = sorted(mc.loc[mask, "Symbol"].dropna().unique().tolist())

    rows: List[Dict[str, Any]] = []
    loo_rows: List[Dict[str, Any]] = []

    for acc in ["GSE19738", "GSE98793", "GSE76826", "GSE38206", "GSE39653"]:
        expr, case_m, ctrl_m, comp, pheno = _extract_cohort_case_ctrl(acc)
        sub_mask = case_m | ctrl_m
        expr_sub = expr.loc[:, sub_mask]
        y_bin = case_m[sub_mask].astype(float)
        ctrl_sub = ctrl_m[sub_mask]

        score_c4, cov_c4 = common.module_score_z(expr_sub, core4, ref_mask=ctrl_sub)
        score_mc, cov_mc = common.module_score_z(expr_sub, mc_transl, ref_mask=ctrl_sub)
        nlr = _nlr_proxy(expr_sub)

        unadj_c4 = common.hedges_g_welch(score_c4[y_bin == 1].to_numpy(), score_c4[y_bin == 0].to_numpy())
        adj_c4 = common.partial_ols_effect(score_c4.to_numpy(), y_bin, covariates=nlr)
        unadj_mc = common.hedges_g_welch(score_mc[y_bin == 1].to_numpy(), score_mc[y_bin == 0].to_numpy())
        adj_mc = common.partial_ols_effect(score_mc.to_numpy(), y_bin, covariates=nlr)

        # Leave-one-gene-out for core4
        max_gene_contrib = 0.0
        for g_drop in cov_c4:
            rem = [g for g in cov_c4 if g != g_drop]
            s_loo, _ = common.module_score_z(expr_sub, rem, ref_mask=ctrl_sub)
            r_loo = common.hedges_g_welch(s_loo[y_bin == 1].to_numpy(), s_loo[y_bin == 0].to_numpy())
            delta = abs((unadj_c4["g"] or 0.0) - (r_loo["g"] or 0.0))
            max_gene_contrib = max(max_gene_contrib, delta)
            loo_rows.append({
                "cohort": acc, "compartment": comp, "dropped_gene": g_drop,
                "g_full": unadj_c4["g"], "g_loo": r_loo["g"], "p_loo": r_loo["p"], "delta_g": delta,
            })

        rows.append({
            "cohort": acc,
            "compartment": comp,
            "phenotype": pheno,
            "n_case": unadj_c4["n_case"],
            "n_ctrl": unadj_c4["n_ctrl"],
            "core4_cov": len(cov_c4),
            "core4_g_unadj": unadj_c4["g"],
            "core4_se": unadj_c4["se"],
            "core4_ci_lo": unadj_c4["ci_lo"],
            "core4_ci_hi": unadj_c4["ci_hi"],
            "core4_p_unadj": unadj_c4["p"],
            "core4_beta_nlr_adj": adj_c4["beta"],
            "core4_p_nlr_adj": adj_c4["p"],
            "mc_transl_cov": len(cov_mc),
            "mc_transl_g_unadj": unadj_mc["g"],
            "mc_transl_se": unadj_mc["se"],
            "mc_transl_p_unadj": unadj_mc["p"],
            "mc_transl_beta_nlr_adj": adj_mc["beta"],
            "mc_transl_p_nlr_adj": adj_mc["p"],
            "max_loo_gene_delta_g": max_gene_contrib,
        })

    # Audit GSE275334 (ME/CFS & Long COVID PBMC targeted 635-gene panel)
    expr275, meta275 = geo_loader.load_gse275334_xlsx()
    for grp in ["ME_CFS", "LongCOVID"]:
        sub = meta275["group"].isin([grp, "Control"]).to_numpy()
        esub = expr275.loc[:, sub]
        y_bin = (meta275.loc[sub, "group"] == grp).to_numpy().astype(float)
        ctrl_sub = (meta275.loc[sub, "group"] == "Control").to_numpy()
        c4_present = [g for g in core4 if g in esub.index]
        # Score inflammatory module (which IS covered on the 635-gene immune panel)
        infl_s, infl_cov = common.module_score_z(esub, config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"], ref_mask=ctrl_sub)
        infl_res = common.hedges_g_welch(infl_s[y_bin == 1].to_numpy(), infl_s[y_bin == 0].to_numpy())
        ledger.record(
            "104BvD", f"GSE275334:{grp}:Core4", "bot_MISS[INSUFFICIENT_GENE_COVERAGE]", "PBMC",
            f"GSE275334 is a 635-gene targeted immune panel with 0/4 core mitochondrial translation genes; inflammatory panel ({len(infl_cov)} genes) scored instead (g={infl_res['g']:.3f}, p={infl_res['p']:.4g})" if infl_res["g"] is not None else "0/4 core4 genes",
        )
        rows.append({
            "cohort": f"GSE275334_{grp}",
            "compartment": "PBMC",
            "phenotype": grp,
            "n_case": int((y_bin == 1).sum()),
            "n_ctrl": int((y_bin == 0).sum()),
            "core4_cov": len(c4_present),
            "core4_g_unadj": None,
            "core4_se": None,
            "core4_ci_lo": None,
            "core4_ci_hi": None,
            "core4_p_unadj": None,
            "core4_beta_nlr_adj": None,
            "core4_p_nlr_adj": None,
            "mc_transl_cov": 0,
            "mc_transl_g_unadj": None,
            "mc_transl_se": None,
            "mc_transl_p_unadj": None,
            "mc_transl_beta_nlr_adj": None,
            "mc_transl_p_nlr_adj": None,
            "max_loo_gene_delta_g": None,
            "note": f"bot_MISS[INSUFFICIENT_GENE_COVERAGE]; Inflammatory_g={infl_res['g']:.3f} (p={infl_res['p']:.3g}, cov={len(infl_cov)})" if infl_res["g"] is not None else "bot_MISS[INSUFFICIENT_GENE_COVERAGE]",
        })

    df_res = pd.DataFrame(rows)
    df_res["core4_q_unadj"] = common.bh_fdr(df_res["core4_p_unadj"].tolist())

    # Compartment-quarantined random-effects meta-analyses (NEVER pool PBMC + Whole Blood!)
    meta_wb = common.dersimonian_laird(
        df_res.loc[(df_res["compartment"] == "WHOLE_BLOOD") & df_res["core4_g_unadj"].notna(), "core4_g_unadj"].tolist(),
        df_res.loc[(df_res["compartment"] == "WHOLE_BLOOD") & df_res["core4_se"].notna(), "core4_se"].tolist(),
    )
    meta_pbmc = common.dersimonian_laird(
        df_res.loc[(df_res["compartment"] == "PBMC") & df_res["core4_g_unadj"].notna(), "core4_g_unadj"].tolist(),
        df_res.loc[(df_res["compartment"] == "PBMC") & df_res["core4_se"].notna(), "core4_se"].tolist(),
    )
    meta_wb_mc = common.dersimonian_laird(
        df_res.loc[(df_res["compartment"] == "WHOLE_BLOOD") & df_res["mc_transl_g_unadj"].notna(), "mc_transl_g_unadj"].tolist(),
        df_res.loc[(df_res["compartment"] == "WHOLE_BLOOD") & df_res["mc_transl_se"].notna(), "mc_transl_se"].tolist(),
    )

    p_csv = out_dir / "104BvD_MITO_TRANSL_REPLICATION.csv"
    p_loo = out_dir / "104BvD_LOO_GENE_SENSITIVITY.csv"
    p_json = out_dir / "104BvD_SUMMARY.json"
    df_res.to_csv(p_csv, index=False)
    pd.DataFrame(loo_rows).to_csv(p_loo, index=False)

    summary = {
        "study_id": "104BvD",
        "mitocarta_translation_gene_count": len(mc_transl),
        "meta_whole_blood_core4": meta_wb,
        "meta_pbmc_core4": meta_pbmc,
        "meta_whole_blood_mitocarta_transl": meta_wb_mc,
        "compartment_quarantine_enforced": True,
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvD", out_dir, inputs=["GSE19738", "GSE98793", "GSE76826", "GSE38206", "GSE39653", "GSE275334", "MitoCarta3.0"], outputs=[p_csv, p_loo, p_json])
    return summary


def run_104bve(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvE — Paired human perturbations: GSE19738 (LPS blood), GSE46743 (oral Dex blood), GSE157988 (NMN skeletal muscle)."""
    out_dir = config.RESULTS_DIR / "104BvE"
    out_dir.mkdir(parents=True, exist_ok=True)

    modules = {
        "Core4_MitoTransl": config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"],
        "OXPHOS": config.NONOVERLAPPING_MITO_MODULES["OXPHOS"],
        "Inflammatory": config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"],
        "GlucocorticoidStress": config.FROZEN_GENE_SETS["FRS_GlucocorticoidStress_v1"],
        "NAD_Biosynthesis": config.NONOVERLAPPING_MITO_MODULES["NAD_Biosynthesis"],
        "CytosolicRibosome_NegCtrl": config.NONOVERLAPPING_MITO_MODULES["CytosolicRibosome_NegCtrl"],
    }

    paired_rows: List[Dict[str, Any]] = []
    eq_rows: List[Dict[str, Any]] = []

    # 1. GSE19738 paired ex vivo LPS vs basal
    expr19, meta19, _ = geo_loader.load_geo_gene_matrix("GSE19738")
    donors_basal, donors_lps = {}, {}
    for gsm, row in meta19.iterrows():
        t = str(row["title"])
        m = re.search(r"((?:CON|MDD)\d+)", t)
        if not m:
            continue
        did = m.group(1)
        if "basal" in t.lower():
            donors_basal[did] = gsm
        elif "lps" in t.lower():
            donors_lps[did] = gsm
    common_d19 = sorted(set(donors_basal).intersection(donors_lps))
    pre_cols19 = [donors_basal[d] for d in common_d19]
    post_cols19 = [donors_lps[d] for d in common_d19]

    for mname, mgenes in modules.items():
        s, cov = common.module_score_z(expr19, mgenes)
        res = common.paired_effect_tost(s.loc[post_cols19].to_numpy(), s.loc[pre_cols19].to_numpy(), eq_margin_dz=0.35)
        paired_rows.append({"cohort": "GSE19738", "perturbation": "ExVivo_LPS_6h", "compartment": "WHOLE_BLOOD", "module": mname, "gene_cov": len(cov), **res})
        eq_rows.append({"cohort": "GSE19738", "perturbation": "ExVivo_LPS_6h", "compartment": "WHOLE_BLOOD", "module": mname, "n_pairs": res["n_pairs"], "dz": res["dz"], "eq_margin_dz": 0.35, "p_tost": res["p_tost"], "equivalent": res["equivalent"]})

    # 2. GSE46743 paired oral dexamethasone (160 males: baseline vs stimulated)
    expr46, meta46, _ = geo_loader.load_geo_gene_matrix("GSE46743")
    d46_pre, d46_post = {}, {}
    for gsm, row in meta46.iterrows():
        t = str(row["title"]).lower()
        m = re.search(r"subject\s+(\d+)", t)
        if not m:
            continue
        sid = m.group(1)
        if "baseline" in t:
            d46_pre[sid] = gsm
        elif "stimulated" in t:
            d46_post[sid] = gsm
    common_d46 = sorted(set(d46_pre).intersection(d46_post))
    pre_cols46 = [d46_pre[d] for d in common_d46]
    post_cols46 = [d46_post[d] for d in common_d46]

    for mname, mgenes in modules.items():
        s, cov = common.module_score_z(expr46, mgenes)
        res = common.paired_effect_tost(s.loc[post_cols46].to_numpy(), s.loc[pre_cols46].to_numpy(), eq_margin_dz=0.35)
        paired_rows.append({"cohort": "GSE46743", "perturbation": "Oral_Dexamethasone_Male", "compartment": "WHOLE_BLOOD", "module": mname, "gene_cov": len(cov), **res})
        eq_rows.append({"cohort": "GSE46743", "perturbation": "Oral_Dexamethasone_Male", "compartment": "WHOLE_BLOOD", "module": mname, "n_pairs": res["n_pairs"], "dz": res["dz"], "eq_margin_dz": 0.35, "p_tost": res["p_tost"], "equivalent": res["equivalent"]})

    # 3. GSE157988 skeletal muscle NMN RCT (strictly tissue-quarantined; separate Basal vs Insulin & NMN vs Placebo)
    expr157, _ = geo_loader.load_gse157988_nmn_xlsx()
    _, meta157, _ = geo_loader.parse_geo_series_matrix(config.CACHE_DIR / "GSE157988_series_matrix.txt.gz")
    # Map sample title -> (agent, timepoint, condition, donor_id)
    pairs_nmn_basal_pre, pairs_nmn_basal_post = {}, {}
    pairs_plc_basal_pre, pairs_plc_basal_post = {}, {}
    for _, row in meta157.iterrows():
        title = str(row["title"]).strip()
        if title not in expr157.columns:
            continue
        txt = str(row["combined_text"]).lower()
        m = re.match(r"NMN_(\d+)([AC])_", title)
        if not m:
            continue
        did = m.group(1)
        is_basal = "group: basal" in txt
        if not is_basal:
            continue
        is_nmn = "agent: nmn" in txt
        is_pre = "time point: before" in txt
        is_post = "time point: after" in txt
        if is_nmn and is_pre:
            pairs_nmn_basal_pre[did] = title
        elif is_nmn and is_post:
            pairs_nmn_basal_post[did] = title
        elif (not is_nmn) and is_pre:
            pairs_plc_basal_pre[did] = title
        elif (not is_nmn) and is_post:
            pairs_plc_basal_post[did] = title

    d_nmn = sorted(set(pairs_nmn_basal_pre).intersection(pairs_nmn_basal_post))
    d_plc = sorted(set(pairs_plc_basal_pre).intersection(pairs_plc_basal_post))
    for arm_name, dlist, pmap_pre, pmap_post in [
        ("NMN_Muscle_Basal_PrePost", d_nmn, pairs_nmn_basal_pre, pairs_nmn_basal_post),
        ("Placebo_Muscle_Basal_PrePost", d_plc, pairs_plc_basal_pre, pairs_plc_basal_post),
    ]:
        pre_c = [pmap_pre[d] for d in dlist]
        post_c = [pmap_post[d] for d in dlist]
        for mname, mgenes in modules.items():
            s, cov = common.module_score_z(expr157, mgenes)
            res = common.paired_effect_tost(s.loc[post_c].to_numpy(), s.loc[pre_c].to_numpy(), eq_margin_dz=0.50)
            paired_rows.append({"cohort": "GSE157988", "perturbation": arm_name, "compartment": "SKELETAL_MUSCLE", "module": mname, "gene_cov": len(cov), **res})
            eq_rows.append({"cohort": "GSE157988", "perturbation": arm_name, "compartment": "SKELETAL_MUSCLE", "module": mname, "n_pairs": res["n_pairs"], "dz": res["dz"], "eq_margin_dz": 0.50, "p_tost": res["p_tost"], "equivalent": res["equivalent"]})

    df_p = pd.DataFrame(paired_rows)
    df_p["q_paired"] = common.bh_fdr(df_p["p_paired"].tolist())

    # Cross-perturbation direction concordance (no raw pooling!)
    piv = df_p.pivot_table(index="module", columns="perturbation", values="dz")
    conc_rows = []
    for mod in piv.index:
        conc_rows.append({
            "module": mod,
            "dz_LPS_blood": float(piv.loc[mod, "ExVivo_LPS_6h"]) if "ExVivo_LPS_6h" in piv.columns else None,
            "dz_Dex_blood": float(piv.loc[mod, "Oral_Dexamethasone_Male"]) if "Oral_Dexamethasone_Male" in piv.columns else None,
            "dz_NMN_muscle": float(piv.loc[mod, "NMN_Muscle_Basal_PrePost"]) if "NMN_Muscle_Basal_PrePost" in piv.columns else None,
            "dz_Placebo_muscle": float(piv.loc[mod, "Placebo_Muscle_Basal_PrePost"]) if "Placebo_Muscle_Basal_PrePost" in piv.columns else None,
        })

    p_paired = out_dir / "104BvE_PAIRED_EFFECTS.csv"
    p_conc = out_dir / "104BvE_RESPONSE_CONCORDANCE.csv"
    p_eq = out_dir / "104BvE_EQUIVALENCE_TESTS.csv"
    p_tb = out_dir / "104BvE_TISSUE_BOUNDARIES.json"

    df_p.to_csv(p_paired, index=False)
    pd.DataFrame(conc_rows).to_csv(p_conc, index=False)
    pd.DataFrame(eq_rows).to_csv(p_eq, index=False)
    tb = {
        "study_id": "104BvE",
        "tissue_quarantine": {
            "GSE19738": {"compartment": "WHOLE_BLOOD", "n_pairs": len(common_d19), "design": "Paired ex vivo LPS 6h"},
            "GSE46743": {"compartment": "WHOLE_BLOOD", "n_pairs": len(common_d46), "design": "In vivo oral dexamethasone in 160 male subjects"},
            "GSE157988": {"compartment": "SKELETAL_MUSCLE", "n_pairs_nmn": len(d_nmn), "n_pairs_placebo": len(d_plc), "design": "Skeletal muscle RNA-seq NMN RCT (Basal condition isolated; never pooled with blood)"},
        },
        "cross_tissue_pooling_prohibited": True,
    }
    common.write_strict_json(p_tb, tb)
    common.emit_witness("104BvE", out_dir, inputs=["GSE19738", "GSE46743", "GSE157988"], outputs=[p_paired, p_conc, p_eq, p_tb])
    return tb


def run_104bvf(ledger: common.BotMissLedger) -> Dict[str, Any]:
    """104BvF — Frozen peripheral Fatigue Resilience Score (FRS 1.0 = M_MitoTransl - M_Inflam - M_GC) zero-refit external validation."""
    out_dir = config.RESULTS_DIR / "104BvF"
    out_dir.mkdir(parents=True, exist_ok=True)

    core4 = config.FROZEN_GENE_SETS["Maca_Tier3_Mito_Transl_Core_v1"]
    infl = config.FROZEN_GENE_SETS["FRS_Inflammatory_v1"]
    gc = config.FROZEN_GENE_SETS["FRS_GlucocorticoidStress_v1"]

    rows: List[Dict[str, Any]] = []
    rng = np.random.default_rng(10406)

    for acc in ["GSE39653", "GSE38206", "GSE98793", "GSE76826", "GSE19738"]:
        expr, case_m, ctrl_m, comp, pheno = _extract_cohort_case_ctrl(acc)
        sub_mask = case_m | ctrl_m
        esub = expr.loc[:, sub_mask]
        y_true = case_m[sub_mask].astype(int)
        ctrl_sub = ctrl_m[sub_mask]

        m_mito, cov_m = common.module_score_z(esub, core4, ref_mask=ctrl_sub)
        m_infl, cov_i = common.module_score_z(esub, infl, ref_mask=ctrl_sub)
        m_gc, cov_g = common.module_score_z(esub, gc, ref_mask=ctrl_sub)

        # Frozen FRS 1.0: higher FRS = higher resilience (so lower FRS predicts case -> score = -FRS for case discrimination)
        frs = m_mito - m_infl - m_gc
        auc_res = common.bootstrap_auroc(y_true, (-frs).to_numpy(dtype=float), n_boot=1000, seed=104)
        g_res = common.hedges_g_welch(frs[y_true == 1].to_numpy(), frs[y_true == 0].to_numpy())

        # Matched random gene-set control (200 draws of same sizes: 4, 10, 8)
        all_genes = esub.index.to_numpy()
        rand_aucs = []
        from sklearn.metrics import roc_auc_score
        for _ in range(200):
            r_pick = rng.choice(all_genes, size=len(cov_m) + len(cov_i) + len(cov_g), replace=False)
            rm, _ = common.module_score_z(esub, r_pick[:len(cov_m)], ref_mask=ctrl_sub)
            ri, _ = common.module_score_z(esub, r_pick[len(cov_m):len(cov_m)+len(cov_i)], ref_mask=ctrl_sub)
            rg, _ = common.module_score_z(esub, r_pick[len(cov_m)+len(cov_i):], ref_mask=ctrl_sub)
            r_frs = -(rm - ri - rg).to_numpy(dtype=float)
            ok = np.isfinite(r_frs)
            if ok.sum() >= 6:
                rand_aucs.append(float(roc_auc_score(y_true[ok], r_frs[ok])))
        emp_p = float((np.sum(np.array(rand_aucs) >= (auc_res["auroc"] or 0.5)) + 1) / (len(rand_aucs) + 1)) if rand_aucs else None

        # Explicit phenotype limitation note
        ledger.record(
            "104BvF", f"{acc}:FatigueScale", "bot_MISS[FATIGUE_PHENOTYPE_UNAVAILABLE]", comp,
            f"{acc} tests secondary MDD diagnosis classification, not direct continuous fatigue scale",
        )
        rows.append({
            "cohort": acc,
            "compartment": comp,
            "endpoint": pheno,
            "endpoint_type": "SECONDARY_MDD_CLASSIFICATION",
            "n_case": int((y_true == 1).sum()),
            "n_ctrl": int((y_true == 0).sum()),
            "frs_g_case_vs_ctrl": g_res["g"],
            "frs_p": g_res["p"],
            "auroc": auc_res["auroc"],
            "auroc_ci_lo": auc_res["ci_lo"],
            "auroc_ci_hi": auc_res["ci_hi"],
            "pr_auc": auc_res["pr_auc"],
            "rand_null_mean_auroc": float(np.mean(rand_aucs)) if rand_aucs else None,
            "rand_null_emp_p": emp_p,
        })

    df_out = pd.DataFrame(rows)
    p_csv = out_dir / "104BvF_FRS1_EXTERNAL_VALIDATION.csv"
    p_json = out_dir / "104BvF_SUMMARY.json"
    df_out.to_csv(p_csv, index=False)

    summary = {
        "study_id": "104BvF",
        "formula": "FRS_1.0 = M_MitoTranslation - M_Inflammatory - M_GlucocorticoidStress (zero refit)",
        "mean_auroc_pbmc": float(df_out.loc[df_out["compartment"] == "PBMC", "auroc"].mean()),
        "mean_auroc_whole_blood": float(df_out.loc[df_out["compartment"] == "WHOLE_BLOOD", "auroc"].mean()),
        "cohorts_evaluated": len(rows),
        "critical_caveat": "Discriminating MDD cases from controls does not establish a fatigue biomarker without continuous fatigue scales.",
    }
    common.write_strict_json(p_json, summary)
    common.emit_witness("104BvF", out_dir, inputs=["GSE39653", "GSE38206", "GSE98793", "GSE76826", "GSE19738"], outputs=[p_csv, p_json])
    return summary
