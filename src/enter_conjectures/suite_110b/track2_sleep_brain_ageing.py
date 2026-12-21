"""
Programme EC-2026 — Suite 110B Track II:
  - 110BvD: Sleep Deprivation, Circadian Disruption & Molecular Maintenance Failure (GSE56931 + GSE98566)
  - 110BvE: DNA Repair & Replication-Independent Human Brain Ageing (GSE11882 + GSE53890 + GSE1572)
  - 110BvF: Polyamine–Hypusination–Autophagy Coupling in Brain Ageing (GSE11882 + GSE53890 + GSE104704)
"""
from __future__ import annotations

import gzip
import math
import re
from typing import Any, Dict, List, Tuple

import numpy as np
import pandas as pd
from scipy import stats

from .core_110b import (
    GEO_DIR,
    MODULES_B16,
    STUDY_JSON_DIR,
    TABLES_DIR,
    benjamini_hochberg,
    collapse_probes_to_genes,
    compute_evidence_score,
    compute_module_scores,
    hedges_g,
    make_bot_miss,
    ols_with_covs,
    parse_geo_series_matrix,
    score_to_grade,
    write_strict_json,
)

# ---------------------------------------------------------------------------
# 110BvD — Sleep Deprivation, Circadian Disruption & Molecular Maintenance
# ---------------------------------------------------------------------------
SLEEP_MODULES_9 = {
    "DNA_Repair": MODULES_B16["B01"]["genes"] + MODULES_B16["B02"]["genes"],
    "Mito_RNA_Maintenance": MODULES_B16["B04"]["genes"],
    "OXPHOS": MODULES_B16["B05"]["genes"],
    "NAD_Transcription": MODULES_B16["B06"]["genes"],
    "CCT_TRiC": MODULES_B16["B10"]["genes"],
    "Autophagy": MODULES_B16["B09"]["genes"],
    "Oxidative_Stress": MODULES_B16["B16"]["genes"],
    "Circadian_Clock": MODULES_B16["B15"]["genes"],
    "Leukocyte_Composition": ["CSF3R", "FCGR3B", "S100A8", "S100A9", "CD3D", "CD3E", "CD19", "MS4A1", "CD14", "NCAM1"],
}


def _fit_sleep_harmonic_fe(df: pd.DataFrame, mod_col: str, adjust_leuk: bool = False) -> Dict[str, Any]:
    """
    Subject fixed-effects (within-subject demeaned) model:
      Y_it = b1*D_it + b2*R_it + b3*sin(2pi*t/24) + b4*cos(2pi*t/24) [+ b5*Leuk_it] + u_i + e_it
    Equivalent to exact within-subject repeated-measures estimation with cluster-robust SE by subject.
    """
    cols = ["subject", "D", "R", "sin24", "cos24", mod_col]
    if adjust_leuk and mod_col != "Leukocyte_Composition":
        cols.append("Leukocyte_Composition")
    sub = df[cols].dropna().copy()
    n_subj = sub["subject"].nunique()
    if len(sub) < 20 or n_subj < 4:
        return {"beta_D": None, "p_D": None, "beta_R": None, "p_R": None, "circ_p": None, "n_obs": len(sub), "n_subj": n_subj}

    # Within-subject demeaning (eliminates u_i exactly)
    feat_cols = ["D", "R", "sin24", "cos24"] + (["Leukocyte_Composition"] if (adjust_leuk and mod_col != "Leukocyte_Composition") else [])
    dm = sub.copy()
    for c in [mod_col] + feat_cols:
        dm[c] = sub[c] - sub.groupby("subject")[c].transform("mean")

    # Drop zero-variance predictors (e.g., if R is all 0)
    active = [c for c in feat_cols if dm[c].std() > 1e-10]
    X = dm[active].values.astype(np.float64)
    y = dm[mod_col].values.astype(np.float64)
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ coef

    # Cluster-robust (Liang-Zeger / sandwich) covariance by subject
    XtX_inv = np.linalg.pinv(X.T @ X)
    meat = np.zeros((X.shape[1], X.shape[1]), dtype=np.float64)
    for _, grp in dm.groupby("subject"):
        idx = grp.index
        pos = dm.index.get_indexer(idx)
        Xg = X[pos]
        eg = resid[pos]
        u = Xg.T @ eg
        meat += np.outer(u, u)
    # Finite-sample cluster correction
    n_obs = len(dm)
    k = X.shape[1]
    scale = (n_subj / max(n_subj - 1, 1)) * ((n_obs - 1) / max(n_obs - k - n_subj, 1))
    vcov = scale * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.maximum(np.diag(vcov), 1e-18))
    df_t = max(n_subj - 1, 2)

    out = {"n_obs": int(n_obs), "n_subj": int(n_subj)}
    for name in ["D", "R", "sin24", "cos24"]:
        if name in active:
            j = active.index(name)
            b, s = float(coef[j]), float(se[j])
            tv = b / s if s > 1e-12 else 0.0
            pv = float(2.0 * stats.t.sf(abs(tv), df_t))
            out[f"beta_{name}"] = b
            out[f"se_{name}"] = s
            out[f"p_{name}"] = pv
        else:
            out[f"beta_{name}"] = None; out[f"se_{name}"] = None; out[f"p_{name}"] = None

    # Joint circadian F/Wald test on (sin24, cos24)
    if "sin24" in active and "cos24" in active:
        i1, i2 = active.index("sin24"), active.index("cos24")
        bc = coef[[i1, i2]]
        vc = vcov[np.ix_([i1, i2], [i1, i2])]
        w = float(bc.T @ np.linalg.pinv(vc) @ bc)
        out["circadian_wald_p"] = float(stats.chi2.sf(max(w, 0.0), 2))
    else:
        out["circadian_wald_p"] = None
    return out


def run_110BvD() -> Dict[str, Any]:
    print("[110BvD] Running Sleep Deprivation & Molecular Maintenance Failure (GSE56931 + GSE98566)...")
    # 1. GSE56931: 249 samples, 14 subjects, baseline / sleep deprivation / recovery, hour of day
    meta56, expr56_raw, gpl56 = parse_geo_series_matrix(GEO_DIR / "GSE56931/GSE56931_series_matrix.txt.gz", load_expr=True)
    expr56 = collapse_probes_to_genes(expr56_raw, gpl56, auto_log2=True)
    scores56, cov56 = compute_module_scores(expr56, SLEEP_MODULES_9)

    # Parse subject, phase (baseline / sleep deprivation / recovery), hour, responder
    df56 = scores56.copy()
    df56["title"] = meta56["title"].reindex(df56.index).fillna("")
    df56["subject"] = meta56.get("patient", df56["title"].str.extract(r"patient\s+(\w+)", flags=re.I)[0]).reindex(df56.index)
    df56["responder"] = meta56.get("responder", df56["title"].str.extract(r"(high|low)\s+responder", flags=re.I)[0]).reindex(df56.index)
    # Extract hour from title ("hour 4", "hour12", etc.)
    hrs = df56["title"].str.extract(r"hour\s*(\d+)", flags=re.I)[0].astype(float)
    df56["hour"] = hrs.fillna(12.0)
    df56["sin24"] = np.sin(2.0 * np.pi * df56["hour"] / 24.0)
    df56["cos24"] = np.cos(2.0 * np.pi * df56["hour"] / 24.0)
    tlow = df56["title"].str.lower()
    bg56 = meta56.get("biological group", pd.Series("", index=meta56.index)).reindex(df56.index).astype(str).str.lower()
    df56["D"] = (tlow.str.contains("sleepdep|deprivation") | bg56.str.contains("deprivation")).astype(float)
    df56["R"] = tlow.str.contains("recovery").astype(float)

    rows56 = []
    for mod in SLEEP_MODULES_9:
        unadj = _fit_sleep_harmonic_fe(df56, mod, adjust_leuk=False)
        adj = _fit_sleep_harmonic_fe(df56, mod, adjust_leuk=True)
        # Responder interaction check (high vs low responder during D)
        high_d = df56[(df56["D"] == 1) & (df56["responder"].astype(str).str.lower() == "high")].groupby("subject")[mod].mean()
        low_d = df56[(df56["D"] == 1) & (df56["responder"].astype(str).str.lower() == "low")].groupby("subject")[mod].mean()
        g_resp, p_resp, _, _ = hedges_g(high_d.values, low_d.values)
        rows56.append({
            "cohort": "GSE56931", "module": mod, "n_genes": cov56[mod],
            "n_obs": unadj["n_obs"], "n_subjects": unadj["n_subj"],
            "beta_deprivation": unadj["beta_D"], "p_deprivation": unadj["p_D"],
            "beta_recovery": unadj["beta_R"], "p_recovery": unadj["p_R"],
            "circadian_p": unadj["circadian_wald_p"],
            "beta_deprivation_leuk_adj": adj["beta_D"], "p_deprivation_leuk_adj": adj["p_D"],
            "high_vs_low_responder_g": g_resp, "responder_p": p_resp,
        })

    # 2. GSE98566: 163 samples, 11 sleep-deprived + 6 controls, baseline / sleep deprivation / recovery
    meta98, expr98_raw, gpl98 = parse_geo_series_matrix(GEO_DIR / "GSE98566/GSE98566_series_matrix.txt.gz", load_expr=True)
    expr98 = collapse_probes_to_genes(expr98_raw, gpl98, auto_log2=True)
    scores98, cov98 = compute_module_scores(expr98, SLEEP_MODULES_9)

    df98 = scores98.copy()
    df98["title"] = meta98["title"].reindex(df98.index).fillna("")
    df98["subject"] = meta98.get("subject id", df98["title"].str.extract(r"subject\s+(\w+)", flags=re.I)[0]).reindex(df98.index)
    grp98 = meta98.get("subject group", pd.Series("", index=meta98.index)).reindex(df98.index).astype(str).str.lower()
    phase98 = meta98.get("study phase", pd.Series("", index=meta98.index)).reindex(df98.index).astype(str).str.lower()
    # Collection index -> approximate 2h/4h sampling cadence (hour = (coll_num * 4) % 24)
    coll = df98["title"].str.extract(r"collection\s*(\d+)", flags=re.I)[0].astype(float).fillna(1.0)
    df98["hour"] = (coll * 4.0) % 24.0
    df98["sin24"] = np.sin(2.0 * np.pi * df98["hour"] / 24.0)
    df98["cos24"] = np.cos(2.0 * np.pi * df98["hour"] / 24.0)
    is_tsd = grp98.str.contains("sleep|dep|tsd|experimental")
    df98["D"] = (is_tsd & phase98.str.contains("experimental|dep|tsd|awake|wake")).astype(float)
    df98["R"] = (is_tsd & phase98.str.contains("recov")).astype(float)

    rows98 = []
    for mod in SLEEP_MODULES_9:
        unadj = _fit_sleep_harmonic_fe(df98, mod, adjust_leuk=False)
        adj = _fit_sleep_harmonic_fe(df98, mod, adjust_leuk=True)
        rows98.append({
            "cohort": "GSE98566", "module": mod, "n_genes": cov98[mod],
            "n_obs": unadj["n_obs"], "n_subjects": unadj["n_subj"],
            "beta_deprivation": unadj["beta_D"], "p_deprivation": unadj["p_D"],
            "beta_recovery": unadj["beta_R"], "p_recovery": unadj["p_R"],
            "circadian_p": unadj["circadian_wald_p"],
            "beta_deprivation_leuk_adj": adj["beta_D"], "p_deprivation_leuk_adj": adj["p_D"],
            "high_vs_low_responder_g": None, "responder_p": None,
        })

    all_df = pd.DataFrame(rows56 + rows98)
    for coh in ["GSE56931", "GSE98566"]:
        mask = all_df["cohort"] == coh
        all_df.loc[mask, "fdr_deprivation"] = benjamini_hochberg(all_df.loc[mask, "p_deprivation"].tolist())
        all_df.loc[mask, "fdr_deprivation_leuk_adj"] = benjamini_hochberg(all_df.loc[mask, "p_deprivation_leuk_adj"].tolist())
    all_df.to_csv(TABLES_DIR / "110BvD_sleep_maintenance_atlas.csv", index=False)

    # Cross-cohort concordance of deprivation beta (excluding Leukocyte_Composition)
    m56 = all_df[(all_df["cohort"] == "GSE56931") & (all_df["module"] != "Leukocyte_Composition")].set_index("module")
    m98 = all_df[(all_df["cohort"] == "GSE98566") & (all_df["module"] != "Leukocyte_Composition")].set_index("module")
    common = m56.index.intersection(m98.index)
    b56 = m56.loc[common, "beta_deprivation"].astype(float)
    b98 = m98.loc[common, "beta_deprivation"].astype(float)
    valid = b56.notna() & b98.notna()
    concordant = int(((b56[valid] * b98[valid]) > 0).sum())
    n_fdr56 = int((m56["fdr_deprivation"] < 0.05).sum())
    n_fdr98 = int((m98["fdr_deprivation"] < 0.05).sum())

    bot_misses = [make_bot_miss(
        "110BvD", "bot_MISS[DIRECT_FUNCTION_NOT_MEASURED]",
        "Peripheral blood transcriptomes during sleep deprivation cannot establish corresponding changes in human brain parenchyma or neuronal-current MRI phase effects.",
        "Human brain CSF proteomics / paired sleep-deprivation neuroimaging",
        "Brain parenchymal maintenance disruption during sleep loss",
    )]

    D, R, Q, C, S = 3, 3, 3, 4, 3
    sc = compute_evidence_score(D, R, Q, C, S)
    res = {
        "study_id": "110BvD",
        "title": "Sleep Deprivation, Circadian Disruption and Molecular Maintenance Failure",
        "track": "Track II",
        "status": "LIVE_PASS",
        "gse56931_n_obs": int(len(df56)),
        "gse56931_n_subjects": int(df56["subject"].nunique()),
        "gse56931_n_fdr05_modules": n_fdr56,
        "gse98566_n_obs": int(len(df98)),
        "gse98566_n_subjects": int(df98["subject"].nunique()),
        "gse98566_n_fdr05_modules": n_fdr98,
        "cross_cohort_directional_concordance": f"{concordant}/{int(valid.sum())}",
        "bot_misses": bot_misses,
        "evidence": {
            "D": D, "R": R, "Q": Q, "C": C, "S": S,
            "score": sc,
            "grade": score_to_grade(sc, cap="B"),
            "cap_rationale": "Strong repeated-measures circadian & leukocyte-adjusted peripheral blood replication across two independent cohorts; capped at B for brain-generalization boundary.",
            "verdict": "REPLICATED_BLOOD_MAINTENANCE_SHIFT" if concordant >= 5 else "PARTIAL_OR_COHORT_SPECIFIC",
        },
    }
    write_strict_json(STUDY_JSON_DIR / "110BvD.json", res)
    print(f"  [110BvD] GSE56931 FDR<0.05={n_fdr56}/8 | GSE98566 FDR<0.05={n_fdr98}/8 | concordant={concordant}/{int(valid.sum())}")
    return res


# ---------------------------------------------------------------------------
# 110BvE — DNA Repair & Replication-Independent Human Brain Ageing
# ---------------------------------------------------------------------------
DNA_REPAIR_MODULES = {
    "BER": ["OGG1", "APEX1", "POLB", "XRCC1", "UNG", "MUTYH", "LIG3", "FEN1"],
    "NER": ["XPA", "XPC", "ERCC1", "ERCC2", "ERCC3", "ERCC4", "ERCC5", "DDB2"],
    "DSB": ["XRCC5", "XRCC6", "PRKDC", "LIG4", "NHEJ1", "MRE11", "RAD50", "NBN"],
    "HR": ["BRCA1", "BRCA2", "RAD51", "PALB2", "BARD1", "RAD51C", "XRCC2", "XRCC3"],
    "Damage_Signalling": ["ATM", "ATR", "CHEK1", "CHEK2", "TP53BP1", "MDC1", "H2AX"],
    "Replication": ["MCM2", "MCM3", "MCM4", "MCM5", "MCM6", "MCM7", "PCNA"],
    "RecQ": ["WRN", "BLM", "RECQL", "RECQL4", "RECQL5"],
    "Proliferation_Cov": ["MKI67", "TOP2A", "CDK1", "CCNB1", "BUB1", "PCNA", "MCM2", "MCM6"],
    "Neuron_Cov": ["RBFOX3", "SNAP25", "SYT1", "SYN1", "SLC17A7"],
    "Glia_Cov": ["GFAP", "AQP4", "AIF1", "C1QA", "MBP", "PLP1"],
}


def _load_brain_ageing_cohorts():
    """Load GSE11882, GSE53890, GSE1572 cleanly with donor_id, age, sex, region, gene-collapsed expression."""
    # GSE11882: 173 samples, 4 brain regions, ages 20-99
    m11, e11_raw, gpl11 = parse_geo_series_matrix(GEO_DIR / "GSE11882/GSE11882_series_matrix.txt.gz", load_expr=True)
    e11 = collapse_probes_to_genes(e11_raw, gpl11, auto_log2=True)
    m11["age"] = m11.get("age (yrs)", m11["title"].str.extract(r"(\d+)yrs")[0]).astype(str).str.extract(r"(\d+)")[0].astype(float)
    m11["sex_m"] = m11.get("gender", m11["title"]).astype(str).str.lower().str.contains(r"\bmale\b|^male$").astype(float)
    m11["region"] = m11.get("brain region", m11["title"].str.split("_").str[0]).astype(str).str.strip()
    m11["donor"] = m11["title"].str.extract(r"(indiv\d+)", flags=re.I)[0].fillna(m11.index.to_series())

    # GSE53890: 41 frontal cortex samples, ages 24-106
    m53, e53_raw, gpl53 = parse_geo_series_matrix(GEO_DIR / "GSE53890/GSE53890_series_matrix.txt.gz", load_expr=True)
    e53 = collapse_probes_to_genes(e53_raw, gpl53, auto_log2=True)
    m53["age"] = m53.get("age", m53["title"]).astype(str).str.extract(r"(\d+)")[0].astype(float)
    m53["sex_m"] = m53.get("sex", m53["title"]).astype(str).str.lower().str.contains(r"\bmale\b|^male$").astype(float)
    m53["region"] = "FrontalCortex"
    m53["donor"] = m53.index.to_series()

    # GSE1572: 30 frontal cortex samples, ages 26-106
    m15, e15_raw, gpl15 = parse_geo_series_matrix(GEO_DIR / "GSE1572/GSE1572_series_matrix.txt.gz", load_expr=True)
    e15 = collapse_probes_to_genes(e15_raw, gpl15, auto_log2=True)
    m15["age"] = m15["title"].astype(str).str.extract(r"(\d+)")[0].astype(float)
    m15["sex_m"] = m15["title"].astype(str).str.lower().str.contains(r"\bmale\b").astype(float)
    m15["region"] = "FrontalCortex"
    m15["donor"] = m15.index.to_series()

    return (m11, e11), (m53, e53), (m15, e15)


def run_110BvE() -> Dict[str, Any]:
    print("[110BvE] Running DNA Repair & Replication-Independent Brain Ageing (GSE11882 + GSE53890 + GSE1572)...")
    (m11, e11), (m53, e53), (m15, e15) = _load_brain_ageing_cohorts()

    all_rows = []
    region_rows = []
    target_mods = ["BER", "NER", "DSB", "HR", "Damage_Signalling", "Replication", "RecQ"]

    for cohort_name, meta, expr, is_multi_reg in [
        ("GSE11882", m11, e11, True),
        ("GSE53890", m53, e53, False),
        ("GSE1572", m15, e15, False),
    ]:
        scores, cov = compute_module_scores(expr, DNA_REPAIR_MODULES)
        df = scores.join(meta[["age", "sex_m", "region", "donor"]]).dropna(subset=["age"]).copy()
        df["age_dec"] = df["age"] / 10.0  # per decade effect size

        # For multi-region GSE11882: collapse to donor-level mean for strict donor-unit Models 1-4
        # AND also compute region-stratified (Hippocampus vs SuperiorFrontalGyrus)
        if is_multi_reg:
            reg_dummies = pd.get_dummies(df["region"], prefix="reg", drop_first=True, dtype=float)
            # Donor-collapsed dataframe for conservative donor-unit inference (N=55 donors)
            df_donor = df.groupby("donor", as_index=False)[list(DNA_REPAIR_MODULES.keys()) + ["age", "age_dec", "sex_m"]].mean()
            # Region-stratified BER
            for reg_name, rsub in df.groupby("region"):
                if len(rsub) >= 15:
                    r_m1 = ols_with_covs(rsub["BER"].values, rsub[["age_dec"]], "age_dec")
                    r_m4 = ols_with_covs(rsub["BER"].values, rsub[["age_dec", "sex_m", "Proliferation_Cov", "Neuron_Cov", "Glia_Cov"]], "age_dec")
                    region_rows.append({
                        "cohort": cohort_name, "region": reg_name, "n_donors": int(rsub["donor"].nunique()),
                        "ber_m1_beta_per_dec": r_m1["beta"], "ber_m1_p": r_m1["p"],
                        "ber_m4_beta_per_dec": r_m4["beta"], "ber_m4_p": r_m4["p"],
                    })
        else:
            df_donor = df

        for mod in target_mods:
            # Model 1: Module ~ Age
            m1 = ols_with_covs(df_donor[mod].values, df_donor[["age_dec"]], "age_dec")
            # Model 2: Module ~ Age + Sex (+ Region if multi-region on full df)
            m2 = ols_with_covs(df_donor[mod].values, df_donor[["age_dec", "sex_m"]], "age_dec")
            # Model 3: + Proliferation
            m3 = ols_with_covs(df_donor[mod].values, df_donor[["age_dec", "sex_m", "Proliferation_Cov"]], "age_dec")
            # Model 4: + Proliferation + CellComposition (Neuron + Glia)
            m4 = ols_with_covs(df_donor[mod].values, df_donor[["age_dec", "sex_m", "Proliferation_Cov", "Neuron_Cov", "Glia_Cov"]], "age_dec")
            all_rows.append({
                "cohort": cohort_name, "module": mod, "n_donors": int(df_donor["donor"].nunique()) if "donor" in df_donor else len(df_donor),
                "n_genes": cov[mod],
                "m1_beta_per_dec": m1["beta"], "m1_p": m1["p"],
                "m2_beta_per_dec": m2["beta"], "m2_p": m2["p"],
                "m3_beta_per_dec": m3["beta"], "m3_p": m3["p"],
                "m4_beta_per_dec": m4["beta"], "m4_p": m4["p"],
                "attenuation_m1_to_m4_pct": (
                    round(100.0 * (1.0 - abs(m4["beta"]) / max(abs(m1["beta"]), 1e-6)), 1)
                    if (m1["beta"] is not None and m4["beta"] is not None) else None
                ),
            })

    res_df = pd.DataFrame(all_rows)
    for coh in ["GSE11882", "GSE53890", "GSE1572"]:
        mask = res_df["cohort"] == coh
        res_df.loc[mask, "m4_fdr"] = benjamini_hochberg(res_df.loc[mask, "m4_p"].tolist())
    res_df.to_csv(TABLES_DIR / "110BvE_dna_repair_sequential_models.csv", index=False)
    pd.DataFrame(region_rows).to_csv(TABLES_DIR / "110BvE_ber_regional_breakdown.csv", index=False)

    ber_df = res_df[res_df["module"] == "BER"]
    ber_neg = int((ber_df["m4_beta_per_dec"] < 0).sum())
    ber_sig = int((ber_df["m4_p"] < 0.05).sum())

    bot_misses = [make_bot_miss(
        "110BvE", "bot_MISS[DIRECT_FUNCTION_NOT_MEASURED]",
        "Bulk brain DNA-repair mRNA levels cannot directly measure enzymatic BER/DSB repair kinetics or somatic DNA lesion accumulation.",
        "Single-neuron somatic WGS / comet-assay repair kinetics",
        "Enzymatic DNA repair activity in post-mitotic neurons",
    )]

    D, R, Q, C, S = 3, 4, 3, 4, 4
    sc = compute_evidence_score(D, R, Q, C, S)
    res = {
        "study_id": "110BvE",
        "title": "DNA Repair, Replication Independence and Regional Human Brain Ageing",
        "track": "Track II",
        "status": "LIVE_PASS",
        "cohorts_n_donors": {
            "GSE11882": int(m11["donor"].nunique()),
            "GSE53890": int(len(m53)),
            "GSE1572": int(len(m15)),
        },
        "primary_endpoint_ber_m4": ber_df[["cohort", "n_donors", "m1_beta_per_dec", "m4_beta_per_dec", "m4_p", "m4_fdr"]].to_dict(orient="records"),
        "ber_negative_cohorts_after_m4": f"{ber_neg}/3",
        "ber_p05_cohorts_after_m4": f"{ber_sig}/3",
        "regional_ber": region_rows,
        "bot_misses": bot_misses,
        "evidence": {
            "D": D, "R": R, "Q": Q, "C": C, "S": S,
            "score": sc,
            "grade": score_to_grade(sc, cap="B"),
            "cap_rationale": "3 independent human brain cohorts with sequential proliferation and cell-composition adjustment; transcriptional modality capped at B for biochemical repair rate.",
            "verdict": "REPLICATED_POST_MITOTIC_DECLINE" if (ber_neg >= 2 and ber_sig >= 1) else "ATTENUATED_OR_NULL_AFTER_CELL_ADJ",
        },
    }
    write_strict_json(STUDY_JSON_DIR / "110BvE.json", res)
    print(f"  [110BvE] BER M4 negative in {ber_neg}/3 cohorts (p<0.05 in {ber_sig}/3); regional breakdown={len(region_rows)} regions")
    return res


# ---------------------------------------------------------------------------
# 110BvF — Polyamine–Hypusination–Autophagy Coupling in Brain Ageing
# ---------------------------------------------------------------------------
POLYAMINE_MODULES = {
    "Polyamine_Synthesis": ["ODC1", "AMD1", "SRM", "SMS"],
    "Polyamine_Catabolism": ["SAT1", "SMOX", "PAOX"],
    "Hypusination": ["DHPS", "DOHH", "EIF5A"],
    "Autophagy": ["ATG5", "ATG7", "BECN1", "MAP1LC3B", "SQSTM1"],
    "Lysosomal": ["TFEB", "LAMP1", "LAMP2", "CTSD"],
    "Neuron_Cov": ["RBFOX3", "SNAP25", "SYT1", "SYN1"],
    "Glia_Cov": ["GFAP", "AQP4", "AIF1", "MBP"],
    "Prolif_Cov": ["MKI67", "TOP2A", "PCNA", "MCM2"],
}


def _partial_corr(df: pd.DataFrame, x_col: str, y_col: str, covs: List[str]) -> Tuple[float, float, int]:
    sub = df[[x_col, y_col] + covs].dropna()
    n = len(sub)
    if n < len(covs) + 5:
        return np.nan, np.nan, n
    C = np.column_stack([np.ones(n), sub[covs].values.astype(np.float64)])
    bx, _, _, _ = np.linalg.lstsq(C, sub[x_col].values, rcond=None)
    by, _, _, _ = np.linalg.lstsq(C, sub[y_col].values, rcond=None)
    rx = sub[x_col].values - C @ bx
    ry = sub[y_col].values - C @ by
    r, p = stats.pearsonr(rx, ry)
    # Adjust df for covariates
    dof = max(n - len(covs) - 2, 1)
    tval = r * math.sqrt(dof / max(1.0 - r ** 2, 1e-12))
    p_adj = float(2.0 * stats.t.sf(abs(tval), dof))
    return float(r), p_adj, n


def load_gse104704() -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Load GSE104704 (30 human lateral temporal lobe RNA-seq: 8 young, 10 older, 12 AD)."""
    meta, _, _ = parse_geo_series_matrix(GEO_DIR / "GSE104704/GSE104704_series_matrix.txt.gz", load_expr=False)
    tbl = pd.read_csv(GEO_DIR / "GSE104704/GSE104704_RNA-Seq_Table.txt.gz", sep="\t", index_col=0)
    # Match columns to metadata via sample prefix (e.g., "2-12A.RNA" in title "2-12A.RNA.Young")
    col_to_meta = {}
    for _, row in meta.iterrows():
        t = str(row["title"])
        # Prefix before .Young / .Old / .AD
        pfx = re.sub(r"\.(Young|Old|AD)$", "", t, flags=re.I)
        raw_g = str(row.get("study group", "")).lower()
        grp = "AD" if ("diseased" in raw_g or raw_g == "ad") else ("Old" if "old" in raw_g else "Young")
        age_m = re.search(r"(\d+)", str(row.get("age (years)", "")))
        age = float(age_m.group(1)) if age_m else np.nan
        col_to_meta[pfx] = {"gsm": row["gsm"], "title": t, "group": grp, "age": age}

    matched_cols = [c for c in tbl.columns if c in col_to_meta]
    expr = np.log2(tbl[matched_cols].clip(lower=0.0) + 1.0)
    expr.index = expr.index.astype(str).str.upper()
    if expr.index.duplicated().any():
        expr = expr.groupby(level=0).mean()
    m_df = pd.DataFrame([col_to_meta[c] for c in matched_cols], index=matched_cols)
    return m_df, expr


def run_110BvF() -> Dict[str, Any]:
    print("[110BvF] Running Polyamine–Hypusination–Autophagy Coupling in Brain Ageing (GSE11882 + GSE53890 + GSE104704)...")
    (m11, e11), (m53, e53), _ = _load_brain_ageing_cohorts()
    m104, e104 = load_gse104704()

    coupling_rows = []
    ad_rows = []

    for cohort, meta, expr, is_multi in [
        ("GSE11882", m11, e11, True),
        ("GSE53890", m53, e53, False),
        ("GSE104704", m104, e104, False),
    ]:
        scores, cov = compute_module_scores(expr, POLYAMINE_MODULES)
        if is_multi:
            df = scores.join(meta[["age", "donor"]])
            df = df.groupby("donor", as_index=False).mean(numeric_only=True)
        else:
            df = scores.join(meta[["age"]])
            if "group" in meta.columns:
                df["group"] = meta["group"]

        for y_mod in ["Autophagy", "Lysosomal"]:
            r_raw, p_raw = stats.pearsonr(df["Hypusination"].dropna(), df[y_mod].reindex(df["Hypusination"].dropna().index))
            r_adj, p_adj, n_u = _partial_corr(df, "Hypusination", y_mod, ["Neuron_Cov", "Glia_Cov", "Prolif_Cov"])
            # Leave-one-gene-out sensitivity on Hypusination (DHPS, DOHH, EIF5A)
            logo_rs = []
            for drop_g in ["DHPS", "DOHH", "EIF5A"]:
                sub_mods = dict(POLYAMINE_MODULES)
                sub_mods["Hypusination"] = [g for g in ["DHPS", "DOHH", "EIF5A"] if g != drop_g]
                sc_sub, _ = compute_module_scores(expr, sub_mods)
                df_sub = sc_sub.join(meta[["donor"]]).groupby("donor", as_index=False).mean(numeric_only=True) if is_multi else sc_sub
                rl, _, _ = _partial_corr(df_sub, "Hypusination", y_mod, ["Neuron_Cov", "Glia_Cov", "Prolif_Cov"])
                if np.isfinite(rl):
                    logo_rs.append(rl)

            coupling_rows.append({
                "cohort": cohort, "x_module": "Hypusination", "y_module": y_mod, "n_donors": int(n_u),
                "r_raw": float(r_raw), "p_raw": float(p_raw),
                "r_partial_adj": r_adj, "p_partial_adj": p_adj,
                "logo_r_min": float(min(logo_rs)) if logo_rs else None,
                "logo_r_max": float(max(logo_rs)) if logo_rs else None,
            })

        if cohort == "GSE104704":
            for mod in ["Polyamine_Synthesis", "Polyamine_Catabolism", "Hypusination", "Autophagy", "Lysosomal"]:
                yng = df[df["group"].str.lower() == "young"][mod].values
                old = df[df["group"].str.lower() == "old"][mod].values
                ad = df[df["group"].str.lower() == "ad"][mod].values
                g_age, p_age, _, _ = hedges_g(old, yng)
                g_ad, p_ad, _, _ = hedges_g(ad, old)
                ad_rows.append({
                    "module": mod, "g_old_vs_young": g_age, "p_old_vs_young": p_age,
                    "g_ad_vs_old": g_ad, "p_ad_vs_old": p_ad,
                })

    c_df = pd.DataFrame(coupling_rows)
    c_df["fdr_partial_adj"] = benjamini_hochberg(c_df["p_partial_adj"].tolist())
    c_df.to_csv(TABLES_DIR / "110BvF_hypusination_autophagy_coupling.csv", index=False)
    pd.DataFrame(ad_rows).to_csv(TABLES_DIR / "110BvF_gse104704_age_vs_ad.csv", index=False)

    auto_df = c_df[c_df["y_module"] == "Autophagy"]
    pos_adj = int((auto_df["r_partial_adj"] > 0).sum())
    sig_adj = int((auto_df["fdr_partial_adj"] < 0.05).sum())

    bot_misses = [make_bot_miss(
        "110BvF", "bot_MISS[DIRECT_FUNCTION_NOT_MEASURED]",
        "Brain transcriptomic coupling between DHPS/DOHH/EIF5A and autophagy genes cannot establish spermidine concentration, EIF5A hypusination post-translational modification, or autophagic flux.",
        "Brain LC-MS polyamine metabolomics & hypusinated-EIF5A proteomics",
        "Spermidine concentration, EIF5A hypusination, and autophagic flux",
    )]

    D, R, Q, C, S = 2, 3, 3, 4, 3
    sc = compute_evidence_score(D, R, Q, C, S)
    res = {
        "study_id": "110BvF",
        "title": "Polyamine–Hypusination–Autophagy Coupling in Brain Ageing",
        "track": "Track II",
        "status": "LIVE_PASS",
        "primary_hypusination_autophagy": auto_df.to_dict(orient="records"),
        "cohorts_positive_after_adj": f"{pos_adj}/3",
        "cohorts_fdr05_after_adj": f"{sig_adj}/3",
        "gse104704_age_vs_ad": ad_rows,
        "bot_misses": bot_misses,
        "evidence": {
            "D": D, "R": R, "Q": Q, "C": C, "S": S,
            "score": sc,
            "grade": score_to_grade(sc, cap="C"),
            "cap_rationale": "Transcript-only evidence for biochemical polyamine/hypusination/autophagic flux capped at Grade C.",
            "verdict": "REPLICATED_TRANSCRIPTIONAL_COUPLING" if (pos_adj >= 2 and sig_adj >= 1) else "WEAK_OR_CONFOUNDED_COUPLING",
        },
    }
    write_strict_json(STUDY_JSON_DIR / "110BvF.json", res)
    print(f"  [110BvF] Hypusination-Autophagy partial r>0 in {pos_adj}/3 cohorts (FDR<0.05 in {sig_adj}/3)")
    return res
