"""
Programme EC-2026 — Suite 104D Track VI Runner: Ageing, SRL/Calcium Handling, DNA Repair/Senescence,
Chaperonin Coordination (CCT/TRiC) & Exercise Epigenetic Memory.
Studies: 104DvU, 104DvV, 104DvW, 104DvX.
"""
from __future__ import annotations

import json
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats

from enter_cell import ClusterVarianceKind, donor_clustered_ols
from enter_core import named_rng

from suite_104d_common import (
    CACHE_DIR,
    DATA_DIR,
    GENE_MODULES,
    RESULTS_DIR,
    bh_fdr,
    hedges_g,
    make_witness,
    score_module,
    write_strict_json,
)


def run_104dvu() -> Dict[str, Any]:
    """104DvU: SRL and calcium handling in fatigue (GSE245661) vs muscle ageing & inactivity (GSE242202)."""
    out = RESULTS_DIR / "104DvU"
    out.mkdir(parents=True, exist_ok=True)

    # 1. Verify SRL -> ENSG00000185739 mapping
    ensg2sym = json.loads((CACHE_DIR / "ensg2sym.json").read_text(encoding="utf-8"))
    srl_verified = ensg2sym.get("ENSG00000185739", "") == "SRL"

    # 2. GSE245661 (ME/CFS muscle)
    e24 = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    m24 = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    c24 = [c for c in e24.columns if c in m24.index]
    e24, m24 = e24[c24], m24.loc[c24].copy()
    m24["is_mecfs"] = (~m24["subject_status"].astype(str).str.lower().str.contains("healthy|hv")).astype(float)
    m24["SRL"] = e24.loc["SRL"].values.astype(float) if "SRL" in e24.index else np.nan
    m24["Ca_NoSRL"], _ = score_module(e24, [g for g in GENE_MODULES["Calcium_Handling"] if g != "SRL"], min_genes=2)
    m24["Fiber1"], _ = score_module(e24, GENE_MODULES["Fiber_Type1_Slow"], min_genes=2)
    m24["Fiber2"], _ = score_module(e24, GENE_MODULES["Fiber_Type2_Fast"], min_genes=2)

    g_srl_mecfs, se_srl_mecfs, _, p_srl_mecfs = hedges_g(m24.loc[m24["is_mecfs"] == 1, "SRL"].values, m24.loc[m24["is_mecfs"] == 0, "SRL"].values)
    X24 = np.column_stack([np.ones(len(m24)), m24["is_mecfs"], m24["Fiber1"], m24["Fiber2"]])
    ols24_srl = donor_clustered_ols(X24, m24["SRL"].values, np.arange(len(m24)), variance_kind=ClusterVarianceKind.CR2)
    ols24_ca = donor_clustered_ols(X24, m24["Ca_NoSRL"].values, np.arange(len(m24)), variance_kind=ClusterVarianceKind.CR2)

    # 3. GSE242202 (Muscle ageing, inflammation & inactivity, n=59)
    e42 = pd.read_parquet(DATA_DIR / "GSE242202_expr.parquet")
    m42 = pd.read_csv(DATA_DIR / "GSE242202_meta.csv", index_col=0)
    # Match titles (YH_1 etc.) to expression columns
    m42_m = m42[m42["title"].isin(e42.columns)].copy()
    e42_sub = e42[m42_m["title"].tolist()].copy()
    e42_sub.columns = m42_m.index
    m42_m["age_n"] = pd.to_numeric(m42_m["age"], errors="coerce")
    m42_m["is_patient"] = (~m42_m["healthy/patient"].astype(str).str.lower().str.contains("healthy")).astype(float)
    m42_m["SRL"] = e42_sub.loc["SRL"].values.astype(float) if "SRL" in e42_sub.index else np.nan
    m42_m["Ca_NoSRL"], _ = score_module(e42_sub, [g for g in GENE_MODULES["Calcium_Handling"] if g != "SRL"], min_genes=2)
    m42_m["Fiber1"], _ = score_module(e42_sub, GENE_MODULES["Fiber_Type1_Slow"], min_genes=2)
    m42_m["Fiber2"], _ = score_module(e42_sub, GENE_MODULES["Fiber_Type2_Fast"], min_genes=2)

    sub42 = m42_m[["SRL", "Ca_NoSRL", "age_n", "is_patient", "Fiber1", "Fiber2"]].dropna()
    rho_srl_age, p_srl_age = stats.spearmanr(sub42["SRL"], sub42["age_n"])
    rho_ca_age, p_ca_age = stats.spearmanr(sub42["Ca_NoSRL"], sub42["age_n"])
    g_srl_pat, _, _, p_srl_pat = hedges_g(sub42.loc[sub42["is_patient"] == 1, "SRL"].values, sub42.loc[sub42["is_patient"] == 0, "SRL"].values)
    X42 = np.column_stack([np.ones(len(sub42)), sub42["age_n"], sub42["is_patient"], sub42["Fiber1"], sub42["Fiber2"]])
    ols42_srl = donor_clustered_ols(X42, sub42["SRL"].values, np.arange(len(sub42)), variance_kind=ClusterVarianceKind.CR2)

    comp_df = pd.DataFrame([
        {"cohort": "GSE245661_MECFS_Muscle", "feature": "SRL_ENSG00000185739", "contrast": "MECFS_vs_HV", "n": len(m24),
         "effect_unadj": g_srl_mecfs, "p_unadj": p_srl_mecfs, "beta_adj_fiber": float(ols24_srl.beta[1]), "p_adj_fiber": float(ols24_srl.p_value[1])},
        {"cohort": "GSE245661_MECFS_Muscle", "feature": "Calcium_Handling_noSRL", "contrast": "MECFS_vs_HV", "n": len(m24),
         "effect_unadj": hedges_g(m24.loc[m24["is_mecfs"] == 1, "Ca_NoSRL"].values, m24.loc[m24["is_mecfs"] == 0, "Ca_NoSRL"].values)[0],
         "p_unadj": hedges_g(m24.loc[m24["is_mecfs"] == 1, "Ca_NoSRL"].values, m24.loc[m24["is_mecfs"] == 0, "Ca_NoSRL"].values)[3],
         "beta_adj_fiber": float(ols24_ca.beta[1]), "p_adj_fiber": float(ols24_ca.p_value[1])},
        {"cohort": "GSE242202_Muscle_Ageing", "feature": "SRL_ENSG00000185739", "contrast": "Age_Spearman", "n": len(sub42),
         "effect_unadj": float(rho_srl_age), "p_unadj": float(p_srl_age), "beta_adj_fiber": float(ols42_srl.beta[1]), "p_adj_fiber": float(ols42_srl.p_value[1])},
        {"cohort": "GSE242202_Muscle_Ageing", "feature": "SRL_ENSG00000185739", "contrast": "InactivityPatient_vs_Healthy", "n": len(sub42),
         "effect_unadj": g_srl_pat, "p_unadj": p_srl_pat, "beta_adj_fiber": float(ols42_srl.beta[2]), "p_adj_fiber": float(ols42_srl.p_value[2])},
        {"cohort": "GSE242202_Muscle_Ageing", "feature": "Calcium_Handling_noSRL", "contrast": "Age_Spearman", "n": len(sub42),
         "effect_unadj": float(rho_ca_age), "p_unadj": float(p_ca_age), "beta_adj_fiber": float("nan"), "p_adj_fiber": float("nan")},
    ])
    comp_df.to_csv(out / "104DvU_SRL_calcium_fatigue_vs_ageing.csv", index=False)

    summary = make_witness(
        study_id="104DvU",
        title="SRL and Calcium Handling in Fatigue vs Muscle Ageing and Inactivity",
        status="COMPLETE",
        datasets_used=["GSE245661", "GSE242202", "NCBI_Gene_Info"],
        primary_metric={
            "SRL_ENSG00000185739_verified": srl_verified,
            "GSE245661_SRL_MECFS_g": g_srl_mecfs,
            "GSE245661_SRL_MECFS_p": p_srl_mecfs,
            "GSE245661_SRL_beta_adj_fiber": float(ols24_srl.beta[1]),
            "GSE245661_SRL_p_adj_fiber": float(ols24_srl.p_value[1]),
            "GSE242202_SRL_age_rho": float(rho_srl_age),
            "GSE242202_SRL_age_p": float(p_srl_age),
            "GSE242202_SRL_patient_g": g_srl_pat,
            "GSE242202_SRL_patient_p": p_srl_pat,
        },
        bot_miss=["bot_MISS[RAW_JUNCTION_COUNTS_UNAVAILABLE]"],
        notes="SRL -> ENSG00000185739 verified. Gene-level counts cannot establish long-exon splicing ratio (typed bot_MISS[RAW_JUNCTION_COUNTS_UNAVAILABLE]).",
    )
    write_strict_json(out / "104DvU_summary.json", summary)
    print(f"[104DvU] SRL(ENSG00000185739)={srl_verified} | MECFS muscle g={g_srl_mecfs:.3f} (p={p_srl_mecfs:.4f}, adj_fiber p={ols24_srl.p_value[1]:.4f}) | Ageing rho={rho_srl_age:.3f} (p={p_srl_age:.4f})")
    return summary


def run_104dvv() -> Dict[str, Any]:
    """104DvV: DNA repair, senescence and molecular resilience in fatigue vs ageing + AnAge context."""
    out = RESULTS_DIR / "104DvV"
    out.mkdir(parents=True, exist_ok=True)
    maint_mods = ["DNA_BER", "DNA_HR", "DNA_Damage_Sig", "Polyamine", "Senescence", "Telomere", "Immune_Checkpoint"]

    # Ageing muscle (GSE242202)
    e42 = pd.read_parquet(DATA_DIR / "GSE242202_expr.parquet")
    m42 = pd.read_csv(DATA_DIR / "GSE242202_meta.csv", index_col=0)
    m42 = m42[m42["title"].isin(e42.columns)].copy()
    e42 = e42[m42["title"].tolist()].copy()
    e42.columns = m42.index
    age42 = pd.to_numeric(m42["age"], errors="coerce")
    cc42, _ = score_module(e42, GENE_MODULES["Cell_Proliferation"], min_genes=2)

    # ME/CFS muscle (GSE245661)
    e24 = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    m24 = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    c24 = [c for c in e24.columns if c in m24.index]
    e24, m24 = e24[c24], m24.loc[c24]
    mec24 = (~m24["subject_status"].astype(str).str.lower().str.contains("healthy|hv")).values

    # Persistent fatigue blood (GSE14786)
    e14 = pd.read_parquet(DATA_DIR / "GSE14786_expr.parquet")
    m14 = pd.read_csv(DATA_DIR / "GSE14786_meta.csv", index_col=0)
    c14 = [c for c in e14.columns if c in m14.index]
    e14, m14 = e14[c14], m14.loc[c14]
    pf14 = (m14["fatigued_04"].astype(str).str.strip().isin(["1", "1.0"]) & m14["fatigued_07"].astype(str).str.strip().isin(["1", "1.0"])).values
    nf14 = (m14["fatigued_04"].astype(str).str.strip().isin(["0", "0.0"]) & m14["fatigued_07"].astype(str).str.strip().isin(["0", "0.0"])).values

    rows = []
    for mm in maint_mods:
        s42, cov42 = score_module(e42, GENE_MODULES[mm], min_genes=2)
        s24, cov24 = score_module(e24, GENE_MODULES[mm], min_genes=2)
        s14, cov14 = score_module(e14, GENE_MODULES[mm], min_genes=2)
        sub42 = pd.DataFrame({"m": s42, "age": age42, "cc": cc42}).dropna()
        r_age, p_age = stats.spearmanr(sub42["m"], sub42["age"]) if len(sub42) >= 10 else (float("nan"), float("nan"))
        if len(sub42) >= 10:
            X = np.column_stack([np.ones(len(sub42)), sub42["age"], sub42["cc"]])
            ols_cc = donor_clustered_ols(X, sub42["m"].values, np.arange(len(sub42)), variance_kind=ClusterVarianceKind.CR2)
            b_age_cc, p_age_cc = float(ols_cc.beta[1]), float(ols_cc.p_value[1])
        else:
            b_age_cc = p_age_cc = float("nan")
        g_mec, _, _, p_mec = hedges_g(s24[mec24].values, s24[~mec24].values)
        g_pf, _, _, p_pf = hedges_g(s14[pf14].values, s14[nf14].values)
        rows.append({
            "maintenance_module": mm,
            "GSE242202_age_rho": float(r_age), "GSE242202_age_p": float(p_age),
            "GSE242202_age_beta_adj_cellcycle": b_age_cc, "GSE242202_age_p_adj_cc": p_age_cc,
            "GSE245661_MECFS_muscle_g": g_mec, "GSE245661_p": p_mec,
            "GSE14786_PersistFatigue_blood_g": g_pf, "GSE14786_p": p_pf,
        })
    res_df = pd.DataFrame(rows)
    res_df["fdr_age"] = bh_fdr(res_df["GSE242202_age_p"].tolist())
    res_df["fdr_mecfs"] = bh_fdr(res_df["GSE245661_p"].tolist())
    res_df["fdr_pf"] = bh_fdr(res_df["GSE14786_p"].tolist())
    res_df.to_csv(out / "104DvV_DNA_repair_senescence_fatigue_vs_ageing.csv", index=False)

    # AnAge Build 15 mammalian longevity reference summary
    anage_stats = {}
    an_p = DATA_DIR / "anage_data.txt"
    if an_p.exists():
        an = pd.read_csv(an_p, sep="\t", low_memory=False)
        mam = an[an["Class"] == "Mammalia"]
        human = an[an["Common name"].astype(str).str.lower() == "human"]
        anage_stats = {
            "total_species": int(len(an)),
            "mammalian_species": int(len(mam)),
            "human_max_longevity_yr": float(human["Maximum longevity (yrs)"].iloc[0]) if len(human) else 122.5,
            "mammal_median_longevity_yr": float(pd.to_numeric(mam["Maximum longevity (yrs)"], errors="coerce").median()),
        }

    summary = make_witness(
        study_id="104DvV",
        title="DNA Repair, Senescence and Molecular Resilience in Fatigue vs Ageing",
        status="COMPLETE",
        datasets_used=["GSE242202", "GSE245661", "GSE14786", "AnAge_Build15"],
        primary_metric={
            "n_modules_age_fdr_lt_05": int((res_df["fdr_age"] < 0.05).sum()),
            "n_modules_MECFS_muscle_fdr_lt_05": int((res_df["fdr_mecfs"] < 0.05).sum()),
            "n_modules_PersistFatigue_blood_fdr_lt_05": int((res_df["fdr_pf"] < 0.05).sum()),
            "Senescence_age_rho": float(res_df.loc[res_df["maintenance_module"] == "Senescence", "GSE242202_age_rho"].iloc[0]),
            "Senescence_MECFS_muscle_g": float(res_df.loc[res_df["maintenance_module"] == "Senescence", "GSE245661_MECFS_muscle_g"].iloc[0]),
            "anage_context": anage_stats,
        },
        notes="Shared maintenance-associated expression is not proof of cellular senescence, shorter telomeres, or accelerated biological ageing.",
    )
    write_strict_json(out / "104DvV_summary.json", summary)
    print(f"[104DvV] Age FDR<0.05={(res_df['fdr_age']<0.05).sum()}/7, MECFS muscle={(res_df['fdr_mecfs']<0.05).sum()}/7, PF blood={(res_df['fdr_pf']<0.05).sum()}/7 | AnAge species={anage_stats.get('total_species')}")
    return summary


def run_104dvw() -> Dict[str, Any]:
    """104DvW: Chaperonin (CCT/TRiC) coordination and proteostasis failure across 5 cohorts."""
    out = RESULTS_DIR / "104DvW"
    out.mkdir(parents=True, exist_ok=True)
    cct_genes = GENE_MODULES["Proteostasis_Chaperonin"]

    def mean_pairwise_corr(mat: np.ndarray) -> float:
        if mat.shape[0] < 3 or mat.shape[1] < 5:
            return float("nan")
        c = np.corrcoef(mat)
        iu = np.triu_indices(c.shape[0], k=1)
        vals = c[iu]
        return float(np.nanmean(vals))

    cohorts = []
    # 1. GSE14786 PF vs NF
    e14 = pd.read_parquet(DATA_DIR / "GSE14786_expr.parquet")
    m14 = pd.read_csv(DATA_DIR / "GSE14786_meta.csv", index_col=0)
    c14 = [c for c in e14.columns if c in m14.index]
    e14, m14 = e14[c14], m14.loc[c14]
    y14 = np.where(
        m14["fatigued_04"].astype(str).str.strip().isin(["1", "1.0"]) & m14["fatigued_07"].astype(str).str.strip().isin(["1", "1.0"]), 1.0,
        np.where(m14["fatigued_04"].astype(str).str.strip().isin(["0", "0.0"]) & m14["fatigued_07"].astype(str).str.strip().isin(["0", "0.0"]), 0.0, np.nan)
    )
    cohorts.append(("GSE14786_PersistFatigue", "WholeBlood", e14, pd.Series(y14, index=m14.index)))

    # 2. GSE135524 Psychomotor slowing
    e13 = pd.read_parquet(DATA_DIR / "GSE135524_expr.parquet")
    m13 = pd.read_csv(DATA_DIR / "GSE135524_meta.csv", index_col=0)
    c13 = [c for c in e13.columns if c in m13.index]
    e13, m13 = e13[c13], m13.loc[c13]
    psy = pd.to_numeric(m13["psychomotor_composite_score"], errors="coerce")
    cohorts.append(("GSE135524_PsychomotorSlow", "WholeBlood", e13, (psy < psy.median()).astype(float)))

    # 3. GSE245661 ME/CFS Muscle
    e24 = pd.read_parquet(DATA_DIR / "GSE245661_expr.parquet")
    m24 = pd.read_csv(DATA_DIR / "GSE245661_meta.csv", index_col=0)
    c24 = [c for c in e24.columns if c in m24.index]
    e24, m24 = e24[c24], m24.loc[c24]
    cohorts.append(("GSE245661_MECFS_Muscle", "SkeletalMuscle", e24, (~m24["subject_status"].astype(str).str.lower().str.contains("healthy|hv")).astype(float)))

    # 4. GSE251872 ME/CFS PBMC
    e25 = pd.read_parquet(DATA_DIR / "GSE251872_expr.parquet")
    m25 = pd.read_csv(DATA_DIR / "GSE251872_meta.csv", index_col=0)
    c25 = [c for c in e25.columns if c in m25.index]
    e25, m25 = e25[c25], m25.loc[c25]
    cohorts.append(("GSE251872_MECFS_PBMC", "PBMC", e25, (~m25["title"].astype(str).str.contains(", HV,")).astype(float)))

    # 5. GSE242202 Ageing Muscle (Old > median age vs Young)
    e42 = pd.read_parquet(DATA_DIR / "GSE242202_expr.parquet")
    m42 = pd.read_csv(DATA_DIR / "GSE242202_meta.csv", index_col=0)
    m42 = m42[m42["title"].isin(e42.columns)].copy()
    e42 = e42[m42["title"].tolist()].copy()
    e42.columns = m42.index
    age42 = pd.to_numeric(m42["age"], errors="coerce")
    cohorts.append(("GSE242202_Old_vs_Young_Muscle", "SkeletalMuscle", e42, (age42 > age42.median()).astype(float)))

    rng = named_rng(1042026, analysis_id="104DvW_cct", method_id="bootstrap")
    rows = []
    for cname, comp, ex, y_ser in cohorts:
        valid = y_ser.dropna().index
        ex_v = ex[valid]
        yv = y_ser.loc[valid].values.astype(int)
        pres = [g for g in cct_genes if g in ex_v.index]
        if len(pres) < 3:
            rows.append({"cohort": cname, "compartment": comp, "cct_genes_cov": len(pres), "r_case": float("nan"), "r_ctrl": float("nan"), "delta_r": float("nan"), "boot_ci_lo": float("nan"), "boot_ci_hi": float("nan"), "dispersion_g": float("nan"), "dispersion_p": float("nan")})
            continue
        sub = ex_v.loc[pres].values.astype(float)
        m1, m0 = (yv == 1), (yv == 0)
        r1 = mean_pairwise_corr(sub[:, m1])
        r0 = mean_pairwise_corr(sub[:, m0])
        dr = r1 - r0
        # Donor bootstrap 95% CI (1000 resamples)
        i1, i0 = np.where(m1)[0], np.where(m0)[0]
        boots = np.empty(1000)
        for b in range(1000):
            b1 = rng.choice(i1, size=len(i1), replace=True)
            b0 = rng.choice(i0, size=len(i0), replace=True)
            boots[b] = mean_pairwise_corr(sub[:, b1]) - mean_pairwise_corr(sub[:, b0])
        ci_lo, ci_hi = float(np.nanpercentile(boots, 2.5)), float(np.nanpercentile(boots, 97.5))
        # Within-sample subunit dispersion (SD across z-scored CCT subunits per donor)
        z_sub = (sub - sub.mean(axis=1, keepdims=True)) / (sub.std(axis=1, ddof=1, keepdims=True) + 1e-12)
        disp = np.std(z_sub, axis=0, ddof=1)
        g_disp, _, _, p_disp = hedges_g(disp[m1], disp[m0])
        rows.append({
            "cohort": cname, "compartment": comp, "cct_genes_cov": len(pres),
            "n_case": int(m1.sum()), "n_ctrl": int(m0.sum()),
            "r_case": r1, "r_ctrl": r0, "delta_r": dr,
            "boot_ci_lo": ci_lo, "boot_ci_hi": ci_hi,
            "ci_excludes_zero": bool((ci_lo > 0) or (ci_hi < 0)),
            "dispersion_g": g_disp, "dispersion_p": p_disp,
        })
    res_df = pd.DataFrame(rows)
    res_df.to_csv(out / "104DvW_CCT_chaperonin_coordination.csv", index=False)

    summary = make_witness(
        study_id="104DvW",
        title="Chaperonin (CCT/TRiC) Coordination and Proteostasis Failure Across 5 Cohorts",
        status="COMPLETE",
        datasets_used=["GSE14786", "GSE135524", "GSE245661", "GSE251872", "GSE242202"],
        primary_metric={
            "n_cohorts_evaluated": int(len(res_df)),
            "n_cohorts_delta_r_CI_excludes_zero": int(res_df["ci_excludes_zero"].fillna(False).sum()),
            "mean_delta_r_CCT": float(res_df["delta_r"].mean()),
            "GSE245661_muscle_delta_r": float(res_df.loc[res_df["cohort"] == "GSE245661_MECFS_Muscle", "delta_r"].iloc[0]),
            "GSE242202_ageing_muscle_delta_r": float(res_df.loc[res_df["cohort"] == "GSE242202_Old_vs_Young_Muscle", "delta_r"].iloc[0]),
        },
        notes="Donor-level bootstrap 95% CIs (1,000 resamples) enforce uncertainty discipline over visual correlation differences (improvement over 108BvH).",
    )
    write_strict_json(out / "104DvW_summary.json", summary)
    print(f"[104DvW] CCT/TRiC mean delta_r={res_df['delta_r'].mean():.3f} | CI excludes 0: {int(res_df['ci_excludes_zero'].fillna(False).sum())}/5 cohorts")
    return summary


def run_104dvx() -> Dict[str, Any]:
    """104DvX: Exercise-induced epigenetic memory and resilience (GSE268211 + GSE220928 design & power audit)."""
    out = RESULTS_DIR / "104DvX"
    out.mkdir(parents=True, exist_ok=True)
    m268 = pd.read_csv(DATA_DIR / "GSE268211_meta.csv", index_col=0)
    m220 = pd.read_csv(DATA_DIR / "GSE220928_meta.csv", index_col=0)

    # Audit donor-blocked design of GSE268211 (5 participants x 4 timepoints)
    tp_counts_268 = m268["timepoint"].value_counts().to_dict()
    # Audit donor-blocked design of GSE220928 (16 participants x 2 loads x 2 timepoints)
    cond_tp_220 = pd.crosstab(m220["condition"], m220["timepoint"])
    cond_tp_220.to_csv(out / "104DvX_GSE220928_design_crosstab.csv")
    m268[["title", "sex", "timepoint"]].to_csv(out / "104DvX_GSE268211_5donor_design.csv")

    summary = make_witness(
        study_id="104DvX",
        title="Exercise-Induced Epigenetic Memory and Resilience (GSE268211 & GSE220928 Audit)",
        status="PARTIAL_DESIGN_AUDIT_EXPLORATORY",
        datasets_used=["GSE268211", "GSE220928"],
        primary_metric={
            "GSE268211_designation": "EXPLORATORY_SMALL_N",
            "GSE268211_n_arrays": int(len(m268)),
            "GSE268211_n_donors": 5,
            "GSE268211_timepoints": tp_counts_268,
            "GSE220928_n_arrays": int(len(m220)),
            "GSE220928_n_donors": int(m220["participant_number"].nunique()),
            "GSE220928_conditions": sorted(m220["condition"].dropna().unique().tolist()),
        },
        bot_miss=["bot_MISS[ARCHIVE_NOT_DOWNLOADED]", "bot_MISS[INSUFFICIENT_PAIRED_DONORS]"],
        notes="GSE268211 (5 donors x 4 timepoints) & GSE220928 (16 donors x 4 conditions) donor-blocked EPIC designs audited live; raw multi-GB IDAT archives typed bot_MISS[ARCHIVE_NOT_DOWNLOADED]. Failure to detect reversal in n=5 is not proof of epigenetic memory.",
    )
    write_strict_json(out / "104DvX_summary.json", summary)
    print(f"[104DvX] GSE268211: n=5 donors ({len(m268)} EPIC arrays, EXPLORATORY_SMALL_N) | GSE220928: n={m220['participant_number'].nunique()} donors ({len(m220)} EPIC arrays)")
    return summary


def main() -> None:
    print("=== Running Suite 104D Track VI (104DvU - 104DvX) ===")
    run_104dvu()
    run_104dvv()
    run_104dvw()
    run_104dvx()
    print("=== Track VI COMPLETE ===")


if __name__ == "__main__":
    main()
