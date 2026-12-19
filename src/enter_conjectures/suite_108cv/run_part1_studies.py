#!/usr/bin/env python3
"""Programme 108Cv — Part 1: Studies 108CvA through 108CvJ on live public datasets."""
from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path
from typing import Any, Dict, List

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import core_108cv as C


def _save_fig(fig, path: Path):
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ==============================================================================
# 108CvA: CCT/TRiC COORDINATION LOSS IN MUSCLE AGEING, FRAILTY & EXERCISE
# ==============================================================================
def run_108CvA(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvA_CCT_Coordination"
    sdir.mkdir(parents=True, exist_ok=True)
    cct = C.PROTEIN_COMPLEXES_15["CCT_TRiC"]
    rng = np.random.default_rng(10801)

    def boot_diff_r(expr, g1, g0, n_boot=2000):
        obs1 = C.pairwise_corr_metrics(expr, cct, g1)["mean_r"]
        obs0 = C.pairwise_corr_metrics(expr, cct, g0)["mean_r"]
        diff_obs = obs1 - obs0
        arr1 = expr.loc[[g for g in cct if g in expr.index], g1].to_numpy(float)
        arr0 = expr.loc[[g for g in cct if g in expr.index], g0].to_numpy(float)
        n1, n0 = arr1.shape[1], arr0.shape[1]
        diffs = []
        for _ in range(n_boot):
            i1 = rng.integers(0, n1, n1)
            i0 = rng.integers(0, n0, n0)
            c1 = np.corrcoef(arr1[:, i1]); c0 = np.corrcoef(arr0[:, i0])
            t1 = c1[np.triu_indices_from(c1, 1)]; t0 = c0[np.triu_indices_from(c0, 1)]
            diffs.append(np.nanmean(t1) - np.nanmean(t0))
        diffs = np.asarray(diffs)
        ci_lo, ci_hi = np.nanpercentile(diffs, [2.5, 97.5])
        # Permutation p for difference in mean_r
        pool = np.concatenate([arr1, arr0], axis=1)
        ntot = pool.shape[1]
        p_cnt = 0
        for _ in range(n_boot):
            perm = rng.permutation(ntot)
            c1 = np.corrcoef(pool[:, perm[:n1]]); c0 = np.corrcoef(pool[:, perm[n1:]])
            d = np.nanmean(c1[np.triu_indices_from(c1, 1)]) - np.nanmean(c0[np.triu_indices_from(c0, 1)])
            if abs(d) >= abs(diff_obs):
                p_cnt += 1
        p_perm = (p_cnt + 1) / (n_boot + 1)
        return {"r1": obs1, "r0": obs0, "delta_r": diff_obs, "ci_lo": float(ci_lo), "ci_hi": float(ci_hi), "p_perm": float(p_perm)}

    group_rows = []
    contrast_rows = []

    # 1. GSE97084 (Paired Exercise + Shared Young_Pre Reference)
    e97, m97 = cohorts["GSE97084"]["expr"], cohorts["GSE97084"]["meta"]
    y_pre = m97[(m97["age_group"] == "Young") & (m97["timepoint"] == "PreTraining")].index.tolist()
    o_pre = m97[(m97["age_group"] == "Older") & (m97["timepoint"] == "PreTraining")].index.tolist()
    o_post = m97[(m97["age_group"] == "Older") & (m97["timepoint"] == "PostTraining")].index.tolist()
    d97, z97 = C.complex_imbalance_shared_ref(e97, cct, ref_cols=y_pre)
    for lbl, cols in [("GSE97084_Young_Pre", y_pre), ("GSE97084_Older_Pre", o_pre), ("GSE97084_Older_Post", o_post)]:
        pm = C.pairwise_corr_metrics(e97, cct, cols)
        group_rows.append({"cohort": "GSE97084", "group": lbl, **pm, "mean_D_shared_ref": float(d97.loc[cols].mean()), "mean_Z_abund": float(z97.loc[cols].mean())})
    br_age = boot_diff_r(e97, o_pre, y_pre)
    hg_d = C.hedges_g(d97.loc[o_pre], d97.loc[y_pre])
    hg_z = C.hedges_g(z97.loc[o_pre], z97.loc[y_pre])
    contrast_rows.append({"cohort": "GSE97084", "contrast": "Older_Pre_vs_Young_Pre", "design": "Unpaired", **br_age, "D_effect": hg_d["g"], "D_p": hg_d["p"], "Z_effect": hg_z["g"], "Z_p": hg_z["p"]})
    # Paired Older Post vs Pre by subject ID!
    pre_sub = m97.loc[o_pre].reset_index().set_index("subject")["col"]
    post_sub = m97.loc[o_post].reset_index().set_index("subject")["col"]
    common_sub = pre_sub.index.intersection(post_sub.index)
    pdz_d = C.paired_dz(d97.loc[post_sub.loc[common_sub]].to_numpy(), d97.loc[pre_sub.loc[common_sub]].to_numpy())
    pdz_z = C.paired_dz(z97.loc[post_sub.loc[common_sub]].to_numpy(), z97.loc[pre_sub.loc[common_sub]].to_numpy())
    br_ex = boot_diff_r(e97, o_post, o_pre)
    contrast_rows.append({"cohort": "GSE97084", "contrast": f"Older_Post_vs_Pre_Paired(n={pdz_d['n_pairs']})", "design": "Paired", **br_ex, "D_effect": pdz_d["dz"], "D_p": pdz_d["p"], "Z_effect": pdz_z["dz"], "Z_p": pdz_z["p"]})

    # 2. GSE117525 (Primary External Validation: Young, Healthy Older, Frail Older + Training)
    e117, m117 = cohorts["GSE117525"]["expr"], cohorts["GSE117525"]["meta"]
    g_y = m117[m117["group"].str.contains("Young", case=False, na=False)].index.tolist()
    g_ho = m117[m117["group"].str.contains("Healthy", case=False, na=False) & m117["group"].str.contains("baseline", case=False, na=False)].index.tolist()
    g_fr = m117[m117["group"].str.contains("Frail", case=False, na=False) & m117["group"].str.contains("baseline", case=False, na=False)].index.tolist()
    g_ho_tr = m117[m117["group"].str.contains("Healthy", case=False, na=False) & m117["group"].str.contains("training|post", case=False, na=False)].index.tolist()
    g_fr_tr = m117[m117["group"].str.contains("Frail", case=False, na=False) & m117["group"].str.contains("training|post", case=False, na=False)].index.tolist()
    d117, z117 = C.complex_imbalance_shared_ref(e117, cct, ref_cols=g_y)
    for lbl, cols in [("Young_Baseline", g_y), ("HealthyOlder_Baseline", g_ho), ("FrailOlder_Baseline", g_fr), ("HealthyOlder_PostTrain", g_ho_tr), ("FrailOlder_PostTrain", g_fr_tr)]:
        if len(cols) >= 4:
            pm = C.pairwise_corr_metrics(e117, cct, cols)
            group_rows.append({"cohort": "GSE117525", "group": lbl, **pm, "mean_D_shared_ref": float(d117.loc[cols].mean()), "mean_Z_abund": float(z117.loc[cols].mean())})
    for cname, c1, c0 in [
        ("HealthyOlder_vs_Young", g_ho, g_y),
        ("FrailOlder_vs_Young", g_fr, g_y),
        ("FrailOlder_vs_HealthyOlder", g_fr, g_ho),
        ("Frail_PostTrain_vs_Baseline", g_fr_tr, g_fr),
        ("HealthyOlder_PostTrain_vs_Baseline", g_ho_tr, g_ho),
    ]:
        if len(c1) >= 4 and len(c0) >= 4:
            br = boot_diff_r(e117, c1, c0)
            hd = C.hedges_g(d117.loc[c1], d117.loc[c0])
            hz = C.hedges_g(z117.loc[c1], z117.loc[c0])
            contrast_rows.append({"cohort": "GSE117525", "contrast": cname, "design": "Unpaired", **br, "D_effect": hd["g"], "D_p": hd["p"], "Z_effect": hz["g"], "Z_p": hz["p"]})

    # Covariate-adjusted model in GSE117525: D_CCT ~ Frail_vs_HealthyOlder + Sex + MYH2 + MYH7 + Immune
    sub_idx = g_ho + g_fr
    y_d = d117.loc[sub_idx].to_numpy(float)
    frail_ind = np.array([1.0 if i in set(g_fr) else 0.0 for i in sub_idx])
    sex_m = np.array([1.0 if str(m117.loc[i, "sex"]).upper().startswith("M") else 0.0 for i in sub_idx])
    myh2 = e117.loc["MYH2", sub_idx].to_numpy(float) if "MYH2" in e117.index else np.zeros(len(sub_idx))
    myh7 = e117.loc["MYH7", sub_idx].to_numpy(float) if "MYH7" in e117.index else np.zeros(len(sub_idx))
    imm = C.score_module_z(e117, C.MODULES_30["A24_Immune_Differentiation"]).loc[sub_idx].to_numpy(float)
    adj_frail = C.ols_fit(y_d, np.column_stack([np.ones(len(sub_idx)), frail_ind, sex_m, myh2, myh7, imm]), ["Intercept", "Frail_vs_HealthyOlder", "Sex_M", "MYH2", "MYH7", "Immune_Z"])

    # 3. GSE167186 (Sarcopenia + Functional Grip/SPPB)
    e167, m167 = cohorts["GSE167186"]["expr"], cohorts["GSE167186"]["meta"]
    y167 = m167[m167["group"].str.contains("Young", case=False, na=False)].index.tolist()
    oh167 = m167[m167["group"].str.contains("Old Healthy", case=False, na=False)].index.tolist()
    sa167 = m167[m167["group"].str.contains("Sarcopenia", case=False, na=False)].index.tolist()
    d167, z167 = C.complex_imbalance_shared_ref(e167, cct, ref_cols=y167 if len(y167) >= 4 else e167.columns.tolist())
    for lbl, cols in [("Young_Healthy", y167), ("Old_Healthy", oh167), ("Sarcopenia", sa167)]:
        if len(cols) >= 4:
            pm = C.pairwise_corr_metrics(e167, cct, cols)
            group_rows.append({"cohort": "GSE167186", "group": lbl, **pm, "mean_D_shared_ref": float(d167.loc[cols].mean()), "mean_Z_abund": float(z167.loc[cols].mean())})
    for cname, c1, c0 in [("OldHealthy_vs_Young", oh167, y167), ("Sarcopenia_vs_Young", sa167, y167), ("Sarcopenia_vs_OldHealthy", sa167, oh167)]:
        if len(c1) >= 4 and len(c0) >= 4:
            br = boot_diff_r(e167, c1, c0)
            hd = C.hedges_g(d167.loc[c1], d167.loc[c0])
            hz = C.hedges_g(z167.loc[c1], z167.loc[c0])
            contrast_rows.append({"cohort": "GSE167186", "contrast": cname, "design": "Unpaired", **br, "D_effect": hd["g"], "D_p": hd["p"], "Z_effect": hz["g"], "Z_p": hz["p"]})
    # Functional correlations with Grip Strength & SPPB
    valid_grip = m167["grip_kg"].notna()
    r_grip, p_grip = stats.spearmanr(d167.loc[valid_grip], m167.loc[valid_grip, "grip_kg"]) if valid_grip.sum() >= 6 else (np.nan, np.nan)
    valid_sppb = m167["sppb"].notna()
    r_sppb, p_sppb = stats.spearmanr(d167.loc[valid_sppb], m167.loc[valid_sppb, "sppb"]) if valid_sppb.sum() >= 6 else (np.nan, np.nan)

    # 4. GSE165630 (Lifelong Athletes vs Sedentary Elderly)
    e165, m165 = cohorts["GSE165630"]["expr"], cohorts["GSE165630"]["meta"]
    sed165 = m165[m165["group"] == "Sedentary_Elderly"].index.tolist()
    tr165 = m165[m165["group"] == "Trained_Elderly"].index.tolist()
    d165, z165 = C.complex_imbalance_shared_ref(e165, cct, ref_cols=e165.columns.tolist())
    for lbl, cols in [("Sedentary_Elderly", sed165), ("Trained_Elderly", tr165)]:
        pm = C.pairwise_corr_metrics(e165, cct, cols)
        group_rows.append({"cohort": "GSE165630", "group": lbl, **pm, "mean_D_shared_ref": float(d165.loc[cols].mean()), "mean_Z_abund": float(z165.loc[cols].mean())})
    br165 = boot_diff_r(e165, tr165, sed165)
    hd165 = C.hedges_g(d165.loc[tr165], d165.loc[sed165])
    hz165 = C.hedges_g(z165.loc[tr165], z165.loc[sed165])
    contrast_rows.append({"cohort": "GSE165630", "contrast": "LifelongTrained_vs_SedentaryElderly", "design": "Unpaired", **br165, "D_effect": hd165["g"], "D_p": hd165["p"], "Z_effect": hz165["g"], "Z_p": hz165["p"]})

    df_grp = pd.DataFrame(group_rows)
    df_con = pd.DataFrame(contrast_rows)
    df_con["q_fdr_D"] = C.bh_fdr(df_con["D_p"])
    df_con["q_fdr_perm_r"] = C.bh_fdr(df_con["p_perm"])
    df_grp.to_csv(sdir / "108CvA_CCT_group_metrics.csv", index=False)
    df_con.to_csv(sdir / "108CvA_CCT_contrasts_bootstrap.csv", index=False)

    # Figure 108CvA
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    axes[0].barh(df_grp["cohort"] + ": " + df_grp["group"], df_grp["mean_r"], color="#2c3e50")
    axes[0].set_xlabel("Mean Pairwise CCT Subunit r"); axes[0].set_title("108CvA: CCT/TRiC Coordination Across 4 Muscle Cohorts")
    axes[0].tick_params(axis="y", labelsize=8)
    axes[1].barh(df_grp["cohort"] + ": " + df_grp["group"], df_grp["mean_D_shared_ref"], color="#c0392b")
    axes[1].set_xlabel("Mean Shared-Ref Imbalance D_CCT"); axes[1].set_title("108CvA: Individual CCT Imbalance (Fixed Reference)")
    axes[1].tick_params(axis="y", labelsize=8)
    _save_fig(fig, C.FIGS / "Fig_108CvA_CCT_Coordination.png")

    return {
        "n_cohorts": 4,
        "primary_endpoint_frail_vs_healthy_older_unadj": df_con[df_con["contrast"] == "FrailOlder_vs_HealthyOlder"].to_dict("records"),
        "primary_endpoint_frail_vs_healthy_older_adjusted": adj_frail["coefs"].get("Frail_vs_HealthyOlder", {}),
        "gse167186_grip_spearman": {"r": float(r_grip), "p": float(p_grip)},
        "gse167186_sppb_spearman": {"r": float(r_sppb), "p": float(p_sppb)},
        "contrasts": df_con[["cohort", "contrast", "delta_r", "p_perm", "D_effect", "D_p", "q_fdr_D", "Z_effect", "Z_p"]].to_dict("records"),
    }


# ==============================================================================
# 108CvB: PROTEOME-WIDE COMPLEX COORDINATION DETERIORATION (15 COMPLEXES)
# ==============================================================================
def run_108CvB(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvB_Complex_Ageing"
    sdir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(10802)

    rows = []
    # 4 cohorts: GSE113957 (Fibroblast Age), GSE226189 (GESTALT Fibroblast Age), GSE117525 (Frail vs Young), GSE167186 (Sarcopenia vs Young)
    e113, m113 = cohorts["GSE113957"]["expr"], cohorts["GSE113957"]["meta"]
    h113 = m113[(~m113["is_progeria"]) & m113["age"].notna()]
    e226, m226 = cohorts["GSE226189"]["expr"], cohorts["GSE226189"]["meta"]
    h226 = m226[m226["age"].notna()]
    e117, m117 = cohorts["GSE117525"]["expr"], cohorts["GSE117525"]["meta"]
    y117 = m117[m117["group"].str.contains("Young", case=False, na=False)].index.tolist()
    fr117 = m117[m117["group"].str.contains("Frail", case=False, na=False) & m117["group"].str.contains("baseline", case=False, na=False)].index.tolist()
    e167, m167 = cohorts["GSE167186"]["expr"], cohorts["GSE167186"]["meta"]
    y167 = m167[m167["group"].str.contains("Young", case=False, na=False)].index.tolist()
    sa167 = m167[m167["group"].str.contains("Sarcopenia", case=False, na=False)].index.tolist()

    for cname, genes in C.PROTEIN_COMPLEXES_15.items():
        # 1. GSE113957 continuous age
        d1, z1 = C.complex_imbalance_shared_ref(e113, genes, ref_cols=h113.index.tolist())
        r_d1, p_d1 = stats.spearmanr(h113["age"], d1.loc[h113.index])
        r_z1, p_z1 = stats.spearmanr(h113["age"], z1.loc[h113.index])
        rows.append({"cohort": "GSE113957_Fibroblast_Age", "complex": cname, "n_subunits": len(C.resolve_genes(e113.index, genes)), "imbalance_effect": float(r_d1), "imbalance_p": float(p_d1), "abund_effect": float(r_z1), "abund_p": float(p_z1)})

        # 2. GSE226189 continuous age
        d2, z2 = C.complex_imbalance_shared_ref(e226, genes, ref_cols=h226.index.tolist())
        r_d2, p_d2 = stats.spearmanr(h226["age"], d2.loc[h226.index])
        r_z2, p_z2 = stats.spearmanr(h226["age"], z2.loc[h226.index])
        rows.append({"cohort": "GSE226189_GESTALT_Age", "complex": cname, "n_subunits": len(C.resolve_genes(e226.index, genes)), "imbalance_effect": float(r_d2), "imbalance_p": float(p_d2), "abund_effect": float(r_z2), "abund_p": float(p_z2)})

        # 3. GSE117525 Frail vs Young
        d3, z3 = C.complex_imbalance_shared_ref(e117, genes, ref_cols=y117)
        hd3 = C.hedges_g(d3.loc[fr117], d3.loc[y117])
        hz3 = C.hedges_g(z3.loc[fr117], z3.loc[y117])
        rows.append({"cohort": "GSE117525_Muscle_FrailVsYoung", "complex": cname, "n_subunits": len(C.resolve_genes(e117.index, genes)), "imbalance_effect": hd3["g"], "imbalance_p": hd3["p"], "abund_effect": hz3["g"], "abund_p": hz3["p"]})

        # 4. GSE167186 Sarcopenia vs Young
        d4, z4 = C.complex_imbalance_shared_ref(e167, genes, ref_cols=y167)
        hd4 = C.hedges_g(d4.loc[sa167], d4.loc[y167])
        hz4 = C.hedges_g(z4.loc[sa167], z4.loc[y167])
        rows.append({"cohort": "GSE167186_Muscle_SarcVsYoung", "complex": cname, "n_subunits": len(C.resolve_genes(e167.index, genes)), "imbalance_effect": hd4["g"], "imbalance_p": hd4["p"], "abund_effect": hz4["g"], "abund_p": hz4["p"]})

    df = pd.DataFrame(rows)
    df["q_imbalance"] = C.bh_fdr(df["imbalance_p"])
    df["q_abund"] = C.bh_fdr(df["abund_p"])

    # Classify into Categories I-V (positive imbalance_effect = Decreased Coordination!)
    def classify(r):
        coord_dec = (r["imbalance_effect"] > 0) and (r["q_imbalance"] < 0.05)
        coord_inc = (r["imbalance_effect"] < 0) and (r["q_imbalance"] < 0.05)
        ab_dec = (r["abund_effect"] < 0) and (r["q_abund"] < 0.05)
        ab_inc = (r["abund_effect"] > 0) and (r["q_abund"] < 0.05)
        if (not ab_dec and not ab_inc) and coord_dec:
            return "Cat_I_StableAbund_DecCoord"
        if ab_dec and (not coord_dec and not coord_inc):
            return "Cat_II_DecAbund_StableCoord"
        if ab_dec and coord_dec:
            return "Cat_III_DecAbund_DecCoord"
        if ab_inc and coord_inc:
            return "Cat_IV_IncAbund_IncCoord"
        if ab_inc and coord_dec:
            return "Cat_V_IncAbund_DecCoord"
        return "Other_or_Null"

    df["category"] = df.apply(classify, axis=1)
    df.to_csv(sdir / "108CvB_15complex_coordination_atlas.csv", index=False)

    # Size-matched random gene-set empirical null in GSE117525 Frail vs Young (200 random sets of size 10)
    all_genes_117 = e117.index.to_numpy()
    null_g = []
    for _ in range(200):
        samp = rng.choice(all_genes_117, size=10, replace=False)
        dn, _ = C.complex_imbalance_shared_ref(e117, samp, ref_cols=y117)
        null_g.append(C.hedges_g(dn.loc[fr117], dn.loc[y117])["g"])
    null_g = np.asarray(null_g)

    # Figure 108CvB
    piv = df.pivot(index="complex", columns="cohort", values="imbalance_effect")
    fig, ax = plt.subplots(figsize=(9.5, 5.8))
    im = ax.imshow(np.clip(piv.to_numpy(float), -1.5, 1.5), cmap="RdBu_r", aspect="auto", vmin=-1.5, vmax=1.5)
    ax.set_xticks(range(len(piv.columns))); ax.set_xticklabels([c.replace("_", "\n") for c in piv.columns], fontsize=8)
    ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(piv.index, fontsize=8.5)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            ax.text(j, i, f"{piv.iloc[i,j]:+.2f}", ha="center", va="center", fontsize=7.5)
    plt.colorbar(im, ax=ax, label="Imbalance Increase (+ = Coordination Loss)")
    ax.set_title("108CvB: 15-Complex Transcriptional Imbalance Across Fibroblast & Muscle Ageing")
    _save_fig(fig, C.FIGS / "Fig_108CvB_Complex_Imbalance_Atlas.png")

    cat1 = df[df["category"] == "Cat_I_StableAbund_DecCoord"][["cohort", "complex", "imbalance_effect", "q_imbalance", "abund_effect", "q_abund"]].to_dict("records")
    return {
        "n_tests": len(df),
        "n_imbalance_fdr05": int((df["q_imbalance"] < 0.05).sum()),
        "category_counts": df["category"].value_counts().to_dict(),
        "category_I_hits": cat1,
        "random_10gene_null_gse117525_mean_g": float(np.nanmean(null_g)),
        "random_10gene_null_gse117525_95pct_g": float(np.nanpercentile(null_g, 95)),
    }


# ==============================================================================
# 108CvC: COMPOSITION VS INTRINSIC GENOME-MAINTENANCE INVERSION
# ==============================================================================
def run_108CvC(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvC_Single_Nucleus_Inversion"
    sdir.mkdir(parents=True, exist_ok=True)
    mods = ["M01_DNA_Repair", "M02_Replication_Fidelity", "M03_Chromosome_Structure", "M04_Telomere_Maintenance"]
    comp_markers = {
        "Fiber_TypeII": ["MYH2", "MYH1", "ACTN3"],
        "Fiber_TypeI": ["MYH7", "MYL2", "TNNT1"],
        "Satellite": ["PAX7", "MYF5", "CDH15"],
        "FAP_Stromal": ["PDGFRA", "DCN", "COL1A1"],
        "Endothelial": ["PECAM1", "VWF", "CDH5"],
        "Immune_Macro": ["PTPRC", "CD68", "CD3D", "TYROBP"],
    }

    rows = []
    # Fibroblast replication (GSE113957 + GSE226189)
    for cname in ("GSE113957", "GSE226189"):
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        h = m[(~m["is_progeria"]) & m["age"].notna()] if "is_progeria" in m.columns else m[m["age"].notna()]
        z_cc = C.score_module_z(e, C.MODULES_30["A27_Cellular_Proliferation"]).loc[h.index].to_numpy(float)
        age = h["age"].to_numpy(float)
        age_std = (age - age.mean()) / age.std()
        for mn in mods:
            y = C.score_module_z(e, C.MODULES_12[mn]).loc[h.index].to_numpy(float)
            f_raw = C.ols_fit(y, np.column_stack([np.ones(len(h)), age_std]), ["Int", "Age_SD"])
            f_adj = C.ols_fit(y, np.column_stack([np.ones(len(h)), age_std, z_cc]), ["Int", "Age_SD", "Prolif_Z"])
            b_raw = f_raw["coefs"]["Age_SD"]["beta"]; b_adj = f_adj["coefs"]["Age_SD"]["beta"]
            att = (1.0 - b_adj / b_raw) * 100.0 if abs(b_raw) > 1e-6 else np.nan
            rows.append({"cohort": cname, "tissue": "Fibroblast", "module": mn, "raw_beta": b_raw, "raw_p": f_raw["coefs"]["Age_SD"]["p"], "adj_beta": b_adj, "adj_p": f_adj["coefs"]["Age_SD"]["p"], "pct_explained_by_covariates": att, "covariate_set": "Proliferation"})

    # Muscle cohorts: Raw vs Composition-Adjusted (GSE97084, GSE117525, GSE167186)
    for cname, grp_fn in [
        ("GSE97084", lambda m: (m["timepoint"] == "PreTraining", (m["age_group"] == "Older").astype(float))),
        ("GSE117525", lambda m: (m["group"].str.contains("baseline", case=False, na=False), (~m["group"].str.contains("Young", case=False, na=False)).astype(float))),
        ("GSE167186", lambda m: (m["group"].isin(["Young Healthy", "Old Healthy", "Sarcopenia"]), (~m["group"].str.contains("Young", case=False, na=False)).astype(float))),
    ]:
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        mask, old_ind = grp_fn(m)
        sub_idx = m[mask].index
        x_old = old_ind.loc[sub_idx].to_numpy(float)
        cov_cols = [C.score_module_z(e, gl).loc[sub_idx].to_numpy(float) for gl in comp_markers.values()]
        X_adj = np.column_stack([np.ones(len(sub_idx)), x_old] + cov_cols)
        X_raw = np.column_stack([np.ones(len(sub_idx)), x_old])
        for mn in mods:
            y = C.score_module_z(e, C.MODULES_12[mn]).loc[sub_idx].to_numpy(float)
            f_raw = C.ols_fit(y, X_raw, ["Int", "Older"])
            f_adj = C.ols_fit(y, X_adj, ["Int", "Older"] + list(comp_markers.keys()))
            b_raw = f_raw["coefs"]["Older"]["beta"]; b_adj = f_adj["coefs"]["Older"]["beta"]
            att = (1.0 - b_adj / b_raw) * 100.0 if abs(b_raw) > 1e-6 else np.nan
            rows.append({"cohort": cname, "tissue": "Skeletal_Muscle", "module": mn, "raw_beta": b_raw, "raw_p": f_raw["coefs"]["Older"]["p"], "adj_beta": b_adj, "adj_p": f_adj["coefs"]["Older"]["p"], "pct_explained_by_covariates": att, "covariate_set": "6CellType_Deconv"})

    df = pd.DataFrame(rows)
    df["q_raw"] = C.bh_fdr(df["raw_p"]); df["q_adj"] = C.bh_fdr(df["adj_p"])
    df.to_csv(sdir / "108CvC_tissue_inversion_deconvolution.csv", index=False)
    return {
        "snrna_h5_status": "bot_MISS[H5PY_NOT_INSTALLED_IN_SANDBOX_BULK_DECONVOLUTION_COMPLETED]",
        "summary": df[["cohort", "tissue", "module", "raw_beta", "raw_p", "adj_beta", "adj_p", "pct_explained_by_covariates"]].to_dict("records"),
    }


# ==============================================================================
# 108CvD: VERIFIED SRL TRANSCRIPT ARCHITECTURE & 4-COHORT MUSCLE ANALYSIS
# ==============================================================================
def run_108CvD(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvD_SRL_Splicing"
    sdir.mkdir(parents=True, exist_ok=True)

    # 1. Verified ENSG00000185739 (SRL, chr16) transcript architecture (FIXING NRG3 BUG!)
    srl_js = json.loads((C.RAW / "ensembl_SRL_ENSG00000185739.json").read_text())
    tx_rows = []
    for tx in srl_js.get("Transcript", []):
        exons = tx.get("Exon", [])
        tx_rows.append({
            "gene_id": srl_js.get("id"),
            "gene_symbol": srl_js.get("display_name"),
            "chr": srl_js.get("seq_region_name"),
            "transcript_id": tx.get("id"),
            "display_name": tx.get("display_name"),
            "biotype": tx.get("biotype"),
            "is_canonical": bool(tx.get("is_canonical", 0)),
            "start": tx.get("start"),
            "end": tx.get("end"),
            "length_bp": tx.get("length"),
            "n_exons": len(exons),
            "protein_len_aa": tx.get("Translation", {}).get("length", np.nan) if isinstance(tx.get("Translation"), dict) else np.nan,
            "spans_rs58255304_chr16_4206754": bool(int(tx.get("start", 0)) <= 4206754 <= int(tx.get("end", 0))),
        })
    df_tx = pd.DataFrame(tx_rows).sort_values("length_bp", ascending=False)
    df_tx.to_csv(sdir / "108CvD_SRL_verified_ENSG00000185739_transcripts.csv", index=False)

    # 2. SRL expression across 4 muscle cohorts (raw & fiber-type adjusted)
    srl_rows = []
    # GSE97084 paired exercise + age
    e97, m97 = cohorts["GSE97084"]["expr"], cohorts["GSE97084"]["meta"]
    y_pre = m97[(m97["age_group"] == "Young") & (m97["timepoint"] == "PreTraining")].index
    o_pre = m97[(m97["age_group"] == "Older") & (m97["timepoint"] == "PreTraining")].index
    o_post = m97[(m97["age_group"] == "Older") & (m97["timepoint"] == "PostTraining")].index
    hg_97a = C.hedges_g(e97.loc["SRL", o_pre], e97.loc["SRL", y_pre])
    srl_rows.append({"cohort": "GSE97084", "contrast": "Older_vs_Young_Pre", "effect": hg_97a["g"], "p": hg_97a["p"], "metric": "Hedges_g"})
    pre_s = m97.loc[o_pre].reset_index().set_index("subject")["col"]
    post_s = m97.loc[o_post].reset_index().set_index("subject")["col"]
    cs = pre_s.index.intersection(post_s.index)
    pdz = C.paired_dz(e97.loc["SRL", post_s.loc[cs]].to_numpy(), e97.loc["SRL", pre_s.loc[cs]].to_numpy())
    srl_rows.append({"cohort": "GSE97084", "contrast": f"Older_Post_vs_Pre_Paired(n={pdz['n_pairs']})", "effect": pdz["dz"], "p": pdz["p"], "metric": "Paired_dz"})

    # GSE117525
    e117, m117 = cohorts["GSE117525"]["expr"], cohorts["GSE117525"]["meta"]
    if "SRL" in e117.index:
        gy = m117[m117["group"].str.contains("Young", case=False, na=False)].index
        gho = m117[m117["group"].str.contains("Healthy", case=False, na=False) & m117["group"].str.contains("baseline", case=False, na=False)].index
        gfr = m117[m117["group"].str.contains("Frail", case=False, na=False) & m117["group"].str.contains("baseline", case=False, na=False)].index
        for cn, c1, c0 in [("HealthyOlder_vs_Young", gho, gy), ("FrailOlder_vs_Young", gfr, gy), ("FrailOlder_vs_HealthyOlder", gfr, gho)]:
            h = C.hedges_g(e117.loc["SRL", c1], e117.loc["SRL", c0])
            srl_rows.append({"cohort": "GSE117525", "contrast": cn, "effect": h["g"], "p": h["p"], "metric": "Hedges_g"})

    # GSE167186
    e167, m167 = cohorts["GSE167186"]["expr"], cohorts["GSE167186"]["meta"]
    if "SRL" in e167.index:
        y167 = m167[m167["group"].str.contains("Young", case=False, na=False)].index
        oh167 = m167[m167["group"].str.contains("Old Healthy", case=False, na=False)].index
        sa167 = m167[m167["group"].str.contains("Sarcopenia", case=False, na=False)].index
        for cn, c1, c0 in [("OldHealthy_vs_Young", oh167, y167), ("Sarcopenia_vs_Young", sa167, y167), ("Sarcopenia_vs_OldHealthy", sa167, oh167)]:
            h = C.hedges_g(e167.loc["SRL", c1], e167.loc["SRL", c0])
            srl_rows.append({"cohort": "GSE167186", "contrast": cn, "effect": h["g"], "p": h["p"], "metric": "Hedges_g"})

    # GSE165630
    e165, m165 = cohorts["GSE165630"]["expr"], cohorts["GSE165630"]["meta"]
    if "SRL" in e165.index:
        h = C.hedges_g(e165.loc["SRL", m165["group"] == "Trained_Elderly"], e165.loc["SRL", m165["group"] == "Sedentary_Elderly"])
        srl_rows.append({"cohort": "GSE165630", "contrast": "LifelongTrained_vs_SedentaryElderly", "effect": h["g"], "p": h["p"], "metric": "Hedges_g"})

    df_srl = pd.DataFrame(srl_rows)
    df_srl["q_fdr"] = C.bh_fdr(df_srl["p"])
    df_srl.to_csv(sdir / "108CvD_SRL_4cohort_expression.csv", index=False)
    return {
        "verified_gene": f"{srl_js.get('display_name')} ({srl_js.get('id')}, chr{srl_js.get('seq_region_name')})",
        "n_srl_transcripts": len(df_tx),
        "n_spanning_rs58255304": int(df_tx["spans_rs58255304_chr16_4206754"].sum()),
        "R_SRL_isoform_ratio": "bot_MISS[RAW_FASTQ_EXON_JUNCTION_QUANT_300GB_NOT_STAGED]",
        "expression_summary": df_srl.to_dict("records"),
    }


# ==============================================================================
# 108CvE: CALCIUM-HANDLING EPIGENETIC MEMORY (STRATIFIED TISSUE VS DIFFERENTIATION)
# ==============================================================================
def run_108CvE() -> Dict[str, Any]:
    sdir = C.BASE / "108CvE_Calcium_Epigenetics"
    sdir.mkdir(parents=True, exist_ok=True)

    m268 = C.parse_series_meta(C.RAW / "GSE268218_matrix.txt.gz")
    chip_meta = {}
    for _, r in m268.iterrows():
        title = str(r["Sample_title"])
        mm = re.match(r"(\d+_R\d+C\d+)", title)
        if not mm:
            continue
        cid = mm.group(1)
        age = "Aged" if ("Aged" in title or "Old" in title) else "Young"
        tp = "Tissue" if "Tissue" in title else ("72h" if "72 h" in title else ("7d" if "7 d" in title else ("10d" if "10 d" in title else "0h")))
        chip_meta[cid] = {"age": age, "tp": tp, "title": title}

    betas = pd.read_csv(C.PROC / "GSE268218_target_660cpgs.tsv", sep="\t", index_col=0)
    annot = pd.read_csv(C.PROC / "EPIC_target_S11_annotation.csv").set_index("probeID")

    # Compute M-values for inference, Delta-Beta for effect reporting, STRICTLY stratified by compartment/timepoint!
    strat_rows = []
    for tp in ("Tissue", "0h", "72h", "7d", "10d"):
        a_cols = [c for c in betas.columns if c in chip_meta and chip_meta[c]["tp"] == tp and chip_meta[c]["age"] == "Aged"]
        y_cols = [c for c in betas.columns if c in chip_meta and chip_meta[c]["tp"] == tp and chip_meta[c]["age"] == "Young"]
        if len(a_cols) < 3 or len(y_cols) < 3:
            continue
        ba = betas[a_cols].apply(pd.to_numeric, errors="coerce")
        by = betas[y_cols].apply(pd.to_numeric, errors="coerce")
        ma = np.log2(np.clip(ba, 1e-4, 1 - 1e-4) / (1.0 - np.clip(ba, 1e-4, 1 - 1e-4)))
        my = np.log2(np.clip(by, 1e-4, 1 - 1e-4) / (1.0 - np.clip(by, 1e-4, 1 - 1e-4)))
        pvals = []
        dbs = []
        for pid in betas.index:
            va = ma.loc[pid].dropna().to_numpy()
            vy = my.loc[pid].dropna().to_numpy()
            if len(va) >= 3 and len(vy) >= 3:
                _, p = stats.ttest_ind(va, vy, equal_var=False)
                db = float(ba.loc[pid].mean() - by.loc[pid].mean())
            else:
                p, db = np.nan, np.nan
            pvals.append(p); dbs.append(db)
        qvals = C.bh_fdr(pvals)
        for pid, db, p, q in zip(betas.index, dbs, pvals, qvals):
            gene = annot.loc[pid, "genesUniq"] if pid in annot.index else ""
            strat_rows.append({"timepoint": tp, "n_aged": len(a_cols), "n_young": len(y_cols), "probeID": pid, "gene": gene, "delta_beta": db, "p_mval": p, "q_fdr": q})

    df_s = pd.DataFrame(strat_rows)
    df_s.to_csv(sdir / "108CvE_stratified_660cpgs_Mval.csv", index=False)

    # Classify Epigenetic Memory across Tissue vs 0h vs 7d/10d
    piv_q = df_s.pivot(index="probeID", columns="timepoint", values="q_fdr")
    piv_db = df_s.pivot(index="probeID", columns="timepoint", values="delta_beta")
    mem_rows = []
    for pid in piv_q.index:
        sig_t = (piv_q.loc[pid].get("Tissue", 1.0) < 0.05)
        sig_0 = (piv_q.loc[pid].get("0h", 1.0) < 0.05)
        sig_late = min(piv_q.loc[pid].get("7d", 1.0), piv_q.loc[pid].get("10d", 1.0)) < 0.05
        if sig_t and (sig_0 or sig_late):
            cat = "2_Persistent_In_Cells"
        elif sig_t and not sig_0 and not sig_late:
            cat = "1_Tissue_Specific"
        elif (not sig_t) and sig_late:
            cat = "3_Emerging_During_Diff"
        elif (not sig_t) and sig_0 and not sig_late:
            cat = "4_Lost_During_Diff"
        else:
            cat = "Null_No_Stratum_FDR05"
        mem_rows.append({"probeID": pid, "gene": annot.loc[pid, "genesUniq"] if pid in annot.index else "", "memory_class": cat, "db_0h": piv_db.loc[pid].get("0h", np.nan), "q_0h": piv_q.loc[pid].get("0h", np.nan), "db_72h": piv_db.loc[pid].get("72h", np.nan), "q_72h": piv_q.loc[pid].get("72h", np.nan), "db_7d": piv_db.loc[pid].get("7d", np.nan), "q_7d": piv_q.loc[pid].get("7d", np.nan)})
    df_mem = pd.DataFrame(mem_rows)
    df_mem.to_csv(sdir / "108CvE_epigenetic_memory_classification.csv", index=False)

    prim_cpgs = ["cg03609003", "cg06161627", "cg10117405", "cg05414165", "cg20439816", "cg26591162"]
    tp_sum = df_s.groupby("timepoint").agg(n_aged=("n_aged", "first"), n_young=("n_young", "first"), n_fdr05=("q_fdr", lambda s: int((s < 0.05).sum())), n_nom05=("p_mval", lambda s: int((s < 0.05).sum())), mean_db=("delta_beta", "mean")).reset_index()
    tp_sum.to_csv(sdir / "108CvE_stratum_summary.csv", index=False)
    return {
        "stratum_summary": tp_sum.to_dict("records"),
        "memory_class_counts": df_mem["memory_class"].value_counts().to_dict(),
        "primary_SRL_candidates": df_mem[df_mem["probeID"].isin(prim_cpgs)].to_dict("records"),
    }


# ==============================================================================
# 108CvF: DIRECT COUNT-LEVEL POLYAMINE DIVERGENCE ACROSS SENESCENCE STATES
# ==============================================================================
def run_108CvF(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvF_Polyamine_Senescence"
    sdir.mkdir(parents=True, exist_ok=True)
    branches = {
        "Synthesis": ["ODC1", "AMD1", "SRM", "SMS"],
        "Degradation": ["SAT1", "SMOX", "PAOX"],
        "Regulation": ["OAZ1", "OAZ2", "AZIN1"],
        "Hypusination": ["DHPS", "DOHH", "EIF5A"],
        "Controls": ["CDKN2A", "CDKN1A", "LMNB1", "MAP1LC3B"],
    }
    all_genes = [g for gl in branches.values() for g in gl]

    # Phase 1: Direct sample-level count matrix in GSE268487!
    e268, m268 = cohorts["GSE268487"]["expr"], cohorts["GSE268487"]["meta"]
    pro = m268[m268["state"] == "Proliferating"].index
    qui = m268[m268["state"] == "Quiescent"].index
    sen = m268[m268["state"] == "Senescent"].index
    rows_268 = []
    for br, gl in branches.items():
        for g in gl:
            if g not in e268.index:
                continue
            sp = C.hedges_g(e268.loc[g, sen], e268.loc[g, pro])
            qp = C.hedges_g(e268.loc[g, qui], e268.loc[g, pro])
            sq = C.hedges_g(e268.loc[g, sen], e268.loc[g, qui])
            lfc_sq = float(e268.loc[g, sen].mean() - e268.loc[g, qui].mean())
            rows_268.append({"branch": br, "gene": g, "lfc_sen_vs_pro": float(e268.loc[g, sen].mean() - e268.loc[g, pro].mean()), "g_sen_vs_pro": sp["g"], "p_sen_vs_pro": sp["p"], "lfc_qui_vs_pro": float(e268.loc[g, qui].mean() - e268.loc[g, pro].mean()), "g_qui_vs_pro": qp["g"], "p_qui_vs_pro": qp["p"], "lfc_sen_vs_qui": lfc_sq, "g_sen_vs_qui": sq["g"], "p_sen_vs_qui": sq["p"]})
    df_268 = pd.DataFrame(rows_268)
    df_268["q_sen_vs_qui"] = C.bh_fdr(df_268["p_sen_vs_qui"])
    df_268.to_csv(sdir / "108CvF_GSE268487_direct_counts_polyamine.csv", index=False)

    # Phase 2: Separate unpooled conditions in GSE262856 + Fibroblast ageing in GSE113957 & GSE226189
    e262, m262 = cohorts["GSE262856"]["expr"], cohorts["GSE262856"]["meta"]
    pdl30 = m262[m262["condition"] == "PDL30"].index
    ctx_rows = []
    for cond in sorted(m262["condition"].unique()):
        if cond == "PDL30":
            continue
        c_idx = m262[m262["condition"] == cond].index
        if len(c_idx) < 2:
            continue
        for br in ("Synthesis", "Degradation", "Regulation", "Hypusination"):
            sc = C.score_module_z(e262, branches[br])
            h = C.hedges_g(sc.loc[c_idx], sc.loc[pdl30])
            ctx_rows.append({"cohort": "GSE262856", "context": f"{cond}_vs_PDL30", "branch": br, "effect": h["g"], "p": h["p"], "metric": "Hedges_g"})

    for cname in ("GSE113957", "GSE226189"):
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        h = m[(~m["is_progeria"]) & m["age"].notna()] if "is_progeria" in m.columns else m[m["age"].notna()]
        for br in ("Synthesis", "Degradation", "Regulation", "Hypusination"):
            sc = C.score_module_z(e, branches[br]).loc[h.index]
            r, p = stats.spearmanr(h["age"], sc)
            ctx_rows.append({"cohort": cname, "context": "Chronological_Age", "branch": br, "effect": float(r), "p": float(p), "metric": "Spearman_r"})

    df_ctx = pd.DataFrame(ctx_rows)
    df_ctx["q_fdr"] = C.bh_fdr(df_ctx["p"])
    df_ctx.to_csv(sdir / "108CvF_polyamine_branch_cross_context.csv", index=False)
    return {
        "gse268487_direct_sen_vs_qui_top": df_268.sort_values("p_sen_vs_qui").head(8)[["branch", "gene", "lfc_sen_vs_qui", "g_sen_vs_qui", "p_sen_vs_qui", "q_sen_vs_qui"]].to_dict("records"),
        "cross_context_branches": df_ctx.to_dict("records"),
    }


# ==============================================================================
# 108CvG: HYPUSINATION-TRANSLATION-AUTOPHAGY COUPLING (WITH RIBO-SEQ GSE42509)
# ==============================================================================
def run_108CvG(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvG_Hypusination_Translation"
    sdir.mkdir(parents=True, exist_ok=True)
    mods_g = {
        "Hypusination": ["DHPS", "DOHH", "EIF5A"],
        "Lysosomal_TFEB": ["TFEB", "TFE3"],
        "Autophagy_Init": ["ULK1", "BECN1", "ATG13"],
        "Autophagosome": ["ATG5", "ATG7", "MAP1LC3B"],
        "Lysosome": ["LAMP1", "LAMP2", "CTSD"],
    }

    # 1. Partial correlations in GSE113957 & GSE226189 (adjusted for Age + Proliferation)
    pcorr_rows = []
    for cname in ("GSE113957", "GSE226189"):
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        h = m[(~m["is_progeria"]) & m["age"].notna()] if "is_progeria" in m.columns else m[m["age"].notna()]
        z_hyp = C.score_module_z(e, mods_g["Hypusination"]).loc[h.index].to_numpy(float)
        z_cc = C.score_module_z(e, C.MODULES_30["A27_Cellular_Proliferation"]).loc[h.index].to_numpy(float)
        age = h["age"].to_numpy(float)
        X_cov = np.column_stack([np.ones(len(h)), age, z_cc])
        rx = z_hyp - X_cov @ np.linalg.lstsq(X_cov, z_hyp, rcond=None)[0]
        for tgt in ("Lysosomal_TFEB", "Autophagy_Init", "Autophagosome", "Lysosome"):
            z_t = C.score_module_z(e, mods_g[tgt]).loc[h.index].to_numpy(float)
            r_raw, p_raw = stats.pearsonr(z_hyp, z_t)
            ry = z_t - X_cov @ np.linalg.lstsq(X_cov, z_t, rcond=None)[0]
            r_adj, p_adj = stats.pearsonr(rx, ry)
            pcorr_rows.append({"cohort": cname, "n": len(h), "target_module": tgt, "r_raw": float(r_raw), "p_raw": float(p_raw), "r_adj_age_cc": float(r_adj), "p_adj_age_cc": float(p_adj)})
    df_pc = pd.DataFrame(pcorr_rows)
    df_pc["q_adj"] = C.bh_fdr(df_pc["p_adj_age_cc"])
    df_pc.to_csv(sdir / "108CvG_hypusination_autophagy_partial_corr.csv", index=False)

    # 2. Paired RNA-seq & Ribosome Profiling Translational Efficiency (GSE42509)
    rna, rp = cohorts["GSE42509"]["rna"], cohorts["GSE42509"]["rp"]
    te_rows = []
    for mod, gl in mods_g.items():
        for g in gl:
            if g in rna.index and g in rp.index:
                # States: C12/C3 (proliferating), Q (quiescent), preS, S (senescent)
                pro_rna = float(rna.loc[g, ["C12.rna", "C3.rna"]].mean())
                pro_rp = float(rp.loc[g, ["C12.rp", "C3.rp"]].mean())
                q_rna, q_rp = float(rna.loc[g, "Q.rna"]), float(rp.loc[g, "Q.rp"])
                s_rna, s_rp = float(rna.loc[g, "S.rna"]), float(rp.loc[g, "S.rp"])
                te_rows.append({
                    "module": mod, "gene": g,
                    "dRNA_S_vs_Pro": s_rna - pro_rna, "dRP_S_vs_Pro": s_rp - pro_rp, "dTE_S_vs_Pro": (s_rp - s_rna) - (pro_rp - pro_rna),
                    "dRNA_S_vs_Q": s_rna - q_rna, "dRP_S_vs_Q": s_rp - q_rp, "dTE_S_vs_Q": (s_rp - s_rna) - (q_rp - q_rna),
                })
    df_te = pd.DataFrame(te_rows)
    df_te.to_csv(sdir / "108CvG_GSE42509_riboseq_TE.csv", index=False)
    return {"partial_correlations": df_pc.to_dict("records"), "riboseq_TE_summary": df_te.groupby("module")[["dRNA_S_vs_Q", "dRP_S_vs_Q", "dTE_S_vs_Q"]].mean().reset_index().to_dict("records")}


# ==============================================================================
# 108CvH: DISSECTING THE NAD+ TRANSCRIPTIONAL PARADOX
# ==============================================================================
def run_108CvH(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvH_NAD_Expression"
    sdir.mkdir(parents=True, exist_ok=True)
    nad_sub = {
        "Salvage": ["NAMPT", "NMNAT1", "NMNAT2", "NMNAT3"],
        "NR_Kinase": ["NMRK1", "NMRK2"],
        "DeNovo": ["KYNU", "QPRT", "NADSYN1"],
        "Transport_SLC25A51": ["SLC25A51"],
        "PARP_Cons": ["PARP1", "PARP2"],
        "Ectoenzyme_Cons": ["CD38", "BST1"],
        "Sirtuins": ["SIRT1", "SIRT2", "SIRT3", "SIRT4", "SIRT5", "SIRT6", "SIRT7"],
    }
    rows = []
    # Fibroblasts: GSE113957, GSE226189
    for cname in ("GSE113957", "GSE226189"):
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        h = m[(~m["is_progeria"]) & m["age"].notna()] if "is_progeria" in m.columns else m[m["age"].notna()]
        for subn, gl in nad_sub.items():
            sc = C.score_module_z(e, gl).loc[h.index]
            r, p = stats.spearmanr(h["age"], sc)
            rows.append({"cohort": cname, "context": "Age", "submodule": subn, "effect": float(r), "p": float(p), "metric": "Spearman_r"})
        nb = C.score_module_z(e, C.MODULES_12["M05_NAD_Biosynthesis"]).loc[h.index] - C.score_module_z(e, C.MODULES_12["M06_NAD_Consumption"]).loc[h.index]
        r, p = stats.spearmanr(h["age"], nb)
        rows.append({"cohort": cname, "context": "Age", "submodule": "NAD_Balance_M05_minus_M06", "effect": float(r), "p": float(p), "metric": "Spearman_r"})

    # Direct sample-level GSE268487 Sen vs Qui
    e268, m268 = cohorts["GSE268487"]["expr"], cohorts["GSE268487"]["meta"]
    sen = m268[m268["state"] == "Senescent"].index; qui = m268[m268["state"] == "Quiescent"].index
    for subn, gl in nad_sub.items():
        sc = C.score_module_z(e268, gl)
        h = C.hedges_g(sc.loc[sen], sc.loc[qui])
        rows.append({"cohort": "GSE268487_Direct", "context": "Sen_vs_Qui", "submodule": subn, "effect": h["g"], "p": h["p"], "metric": "Hedges_g"})

    # Muscle Frailty GSE117525
    e117, m117 = cohorts["GSE117525"]["expr"], cohorts["GSE117525"]["meta"]
    gy = m117[m117["group"].str.contains("Young", case=False, na=False)].index
    gfr = m117[m117["group"].str.contains("Frail", case=False, na=False) & m117["group"].str.contains("baseline", case=False, na=False)].index
    for subn, gl in nad_sub.items():
        sc = C.score_module_z(e117, gl)
        h = C.hedges_g(sc.loc[gfr], sc.loc[gy])
        rows.append({"cohort": "GSE117525", "context": "Frail_vs_Young", "submodule": subn, "effect": h["g"], "p": h["p"], "metric": "Hedges_g"})

    df = pd.DataFrame(rows)
    df["q_fdr"] = C.bh_fdr(df["p"])
    df.to_csv(sdir / "108CvH_NAD_submodules_cross_cohort.csv", index=False)

    # Leave-one-gene-out sensitivity in GSE113957 & GSE226189
    logo_rows = []
    for cname in ("GSE113957", "GSE226189"):
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        h = m[(~m["is_progeria"]) & m["age"].notna()] if "is_progeria" in m.columns else m[m["age"].notna()]
        m05, m06 = C.MODULES_12["M05_NAD_Biosynthesis"], C.MODULES_12["M06_NAD_Consumption"]
        for drop_g in m05 + m06:
            nb = C.score_module_z(e, [g for g in m05 if g != drop_g]).loc[h.index] - C.score_module_z(e, [g for g in m06 if g != drop_g]).loc[h.index]
            r, p = stats.spearmanr(h["age"], nb)
            logo_rows.append({"cohort": cname, "dropped_gene": drop_g, "r_age": float(r), "p_age": float(p)})
    df_logo = pd.DataFrame(logo_rows)
    df_logo.to_csv(sdir / "108CvH_NAD_leave_one_gene_out.csv", index=False)
    return {
        "metabolomics_note": "Transcriptional proxy study only; direct NAD+/NADH metabolomics not staged (bot_MISS[DIRECT_NAD_METABOLOMICS]).",
        "key_submodules": df[df["q_fdr"] < 0.05].to_dict("records"),
    }


# ==============================================================================
# 108CvI: RELATIVE PRESERVATION OF MITOCHONDRIAL RNA MAINTENANCE
# ==============================================================================
def run_108CvI(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvI_MitoRNA_Preservation"
    sdir.mkdir(parents=True, exist_ok=True)
    rows = []
    for cname in ("GSE113957", "GSE226189", "GSE117525", "GSE167186"):
        e, m = cohorts[cname]["expr"], cohorts[cname]["meta"]
        if cname == "GSE113957":
            h = m[(~m["is_progeria"]) & m["age"].notna()]
        elif cname == "GSE117525":
            h = m[m["group"].str.contains("baseline", case=False, na=False) & m["age"].notna()]
        else:
            h = m[m["age"].notna()]
        y = C.score_module_z(e, C.MODULES_30["A15_MitoRNA_Maintenance"]).loc[h.index].to_numpy(float)
        ox = C.score_module_z(e, C.MODULES_30["A16_OXPHOS"]).loc[h.index].to_numpy(float)
        mrib = C.score_module_z(e, C.PROTEIN_COMPLEXES_15["Mito_Ribosome"]).loc[h.index].to_numpy(float)
        cc = C.score_module_z(e, C.MODULES_30["A27_Cellular_Proliferation"]).loc[h.index].to_numpy(float)
        age = h["age"].to_numpy(float)
        age_per10 = age / 10.0  # per decade for clean standardized interpretation
        sex = np.array([1.0 if str(x).upper().startswith("M") else 0.0 for x in h["sex"]]) if "sex" in h.columns else np.zeros(len(h))

        m1 = C.ols_fit(y, np.column_stack([np.ones(len(h)), age_per10]), ["Int", "Age_10y"])
        m2 = C.ols_fit(y, np.column_stack([np.ones(len(h)), age_per10, ox]), ["Int", "Age_10y", "OXPHOS"])
        m3 = C.ols_fit(y, np.column_stack([np.ones(len(h)), age_per10, ox, cc, sex]), ["Int", "Age_10y", "OXPHOS", "Prolif", "Sex"])
        m4 = C.ols_fit(y, np.column_stack([np.ones(len(h)), age_per10, mrib]), ["Int", "Age_10y", "MitoRibo"])
        for mname, fit in [("M1_Unadjusted", m1), ("M2_OXPHOS_Adj", m2), ("M3_OXPHOS_CC_Sex_Adj", m3), ("M4_MitoRibo_Adj", m4)]:
            c = fit["coefs"]["Age_10y"]
            rows.append({"cohort": cname, "n": fit["n"], "model": mname, "beta_per_10yr": c["beta"], "se": c["se"], "ci_lo": c["ci_lo"], "ci_hi": c["ci_hi"], "p": c["p"], "r2": fit["r2"]})
    df = pd.DataFrame(rows)
    df.to_csv(sdir / "108CvI_mitoRNA_nested_models.csv", index=False)
    return {"nested_models": df.to_dict("records")}


# ==============================================================================
# 108CvJ: DNA REPAIR ALLOCATION IN NORMAL AGEING & HGPS PROGERIA
# ==============================================================================
def run_108CvJ(cohorts: Dict[str, Any]) -> Dict[str, Any]:
    sdir = C.BASE / "108CvJ_DNA_Repair_Ageing"
    sdir.mkdir(parents=True, exist_ok=True)
    mods_j = ["A01_Homologous_Recombination", "A02_Base_Excision_Repair", "A03_Mismatch_Repair", "A04_Replication_Machinery", "A05_DNA_Damage_Signaling", "A06_Chromosome_Structure", "A07_Telomere_Maintenance"]

    rows = []
    # GSE113957 (All healthy, Adult >=20y, CC-adjusted, and HGPS divergence vs age-matched <=15y)
    e113, m113 = cohorts["GSE113957"]["expr"], cohorts["GSE113957"]["meta"]
    h113 = m113[(~m113["is_progeria"]) & m113["age"].notna()]
    ad113 = h113[h113["age"] >= 20]
    kids113 = h113[h113["age"] <= 15]
    hgps113 = m113[m113["is_progeria"]]
    cc113 = C.score_module_z(e113, C.MODULES_30["A27_Cellular_Proliferation"])

    e226, m226 = cohorts["GSE226189"]["expr"], cohorts["GSE226189"]["meta"]
    h226 = m226[m226["age"].notna()]
    cc226 = C.score_module_z(e226, C.MODULES_30["A27_Cellular_Proliferation"])

    e307, m307 = cohorts["GSE307377"]["expr"], cohorts["GSE307377"]["meta"]

    for mn in mods_j:
        s113 = C.score_module_z(e113, C.MODULES_30[mn])
        r_all, p_all = stats.spearmanr(h113["age"], s113.loc[h113.index])
        r_ad, p_ad = stats.spearmanr(ad113["age"], s113.loc[ad113.index])
        fit_cc = C.ols_fit(s113.loc[h113.index].to_numpy(float), np.column_stack([np.ones(len(h113)), h113["age"].to_numpy(float) / 10.0, cc113.loc[h113.index].to_numpy(float)]), ["Int", "Age_10y", "CC"])
        hg_div = C.hedges_g(s113.loc[hgps113.index], s113.loc[kids113.index])

        s226 = C.score_module_z(e226, C.MODULES_30[mn])
        r_226, p_226 = stats.spearmanr(h226["age"], s226.loc[h226.index])
        fit_226_cc = C.ols_fit(s226.loc[h226.index].to_numpy(float), np.column_stack([np.ones(len(h226)), h226["age"].to_numpy(float) / 10.0, cc226.loc[h226.index].to_numpy(float)]), ["Int", "Age_10y", "CC"])

        s307 = C.score_module_z(e307, C.MODULES_30[mn])
        hg_307 = C.hedges_g(s307.loc[m307["group"] == "Old"], s307.loc[m307["group"] == "Young"])

        rows.append({
            "pathway": mn,
            "gse113957_r_all": float(r_all), "gse113957_p_all": float(p_all),
            "gse113957_r_adult20": float(r_ad), "gse113957_p_adult20": float(p_ad),
            "gse113957_cc_adj_beta10y": fit_cc["coefs"]["Age_10y"]["beta"], "gse113957_cc_adj_p": fit_cc["coefs"]["Age_10y"]["p"],
            "hgps_vs_ageMatchedKids_g": hg_div["g"], "hgps_vs_kids_p": hg_div["p"],
            "gse226189_r_age": float(r_226), "gse226189_p_age": float(p_226),
            "gse226189_cc_adj_beta10y": fit_226_cc["coefs"]["Age_10y"]["beta"], "gse226189_cc_adj_p": fit_226_cc["coefs"]["Age_10y"]["p"],
            "gse307377_old_vs_young_g": hg_307["g"], "gse307377_p": hg_307["p"],
        })
    df = pd.DataFrame(rows)
    df["q_gse113957"] = C.bh_fdr(df["gse113957_p_all"])
    df["q_gse226189"] = C.bh_fdr(df["gse226189_p_age"])
    df.to_csv(sdir / "108CvJ_DNA_repair_3cohort_replication.csv", index=False)

    # Direct pathway selectivity test: (A01_HR - A05_DDR) and (A02_BER - A05_DDR) vs Age
    sel_rows = []
    for cname, e, h in [("GSE113957", e113, h113), ("GSE226189", e226, h226)]:
        s_ddr = C.score_module_z(e, C.MODULES_30["A05_DNA_Damage_Signaling"]).loc[h.index]
        for p_cmp in ("A01_Homologous_Recombination", "A02_Base_Excision_Repair", "A04_Replication_Machinery"):
            diff = C.score_module_z(e, C.MODULES_30[p_cmp]).loc[h.index] - s_ddr
            r, p = stats.spearmanr(h["age"], diff)
            sel_rows.append({"cohort": cname, "contrast": f"{p_cmp}_minus_A05_DDR", "spearman_r": float(r), "p": float(p)})
    df_sel = pd.DataFrame(sel_rows)
    df_sel.to_csv(sdir / "108CvJ_pathway_selectivity_tests.csv", index=False)
    return {"replication_table": df.to_dict("records"), "selectivity_tests": df_sel.to_dict("records")}


def main():
    cohorts = C.load_all_cohorts()
    out = {}
    for name, fn in [
        ("108CvA", lambda: run_108CvA(cohorts)),
        ("108CvB", lambda: run_108CvB(cohorts)),
        ("108CvC", lambda: run_108CvC(cohorts)),
        ("108CvD", lambda: run_108CvD(cohorts)),
        ("108CvE", lambda: run_108CvE()),
        ("108CvF", lambda: run_108CvF(cohorts)),
        ("108CvG", lambda: run_108CvG(cohorts)),
        ("108CvH", lambda: run_108CvH(cohorts)),
        ("108CvI", lambda: run_108CvI(cohorts)),
        ("108CvJ", lambda: run_108CvJ(cohorts)),
    ]:
        out[name] = fn()
        print(f"[DONE] {name}", flush=True)
    (C.BASE / "part1_summary.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
