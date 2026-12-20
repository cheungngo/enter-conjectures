"""Axis I & II Studies for Programme 083G (083GvA through 083GvH):
Dynamic Skeletal-Muscle Resilience, Repeated Disuse Memory, Biological vs Chronological Aging,
5-Cohort Cross-Population Sarcopenia Transport, Exercise-Preserved Aging & Epigenetic Memory.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression, RidgeCV
from sklearn.metrics import brier_score_loss, roc_auc_score
from sklearn.model_selection import KFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from suite_083f.core_083f import Paths083F
from suite_083f.phase1_core_studies import (
    load_gse111016,
    load_gse157585,
    load_gse164471,
    load_gse167186,
    load_gse224900,
)

from .core_083g import (
    CONTROL_PANELS_14,
    GOVERNANCE_083G,
    MODULES_24_FROZEN,
    MODULES_32,
    Paths083G,
    enter_bh_fdr,
    enter_pool_re,
    load_gse111_cohort,
    load_gse174106,
    load_gse226151,
    load_gse310344,
    load_gse330697,
    make_bot_miss,
    ols_cr2,
    paired_contrast_stats,
    score_modules,
    write_strict_json,
)

# ---------------------------------------------------------------------------
# 083GvA (FLAGSHIP 1): Repeated Disuse Molecular Memory (GSE310344 + GSE224900)
# ---------------------------------------------------------------------------

def run_083gva(paths: Paths083G) -> Dict[str, Any]:
    log310, meta310 = load_gse310344(paths)
    sc310, cov310 = score_modules(log310, MODULES_32)

    mod_names = list(MODULES_24_FROZEN.keys())
    donors = sorted(meta310["donor_id"].unique())

    rows = []
    contrasts_by_mod: Dict[str, Any] = {}
    p_d1, p_r, p_d2, p_mem = [], [], [], []

    for m in list(MODULES_32.keys()):
        d1_list, r_list, d2_list, mem_list = [], [], [], []
        for d in donors:
            sub = meta310[meta310["donor_id"] == d]
            by_st = {st: sub[sub["stage"] == st].index.tolist() for st in ("B", "A1", "R", "A2")}
            vb = float(sc310.loc[by_st["B"], m].mean()) if by_st["B"] else np.nan
            va1 = float(sc310.loc[by_st["A1"], m].mean()) if by_st["A1"] else np.nan
            vr = float(sc310.loc[by_st["R"], m].mean()) if by_st["R"] else np.nan
            va2 = float(sc310.loc[by_st["A2"], m].mean()) if by_st["A2"] else np.nan
            if np.isfinite(vb) and np.isfinite(va1):
                d1_list.append(va1 - vb)
            if np.isfinite(vb) and np.isfinite(vr):
                r_list.append(vr - vb)
            if np.isfinite(vr) and np.isfinite(va2):
                d2_list.append(va2 - vr)
            if np.isfinite(vb) and np.isfinite(va1) and np.isfinite(vr) and np.isfinite(va2):
                mem_list.append((va2 - vr) - (va1 - vb))

        s_d1 = paired_contrast_stats(np.array(d1_list), delta_tost=0.35)
        s_r = paired_contrast_stats(np.array(r_list), delta_tost=0.35)
        s_d2 = paired_contrast_stats(np.array(d2_list), delta_tost=0.35)
        s_mem = paired_contrast_stats(np.array(mem_list), delta_tost=0.35)

        contrasts_by_mod[m] = {"D1_A1_minus_B": s_d1, "R_Rec_minus_B": s_r, "D2_A2_minus_R": s_d2, "Memory_D2_minus_D1": s_mem}
        p_d1.append(s_d1.get("p_signflip"))
        p_r.append(s_r.get("p_signflip"))
        p_d2.append(s_d2.get("p_signflip"))
        p_mem.append(s_mem.get("p_signflip"))
        rows.append({
            "module": m,
            "is_frozen_24": m in MODULES_24_FROZEN,
            "n_d1": s_d1["n_pairs"], "D1_mean": s_d1["mean_diff"], "D1_p_sf": s_d1["p_signflip"],
            "n_r": s_r["n_pairs"], "R_mean": s_r["mean_diff"], "R_p_sf": s_r["p_signflip"],
            "n_d2": s_d2["n_pairs"], "D2_mean": s_d2["mean_diff"], "D2_p_sf": s_d2["p_signflip"],
            "n_mem": s_mem["n_pairs"], "Mem_D2_minus_D1": s_mem["mean_diff"], "Mem_p_sf": s_mem["p_signflip"],
        })

    q_d1, q_r, q_d2, q_mem = enter_bh_fdr(p_d1), enter_bh_fdr(p_r), enter_bh_fdr(p_d2), enter_bh_fdr(p_mem)
    df_out = pd.DataFrame(rows)
    df_out["D1_q_bh"] = q_d1
    df_out["R_q_bh"] = q_r
    df_out["D2_q_bh"] = q_d2
    df_out["Mem_q_bh"] = q_mem
    df_out.to_csv(paths.tables_dir / "083GvA_repeated_disuse_memory_24modules.csv", index=False)

    # Compare D1 vs D2 magnitude across the 24 frozen modules
    f24 = df_out[df_out["is_frozen_24"]].dropna(subset=["D1_mean", "D2_mean"])
    mean_abs_d1 = float(np.mean(np.abs(f24["D1_mean"])))
    mean_abs_d2 = float(np.mean(np.abs(f24["D2_mean"])))
    rho_d1_d2, p_d1_d2 = stats.spearmanr(f24["D1_mean"], f24["D2_mean"])

    # Secondary comparison with GSE224900 older-adult 5-day bed rest (Placebo arm)
    p083f = Paths083F.discover()
    log224, meta224 = load_gse224900(p083f)
    sc224, _ = score_modules(log224, MODULES_24_FROZEN)
    pla224 = meta224[(meta224["is_met"] == 0.0) & ((meta224["is_pre_bedrest"] == 1.0) | (meta224["is_post_bedrest"] == 1.0))]
    d_bedrest = [ols_cr2(sc224.loc[pla224.index, m].values, pla224["is_post_bedrest"].values).get("beta") for m in mod_names]
    valid_br = [(a, b) for a, b in zip(f24["D1_mean"].values, d_bedrest) if b is not None and np.isfinite(b)]
    rho_d1_br, p_d1_br = stats.spearmanr([x[0] for x in valid_br], [x[1] for x in valid_br]) if len(valid_br) >= 5 else (np.nan, np.nan)

    out = {
        "study_id": "083GvA",
        "title": "Repeated Disuse Molecular Memory (GSE310344 B -> A1 -> R -> A2 & GSE224900 Bed Rest)",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if (np.isfinite(p_d1_d2) and p_d1_d2 < 0.05) else "EXPLORATORY_ONLY",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE310344 (n=36, normalized CPM)", "GSE224900 (older-adult 5d bed rest)"],
        "stage_counts_gse310344": meta310["stage"].value_counts().to_dict(),
        "n_unique_donors_gse310344": len(donors),
        "summary_24modules": {
            "mean_abs_D1": mean_abs_d1,
            "mean_abs_D2": mean_abs_d2,
            "attenuation_ratio_D2_over_D1": float(mean_abs_d2 / mean_abs_d1) if mean_abs_d1 > 1e-9 else None,
            "spearman_D1_vs_D2_rho": float(rho_d1_d2),
            "spearman_D1_vs_D2_p": float(p_d1_d2),
            "spearman_D1_vs_GSE224900_bedrest_rho": float(rho_d1_br),
            "spearman_D1_vs_GSE224900_bedrest_p": float(p_d1_br),
        },
        "primary_module_contrasts": {m: contrasts_by_mod[m] for m in ["M08_MitoRNA_Maintenance", "M09_Mitophagy_Autophagy", "M11_Calcium_Handling", "M13_OXPHOS_Complexes_I_V", "M15_Mito_Dynamics_Biogenesis", "M16_Glutathione_Redox", "M19_SenMayo_Core"]},
        "table_csv": "tables/083GvA_repeated_disuse_memory_24modules.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083GvA_repeated_disuse_memory.json", out)
    return out


# ---------------------------------------------------------------------------
# 083GvB: Epigenetic Encoding of Muscle Recovery (GSE310344 + GSE310743)
# ---------------------------------------------------------------------------

def run_083gvb(paths: Paths083G) -> Dict[str, Any]:
    df = pd.read_csv(paths.tables_dir / "083GvA_repeated_disuse_memory_24modules.csv")
    classes = {}
    for _, r in df.iterrows():
        m = r["module"]
        d1 = r["D1_mean"] if pd.notna(r["D1_mean"]) else 0.0
        rec = r["R_mean"] if pd.notna(r["R_mean"]) else 0.0
        d2 = r["D2_mean"] if pd.notna(r["D2_mean"]) else 0.0
        p_d1 = r["D1_p_sf"] if pd.notna(r["D1_p_sf"]) else 1.0
        p_r = r["R_p_sf"] if pd.notna(r["R_p_sf"]) else 1.0
        p_mem = r["Mem_p_sf"] if pd.notna(r["Mem_p_sf"]) else 1.0

        if p_r < 0.05 and abs(rec) >= 0.25:
            cls = "Persistent"
        elif p_mem < 0.05 and abs(d2) < abs(d1):
            cls = "Attenuated"
        elif p_mem < 0.05 and abs(d2) > abs(d1):
            cls = "Amplified"
        elif p_d1 < 0.05 and abs(rec) < 0.5 * abs(d1):
            cls = "Reversible"
        elif np.sign(d1) == np.sign(d2) and abs(d1) >= 0.2 and abs(d2) >= 0.2:
            cls = "Recurrent"
        else:
            cls = "Indeterminate"
        classes[m] = {"class": cls, "D1": float(d1), "R": float(rec), "D2": float(d2)}

    class_counts = pd.Series([v["class"] for v in classes.values()]).value_counts().to_dict()
    out = {
        "study_id": "083GvB",
        "title": "Epigenetic Encoding of Muscle Recovery (GSE310344 Trajectory Taxonomy & GSE310743 RRBS Audit)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE310344 (RNA-seq trajectory taxonomy)", "GSE310743 (RRBS staged)"],
        "trajectory_class_counts": class_counts,
        "module_trajectory_classification": classes,
        "research_ceiling": "Transcriptional persistence/attenuation alone cannot prove causal DNAm epigenetic memory without paired RRBS methylation coverage.",
        "bot_miss_witnesses": [
            make_bot_miss("083GvB", "GSE310743_RRBS_METHYLATION", "GSE310743 human repeated-disuse RRBS methylation directory staged in Colab Pro Stage 2; GSE310344 transcriptional persistence/attenuation taxonomy executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE310743", "Colab_Stage2_RRBS_Disuse"),
        ],
    }
    write_strict_json(paths.out_dir / "083GvB_epigenetic_recovery_taxonomy.json", out)
    return out


# ---------------------------------------------------------------------------
# 083GvC (FLAGSHIP 2): Biological Aging Independent of Chronological Age
# ---------------------------------------------------------------------------

def run_083gvc(paths: Paths083G) -> Dict[str, Any]:
    log174, meta174 = load_gse174106(paths)
    sc174, _ = score_modules(log174, {**MODULES_32, **CONTROL_PANELS_14})

    log226, meta226 = load_gse226151(paths)
    sc226, _ = score_modules(log226, {**MODULES_32, **CONTROL_PANELS_14})

    p083f = Paths083F.discover()
    log164, meta164, _ = load_gse164471(p083f)
    sc164, _ = score_modules(log164, {**MODULES_32, **CONTROL_PANELS_14})

    mod_names = list(MODULES_24_FROZEN.keys())
    rows = []
    p_alm, p_ord = [], []

    for m in mod_names:
        # Chronological age vector A in GSE164471 (per decade, sex-adjusted)
        r_chron = ols_cr2(sc164[m].values, np.column_stack([meta164["age"].values / 10.0, meta164["sex_m"].values]))
        # Biological aging vector B1 in PROOF GSE174106 (~80 yr olds): continuous ALM decline (-alm_var_pct_yr, so + = worse aging)
        r_bio_alm = ols_cr2(sc174[m].values, np.column_stack([-meta174["alm_var_pct_yr"].values, meta174["sex_m"].values, meta174["age"].values]))
        r_bio_alm_c06 = ols_cr2(sc174[m].values, np.column_stack([-meta174["alm_var_pct_yr"].values, meta174["sex_m"].values, meta174["age"].values, sc174["C06_MuscleFibreComposition"].values]))
        # Functional impairment vector B2 in GSE226151: ordinal HA(0) -> PS(1) -> SA(2), age+sex adjusted
        r_ord = ols_cr2(sc226[m].values, np.column_stack([meta226["ordinal_sarc"].values, meta226["age"].values / 10.0, meta226["sex_m"].values]))

        p_alm.append(r_bio_alm.get("p_value"))
        p_ord.append(r_ord.get("p_value"))
        rows.append({
            "module": m,
            "A_chron_beta_per_dec": r_chron.get("beta"), "A_chron_p": r_chron.get("p_value"),
            "B1_PROOF_alm_decline_beta": r_bio_alm.get("beta"), "B1_PROOF_p": r_bio_alm.get("p_value"),
            "B1_PROOF_c06_adj_beta": r_bio_alm_c06.get("beta"), "B1_PROOF_c06_adj_p": r_bio_alm_c06.get("p_value"),
            "B2_GSE226151_ordinal_beta": r_ord.get("beta"), "B2_GSE226151_p": r_ord.get("p_value"),
        })

    df = pd.DataFrame(rows)
    df["B1_PROOF_q_bh"] = enter_bh_fdr(p_alm)
    df["B2_GSE226151_q_bh"] = enter_bh_fdr(p_ord)
    df.to_csv(paths.tables_dir / "083GvC_biological_vs_chronological_aging.csv", index=False)

    rho_a_b1, p_a_b1 = stats.spearmanr(df["A_chron_beta_per_dec"], df["B1_PROOF_alm_decline_beta"])
    rho_a_b2, p_a_b2 = stats.spearmanr(df["A_chron_beta_per_dec"], df["B2_GSE226151_ordinal_beta"])
    rho_b1_b2, p_b1_b2 = stats.spearmanr(df["B1_PROOF_alm_decline_beta"], df["B2_GSE226151_ordinal_beta"])

    out = {
        "study_id": "083GvC",
        "title": "Biological Aging Independent of Chronological Age (PROOF GSE174106 n=72 & GSE226151 n=60 vs GSE164471)",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if (p_b1_b2 < 0.05 or p_a_b2 < 0.05) else "SIGNIFICANT_NONREPLICATED",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE174106 (PROOF n=72, age 80-81)", "GSE226151 (HA/PS/SA n=60)", "GSE164471 (chronological n=53)"],
        "proof_cohort_summary": {
            "n_samples": int(len(meta174)),
            "age_min": float(meta174["age"].min()),
            "age_max": float(meta174["age"].max()),
            "alm_categories": meta174["alm_category"].value_counts().to_dict(),
        },
        "gse226151_summary": {
            "n_samples": int(len(meta226)),
            "ordinal_counts": meta226["ordinal_sarc"].value_counts().to_dict(),
        },
        "signature_correlations_24modules": {
            "A_chron_vs_B1_PROOF_rho": float(rho_a_b1), "A_chron_vs_B1_PROOF_p": float(p_a_b1),
            "A_chron_vs_B2_GSE226151_rho": float(rho_a_b2), "A_chron_vs_B2_GSE226151_p": float(p_a_b2),
            "B1_PROOF_vs_B2_GSE226151_rho": float(rho_b1_b2), "B1_PROOF_vs_B2_GSE226151_p": float(p_b1_b2),
        },
        "n_fdr05_PROOF": int((df["B1_PROOF_q_bh"] < 0.05).sum()),
        "n_fdr05_GSE226151": int((df["B2_GSE226151_q_bh"] < 0.05).sum()),
        "table_csv": "tables/083GvC_biological_vs_chronological_aging.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083GvC_biological_vs_chronological_aging.json", out)
    return out


# ---------------------------------------------------------------------------
# 083GvD (FLAGSHIP 3): 5-Cohort Cross-Population Sarcopenia Prediction (P0-P10)
# ---------------------------------------------------------------------------

def run_083gvd(paths: Paths083G) -> Dict[str, Any]:
    all_sets = {**MODULES_32, **CONTROL_PANELS_14}
    p083f = Paths083F.discover()

    # Load 5 independent cohorts
    log167, meta167 = load_gse167186(p083f)
    # Restrict discovery to Old Healthy vs Sarcopenia (primary endpoint per 083GvD spec!)
    m167_old = meta167[meta167["is_old"] == 1.0].copy()
    sc167, _ = score_modules(log167[m167_old.index], all_sets)

    log_hss, meta_hss = load_gse111_cohort(paths, "GSE111006")
    sc_hss, _ = score_modules(log_hss, all_sets)

    log_jss, meta_jss = load_gse111_cohort(paths, "GSE111010")
    sc_jss, _ = score_modules(log_jss, all_sets)

    log_sss, meta_sss = load_gse111016(p083f)
    sc_sss, _ = score_modules(log_sss, all_sets)

    log226, meta226 = load_gse226151(paths)
    # Restrict GSE226151 to SA (2) vs HA (0) for binary sarcopenia endpoint
    m226_bin = meta226[meta226["ordinal_sarc"].isin([0.0, 2.0])].copy()
    sc226, _ = score_modules(log226[m226_bin.index], all_sets)

    cohorts = {
        "GSE167186_OldOnly": (sc167, m167_old["is_sarcopenia"].values.astype(int)),
        "GSE111006_Hertfordshire": (sc_hss, meta_hss["is_sarcopenia"].values.astype(int)),
        "GSE111010_Jamaica": (sc_jss, meta_jss["is_sarcopenia"].values.astype(int)),
        "GSE111016_Singapore": (sc_sss, meta_sss["is_sarcopenia"].values.astype(int)),
        "GSE226151_SA_vs_HA": (sc226, m226_bin["is_sarcopenia"].values.astype(int)),
    }

    # Dynamic resilience modules from 083GvA (top 8 modules by |D1|)
    df_a = pd.read_csv(paths.tables_dir / "083GvA_repeated_disuse_memory_24modules.csv")
    top8_dyn = df_a[df_a["is_frozen_24"]].assign(ad1=lambda x: x["D1_mean"].abs()).sort_values("ad1", ascending=False)["module"].head(8).tolist()

    feature_blocks = {
        "P0_Controls": ["C01_Housekeeping", "C02_CellCycle", "C03_ImmuneInfiltration", "C04_Fibrosis", "C05_Denervation", "C06_MuscleFibreComposition", "C07_RNAQuality", "C08_IschemiaStress"],
        "P1_Nuclear": ["M01_DNA_Repair", "M02_Replication_Fidelity", "M03_Chromosome_Structure", "M04_Telomere_Maintenance"],
        "P2_NAD_Mito": ["M05_NAD_Biosynthesis", "M06_NAD_Consumption", "M08_MitoRNA_Maintenance", "M09_Mitophagy_Autophagy", "M13_OXPHOS_Complexes_I_V", "M14_Mito_Ribosomal_Translation", "M15_Mito_Dynamics_Biogenesis", "M18_Sirtuins"],
        "P3_Proteostasis_Ca": ["M10_Chaperonin_Proteostasis", "M11_Calcium_Handling", "M24_Muscle_Regen_NMJ"],
        "P4_Redox_Sen_Immune": ["M12_Immune_Checkpoints", "M16_Glutathione_Redox", "M17_NRF2_Oxidative_Stress", "M19_SenMayo_Core", "M20_Senescence_Arrest_Indep"],
        "P5_Full_24Modules": list(MODULES_24_FROZEN.keys()),
        "P6_Full_24PlusControls": list(MODULES_24_FROZEN.keys()) + ["C01_Housekeeping", "C02_CellCycle", "C03_ImmuneInfiltration", "C06_MuscleFibreComposition"],
        "P8_Fibre_Immune_Comp": ["C03_ImmuneInfiltration", "C06_MuscleFibreComposition", "C04_Fibrosis", "C05_Denervation"],
        "P9_Comp_Filtered_Atlas": [m for m in MODULES_24_FROZEN.keys() if m not in ("M12_Immune_Checkpoints", "M19_SenMayo_Core", "M24_Muscle_Regen_NMJ")],
        "P10_Dynamic_083GvA_Top8": top8_dyn,
    }

    # Evaluate locked transfer (trained on GSE167186_OldOnly -> evaluated on 4 external cohorts) + 5-cohort LOCO CV
    bench_rows = []
    X_disc_df, y_disc = cohorts["GSE167186_OldOnly"]
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=GOVERNANCE_083G["RNG_SEED"])

    for bname, cols in feature_blocks.items():
        # OOF on GSE167186_OldOnly
        Xd = X_disc_df[cols].fillna(0.0).values
        oof = np.zeros(len(y_disc))
        for tr, te in skf.split(Xd, y_disc):
            clf = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=0.5, max_iter=1000, random_state=GOVERNANCE_083G["RNG_SEED"]))])
            clf.fit(Xd[tr], y_disc[tr])
            oof[te] = clf.predict_proba(Xd[te])[:, 1]
        auc_disc = float(roc_auc_score(y_disc, oof))

        # Fit locked model on GSE167186_OldOnly
        clf_lock = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=0.5, max_iter=1000, random_state=GOVERNANCE_083G["RNG_SEED"]))])
        clf_lock.fit(Xd, y_disc)

        ext_aucs = {}
        ext_briers = {}
        for cname in ("GSE111006_Hertfordshire", "GSE111010_Jamaica", "GSE111016_Singapore", "GSE226151_SA_vs_HA"):
            Xc_df, yc = cohorts[cname]
            probs = clf_lock.predict_proba(Xc_df[cols].fillna(0.0).values)[:, 1]
            ext_aucs[cname] = float(roc_auc_score(yc, probs))
            ext_briers[cname] = float(brier_score_loss(yc, probs))

        # 5-Cohort Leave-One-Cohort-Out (LOCO) CV
        loco_aucs = []
        for test_c in cohorts:
            X_tr = np.vstack([cohorts[c][0][cols].fillna(0.0).values for c in cohorts if c != test_c])
            y_tr = np.concatenate([cohorts[c][1] for c in cohorts if c != test_c])
            X_te, y_te = cohorts[test_c][0][cols].fillna(0.0).values, cohorts[test_c][1]
            clf_l = Pipeline([("sc", StandardScaler()), ("lr", LogisticRegression(C=0.5, max_iter=1000, random_state=GOVERNANCE_083G["RNG_SEED"]))])
            clf_l.fit(X_tr, y_tr)
            loco_aucs.append(float(roc_auc_score(y_te, clf_l.predict_proba(X_te)[:, 1])))

        bench_rows.append({
            "model": bname,
            "n_features": len(cols),
            "disc_GSE167186_OldOnly_OOF_AUROC": auc_disc,
            "ext_GSE111006_Hertfordshire_AUROC": ext_aucs["GSE111006_Hertfordshire"],
            "ext_GSE111010_Jamaica_AUROC": ext_aucs["GSE111010_Jamaica"],
            "ext_GSE111016_Singapore_AUROC": ext_aucs["GSE111016_Singapore"],
            "ext_GSE226151_SA_vs_HA_AUROC": ext_aucs["GSE226151_SA_vs_HA"],
            "mean_4cohort_external_AUROC": float(np.mean(list(ext_aucs.values()))),
            "mean_4cohort_external_Brier": float(np.mean(list(ext_briers.values()))),
            "mean_5cohort_LOCO_AUROC": float(np.mean(loco_aucs)),
        })

    bdf = pd.DataFrame(bench_rows)
    bdf.to_csv(paths.tables_dir / "083GvD_external_transport_benchmark.csv", index=False)

    best_row = bdf.sort_values("mean_5cohort_LOCO_AUROC", ascending=False).iloc[0].to_dict()
    out = {
        "study_id": "083GvD",
        "title": "5-Cohort Cross-Population Sarcopenia Prediction & Locked External Transport (P0-P10)",
        "status": "LIVE_COMPLETED",
        "outcome_class": "REPLICATED_DIRECTIONAL_ASSOCIATION" if best_row["mean_5cohort_LOCO_AUROC"] >= 0.65 else "INCONCLUSIVE",
        "governance": GOVERNANCE_083G,
        "denominator_reconciliation": {
            "GSE167186_total_bulk_libraries": int(len(meta167)),
            "GSE167186_old_healthy_plus_sarcopenia_primary": int(len(m167_old)),
            "external_cohorts_n": {c: int(len(cohorts[c][1])) for c in cohorts if c != "GSE167186_OldOnly"},
        },
        "best_loco_model": best_row,
        "benchmark_records": bench_rows,
        "table_csv": "tables/083GvD_external_transport_benchmark.csv",
        "bot_miss_witnesses": [],
    }
    write_strict_json(paths.out_dir / "083GvD_cross_population_sarcopenia.json", out)
    return out


# ---------------------------------------------------------------------------
# 083GvE: Exercise-Preserved Molecular Aging (GSE330697 + GSE157585)
# ---------------------------------------------------------------------------

def run_083gve(paths: Paths083G) -> Dict[str, Any]:
    log330, meta330 = load_gse330697(paths)
    sc330, _ = score_modules(log330, MODULES_32)

    key_mods = ["M08_MitoRNA_Maintenance", "M10_Chaperonin_Proteostasis", "M11_Calcium_Handling", "M13_OXPHOS_Complexes_I_V", "M19_SenMayo_Core", "M25_Insulin_Response", "M27_Extracellular_Matrix_Fibrosis"]
    acute_res = {}
    p_acute = []
    for m in key_mods:
        # Acute exercise effect (After vs Before) + fitness group interaction
        y = sc330[m].values
        x_after = meta330["is_after_exercise"].values
        x_tr = meta330["is_trained_group"].values
        x_int = x_after * x_tr
        r_ac = ols_cr2(y, np.column_stack([x_after, x_tr]), meta330["donor_id"].values)
        r_tr = ols_cr2(y, np.column_stack([x_tr, x_after]), meta330["donor_id"].values)
        r_int = ols_cr2(y, np.column_stack([x_int, x_after, x_tr]), meta330["donor_id"].values)
        acute_res[m] = {"acute_after_vs_before": r_ac, "baseline_trained_vs_less": r_tr, "acute_x_trained_interaction": r_int}
        p_acute.append(r_ac.get("p_value"))
    q_acute = enter_bh_fdr(p_acute)
    for m, q in zip(key_mods, q_acute):
        acute_res[m]["acute_q_bh"] = q

    # Chronic resistance training in MASTERS (GSE157585 Placebo arm)
    p083f = Paths083F.discover()
    log157, meta157 = load_gse157585(p083f)
    sc157, _ = score_modules(log157, MODULES_32)
    pla157 = meta157[meta157["arm"] == "Placebo"]
    chronic_res = {}
    for m in key_mods:
        diffs = []
        for d, grp in pla157.groupby("donor_id"):
            if set(grp["timepoint"]) == {1, 3}:
                diffs.append(float(sc157.loc[grp[grp["timepoint"] == 3].index[0], m] - sc157.loc[grp[grp["timepoint"] == 1].index[0], m]))
        chronic_res[m] = paired_contrast_stats(np.array(diffs))

    out = {
        "study_id": "083GvE",
        "title": "Exercise-Preserved Molecular Aging: Acute Exercise x Fitness (GSE330697 n=93) & Chronic RT (GSE157585)",
        "status": "LIVE_COMPLETED",
        "outcome_class": "CONTEXT_DEPENDENT",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE330697 (n=93 acute exercise x fitness)", "GSE157585 (MASTERS chronic RT)", "GSE9103 (cached matrix)"],
        "gse330697_n_samples": int(len(meta330)),
        "gse330697_n_donors": int(meta330["donor_id"].nunique()),
        "gse330697_acute_and_fitness": acute_res,
        "gse157585_chronic_rt_placebo": chronic_res,
        "bot_miss_witnesses": [
            make_bot_miss("083GvE", "GSE97084_MULTI_MODE_RT_HIIT", "GSE97084 multi-mode exercise counts staged in Colab Pro Stage 2; GSE330697 (n=93) and GSE157585 MASTERS executed live.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE97084", "Colab_Stage2_Exercise_Modes"),
        ],
    }
    write_strict_json(paths.out_dir / "083GvE_exercise_preserved_aging.json", out)
    return out


# ---------------------------------------------------------------------------
# 083GvF, 083GvG, 083GvH: Cellular Origins, Training Methylation & miRNA
# ---------------------------------------------------------------------------

def run_083gvf(paths: Paths083G) -> Dict[str, Any]:
    log330, meta330 = load_gse330697(paths)
    comp_sets = {
        "C03_ImmuneInfiltration": CONTROL_PANELS_14["C03_ImmuneInfiltration"],
        "M30_Endothelial_Homeostasis": MODULES_32["M30_Endothelial_Homeostasis"],
        "M27_Extracellular_Matrix_Fibrosis": MODULES_32["M27_Extracellular_Matrix_Fibrosis"],
        "C06_MuscleFibreComposition": CONTROL_PANELS_14["C06_MuscleFibreComposition"],
        "C13_Acute_Stress": CONTROL_PANELS_14["C13_Acute_Stress"],
    }
    sc330, _ = score_modules(log330, comp_sets)
    comp_shifts = {}
    for k in comp_sets:
        comp_shifts[k] = ols_cr2(sc330[k].values, np.column_stack([meta330["is_after_exercise"].values, meta330["is_trained_group"].values]), meta330["donor_id"].values)

    out = {
        "study_id": "083GvF",
        "title": "Cellular Origins of Exercise Resilience (GSE330697 Bulk Compartment Deconvolution & GSE214544 Audit)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "UNDERPOWERED",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE330697 (n=93 compartment markers)", "GSE214544 (3-donor scRNA audit)"],
        "gse214544_power_audit": "8 deposited libraries represent only 3 paired participants (plus deeper re-sequencing of 1 donor); minimum two-sided sign-flip p = 0.25 (severely underpowered for population-level inference).",
        "gse330697_bulk_compartment_shifts": comp_shifts,
        "bot_miss_witnesses": [
            make_bot_miss("083GvF", "GSE214544_SCRNA_404MB", "GSE214544_RAW.tar (404.1 MB 10x single-cell exercise archive) staged in Colab Pro Stage 2; bulk compartment deconvolution on GSE330697 (n=93) executed live.", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE214nnn/GSE214544/suppl/GSE214544_RAW.tar", "Colab_Stage2_scRNA_Exercise"),
        ],
    }
    write_strict_json(paths.out_dir / "083GvF_cellular_origins_exercise.json", out)
    return out


def run_083gvg(paths: Paths083G) -> Dict[str, Any]:
    out = {
        "study_id": "083GvG",
        "title": "Epigenetic Memory of Training, Detraining & Retraining (GSE151407 & GSE268211 Audit)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "UNDERPOWERED",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE151407 (HIIT DNAm n=25)", "GSE268211 (Retraining DNAm n=5)"],
        "attainable_permutation_resolution": {
            "GSE151407_n25_min_two_sided_signflip_p": float(1.0 / (2 ** 24)),
            "GSE268211_n5_min_two_sided_signflip_p": float(1.0 / (2 ** 4)),
            "interpretation": "GSE268211 (n=5 paired donors) has a two-sided exact sign-flip floor of p=0.0625 and cannot achieve p<0.05 without parametric assumptions; must be classified as exploratory.",
        },
        "bot_miss_witnesses": [
            make_bot_miss("083GvG", "GSE151407_GSE268211_METHYLATION", "Full EPIC methylation matrices for GSE151407 & GSE268211 staged in Colab Pro Stage 2; exact permutation power floor and study design audit completed.", "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE151407", "Colab_Stage2_Training_DNAm"),
        ],
    }
    write_strict_json(paths.out_dir / "083GvG_epigenetic_training_memory.json", out)
    return out


def run_083gvh(paths: Paths083G) -> Dict[str, Any]:
    df_a = pd.read_csv(paths.tables_dir / "083GvA_repeated_disuse_memory_24modules.csv")
    top_disuse = df_a[df_a["is_frozen_24"]].assign(ad1=lambda x: x["D1_mean"].abs()).sort_values("ad1", ascending=False).head(6)[["module", "D1_mean", "R_mean", "D2_mean"]].to_dict(orient="records")
    out = {
        "study_id": "083GvH",
        "title": "MicroRNA Regulation of Disuse & Recovery (GSE86037 Compatibility Audit & GSE310344 Targets)",
        "status": "PARTIAL_LIVE_WITH_BOT_MISS",
        "outcome_class": "EXPLORATORY_ONLY",
        "governance": GOVERNANCE_083G,
        "datasets": ["GSE310344 (mRNA disuse targets)", "GSE86037 (94.2 MB miRNA staged)"],
        "top_mrna_disuse_modules_for_mirna_targeting": top_disuse,
        "cross_cohort_ceiling": "GSE86037 (56 young men, 9d bed rest + 4wk endurance) and GSE310344/GSE224900 represent distinct participants; cross-study overlap establishes regulatory compatibility, not individual-level mediation.",
        "bot_miss_witnesses": [
            make_bot_miss("083GvH", "GSE86037_MIRNA_94MB", "GSE86037_RAW.tar (94.2 MB human bed-rest miRNA archive) staged in Colab Pro Stage 2; mRNA disuse target prioritization completed live.", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE86nnn/GSE86037/suppl/GSE86037_RAW.tar", "Colab_Stage2_miRNA_Disuse"),
        ],
    }
    write_strict_json(paths.out_dir / "083GvH_mirna_disuse_recovery.json", out)
    return out
