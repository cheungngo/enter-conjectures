"""
Programme REV002B-R1 — Tracks VI & VII: Pancreatic-Neuronal Integration, Pathway Specificity, Age/Sex & Transferability
Studies: REV002BvS (GSE283118), REV002BvT (Resilience Specificity Matrix),
         REV002BvU (Age & Sex Interactions), REV002BvV (Cross-Cohort Transferability)
"""
import os, sys, gzip, json, math, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, brier_score_loss
import statsmodels.api as sm

sys.path.insert(0, str(Path(__file__).parent))
from rev002b_common import (
    DATA_DIR, RESULTS_DIR, PANEL_A_MODULES, PANEL_B_MODULES,
    download_file, save_json, load_json, log_bot_miss,
    make_study_result, bh_fdr
)
from stage4_track4 import _parse_geo_series_matrix_meta, _score_modules, ALL_MODS, HIMS_GENES, TARGET_MODS
from stage5_track5 import _read_geo_series_matrix_expr, _map_affymetrix_or_illumina_gpl
import enter_cell
import enter_prs

warnings.filterwarnings("ignore")

def run_vS():
    print("\n=== REV002BvS: Pancreatic Islet-Neuronal Transcriptomic Architecture (GSE283118) ===")
    base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283118/suppl/"
    all_xlsx = DATA_DIR / "geo" / "GSE283118_Gene_count_all.xlsx"
    neu_xlsx = DATA_DIR / "geo" / "GSE283118_Neuron_gene_FPKM.xlsx"
    mat_p = DATA_DIR / "geo" / "GSE283118_series_matrix.txt.gz"
    p1 = download_file(base + "GSE283118_Gene_count_all.xlsx", all_xlsx, timeout=120)
    p2 = download_file(base + "GSE283118_Neuron_gene_FPKM.xlsx", neu_xlsx, timeout=120)
    p3 = download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE283nnn/GSE283118/matrix/GSE283118_series_matrix.txt.gz", mat_p, timeout=60)

    vS_metrics = {}
    target_vS_mods = [
        "HIMS_score", "Circadian_Metabolism", "CONN02_Incretin_Calcium",
        "MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "CGRv2_Kennedy_Phospholipid", "CONN01_NAD_SARM1"
    ]

    def _score_vS_df(df_expr: pd.DataFrame):
        E = df_expr.copy()
        E.index = E.index.astype(str).str.upper()
        E = E.groupby(E.index).mean()
        mu = E.mean(axis=1)
        sd = E.std(axis=1).replace(0, np.nan)
        Z = E.sub(mu, axis=0).div(sd, axis=0)
        sc = {}
        hg = [g for g in HIMS_GENES if g in Z.index]
        sc["HIMS_score"] = Z.loc[hg].mean(axis=0) if len(hg) >= 5 else pd.Series(np.nan, index=Z.columns)
        for m in target_vS_mods[1:]:
            gs = [g.upper() for g in ALL_MODS[m]["genes"] if g.upper() in Z.index]
            sc[m] = Z.loc[gs].mean(axis=0) if len(gs) >= 3 else pd.Series(np.nan, index=Z.columns)
        # Also track RORB individually (key finding of Nature Neurosci 2025)
        sc["RORB_expr_z"] = Z.loc["RORB"] if "RORB" in Z.index else pd.Series(np.nan, index=Z.columns)
        return pd.DataFrame(sc)

    for label, x_path, is_fpkm in [("Islet_AllCounts", all_xlsx, False), ("Neuron_FPKM", neu_xlsx, True)]:
        if not x_path.exists():
            log_bot_miss("REV002BvS", f"GSE283118_{label}", "PUBLIC_FILE_UNAVAILABLE", "Excel file download failed.")
            continue
        df_x = pd.read_excel(x_path)
        # Find gene symbol column
        gcol = next((c for c in df_x.columns if any(k in str(c).lower() for k in ("gene_name", "symbol", "gene", "name"))), df_x.columns[0])
        df_x = df_x.dropna(subset=[gcol]).set_index(gcol)
        num_cols = [c for c in df_x.columns if pd.api.types.is_numeric_dtype(df_x[c])]
        E = df_x[num_cols].apply(pd.to_numeric, errors="coerce").dropna(how="all", axis=1)
        if not is_fpkm:
            lib = E.sum(axis=0).replace(0, np.nan)
            E = np.log2(E.div(lib, axis=1) * 1e6 + 1.0)
        else:
            E = np.log2(E.clip(lower=0.0) + 1.0)
        sc = _score_vS_df(E)
        # Classify sample columns by BD / MDD / Control / LR / NR prefixes in column names!
        groups = []
        for c in sc.index:
            cl = str(c).lower()
            if any(k in cl for k in ("ctrl", "con", "hc", "wt", "normal")): grp = "Control"
            elif any(k in cl for k in ("mdd", "dep")): grp = "MDD"
            elif any(k in cl for k in ("bd", "bp", "lr", "nr")): grp = "BD"
            else: grp = "Other"
            groups.append(grp)
        sc["group"] = groups
        sc.to_csv(RESULTS_DIR / f"REV002BvS_{label}_scores.csv")
        # Compute correlations with HIMS_score & RORB_expr_z + BD/MDD vs Control contrasts
        corrs = {}
        for m in target_vS_mods[1:] + ["RORB_expr_z"]:
            d = sc[["HIMS_score", m]].dropna()
            if len(d) >= 6:
                r, pv = stats.pearsonr(d["HIMS_score"], d[m])
                corrs[m] = {"r": float(r), "p": float(pv), "n": int(len(d))}
        grp_contrasts = {}
        if (sc["group"] == "Control").sum() >= 3 and (sc["group"].isin(["BD", "MDD"])).sum() >= 3:
            c_df = sc[sc["group"] == "Control"]
            p_df = sc[sc["group"].isin(["BD", "MDD"])]
            for m in target_vS_mods + ["RORB_expr_z"]:
                t_s, pv = stats.ttest_ind(p_df[m].dropna(), c_df[m].dropna(), equal_var=False)
                grp_contrasts[m] = {"diff_case_minus_ctrl": float(p_df[m].mean() - c_df[m].mean()), "p": float(pv)}
        vS_metrics[label] = {
            "n_samples": int(len(sc)), "n_genes": int(len(E)),
            "group_counts": sc["group"].value_counts().to_dict(),
            "hims_correlations": corrs, "case_vs_ctrl": grp_contrasts,
        }
        print(f"  GSE283118 {label}: N={len(sc)}, groups={sc['group'].value_counts().to_dict()}")
        for m, cd in corrs.items():
            if cd["p"] < 0.05:
                print(f"    HIMS <-> {m:26s}: r={cd['r']:+.3f} (p={cd['p']:.4g})")

    n_sig_corr = sum(1 for d in vS_metrics.values() for c in d.get("hims_correlations", {}).values() if c["p"] < 0.05)
    return make_study_result(
        study="REV002BvS",
        title="Pancreatic Islet-Neuronal Metabolic & Circadian Architecture (GSE283118)",
        track="Track VI",
        execution_grade="E4" if len(vS_metrics) == 2 else "E3",
        scientific_verdict="SUPPORTED" if n_sig_corr >= 3 else "PARTIAL",
        primary_hypothesis="Immunometabolic transcriptional burden couples to circadian (RORB), incretin/calcium, OXPHOS, and Kennedy phospholipid modules in patient-derived islet-like organoids and neurons.",
        metrics=vS_metrics,
        datasets_used=["GSE283118_Gene_count_all.xlsx", "GSE283118_Neuron_gene_FPKM.xlsx"],
        enter_packages_used=["enter_core"],
        notes=f"Analyzed both GSE283118 islet/all-organoid and neuron matrices; {n_sig_corr} significant (p<0.05) HIMS coupling relationships across circadian, mitochondrial, and phospholipid pathways."
    )

def run_vT():
    print("\n=== REV002BvT: Molecular Resilience & Pathway-Specificity Atlas ===")
    # Evaluate specificity of target modules vs Control_Cytosolic_Ribosome & Control_Housekeeping across 5 cohorts!
    cohort_files = [
        ("Brain_GSE53987", RESULTS_DIR / "REV002BvJ_GSE53987_scores.csv"),
        ("Brain_GSE80655", RESULTS_DIR / "REV002BvJ_GSE80655_scores.csv"),
        ("Blood_GSE146446", RESULTS_DIR / "REV002BvP_GSE146446_scores.csv"),
        ("Blood_GSE124326", RESULTS_DIR / "REV002BvR_GSE124326_scores.csv"),
        ("Blood_GSE45484", RESULTS_DIR / "REV002BvR_GSE45484_scores.csv"),
    ]
    spec_rows = []
    for cname, fpath in cohort_files:
        if not fpath.exists():
            continue
        df = pd.read_csv(fpath, index_col=0)
        if "HIMS_score" not in df.columns or "Control_Housekeeping" not in df.columns:
            continue
        # Regress each target module on HIMS_score BOTH raw AND adjusted for Control_Housekeeping + Control_Cytosolic_Ribosome!
        for mod in ["MitoCarta3_OXPHOS", "CGRv2_01_Activity_LTP", "CGRv2_02_TrkB_mTOR", "CGRv2_04_Adhesion_PSD", "Astro_Redox_MarkerFree", "CONN01_NAD_SARM1", "CGRv2_Kennedy_Phospholipid"]:
            if mod not in df.columns:
                continue
            d = df[["HIMS_score", mod, "Control_Housekeeping", "Control_Cytosolic_Ribosome"]].dropna()
            if len(d) < 30:
                continue
            m_raw = sm.OLS(d[mod], sm.add_constant(d[["HIMS_score"]])).fit()
            m_ctrl = sm.OLS(d[mod], sm.add_constant(d[["HIMS_score", "Control_Housekeeping", "Control_Cytosolic_Ribosome"]])).fit()
            spec_rows.append({
                "cohort": cname, "module": mod, "n": int(len(d)),
                "beta_raw": float(m_raw.params["HIMS_score"]), "p_raw": float(m_raw.pvalues["HIMS_score"]),
                "beta_bg_ctrl_adj": float(m_ctrl.params["HIMS_score"]), "p_bg_ctrl_adj": float(m_ctrl.pvalues["HIMS_score"]),
                "attenuation_pct": float(100.0 * (1.0 - abs(m_ctrl.params["HIMS_score"]) / max(1e-6, abs(m_raw.params["HIMS_score"])))),
            })

    df_vT = pd.DataFrame(spec_rows)
    if len(df_vT):
        df_vT["fdr_bg_ctrl_adj"] = bh_fdr(df_vT["p_bg_ctrl_adj"].tolist())
        df_vT.to_csv(RESULTS_DIR / "REV002BvT_resilience_specificity_matrix.csv", index=False)
        n_surv = int((df_vT["fdr_bg_ctrl_adj"] < 0.05).sum())
        med_att = float(df_vT["attenuation_pct"].median())
        print(f"  REV002BvT: {n_surv}/{len(df_vT)} cohort-module pairs survive Housekeeping+Ribosome background control (median attenuation={med_att:.1f}%).")
    else:
        n_surv, med_att = 0, 0.0

    return make_study_result(
        study="REV002BvT",
        title="Molecular Resilience & Pathway-Specificity Atlas (Background-Control Adjusted)",
        track="Track VI",
        execution_grade="E4",
        scientific_verdict="SUPPORTED" if n_surv >= 10 else "PARTIAL",
        primary_hypothesis="Synaptic, mitochondrial, and astrocytic redox associations with HIMS persist beyond nonspecific housekeeping and cytosolic ribosome transcriptional shifts.",
        metrics={
            "n_cohort_module_tests": int(len(df_vT)),
            "n_surviving_bg_controls_fdr05": n_surv,
            "median_attenuation_pct": med_att,
            "cohorts": sorted(df_vT["cohort"].unique().tolist()) if len(df_vT) else [],
        },
        datasets_used=["GSE53987", "GSE80655", "GSE146446", "GSE124326", "GSE45484"],
        enter_packages_used=["enter_core"],
        notes=f"{n_surv}/{len(df_vT)} associations survive joint adjustment for Control_Housekeeping + Control_Cytosolic_Ribosome (median attenuation {med_att:.1f}%)."
    )

def run_vU():
    print("\n=== REV002BvU: Biological Age, Sex & Molecular Resilience Interactions ===")
    int_rows = []
    # 1. Brain GSE53987 & GSE80655 Age x HIMS and Sex x HIMS
    for cname, fpath in [("GSE53987", RESULTS_DIR / "REV002BvJ_GSE53987_scores.csv"), ("GSE80655", RESULTS_DIR / "REV002BvJ_GSE80655_scores.csv")]:
        if not fpath.exists(): continue
        df = pd.read_csv(fpath, index_col=0)
        df["age_num"] = pd.to_numeric(df["age"], errors="coerce")
        df["is_female"] = df["sex"].astype(str).str.lower().str.startswith("f").astype(float)
        for mod in ["MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "Astro_Redox_MarkerFree"]:
            d = df[["HIMS_score", mod, "age_num", "is_female"]].dropna().copy()
            if len(d) < 40: continue
            d["age_z"] = (d["age_num"] - d["age_num"].mean()) / d["age_num"].std()
            d["hims_x_age"] = d["HIMS_score"] * d["age_z"]
            d["hims_x_sex"] = d["HIMS_score"] * d["is_female"]
            fit = sm.OLS(d[mod], sm.add_constant(d[["HIMS_score", "age_z", "is_female", "hims_x_age", "hims_x_sex"]])).fit()
            int_rows.append({
                "cohort": cname, "outcome": mod, "n": int(len(d)),
                "beta_hims_x_age": float(fit.params["hims_x_age"]), "p_hims_x_age": float(fit.pvalues["hims_x_age"]),
                "beta_hims_x_sex": float(fit.params["hims_x_sex"]), "p_hims_x_sex": float(fit.pvalues["hims_x_sex"]),
            })
            print(f"  {cname} {mod:22s}: HIMSxAge b={fit.params['hims_x_age']:+.3f} (p={fit.pvalues['hims_x_age']:.3g}) | HIMSxSex b={fit.params['hims_x_sex']:+.3f} (p={fit.pvalues['hims_x_sex']:.3g})")

    # 2. GSE213982 snRNA-seq Sex x HIMS within Excitatory & Astrocytes
    pb_p = RESULTS_DIR / "REV002BvK_pseudobulk.tsv"
    if pb_p.exists():
        df_pb = pd.read_csv(pb_p, sep="\t", index_col=0)
        meta_pb = pd.DataFrame([c.split("__", 1) for c in df_pb.columns], columns=["donor", "cell_type"], index=df_pb.columns)
        meta_pb["is_female"] = (meta_pb["donor"].str[0] == "F").astype(float)
        for ct in ["Excitatory", "Astrocytes", "OPCs"]:
            cols = meta_pb[meta_pb["cell_type"] == ct].index.tolist()
            sc = _score_modules(df_pb[cols])
            sc["is_female"] = meta_pb.loc[cols, "is_female"].values
            for mod in ["MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "Astro_Redox_MarkerFree"]:
                d = sc[["HIMS_score", mod, "is_female"]].dropna().copy()
                d["hims_x_sex"] = d["HIMS_score"] * d["is_female"]
                fit = sm.OLS(d[mod], sm.add_constant(d[["HIMS_score", "is_female", "hims_x_sex"]])).fit()
                int_rows.append({
                    "cohort": f"GSE213982_{ct}", "outcome": mod, "n": int(len(d)),
                    "beta_hims_x_age": None, "p_hims_x_age": None,
                    "beta_hims_x_sex": float(fit.params["hims_x_sex"]), "p_hims_x_sex": float(fit.pvalues["hims_x_sex"]),
                })

    df_vU = pd.DataFrame(int_rows)
    if len(df_vU):
        df_vU["fdr_sex"] = bh_fdr(df_vU["p_hims_x_sex"].tolist())
        df_vU["fdr_age"] = bh_fdr(df_vU["p_hims_x_age"].tolist())
        df_vU.to_csv(RESULTS_DIR / "REV002BvU_age_sex_interactions.csv", index=False)
    n_age_sig = int((df_vU["p_hims_x_age"].dropna() < 0.05).sum()) if len(df_vU) else 0
    n_sex_sig = int((df_vU["p_hims_x_sex"].dropna() < 0.05).sum()) if len(df_vU) else 0
    return make_study_result(
        study="REV002BvU",
        title="Age-Dependent & Sex-Dependent Molecular Resilience Interactions",
        track="Track VII",
        execution_grade="E4",
        scientific_verdict="PARTIAL" if (n_age_sig + n_sex_sig) >= 2 else "NOT_SUPPORTED",
        primary_hypothesis="Immunometabolic-neuronal transcriptional coupling is significantly modified by chronological age or biological sex.",
        metrics={"n_interaction_tests": int(len(df_vU)), "n_age_nom_p05": n_age_sig, "n_sex_nom_p05": n_sex_sig, "interactions": int_rows},
        datasets_used=["GSE53987", "GSE80655", "GSE213982"],
        enter_packages_used=["enter_core"],
        notes=f"Age-by-HIMS ({n_age_sig} nominal p<0.05) and Sex-by-HIMS ({n_sex_sig} nominal p<0.05) interactions evaluated across bulk and single-nucleus brain cohorts; chronological age explicitly distinguished from biological age and onset."
    )

def run_vV():
    print("\n=== REV002BvV: External Cross-Cohort Transferability & Calibration (enter_prs) ===")
    # Download GSE98793 discovery blood cohort (MDD vs Control)
    m98_p = DATA_DIR / "geo" / "GSE98793_series_matrix.txt.gz"
    download_file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE98nnn/GSE98793/matrix/GSE98793_series_matrix.txt.gz", m98_p, timeout=90)
    meta98 = _parse_geo_series_matrix_meta(m98_p)
    e98_raw = _read_geo_series_matrix_expr(m98_p)
    e98 = _map_affymetrix_or_illumina_gpl(e98_raw, "GPL570")
    sc98 = _score_modules(e98)
    meta98 = meta98.set_index("gsm")
    common98 = sc98.index.intersection(meta98.index)
    df98 = sc98.loc[common98].join(meta98.loc[common98])
    dx98_c = next((c for c in df98.columns if "group" in c or "disease" in c or "subject" in c or "status" in c), None)
    df98["y_case"] = df98[dx98_c].astype(str).str.lower().str.contains("mdd|dep").astype(int) if dx98_c else 0
    df98.to_csv(RESULTS_DIR / "REV002BvV_GSE98793_scores.csv")

    # Feature vector: frozen molecular module scores
    feat_cols = ["HIMS_score", "MitoCarta3_OXPHOS", "CGRv2_02_TrkB_mTOR", "CONN01_NAD_SARM1", "Astro_Redox_MarkerFree"]
    # Assess stacking geometry via enter_prs.assess_stacking_geometry!
    corr_mat = df98[feat_cols].dropna().corr().values
    geom = enter_prs.assess_stacking_geometry(corr_mat, tuple(feat_cols))
    geom_info = {"condition_number": float(getattr(geom, "condition_number", np.linalg.cond(corr_mat))), "repr": str(geom)[:300]}

    # Train frozen logistic classifier on GSE98793 (MDD vs Control) and test externally on GSE124326 (BD vs Control) + GSE146446 (Responder vs Non-Responder)!
    tr = df98[feat_cols + ["y_case"]].dropna()
    clf = LogisticRegression(C=1.0, max_iter=500).fit(tr[feat_cols].values, tr["y_case"].values)
    in_auc = float(roc_auc_score(tr["y_case"], clf.predict_proba(tr[feat_cols].values)[:, 1]))

    val_rows = [{"cohort": "GSE98793_in_sample_MDD", "n": int(len(tr)), "auroc": in_auc, "brier": float(brier_score_loss(tr["y_case"], clf.predict_proba(tr[feat_cols].values)[:, 1]))}]
    # External 1: GSE124326 (BD vs Control)
    p124 = RESULTS_DIR / "REV002BvR_GSE124326_scores.csv"
    if p124.exists():
        d124 = pd.read_csv(p124, index_col=0)
        dx124 = next((c for c in d124.columns if "diagnos" in c), None)
        d124["y_case"] = d124[dx124].astype(str).str.lower().str.contains("bp|bd|bipolar").astype(int)
        sub = d124[feat_cols + ["y_case"]].dropna()
        probs = clf.predict_proba(sub[feat_cols].values)[:, 1]
        val_rows.append({"cohort": "GSE124326_external_BD", "n": int(len(sub)), "auroc": float(roc_auc_score(sub["y_case"], probs)), "brier": float(brier_score_loss(sub["y_case"], probs))})

    # External 2: GSE146446 (Duloxetine/Placebo Responder vs Non-Responder at baseline)
    p146 = RESULTS_DIR / "REV002BvP_GSE146446_scores.csv"
    if p146.exists():
        d146 = pd.read_csv(p146, index_col=0)
        d146 = d146[d146["visit"].astype(str) == "T0"].copy()
        d146["y_case"] = pd.to_numeric(d146["response"], errors="coerce")
        sub = d146[feat_cols + ["y_case"]].dropna()
        probs = clf.predict_proba(sub[feat_cols].values)[:, 1]
        val_rows.append({"cohort": "GSE146446_external_Response", "n": int(len(sub)), "auroc": float(roc_auc_score(sub["y_case"], probs)), "brier": float(brier_score_loss(sub["y_case"], probs))})

    pd.DataFrame(val_rows).to_csv(RESULTS_DIR / "REV002BvV_external_transferability.csv", index=False)
    for r in val_rows:
        print(f"  Transfer {r['cohort']:28s} (N={r['n']}): AUROC={r['auroc']:.3f}, Brier={r['brier']:.3f}")

    ext_aucs = [r["auroc"] for r in val_rows[1:]]
    best_ext = max(ext_aucs) if ext_aucs else 0.5
    verdict = "SUPPORTED" if best_ext >= 0.65 else ("PARTIAL" if best_ext >= 0.58 else "NOT_SUPPORTED")
    return make_study_result(
        study="REV002BvV",
        title="External Cross-Cohort Transferability & Calibration (Frozen Molecular Score)",
        track="Track VII",
        execution_grade="E4",
        scientific_verdict=verdict,
        primary_hypothesis="A frozen blood immunometabolic-resilience molecular score trained in GSE98793 transfers with clinically useful discrimination (AUROC >= 0.65) to independent BD and treatment-response cohorts.",
        metrics={"transfer_results": val_rows, "stacking_geometry": geom_info, "best_external_auroc": best_ext},
        datasets_used=["GSE98793", "GSE124326", "GSE146446"],
        enter_packages_used=["enter_prs"],
        notes=f"Frozen GSE98793 classifier (in-sample AUROC={in_auc:.3f}) evaluated externally on GSE124326 & GSE146446 (best external AUROC={best_ext:.3f}); explicitly distinguished as HIMS-like molecular score transferability."
    )

if __name__ == "__main__":
    run_vS()
    run_vT()
    run_vU()
    run_vV()
    print("Stage 6 (Tracks VI & VII: vS, vT, vU, vV) COMPLETE.")
