#!/usr/bin/env python3
"""
Programme REV002A — Stage 1: REV002Av0 (Gene Backbone Lock), REV002AvA (NHANES
HIMS/LIMS Replication & Medication-Free Cognitive Sensitivity), and REV002AvB
(GTEx v2 54-Tissue Co-Expression & OXPHOS Partial-Correlation Firewall).

Governance: ENTER-SIS 4.4 + ENTER-KIS 1.1
PUBLIC_DATA_ONLY = True | MISSING_AS_ZERO = False | BAR_INCREMENT = 0
"""
import glob
import json
import math
import os
import tempfile
import sys
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler

BASE_DIR = Path(os.environ.get("EC2026_REV002A_BASE", str(Path(tempfile.gettempdir()) / "REV002A")))
DATA_DIR = Path(os.environ.get("EC2026_REV002A_DATA", str(Path(tempfile.gettempdir()) / "REV002A_data")))
RES_DIR = BASE_DIR / "results"
# ensure RES_DIR inside main()

# Wire cheungngo/enter-genomics packages
for p in sorted(glob.glob(str(BASE_DIR / "repos/enter-genomics/packages/*/src"))):
    if p not in sys.path:
        sys.path.insert(0, p)

import enter_core
import enter_cell
import cgr_enter

UA = "Mozilla/5.0 (compatible; Google-Agent; +https://developers.google.com/crawling/docs/crawlers-fetchers/google-agent)"

# Locked gene panels bridging Lin/Liou/Chen et al. (JPSYCHIATRRES-D-26-04027),
# cgr-v2.grok.me Synapse Ledger, Suite 082A, Suite CONN01, and Suite CONN02.
GENE_MODULES = {
    "HIMS_Cytokines_Receptors": [
        "CRP", "IL2", "IL2RA", "IL2RB", "IL6", "IL6R", "IL6ST", "TNF", "TNFRSF1A", "TNFRSF1B"
    ],
    "HIMS_Appetite_Metabolic": [
        "LEP", "LEPR", "INS", "INSR", "IRS1", "IRS2", "ADIPOQ", "ADIPOR1", "ADIPOR2", "GHRL", "GHSR"
    ],
    "CONN02_Incretin_SOCE": [
        "GLP1R", "GIPR", "ORAI1", "STIM1", "ATP2A2", "RYR2", "JPH2", "SRL", "LMNA"
    ],
    "CGRv2_01_Activity_LTP": [
        "GRIN1", "GRIN2A", "GRIN2B", "GRIA1", "GRIA2", "CAMK2A", "CAMK2B", "BDNF", "NTRK2", "ARC"
    ],
    "CGRv2_02_TrkB_mTOR": [
        "MTOR", "RPTOR", "RICTOR", "RPS6KB1", "EIF4EBP1", "EEF2", "AKT1", "AKT3", "TSC1", "TSC2", "RHEB"
    ],
    "CGRv2_04_Adhesion_PSD": [
        "DLG4", "HOMER1", "SHANK3", "NRXN1", "NLGN1", "SYNGAP1", "PPP1CB", "RHOA", "LIMK1"
    ],
    "CGRv2_06_Astro_Glu_Redox": [
        "GLUL", "SLC1A2", "SLC1A3", "SLC7A11", "GCLC", "GCLM", "GSS", "NFE2L2", "HMOX1", "NQO1", "AQP4"
    ],
    "CGRv2_Kennedy_PC_Choline": [
        "CHKA", "PCYT1A", "CEPT1", "CHPT1", "SLC44A1", "CHKB", "CPT1B"
    ],
    "CONN01_NAD_SARM1_Bioenergetics": [
        "NAMPT", "NMNAT1", "NMNAT2", "SARM1", "SIRT1", "SIRT3", "PARP1", "EIF5A", "DHPS", "DOHH"
    ],
    "Study082A_MDD_Symptom_Anchors": [
        "LIMD1", "MRPS27", "LARS2", "SLC25A12", "COX5A", "SH2B3", "SLC1A7", "ATP6V1C1"
    ],
}


def http_json(url, payload=None, timeout=30):
    headers = {"User-Agent": UA, "Accept": "application/json"}
    data = None
    if payload is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=headers)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def sanitize_json(obj):
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        if math.isnan(float(obj)) or math.isinf(float(obj)):
            return None
        return float(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    return obj


def run_v0():
    print("=== Running REV002Av0: Gene Backbone & MitoCarta 3.0 Lock ===")
    all_genes = sorted({g for gl in GENE_MODULES.values() for g in gl})

    # Live Ensembl GRCh38 lookup
    ens_resp = http_json(
        "https://rest.ensembl.org/lookup/symbol/homo_sapiens",
        payload={"symbols": all_genes},
        timeout=45,
    )
    rows = []
    bot_miss = []
    for g in all_genes:
        info = ens_resp.get(g)
        if isinstance(info, dict) and info.get("id"):
            rows.append({
                "symbol": g,
                "ensembl_id": info["id"],
                "seq_region": str(info.get("seq_region_name", "")),
                "start": int(info.get("start", 0)),
                "end": int(info.get("end", 0)),
                "strand": int(info.get("strand", 0)),
                "biotype": str(info.get("biotype", "")),
                "modules": ";".join([m for m, gl in GENE_MODULES.items() if g in gl]),
            })
        else:
            bot_miss.append({"study": "REV002Av0", "entity": g, "reason": "ENSEMBL_GRCH38_NOT_FOUND"})

    df_genes = pd.DataFrame(rows)
    df_genes.to_csv(RES_DIR / "REV002Av0_gene_backbone.csv", index=False)

    # Parse Broad MitoCarta 3.0 OXPHOS genes
    oxphos_genes = []
    mito_path = DATA_DIR / "ref/Human.MitoPathways3.0.gmx"
    with open(mito_path, "r", encoding="utf-8", errors="ignore") as f:
        lines = [ln.rstrip("\r\n").split("\t") for ln in f]
    header = lines[0]
    ox_idx = [i for i, h in enumerate(header) if h.strip() == "OXPHOS"]
    if ox_idx:
        col = ox_idx[0]
        for row in lines[2:]:
            if col < len(row) and row[col].strip():
                oxphos_genes.append(row[col].strip())
    oxphos_genes = sorted(set(oxphos_genes))

    # Enter-cell GeneUniverseCertificate
    cert = enter_cell.compute_gene_universe_certificate(
        panel_name="REV002A_Immunometabolic_CGRv2",
        scoring_method=list(enter_cell.CellScoringMethod)[0],
        target_gene_weights={g: 1.0 for g in all_genes},
        assayed_genes=list(df_genes["symbol"]),
    )

    out = {
        "study": "REV002Av0",
        "status": "SUPPORTED" if len(df_genes) == len(all_genes) and len(oxphos_genes) >= 150 else "PARTIAL",
        "n_requested_genes": len(all_genes),
        "n_mapped_grch38": len(df_genes),
        "n_modules": len(GENE_MODULES),
        "n_mitocarta_oxphos": len(oxphos_genes),
        "oxphos_genes": oxphos_genes,
        "cgr_v2_pillar_count": len(cgr_enter.CGR_V2_PILLAR_MAP),
        "gene_universe_coverage": float(getattr(cert, "coverage_fraction", len(df_genes) / len(all_genes))),
        "bot_miss": bot_miss,
    }
    print(f"  Mapped {len(df_genes)}/{len(all_genes)} GRCh38 genes; MitoCarta3 OXPHOS = {len(oxphos_genes)}; CGR_v2 pillars = {len(cgr_enter.CGR_V2_PILLAR_MAP)}")
    return out, df_genes, oxphos_genes


def _load_xpt(path):
    return pd.read_sas(path, format="xport", encoding="latin1")


def _flag_psychotropic_users(rx_df, id_col="SEQN"):
    """Identify participants taking antipsychotics or antidepressants from NHANES RXQ_RX."""
    rx_cols = [c for c in rx_df.columns if "RXDDRUG" in c or "RXDDCN" in c]
    ap_kw = ("OLANZAPINE", "QUETIAPINE", "RISPERIDONE", "ARIPIPRAZOLE", "CLOZAPINE",
             "ZIPRASIDONE", "LURASIDONE", "PALIPERIDONE", "HALOPERIDOL", "BREXPIPRAZOLE",
             "CARIPRAZINE", "ASENAPINE", "ANTIPSYCHOTIC")
    ad_kw = ("SERTRALINE", "FLUOXETINE", "ESCITALOPRAM", "CITALOPRAM", "PAROXETINE",
             "VENLAFAXINE", "DESVENLAFAXINE", "DULOXETINE", "BUPROPION", "MIRTAZAPINE",
             "TRAZODONE", "AMITRIPTYLINE", "NORTRIPTYLINE", "ANTIDEPRESSANT", "LITHIUM",
             "LAMOTRIGINE", "VALPRO", "DIVALPROEX", "CARBAMAZEPINE")
    txt = rx_df[rx_cols].fillna("").astype(str).agg(" ".join, axis=1).str.upper()
    is_ap = txt.apply(lambda s: any(k in s for k in ap_kw))
    is_ad = txt.apply(lambda s: any(k in s for k in ad_kw))
    ap_ids = set(rx_df.loc[is_ap, id_col].dropna().astype(int))
    ad_ids = set(rx_df.loc[is_ad, id_col].dropna().astype(int))
    return ap_ids, ad_ids


def run_vA():
    print("=== Running REV002AvA: NHANES HIMS/LIMS Replication & Medication-Free Cognition ===")
    nh_dir = DATA_DIR / "nhanes"

    # --- Arm 1: NHANES 2017-2020 Pre-Pandemic (Adults 18-64, CRP<=10 mg/L, matching Lin et al.) ---
    demo = _load_xpt(nh_dir / "P_DEMO.xpt")[["SEQN", "RIDAGEYR", "RIAGENDR", "DMDEDUC2"]]
    hscrp = _load_xpt(nh_dir / "P_HSCRP.xpt")[["SEQN", "LBXHSCRP"]]
    ins = _load_xpt(nh_dir / "P_INS.xpt")[["SEQN", "LBXIN"]]
    bmx = _load_xpt(nh_dir / "P_BMX.xpt")[["SEQN", "BMXBMI"]]
    dpq_cols = ["SEQN"] + [f"DPQ0{i}0" for i in range(1, 10)]
    dpq = _load_xpt(nh_dir / "P_DPQ.xpt")[dpq_cols]
    rx_p = _load_xpt(nh_dir / "P_RXQ_RX.xpt")
    ap_p, ad_p = _flag_psychotropic_users(rx_p)

    # Clean PHQ-9 (values 7/9 are refused/don't know -> NaN)
    for i in range(1, 10):
        c = f"DPQ0{i}0"
        v = dpq[c].where(dpq[c].abs() >= 1e-12, 0.0).round(); dpq[c] = v.where(v.isin([0, 1, 2, 3]), np.nan)
    dpq["PHQ9_total"] = dpq[[f"DPQ0{i}0" for i in range(1, 10)]].sum(axis=1, min_count=9)

    df_p = demo.merge(hscrp, on="SEQN").merge(ins, on="SEQN").merge(bmx, on="SEQN").merge(dpq, on="SEQN")
    df_p["SEQN_int"] = df_p["SEQN"].astype(int)
    df_p["on_AP"] = df_p["SEQN_int"].isin(ap_p).astype(int)
    df_p["on_AD_MS"] = df_p["SEQN_int"].isin(ad_p).astype(int)
    df_p["on_any_psych"] = ((df_p["on_AP"] == 1) | (df_p["on_AD_MS"] == 1)).astype(int)

    # Match Lin et al.: adults 18-64, hs-CRP <= 10 mg/L, complete biomarkers & PHQ-9
    df_p = df_p[(df_p["RIDAGEYR"] >= 18) & (df_p["RIDAGEYR"] <= 64)]
    df_p = df_p.dropna(subset=["LBXHSCRP", "LBXIN", "BMXBMI", "PHQ9_total", "DPQ050", "RIAGENDR"])
    df_p = df_p[(df_p["LBXHSCRP"] > 0) & (df_p["LBXHSCRP"] <= 10.0) & (df_p["LBXIN"] > 0)].copy()

    # Symptomatic depression cohort (PHQ-9 >= 5, plus sensitivity PHQ-9 >= 10)
    dep = df_p[df_p["PHQ9_total"] >= 5].copy()
    dep["log_CRP"] = np.log1p(dep["LBXHSCRP"])
    dep["log_INS"] = np.log1p(dep["LBXIN"])
    X_dep = StandardScaler().fit_transform(dep[["log_CRP", "log_INS", "BMXBMI"]].values)
    km = KMeans(n_clusters=2, n_init=50, random_state=42).fit(X_dep)
    sil = float(silhouette_score(X_dep, km.labels_))
    # Ensure cluster 1 is HIMS (higher mean CRP + INS + BMI)
    c0_score = X_dep[km.labels_ == 0].mean()
    c1_score = X_dep[km.labels_ == 1].mean()
    hims_label = 1 if c1_score > c0_score else 0
    dep["HIMS"] = (km.labels_ == hims_label).astype(int)

    hims_df = dep[dep["HIMS"] == 1]
    lims_df = dep[dep["HIMS"] == 0]
    medfree_dep = dep[dep["on_any_psych"] == 0]

    # Tests on Arm 1
    p_bmi = float(stats.ttest_ind(hims_df["BMXBMI"], lims_df["BMXBMI"], equal_var=False).pvalue)
    p_crp = float(stats.ttest_ind(hims_df["LBXHSCRP"], lims_df["LBXHSCRP"], equal_var=False).pvalue)
    p_ins = float(stats.ttest_ind(hims_df["LBXIN"], lims_df["LBXIN"], equal_var=False).pvalue)
    p_app = float(stats.ttest_ind(hims_df["DPQ050"], lims_df["DPQ050"], equal_var=False).pvalue)
    p_phq = float(stats.ttest_ind(hims_df["PHQ9_total"], lims_df["PHQ9_total"], equal_var=False).pvalue)
    p_age = float(stats.ttest_ind(hims_df["RIDAGEYR"], lims_df["RIDAGEYR"], equal_var=False).pvalue)

    # Medication-free sensitivity in Arm 1
    mf_hims = medfree_dep[medfree_dep["HIMS"] == 1]
    mf_lims = medfree_dep[medfree_dep["HIMS"] == 0]
    p_app_mf = float(stats.ttest_ind(mf_hims["DPQ050"], mf_lims["DPQ050"], equal_var=False).pvalue)

    # --- Arm 2: NHANES 2013-2014 (Objective Cognition: DSST, Animal Fluency, CERAD + Insulin + BMI + PHQ-9 + Rx) ---
    demo_h = _load_xpt(nh_dir / "DEMO_H.xpt")[["SEQN", "RIDAGEYR", "RIAGENDR", "DMDEDUC2"]]
    ins_h = _load_xpt(nh_dir / "INS_H.xpt")[["SEQN", "LBXIN"]]
    bmx_h = _load_xpt(nh_dir / "BMX_H.xpt")[["SEQN", "BMXBMI"]]
    dpq_h = _load_xpt(nh_dir / "DPQ_H.xpt")[dpq_cols]
    cfq_h = _load_xpt(nh_dir / "CFQ_H.xpt")[["SEQN", "CFDDS", "CFDAST", "CFDCSR"]]
    rx_h = _load_xpt(nh_dir / "RXQ_RX_H.xpt")
    ap_h, ad_h = _flag_psychotropic_users(rx_h)

    for i in range(1, 10):
        c = f"DPQ0{i}0"
        v = dpq_h[c].where(dpq_h[c].abs() >= 1e-12, 0.0).round(); dpq_h[c] = v.where(v.isin([0, 1, 2, 3]), np.nan)
    dpq_h["PHQ9_total"] = dpq_h[[f"DPQ0{i}0" for i in range(1, 10)]].sum(axis=1, min_count=9)

    df_h = demo_h.merge(ins_h, on="SEQN").merge(bmx_h, on="SEQN").merge(dpq_h, on="SEQN").merge(cfq_h, on="SEQN")
    df_h["SEQN_int"] = df_h["SEQN"].astype(int)
    df_h["on_any_psych"] = (df_h["SEQN_int"].isin(ap_h) | df_h["SEQN_int"].isin(ad_h)).astype(int)
    ed = df_h["DMDEDUC2"].round(); df_h["DMDEDUC2"] = ed.where(ed.isin([1, 2, 3, 4, 5]), np.nan)
    df_h = df_h.dropna(subset=["LBXIN", "BMXBMI", "PHQ9_total", "CFDDS", "CFDAST", "CFDCSR", "RIDAGEYR", "RIAGENDR", "DMDEDUC2"]).copy()
    df_h = df_h[df_h["LBXIN"] > 0].copy()

    # Metabolic-HIMS proxy (log_INS + BMI) clustered into 2 groups in NHANES 2013-2014 (all & med-free)
    df_h["log_INS"] = np.log1p(df_h["LBXIN"])
    Xh = StandardScaler().fit_transform(df_h[["log_INS", "BMXBMI"]].values)
    km_h = KMeans(n_clusters=2, n_init=50, random_state=42).fit(Xh)
    sil_h = float(silhouette_score(Xh, km_h.labels_))
    hims_h_lbl = 1 if Xh[km_h.labels_ == 1].mean() > Xh[km_h.labels_ == 0].mean() else 0
    df_h["HIMS_met"] = (km_h.labels_ == hims_h_lbl).astype(int)

    # Use enter_cell.donor_clustered_ols (CR2) adjusting for age, sex, education, PHQ-9, psychotropic meds
    cog_results = []
    for subset_name, sub in [("All_Adults_60plus", df_h), ("Medication_Free_60plus", df_h[df_h["on_any_psych"] == 0])]:
        for cog_col, cog_label in [
            ("CFDDS", "DSST_ProcessingSpeed_Exec"),
            ("CFDAST", "AnimalFluency_ExecFlexibility"),
            ("CFDCSR", "CERAD_DelayedRecall"),
        ]:
            # Design matrix: intercept, HIMS_met, age, sex, educ, PHQ9 (+ on_any_psych if All)
            cov_cols = ["HIMS_met", "RIDAGEYR", "RIAGENDR", "DMDEDUC2", "PHQ9_total"]
            if subset_name == "All_Adults_60plus":
                cov_cols.append("on_any_psych")
            X_mat = np.column_stack([np.ones(len(sub))] + [sub[c].values.astype(float) for c in cov_cols])
            y_vec = sub[cog_col].values.astype(float)
            donor_ids = sub["SEQN_int"].values
            res_ols = enter_cell.donor_clustered_ols(
                X=X_mat, y=y_vec, donor_ids=donor_ids, variance_kind=enter_cell.ClusterVarianceKind.CR2
            )
            b_arr = getattr(res_ols, "coef", getattr(res_ols, "beta", None))
            se_arr = getattr(res_ols, "se", None)
            t_arr = getattr(res_ols, "t_stat", getattr(res_ols, "t_stats", None))
            p_arr = getattr(res_ols, "p_value", getattr(res_ols, "p_values", None))
            beta_1 = float(b_arr[1]) if hasattr(b_arr, "__len__") else float(b_arr)
            se_1 = float(se_arr[1]) if hasattr(se_arr, "__len__") else float(se_arr)
            t_1 = float(t_arr[1]) if (t_arr is not None and hasattr(t_arr, "__len__")) else (beta_1 / se_1 if se_1 > 0 else 0.0)
            p_1 = float(p_arr[1]) if (p_arr is not None and hasattr(p_arr, "__len__")) else float(2.0 * stats.t.sf(abs(t_1), df=max(len(sub) - X_mat.shape[1], 1)))
            cog_results.append({
                "subset": subset_name,
                "n": int(len(sub)),
                "n_HIMS": int(sub["HIMS_met"].sum()),
                "cognitive_test": cog_label,
                "beta_HIMS": beta_1,
                "se_cr2": se_1,
                "t_stat": t_1,
                "p_value": p_1,
                "mean_HIMS": float(sub.loc[sub["HIMS_met"] == 1, cog_col].mean()),
                "mean_LIMS": float(sub.loc[sub["HIMS_met"] == 0, cog_col].mean()),
            })

    df_cog = pd.DataFrame(cog_results)
    df_cog.to_csv(RES_DIR / "REV002AvA_nhanes_cognition.csv", index=False)

    # Save Arm 1 summary table
    arm1_rows = [
        {"metric": "N_total_depressed_PHQ9ge5", "HIMS": int(len(hims_df)), "LIMS": int(len(lims_df)), "p_value": None},
        {"metric": "Prevalence_pct", "HIMS": round(100.0 * len(hims_df) / len(dep), 2), "LIMS": round(100.0 * len(lims_df) / len(dep), 2), "p_value": None},
        {"metric": "BMI_kg_m2", "HIMS": float(hims_df["BMXBMI"].mean()), "LIMS": float(lims_df["BMXBMI"].mean()), "p_value": p_bmi},
        {"metric": "hsCRP_mg_L", "HIMS": float(hims_df["LBXHSCRP"].mean()), "LIMS": float(lims_df["LBXHSCRP"].mean()), "p_value": p_crp},
        {"metric": "Insulin_uU_mL", "HIMS": float(hims_df["LBXIN"].mean()), "LIMS": float(lims_df["LBXIN"].mean()), "p_value": p_ins},
        {"metric": "PHQ9_Total", "HIMS": float(hims_df["PHQ9_total"].mean()), "LIMS": float(lims_df["PHQ9_total"].mean()), "p_value": p_phq},
        {"metric": "DPQ050_AppetiteChange", "HIMS": float(hims_df["DPQ050"].mean()), "LIMS": float(lims_df["DPQ050"].mean()), "p_value": p_app},
        {"metric": "DPQ050_AppetiteChange_MedFree", "HIMS": float(mf_hims["DPQ050"].mean()), "LIMS": float(mf_lims["DPQ050"].mean()), "p_value": p_app_mf},
        {"metric": "Age_years", "HIMS": float(hims_df["RIDAGEYR"].mean()), "LIMS": float(lims_df["RIDAGEYR"].mean()), "p_value": p_age},
        {"metric": "Psychotropic_Use_pct", "HIMS": round(100.0 * hims_df["on_any_psych"].mean(), 2), "LIMS": round(100.0 * lims_df["on_any_psych"].mean(), 2), "p_value": None},
    ]
    pd.DataFrame(arm1_rows).to_csv(RES_DIR / "REV002AvA_nhanes_hims_lims.csv", index=False)

    dsst_mf = df_cog[(df_cog["subset"] == "Medication_Free_60plus") & (df_cog["cognitive_test"] == "DSST_ProcessingSpeed_Exec")].iloc[0]
    dsst_all = df_cog[(df_cog["subset"] == "All_Adults_60plus") & (df_cog["cognitive_test"] == "DSST_ProcessingSpeed_Exec")].iloc[0]

    out = {
        "study": "REV002AvA",
        "status": "SUPPORTED" if (sil >= 0.35 and dsst_mf["beta_HIMS"] < 0 and dsst_mf["p_value"] < 0.05) else "PARTIAL",
        "nhanes_2017_2020_depressed_n": int(len(dep)),
        "nhanes_2017_2020_hims_n": int(len(hims_df)),
        "nhanes_2017_2020_hims_pct": round(100.0 * len(hims_df) / len(dep), 2),
        "nhanes_2017_2020_silhouette": round(sil, 4),
        "nhanes_2017_2020_medfree_n": int(len(medfree_dep)),
        "dpq050_appetite_p": p_app,
        "dpq050_appetite_medfree_p": p_app_mf,
        "nhanes_2013_2014_cog_n": int(len(df_h)),
        "nhanes_2013_2014_silhouette": round(sil_h, 4),
        "dsst_all_beta": float(dsst_all["beta_HIMS"]),
        "dsst_all_p": float(dsst_all["p_value"]),
        "dsst_medfree_beta": float(dsst_mf["beta_HIMS"]),
        "dsst_medfree_p": float(dsst_mf["p_value"]),
        "cognition_table": cog_results,
        "bot_miss": [
            {"study": "REV002AvA", "entity": "NHANES_2013_2014_hsCRP", "reason": "NOT_ASSAYED_IN_CYCLE_H"}
        ],
    }
    print(f"  NHANES 17-20 dep N={len(dep)}, HIMS={len(hims_df)} ({out['nhanes_2017_2020_hims_pct']}%), sil={sil:.3f}, DPQ050 p={p_app:.4g}")
    print(f"  NHANES 13-14 cog N={len(df_h)}, DSST all beta={dsst_all['beta_HIMS']:.2f} (p={dsst_all['p_value']:.4g}), med-free beta={dsst_mf['beta_HIMS']:.2f} (p={dsst_mf['p_value']:.4g})")
    return out


def run_vB(df_genes, oxphos_genes):
    print("=== Running REV002AvB: GTEx v2 54-Tissue Co-Expression & OXPHOS Firewall ===")
    # Query GTEx Portal API v2 medianGeneExpression for all backbone genes + top 20 OXPHOS anchors
    ens_to_sym = dict(zip(df_genes["ensembl_id"], df_genes["symbol"]))
    # Lookup versioned GENCODE IDs via GTEx reference/gene endpoint
    symbols = list(df_genes["symbol"]) + oxphos_genes[:25]
    symbols = sorted(set(symbols))

    gencode_map = {}
    for i in range(0, len(symbols), 25):
        batch = symbols[i:i + 25]
        qs = "&".join(f"geneId={g}" for g in batch)
        url = f"https://gtexportal.org/api/v2/reference/gene?{qs}&gencodeVersion=v26&genomeBuild=GRCh38%2Fhg38&pageSize=100"
        resp = http_json(url, timeout=30)
        for item in resp.get("data", []):
            sym = item.get("geneSymbol")
            gid = item.get("gencodeId")
            if sym in batch and gid:
                gencode_map[sym] = gid

    # Fetch medianGeneExpression in batches of 20 gencodeIds
    expr_records = []
    gids = list(gencode_map.values())
    gid_to_sym = {v: k for k, v in gencode_map.items()}
    for i in range(0, len(gids), 20):
        batch = gids[i:i + 20]
        qs = "&".join(f"gencodeId={g}" for g in batch)
        url = f"https://gtexportal.org/api/v2/expression/medianGeneExpression?{qs}&datasetId=gtex_v8&pageSize=2000"
        resp = http_json(url, timeout=30)
        for item in resp.get("data", []):
            expr_records.append({
                "symbol": gid_to_sym.get(item["gencodeId"], item["geneSymbol"]),
                "tissue": item["tissueSiteDetailId"],
                "median_tpm": float(item["median"]),
            })

    df_expr = pd.DataFrame(expr_records)
    piv = df_expr.pivot_table(index="tissue", columns="symbol", values="median_tpm", aggfunc="mean")
    piv_log = np.log2(piv.fillna(0.0) + 1.0)
    piv_log.to_csv(RES_DIR / "REV002AvB_gtex_54tissue_log2tpm.csv")

    # Gavish-Donoho optimal hard threshold effective rank on standardized matrix
    X = piv_log.values
    X_std = (X - X.mean(axis=0)) / np.where(X.std(axis=0) > 0, X.std(axis=0), 1.0)
    u, s, vt = np.linalg.svd(X_std, full_matrices=False)
    m, n = X_std.shape
    beta = min(m, n) / max(m, n)
    omega = 0.56 * beta**3 - 0.95 * beta**2 + 1.82 * beta + 1.43
    tau = omega * np.median(s)
    gd_rank = int(np.sum(s > tau))

    # OXPHOS firewall score across tissues
    ox_present = [g for g in oxphos_genes[:25] if g in piv_log.columns]
    ox_score = piv_log[ox_present].mean(axis=1).values

    # Compute module scores across 54 tissues
    mod_scores = {}
    for mod, gl in GENE_MODULES.items():
        present = [g for g in gl if g in piv_log.columns]
        if len(present) >= 3:
            mod_scores[mod] = piv_log[present].mean(axis=1).values

    # Pairwise raw vs OXPHOS-partial correlations between HIMS/Incretin modules and CGR-v2 brain/synaptic modules
    pairs = [
        ("HIMS_Cytokines_Receptors", "CGRv2_06_Astro_Glu_Redox"),
        ("HIMS_Cytokines_Receptors", "CGRv2_02_TrkB_mTOR"),
        ("HIMS_Cytokines_Receptors", "CONN01_NAD_SARM1_Bioenergetics"),
        ("HIMS_Appetite_Metabolic", "CGRv2_02_TrkB_mTOR"),
        ("HIMS_Appetite_Metabolic", "CGRv2_06_Astro_Glu_Redox"),
        ("HIMS_Appetite_Metabolic", "CONN02_Incretin_SOCE"),
        ("CONN02_Incretin_SOCE", "CGRv2_01_Activity_LTP"),
        ("CONN02_Incretin_SOCE", "CGRv2_04_Adhesion_PSD"),
        ("Study082A_MDD_Symptom_Anchors", "CGRv2_02_TrkB_mTOR"),
        ("Study082A_MDD_Symptom_Anchors", "CGRv2_06_Astro_Glu_Redox"),
    ]

    def partial_corr(x, y, z):
        # Residualize x and y on z
        bx = np.polyfit(z, x, 1)
        by = np.polyfit(z, y, 1)
        rx = x - np.polyval(bx, z)
        ry = y - np.polyval(by, z)
        r, p = stats.pearsonr(rx, ry)
        return float(r), float(p)

    pair_rows = []
    for m1, m2 in pairs:
        if m1 in mod_scores and m2 in mod_scores:
            r_raw, p_raw = stats.pearsonr(mod_scores[m1], mod_scores[m2])
            r_par, p_par = partial_corr(mod_scores[m1], mod_scores[m2], ox_score)
            pair_rows.append({
                "module_A": m1,
                "module_B": m2,
                "r_raw": float(r_raw),
                "p_raw": float(p_raw),
                "r_oxphos_partial": float(r_par),
                "p_oxphos_partial": float(p_par),
                "survives_oxphos_firewall": bool(p_par < 0.05 and abs(r_par) >= 0.25),
            })

    df_pairs = pd.DataFrame(pair_rows)
    df_pairs.to_csv(RES_DIR / "REV002AvB_gtex_oxphos_firewall.csv", index=False)

    # Brain vs Peripheral contrast for HIMS receptors (LEPR, INSR, IL6R, TNFRSF1A, ADIPOR1/2, GLP1R)
    brain_tissues = [t for t in piv_log.index if t.startswith("Brain_")]
    periph_tissues = [t for t in piv_log.index if t in ("Adipose_Subcutaneous", "Adipose_Visceral_Omentum", "Liver", "Pancreas", "Whole_Blood")]
    receptor_genes = [g for g in ["CRP", "IL6R", "TNFRSF1A", "LEPR", "INSR", "ADIPOR1", "ADIPOR2", "GLP1R", "ORAI1", "GLUL", "SLC1A2", "NAMPT", "LIMD1", "MRPS27"] if g in piv_log.columns]
    tissue_summary = []
    for g in receptor_genes:
        tissue_summary.append({
            "gene": g,
            "brain_mean_log2tpm": float(piv_log.loc[brain_tissues, g].mean()),
            "peripheral_metabolic_mean_log2tpm": float(piv_log.loc[periph_tissues, g].mean()),
            "BA9_log2tpm": float(piv_log.loc["Brain_Frontal_Cortex_BA9", g]) if "Brain_Frontal_Cortex_BA9" in piv_log.index else None,
            "WholeBlood_log2tpm": float(piv_log.loc["Whole_Blood", g]) if "Whole_Blood" in piv_log.index else None,
        })
    pd.DataFrame(tissue_summary).to_csv(RES_DIR / "REV002AvB_brain_vs_peripheral.csv", index=False)

    n_surv = int(df_pairs["survives_oxphos_firewall"].sum())
    out = {
        "study": "REV002AvB",
        "status": "SUPPORTED" if n_surv >= 3 else "PARTIAL",
        "n_tissues": int(piv_log.shape[0]),
        "n_genes_queried": int(piv_log.shape[1]),
        "gavish_donoho_effective_rank": gd_rank,
        "n_pairs_tested": int(len(df_pairs)),
        "n_surviving_oxphos_firewall": n_surv,
        "top_pairs": pair_rows,
        "bot_miss": [
            {"study": "REV002AvB", "entity": g, "reason": "GTEX_V8_GENCODE26_UNMAPPED"}
            for g in symbols if g not in gencode_map
        ],
    }
    print(f"  GTEx v2: {piv_log.shape[0]} tissues x {piv_log.shape[1]} genes, GD rank={gd_rank}, {n_surv}/{len(df_pairs)} pairs survive OXPHOS firewall")
    return out, gencode_map


def main():
    RES_DIR.mkdir(parents=True, exist_ok=True)
    if 'FIG_DIR' in globals(): FIG_DIR.mkdir(parents=True, exist_ok=True)
    v0, df_genes, oxphos_genes = run_v0()
    vA = run_vA()
    vB, gencode_map = run_vB(df_genes, oxphos_genes)
    stage1 = {"REV002Av0": v0, "REV002AvA": vA, "REV002AvB": vB, "gencode_map": gencode_map}
    with open(RES_DIR / "stage1_summary.json", "w") as f:
        json.dump(sanitize_json(stage1), f, indent=2, allow_nan=False)
    print("Stage 1 complete -> results/stage1_summary.json")


if __name__ == "__main__":
    main()
